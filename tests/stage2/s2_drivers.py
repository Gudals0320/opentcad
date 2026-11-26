"""2단계 O/N 드라이버: 같은 메쉬·도핑·solve 순서를 O(DEVSIM 원본 함수)와 N(opentcad.physics.assemble)로 돌린다.

예제 스크립트는 import하지도 실행하지도 않는다(import하면 현재 폴더에 파일을 쓴다). 두 쪽이 다른 것은 물리를 만드는
`Backend` 둘뿐이고 메쉬, 도핑, solve 인자, 바이어스 순서는 이 모듈의 드라이버 함수 하나가 정한다.
이 모듈은 모듈 수준에서 devsim.python_packages도 opentcad.physics도 import하지 않는다(백엔드 메서드 안에서만).
하위 프로세스가 "O는 opentcad.physics를, N은 devsim.python_packages를 부르지 않았다"를 단언하기 때문이다.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) examples/diode/diode_common.py CreateMesh(44-56)·Create2DMesh(73-110)·
SetNetDoping(148-154)·InitialSolution(157-172)·DriftDiffusionInitialSolution(175-200), diode_1d.py(18-52), diode_2d.py(18-61),
examples/mobility/gmsh_mos2d_create.py(18-69 기하, 71-172 메쉬·도핑), gmsh_mos2d.py(32-94), gmsh_mos2d_kla.py(48-159),
Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 메쉬·도핑 호출은 그대로이고 함수가 ds를 첫 인자로 받는다(MOS 메쉬 파일은 저장소 안 절대경로로 읽고 write_devices는 뺀다).
모든 solve의 relative_error는 1e-12이고(예제는 1e-10·1e-8·1e-5), absolute_error·maximum_iterations·바이어스 스텝은 예제 그대로다.
solve는 info=True로 불러 수렴 실패를 예외 대신 기록한다. 출력용 호출(print_node_values, write_devices, PrintCurrents)은 하지 않는다.
MOS 두 예제의 파라미터는 모델 생성 전에 한꺼번에 설정한다(DEVSIM은 파라미터를 평가 때 읽으므로 같은 상태이고 조립 스냅샷이 확인한다).
유도 노트: 없음(수치 방법이 아니라 시험 하네스).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from types import ModuleType

from s2_harness import Recorder, bias_name, rampbias, semiconductor_regions, snapshot_models

REL_ERROR = 1e-12  # 모든 solve(S2 기준, 예제는 1e-10 또는 1e-12)
MAX_ITER = 30
ABS_ERROR_POTENTIAL = 1.0
ABS_ERROR_DD = 1e10
ABS_ERROR_MOS_PO = 1e-13  # gmsh_mos2d.py:61-62
ABS_ERROR_DD_MOS = 1e30  # gmsh_mos2d.py:80
MAX_ITER_KLA = 100  # gmsh_mos2d_kla.py:150(열평형 solve)


@dataclass(frozen=True)
class Setup:
    """예제별 고정 데이터. 두 백엔드가 같은 것을 읽는다. 물리를 받는 영역만 적는다(diode_2d의 공기 영역은 적지 않는다)."""

    device: str
    dimension: int
    regions: tuple[tuple[str, str], ...]  # (이름, 재료)
    contacts: tuple[tuple[str, str, str], ...]  # (이름, 영역, 종류)
    models: tuple[str, ...]
    groups: tuple[tuple[str, ...], ...]  # 같은 전압을 받는 접촉 묶음(S2-1 덮개)
    interfaces: tuple[tuple[str, str], ...] = ()  # (이름, 종류)
    overrides: dict[str, dict[str, float]] = field(default_factory=dict)  # 재료 → 파라미터 이름 → 값(내부 단위)
    bias_before_contact: bool = True  # O 전위 단계에서 접촉 바이어스 0 V를 접촉 조건보다 먼저 둔다(다이오드). MOS는 뒤(gmsh_mos2d.py:55-56)


_DIODE_MODELS = ("poisson", "continuity", "srh", "mobility.constant")
_DIODE_CONTACTS = (("top", "MyRegion", "ohmic"), ("bot", "MyRegion", "ohmic"))

# MOS: 영역은 원본 순서(gate, bulk, oxide), 접촉은 get_contact_list 순서(알파벳), 모두 ohmic이고 산화막이 gate와 나머지를 끊는다.
_MOS_REGIONS = (("gate", "Si"), ("bulk", "Si"), ("oxide", "SiO2"))
_MOS_CONTACTS = (("body", "bulk", "ohmic"), ("drain", "bulk", "ohmic"), ("gate", "gate", "ohmic"), ("source", "bulk", "ohmic"))
_MOS_INTERFACES = (("bulk_oxide", "semiconductor_insulator"), ("gate_oxide", "semiconductor_insulator"))
_MOS_GROUPS = (("drain", "source", "body"), ("gate",))
_MOS_BASE_MODELS = ("poisson", "continuity", "srh")
_MOS_KLA_MODELS = (
    "mobility.klaassen", "continuity.electron_element", "mobility.philips_surface", "velocity_saturation.philips",
)


def _mos_setup(models: tuple[str, ...]) -> "Setup":
    return Setup(
        device="mos2d",
        dimension=2,
        regions=_MOS_REGIONS,
        contacts=_MOS_CONTACTS,
        models=models,
        groups=_MOS_GROUPS,
        interfaces=_MOS_INTERFACES,
        bias_before_contact=False,
    )


SETUPS = {
    # diode_1d만 수명을 1e-8로 덮어쓴다(diode_1d.py:24-25). diode_2d는 1e-5 그대로다(diode_2d.py:21-27).
    "diode_1d": Setup(
        device="MyDevice",
        dimension=1,
        regions=(("MyRegion", "Si"),),
        contacts=_DIODE_CONTACTS,
        models=_DIODE_MODELS,
        groups=(("top", "bot"),),
        overrides={"Si": {"taun": 1e-8, "taup": 1e-8}},
    ),
    "diode_2d": Setup(
        device="MyDevice",
        dimension=2,
        regions=(("MyRegion", "Si"),),
        contacts=_DIODE_CONTACTS,
        models=_DIODE_MODELS,
        groups=(("top", "bot"),),
    ),
    "gmsh_mos2d": _mos_setup((*_MOS_BASE_MODELS, "mobility.constant")),
    "gmsh_mos2d_kla": _mos_setup((*_MOS_BASE_MODELS, *_MOS_KLA_MODELS)),
}


def _silicon_regions(setup: Setup) -> list[str]:
    return [region for region, material in setup.regions if material == "Si"]


class OriginalBackend:
    """O: 예제가 부르는 DEVSIM 원본 python_packages 함수를 예제 순서 그대로 부른다."""

    name = "O"

    def set_parameters(self, ds: ModuleType, setup: Setup) -> None:
        from devsim.python_packages.simple_physics import SetOxideParameters, SetSiliconParameters

        for region, material in setup.regions:
            if material == "Si":
                SetSiliconParameters(setup.device, region, 300)
            else:
                SetOxideParameters(setup.device, region, 300)
            for name, value in setup.overrides.get(material, {}).items():
                ds.set_parameter(device=setup.device, region=region, name=name, value=value)

    def potential_phase(self, ds: ModuleType, setup: Setup) -> None:
        """diode_common.InitialSolution(157-172), gmsh_mos2d.py(38-59)(두 MOS 예제가 같다)."""
        from devsim.python_packages.model_create import CreateSolution
        from devsim.python_packages.simple_physics import (
            CreateOxidePotentialOnly,
            CreateSiliconOxideInterface,
            CreateSiliconPotentialOnly,
            CreateSiliconPotentialOnlyContact,
            GetContactBiasName,
        )

        device = setup.device
        for region, _ in setup.regions:
            CreateSolution(device, region, "Potential")
        for region in _silicon_regions(setup):
            CreateSiliconPotentialOnly(device, region)
        for region, material in setup.regions:
            if material != "Si":
                CreateOxidePotentialOnly(device, region, "log_damp")
        for contact in ds.get_contact_list(device=device):
            region = ds.get_region_list(device=device, contact=contact)[0]
            if setup.bias_before_contact:
                ds.set_parameter(device=device, name=GetContactBiasName(contact), value=0.0)
            CreateSiliconPotentialOnlyContact(device, region, contact)
            if not setup.bias_before_contact:
                ds.set_parameter(device=device, name=GetContactBiasName(contact), value=0.0)
        for interface, _ in setup.interfaces:
            CreateSiliconOxideInterface(device, interface)

    def dd_phase(self, ds: ModuleType, setup: Setup) -> None:
        """diode_common.DriftDiffusionInitialSolution(175-200), gmsh_mos2d.py(66-78), gmsh_mos2d_kla.py(91-147)."""
        from devsim.python_packages.model_create import CreateSolution
        from devsim.python_packages.simple_physics import CreateSiliconDriftDiffusion, CreateSiliconDriftDiffusionAtContact

        device = setup.device
        klaassen = "mobility.klaassen" in setup.models
        for region in _silicon_regions(setup):
            CreateSolution(device, region, "Electrons")
            CreateSolution(device, region, "Holes")
            ds.set_node_values(device=device, region=region, name="Electrons", init_from="IntrinsicElectrons")
            ds.set_node_values(device=device, region=region, name="Holes", init_from="IntrinsicHoles")
            if klaassen:
                from devsim.python_packages.Klaassen import Klaassen_Mobility, Set_Mobility_Parameters

                Set_Mobility_Parameters(device, region)
                Klaassen_Mobility(device, region)
                CreateSiliconDriftDiffusion(device, region, "mu_bulk_e", "mu_bulk_h")  # bulk Klaassen 이동도
            else:
                CreateSiliconDriftDiffusion(device, region)
        for contact in ds.get_contact_list(device=device):
            CreateSiliconDriftDiffusionAtContact(device, ds.get_region_list(device=device, contact=contact)[0], contact)
        if "continuity.electron_element" in setup.models:
            self._element_phase(ds, setup)

    @staticmethod
    def _element_phase(ds: ModuleType, setup: Setup) -> None:
        """gmsh_mos2d_kla.py(109-147): 영역마다 출력용 모델과 요소 계열, 요소 접촉은 원본대로 body·drain·source(gate 제외)."""
        from devsim.python_packages.Klaassen import Philips_Surface_Mobility, Philips_VelocitySaturation
        from devsim.python_packages.model_create import CreateElementModel2d
        from devsim.python_packages.mos_physics import (
            CreateElementContactElectronContinuityEquation,
            CreateElementElectronContinuityEquation,
            CreateElementElectronCurrent2d,
            CreateNormalElectricFieldFromCurrentFlow,
        )

        device = setup.device
        for region in _silicon_regions(setup):
            ds.node_model(device=device, region=region, name="logElectrons", equation="log(Electrons)/log(10)")
            CreateNormalElectricFieldFromCurrentFlow(device, region, "ElectronCurrent")
            CreateNormalElectricFieldFromCurrentFlow(device, region, "HoleCurrent")
            Philips_Surface_Mobility(device, region, "Enormal_ElectronCurrent", "Enormal_HoleCurrent")
            Philips_VelocitySaturation(device, region, "mu_vsat_e", "mu_e_0", "Eparallel_ElectronCurrent", "vsat_e")
            CreateElementModel2d(device, region, "mu_ratio", "mu_vsat_e/mu_bulk_e")
            CreateElementModel2d(device, region, "mu_surf_ratio", "mu_e_0/mu_bulk_e")
            CreateElementModel2d(device, region, "epar_ratio", "abs(Eparallel_ElectronCurrent/ElectricField_mag)")
            CreateElementElectronCurrent2d(device, region, "ElementElectronCurrent", "mu_vsat_e")
            CreateElementModel2d(device, region, "magElementElectronCurrent", "log(abs(ElementElectronCurrent)+1e-10)/log(10)")
            ds.vector_element_model(device=device, region=region, element_model="ElementElectronCurrent")
            CreateElementElectronContinuityEquation(device, region, "ElementElectronCurrent")
        for contact in ("body", "drain", "source"):
            CreateElementContactElectronContinuityEquation(device, contact, "ElementElectronCurrent")


class CatalogBackend:
    """N: `opentcad.physics.assemble`로 DeviceSpec을 조립한다."""

    name = "N"

    @staticmethod
    def _spec(setup: Setup):
        from opentcad.physics.assemble import ContactSpec, DeviceSpec, InterfaceSpec, RegionSpec

        return DeviceSpec(
            device=setup.device,
            dimension=setup.dimension,
            models=setup.models,
            regions=tuple(RegionSpec(*r) for r in setup.regions),
            contacts=tuple(ContactSpec(*c) for c in setup.contacts),
            interfaces=tuple(InterfaceSpec(*i) for i in setup.interfaces),
            overrides=setup.overrides,
        )

    def set_parameters(self, ds: ModuleType, setup: Setup) -> None:
        from opentcad.physics import assemble

        assemble.set_parameters(ds, self._spec(setup))

    def potential_phase(self, ds: ModuleType, setup: Setup) -> None:
        from opentcad.physics import assemble

        assemble.potential_only(ds, self._spec(setup))

    def dd_phase(self, ds: ModuleType, setup: Setup) -> None:
        """`drift_diffusion`(gate를 포함한 모든 ohmic 접촉에 요소 접촉, 사람 결정 Q1) 뒤에 원본과 같은 출력용 모델을 만든다."""
        from opentcad.physics import assemble

        assemble.drift_diffusion(ds, self._spec(setup))
        if "continuity.electron_element" in setup.models:
            for region in _silicon_regions(setup):  # 방정식에 들지 않는 출력용(원본 kla 110-139와 같은 식)
                ds.node_model(device=setup.device, region=region, name="logElectrons", equation="log(Electrons)/log(10)")
                for name, equation in KLA_OUTPUT_ELEMENT_MODELS:
                    ds.element_model(device=setup.device, region=region, name=name, equation=equation)
                ds.vector_element_model(device=setup.device, region=region, element_model="ElementElectronCurrent")


BACKENDS = {"O": OriginalBackend, "N": CatalogBackend}

KLA_OUTPUT_ELEMENT_MODELS = (
    ("mu_ratio", "mu_vsat_e/mu_bulk_e"),
    ("mu_surf_ratio", "mu_e_0/mu_bulk_e"),
    ("epar_ratio", "abs(Eparallel_ElectronCurrent/ElectricField_mag)"),
    ("magElementElectronCurrent", "log(abs(ElementElectronCurrent)+1e-10)/log(10)"),
)


def _mesh_1d(ds: ModuleType, device: str, region: str) -> None:
    """diode_common.CreateMesh(44-56)."""
    ds.create_1d_mesh(mesh="dio")
    ds.add_1d_mesh_line(mesh="dio", pos=0, ps=1e-7, tag="top")
    ds.add_1d_mesh_line(mesh="dio", pos=0.5e-5, ps=1e-9, tag="mid")
    ds.add_1d_mesh_line(mesh="dio", pos=1e-5, ps=1e-7, tag="bot")
    ds.add_1d_contact(mesh="dio", name="top", tag="top", material="metal")
    ds.add_1d_contact(mesh="dio", name="bot", tag="bot", material="metal")
    ds.add_1d_region(mesh="dio", material="Si", region=region, tag1="top", tag2="bot")
    ds.finalize_mesh(mesh="dio")
    ds.create_device(mesh="dio", device=device)


def _mesh_2d(ds: ModuleType, device: str, region: str) -> None:
    """diode_common.Create2DMesh(73-110). 메쉬 바깥 경계에는 전극이 안 만들어져 얇은 공기 영역을 둔다."""
    ds.create_2d_mesh(mesh="dio")
    ds.add_2d_mesh_line(mesh="dio", dir="x", pos=0, ps=1e-6)
    ds.add_2d_mesh_line(mesh="dio", dir="x", pos=0.5e-5, ps=1e-8)
    ds.add_2d_mesh_line(mesh="dio", dir="x", pos=1e-5, ps=1e-6)
    ds.add_2d_mesh_line(mesh="dio", dir="y", pos=0, ps=1e-6)
    ds.add_2d_mesh_line(mesh="dio", dir="y", pos=1e-5, ps=1e-6)
    ds.add_2d_mesh_line(mesh="dio", dir="x", pos=-1e-8, ps=1e-8)
    ds.add_2d_mesh_line(mesh="dio", dir="x", pos=1.001e-5, ps=1e-8)
    ds.add_2d_region(mesh="dio", material="Si", region=region)
    ds.add_2d_region(mesh="dio", material="Si", region="air1", xl=-1e-8, xh=0)
    ds.add_2d_region(mesh="dio", material="Si", region="air2", xl=1.0e-5, xh=1.001e-5)
    ds.add_2d_contact(mesh="dio", name="top", material="metal", region=region, yl=0.8e-5, yh=1e-5, xl=0, xh=0, bloat=1e-10)
    ds.add_2d_contact(mesh="dio", name="bot", material="metal", region=region, xl=1e-5, xh=1e-5, bloat=1e-10)
    ds.finalize_mesh(mesh="dio")
    ds.create_device(mesh="dio", device=device)


def _doping(ds: ModuleType, device: str, region: str) -> None:
    """diode_common.SetNetDoping(148-154). 양쪽 백엔드가 같은 노드 모델 식을 쓴다."""
    ds.node_model(device=device, region=region, name="Acceptors", equation="1.0e18*step(0.5e-5-x)")
    ds.node_model(device=device, region=region, name="Donors", equation="1.0e18*step(x-0.5e-5)")
    ds.node_model(device=device, region=region, name="NetDoping", equation="Donors-Acceptors")


def _run_diode(
    ds: ModuleType, backend, rec: Recorder, setup: Setup, mesh, *, assemble_only: bool, stop_after: str | None, high_bias: bool
) -> None:
    device, region = setup.device, setup.regions[0][0]
    mesh(ds, device, region)
    backend.set_parameters(ds, setup)
    _doping(ds, device, region)
    backend.potential_phase(ds, setup)
    if not assemble_only:
        if not rec.solve("po", ABS_ERROR_POTENTIAL, REL_ERROR, MAX_ITER, label="po#1") or stop_after == "po":
            return
    backend.dd_phase(ds, setup)
    if assemble_only:
        return
    # 열평형 DD. 모든 접촉 0 V인 이 점은 항상 기록한다(I_floor의 0 V 항).
    if not rec.solve("eq", ABS_ERROR_DD, REL_ERROR, MAX_ITER):
        return
    rec.side["models"] = snapshot_models(ds, device, semiconductor_regions(ds, device))
    if stop_after == "eq":
        return
    v = 0.0
    while v < 0.51:
        ds.set_parameter(device=device, name=bias_name("top"), value=v)
        rec.solve("top", ABS_ERROR_DD, REL_ERROR, MAX_ITER, contact="top")
        v += 0.1
    if stop_after == "top" or not high_bias:
        return
    # diode_2d.py:49-61: 10 V는 원본도 수렴하지 못하고(그 label은 S2-4 대상이 아니다), 이어서 0.6 V를 푼다.
    val = 10
    for _ in range(2):
        ds.set_parameter(device=device, name=bias_name("top"), value=val)
        if not rec.solve("ext", ABS_ERROR_DD, REL_ERROR, MAX_ITER, contact="top"):
            val = 0.6


def run_diode_1d(
    ds: ModuleType, backend, rec: Recorder, src: Path | None, *, assemble_only: bool = False, stop_after: str | None = None
) -> None:
    """diode_1d.py. 저장소(src)는 쓰지 않는다(메쉬·도핑 코드를 옮겨 쓴다)."""
    _run_diode(ds, backend, rec, SETUPS["diode_1d"], _mesh_1d, assemble_only=assemble_only, stop_after=stop_after, high_bias=False)


def run_diode_2d(
    ds: ModuleType, backend, rec: Recorder, src: Path | None, *, assemble_only: bool = False, stop_after: str | None = None
) -> None:
    """diode_2d.py. 저장소(src)는 쓰지 않는다."""
    _run_diode(ds, backend, rec, SETUPS["diode_2d"], _mesh_2d, assemble_only=assemble_only, stop_after=stop_after, high_bias=True)


def _mesh_mos2d(ds: ModuleType, device: str, src: Path | None) -> None:
    """gmsh_mos2d_create.py(71-110). msh는 DEVSIM 저장소의 examples/mobility/gmsh_mos2d.msh 절대경로다."""
    if src is None:
        raise ValueError("MOS 예제는 DEVSIM 저장소(--src)가 필요하다")
    ds.create_gmsh_mesh(file=(Path(src) / "examples" / "mobility" / "gmsh_mos2d.msh").as_posix(), mesh=device)
    ds.add_gmsh_region(mesh=device, gmsh_name="bulk", region="bulk", material="Silicon")
    ds.add_gmsh_region(mesh=device, gmsh_name="oxide", region="oxide", material="Silicon")
    ds.add_gmsh_region(mesh=device, gmsh_name="gate", region="gate", material="Silicon")
    ds.add_gmsh_contact(mesh=device, gmsh_name="drain_contact", region="bulk", name="drain", material="metal")
    ds.add_gmsh_contact(mesh=device, gmsh_name="source_contact", region="bulk", name="source", material="metal")
    ds.add_gmsh_contact(mesh=device, gmsh_name="body_contact", region="bulk", name="body", material="metal")
    ds.add_gmsh_contact(mesh=device, gmsh_name="gate_contact", region="gate", name="gate", material="metal")
    ds.add_gmsh_interface(mesh=device, gmsh_name="gate_oxide_interface", region0="gate", region1="oxide", name="gate_oxide")
    ds.add_gmsh_interface(mesh=device, gmsh_name="bulk_oxide_interface", region0="bulk", region1="oxide", name="bulk_oxide")
    ds.finalize_mesh(mesh=device)
    ds.create_device(mesh=device, device=device)


def _doping_mos2d(ds: ModuleType, device: str) -> None:
    """gmsh_mos2d_create.py(18-69 기하·도핑 상수, 126-172 노드 모델). 양쪽 백엔드가 같은 식을 쓴다."""
    device_width, gate_width = 1.0e-4, 1.0e-5
    diffusion_thickness, device_thickness = 1e-5, 1e-4
    x_diffusion_decay, y_diffusion_decay = 1e-20, 1e-10
    bulk_doping, body_doping = 1e15, 1e19
    drain_doping, source_doping, gate_doping = 1e19, 1e19, 1e20
    x_bulk_left = 0.0
    x_bulk_right = x_bulk_left + device_width
    x_center = 0.5 * (x_bulk_left + x_bulk_right)
    x_gate_left = x_center - 0.5 * gate_width
    x_gate_right = x_center + 0.5 * gate_width
    y_bulk_top = 0.0
    y_bulk_bottom = y_bulk_top + device_thickness
    y_diffusion = y_bulk_top + diffusion_thickness
    mydict = {
        "drain_doping": drain_doping, "body_doping": body_doping, "gate_doping": gate_doping, "source_doping": source_doping,
        "bulk_doping": bulk_doping, "x_gate_left": x_gate_left, "x_gate_right": x_gate_right,
        "x_diffusion_decay": x_diffusion_decay, "y_diffusion": y_diffusion, "y_bulk_bottom": y_bulk_bottom,
        "y_diffusion_decay": y_diffusion_decay,
    }
    ds.node_model(device=device, region="gate", name="Donors", equation="%(gate_doping)1.15e + 1" % mydict)
    ds.node_model(device=device, region="gate", name="Acceptors", equation="1")
    ds.node_model(device=device, region="gate", name="NetDoping", equation="Donors - Acceptors")
    ds.node_model(
        device=device, region="bulk", name="DrainDoping",
        equation="0.25*%(drain_doping)1.15e*erfc((x-%(x_gate_left)1.15e)/%(x_diffusion_decay)1.15e)*erfc((y-%(y_diffusion)1.15e)/%(y_diffusion_decay)1.15e)"
        % mydict,
    )
    ds.node_model(
        device=device, region="bulk", name="SourceDoping",
        equation="0.25*%(source_doping)1.15e*erfc(-(x-%(x_gate_right)1.15e)/%(x_diffusion_decay)1.15e)*erfc((y-%(y_diffusion)1.15e)/%(y_diffusion_decay)1.15e)"
        % mydict,
    )
    ds.node_model(
        device=device, region="bulk", name="BodyDoping",
        equation="0.5*%(body_doping)1.15e*erfc(-(y-%(y_bulk_bottom)1.15e)/%(y_diffusion_decay)1.15e)" % mydict,
    )
    ds.node_model(device=device, region="bulk", name="Donors", equation="DrainDoping + SourceDoping + 1")
    ds.node_model(device=device, region="bulk", name="Acceptors", equation="%(bulk_doping)1.15e + BodyDoping" % mydict)
    ds.node_model(device=device, region="bulk", name="NetDoping", equation="Donors - Acceptors")


def _run_mos(
    ds: ModuleType, backend, rec: Recorder, setup: Setup, src: Path | None, *, assemble_only: bool, stop_after: str | None,
    eq_max_iter: int, outputs_after_eq: bool,
) -> None:
    """gmsh_mos2d.py(32-94) / gmsh_mos2d_kla.py(48-159): 전위 단계 solve 둘 → DD 열평형 → gate 램프 → drain 램프."""
    device = setup.device
    _mesh_mos2d(ds, device, src)
    _doping_mos2d(ds, device)
    backend.set_parameters(ds, setup)
    backend.potential_phase(ds, setup)
    if not assemble_only:
        for label in ("po#1", "po#2"):
            if not rec.solve("po", ABS_ERROR_MOS_PO, REL_ERROR, MAX_ITER, label=label):
                return
        if stop_after == "po":
            return
    backend.dd_phase(ds, setup)
    if assemble_only:
        return
    if not rec.solve("eq", ABS_ERROR_DD_MOS, REL_ERROR, eq_max_iter):
        return
    if outputs_after_eq:  # gmsh_mos2d.py(82-91): 방정식에 들지 않는 출력용 모델, 양쪽이 원본 위치에서 같은 호출로 만든다
        for region in _silicon_regions(setup):
            ds.node_model(device=device, region=region, name="logElectrons", equation="log(Electrons)/log(10)")
        for region in _silicon_regions(setup):
            for edge_model in ("ElectricField", "ElectronCurrent", "HoleCurrent"):
                ds.element_from_edge_model(edge_model=edge_model, device=device, region=region)
    rec.side["models"] = snapshot_models(ds, device, semiconductor_regions(ds, device))
    if stop_after == "eq":
        return
    for contact, step, phase in (("gate", 0.5, "gate"), ("drain", 0.1, "drain")):
        # gmsh_mos2d.py(93-94), gmsh_mos2d_kla.py(158-159)
        ok = rampbias(ds, device, contact, 0.5, step, 0.001, 100, REL_ERROR, ABS_ERROR_DD_MOS, rec, phase)
        if not ok or stop_after == phase:
            return


def run_gmsh_mos2d(
    ds: ModuleType, backend, rec: Recorder, src: Path | None, *, assemble_only: bool = False, stop_after: str | None = None
) -> None:
    """gmsh_mos2d.py: 상수 이동도. src는 DEVSIM v2.12.0rc2 저장소(msh 위치)."""
    _run_mos(
        ds, backend, rec, SETUPS["gmsh_mos2d"], src, assemble_only=assemble_only, stop_after=stop_after,
        eq_max_iter=MAX_ITER, outputs_after_eq=True,
    )


def run_gmsh_mos2d_kla(
    ds: ModuleType, backend, rec: Recorder, src: Path | None, *, assemble_only: bool = False, stop_after: str | None = None
) -> None:
    """gmsh_mos2d_kla.py: Klaassen 이동도, 요소 전자 연속, Philips 표면 이동도·속도 포화(열평형 solve는 최대 100회)."""
    _run_mos(
        ds, backend, rec, SETUPS["gmsh_mos2d_kla"], src, assemble_only=assemble_only, stop_after=stop_after,
        eq_max_iter=MAX_ITER_KLA, outputs_after_eq=False,
    )


DRIVERS = {"diode_1d": run_diode_1d, "diode_2d": run_diode_2d, "gmsh_mos2d": run_gmsh_mos2d, "gmsh_mos2d_kla": run_gmsh_mos2d_kla}
PHASES = ("po", "eq", "top", "ext", "gate", "drain")  # --stop-after로 고를 수 있는 단계 이름
