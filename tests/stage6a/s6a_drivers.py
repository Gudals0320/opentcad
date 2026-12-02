"""6단계 a O/N 드라이버: devsim_3dmos ieee 3D MOSFET(cubit01)을 같은 메쉬·도핑·solve 순서로 O(devsim_3dmos newmodels)와
N(opentcad.physics.assemble)로 돌린다(D-1, D-2, D-6).

원본 스크립트(mos90·mos_create·meshing·sweeps)는 import하지 않는다(현재 폴더의 상대 경로 파일을 읽고 pandas를 쓴다).
두 쪽이 다른 것은 물리를 만드는 `Backend` 둘뿐이고 메쉬, 도핑, 물리 밖 장치(gate 영역 해, nitride 유전율, source_ox·drain_ox
custom equation), solve 인자, 바이어스 경로는 이 모듈의 `run` 하나가 정한다. 이 모듈은 모듈 수준에서 newmodels도
opentcad.physics도 import하지 않는다(백엔드 메서드 안에서만): `run_6a.py`가 "O는 opentcad.physics를, N은 newmodels·
devsim.python_packages를 부르지 않았다"를 단언한다.

원본과 N의 대응(1:1):
- 영역 bulk(Silicon) → RegionSpec("bulk", "Si"); oxide·nitride0·nitride1(Oxide) → RegionSpec(이름, "SiO2"),
  nitride 둘의 Permittivity는 드라이버가 양쪽에 7.5·eps_0로 덮는다(mos90.py:38-39).
- gate(Silicon, 방정식 없음, 어느 계면·접촉에도 없음)는 DeviceSpec에서 빼고 드라이버가 양쪽에 Potential 해와
  ElectricField 0을 만든다(mos90.py:26-27).
- 접촉 source·drain·body(bulk) → ohmic; gate(oxide, vshift gate_offset 0.6) → ContactSpec("gate", "oxide", "oxide")이고
  N의 gate 바이어스 파라미터는 V_g + 0.6이다(D-6). source_ox·drain_ox(oxide)는 DeviceSpec에서 빼고 드라이버가 양쪽에
  contact_equation(PotentialEquation, 모델 없음) + custom_equation을 만든다(mos90.py:60-118, `sieq[i]` 결함 포함).
- 계면 bulk_oxide·nitride0_oxide·nitride1_oxide → InterfaceSpec(이름, "semiconductor_insulator")(전위 연속, 원본
  CreateSiliconOxideInterface와 같다).

바이어스는 논리 값(N의 gate도 V_g)으로 다룬다: `LogicalBias`가 ds를 감싸 `gate_bias`를 읽고 쓸 때 백엔드의 gate 이동
(O 0, N 0.6)을 더하고 빼므로 Recorder의 label·biases와 rampbias 걸음이 두 백엔드에서 같다.

출처: devsim_3dmos 405b05806c7f8843e21589eccb59024334367cab ieee/mos_create.py create(19-84),
ieee/mos90.py create_potential·attach_oxide_contacts·setup_low_field_dd·setup_eeb_dd·save_backup·restore_backup(23-208, 357-383),
ieee/sweeps.py(54-133), Copyright 2021 Devsim LLC, Apache-2.0.
고친 점: 메쉬·물리 호출은 그대로이고 함수가 ds를 첫 인자로 받는다. 도핑 표는 pandas 대신 numpy.loadtxt로 읽고 보간은
같은 scipy 호출을 노드 배열에 한꺼번에 한다(같은 규칙: y<0이면 0, x<0 source, 음수는 acceptor). 모든 solve의
relative_error는 1e-12이고(원본 1e-12·1e-8·1e-4) absolute_error·maximum_iterations·걸음·backup/restore는 원본 그대로다.
solve는 info=True로 불러 수렴 실패를 예외 대신 기록한다(`s2_harness.Recorder`·`rampbias`). 출력(print, csv)은 하지 않는다.
gate 스윕이 최소 걸음 아래로 실패하면 원본처럼 다음 drain으로 가고, 처음 gate 램프가 실패하면 원본처럼 멈춘다.
유도 노트: 없음(수치 방법이 아니라 시험 하네스).
"""

from __future__ import annotations

import sys
from pathlib import Path
from types import ModuleType

import numpy as np
from s2_harness import Recorder, bias_name, rampbias

DEVICE = "mosfet"  # mos90.device
MESH = "mos2d"
MESH_FILE = ("ieee", "cubit01_interface.gmsh")  # D-1
DOPING_DIR = ("ieee", "doping")

REL_ERROR = 1e-12  # 모든 solve(S2 기준)
GATE_OFFSET = 0.6  # mos90.py:53 gate_offset(vshift)

SILICON_REGIONS = ("bulk",)
OXIDE_REGIONS = ("oxide", "nitride0", "nitride1")
REGIONS = ("bulk", "oxide", "nitride0", "nitride1")
INTERFACES = ("bulk_oxide", "nitride0_oxide", "nitride1_oxide")
SILICON_CONTACTS = ("source", "drain", "body")
OXIDE_CONTACTS = ("gate",)
FIXPOT_CONTACTS = (("source_ox", "source"), ("drain_ox", "drain"))  # mos90.py:64
BACKUP_BIASES = ("drain", "gate", "source", "body")  # mos90.py:359
GROUPS = (("drain", "source", "body"), ("gate",))  # S2-1 덮개의 열평형 같은 점(source_ox·drain_ox는 늘 0 V)
NITRIDE_PERMITTIVITY = 7.5  # × eps_0(mos90.py:38-39)
EPS_0 = 8.85e-14  # newmodels/simple_physics.py eps_0(F/cm)

# sweeps.py:92-105 바이어스 경로. short는 충실도 고정본(D-8)의 짧은 경로: vd 0.1, vg −0.1 → 0.1 V.
VGRANGE = (-0.1, 1.0, 12)
VDRANGE = (0.1, 0.2, 2)
PATHS = {
    "full": {"vd": [float(v) for v in np.linspace(*VDRANGE)], "vgmax": VGRANGE[1]},
    "short": {"vd": [0.1], "vgmax": 0.1},
}

# 이 드라이버와 고정본(make_baseline.py)이 함께 쓰는 단계 이름. label은 Recorder 규칙 "<단계>/<접촉>=<논리 바이어스>"다.
PHASE_PO, PHASE_EQ, PHASE_EQ2, PHASE_VG_START, PHASE_DRAIN = "po", "eq", "eq2", "vg_start", "drain"


def phase_restore(vd: float) -> str:
    return f"restore@vd={vd!r}"


def phase_gate(vd: float) -> str:
    return f"gate@vd={vd!r}"


def mesh_file(src: Path) -> Path:
    return src.joinpath(*MESH_FILE)


class LogicalBias:
    """ds를 감싸 `gate_bias` 파라미터를 논리 값(V_g)으로 읽고 쓴다. 나머지 호출은 ds로 그대로 넘긴다.

    쓸 때 DEVSIM에는 V_g + 이동을 넣고, 읽을 때는 마지막에 쓴 논리 값을 돌려준다(되빼기의 반올림을 피해 label이 정확히 같다).
    """

    def __init__(self, ds: ModuleType, gate_shift: float) -> None:
        self._ds = ds
        self._shift = gate_shift
        self._logical: dict[str, float] = {}

    def __getattr__(self, name: str):
        return getattr(self._ds, name)

    def set_parameter(self, **kw):
        if kw.get("name") == bias_name("gate") and "region" not in kw:
            self._logical[kw["name"]] = float(kw["value"])
            kw = {**kw, "value": float(kw["value"]) + self._shift}
        return self._ds.set_parameter(**kw)

    def get_parameter(self, **kw):
        name = kw.get("name")
        if name in self._logical and "region" not in kw:
            return self._logical[name]
        return self._ds.get_parameter(**kw)


# 메쉬·도핑(mos_create.py create) ------------------------------------------------------------------------------


def create_mesh(ds: ModuleType, src: Path) -> None:
    """mos_create.py:23-40 그대로(파일은 저장소 안 절대경로)."""
    ds.create_gmsh_mesh(file=str(mesh_file(src)), mesh=MESH)
    ds.add_gmsh_region(mesh=MESH, gmsh_name="bulk", region="bulk", material="Silicon")
    ds.add_gmsh_region(mesh=MESH, gmsh_name="oxide", region="oxide", material="Oxide")
    ds.add_gmsh_region(mesh=MESH, gmsh_name="gate", region="gate", material="Silicon")
    ds.add_gmsh_region(mesh=MESH, gmsh_name="nitride0", region="nitride0", material="Oxide")
    ds.add_gmsh_region(mesh=MESH, gmsh_name="nitride1", region="nitride1", material="Oxide")
    ds.add_gmsh_contact(mesh=MESH, gmsh_name="drain_contact", region="bulk", name="drain", material="metal")
    ds.add_gmsh_contact(mesh=MESH, gmsh_name="drain_contact", region="oxide", name="drain_ox", material="metal")
    ds.add_gmsh_contact(mesh=MESH, gmsh_name="source_contact", region="bulk", name="source", material="metal")
    ds.add_gmsh_contact(mesh=MESH, gmsh_name="source_contact", region="oxide", name="source_ox", material="metal")
    ds.add_gmsh_contact(mesh=MESH, gmsh_name="body_contact", region="bulk", name="body", material="metal")
    ds.add_gmsh_contact(mesh=MESH, gmsh_name="gate_contact", region="oxide", name="gate", material="metal")
    ds.add_gmsh_interface(mesh=MESH, gmsh_name="bulk_oxide_interface", region0="bulk", region1="oxide", name="bulk_oxide")
    ds.add_gmsh_interface(
        mesh=MESH, gmsh_name="nitride0_oxide_interface", region0="nitride0", region1="oxide", name="nitride0_oxide"
    )
    ds.add_gmsh_interface(
        mesh=MESH, gmsh_name="nitride1_oxide_interface", region0="nitride1", region1="oxide", name="nitride1_oxide"
    )
    ds.finalize_mesh(mesh=MESH)
    ds.create_device(mesh=MESH, device=DEVICE)


def doping_arrays(src: Path, xpos: np.ndarray, ypos: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """mos_create.py:43-76의 도핑 규칙으로 노드별 (Donors, Acceptors)를 만든다. 표 좌표는 µm, 노드 좌표는 cm다."""
    import scipy.interpolate

    folder = src.joinpath(*DOPING_DIR)
    source_doping = np.loadtxt(folder / "source.doping")
    drain_doping = np.loadtxt(folder / "drain.doping")
    ssr_doping = np.loadtxt(folder / "ssr.doping")

    ssr = scipy.interpolate.interp1d(ssr_doping[:, 0] * 1e-4, ssr_doping[:, 1], "linear", fill_value=0.0)
    drain = scipy.interpolate.LinearNDInterpolator(
        list(zip(drain_doping[:, 0] * 1e-4, drain_doping[:, 1] * 1e-4)), drain_doping[:, 2], fill_value=0.0
    )
    source = scipy.interpolate.LinearNDInterpolator(
        list(zip(source_doping[:, 0] * 1e-4, source_doping[:, 1] * 1e-4)), source_doping[:, 2], fill_value=0.0
    )

    yl = np.where(ypos < 0.0, 0.0, ypos)
    acceptor = 0.0 + ssr(yl)
    val = np.where(xpos < 0.0, source(xpos, yl), drain(xpos, yl))
    negative = val < 0.0
    acceptor = np.where(negative, acceptor - val, acceptor)  # n형이 순 donor, 음수는 acceptor
    donor = np.where(negative, 0.0, 0.0 + val)
    return donor, acceptor


def create_doping(ds: ModuleType, src: Path) -> tuple[np.ndarray, np.ndarray]:
    """bulk에 Donors·Acceptors 해와 NetDoping·AbsDoping·logDoping 노드 모델을 만든다(mos_create.py:77-83)."""
    xpos = np.asarray(ds.get_node_model_values(device=DEVICE, region="bulk", name="x"))
    ypos = np.asarray(ds.get_node_model_values(device=DEVICE, region="bulk", name="y"))
    donor, acceptor = doping_arrays(src, xpos, ypos)
    ds.node_solution(device=DEVICE, region="bulk", name="Acceptors")
    ds.set_node_values(device=DEVICE, region="bulk", name="Acceptors", values=acceptor.tolist())
    ds.node_solution(device=DEVICE, region="bulk", name="Donors")
    ds.set_node_values(device=DEVICE, region="bulk", name="Donors", values=donor.tolist())
    ds.node_model(device=DEVICE, region="bulk", name="NetDoping", equation="Donors-Acceptors")
    ds.node_model(device=DEVICE, region="bulk", name="AbsDoping", equation="abs(NetDoping)")
    ds.node_model(device=DEVICE, region="bulk", name="logDoping", equation="log(AbsDoping)/log(10)")
    return donor, acceptor


# 물리 밖 장치(두 백엔드에 같게) ---------------------------------------------------------------------------------


def create_gate_region(ds: ModuleType) -> None:
    """gate 영역: Potential 해(방정식 없음)와 ElectricField 0(mos90.py:26-27, CreateSolution = node_solution + edge_from_node_model)."""
    ds.node_solution(name="Potential", device=DEVICE, region="gate")
    ds.edge_from_node_model(node_model="Potential", device=DEVICE, region="gate")
    ds.edge_model(device=DEVICE, region="gate", name="ElectricField", equation="0.0")


def set_nitride_permittivity(ds: ModuleType) -> None:
    """mos90.py:38-39."""
    for region in ("nitride0", "nitride1"):
        ds.set_parameter(device=DEVICE, region=region, name="Permittivity", value=NITRIDE_PERMITTIVITY * EPS_0)


def attach_oxide_contacts(ds: ModuleType) -> None:
    """mos90.py:60-118 그대로: source_ox·drain_ox 산화막 노드의 전위를 같은 좌표의 bulk 노드 전위에 묶는 custom equation.

    Jacobian의 두 번째 항목 열이 `sieq[j]`가 아니라 `sieq[i]`(산화막 노드 번호로 bulk 방정식 번호를 고른다)인 원본 결함을
    그대로 둔다(D-6, upstream 결함). 잔차는 맞으므로 수렴한 해는 같고 Newton 수렴만 느려질 수 있다.
    """
    fixpot = {}
    ox_coordinates = ds.get_node_model_values(device=DEVICE, region="oxide", name="coordinate_index")
    si_coordinates = ds.get_node_model_values(device=DEVICE, region="bulk", name="coordinate_index")
    for cox, csi in FIXPOT_CONTACTS:
        csets = [set(), set()]
        for i in ds.get_element_node_list(device=DEVICE, region="oxide", contact=cox):
            csets[0].update(i)
        for i in ds.get_element_node_list(device=DEVICE, region="bulk", contact=csi):
            csets[1].update(i)
        cmap = {}
        for i in csets[0]:
            cmap[ox_coordinates[i]] = [i]
        for i in csets[1]:
            cmap[si_coordinates[i]].append(i)
        fixpot[(cox, csi)] = cmap

    def myassemble(what, timemode):
        rcv = []
        rv = []
        if timemode != "DC":
            return [rcv, rv]
        oxeq = ds.get_equation_numbers(device=DEVICE, region="oxide", variable="Potential")
        sieq = ds.get_equation_numbers(device=DEVICE, region="bulk", variable="Potential")
        if what != "MATRIXONLY":
            oxpo = ds.get_node_model_values(device=DEVICE, region="oxide", name="Potential")
            sipo = ds.get_node_model_values(device=DEVICE, region="bulk", name="Potential")
            for pair in FIXPOT_CONTACTS:
                for i, j in fixpot[pair].values():
                    rv.extend([oxeq[i], oxpo[i] - sipo[j]])
        if what != "RHS":
            for pair in FIXPOT_CONTACTS:
                for i, j in fixpot[pair].values():
                    rcv.extend([oxeq[i], oxeq[i], 1.0, oxeq[i], sieq[i], -1.0])  # sieq[i]: 원본 결함 그대로
        return rcv, rv, False

    for cox, _ in FIXPOT_CONTACTS:
        ds.contact_equation(device=DEVICE, contact=cox, name="PotentialEquation")
        ds.set_parameter(device=DEVICE, name=bias_name(cox), value=0.0)
    ds.custom_equation(name="fixpotential", procedure=myassemble)


# 백엔드 ---------------------------------------------------------------------------------------------------


class OriginalBackend:
    """O: devsim_3dmos ieee/newmodels를 sys.path에 넣고 mos90의 물리 호출을 순서 그대로 부른다."""

    name = "O"
    gate_shift = 0.0

    def __init__(self, src: Path) -> None:
        ieee = str(src / "ieee")
        if ieee not in sys.path:
            sys.path.insert(0, ieee)

    def set_parameters(self, ds: ModuleType) -> None:
        """원본은 create_potential·setup_low_field_dd 안에서 파라미터를 설정한다."""

    def potential_phase(self, ds: ModuleType) -> None:
        """mos90.py create_potential(24-56). gate 영역·nitride 유전율·source_ox·drain_ox는 드라이버 몫이다."""
        from newmodels.simple_physics import (
            CreateOxideContact,
            CreateOxidePotentialOnly,
            CreateSiliconOxideInterface,
            CreateSiliconPotentialOnly,
            CreateSiliconPotentialOnlyContact,
            CreateSolution,
            GetContactBiasName,
            SetOxideParameters,
            SetSiliconParameters,
        )

        for region in REGIONS:
            CreateSolution(DEVICE, region, "Potential")
        for region in SILICON_REGIONS:
            SetSiliconParameters(DEVICE, region, 300)
            CreateSiliconPotentialOnly(DEVICE, region)
        for region in OXIDE_REGIONS:
            SetOxideParameters(DEVICE, region, 300)
            CreateOxidePotentialOnly(DEVICE, region, "default")
        for contact in SILICON_CONTACTS:
            region = ds.get_region_list(device=DEVICE, contact=contact)[0]
            CreateSiliconPotentialOnlyContact(DEVICE, region, contact)
            ds.set_parameter(device=DEVICE, name=GetContactBiasName(contact), value=0.0)
        for contact in OXIDE_CONTACTS:
            region = ds.get_region_list(device=DEVICE, contact=contact)[0]
            CreateOxideContact(device=DEVICE, region=region, contact=contact, vshift="gate_offset")
            ds.set_parameter(device=DEVICE, name=GetContactBiasName(contact), value=0.0)
            ds.set_parameter(device=DEVICE, name="gate_offset", value=GATE_OFFSET)
        for interface in INTERFACES:
            CreateSiliconOxideInterface(DEVICE, interface)

    def dd_phase(self, ds: ModuleType) -> None:
        """mos90.py setup_low_field_dd(133-148)와 setup_eeb_dd(model="bulk", hfs=False)(150-209)."""
        import newmodels.Klaassen as kla
        import newmodels.mos_physics as mos_physics
        from newmodels.simple_physics import (
            CreateEdgeModel,
            CreateSiliconDriftDiffusion,
            CreateSiliconDriftDiffusionAtContact,
            CreateSolution,
        )

        for region in SILICON_REGIONS:
            CreateSolution(DEVICE, region, "Electrons")
            CreateSolution(DEVICE, region, "Holes")
            ds.set_node_values(device=DEVICE, region=region, name="Electrons", init_from="IntrinsicElectrons")
            ds.set_node_values(device=DEVICE, region=region, name="Holes", init_from="IntrinsicHoles")
            kla.Set_Mobility_Parameters(DEVICE, region)
            kla.Klaassen_Mobility(DEVICE, region)
            CreateSiliconDriftDiffusion(DEVICE, region, "mu_bulk_e", "mu_bulk_h")
        for contact in SILICON_CONTACTS:
            region = ds.get_region_list(device=DEVICE, contact=contact)[0]
            CreateSiliconDriftDiffusionAtContact(DEVICE, region, contact)

        set_zero_jmin(ds)  # sweeps.py:63-65(setup_low_field_dd와 setup_eeb_dd 사이)

        for region in SILICON_REGIONS:
            mos_physics.CreateNormalElectricFieldFromCurrentFlow(DEVICE, region, "ElectronCurrent")
            mos_physics.CreateNormalElectricFieldFromCurrentFlow(DEVICE, region, "HoleCurrent")
            edrive = "ElectricField"
            gradefn = "ElectricField + V_t*log(Electrons@n1/Electrons@n0)*EdgeInverseLength"
            CreateEdgeModel(DEVICE, region, "GEFN", gradefn)
            CreateEdgeModel(DEVICE, region, "GEFN:Potential@n0", "ElectricField:Potential@n0")
            CreateEdgeModel(DEVICE, region, "GEFN:Potential@n1", "ElectricField:Potential@n1")
            CreateEdgeModel(DEVICE, region, "GEFN:Electrons@n0", "-V_t*EdgeInverseLength/Electrons@n0")
            CreateEdgeModel(DEVICE, region, "GEFN:Electrons@n1", "V_t*EdgeInverseLength/Electrons@n1")
            # model == "bulk", hfs False: 원본은 전자 요소 방정식을 두 번 부른다(그대로 둔다)
            mos_physics.CreateElementElectronCurrent(DEVICE, region, "ElementElectronCurrent", "mu_bulk_e", edrive)
            mos_physics.CreateElementElectronContinuityEquation(DEVICE, region, "ElementElectronCurrent")
            mos_physics.CreateElementElectronContinuityEquation(DEVICE, region, "ElementElectronCurrent")
            mos_physics.CreateElementHoleCurrent(DEVICE, region, "ElementHoleCurrent", "mu_bulk_h", "ElectricField")
            mos_physics.CreateElementHoleContinuityEquation(DEVICE, region, "ElementHoleCurrent")
        for contact in SILICON_CONTACTS:
            mos_physics.CreateElementContactElectronContinuityEquation(DEVICE, contact, "ElementElectronCurrent")
            mos_physics.CreateElementContactHoleContinuityEquation(DEVICE, contact, "ElementHoleCurrent")


N_MODELS = (
    "poisson", "continuity", "srh", "mobility.klaassen", "continuity.electron_element", "continuity.hole_element",
)


class CatalogBackend:
    """N: `opentcad.physics.assemble`로 조립한다. gate 바이어스는 V_g + 0.6(D-6, 일함수 기능을 더하지 않는다)."""

    name = "N"
    gate_shift = GATE_OFFSET

    def __init__(self, src: Path) -> None:
        pass

    @staticmethod
    def spec():
        from opentcad.physics.assemble import ContactSpec, DeviceSpec, InterfaceSpec, RegionSpec

        return DeviceSpec(
            device=DEVICE,
            dimension=3,
            models=N_MODELS,
            regions=(RegionSpec("bulk", "Si"), *(RegionSpec(r, "SiO2") for r in OXIDE_REGIONS)),
            contacts=(*(ContactSpec(c, "bulk", "ohmic") for c in SILICON_CONTACTS), ContactSpec("gate", "oxide", "oxide")),
            interfaces=tuple(InterfaceSpec(i, "semiconductor_insulator") for i in INTERFACES),
        )

    def set_parameters(self, ds: ModuleType) -> None:
        from opentcad.physics import assemble

        assemble.set_parameters(ds, self.spec())

    def potential_phase(self, ds: ModuleType) -> None:
        from opentcad.physics import assemble

        assemble.potential_only(ds, self.spec())

    def dd_phase(self, ds: ModuleType) -> None:
        from opentcad.physics import assemble

        assemble.drift_diffusion(ds, self.spec())
        set_zero_jmin(ds)


BACKENDS = {"O": OriginalBackend, "N": CatalogBackend}


def set_zero_jmin(ds: ModuleType) -> None:
    """sweeps.py:63-65."""
    for region in SILICON_REGIONS:
        ds.set_parameter(device=DEVICE, region=region, name="jemin", value=0)
        ds.set_parameter(device=DEVICE, region=region, name="jhmin", value=0)


# backup/restore(mos90.py:357-383) ----------------------------------------------------------------------------


def save_backup(ds) -> dict:
    backup: dict = {"regions": {}, "biases": {}}
    for region in OXIDE_REGIONS:
        backup["regions"][region] = {"Potential": ds.get_node_model_values(device=DEVICE, region=region, name="Potential")}
    for region in SILICON_REGIONS:
        backup["regions"][region] = {
            name: ds.get_node_model_values(device=DEVICE, region=region, name=name) for name in ("Potential", "Electrons", "Holes")
        }
    for contact in BACKUP_BIASES:
        backup["biases"][bias_name(contact)] = ds.get_parameter(device=DEVICE, name=bias_name(contact))
    return backup


def restore_backup(ds, backup: dict) -> None:
    for region, solution_data in backup["regions"].items():
        for name, values in solution_data.items():
            ds.set_node_values(device=DEVICE, region=region, name=name, values=values)
    for contact_bias, value in backup["biases"].items():
        ds.set_parameter(device=DEVICE, name=contact_bias, value=value)


# 실행 ----------------------------------------------------------------------------------------------------


def assemble(ds: ModuleType, backend, src: Path) -> LogicalBias:
    """메쉬·도핑·전위 단계까지 만든다(첫 solve 전). 논리 바이어스 ds를 돌려준다."""
    create_mesh(ds, src)
    create_doping(ds, src)
    backend.set_parameters(ds)
    backend.potential_phase(ds)
    create_gate_region(ds)
    set_nitride_permittivity(ds)
    attach_oxide_contacts(ds)
    lds = LogicalBias(ds, backend.gate_shift)
    for contact in (*SILICON_CONTACTS, *OXIDE_CONTACTS):
        lds.set_parameter(device=DEVICE, name=bias_name(contact), value=0.0)
    return lds


def run(ds: ModuleType, backend, rec: Recorder, src: Path, path: str, *, after_dd=None) -> None:
    """sweeps.py:54-133의 solve 순서. ``rec``는 `LogicalBias`로 만든 Recorder다. ``after_dd(ds)``는 DD 조립 직후 한 번 부른다."""
    lds = rec.ds
    if not rec.solve(PHASE_PO, 1.0e-13, REL_ERROR, 30, label=PHASE_PO):
        return
    backend.dd_phase(ds)
    if after_dd is not None:
        after_dd(ds)
    if not rec.solve(PHASE_EQ, 1.0e30, REL_ERROR, 100, label=PHASE_EQ):
        return
    if not rec.solve(PHASE_EQ2, 1.0e30, REL_ERROR, 100, label=PHASE_EQ2):
        return

    gatebias = lds.get_parameter(device=DEVICE, name=bias_name("gate"))
    vgstart = VGRANGE[0]
    vgstep = (vgstart - gatebias) / 4.0
    if not rampbias(lds, DEVICE, "gate", vgstart, vgstep, 0.001, 25, REL_ERROR, 1e30, rec, PHASE_VG_START):
        return  # 원본은 여기서 예외로 멈춘다

    vgstep = (VGRANGE[1] - VGRANGE[0]) / (VGRANGE[2] - 1) / 4.0
    vgmax = PATHS[path]["vgmax"]
    backup = None
    for vd in PATHS[path]["vd"]:
        if backup:
            restore_backup(lds, backup)
            if not rec.solve(phase_restore(vd), 1.0e30, REL_ERROR, 100, label=phase_restore(vd)):
                return  # 원본은 여기서 예외로 멈춘다
            backup = None
        gatebias = lds.get_parameter(device=DEVICE, name=bias_name("gate"))
        if gatebias != vgstart:
            raise RuntimeError(f"Unexpected backup gate bias {gatebias} != {vgstart}")
        drainbias = lds.get_parameter(device=DEVICE, name=bias_name("drain"))
        vdstep = (vd - drainbias) / 4.0
        if not rampbias(lds, DEVICE, "drain", vd, vdstep, 0.01, 25, REL_ERROR, 1e30, rec, PHASE_DRAIN):
            return  # 원본은 여기서 예외로 멈춘다
        backup = save_backup(lds)
        rampbias(lds, DEVICE, "gate", vgmax, vgstep, 0.01, 25, REL_ERROR, 1e30, rec, phase_gate(vd))  # 실패면 다음 drain
