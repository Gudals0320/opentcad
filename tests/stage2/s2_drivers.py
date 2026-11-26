"""2단계 O/N 드라이버: 같은 메쉬·도핑·solve 순서를 O(DEVSIM 원본 함수)와 N(opentcad.physics.assemble)로 돌린다.

예제 스크립트는 import하지도 실행하지도 않는다(import하면 현재 폴더에 파일을 쓴다). 두 쪽이 다른 것은 물리를 만드는
`Backend` 둘뿐이고 메쉬, 도핑, solve 인자, 바이어스 순서는 이 모듈의 드라이버 함수 하나가 정한다.
이 모듈은 모듈 수준에서 devsim.python_packages도 opentcad.physics도 import하지 않는다(백엔드 메서드 안에서만).
하위 프로세스가 "O는 opentcad.physics를, N은 devsim.python_packages를 부르지 않았다"를 단언하기 때문이다.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) examples/diode/diode_common.py CreateMesh(44-56)·Create2DMesh(73-110)·
SetNetDoping(148-154)·InitialSolution(157-172)·DriftDiffusionInitialSolution(175-200), diode_1d.py(18-52), diode_2d.py(18-61),
Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 메쉬·도핑 호출은 그대로이고 함수가 ds를 첫 인자로 받는다. 모든 solve의 relative_error는 1e-12이고(예제는 1e-10),
absolute_error·maximum_iterations·바이어스 스텝은 예제 그대로다. solve는 info=True로 불러 수렴 실패를 예외 대신 기록한다.
출력용 호출(print_node_values, write_devices, PrintCurrents)은 하지 않는다.
유도 노트: 없음(수치 방법이 아니라 시험 하네스).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from types import ModuleType

from s2_harness import Recorder, bias_name, semiconductor_regions, snapshot_models

REL_ERROR = 1e-12  # 모든 solve(S2 기준, 예제는 1e-10 또는 1e-12)
MAX_ITER = 30
ABS_ERROR_POTENTIAL = 1.0
ABS_ERROR_DD = 1e10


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


_DIODE_MODELS = ("poisson", "continuity", "srh", "mobility.constant")
_DIODE_CONTACTS = (("top", "MyRegion", "ohmic"), ("bot", "MyRegion", "ohmic"))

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
}


class OriginalBackend:
    """O: 예제가 부르는 DEVSIM 원본 python_packages 함수를 예제 순서 그대로 부른다(영역 하나짜리 예제용)."""

    name = "O"

    def set_parameters(self, ds: ModuleType, setup: Setup) -> None:
        from devsim.python_packages.simple_physics import SetSiliconParameters

        for region, material in setup.regions:
            SetSiliconParameters(setup.device, region, 300)
            for name, value in setup.overrides.get(material, {}).items():
                ds.set_parameter(device=setup.device, region=region, name=name, value=value)

    def potential_phase(self, ds: ModuleType, setup: Setup) -> None:
        """diode_common.InitialSolution(157-172)."""
        from devsim.python_packages.model_create import CreateSolution
        from devsim.python_packages.simple_physics import (
            CreateSiliconPotentialOnly,
            CreateSiliconPotentialOnlyContact,
            GetContactBiasName,
        )

        device, region = setup.device, setup.regions[0][0]
        CreateSolution(device, region, "Potential")
        CreateSiliconPotentialOnly(device, region)
        for contact in ds.get_contact_list(device=device):
            ds.set_parameter(device=device, name=GetContactBiasName(contact), value=0.0)
            CreateSiliconPotentialOnlyContact(device, region, contact)

    def dd_phase(self, ds: ModuleType, setup: Setup) -> None:
        """diode_common.DriftDiffusionInitialSolution(175-200)."""
        from devsim.python_packages.model_create import CreateSolution
        from devsim.python_packages.simple_physics import CreateSiliconDriftDiffusion, CreateSiliconDriftDiffusionAtContact

        device, region = setup.device, setup.regions[0][0]
        CreateSolution(device, region, "Electrons")
        CreateSolution(device, region, "Holes")
        ds.set_node_values(device=device, region=region, name="Electrons", init_from="IntrinsicElectrons")
        ds.set_node_values(device=device, region=region, name="Holes", init_from="IntrinsicHoles")
        CreateSiliconDriftDiffusion(device, region)
        for contact in ds.get_contact_list(device=device):
            CreateSiliconDriftDiffusionAtContact(device, region, contact)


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
        from opentcad.physics import assemble

        assemble.drift_diffusion(ds, self._spec(setup))


BACKENDS = {"O": OriginalBackend, "N": CatalogBackend}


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


DRIVERS = {"diode_1d": run_diode_1d, "diode_2d": run_diode_2d}
PHASES = ("po", "eq", "top", "ext")  # --stop-after로 고를 수 있는 단계 이름
