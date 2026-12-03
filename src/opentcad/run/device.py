"""검증된 구조를 DEVSIM 소자로 조립한다(메쉬, 도핑, 재료 파라미터).

구조 파일을 물리 조립의 입력(``DeviceSpec``)으로 바꾸는 일도 여기서 한다. 방정식·노드 모델은 만들지 않는다.
식은 ``opentcad.physics.assemble``이 모델 카탈로그의 순서로 만든다(ARCH 경계).
메쉬 선 값과 전극 위치는 구조 파일의 내부 단위(cm)를 그대로 DEVSIM에 넣는다.

2D(D-6, D-7, D-22): 축 노드는 메셔 복제(``structure.geometry.axis_nodes``)가 낸 좌표이고, 노드마다 메쉬 선 하나를
(pos, ps = 다음 간격, ns = 앞 간격)으로 넘겨 DEVSIM이 그 좌표를 그대로 만들게 한다(반분 메쉬는 이 좌표를 이분한 것).
소자를 두께 ``AIR``의 공기 영역으로 두르고 전극을 영역과 공기 사이 선에 둔다(격자 바깥 경계 선의 전극은 만들어지지
않는다, ``tests/libs/test_devsim_2d.py``). DEVSIM은 전극을 못 만들어도 오류를 내지 않으므로 소자를 만든 뒤 영역·전극의
노드 수를 축 노드에서 계산한 예측과 대조한다. 맞닿은 절연체 쌍(``insulator_interfaces``)에도 전위 연속 계면을 만든다.
원통 좌표(``coordinates: cylindrical``)는 그 뒤 ``physics.cylindrical.apply``로 축대칭 적분을 걸고 ``_check_cylindrical``이
회전체 부피·회전면 넓이 항등식을 검사한다(cylindrical.md 식 1–4). 절연체 고정 전하(``charges``)는 전하 영역마다 노드 해
``FixedCharge``를 넣고 상자마다 총전하 항등식을 검사한다(``_set_fixed_charge``, fixed_charge.md 식 3).

Gmsh 경로(3D, 또는 2D의 ``mesh.mesher: gmsh``): 같은 축 노드로 ``structure.gmsh_mesh.write_msh``가 msh 2.2를 쓰고(3D는 z 폭
``z.width``를 ``z.n_layers``층으로 쌓은 Kuhn 사면체) DEVSIM ``create_gmsh_mesh``로 읽는다. 공기 영역은 없다(전극은 msh의
경계 요소다). 소자를 만든 뒤 노드 수와 box 방법 항등식(gmsh_mesh.md 식 (3))·전극 측도·음수 EdgeCouple을 검사한다.
도핑은 노드의 x·y로 정한다(3D 늘이기도 z 방향으로 균일하다).

3D 상자 모드(``Structure.box3d``, ``_build_box``): x·y·z 축 노드로 ``box_mesh``가 칸을 분류하고 Kuhn 6분할한 사면체를
``gmsh_mesh.write_box_msh``가 쓰며(gmsh_mesh.md 식 (4)), 읽기는 같은 DEVSIM 읽기 블록이다. DEVSIM은 사면체 면과 맞지 않는 전극·계면
삼각형을 조용히 버리므로(GmshLoader.cc 472-483) ``_check_box``가 영역 부피·노드 수, 전극 넓이, 계면 삼각형 수를 box_mesh와
구조 파일의 면 넓이에 대조한다. 도핑은 노드의 x·y·z로 정한다.
"""

from __future__ import annotations

import math
import types
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np

from opentcad.physics import assemble, cylindrical, poisson
from opentcad.physics.assemble import ContactSpec, DeviceSpec, InterfaceSpec, RegionSpec
from opentcad.physics.params import CONSTANTS, MATERIAL_CLASS, parse_overrides
from opentcad.structure import Structure, axis_nodes, gmsh_mesh, insulator_interfaces, interfaces, net_doping
from opentcad.structure.box_mesh import BoxMesh
from opentcad.structure.charge import charge_totals, charged_regions, node_charge_by_box
from opentcad.structure.geometry import LENGTH_REL_TOL, contact_faces, contact_region, region_boxes
from opentcad.structure.mesh import bisect, explicit_lines, snap

MESH = "mesh"
DEVICE = "device"
_LEFT = "left"
_RIGHT = "right"
MESHES = ("base", "bisect")
# 2D 소자를 두르는 공기 영역(D-6): 두께와 간격 1 nm, 이름은 구조 파일에서 예약이다.
AIR = 1e-7
AIR_REGION = "air"
_AXES = ("x", "y")
# Gmsh 메쉬 기하 검사(box 방법 항등식, 전극 측도)의 상대 허용치. 계획 실측의 Kuhn 사면체는 1e-15 수준이다.
GEOMETRY_REL_TOL = 1e-9


@dataclass(frozen=True)
class DeviceInfo:
    """조립한 소자의 DEVSIM 이름. ``regions``는 구조 파일 순서(공기 영역 제외), ``contacts``는 구조 파일 순서(I-V 열 순서)다."""

    device: str
    regions: list[str]
    semiconductors: list[str]
    contacts: list[str]
    contact_regions: dict[str, str]
    contact_types: dict[str, str]
    coordinates: str = "cartesian"
    # 기하 검사 값. 원통(``_check_cylindrical``): region_volume·contact_area·interface_area(상대 오차), node_volume_max, max_rel.
    # 고정 전하가 있으면(직교도) charge_total(``_set_fixed_charge``). 둘 다 없으면 None이다.
    geometry_check: dict | None = None
    # 0이 아닌 conc 전하 상자가 있는 영역: mesh.npz가 FixedCharge를 쓴다(format.md)
    fixed_charge_regions: tuple[str, ...] = ()


def structure_spec(structure: Structure) -> DeviceSpec:
    """구조의 물리 조립 명세. 켠 모델과 파라미터 덮어쓰기는 구조 파일의 ``physics``에서 온다."""
    overrides = parse_overrides(structure.physics.params or {})[0]
    if structure.dimension == 1:
        region = structure.regions[0]
        return DeviceSpec(
            device=DEVICE,
            dimension=1,
            models=tuple(structure.physics.models),
            regions=(RegionSpec(region.name, region.material),),
            contacts=tuple(ContactSpec(c.name, region.name, c.type) for c in structure.contacts),
            temperature=structure.temperature,
            overrides=overrides,
        )
    return DeviceSpec(
        device=DEVICE,
        dimension=structure.dimension,
        models=tuple(structure.physics.models),
        regions=tuple(RegionSpec(r.name, r.material) for r in structure.regions),
        contacts=tuple(ContactSpec(c.name, contact_region(structure, c), c.type) for c in structure.contacts),
        interfaces=(
            *(InterfaceSpec(name, "semiconductor_insulator") for name, _, _ in interfaces(structure)),
            *(InterfaceSpec(name, "insulator_insulator") for name, _, _ in insulator_interfaces(structure)),
        ),
        temperature=structure.temperature,
        overrides=overrides,
        coordinates=structure.coordinates,
        charged_regions=charged_regions(structure),
    )


def uses_gmsh(structure: Structure) -> bool:
    """Gmsh 메쉬 경로인가: 3D는 늘, 2D는 ``mesh.mesher``가 ``gmsh``일 때."""
    return structure.dimension == 3 or (structure.dimension == 2 and structure.mesh.mesher == "gmsh")


def build_device(
    ds: types.ModuleType, structure: Structure, spec: DeviceSpec, *, mesh: str = "base", msh_path: Path | None = None
) -> DeviceInfo:
    """구조로 DEVSIM 소자를 만들고 도핑과 재료 파라미터를 넣는다. ``mesh``가 ``bisect``이면 축 노드를 이분한다(2D·3D).

    Gmsh 경로(``uses_gmsh``)는 ``msh_path``에 msh 파일을 쓰고 읽으므로 그 경로가 있어야 한다.
    """
    if mesh not in MESHES:
        raise ValueError(f"mesh는 {MESHES} 중 하나여야 한다: {mesh!r}")
    if uses_gmsh(structure):
        if msh_path is None:
            raise ValueError("Gmsh 메쉬 경로는 msh_path가 필요하다")
        return _build_gmsh(ds, structure, spec, mesh, Path(msh_path))
    if structure.dimension == 2:
        return _build_2d(ds, structure, spec, mesh)
    if mesh != "base":
        raise ValueError(f"1D는 기준 메쉬만 지원한다: mesh={mesh!r}")
    lines = structure.mesh.x
    region = structure.regions[0]
    ds.create_1d_mesh(mesh=MESH)
    for i, line in enumerate(lines):
        tag = _LEFT if i == 0 else _RIGHT if i == len(lines) - 1 else ""
        ds.add_1d_mesh_line(mesh=MESH, pos=line.at, ps=line.spacing, tag=tag)
    for contact in structure.contacts:
        at_left = math.isclose(contact.x, lines[0].at, rel_tol=1e-9, abs_tol=1e-12)
        ds.add_1d_contact(mesh=MESH, name=contact.name, tag=_LEFT if at_left else _RIGHT, material="metal")
    ds.add_1d_region(mesh=MESH, material=region.material, region=region.name, tag1=_LEFT, tag2=_RIGHT)
    ds.finalize_mesh(mesh=MESH)
    ds.create_device(mesh=MESH, device=DEVICE)

    x = np.asarray(ds.get_node_model_values(device=DEVICE, region=region.name, name="x"))
    donors, acceptors = net_doping(structure, region.name, x)
    assemble.set_doping(ds, DEVICE, region.name, donors, acceptors)
    assemble.set_parameters(ds, spec)
    return DeviceInfo(
        DEVICE,
        [region.name],
        [region.name],
        [c.name for c in structure.contacts],
        {c.name: region.name for c in structure.contacts},
        {c.name: c.type for c in structure.contacts},
    )


class _Grid:
    """축 노드와 소자 상자(2D·3D 늘이기는 x·y, 3D 상자 모드는 x·y·z). 구조의 끝점을 노드 float로 맞추고(``snap``,
    D-5) 구간 안 노드 수를 센다."""

    def __init__(self, structure: Structure, mesh: str) -> None:
        nodes = axis_nodes(structure)
        self.nodes = {axis: bisect(n) for axis, n in nodes.items()} if mesh == "bisect" else nodes
        self.axes = tuple(nodes)
        if structure.box3d:
            boxes = [box for _, box in region_boxes(structure)]
        else:
            boxes = [(r.x, r.y) for r in structure.regions]
        lo = {axis: min(box[a][0] for box in boxes) for a, axis in enumerate(self.axes)}
        hi = {axis: max(box[a][1] for box in boxes) for a, axis in enumerate(self.axes)}
        self.tol = LENGTH_REL_TOL * max(hi[axis] - lo[axis] for axis in self.axes)
        self.lo = {axis: self.snap(axis, lo[axis]) for axis in self.axes}
        self.hi = {axis: self.snap(axis, hi[axis]) for axis in self.axes}

    def snap(self, axis: str, value: float) -> float:
        return snap(value, self.nodes[axis], self.tol)

    def span(self, axis: str, interval: tuple[float, float]) -> tuple[float, float]:
        return self.snap(axis, interval[0]), self.snap(axis, interval[1])

    def count(self, axis: str, interval: tuple[float, float]) -> int:
        lo, hi = self.span(axis, interval)
        nodes = self.nodes[axis]
        return int(np.count_nonzero((nodes >= lo) & (nodes <= hi)))


def _build_2d(ds: types.ModuleType, structure: Structure, spec: DeviceSpec, mesh: str) -> DeviceInfo:
    if any(r.name == AIR_REGION for r in structure.regions):
        raise ValueError(f"영역 이름 '{AIR_REGION}'은 예약이다(실행이 소자를 두르는 공기 영역의 이름)")
    grid = _Grid(structure, mesh)
    contact_regions = {c.name: c.region for c in spec.contacts}

    ds.create_2d_mesh(mesh=MESH)
    for axis in _AXES:
        nodes = grid.nodes[axis]
        lines = explicit_lines(nodes)
        lines[0] = (lines[0][0], lines[0][1], AIR)
        lines[-1] = (lines[-1][0], AIR, lines[-1][2])
        lines = [(float(nodes[0]) - AIR, AIR, AIR), *lines, (float(nodes[-1]) + AIR, AIR, AIR)]
        for pos, ps, ns in lines:
            ds.add_2d_mesh_line(mesh=MESH, dir=axis, pos=pos, ps=ps, ns=ns)
    # 격자 전체를 공기로 채운 뒤 구조의 영역을 구조 파일 순서로 덮어쓴다(tests/libs/_cases.py mos_2d와 같은 방식).
    ds.add_2d_region(mesh=MESH, material="Air", region=AIR_REGION)
    for r in structure.regions:
        (xl, xh), (yl, yh) = grid.span("x", r.x), grid.span("y", r.y)
        ds.add_2d_region(mesh=MESH, material=r.material, region=r.name, xl=xl, xh=xh, yl=yl, yh=yh)
    for c in structure.contacts:
        bounds = {}
        for axis in _AXES:
            value = getattr(c, axis)
            if isinstance(value, tuple):
                lo, hi = grid.span(axis, value)
                # 구간 끝이 소자 상자 끝이면 공기 두께만큼 밖으로 늘려 모서리 노드까지 잡는다(D-6).
                lo -= AIR if lo == grid.lo[axis] else 0.0
                hi += AIR if hi == grid.hi[axis] else 0.0
            else:
                lo = hi = grid.snap(axis, value)
            bounds[f"{axis}l"], bounds[f"{axis}h"] = lo, hi
        ds.add_2d_contact(mesh=MESH, name=c.name, region=contact_regions[c.name], material="metal", **bounds)
    for name, region0, region1 in (*interfaces(structure), *insulator_interfaces(structure)):
        ds.add_2d_interface(mesh=MESH, name=name, region0=region0, region1=region1)
    ds.finalize_mesh(mesh=MESH)
    ds.create_device(mesh=MESH, device=DEVICE)

    _check_nodes(ds, structure, grid, contact_regions)
    if structure.coordinates != "cylindrical":
        return _finish(ds, structure, spec, contact_regions)
    cylindrical.apply(ds, DEVICE, [r.name for r in structure.regions])
    geometry = _check_cylindrical(ds, structure, grid, contact_regions)
    info = _finish(ds, structure, spec, contact_regions)
    return replace(info, geometry_check={**geometry, **(info.geometry_check or {})})


def _finish(ds: types.ModuleType, structure: Structure, spec: DeviceSpec, contact_regions: dict[str, str]) -> DeviceInfo:
    """2D·3D 공통: 반도체 영역의 노드 좌표로 도핑을, 전하 영역에 고정 전하를 넣고 재료 파라미터를 넣는다.

    3D는 z도 넘긴다(상자 모드만 쓴다, 늘이기는 z 무관). 전하가 있으면 ``geometry_check``에 charge_total만 담는다.
    """
    semiconductors = [r.name for r in structure.regions if MATERIAL_CLASS.get(r.material) == assemble.SEMICONDUCTOR]
    axes = (*_AXES, "z") if structure.dimension == 3 else _AXES
    for region in semiconductors:
        coords = (np.asarray(ds.get_node_model_values(device=DEVICE, region=region, name=a)) for a in axes)
        donors, acceptors = net_doping(structure, region, *coords)
        assemble.set_doping(ds, DEVICE, region, donors, acceptors)
    charge_total = _set_fixed_charge(ds, structure)
    assemble.set_parameters(ds, spec)
    return DeviceInfo(
        DEVICE,
        [r.name for r in structure.regions],
        semiconductors,
        [c.name for c in structure.contacts],
        contact_regions,
        {c.name: c.type for c in structure.contacts},
        structure.coordinates,
        {"charge_total": charge_total} if charge_total else None,
        tuple(dict.fromkeys(c.region for c in structure.charges or () if c.conc != 0.0)),
    )


def _set_fixed_charge(ds: types.ModuleType, structure: Structure) -> dict[str, float]:
    """전하 영역마다 노드 해 ``FixedCharge``(cm^-3, conc 0이면 0 배열)를 넣고 상자마다 총전하 항등식을 본다(fixed_charge.md 식 3).

    값은 상자마다 Σ q·N_i·V_i / (q·conc·V_상자) − 1(V_i는 실제 적분에 쓰는 노드 부피: 원통 Pappus, 직교 NodeVolume),
    conc 0 상자는 |Σ q·N_i·V_i|다. 상대 ``GEOMETRY_REL_TOL``을 넘거나 conc 0 상자의 합이 0이 아니면 RuntimeError. 전하가 없으면 빈 dict.
    """
    q = CONSTANTS["q"].value
    expected = charge_totals(structure)
    volume_model = cylindrical.NODE_VOLUME if structure.coordinates == "cylindrical" else "NodeVolume"
    out: dict[str, float] = {}
    for region in charged_regions(structure):
        x, y = (np.asarray(ds.get_node_model_values(device=DEVICE, region=region, name=a)) for a in _AXES)
        by_box = node_charge_by_box(structure, region, x, y)
        values = sum(by_box.values(), np.zeros(len(x)))
        ds.node_solution(device=DEVICE, region=region, name=poisson.FIXED_CHARGE)
        ds.set_node_values(device=DEVICE, region=region, name=poisson.FIXED_CHARGE, values=[float(v) for v in values])
        volume = np.asarray(ds.get_node_model_values(device=DEVICE, region=region, name=volume_model))
        for key, conc in by_box.items():
            total = q * float(np.sum(conc * volume))
            if expected[key] == 0.0:
                rel, holds = abs(total), total == 0.0
            else:
                rel = total / expected[key] - 1.0
                holds = abs(rel) <= GEOMETRY_REL_TOL
            if not holds:
                raise RuntimeError(
                    f"전하 상자 '{key}'(영역 '{region}')의 Σ q·N_i·V_i {total!r}이 q·conc·V_상자 {expected[key]!r}와 다르다: "
                    "fixed_charge.md 식 3을 본다"
                )
            out[key] = rel
    return out


def _build_gmsh(ds: types.ModuleType, structure: Structure, spec: DeviceSpec, mesh: str, msh_path: Path) -> DeviceInfo:
    if structure.box3d:
        return _build_box(ds, structure, spec, mesh, msh_path)
    grid = _Grid(structure, mesh)
    three_d = structure.dimension == 3
    width = structure.z.width if three_d else None
    layers = structure.z.n_layers if three_d else None
    gmsh_mesh.write_msh(structure, grid.nodes, msh_path, width=width, layers=layers)
    contact_regions = {c.name: c.region for c in spec.contacts}
    _read_gmsh(ds, structure, msh_path, contact_regions)
    _check_gmsh(ds, structure, grid, contact_regions, width, layers)
    return _finish(ds, structure, spec, contact_regions)


def _build_box(ds: types.ModuleType, structure: Structure, spec: DeviceSpec, mesh: str, msh_path: Path) -> DeviceInfo:
    """3D 상자 모드: box_mesh 사면체를 msh로 쓰고 읽어 ``_check_box``로 검사한다."""
    grid = _Grid(structure, mesh)
    box = gmsh_mesh.box_mesh_of(structure, grid.nodes)
    gmsh_mesh.write_box_msh(structure, grid.nodes, msh_path, mesh=box)
    contact_regions = {c.name: c.region for c in spec.contacts}
    _read_gmsh(ds, structure, msh_path, contact_regions)
    _check_box(ds, structure, grid, box, contact_regions)
    return _finish(ds, structure, spec, contact_regions)


def _read_gmsh(ds: types.ModuleType, structure: Structure, msh_path: Path, contact_regions: dict[str, str]) -> None:
    """msh 파일을 DEVSIM 소자로 읽는다: 물리 이름 = 영역·전극·계면 이름(늘이기·상자 공용)."""
    ds.create_gmsh_mesh(mesh=MESH, file=str(msh_path))
    for r in structure.regions:
        ds.add_gmsh_region(mesh=MESH, gmsh_name=r.name, region=r.name, material=r.material)
    for c in structure.contacts:
        ds.add_gmsh_contact(mesh=MESH, gmsh_name=c.name, region=contact_regions[c.name], name=c.name, material="metal")
    for name, semiconductor, insulator in interfaces(structure):
        ds.add_gmsh_interface(mesh=MESH, gmsh_name=name, region0=semiconductor, region1=insulator, name=name)
    ds.finalize_mesh(mesh=MESH)
    ds.create_device(mesh=MESH, device=DEVICE)


def check_region_geometry(region: str, node_volume: np.ndarray, edge_couple: np.ndarray, box_volume: float) -> None:
    """영역 하나의 box 방법 항등식(gmsh_mesh.md 식 (3)): Σ NodeVolume = 상자 부피(2D 넓이) 상대 ``GEOMETRY_REL_TOL``,
    min EdgeCouple ≥ 0, 모든 EdgeCouple 유한(NaN은 'min < 0'을 통과한다). 어기면 RuntimeError(위치·값).
    NodeVolume의 NaN·inf는 합의 비가 1 검사에서 걸러진다."""
    ratio = float(np.sum(node_volume)) / box_volume
    if not abs(ratio - 1.0) <= GEOMETRY_REL_TOL:
        raise RuntimeError(
            f"영역 '{region}'의 box 부피 합이 상자 부피와 다르다(비 {ratio!r}): 사면체 분할을 본다(gmsh_mesh.md 식 3)"
        )
    if not np.all(np.isfinite(edge_couple)):
        bad = edge_couple[~np.isfinite(edge_couple)]
        raise RuntimeError(
            f"영역 '{region}'의 EdgeCouple이 유한하지 않다({len(bad)}개, 첫 값 {float(bad[0])!r}): 사면체 분할을 본다(gmsh_mesh.md 식 3)"
        )
    smallest = float(np.min(edge_couple)) if len(edge_couple) else 0.0
    if smallest < 0.0:
        raise RuntimeError(f"영역 '{region}'에 음수 EdgeCouple이 있다(최솟값 {smallest!r}): 사면체 분할을 본다(gmsh_mesh.md 식 3)")


def check_contact_measure(contact: str, measure: float, expected: float) -> None:
    """전극 하나의 측도: 전극 노드의 Σ ContactSurfaceArea = 구간 길이(3D는 × W) 상대 ``GEOMETRY_REL_TOL``."""
    ratio = measure / expected
    if not abs(ratio - 1.0) <= GEOMETRY_REL_TOL:
        raise RuntimeError(
            f"전극 '{contact}'의 ContactSurfaceArea 합 {measure!r}이 구간 측도 {expected!r}와 다르다(비 {ratio!r}): "
            "전극 경계 요소를 본다(gmsh_mesh.md 식 2)"
        )


def _check_gmsh(
    ds: types.ModuleType,
    structure: Structure,
    grid: _Grid,
    contact_regions: dict[str, str],
    width: float | None,
    layers: int | None,
) -> None:
    """Gmsh 소자 검사: 영역 노드 수 = x 수 × y 수(× (layers+1)), 전극 노드 수 = 구간 노드 수(× (layers+1)),
    전극 측도, 영역마다 box 방법 항등식과 음수 EdgeCouple 없음.

    ContactSurfaceArea는 영역의 노드 모델이고 그 영역의 모든 전극 몫이 섞여 있어 그 전극 요소의 노드만 더한다.
    """
    z_nodes = 1 if layers is None else layers + 1
    depth = 1.0 if width is None else width
    for r in structure.regions:
        n = len(ds.get_node_model_values(device=DEVICE, region=r.name, name="x"))
        expected = grid.count("x", r.x) * grid.count("y", r.y) * z_nodes
        if n != expected:
            raise RuntimeError(f"영역 '{r.name}'의 메쉬 노드 수 {n}이 예측 {expected}와 다르다")
        (xl, xh), (yl, yh) = grid.span("x", r.x), grid.span("y", r.y)
        node_volume = np.asarray(ds.get_node_model_values(device=DEVICE, region=r.name, name="NodeVolume"))
        edge_couple = np.asarray(ds.get_edge_model_values(device=DEVICE, region=r.name, name="EdgeCouple"))
        check_region_geometry(r.name, node_volume, edge_couple, (xh - xl) * (yh - yl) * depth)
    made = set(ds.get_contact_list(device=DEVICE))
    for c in structure.contacts:
        if c.name not in made:
            raise RuntimeError(f"전극 '{c.name}'가 메쉬에 없다")
        region = contact_regions[c.name]
        axis = "x" if isinstance(c.x, tuple) else "y"
        elements = ds.get_element_node_list(device=DEVICE, region=region, contact=c.name)
        found = sorted({n for element in elements for n in element})
        expected = grid.count(axis, getattr(c, axis)) * z_nodes
        if len(found) != expected:
            raise RuntimeError(f"전극 '{c.name}'가 메쉬 노드를 잡지 못했다: 노드 {len(found)}개, 예측 {expected}개")
        area = np.asarray(ds.get_node_model_values(device=DEVICE, region=region, name="ContactSurfaceArea"))
        lo, hi = grid.span(axis, getattr(c, axis))
        check_contact_measure(c.name, float(area[found].sum()), (hi - lo) * depth)


def _check_box(
    ds: types.ModuleType, structure: Structure, grid: _Grid, box: BoxMesh, contact_regions: dict[str, str]
) -> None:
    """3D 상자 모드 소자 검사. 어기면 RuntimeError(위치·값).

    - 영역마다 노드 수 = box_mesh 영역 노드 수, box 방법 항등식(기대 부피 = box_mesh 영역 부피, gmsh_mesh.md 식 (3)·(5)).
    - 전극마다 측도 = 구조 파일 면 사각형 넓이의 합(축 노드에 맞춘 끝점). box_mesh는 그 영역이 없는 면을, DEVSIM은
      사면체 면과 맞지 않는 삼각형을 조용히 버리므로 box_mesh 넓이가 아니라 면 넓이와 대조한다.
    - 계면마다 양쪽 영역에서 읽힌 삼각형 수 = box_mesh 계면 삼각형 수.
    전극과 계면이 노드를 공유하는 것(FinFET source 면과 Si/BOX 계면의 모서리)은 막지 않는다.
    """
    for k, r in enumerate(structure.regions):
        n = len(ds.get_node_model_values(device=DEVICE, region=r.name, name="x"))
        if n != box.region_nodes[k]:
            raise RuntimeError(f"영역 '{r.name}'의 메쉬 노드 수 {n}이 예측 {box.region_nodes[k]}와 다르다")
        node_volume = np.asarray(ds.get_node_model_values(device=DEVICE, region=r.name, name="NodeVolume"))
        edge_couple = np.asarray(ds.get_edge_model_values(device=DEVICE, region=r.name, name="EdgeCouple"))
        check_region_geometry(r.name, node_volume, edge_couple, box.region_volume[k])
    made = set(ds.get_contact_list(device=DEVICE))
    for c in structure.contacts:
        if c.name not in made:
            raise RuntimeError(f"전극 '{c.name}'가 메쉬에 없다")
        region = contact_regions[c.name]
        elements = ds.get_element_node_list(device=DEVICE, region=region, contact=c.name)
        found = sorted({n for element in elements for n in element})
        area = np.asarray(ds.get_node_model_values(device=DEVICE, region=region, name="ContactSurfaceArea"))
        expected = 0.0
        for axis, _, rect in contact_faces(c):
            sides = [grid.span(name, rect[a]) for a, name in enumerate(grid.axes) if a != axis]
            expected += (sides[0][1] - sides[0][0]) * (sides[1][1] - sides[1][0])
        check_contact_measure(c.name, float(area[found].sum()), expected)
    index = {r.name: k for k, r in enumerate(structure.regions)}
    made = set(ds.get_interface_list(device=DEVICE))
    for name, semiconductor, insulator in interfaces(structure):
        expected = len(box.interface(index[semiconductor], index[insulator])[0])
        if name not in made:
            raise RuntimeError(f"계면 '{name}'이 메쉬에 없다(예측 삼각형 {expected}개)")
        for region in (semiconductor, insulator):
            n = len(ds.get_element_node_list(device=DEVICE, region=region, interface=name))
            if n != expected:
                raise RuntimeError(
                    f"계면 '{name}'의 영역 '{region}' 쪽 삼각형 {n}개가 예측 {expected}개와 다르다: "
                    "사면체 면과 맞지 않는 삼각형을 DEVSIM이 버렸다(gmsh_mesh.md 식 4)"
                )


def _check_nodes(ds: types.ModuleType, structure: Structure, grid: _Grid, contact_regions: dict[str, str]) -> None:
    """D-7: 영역 노드 수 = 상자 안 x 노드 수 × y 노드 수, 전극 노드 수 = 구간 안 노드 수, 전극 노드의 구간 축 범위 = 구조 파일 구간."""
    for r in structure.regions:
        n = len(ds.get_node_model_values(device=DEVICE, region=r.name, name="x"))
        expected = grid.count("x", r.x) * grid.count("y", r.y)
        if n != expected:
            raise RuntimeError(f"영역 '{r.name}'의 메쉬 노드 수 {n}이 예측 {expected}와 다르다")
    made = set(ds.get_contact_list(device=DEVICE))
    for c in structure.contacts:
        region = contact_regions[c.name]
        axis = "x" if isinstance(c.x, tuple) else "y"
        interval = getattr(c, axis)
        expected = grid.count(axis, interval)
        found: list[int] = []
        if c.name in made:
            elements = ds.get_element_node_list(device=DEVICE, region=region, contact=c.name)
            found = list(dict.fromkeys(n for element in elements for n in element))
        reason = None
        if len(found) != expected:
            reason = f"노드 {len(found)}개, 예측 {expected}개"
        else:
            coords = np.asarray(ds.get_node_model_values(device=DEVICE, region=region, name=axis))[found]
            lo, hi = float(coords.min()), float(coords.max())
            if abs(lo - interval[0]) > grid.tol or abs(hi - interval[1]) > grid.tol:
                reason = f"{axis} 범위 [{lo!r}, {hi!r}]가 구조 파일 구간 [{interval[0]!r}, {interval[1]!r}]와 다르다"
        if reason is not None:
            raise RuntimeError(f"전극 '{c.name}'가 메쉬 노드를 잡지 못했다: {reason}")


def _geometry_rel(where: str, measure: str, value: float, expected: float, equation: str) -> float:
    """원통 기하 항등식 하나: 상대 오차 value/expected − 1. 절댓값이 ``GEOMETRY_REL_TOL``을 넘으면 RuntimeError(위치·값)."""
    ratio = value / expected
    if not abs(ratio - 1.0) <= GEOMETRY_REL_TOL:
        raise RuntimeError(
            f"{where}의 {measure} {value!r}이 기대값 {expected!r}와 다르다(비 {ratio!r}): cylindrical.md {equation}를 본다"
        )
    return ratio - 1.0


def _check_cylindrical(ds: types.ModuleType, structure: Structure, grid: _Grid, contact_regions: dict[str, str]) -> dict:
    """원통 소자 기하 검사(SM1-2, cylindrical.md 식 1–4). 값은 영역 파라미터(node_volume_model 등)가 가리키는 모델에서 읽는다.

    - 영역마다 Σ 노드 부피 = 회전체 부피(식 1·2), 노드마다 중점 사각형 회전체 부피와의 최대 상대 차(식 2),
      EdgeCouple 유한·음수 없음(식 3).
    - 전극마다 Σ SurfaceArea(그 전극 요소 노드) = 회전면 넓이(수평 π(r₂ − r₁)(r₂ + r₁), 수직 2π·r·Δz, 식 4).
    - 계면마다 양쪽 영역에서 Σ SurfaceArea(그 계면 요소 노드) = 그 노드 구간의 회전면 넓이(식 4: 전극 모서리 노드는
      계면에서 빠진다).
    어기면 RuntimeError, 아니면 상대 오차 표를 돌려준다.
    """

    def values(region: str, parameter: str) -> np.ndarray:
        model = ds.get_parameter(device=DEVICE, region=region, name=parameter)
        read = ds.get_edge_model_values if parameter == "edge_couple_model" else ds.get_node_model_values
        return np.asarray(read(device=DEVICE, region=region, name=model))

    def coords(region: str) -> tuple[np.ndarray, np.ndarray]:
        return tuple(np.asarray(ds.get_node_model_values(device=DEVICE, region=region, name=a)) for a in _AXES)

    def nodes_of(region: str, **where: str) -> list[int]:
        return sorted({n for element in ds.get_element_node_list(device=DEVICE, region=region, **where) for n in element})

    out: dict = {"region_volume": {}, "contact_area": {}, "interface_area": {}}
    node_max = 0.0
    for r in structure.regions:
        volume = values(r.name, "node_volume_model")
        expected = cylindrical.revolved_volume(grid.span("x", r.x), grid.span("y", r.y))
        out["region_volume"][r.name] = _geometry_rel(f"영역 '{r.name}'", "Σ 노드 부피", float(volume.sum()), expected, "식 2")
        node_max = max(node_max, float(np.max(np.abs(volume / cylindrical.midpoint_box_volume(*coords(r.name)) - 1.0))))
        couple = values(r.name, "edge_couple_model")
        if not (np.all(np.isfinite(couple)) and np.all(couple >= 0.0)):
            bad = couple[~(np.isfinite(couple) & (couple >= 0.0))]
            raise RuntimeError(
                f"영역 '{r.name}'의 EdgeCouple에 유한하지 않거나 음수인 값이 있다({len(bad)}개, 첫 값 {float(bad[0])!r}): cylindrical.md 식 3을 본다"
            )
    if not node_max <= GEOMETRY_REL_TOL:
        raise RuntimeError(f"노드 부피가 중점 사각형 회전체 부피와 최대 상대 {node_max!r} 다르다: cylindrical.md 식 2를 본다")
    for c in structure.contacts:
        region = contact_regions[c.name]
        found = nodes_of(region, contact=c.name)
        if isinstance(c.x, tuple):
            expected = cylindrical.annulus_area(grid.span("x", c.x))
        else:
            expected = cylindrical.cylinder_area(grid.snap("x", c.x), grid.span("y", c.y))
        area = float(values(region, "surface_area_model")[found].sum())
        out["contact_area"][c.name] = _geometry_rel(f"전극 '{c.name}'", "Σ SurfaceArea", area, expected, "식 4")
    for name, region0, region1 in (*interfaces(structure), *insulator_interfaces(structure)):
        for region in (region0, region1):
            found = nodes_of(region, interface=name)
            x, y = (axis[found] for axis in coords(region))
            if np.ptp(x) <= grid.tol:  # 수직 계면(r 고정)
                expected = cylindrical.cylinder_area(float(x[0]), (float(y.min()), float(y.max())))
            else:
                expected = cylindrical.annulus_area((float(x.min()), float(x.max())))
            area = float(values(region, "surface_area_model")[found].sum())
            out["interface_area"][f"{name}@{region}"] = _geometry_rel(
                f"계면 '{name}'의 영역 '{region}' 쪽", "Σ SurfaceArea", area, expected, "식 4"
            )
    out["node_volume_max"] = node_max
    out["max_rel"] = max(
        node_max, *(abs(v) for key in ("region_volume", "contact_area", "interface_area") for v in out[key].values())
    )
    return out
