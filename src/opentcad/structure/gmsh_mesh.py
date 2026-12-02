"""2D 구조의 단면을 Gmsh transfinite "Right"로 메쉬하고, 2D 삼각형 또는 z로 쌓은 Kuhn 순서 사면체를 msh 2.2로 쓴다.

3D 상자 모드(``Structure.box3d``)는 Gmsh로 메쉬하지 않는다: ``box_mesh.build``의 Kuhn 6분할 사면체(식 (4))와 면 삼각형을
같은 discrete 엔티티·물리 이름 규칙으로 쓴다(``write_box_msh``).

유도 노트: gmsh_mesh.md(식 (1) 텐서 단면과 "Right" 대각선, 식 (2) Kuhn 순서, 식 (3) box 방법 항등식).
시제품: .omo/records/m5-plan/proto3d.py ``build_msh``·``_kuhn``(계획 단계 실측, 커밋하지 않은 기록)과 같은 절차다.

Gmsh 4.15.2 API 사용:
- 단면: ``gmsh.model.geo``의 ``addPoint``·``addLine``·``addCurveLoop``·``addPlaneSurface``와
  ``geo.mesh.setTransfiniteCurve``·``geo.mesh.setTransfiniteSurface``(첫 ``geo.synchronize`` 전에 불러야 남는다),
  ``gmsh.model.mesh.generate(2)``, ``gmsh.model.mesh.getNodes``·``getElements``.
- 출력: 새 모델에 ``gmsh.model.addDiscreteEntity``, ``gmsh.model.mesh.addNodes``·``addElementsByType``,
  ``gmsh.model.addPhysicalGroup``·``setPhysicalName``, ``Mesh.MshFileVersion 2.2``·``Mesh.ScalingFactor 1e-4``, ``gmsh.write``.

Gmsh 안의 길이는 µm(cm × 1e4)이고 파일 좌표는 cm다. ``import gmsh``는 무거워 함수 안에서 한다.
devsim을 import하지 않는다.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from opentcad.structure import box_mesh
from opentcad.structure.box_mesh import BoxMesh
from opentcad.structure.geometry import (
    LENGTH_REL_TOL,
    Segment,
    contact_faces,
    contact_region,
    interfaces,
    overlap,
    region_boxes,
    segment_of,
)
from opentcad.structure.mesh import snap
from opentcad.structure.schema import Structure

UM_PER_CM = 1e4
_AXES = ("x", "y")
_TRIANGLE, _LINE, _TETRAHEDRON = 2, 1, 4  # Gmsh 요소 type 번호

IJ = tuple[int, int]  # (x 축 노드 번호 i, y 축 노드 번호 j)


@dataclass(frozen=True)
class MshInfo:
    """쓴 msh의 크기. ``n_region_elements``는 영역 요소(2D 삼각형, 3D 사면체) 수의 합, 전극·계면 요소는 세지 않는다."""

    n_nodes: int
    region_nodes: dict[str, int]
    contact_nodes: dict[str, int]
    n_region_elements: int


def write_msh(
    structure: Structure,
    nodes: dict[str, np.ndarray],
    path: Path,
    *,
    width: float | None = None,
    layers: int | None = None,
) -> MshInfo:
    """구조 단면을 msh 2.2로 쓴다. width(cm)·layers가 둘 다 None이면 2D, 둘 다 있으면 z로 쌓은 3D다.

    ``nodes``는 축 이름 → 축 노드 좌표(cm, ``axis_nodes`` 또는 그 ``bisect``)다. 같은 입력이면 파일 바이트가 같다.
    """
    if (width is None) != (layers is None):
        raise ValueError("width와 layers는 둘 다 주거나(3D) 둘 다 빼야(2D) 한다")
    if layers is not None and (layers < 1 or not width > 0):
        raise ValueError(f"layers는 1 이상, width는 양수여야 한다: layers={layers!r}, width={width!r}")

    def fill(gmsh) -> MshInfo:
        triangles = _cross_section(gmsh, structure, nodes)
        gmsh.model.remove()
        gmsh.model.add("opentcad")
        return _write_elements(gmsh, structure, nodes, triangles, width, layers)

    return _gmsh_write(fill, path)


def box_mesh_of(structure: Structure, nodes: dict[str, np.ndarray]) -> BoxMesh:
    """3D 상자 모드 구조의 칸 분류와 Kuhn 사면체(``box_mesh.build``, 식 (4)). 영역 번호는 구조 파일의 영역 순서다."""
    boxes = [(k, *box) for k, box in region_boxes(structure)]
    return box_mesh.build(nodes["x"], nodes["y"], nodes["z"], boxes)


def write_box_msh(
    structure: Structure, nodes: dict[str, np.ndarray], path: Path, *, mesh: BoxMesh | None = None
) -> MshInfo:
    """3D 상자 모드 구조를 msh 2.2로 쓴다. ``nodes``는 축 이름(x·y·z) → 축 노드 좌표(cm)다.

    ``mesh``는 같은 ``nodes``로 만든 ``box_mesh_of`` 결과이고(호출자가 기하 검사에 다시 쓰려고 넘긴다), 없으면 여기서 만든다.
    물리 이름은 늘이기와 같다: 영역 이름(사면체), 전극 이름(그 전극이 놓인 영역의 경계 면 삼각형), 계면 ``<반도체>_<절연체>``
    (두 영역 칸이 마주한 면 삼각형). 면 삼각형은 칸 면의 최소–최대 대각선이라 이웃 사면체의 면과 같다(식 (4)).
    같은 입력이면 파일 바이트가 같다.
    """
    if mesh is None:
        mesh = box_mesh_of(structure, nodes)
    return _gmsh_write(lambda gmsh: _write_box(gmsh, structure, mesh), path)


def _gmsh_write(fill, path: Path) -> MshInfo:
    """Gmsh를 열고 ``fill(gmsh)``로 모델을 채운 뒤 msh 2.2(µm → cm 배율)로 쓰고 닫는다."""
    import gmsh

    gmsh.initialize(readConfigFiles=False)  # 사용자 Gmsh 설정이 메쉬를 바꾸지 않게
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        info = fill(gmsh)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.option.setNumber("Mesh.ScalingFactor", 1.0 / UM_PER_CM)  # µm → cm
        gmsh.write(str(path))
    finally:
        gmsh.finalize()
    return info


class _Elements:
    """요소 묶음마다 discrete 엔티티 하나와 같은 이름의 물리 그룹을 만든다. 요소 번호는 1부터 이어진다."""

    def __init__(self, gmsh) -> None:
        self.gmsh = gmsh
        self.next_tag = 1

    def add(self, dim: int, element_type: int, name: str, elements) -> int:
        """요소(노드 번호, 1부터)를 넣고 그 요소가 쓰는 노드 수를 돌려준다."""
        model = self.gmsh.model
        entity = model.addDiscreteEntity(dim)
        flat = np.asarray(elements, dtype=np.int64)
        model.mesh.addElementsByType(entity, element_type, list(range(self.next_tag, self.next_tag + len(flat))), flat.ravel().tolist())
        self.next_tag += len(flat)
        group = model.addPhysicalGroup(dim, [entity])
        model.setPhysicalName(dim, group, name)
        return int(np.unique(flat).size)


def _write_box(gmsh, structure: Structure, mesh: BoxMesh) -> MshInfo:
    """상자 모드: box_mesh의 노드(번호 + 1)·영역 사면체·전극 면·계면 면을 discrete 엔티티로 넣는다(식 (4))."""
    gmsh.model.add("opentcad")
    coords = mesh.coords * UM_PER_CM
    holder = gmsh.model.addDiscreteEntity(0)
    gmsh.model.mesh.addNodes(0, holder, list(range(1, len(coords) + 1)), coords.ravel().tolist())
    elements = _Elements(gmsh)
    index = {r.name: k for k, r in enumerate(structure.regions)}
    region_nodes = {}
    for k, region in enumerate(structure.regions):
        region_nodes[region.name] = elements.add(3, _TETRAHEDRON, region.name, mesh.tets[k] + 1)
    contact_nodes = {}
    for contact in structure.contacts:
        region = index[contact_region(structure, contact)]
        triangles = np.concatenate([mesh.contact(rect, region)[0] for _, _, rect in contact_faces(contact)])
        contact_nodes[contact.name] = elements.add(2, _TRIANGLE, contact.name, triangles + 1)
    for name, semiconductor, insulator in interfaces(structure):
        elements.add(2, _TRIANGLE, name, mesh.interface(index[semiconductor], index[insulator])[0] + 1)
    return MshInfo(
        n_nodes=len(coords),
        region_nodes=region_nodes,
        contact_nodes=contact_nodes,
        n_region_elements=sum(len(t) for t in mesh.tets.values()),
    )


def _cross_section(gmsh, structure: Structure, nodes: dict[str, np.ndarray]) -> dict[str, list[tuple[IJ, IJ, IJ]]]:
    """영역마다 단면 삼각형을 축 번호 (i, j) 꼭짓점 p0, p1, p2(식 (2)의 정렬)로 돌려준다."""
    um = {a: nodes[a] * UM_PER_CM for a in _AXES}
    lines = {a: sorted({int(np.argmin(np.abs(nodes[a] - ln.at))) for ln in getattr(structure.mesh, a)}) for a in _AXES}
    geo = gmsh.model.geo
    points: dict[IJ, int] = {}
    curves: dict[tuple[IJ, IJ], int] = {}

    def point(i: int, j: int) -> int:
        if (i, j) not in points:
            points[(i, j)] = geo.addPoint(float(um["x"][i]), float(um["y"][j]), 0.0)
        return points[(i, j)]

    def curve(a: IJ, b: IJ) -> int:
        """이웃 축 노드 a→b의 직선. 같은 쌍은 한 번만 만들고 반대 방향은 음수 태그다."""
        key = (min(a, b), max(a, b))
        if key not in curves:
            curves[key] = geo.addLine(point(*key[0]), point(*key[1]))
        return curves[key] if a < b else -curves[key]

    surfaces: list[tuple[int, str, list[int]]] = []
    lx, ly = lines["x"], lines["y"]
    for i0, i1 in zip(lx, lx[1:]):
        for j0, j1 in zip(ly, ly[1:]):
            xc = (nodes["x"][i0] + nodes["x"][i1]) / 2
            yc = (nodes["y"][j0] + nodes["y"][j1]) / 2
            name = next((r.name for r in structure.regions if r.x[0] <= xc <= r.x[1] and r.y[0] <= yc <= r.y[1]), None)
            if name is None:
                continue
            loop = [curve((i, j0), (i + 1, j0)) for i in range(i0, i1)]
            loop += [curve((i1, j), (i1, j + 1)) for j in range(j0, j1)]
            loop += [curve((i + 1, j1), (i, j1)) for i in range(i1 - 1, i0 - 1, -1)]
            loop += [curve((i0, j + 1), (i0, j)) for j in range(j1 - 1, j0 - 1, -1)]
            surface = geo.addPlaneSurface([geo.addCurveLoop(loop)])
            # 식 (1): 모서리는 왼쪽 아래부터 반시계, "Right"는 대각선 (i,j)→(i+1,j+1)
            surfaces.append((surface, name, [point(i0, j0), point(i1, j0), point(i1, j1), point(i0, j1)]))
    for tag in curves.values():
        geo.mesh.setTransfiniteCurve(tag, 2)
    for surface, _, corners in surfaces:
        geo.mesh.setTransfiniteSurface(surface, "Right", corners)
    geo.synchronize()  # 첫 synchronize: 이 뒤에 다시 부르면 transfinite 설정이 지워진다
    gmsh.model.mesh.generate(2)

    tol = {a: 1e-6 * float(np.min(np.diff(um[a]))) for a in _AXES}

    def index(axis: str, value: float) -> int:
        arr = um[axis]
        k = int(np.clip(np.searchsorted(arr, value), 1, len(arr) - 1))
        k = k if abs(arr[k] - value) < abs(arr[k - 1] - value) else k - 1
        if abs(arr[k] - value) > tol[axis]:
            raise RuntimeError(f"Gmsh 노드 {axis}={value!r} µm가 축 노드와 맞지 않는다(허용 {tol[axis]!r} µm)")
        return k

    triangles: dict[str, list[tuple[IJ, IJ, IJ]]] = {r.name: [] for r in structure.regions}
    for surface, name, _ in surfaces:
        tags, coords, _ = gmsh.model.mesh.getNodes(2, surface, includeBoundary=True)
        ij = {int(t): (index("x", coords[3 * k]), index("y", coords[3 * k + 1])) for k, t in enumerate(tags)}
        types, _, element_nodes = gmsh.model.mesh.getElements(2, surface)
        tri = np.asarray(element_nodes[list(types).index(_TRIANGLE)], dtype=np.int64).reshape(-1, 3)
        for t in tri:
            p = sorted((ij[int(n)] for n in t), key=lambda q: (q[0] + q[1], q[0]))
            # 식 (2): Kuhn 정렬 p0, p1, p2가 단위 걸음 경로여야 "Right" 대각선이다
            if any(sum(b) - sum(a) != 1 or min(b[0] - a[0], b[1] - a[1]) < 0 for a, b in zip(p, p[1:])):
                raise RuntimeError(f"단면 삼각형이 주 대각선이 아니다: {p}")
            triangles[name].append((p[0], p[1], p[2]))
    return {name: sorted(tris, key=lambda t: [(q[1], q[0]) for q in t]) for name, tris in triangles.items() if tris}


def _shared_edge(structure: Structure, semiconductor: str, insulator: str, eps: float) -> Segment:
    """두 영역 상자가 공유하는 변 (값인 축 번호, 그 값, 다른 축 구간). interfaces()가 shares_edge로 고른 쌍이다."""
    a, b = ((r.x, r.y) for name in (semiconductor, insulator) for r in structure.regions if r.name == name)
    for axis in (0, 1):
        other = 1 - axis
        for value, edge in ((a[axis][1], b[axis][0]), (a[axis][0], b[axis][1])):
            if abs(value - edge) <= eps and overlap(a[other], b[other]) > eps:
                return (axis, value, (max(a[other][0], b[other][0]), min(a[other][1], b[other][1])))
    raise ValueError(f"영역 '{semiconductor}'와 '{insulator}'가 변을 공유하지 않는다")


def _write_elements(gmsh, structure, nodes, triangles, width, layers) -> MshInfo:
    """discrete 엔티티로 노드·영역 요소·전극·계면 요소를 넣는다(식 (2)·(3))."""
    three_d = layers is not None
    k_range = range(layers + 1) if three_d else range(1)
    used = sorted({q for tris in triangles.values() for t in tris for q in t}, key=lambda q: (q[1], q[0]))
    keys = [(k, j, i) for k in k_range for i, j in ((q[0], q[1]) for q in used)]
    keys.sort()  # (k, j, i) 사전순 번호: 결정적
    node_id = {key: n + 1 for n, key in enumerate(keys)}

    def nid(i: int, j: int, k: int = 0) -> int:
        return node_id[(k, j, i)]

    z_um = [width * UM_PER_CM * k / layers for k in k_range] if three_d else [0.0]
    coords = np.empty(3 * len(keys))
    for n, (k, j, i) in enumerate(keys):
        coords[3 * n : 3 * n + 3] = (nodes["x"][i] * UM_PER_CM, nodes["y"][j] * UM_PER_CM, z_um[k])
    holder = gmsh.model.addDiscreteEntity(0)
    gmsh.model.mesh.addNodes(0, holder, list(range(1, len(keys) + 1)), coords.tolist())

    top = 3 if three_d else 2
    add = _Elements(gmsh).add

    region_nodes: dict[str, int] = {}
    n_region_elements = 0
    for region in structure.regions:
        tris = triangles.get(region.name, [])
        if three_d:
            elements = []
            for p in tris:
                for k in range(layers):
                    a = [nid(i, j, k) for i, j in p]
                    b = [nid(i, j, k + 1) for i, j in p]
                    # 식 (2): 프리즘 (p0,p1,p2)×[z_k, z_k+1]의 Kuhn 3분할
                    elements += [(a[0], b[0], b[1], b[2]), (a[0], a[1], b[1], b[2]), (a[0], a[1], a[2], b[2])]
            region_nodes[region.name] = add(3, _TETRAHEDRON, region.name, elements)
        else:
            elements = [tuple(nid(i, j) for i, j in p) for p in tris]
            region_nodes[region.name] = add(2, _TRIANGLE, region.name, elements)
        n_region_elements += len(elements)

    boxes = [(r.x, r.y) for r in structure.regions]
    eps = LENGTH_REL_TOL * max(max(b[a][1] for b in boxes) - min(b[a][0] for b in boxes) for a in (0, 1))

    def boundary(segment: Segment) -> list[tuple[int, ...]]:
        """선분의 경계 요소: 2D는 이웃 노드 쌍마다 선, 3D는 (u, k) 칸마다 주 대각선 삼각형 둘(식 (2))."""
        axis, value, (lo, hi) = segment
        fixed_axis, free_axis = _AXES[axis], _AXES[1 - axis]
        f = int(np.argmin(np.abs(nodes[fixed_axis] - snap(value, nodes[fixed_axis], eps))))
        u0, u1 = (int(np.argmin(np.abs(nodes[free_axis] - snap(v, nodes[free_axis], eps)))) for v in (lo, hi))

        def n(u: int, k: int = 0) -> int:
            return nid(f, u, k) if axis == 0 else nid(u, f, k)

        if not three_d:
            return [(n(u), n(u + 1)) for u in range(u0, u1)]
        return [
            tri
            for u in range(u0, u1)
            for k in range(layers)
            for tri in ((n(u, k), n(u + 1, k), n(u + 1, k + 1)), (n(u, k), n(u, k + 1), n(u + 1, k + 1)))
        ]

    face_type = _TRIANGLE if three_d else _LINE
    contact_nodes = {c.name: add(top - 1, face_type, c.name, boundary(segment_of(c.x, c.y))) for c in structure.contacts}
    for name, semiconductor, insulator in interfaces(structure):
        add(top - 1, face_type, name, boundary(_shared_edge(structure, semiconductor, insulator, eps)))
    return MshInfo(n_nodes=len(keys), region_nodes=region_nodes, contact_nodes=contact_nodes, n_region_elements=n_region_elements)
