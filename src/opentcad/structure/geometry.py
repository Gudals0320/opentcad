"""2D·3D 구조 기하: 축별 노드, 반도체-절연체 계면, 전극이 놓인 영역, MOSFET 정의 길이(D-13).

영역·도핑은 x·y 구간 상자이고 전극은 선분(한 축은 값, 다른 축은 구간)이다. 3D 상자 모드(``Structure.box3d``)는
영역이 x·y·z 상자 여럿이고 전극은 축에 수직인 면 여럿이다. 이 모듈은 상자와 선분·면의 순수
기하(``overlap``·``shares_edge``·``segment_hosts``·``face_of``)와, 그 위에서 검증된 ``Structure``의 기하 질의를 준다.
validate.py가 읽은 그대로의 값(느슨하게 읽은 dict)에도 같은 순수 기하를 쓰므로 두 곳이 어긋나지 않는다.
devsim을 import하지 않는다. 내부 단위는 cm·cm^-3다.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from opentcad.physics.params import MATERIAL_CLASS
from opentcad.structure.box_mesh import classify_cells
from opentcad.structure.mesh import LENGTH_REL_TOL
from opentcad.structure.mesh import axis_nodes as _mesh_axis_nodes
from opentcad.structure.schema import AXES, Contact, Doping, Structure


Span = tuple[float, float]
Box = tuple[Span, Span]  # (x 구간, y 구간)
Segment = tuple[int, float, Span]  # (값인 축 번호(0 = x, 1 = y), 그 값, 다른 축의 구간)
Box3 = tuple[Span, Span, Span]  # 3D 상자 모드의 (x, y, z 구간)
# 3D 상자 모드의 전극 면: (값인 축 번호(0 = x, 1 = y, 2 = z), 그 값, 면 사각형). 사각형은 값인 축이 (값, 값)인
# 세 구간이다(box_mesh.Rect와 같은 꼴).
Face3 = tuple[int, float, Box3]


class GeometryError(ValueError):
    """기하 정의를 정할 수 없다. ``loc``은 validate가 Issue 위치로 쓰는 점 경로다."""

    def __init__(self, loc: str, message: str):
        super().__init__(message)
        self.loc = loc


# ---- 순수 기하 ----


def overlap(a: Span, b: Span) -> float:
    """두 구간이 겹치는 길이(떨어져 있으면 음수, 맞닿기만 하면 0)."""
    return min(a[1], b[1]) - max(a[0], b[0])


def boxes_overlap(a: Box | Box3, b: Box | Box3, eps: float) -> bool:
    """넓이(3D는 부피) 겹침. 맞닿음(변·면이나 모서리만 공유)은 겹침이 아니다."""
    return all(overlap(a[k], b[k]) > eps for k in range(len(a)))


def shares_edge(a: Box | Box3, b: Box | Box3, eps: float) -> bool:
    """두 상자가 양의 길이 변(2D)이나 양의 넓이 면(3D)을 공유한다."""
    for axis in range(len(a)):
        touching = abs(a[axis][1] - b[axis][0]) <= eps or abs(b[axis][1] - a[axis][0]) <= eps
        if touching and all(overlap(a[o], b[o]) > eps for o in range(len(a)) if o != axis):
            return True
    return False


def face_of(values: tuple[object, object, object]) -> Face3 | None:
    """전극 면 위치(x, y, z)를 면으로 바꾼다. 정확히 한 축만 값이고 나머지가 구간이 아니면 None."""
    if any(v is None for v in values):
        return None
    flat = [a for a, v in enumerate(values) if not isinstance(v, tuple)]
    if len(flat) != 1:
        return None
    axis = flat[0]
    value = values[axis]
    rect = tuple((value, value) if a == axis else v for a, v in enumerate(values))
    return axis, value, rect


def cell_corners(mask: np.ndarray) -> np.ndarray:
    """칸 마스크(nx-1, ny-1, nz-1)에서 그 칸들의 꼭짓점인 격자 점 마스크(nx, ny, nz).

    box_mesh의 Kuhn 사면체는 칸의 꼭짓점 8개만 쓰므로(식 (4)) 이 점들이 그 영역 사면체가 쓰는 노드다.
    """
    out = np.zeros(tuple(s + 1 for s in mask.shape), dtype=bool)
    n0, n1, n2 = mask.shape
    for di in (0, 1):
        for dj in (0, 1):
            for dk in (0, 1):
                out[di : di + n0, dj : dj + n1, dk : dk + n2] |= mask
    return out


def segment_of(x: object, y: object) -> Segment | None:
    """전극 위치(x, y)를 선분으로 바꾼다. 정확히 한 축만 값이 아니면 None."""
    if x is None or y is None or isinstance(x, tuple) == isinstance(y, tuple):
        return None
    return (0, x, y) if isinstance(y, tuple) else (1, y, x)


def segment_hosts(segment: Segment, boxes: list[Box], eps: float) -> list[tuple[int, bool]]:
    """선분 전체가 변 위에 있는 상자 (번호, 그 변의 바깥쪽에 다른 상자가 맞닿았는가) 목록."""
    axis, value, (lo, hi) = segment
    other = 1 - axis
    hosts = []
    for k, box in enumerate(boxes):
        if box[other][0] - eps > lo or hi > box[other][1] + eps:
            continue
        for side, edge in enumerate(box[axis]):
            if abs(value - edge) > eps:
                continue
            covered = any(
                m != k
                and overlap(neighbor[other], (lo, hi)) > eps
                and (
                    (neighbor[axis][0] < value - eps and neighbor[axis][1] > value - eps)
                    if side == 0
                    else (neighbor[axis][1] > value + eps and neighbor[axis][0] < value + eps)
                )
                for m, neighbor in enumerate(boxes)
            )
            hosts.append((k, covered))
    return hosts


def far_edge(box: Box, semiconductor: Box, eps: float) -> float | None:
    """절연체 상자에서 반도체 상자와 맞닿은 y 변의 반대쪽 변의 y(윗면). 위아래로 맞닿지 않았으면 None."""
    if abs(box[1][1] - semiconductor[1][0]) <= eps and overlap(box[0], semiconductor[0]) > eps:
        return box[1][0]
    if abs(box[1][0] - semiconductor[1][1]) <= eps and overlap(box[0], semiconductor[0]) > eps:
        return box[1][1]
    return None


# ---- 검증된 Structure의 질의 ----


def _boxes(structure: Structure) -> list[Box]:
    return [(r.x, r.y) for r in structure.regions]


def region_boxes(structure: Structure) -> list[tuple[int, Box3]]:
    """3D 상자 모드의 (영역 번호, 상자) 목록: ``boxes``가 있으면 그 상자들, 없으면 x·y·z 상자 하나."""
    return [
        (k, box)
        for k, r in enumerate(structure.regions)
        for box in ([(b.x, b.y, b.z) for b in r.boxes] if r.boxes is not None else [(r.x, r.y, r.z)])
    ]


def contact_faces(contact: Contact) -> list[Face3]:
    """3D 상자 모드 전극의 면 목록: ``faces``가 있으면 그 면들, 없으면 x·y·z 면 하나."""
    places = [(f.x, f.y, f.z) for f in contact.faces] if contact.faces is not None else [(contact.x, contact.y, contact.z)]
    return [face_of(p) for p in places]


def _eps3(boxes: list[Box3]) -> float:
    return LENGTH_REL_TOL * max(max(b[a][1] for b in boxes) - min(b[a][0] for b in boxes) for a in range(3))


def box_cells(structure: Structure) -> tuple[dict[str, np.ndarray], np.ndarray]:
    """3D 상자 모드의 축 노드와 칸 분류(box_mesh.classify_cells, 칸 값은 영역 번호 또는 EMPTY)."""
    nodes = axis_nodes(structure)
    cells = classify_cells(nodes["x"], nodes["y"], nodes["z"], [(k, *box) for k, box in region_boxes(structure)])
    return nodes, cells


def region_node_counts(structure: Structure) -> tuple[dict[str, int], int]:
    """3D 상자 모드의 영역별 노드 수(그 영역 칸의 꼭짓점, box_mesh.BoxMesh.region_nodes와 같다)와 총 3D 노드 수.

    사면체 배열을 만들지 않고 칸 분류만으로 센다(sim check의 메모리를 낮게).
    """
    _, cells = box_cells(structure)
    counts = {}
    used = None
    for k, region in enumerate(structure.regions):
        mask = cell_corners(cells == k)
        counts[region.name] = int(mask.sum())
        used = mask if used is None else used | mask
    return counts, int(used.sum())


def _eps(boxes: list[Box]) -> float:
    return LENGTH_REL_TOL * max(max(b[axis][1] for b in boxes) - min(b[axis][0] for b in boxes) for axis in (0, 1))


def _class(structure: Structure, k: int) -> str | None:
    return MATERIAL_CLASS.get(structure.regions[k].material)


def axis_nodes(structure: Structure) -> dict[str, np.ndarray]:
    """축별 노드 좌표(cm): DEVSIM 메셔의 간격 규칙 복제(structure.mesh)가 낸 값. 3D 상자 모드는 z도 있다."""
    return {
        axis: _mesh_axis_nodes([(line.at, line.spacing) for line in getattr(structure.mesh, axis)])
        for axis in (AXES if structure.box3d else ("x", "y"))
    }


def interfaces(structure: Structure) -> list[tuple[str, str, str]]:
    """변(3D 상자 모드는 면)을 공유하는 (반도체, 절연체) 쌍: (이름 ``<반도체>_<절연체>``, 반도체, 절연체)."""
    if structure.box3d:
        owned = region_boxes(structure)
        eps = _eps3([box for _, box in owned])

        def touching(s: int, i: int) -> bool:
            return any(shares_edge(a, b, eps) for k, a in owned if k == s for m, b in owned if m == i)
    else:
        boxes = _boxes(structure)
        eps = _eps(boxes)

        def touching(s: int, i: int) -> bool:
            return shares_edge(boxes[s], boxes[i], eps)
    found = []
    for s, semiconductor in enumerate(structure.regions):
        if _class(structure, s) != "semiconductor":
            continue
        for i, insulator in enumerate(structure.regions):
            if _class(structure, i) == "insulator" and touching(s, i):
                found.append((f"{semiconductor.name}_{insulator.name}", semiconductor.name, insulator.name))
    return found


def insulator_interfaces(structure: Structure) -> list[tuple[str, str, str]]:
    """변을 공유하는 (절연체, 절연체) 쌍: (이름 ``<앞 영역>_<뒤 영역>``, 앞 영역, 뒤 영역), 구조 파일 순서.

    2D DEVSIM 내장 메셔(``mesh.mesher`` 기본)에서만 만든다(절연체 사슬은 그 경우만 검사가 받는다). 그 밖은 빈 목록.
    """
    if structure.dimension != 2 or structure.mesh.mesher not in (None, "devsim"):
        return []
    boxes = _boxes(structure)
    eps = _eps(boxes)
    regions = structure.regions
    return [
        (f"{regions[a].name}_{regions[b].name}", regions[a].name, regions[b].name)
        for a in range(len(regions))
        for b in range(a + 1, len(regions))
        if _class(structure, a) == "insulator" and _class(structure, b) == "insulator" and shares_edge(boxes[a], boxes[b], eps)
    ]


def contact_region(structure: Structure, contact: Contact) -> str:
    """전극이 놓인 영역 이름(ohmic은 반도체, oxide는 절연체 쪽을 먼저 고른다).

    3D 상자 모드는 면의 빈 곳 반대쪽 칸의 영역이다: 면 평면에 경계를 두고 면 사각형과 양의 넓이로 겹치는 상자의 영역.
    검증(C4·C5)을 통과한 구조에서는 면마다 그런 영역이 하나뿐이다.
    """
    if structure.box3d:
        owned = region_boxes(structure)
        eps = _eps3([box for _, box in owned])
        axis, value, rect = contact_faces(contact)[0]
        for k, box in owned:
            on_plane = any(abs(edge - value) <= eps for edge in box[axis])
            if on_plane and all(overlap(box[o], rect[o]) > eps for o in range(3) if o != axis):
                return structure.regions[k].name
        raise ValueError(f"전극 '{contact.name}'가 놓인 영역 경계를 찾지 못했다")
    boxes = _boxes(structure)
    segment = segment_of(contact.x, contact.y)
    free = [k for k, covered in segment_hosts(segment, boxes, _eps(boxes)) if not covered] if segment else []
    if not free:
        raise ValueError(f"전극 '{contact.name}'가 놓인 영역 경계를 찾지 못했다")
    wanted = {"ohmic": "semiconductor", "oxide": "insulator"}[contact.type]
    k = next((k for k in free if _class(structure, k) == wanted), free[0])
    return structure.regions[k].name


@dataclass(frozen=True)
class MosfetGeometry:
    """D-13 정의의 MOSFET 기하(cm, cm^-3). ``source_box``·``drain_box``는 n+ donor 상자 (x 구간, y 구간)다.

    3D 상자 모드(``_mosfet_geometry_box``)는 ``W``가 W_eff, ``x_j``가 None이고 ``center``가 채널 가운데 점 (x, y, z)다.
    ``cell``은 스트링(gate가 채널 일부만 덮는 수직 gate 셀, ``_string_geometry``)의 선택 WL(gate 전극 이름)이고 다른 소자는 None이다.
    """

    L: float
    t_ox: float
    W: float
    x_j: float | None
    n_a: float
    n_d: float
    gate_region: str
    semiconductor_region: str
    source_box: Box
    drain_box: Box
    center: tuple[float, float, float] | None = None
    cell: str | None = None


def _mosfet_geometry_box(structure: Structure) -> MosfetGeometry:
    """3D 상자 모드 MOSFET 기하(docs/research/testing-basis.md "6b 기준 소자 표"의 W_eff 정의).

    - L: source·drain 면(x에 수직)에 닿고 면과 넓이로 겹치는 donor 상자 사이의 x 간격.
    - t_ox: gate 면마다 법선 방향으로 Si 상자의 마주 보는 면까지의 거리(모든 면에서 같아야 한다, 검증 V4).
    - W_eff: gate 면마다 "면의 가로 구간(x도 법선도 아닌 축)과 Si 상자의 그 축 구간의 겹침" 길이의 합
      (GAA 2(T + W), FinFET T + 2H).
    - n_a: 채널 가운데 점의 acceptor 합, x_j: None(평면 접합 깊이가 없다), center: 채널 가운데 점(cm).
    """
    device = structure.device
    owned = region_boxes(structure)
    eps = _eps3([box for _, box in owned])
    contacts = {c.name: c for c in structure.contacts}
    semiconductors = [k for k in range(len(structure.regions)) if _class(structure, k) == "semiconductor"]
    if device is None or device.kind != "mosfet" or len(semiconductors) != 1:
        raise GeometryError("device", "mosfet 역할과 반도체 영역 하나가 필요하다")
    semiconductor = structure.regions[semiconductors[0]]
    silicon = [box for k, box in owned if k == semiconductors[0]]

    def n_plus(role: str):
        faces = contact_faces(contacts[getattr(device, role)])
        if len(faces) != 1 or faces[0] is None or faces[0][0] != 0:
            raise GeometryError(f"device.{role}", f"{role}은 x에 수직인 면 하나여야 한다")
        _, x, rect = faces[0]
        found = [
            d
            for d in structure.doping
            if d.region == semiconductor.name
            and d.species == "donor"
            and any(abs(edge - x) <= eps for edge in d.x)
            and all(overlap((d.x, d.y, d.z)[o], rect[o]) > eps for o in (1, 2))
        ]
        if len(found) != 1:
            raise GeometryError(f"device.{role}", f"{role} 전극에 맞는 n+ 상자를 하나로 정할 수 없다(후보 {len(found)}개)")
        return found[0], x

    source, source_x = n_plus("source")
    drain, drain_x = n_plus("drain")
    channel = (source.x[1], drain.x[0]) if source_x < drain_x else (drain.x[1], source.x[0])
    length = channel[1] - channel[0]
    if length <= eps:
        raise GeometryError("device", f"채널 길이 L이 0 이하다: source n+ 상자와 drain n+ 상자 사이가 {length:.6g} cm")

    gate = contacts[device.gate]
    thicknesses, width = [], 0.0
    for f, (axis, value, rect) in enumerate(contact_faces(gate)):
        if axis == 0:
            raise GeometryError("device.gate", f"gate 면 {f}은 y나 z에 수직이어야 한다")
        lateral = 3 - axis  # x도 법선도 아닌 축(법선 y면 z, z면 y)
        facing = [
            (min(abs(box[axis][0] - value), abs(value - box[axis][1])), overlap(rect[lateral], box[lateral]))
            for box in silicon
            if overlap(rect[0], box[0]) > eps and overlap(rect[lateral], box[lateral]) > eps
        ]
        if not facing:
            raise GeometryError("device.gate", f"gate 면 {f}이 마주 보는 Si 상자가 없다")
        distance, covered = min(facing)
        thicknesses.append(distance)
        width += covered
    t_ox = thicknesses[0]
    if t_ox <= eps or any(abs(t - t_ox) > eps for t in thicknesses):
        raise GeometryError("device.gate", f"gate 면의 산화막 두께가 양수로 모두 같아야 한다: {[f'{t:.6g}' for t in thicknesses]} cm")

    middle = 0.5 * (channel[0] + channel[1])
    host = next((box for box in silicon if box[0][0] - eps <= middle <= box[0][1] + eps), silicon[0])
    center = (middle, 0.5 * (host[1][0] + host[1][1]), 0.5 * (host[2][0] + host[2][1]))
    n_a = sum(
        d.conc
        for d in structure.doping
        if d.region == semiconductor.name
        and d.species == "acceptor"
        and all(span[0] <= c < span[1] for span, c in zip((d.x, d.y, d.z), center, strict=True))
    )
    return MosfetGeometry(
        L=length,
        t_ox=t_ox,
        W=width,
        x_j=None,
        n_a=n_a,
        n_d=source.conc,
        gate_region=contact_region(structure, gate),
        semiconductor_region=semiconductor.name,
        source_box=(source.x, source.y),
        drain_box=(drain.x, drain.y),
        center=center,
    )


def _vertical_cell(structure: Structure) -> bool:
    """2D 수직 gate 셀: gate가 수직 선분(x가 값)이고 source·drain이 서로 다른 y의 수평 선분이다.

    평면 소자(source·drain이 같은 윗면)는 gate가 수직이어도 수평 gate 경로가 거부한다(기존 문구).
    """
    device = structure.device
    if structure.dimension != 2 or device is None:
        return False
    contacts = {c.name: c for c in structure.contacts}
    gate, source, drain = (
        segment_of(contacts[name].x, contacts[name].y) if name in contacts else None
        for name in (device.gate, device.source, device.drain)
    )
    return (
        gate is not None
        and gate[0] == 0
        and source is not None
        and drain is not None
        and source[0] == drain[0] == 1
        and source[1] != drain[1]
    )


def _mosfet_geometry_vertical(structure: Structure) -> MosfetGeometry:
    """수직 gate 셀(직교·원통 공용) MOSFET 기하: 채널이 y 방향이고 gate는 반도체 바깥 스택의 바깥면에 있다.

    - source·drain: 반도체 영역 y 끝면의 수평 선분. n+ 상자는 수평 gate 경로와 같은 방법으로 고른다.
    - L: 두 n+ 상자 사이 y 간격. gate 수직 선분은 채널을 덮어야 한다.
    - t_ox: gate x − 반도체 x 위끝(절연체 스택 전체 두께). W: 원통은 2π·(반도체 x 위끝), 직교는 단위 폭 1 cm.
    - x_j: None(평면 접합 깊이가 없다), n_a: 채널 가운데 점의 acceptor 합, n_d: source donor 농도.
    """
    device = structure.device
    boxes = _boxes(structure)
    eps = _eps(boxes)
    contacts = {c.name: c for c in structure.contacts}
    semiconductors = [k for k in range(len(boxes)) if _class(structure, k) == "semiconductor"]
    if device.kind != "mosfet" or len(semiconductors) != 1:
        raise GeometryError("device", "mosfet 역할과 반도체 영역 하나가 필요하다")
    semiconductor = structure.regions[semiconductors[0]]

    def n_plus(role: str):
        contact = contacts[getattr(device, role)]
        segment = segment_of(contact.x, contact.y)
        if segment is None or segment[0] != 1 or all(abs(segment[1] - end) > eps for end in semiconductor.y):
            raise GeometryError(f"device.{role}", f"{role}은 반도체 영역 y 끝면의 수평 선분(y가 값, x가 구간)이어야 한다")
        _, y, span = segment
        found = [
            d
            for d in structure.doping
            if d.region == semiconductor.name
            and d.species == "donor"
            and overlap(span, d.x) > eps
            and d.y[0] - eps <= y <= d.y[1] + eps
        ]
        if len(found) != 1:
            raise GeometryError(f"device.{role}", f"{role} 전극에 맞는 n+ 상자를 하나로 정할 수 없다(후보 {len(found)}개)")
        return found[0], y

    source, source_y = n_plus("source")
    drain, drain_y = n_plus("drain")
    channel = (source.y[1], drain.y[0]) if source_y < drain_y else (drain.y[1], source.y[0])
    length = channel[1] - channel[0]
    if length <= eps:
        raise GeometryError("device", f"채널 길이 L이 0 이하다: source n+ 상자와 drain n+ 상자 사이가 {length:.6g} cm")

    gate = contacts[device.gate]
    _, gate_x, gate_span = segment_of(gate.x, gate.y)
    radius = semiconductor.x[1]
    if gate_x <= radius + eps or gate_span[0] > channel[0] + eps or gate_span[1] < channel[1] - eps:
        if gate_x > radius + eps:
            return _string_geometry(structure, gate, source)
        raise GeometryError("device.gate", "수직 gate는 채널을 덮는 바깥면의 선분(x가 값)이어야 한다")

    center = (0.5 * (semiconductor.x[0] + semiconductor.x[1]), 0.5 * (channel[0] + channel[1]))
    n_a = sum(
        d.conc
        for d in structure.doping
        if d.region == semiconductor.name
        and d.species == "acceptor"
        and all(span[0] <= c < span[1] for span, c in zip((d.x, d.y), center, strict=True))
    )
    return MosfetGeometry(
        L=length,
        t_ox=gate_x - radius,
        W=2 * np.pi * radius if structure.coordinates == "cylindrical" else 1.0,
        x_j=None,
        n_a=n_a,
        n_d=source.conc,
        gate_region=contact_region(structure, gate),
        semiconductor_region=semiconductor.name,
        source_box=(source.x, source.y),
        drain_box=(drain.x, drain.y),
    )


def _string_geometry(structure: Structure, gate: Contact, source: Doping) -> MosfetGeometry:
    """스트링 선택 셀 기하(src/opentcad/multicell/string.md 식 S1·S3): 수직 gate(선택 WL)가 채널 일부만 덮는다.

    - gate 아래(gate y 열린 구간)에는 donor 상자가 없다. 아래 이웃 n+ 상자는 y 위끝이 gate 아래끝이고, 위 이웃 n+ 상자는
      y 아래끝이 [gate 위끝, gate 위끝 + 그 위 첫 노드 간격] 안이다(대칭 접합, 식 S3). 둘 다 꼭 하나다.
    - L: gate 길이. t_ox·W: 덮는 수직 gate와 같은 식. n_a: (반도체 x 가운데, gate y 가운데)의 acceptor 합,
      n_d: source donor 농도. source_box·drain_box: 아래·위 이웃 n+ 상자, cell: gate 이름.
    """
    eps = _eps(_boxes(structure))
    semiconductor = next(r for r in structure.regions if r.name == source.region)
    _, gate_x, (g0, g1) = segment_of(gate.x, gate.y)
    donors = [d for d in structure.doping if d.region == semiconductor.name and d.species == "donor"]
    if any(overlap((g0 + eps, g1 - eps), d.y) > 0 for d in donors):
        raise GeometryError("device.gate", "선택 WL(gate) 아래에 n+ donor 상자가 겹친다")
    step = min((y for y in axis_nodes(structure)["y"] if y > g1 + eps), default=g1) - g1
    below = [d for d in donors if abs(d.y[1] - g0) <= eps]
    above = [d for d in donors if g1 - eps <= d.y[0] <= g1 + step + eps]
    if len(below) != 1 or len(above) != 1:
        raise GeometryError("device.gate", f"선택 WL은 양옆 n+ 사이 채널을 덮어야 한다(gate y [{g0:.6g}, {g1:.6g}] cm)")
    radius = semiconductor.x[1]
    center = (0.5 * (semiconductor.x[0] + radius), 0.5 * (g0 + g1))
    n_a = sum(
        d.conc
        for d in structure.doping
        if d.region == semiconductor.name
        and d.species == "acceptor"
        and all(span[0] <= c < span[1] for span, c in zip((d.x, d.y), center, strict=True))
    )
    return MosfetGeometry(
        L=g1 - g0,
        t_ox=gate_x - radius,
        W=2 * np.pi * radius if structure.coordinates == "cylindrical" else 1.0,
        x_j=None,
        n_a=n_a,
        n_d=source.conc,
        gate_region=contact_region(structure, gate),
        semiconductor_region=semiconductor.name,
        source_box=(below[0].x, below[0].y),
        drain_box=(above[0].x, above[0].y),
        cell=gate.name,
    )


def word_lines(structure: Structure) -> list[str]:
    """gate와 같은 x 값의 수직 선분 oxide 전극(스트링 WL) 이름, 선언 순서. gate가 수직 선분이 아니면 빈 목록."""
    gate = next(c for c in structure.contacts if c.name == structure.device.gate)
    gate_segment = segment_of(gate.x, gate.y)
    if gate_segment is None or gate_segment[0] != 0:
        return []
    return [
        c.name
        for c in structure.contacts
        for segment in [segment_of(c.x, c.y)]
        if c.type == "oxide" and segment is not None and segment[0] == 0 and segment[1] == gate_segment[1]
    ]


def cell_geometry(structure: Structure, cell: str) -> MosfetGeometry:
    """읽기 항목의 셀(WL) 하나의 기하: device.gate를 ``cell``로 바꾼 구조의 ``mosfet_geometry``. 셀별 I_crit의 L·W가 여기서 나온다."""
    device = structure.device.model_copy(update={"gate": cell})
    return mosfet_geometry(structure.model_copy(update={"device": device}))


def mosfet_geometry(structure: Structure) -> MosfetGeometry:
    """채널 길이 L, 산화막 두께 t_ox, 접합 깊이 x_j, 도핑 n_a·n_d를 구조에서 정한다(D-13).

    정할 수 없으면(모호하거나 L ≤ 0이거나 t_ox ≤ 0이거나 gate가 채널을 덮지 않으면) ``GeometryError``다.
    3D 상자 모드는 ``_mosfet_geometry_box``, 2D 수직 gate 셀은 ``_mosfet_geometry_vertical``이다.
    """
    if structure.box3d:
        return _mosfet_geometry_box(structure)
    if _vertical_cell(structure):
        return _mosfet_geometry_vertical(structure)
    device = structure.device
    boxes = _boxes(structure)
    eps = _eps(boxes)
    contacts = {c.name: c for c in structure.contacts}
    semiconductors = [k for k in range(len(boxes)) if _class(structure, k) == "semiconductor"]
    if device is None or device.kind != "mosfet" or len(semiconductors) != 1:
        raise GeometryError("device", "mosfet 역할과 반도체 영역 하나가 필요하다")
    semiconductor = structure.regions[semiconductors[0]]

    def n_plus(role: str):
        contact = contacts[getattr(device, role)]
        segment = segment_of(contact.x, contact.y)
        if segment is None or segment[0] != 1:
            raise GeometryError(f"device.{role}", f"{role}은 수평 선분(y가 값, x가 구간)이어야 한다")
        _, y, span = segment
        found = [
            d
            for d in structure.doping
            if d.region == semiconductor.name
            and d.species == "donor"
            and overlap(span, d.x) > eps
            and d.y[0] - eps <= y <= d.y[1] + eps
        ]
        if len(found) != 1:
            raise GeometryError(f"device.{role}", f"{role} 전극에 맞는 n+ 상자를 하나로 정할 수 없다(후보 {len(found)}개)")
        return found[0], span

    source, source_span = n_plus("source")
    drain, drain_span = n_plus("drain")
    source_left = sum(source_span) < sum(drain_span)
    channel = (source.x[1], drain.x[0]) if source_left else (drain.x[1], source.x[0])
    length = channel[1] - channel[0]
    if length <= eps:
        raise GeometryError("device", f"채널 길이 L이 0 이하다: source n+ 상자와 drain n+ 상자 사이가 {length:.6g} cm")

    gate = contacts[device.gate]
    gate_region = contact_region(structure, gate)
    gate_box = next(box for box, r in zip(boxes, structure.regions) if r.name == gate_region)
    top = far_edge(gate_box, (semiconductor.x, semiconductor.y), eps)
    segment = segment_of(gate.x, gate.y)
    if (
        segment is None
        or segment[0] != 1
        or top is None
        or abs(segment[1] - top) > eps
        or segment[2][0] > channel[0] + eps
        or segment[2][1] < channel[1] - eps
    ):
        raise GeometryError("device.gate", "gate는 채널을 덮는 산화막 윗면의 수평 선분이어야 한다")
    t_ox = gate_box[1][1] - gate_box[1][0]
    if t_ox <= 0:
        raise GeometryError("device.gate", f"산화막 두께 t_ox가 0 이하다: {t_ox:.6g} cm")

    x_j = source.y[1]
    probe_x = (source.x[0] + source.x[1]) / 2
    n_a = sum(
        d.conc
        for d in structure.doping
        if d.region == semiconductor.name and d.species == "acceptor" and d.x[0] <= probe_x < d.x[1] and d.y[0] <= x_j < d.y[1]
    )
    return MosfetGeometry(
        L=length,
        t_ox=t_ox,
        W=structure.z.width if structure.dimension == 3 else 1.0,  # 3D는 z 폭, 1D·2D는 단위 폭 1 cm
        x_j=x_j,
        n_a=n_a,
        n_d=source.conc,
        gate_region=gate_region,
        semiconductor_region=semiconductor.name,
        source_box=(source.x, source.y),
        drain_box=(drain.x, drain.y),
    )
