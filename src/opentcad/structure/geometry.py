"""2D 구조 기하: 축별 노드, 반도체-절연체 계면, 전극이 놓인 영역, MOSFET 정의 길이(D-13).

영역·도핑은 x·y 구간 상자이고 전극은 선분(한 축은 값, 다른 축은 구간)이다. 이 모듈은 상자와 선분의 순수
기하(``overlap``·``shares_edge``·``segment_hosts``)와, 그 위에서 검증된 ``Structure``의 기하 질의를 준다.
validate.py가 읽은 그대로의 값(느슨하게 읽은 dict)에도 같은 순수 기하를 쓰므로 두 곳이 어긋나지 않는다.
devsim을 import하지 않는다. 내부 단위는 cm·cm^-3다.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from opentcad.physics.params import MATERIAL_CLASS
from opentcad.structure.mesh import axis_nodes as _mesh_axis_nodes
from opentcad.structure.schema import Contact, Structure

# 구간 비교(소자 크기에 대한 상대) 허용치. validate.py의 _LENGTH_REL_TOL이 이 값이다.
LENGTH_REL_TOL = 1e-9

Span = tuple[float, float]
Box = tuple[Span, Span]  # (x 구간, y 구간)
Segment = tuple[int, float, Span]  # (값인 축 번호(0 = x, 1 = y), 그 값, 다른 축의 구간)


class GeometryError(ValueError):
    """기하 정의를 정할 수 없다. ``loc``은 validate가 Issue 위치로 쓰는 점 경로다."""

    def __init__(self, loc: str, message: str):
        super().__init__(message)
        self.loc = loc


# ---- 순수 기하 ----


def overlap(a: Span, b: Span) -> float:
    """두 구간이 겹치는 길이(떨어져 있으면 음수, 맞닿기만 하면 0)."""
    return min(a[1], b[1]) - max(a[0], b[0])


def boxes_overlap(a: Box, b: Box, eps: float) -> bool:
    """넓이 겹침. 맞닿음(변이나 모서리만 공유)은 겹침이 아니다."""
    return overlap(a[0], b[0]) > eps and overlap(a[1], b[1]) > eps


def shares_edge(a: Box, b: Box, eps: float) -> bool:
    """두 상자가 양의 길이 변을 공유한다."""
    for axis in (0, 1):
        other = 1 - axis
        touching = abs(a[axis][1] - b[axis][0]) <= eps or abs(b[axis][1] - a[axis][0]) <= eps
        if touching and overlap(a[other], b[other]) > eps:
            return True
    return False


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


def _eps(boxes: list[Box]) -> float:
    return LENGTH_REL_TOL * max(max(b[axis][1] for b in boxes) - min(b[axis][0] for b in boxes) for axis in (0, 1))


def _class(structure: Structure, k: int) -> str | None:
    return MATERIAL_CLASS.get(structure.regions[k].material)


def axis_nodes(structure: Structure) -> dict[str, np.ndarray]:
    """축별 노드 좌표(cm): DEVSIM 메셔의 간격 규칙 복제(structure.mesh)가 낸 값."""
    return {
        axis: _mesh_axis_nodes([(line.at, line.spacing) for line in getattr(structure.mesh, axis)])
        for axis in ("x", "y")
    }


def interfaces(structure: Structure) -> list[tuple[str, str, str]]:
    """변을 공유하는 (반도체, 절연체) 쌍: (이름 ``<반도체>_<절연체>``, 반도체, 절연체)."""
    boxes = _boxes(structure)
    eps = _eps(boxes)
    found = []
    for s, semiconductor in enumerate(structure.regions):
        if _class(structure, s) != "semiconductor":
            continue
        for i, insulator in enumerate(structure.regions):
            if _class(structure, i) == "insulator" and shares_edge(boxes[s], boxes[i], eps):
                found.append((f"{semiconductor.name}_{insulator.name}", semiconductor.name, insulator.name))
    return found


def contact_region(structure: Structure, contact: Contact) -> str:
    """전극이 놓인 영역 이름(ohmic은 반도체, oxide는 절연체 쪽을 먼저 고른다)."""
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
    """D-13 정의의 MOSFET 기하(cm, cm^-3). ``source_box``·``drain_box``는 n+ donor 상자 (x 구간, y 구간)다."""

    L: float
    t_ox: float
    W: float
    x_j: float
    n_a: float
    n_d: float
    gate_region: str
    semiconductor_region: str
    source_box: Box
    drain_box: Box


def mosfet_geometry(structure: Structure) -> MosfetGeometry:
    """채널 길이 L, 산화막 두께 t_ox, 접합 깊이 x_j, 도핑 n_a·n_d를 구조에서 정한다(D-13).

    정할 수 없으면(모호하거나 L ≤ 0이거나 t_ox ≤ 0이거나 gate가 채널을 덮지 않으면) ``GeometryError``다.
    """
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
