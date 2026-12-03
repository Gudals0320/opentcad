"""DEVSIM 메셔의 간격 규칙 복제: 메쉬 선(위치, spacing)이 만드는 축 노드 좌표와 조각 간격·이분 반분.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) src/meshing/MeshUtil.cc equidistance·variable·getPoints, Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: C++ 함수를 Python으로 옮겼다(tolerance는 상수 TOLERANCE, dsAssert는 ValueError). Mesh1d.cc SetLocationsAndTags의 선 잇기를
axis_nodes로 옮겼다. 조각 간격 검사·이분·snap·axis_stats·explicit_lines는 이 저장소가 더한 것이다.
유도 노트: mesh.md

내부 단위는 cm다. numpy와 표준 라이브러리만 쓴다(devsim을 import하지 않는다: 이 좌표가 DEVSIM에 넘길 유일한 원천이다).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

TOLERANCE = 1.0e-10  # cm, MeshUtil.cc:18
# 구간 비교(소자 크기에 대한 상대) 허용치. validate.py의 _LENGTH_REL_TOL, box_mesh의 끝점 비교가 이 값이다.
LENGTH_REL_TOL = 1e-9
SLIVER_ABS = 1e-9  # cm, D-4: 이보다 좁은 간격은 조각이다
SLIVER_REL = 0.1  # D-4: 둘러싼 두 선 spacing 중 작은 것의 이 배수보다 좁은 간격은 조각이다


def _equidistance(xl: float, xh: float, sl: float) -> list[float]:
    """식 (1): sl씩 가다 xh - TOLERANCE를 넘으면 xh에 붙인다."""
    pts = [xl]
    x = xl
    while x < xh:
        x += sl
        if x > xh - TOLERANCE:
            x = xh
        pts.append(x)
    return pts


def _variable(xl: float, xh: float, sl: float, sh: float) -> list[float]:
    """식 (2)·(3): 간격 sl·r^i(r = (L - sl)/(L - sh))로 늘리고, 끝은 xh에 붙이되 xh - sh 점을 먼저 보장한다."""
    length = xh - xl
    r = (length - sl) / (length - sh)
    pts = [xl]
    x = xl
    i = 0
    while x < xh:
        x += sl * r**i
        if x > xh - TOLERANCE:
            x = xh
            # 식 (3): 최소 간격 sh가 한 번은 나오도록, 직전 점이 xh - sh 아래면 그 점을 먼저 넣는다.
            tpos = x - sh
            if pts[-1] < tpos:
                pts.append(tpos)
        pts.append(x)
        i += 1
    return pts


def get_points(xl: float, xh: float, sl: float, sh: float) -> list[float]:
    """구간 [xl, xh]의 점들. sl = 왼쪽 선의 양수 쪽 간격, sh = 오른쪽 선의 음수 쪽 간격(MeshUtil.cc getPoints)."""
    if not xl < xh:
        raise ValueError(f"구간이 거꾸로이거나 비어 있다: xl={xl!r}, xh={xh!r}")
    # 식 (4): 갈래 조건.
    if abs(sh - sl) / sh < TOLERANCE:
        return _equidistance(xl, xh, sl)
    if xl + sl > xh - sh:
        return _equidistance(xl, xh, xh - xl)
    return _variable(xl, xh, sl, sh)


def axis_nodes(lines: Sequence[tuple[float, float]]) -> np.ndarray:
    """메쉬 선 (at, spacing)들이 만드는 축 노드 좌표(Mesh1d.cc SetLocationsAndTags와 같은 잇기).

    at으로 정렬해 이웃 쌍마다 get_points(at_i, at_i+1, spacing_i, spacing_i+1)의 둘째 점부터 잇는다.
    """
    ordered = sorted(lines)
    nodes = [ordered[0][0]]
    for (xl, sl), (xh, sh) in zip(ordered, ordered[1:]):
        nodes.extend(get_points(xl, xh, sl, sh)[1:])
    return np.asarray(nodes, dtype=np.float64)


@dataclass(frozen=True)
class AxisStats:
    n_nodes: int
    min_spacing: float
    max_ratio: float


def axis_stats(nodes: np.ndarray, lo: float | None = None, hi: float | None = None) -> AxisStats:
    """[lo, hi] 안 노드의 개수, 최소 간격, 최대 이웃 간격비 max(d_k/d_(k-1), d_(k-1)/d_k).

    간격은 양 끝 노드가 모두 범위 안일 때만 세고, 간격비는 이웃한 두 간격이 모두 그럴 때만 센다. 간격이 하나뿐이면 1.0이다.
    닫힌 범위 lo <= 노드 <= hi를 노드 float 그대로 정확히 비교한다. 허용 오차는 이 함수가 아니라 호출자가 쓴다: D-5가
    같은 노드로 보는 경계는 호출자가 ``snap``으로 노드 float에 맞춰 넘긴다.
    """
    lo = nodes[0] if lo is None else lo
    hi = nodes[-1] if hi is None else hi
    inside = nodes[(nodes >= lo) & (nodes <= hi)]
    gaps = np.diff(inside)
    ratios = gaps[1:] / gaps[:-1]
    max_ratio = float(np.max(np.maximum(ratios, 1.0 / ratios))) if len(gaps) > 1 else 1.0
    return AxisStats(n_nodes=len(inside), min_spacing=float(np.min(gaps)), max_ratio=max_ratio)


def slivers(lines: Sequence[tuple[float, float]], nodes: np.ndarray) -> list[tuple[float, float]]:
    """D-4(식 5)를 어기는 간격의 (시작 위치, 폭).

    폭이 SLIVER_ABS보다 좁거나, 그 간격을 둘러싼 이웃 메쉬 선 둘의 spacing 중 작은 것의 SLIVER_REL배보다 좁은 간격이다.
    """
    ordered = sorted(lines)
    ats = np.array([at for at, _ in ordered])
    spacings = np.array([s for _, s in ordered])
    found = []
    for start, stop in zip(nodes[:-1], nodes[1:]):
        width = float(stop - start)
        j = min(max(int(np.searchsorted(ats, (start + stop) / 2)) - 1, 0), len(ordered) - 2)
        if width < SLIVER_ABS or width < SLIVER_REL * min(spacings[j], spacings[j + 1]):
            found.append((float(start), width))
    return found


def snap(value: float, nodes: np.ndarray, tol: float) -> float:
    """value에서 가장 가까운 노드가 tol 안이면 그 노드 float, 아니면 ValueError."""
    k = int(np.argmin(np.abs(nodes - value)))
    if abs(nodes[k] - value) > tol:
        raise ValueError(f"{value!r}은 허용 {tol!r} 안에 메쉬 노드가 없다")
    return float(nodes[k])


def on_node(value: float, nodes: np.ndarray, tol: float) -> bool:
    return bool(np.min(np.abs(nodes - value)) <= tol)


def bisect(nodes: np.ndarray) -> np.ndarray:
    """식 (6): 모든 간격의 가운데 점을 더한다(길이 2N - 1). 원래 노드는 그대로다."""
    fine = np.empty(2 * len(nodes) - 1)
    fine[0::2] = nodes
    fine[1::2] = (nodes[:-1] + nodes[1:]) / 2
    return fine


def explicit_lines(nodes: np.ndarray) -> list[tuple[float, float, float]]:
    """노드마다 (pos, ps, ns): ps = 다음 간격, ns = 앞 간격, 끝 노드는 있는 쪽 간격(DEVSIM add_*_mesh_line에 넘긴다)."""
    gaps = np.diff(nodes)
    ps = np.append(gaps, gaps[-1])
    ns = np.insert(gaps, 0, gaps[0])
    return [(float(p), float(a), float(b)) for p, a, b in zip(nodes, ps, ns)]
