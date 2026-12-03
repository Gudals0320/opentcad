"""절연체 고정 부피 전하: 노드 box 겹침 가중(physics/fixed_charge.md 식 3).

노드 값 N_i = Σ_상자 conc × V(노드 box ∩ 상자) / V(노드 box)다. 노드 box는 영역 노드의 축 좌표 중점 사각형을 영역
상자로 자른 것(직각 삼각형 텐서 메쉬의 Voronoi 칸)이고, 축 좌표는 영역 노드 좌표의 고유값이다(기준 메쉬에서는
``axis_nodes``를 영역 상자로 자른 값, bisect 메쉬에서는 이분한 값). V는 직교 좌표에서 넓이, 원통 좌표에서 회전체 부피
π(r₂ − r₁)(r₂ + r₁)Δz다. 그래서 Σ_i N_i·V_i = conc·V_상자가 상자 끝이 노드 위에 있든 없든 성립한다(식 3).
닫힌·반열린 구간 규칙(doping.py)은 쓰지 않는다(fixed_charge.md 식 3 아래 표). devsim을 import하지 않는다. 단위는 cm·cm^-3·C다.
"""

from __future__ import annotations

import numpy as np

from opentcad.physics.cylindrical import revolved_volume
from opentcad.physics.params import CONSTANTS
from opentcad.structure.schema import Structure

Bounds = tuple[np.ndarray, np.ndarray]


def _measure(structure: Structure, x: Bounds, y: Bounds) -> np.ndarray:
    """x 구간·y 구간 사각형의 측도: 직교는 넓이, 원통은 회전체 부피(cylindrical.md 식 1)."""
    if structure.coordinates == "cylindrical":
        return revolved_volume(x, y)
    return (x[1] - x[0]) * (y[1] - y[0])


def _node_boxes(x: np.ndarray, y: np.ndarray) -> tuple[Bounds, Bounds]:
    """노드마다 (x 구간, y 구간): 영역 노드 축 좌표의 중점, 영역 끝에서 자름(식 3)."""
    bounds = []
    for coord in (x, y):
        nodes = np.unique(coord)
        mids = np.concatenate([[nodes[0]], 0.5 * (nodes[1:] + nodes[:-1]), [nodes[-1]]])
        k = np.searchsorted(nodes, coord)
        bounds.append((mids[k], mids[k + 1]))
    return bounds[0], bounds[1]


def node_charge_by_box(structure: Structure, region: str, x: np.ndarray, y: np.ndarray) -> dict[str, np.ndarray]:
    """영역 ``region``의 노드 좌표(cm)에서 전하 상자마다의 노드 농도(cm^-3, 식 3). 키는 ``charges.<번호>``(구조 파일 순서)."""
    (xl, xh), (yl, yh) = _node_boxes(x, y)
    cell = _measure(structure, (xl, xh), (yl, yh))
    out = {}
    for i, charge in enumerate(structure.charges or ()):
        if charge.region != region:
            continue
        overlap = _measure(
            structure,
            (np.clip(xl, *charge.x), np.clip(xh, *charge.x)),
            (np.clip(yl, *charge.y), np.clip(yh, *charge.y)),
        )
        out[f"charges.{i}"] = charge.conc * overlap / cell
    return out


def node_charge(structure: Structure, region: str, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """영역 ``region``의 노드 고정 전하 농도 N_t(cm^-3): 상자마다의 값의 합(식 3). 전하 상자가 없으면 0 배열."""
    return sum(node_charge_by_box(structure, region, x, y).values(), np.zeros(np.shape(x)))


def charged_regions(structure: Structure) -> tuple[str, ...]:
    """전하 상자가 하나라도 있는 영역(conc 0 상자 포함), 구조 파일의 영역 순서."""
    owners = {charge.region for charge in structure.charges or ()}
    return tuple(r.name for r in structure.regions if r.name in owners)


def charge_totals(structure: Structure) -> dict[str, float]:
    """전하 상자마다 총전하 q·conc·V_상자(C, 원통은 한 바퀴, 직교 2D는 단위 깊이당 C/cm). 키는 ``charges.<번호>``."""
    q = CONSTANTS["q"].value
    return {
        f"charges.{i}": q * charge.conc * float(_measure(structure, charge.x, charge.y))
        for i, charge in enumerate(structure.charges or ())
    }
