"""절연체 고정 전하 노드 값(structure/charge.py, physics/fixed_charge.md 식 3). devsim 없이 순수 numpy.

기준 입력은 tests/data/multicell/tiny-cyl.yaml(원통)과 그 직교 사본의 질화막(nit)이다. 노드는 축 노드(``axis_nodes``)를
영역 상자로 자른 텐서 격자이고, 노드 부피는 시험이 따로 계산한다: 원통은 ``cylindrical.midpoint_box_volume``, 직교는 중점
사각형 넓이. 기대 총전하는 상자마다 conc·V_상자(식 3)이고 V_상자는 구조 파일의 구간에서 계산한다.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.physics.cylindrical import midpoint_box_volume
from opentcad.physics.params import CONSTANTS
from opentcad.structure import axis_nodes
from opentcad.structure.charge import charge_totals, charged_regions, node_charge
from opentcad.structure.schema import Structure

TINY_CYL = Path(__file__).resolve().parent / "data" / "multicell" / "tiny-cyl.yaml"
NM = 1e-7
COORDINATES = ("cartesian", "cylindrical")


def load(coordinates: str, charges: list[dict]) -> Structure:
    raw = yaml.safe_load(TINY_CYL.read_text(encoding="utf-8"))
    raw["coordinates"] = coordinates
    raw["charges"] = charges
    return Structure.model_validate(raw)


def box(x: tuple[float, float], y: tuple[float, float], conc: float, region: str = "nit") -> dict:
    return {"region": region, "x": [f"{x[0]} nm", f"{x[1]} nm"], "y": [f"{y[0]} nm", f"{y[1]} nm"], "conc": conc}


def measure(coordinates: str, x: tuple[float, float], y: tuple[float, float]) -> float:
    if coordinates == "cylindrical":
        return math.pi * (x[1] - x[0]) * (x[1] + x[0]) * (y[1] - y[0])
    return (x[1] - x[0]) * (y[1] - y[0])


def region_nodes(structure: Structure, region: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """영역의 노드 좌표 (x, y)와 노드 부피(중점 사각형)."""
    r = next(r for r in structure.regions if r.name == region)
    axes = []
    for axis, (lo, hi) in (("x", r.x), ("y", r.y)):
        nodes = axis_nodes(structure)[axis]
        axes.append(nodes[(nodes >= lo - 1e-12) & (nodes <= hi + 1e-12)])
    x, y = (a.ravel() for a in np.meshgrid(*axes, indexing="ij"))
    if structure.coordinates == "cylindrical":
        return x, y, midpoint_box_volume(x, y)
    sides = []
    for nodes, coord in zip(axes, (x, y)):
        mids = np.concatenate([[nodes[0]], 0.5 * (nodes[1:] + nodes[:-1]), [nodes[-1]]])
        k = np.searchsorted(nodes, coord)
        sides.append(mids[k + 1] - mids[k])
    return x, y, sides[0] * sides[1]


CASES = {
    "영역-전체": [box((30, 36), (0, 200), 1e19)],
    "게이트-구간": [box((30, 36), (50, 150), -1e19)],
    "노드-밖-끝점": [box((31.3, 34.7), (52, 147), 5e18)],
    "두-상자-겹침": [box((30, 36), (50, 150), -1e19), box((30, 33), (40, 120), 3e18)],
}


@pytest.mark.parametrize("coordinates", COORDINATES)
@pytest.mark.parametrize("case", list(CASES))
def test_노드_전하_총량이_상자_전하와_같다(coordinates, case):
    structure = load(coordinates, CASES[case])
    x, y, volume = region_nodes(structure, "nit")
    total = float(np.sum(node_charge(structure, "nit", x, y) * volume))
    expected = sum(c.conc * measure(coordinates, c.x, c.y) for c in structure.charges)
    assert abs(total / expected - 1) <= 1e-12


@pytest.mark.parametrize("coordinates", COORDINATES)
def test_conc_0_상자는_0_배열이고_영역에_든다(coordinates):
    structure = load(coordinates, [box((36, 44), (0, 200), 1e18, region="box"), box((30, 36), (50, 150), 0.0)])
    x, y, _ = region_nodes(structure, "nit")
    assert not node_charge(structure, "nit", x, y).any()
    assert charged_regions(structure) == ("nit", "box")
    x, y, _ = region_nodes(structure, "tox")
    assert not node_charge(structure, "tox", x, y).any()


@pytest.mark.parametrize("coordinates", COORDINATES)
def test_charge_totals는_상자마다_q_conc_V(coordinates):
    structure = load(coordinates, CASES["두-상자-겹침"])
    q = CONSTANTS["q"].value
    totals = charge_totals(structure)
    assert list(totals) == ["charges.0", "charges.1"]
    for i, c in enumerate(structure.charges):
        assert totals[f"charges.{i}"] == pytest.approx(q * c.conc * measure(coordinates, c.x, c.y), rel=1e-14)
