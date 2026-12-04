"""멀티셀 M2 할 일 1: 스트링 수직 gate 부분 덮개 기하·셀 이름, 통과 WL bias·WL 겹침 검사(devsim 없이).

기준 입력은 tests/data/multicell/string3.yaml(WL 3개 원통 스트링, 선택 wl1)이다. 거부 사례는 기준 dict를 한 곳만
바꾸고 Issue 위치(loc)를 단언한다. 기하 기대값은 검증된 구조의 YAML 값에서 다시 계산한다.
"""

from __future__ import annotations

import math
from pathlib import Path

import pytest
import yaml

from opentcad.structure import axis_nodes, load_structure, validate_structure
from opentcad.structure.geometry import mosfet_geometry
from test_structure import apply_edits, issues_of

ROOT = Path(__file__).resolve().parent.parent
STRING3 = ROOT / "tests" / "data" / "multicell" / "string3.yaml"
CELL_SHORT = ROOT / "examples" / "multicell" / "cell-short-q0.yaml"


def string3() -> dict:
    return yaml.safe_load(STRING3.read_text(encoding="utf-8"))


def locs(data: dict) -> list[str]:
    return [issue.loc for issue in issues_of(data)]


def _named(items, name):
    return next(item for item in items if item.name == name)


def test_스트링_선택_셀_기하():
    structure = load_structure(STRING3)
    geometry = mosfet_geometry(structure)
    gate = _named(structure.contacts, structure.device.gate)
    ch = _named(structure.regions, "ch")
    acceptor, *donors = structure.doping
    below = next(d for d in donors if d.y[1] == gate.y[0])
    above = next(d for d in donors if d.y[0] > gate.y[1] and d.y[0] - gate.y[1] < gate.y[1] - gate.y[0])
    assert geometry.cell == "wl1"
    assert geometry.L == pytest.approx(gate.y[1] - gate.y[0])
    assert geometry.t_ox == pytest.approx(gate.x - ch.x[1])
    assert geometry.W == pytest.approx(2 * math.pi * ch.x[1])
    assert geometry.x_j is None
    assert (geometry.n_a, geometry.n_d) == (acceptor.conc, donors[0].conc)
    assert (geometry.source_box, geometry.drain_box) == ((below.x, below.y), (above.x, above.y))
    assert (geometry.gate_region, geometry.semiconductor_region) == ("box", "ch")


def test_덮는_수직_gate는_셀이_없고_기하가_그대로다():
    structure = load_structure(CELL_SHORT)
    geometry = mosfet_geometry(structure)
    gate = _named(structure.contacts, structure.device.gate)
    ch = _named(structure.regions, "ch")
    acceptor, source, drain = structure.doping
    assert geometry.cell is None
    assert geometry.L == pytest.approx(drain.y[0] - source.y[1])
    assert geometry.t_ox == pytest.approx(gate.x - ch.x[1])
    assert geometry.W == pytest.approx(2 * math.pi * ch.x[1])
    assert (geometry.x_j, geometry.center) == (None, None)
    assert (geometry.n_a, geometry.n_d) == (acceptor.conc, source.conc)
    assert (geometry.source_box, geometry.drain_box) == ((source.x, source.y), (drain.x, drain.y))
    assert (geometry.gate_region, geometry.semiconductor_region) == ("box", "ch")


def _upper_nplus_two_steps_up() -> str:
    """선택 WL 위끝에서 y 노드 두 칸 위(nm 문자열)."""
    structure = load_structure(STRING3)
    nodes = list(axis_nodes(structure)["y"])
    top = _named(structure.contacts, "wl1").y[1]
    k = min(range(len(nodes)), key=lambda i: abs(nodes[i] - top))
    return f"{nodes[k + 2] * 1e7:.6g} nm"


# (id, 수정, 기대 loc). doping.3은 wl1 위 이웃 n+ 상자, contacts.2는 wl2다.
REJECTIONS = [
    ("통과WL-bias-빠짐", {"solve.0.bias": {"wl0": "6 V", "drain": "0.05 V"}}, "solve.0.bias"),
    (
        "drain-스윕-선택WL-bias-빠짐",
        {"solve.0.sweep": {"contact": "drain", "from": "0 V", "to": "0.1 V", "step": "50 mV"}, "solve.0.bias": {"wl0": "6 V", "wl2": "6 V"}},
        "solve.0.bias",
    ),
    # WL끼리 y 겹침은 기존 전극 노드 공유 규칙(_geometry_2d)이 뒤 전극 자리에서 거부한다.
    ("WL-y-겹침", {"contacts.2.y": ["120 nm", "190 nm"]}, "contacts.2"),
    ("gate-아래-n+", {"doping.3.y": ["129.5 nm", "160 nm"]}, "device.gate"),
]


@pytest.mark.parametrize("edits, loc", [pytest.param(e, loc, id=i) for i, e, loc in REJECTIONS])
def test_거부_위치(edits, loc):
    assert loc in locs(apply_edits(string3(), edits))


def test_위_n_plus가_두_칸_떨어지면_거부한다():
    assert locs(apply_edits(string3(), {"doping.3.y": [_upper_nplus_two_steps_up(), "160 nm"]})) == ["device.gate"]


def test_기준_스트링은_통과한다():
    assert validate_structure(string3(), "string3.yaml").device.gate == "wl1"
