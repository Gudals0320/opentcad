"""멀티셀 M1 할 일 1: 원통 좌표·고정 전하 입력, 절연체 사슬, 수직 gate 셀 기하, H-10b 검사 시험(devsim 없이).

기준 입력은 tests/data/multicell/tiny-cyl.yaml(원통, 수직 gate, body 없음)이다. 거부 사례는 기준을 dict로 읽어
한 곳만 바꾸고 Issue 위치(loc)를 단언한다(문구는 박지 않는다). 기하 기대값은 구조 값에서 다시 계산한다.
"""

from __future__ import annotations

import math
from pathlib import Path

import pytest
import yaml

from opentcad import cli
from opentcad.structure import validate_structure
from opentcad.structure.geometry import _mosfet_geometry_vertical, mosfet_geometry
from test_structure import DEL, apply_edits, base, issues_of

TINY_CYL = Path(__file__).resolve().parent / "data" / "multicell" / "tiny-cyl.yaml"
CHARGE = {"region": "nit", "x": ["30 nm", "36 nm"], "y": ["0 nm", "200 nm"], "conc": -1e19}


def cyl() -> dict:
    return yaml.safe_load(TINY_CYL.read_text(encoding="utf-8"))


def locs(data: dict) -> list[str]:
    return [issue.loc for issue in issues_of(data)]


# (id, 수정, 기대 loc)
REJECTIONS = [
    ("원통-3D", {"dimension": 3}, "coordinates"),
    ("원통-gmsh", {"mesh.mesher": "gmsh"}, "mesh.mesher"),
    ("원통-음의-반지름", {"doping.0.x": ["-5 nm", "25 nm"]}, "doping.0.x"),
    (
        "원통-축-위-전극",
        {"contacts": [*cyl()["contacts"], {"name": "axis", "type": "oxide", "x": "0 nm", "y": ["50 nm", "150 nm"]}]},
        "contacts.3.x",
    ),
    ("전하-없는-영역", {"charges": [{**CHARGE, "region": "nope"}]}, "charges.0.region"),
    ("전하-반도체-영역", {"charges": [{**CHARGE, "region": "ch", "x": ["15 nm", "25 nm"]}]}, "charges.0.region"),
    ("전하-영역-밖", {"charges": [{**CHARGE, "x": ["30 nm", "37 nm"]}]}, "charges.0.x"),
    ("전하-끝점-노드-밖", {"charges": [{**CHARGE, "y": ["0 nm", "53 nm"]}]}, "charges.0.y"),
    ("전하-gmsh", {"coordinates": DEL, "mesh.mesher": "gmsh", "charges": [CHARGE]}, "charges"),
    ("수평-gate-body-없음", {"contacts.0": {"name": "gate", "type": "oxide", "x": ["36 nm", "44 nm"], "y": "200 nm"}}, "device.body"),
    ("수직-gate-채널-안-덮음", {"contacts.0.y": ["60 nm", "150 nm"]}, "device.gate"),
    ("원통-DG", {"physics.models": ["poisson", "continuity", "srh", "mobility.constant", "density_gradient.electron"]}, "physics.models.4"),
    ("직교-전하없음-from", {"coordinates": DEL, "solve.0.sweep.from": "0.1 V"}, "solve.0.sweep.from"),
    ("원통-drain-from", {"solve.0.sweep": {"contact": "drain", "from": "0.1 V", "to": "1 V", "step": "0.1 V"}, "solve.0.bias": {"gate": "1 V"}}, "solve.0.sweep.from"),
    ("gmsh-사슬-거부", {"coordinates": DEL, "mesh.mesher": "gmsh"}, "regions.3"),
]


@pytest.mark.parametrize("edits, loc", [pytest.param(e, loc, id=i) for i, e, loc in REJECTIONS])
def test_거부_위치(edits, loc):
    assert loc in locs(apply_edits(cyl(), edits))


def test_사슬_밖_절연체_섬은_거부한다():
    data = cyl()
    data["mesh"]["x"].append({"at": "50 nm", "spacing": "2 nm"})
    data["regions"].append({"name": "isl", "material": "SiO2", "x": ["46 nm", "50 nm"], "y": ["0 nm", "50 nm"]})
    assert locs(data) == [f"regions.{len(data['regions']) - 1}"]


def test_전하는_2D에서만_쓴다():
    data = base()
    data["charges"] = [{"region": "si", "x": ["0 um", "1 um"], "y": ["0 um", "1 um"], "conc": 1e18}]
    assert "charges" in locs(data)


@pytest.mark.parametrize(
    "edits",
    [
        pytest.param({}, id="사슬-수직gate-body없음"),
        pytest.param({"solve.0.sweep.from": "-0.5 V"}, id="H10b-원통-음"),
        pytest.param({"solve.0.sweep.from": "0.5 V"}, id="H10b-원통-양"),
        pytest.param({"coordinates": DEL, "charges": [CHARGE], "solve.0.sweep.from": "-0.5 V"}, id="H10b-전하-음"),
        pytest.param({"charges": [CHARGE, {**CHARGE, "y": ["50 nm", "150 nm"], "conc": 0}]}, id="겹치는-전하-더함"),
    ],
)
def test_받는_구조(edits):
    assert validate_structure(apply_edits(cyl(), edits), "t.yaml") is not None


def test_직교_전하없는_dump에는_새_키가_없다():
    cartesian = validate_structure(apply_edits(cyl(), {"coordinates": DEL}), "t.yaml").model_dump()
    assert "coordinates" not in cartesian and "charges" not in cartesian
    cylindrical = validate_structure(apply_edits(cyl(), {"charges": [CHARGE]}), "t.yaml").model_dump()
    assert cylindrical["coordinates"] == "cylindrical" and len(cylindrical["charges"]) == 1


@pytest.mark.parametrize("coordinates", ["cylindrical", "cartesian"])
def test_수직_gate_기하(coordinates):
    edits = {} if coordinates == "cylindrical" else {"coordinates": DEL}
    structure = validate_structure(apply_edits(cyl(), edits), "t.yaml")
    regions = {r.name: r for r in structure.regions}
    contacts = {c.name: c for c in structure.contacts}
    donors = sorted((d for d in structure.doping if d.species == "donor"), key=lambda d: d.y[0])
    radius = regions["ch"].x[1]
    geometry = mosfet_geometry(structure)
    assert geometry == _mosfet_geometry_vertical(structure)
    assert geometry.L == pytest.approx(donors[1].y[0] - donors[0].y[1])
    assert geometry.W == pytest.approx(2 * math.pi * radius if coordinates == "cylindrical" else 1.0)
    assert geometry.t_ox == pytest.approx(contacts["gate"].x - radius)
    assert geometry.x_j is None
    assert geometry.n_a == sum(d.conc for d in structure.doping if d.species == "acceptor")
    assert geometry.n_d == donors[0].conc
    assert (geometry.gate_region, geometry.semiconductor_region) == ("box", "ch")


def test_mesh_check는_원통_구조에_사용_오류다(tmp_path, monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("DEVSIM 실행 전에 거부해야 한다")

    monkeypatch.setattr(cli.pipeline, "run_one", forbidden)
    assert cli.main(["run", str(TINY_CYL), "--out", str(tmp_path), "--mesh-check"]) == 2
