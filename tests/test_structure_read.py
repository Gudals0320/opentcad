"""멀티셀 M3 할 일 2: solve 읽기 항목(read)의 스키마·검사·덤프 불변, 목록 파일의 읽기 자식 거부(devsim 없이).

기준 입력은 tests/data/multicell/string3-read.yaml(WL 3개 원통 스트링, 세 셀 읽기)이다. 거부 사례는 기준 dict를
한 곳만 바꾸고 Issue 위치(loc)와 문구 조각을 단언한다.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
import yaml

from opentcad import cli
from opentcad.structure import StructureError, load_batch, load_structure
from opentcad.structure.validate import validate_structure
from test_structure import DEL, apply_edits, base, base2d, issues_of

ROOT = Path(__file__).resolve().parent.parent
READ = ROOT / "tests" / "data" / "multicell" / "string3-read.yaml"
EXAMPLES = ["examples/multicell/string3-s30-ppe.yaml", "examples/mosfet2d.yaml", "examples/diode1d.yaml"]
# 고치기 전(read 도입 전) 덤프의 solve 항목 키 순서.
SWEEP_KEYS = ["name", "sweep", "bias", "extract_vth_ss"]
# at(V_read) 없는 M3 읽기 예제: 덤프(run.json structure와 같은 호출)에 at 키가 없어야 한다
READ_EPE = ROOT / "examples" / "multicell" / "string3-s30-read-epe.yaml"


def string3_read() -> dict:
    return yaml.safe_load(READ.read_text(encoding="utf-8"))


def _read_entry(cells: list[str], bias: dict[str, str]) -> dict:
    return {"name": "read", "bias": bias, "read": {"cells": cells, "start": ["0 V"] * len(cells)}}


def test_읽기_check_통과와_읽기_줄(capsys):
    assert cli.main(["check", str(READ)]) == 0
    assert "  read: 읽기 wl0, wl1, wl2(시작 -0.69, 1.46, -0.69 V)" in capsys.readouterr().out


def test_읽기_덤프에_sweep_키가_없다():
    structure = load_structure(READ)
    for dump in (structure.model_dump(), structure.model_dump(mode="json", by_alias=True)):
        assert list(dump["solve"][0]) == ["name", "read", "bias", "extract_vth_ss"]


@pytest.mark.parametrize("rel", EXAMPLES)
def test_기존_구조의_solve_덤프_키가_그대로다(rel):
    structure = load_structure(ROOT / rel)
    for dump in (structure.model_dump(), structure.model_dump(mode="json", by_alias=True)):
        assert [list(entry) for entry in dump["solve"]] == [SWEEP_KEYS] * len(structure.solve)


SWEEP = {"contact": "wl1", "from": "1.46 V", "to": "2.06 V", "step": "10 mV"}

# (id, 수정, 기대 loc, 문구 조각)
REJECTIONS = [
    ("sweep-read-둘다", {"solve.0.sweep": SWEEP}, "solve.0", "sweep·read·sequence 가운데 하나만"),
    ("sweep-read-둘다없음", {"solve.0.read": DEL}, "solve.0", "sweep·read·sequence 가운데 하나만"),
    ("start-길이", {"solve.0.read.start": ["1 V"]}, "solve.0.read", "cells 3개, start 1개"),
    ("WL-아닌-셀", {"solve.0.read.cells.1": "source"}, "solve.0.read.cells.1", "WL)이 아니다"),
    ("같은-셀-두번", {"solve.0.read.cells.2": "wl0"}, "solve.0.read.cells.2", "겹친다"),
    ("drain-없는-bias", {"solve.0.bias.drain": DEL}, "solve.0.bias", "drain bias가 필요하다"),
    ("통과WL-빠짐", {"solve.0.bias.wl2": DEL}, "solve.0.bias", "통과 WL 전극 'wl2'"),
]


@pytest.mark.parametrize("edits, loc, word", [pytest.param(e, loc, w, id=i) for i, e, loc, w in REJECTIONS])
def test_거부_위치(edits, loc, word):
    issues = issues_of(apply_edits(string3_read(), edits))
    assert any(issue.loc == loc and word in issue.message for issue in issues), issues


def test_1D에_read를_거부한다():
    data = apply_edits(base(), {"solve": [_read_entry(["anode"], {})]})
    assert "solve.0.read" in [issue.loc for issue in issues_of(data)]


def test_직교_전하없는_mosfet2d에_read를_거부한다():
    data = base2d()
    device = data["device"]
    data = apply_edits(data, {"solve": [_read_entry([device["gate"]], {device["drain"]: "0.05 V"})]})
    issues = issues_of(data)
    assert any(issue.loc == "solve.0.read" and "H-10b" in issue.message for issue in issues), issues


def test_목록_파일의_읽기_자식을_거부한다(tmp_path):
    shutil.copy(READ, tmp_path / READ.name)
    path = tmp_path / "batch.yaml"
    path.write_text(f"batch_version: 1\nname: x\nchildren:\n  - {READ.name}\n", encoding="utf-8")
    with pytest.raises(StructureError) as exc:
        load_batch(path)
    assert [(i.loc, "읽기(read) solve 자식은 pattern·read_check 목록에서만" in i.message) for i in exc.value.issues] == [
        ("children.0", True)
    ]


def test_읽기_at을_받아_덤프에_남긴다():
    structure = validate_structure(apply_edits(string3_read(), {"solve.0.read.at": ["0.5 V", "0.75 V", "1 V"]}), "t.yaml")
    assert structure.solve[0].read.at == [0.5, 0.75, 1.0]
    for dump in (structure.model_dump(), structure.model_dump(mode="json", by_alias=True)):
        assert list(dump["solve"][0]["read"]) == ["cells", "start", "at"]
        assert dump["solve"][0]["read"]["at"] == [0.5, 0.75, 1.0]


def test_at_없는_읽기_덤프에_at_키가_없다():
    structure = load_structure(READ_EPE)
    for dump in (structure.model_dump(), structure.model_dump(mode="json", by_alias=True)):
        reads = [entry["read"] for entry in dump["solve"] if "read" in entry]
        assert reads and [list(read) for read in reads] == [["cells", "start"]] * len(reads)


# (id, at, 기대 loc, 메시지 조각): 순서·중복은 ReadSpec 검사(위치 solve.0.read, 메시지에 at.<j>), 형·빈 목록은 스키마
AT_REJECTIONS = [
    ("내림차순", ["2 V", "1.7 V"], "solve.0.read", "at.1"),
    ("같은-값", ["1.7 V", "1.85 V", "1.85 V"], "solve.0.read", "at.2"),
    ("빈-목록", [], "solve.0.read.at", ""),
    ("단위-없음", ["1.7 V", 2], "solve.0.read.at.1", ""),
]


@pytest.mark.parametrize("at, loc, word", [pytest.param(a, loc, w, id=i) for i, a, loc, w in AT_REJECTIONS])
def test_at_거부_위치(at, loc, word):
    issues = issues_of(apply_edits(string3_read(), {"solve.0.read.at": at}))
    assert any(issue.loc == loc and word in issue.message for issue in issues), issues
