"""스트링 자식 예제(examples/multicell/make_strings.py 생성). DEVSIM 없음.

(a) 커밋된 예제 = 생성기 출력, (b) CHILDREN의 파일만 구조 검사·선택 셀 통과, (c) 스윕 창 = 식 S6(string.md).
"""

from __future__ import annotations

import importlib.util
import sys
from dataclasses import replace
from pathlib import Path

import pytest
import yaml

from opentcad.multicell.string import MACARONI, sweep_window
from opentcad.structure import load_structure
from opentcad.structure.geometry import mosfet_geometry

EXAMPLES = Path(__file__).resolve().parent.parent / "examples" / "multicell"
_spec = importlib.util.spec_from_file_location("make_strings", EXAMPLES / "make_strings.py")
make_strings = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(make_strings)

SPECS = {name: (spacing, rule) for name, spacing, rule in make_strings.specs()}


def test_children_match_generator(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["make_strings.py", "--check"])
    assert make_strings.main() == 0


def test_children_listed_once():
    assert make_strings.CHILDREN == list(SPECS)
    assert len(set(make_strings.CHILDREN)) == len(make_strings.CHILDREN)
    assert not set(make_strings.LISTS) & set(make_strings.CHILDREN)


@pytest.mark.parametrize("name", make_strings.CHILDREN)
def test_child_loads_with_selected_cell(name):
    structure = load_structure(EXAMPLES / f"{name}.yaml")
    assert structure.name == name
    assert mosfet_geometry(structure).cell == f"wl{SPECS[name][1].selected}"


@pytest.mark.parametrize("name", make_strings.CHILDREN)
def test_child_sweep_window_is_s6(name):
    spacing, rule = SPECS[name]
    start, stop, step = sweep_window(replace(MACARONI, spacing=spacing), rule)
    sweep = yaml.safe_load((EXAMPLES / f"{name}.yaml").read_text(encoding="utf-8"))["solve"][0]["sweep"]
    assert float(sweep["from"].split()[0]) == pytest.approx(start)
    assert float(sweep["to"].split()[0]) == pytest.approx(stop)
    assert float(sweep["step"].split()[0]) == pytest.approx(step * 1000)
