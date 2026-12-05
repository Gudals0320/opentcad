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

from opentcad.multicell.patterns import codes, reference_code
from opentcad.multicell.string import MACARONI, sweep_window
from opentcad.structure import load_structure
from opentcad.structure.batch import load_batch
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


def test_read_children_listed_once():
    names = make_strings.READ_CHILDREN
    assert len(names) == len(set(names)) == 7 + 64
    assert not set(names) & (set(make_strings.CHILDREN) | set(make_strings.LISTS))


def _batch_codes(name: str) -> list[str]:
    batch = load_batch(EXAMPLES / f"{name}.yaml")
    return [c.label.removeprefix("string3-s30-read-").removesuffix(".read") for c in batch.children]


def test_read_check_list_loads():
    batch = load_batch(EXAMPLES / "string-read-check.yaml")
    assert len(batch.children) == 6 + 7
    assert len(batch.read_check.sweep) == 6
    assert len(batch.read_check.order) == 1


def test_judge_list_is_all_codes():
    batch = load_batch(EXAMPLES / "string-patterns.yaml")
    assert batch.pattern.judge
    assert _batch_codes("string-patterns") == codes(3, len(batch.pattern.states))


def test_seq_list_closes_on_reference_codes():
    batch = load_batch(EXAMPLES / "string-patterns-seq.yaml")
    assert not batch.pattern.judge
    states = batch.pattern.states
    seq = _batch_codes("string-patterns-seq")
    assert len(seq) == len(set(seq))
    assert {reference_code(c, k) for c in seq for k in range(3)} <= set(seq)
    assert {c[k] for c in seq for k in range(3)} == set("0123"[: len(states)])
    assert all({c[k] for c in seq} == set("0123"[: len(states)]) for k in range(3))
    assert set(seq) <= set(_batch_codes("string-patterns"))


def _vread_codes(name: str, prefix: str) -> list[str]:
    batch = load_batch(EXAMPLES / f"{name}.yaml")
    return [c.label.removeprefix(prefix).removesuffix(".read") for c in batch.children]


def _child_at(child: str) -> list[float]:
    solve = yaml.safe_load((EXAMPLES / f"{child}.yaml").read_text(encoding="utf-8"))["solve"][0]
    return [float(v.split()[0]) for v in solve["read"]["at"]]


def test_vread_children_listed_once():
    names = make_strings.VREAD_CHILDREN
    assert len(names) == len(set(names)) == 1 + 16 + 64
    assert not set(names) & (set(make_strings.CHILDREN) | set(make_strings.READ_CHILDREN) | set(make_strings.LISTS))


def test_wl1_vread_child_at():
    assert _child_at(make_strings.VREAD_WL1_CHILD) == list(make_strings.VREAD_WL1)
    assert mosfet_geometry(load_structure(EXAMPLES / f"{make_strings.VREAD_WL1_CHILD}.yaml")).cell == "wl0"


def test_seq_vread_list():
    batch = load_batch(EXAMPLES / "string-patterns-seq-vread.yaml")
    assert not batch.pattern.judge
    assert batch.pattern.states == make_strings.STATES
    assert _vread_codes("string-patterns-seq-vread", "string3-s30-vread-") == list(make_strings.SEQ)
    assert {tuple(_child_at(c)) for c in make_strings.VREAD_SEQ_CHILDREN} == {tuple(make_strings.VREAD_SEQ)}


def test_wl6_patterns_list():
    batch = load_batch(EXAMPLES / "string6-patterns.yaml")
    assert not batch.pattern.judge
    assert batch.pattern.states == make_strings.STATES2
    got = _vread_codes("string6-patterns", "string6-s30-vread-")
    assert len(got) == 64
    assert got == codes(6, len(batch.pattern.states))
    assert {tuple(_child_at(c)) for c in make_strings.VREAD_WL6_CHILDREN} == {tuple(make_strings.VREAD_WL6)}
