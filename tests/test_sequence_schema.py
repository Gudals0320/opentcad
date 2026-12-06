"""동작 시퀀스(sequence) solve 항목: 스키마·구조 검사·sim check 요약·배치 자식 거부(계획 mc-m5 할 일 4). devsim을 부르지 않는다.

기준 구조는 tests/data/multicell/fn-tiny.yaml이고, 거부 사례마다 그 표를 한 곳만 바꿔 위치(loc)와 문구 낱말을 본다.
"""

from __future__ import annotations

import copy
import re
from pathlib import Path

import pytest
import yaml

from opentcad import batch, cli
from opentcad.structure import BatchChild, StructureError, load_batch, load_structure, validate_structure
from opentcad.structure.batch import SEQUENCE_CHILD_REJECT

DATA = Path(__file__).parent / "data" / "multicell"
FN_TINY = DATA / "fn-tiny.yaml"
FN_TINY_LOOP = DATA / "fn-tiny-loop.yaml"
EXAMPLES = Path(__file__).parent.parent / "examples"


@pytest.fixture(scope="module")
def base() -> dict:
    return yaml.safe_load(FN_TINY.read_text(encoding="utf-8"))


def _issues(raw: dict) -> list[tuple[str, str]]:
    try:
        validate_structure(raw, "t.yaml")
    except StructureError as e:
        return [(i.loc, i.message) for i in e.issues]
    return []


def _seq(raw: dict) -> dict:
    return raw["solve"][0]["sequence"]


def _cartesian(raw):
    del raw["coordinates"]


def _two_oxide(raw):
    raw["contacts"].append({"name": "wl1", "type": "oxide", "x": "44 nm", "y": ["0 nm", "40 nm"]})


def _program_gate(raw):
    _seq(raw)["ops"][1]["gate"] = "0 V"


def _erase_gate(raw):
    _seq(raw)["ops"].append({"op": "erase", "gate": "16 V", "t": "1e-6 s"})


def _read_t(raw):
    _seq(raw)["ops"][0]["t"] = "1 s"


def _t_zero(raw):
    _seq(raw)["ops"][1]["t"] = "0 s"


def _t_bare(raw):
    _seq(raw)["ops"][1]["t"] = 1e-6


def _barrier_volt(raw):
    _seq(raw)["tunneling"] = {"barrier": "3.1 V"}


def _with_sweep(raw):
    raw["solve"][0]["sweep"] = {"contact": "gate", "from": "0 V", "to": "1 V", "step": "50 mV"}


def _two_items(raw):
    raw["solve"].append({"name": "idvg", "bias": {"drain": "0.05 V"}, "sweep": {"contact": "gate", "from": "0 V", "to": "1 V", "step": "50 mV"}})


def _bias_cell(raw):
    raw["solve"][0]["bias"]["gate"] = "0 V"


def _no_drain(raw):
    del raw["solve"][0]["bias"]


def _no_trap_box(raw):
    del raw["charges"]


def _first_not_read(raw):
    del _seq(raw)["ops"][0]


REJECTIONS = [
    ("직교 좌표", _cartesian, "solve.0.sequence", "원통 좌표"),
    ("oxide 전극 둘", _two_oxide, "solve.0.sequence.cell", "다른 oxide 전극: wl1"),
    ("program gate ≤ 0", _program_gate, "solve.0.sequence.ops.1.gate", "program gate는 0 V보다 커야"),
    ("erase gate ≥ 0", _erase_gate, "solve.0.sequence.ops.3.gate", "erase gate는 0 V보다 작아야"),
    ("read에 t", _read_t, "solve.0.sequence.ops.0.t", "read op에는 t를"),
    ("t ≤ 0", _t_zero, "solve.0.sequence.ops.1.t", "0 s보다 커야"),
    ("단위 없는 t", _t_bare, "solve.0.sequence.ops.1.t", "시간에 단위가 없다"),
    ("barrier 단위 V", _barrier_volt, "solve.0.sequence.tunneling.barrier", "에너지에 쓸 수 없는 단위 'V'"),
    ("sequence와 sweep 함께", _with_sweep, "solve.0", "sweep·read·sequence 가운데 하나만"),
    ("solve 항목 둘", _two_items, "solve.0.sequence", "유일한 solve 항목"),
    ("bias에 cell", _bias_cell, "solve.0.bias.gate", "bias를 줄 수 없다"),
    ("bias에 drain 없음", _no_drain, "solve.0.bias", "drain bias가 필요하다"),
    ("트랩층 전하 상자 없음", _no_trap_box, "solve.0.sequence", "트랩층"),
    ("ops[0]이 read가 아님", _first_not_read, "solve.0.sequence.ops.0.op", "ops[0]은 read"),
]


def test_fn_tiny_passes_with_defaults():
    structure = load_structure(FN_TINY)
    seq = structure.solve[0].sequence
    assert (seq.cell, seq.start, [op.op for op in seq.ops]) == ("gate", 0.13, ["read", "program", "read"])
    assert [op.checkpoint_kind for op in seq.ops] == ["none", "decade", "none"]
    assert (seq.tunneling.barrier, seq.tunneling.mass, seq.dvth_max) == (3.1, 0.42, 0.05)
    assert seq.ops[1].gate == 18.0 and seq.ops[1].t == 1e-6
    assert "sequence" in structure.model_dump(mode="json", by_alias=True)["solve"][0]


def test_fn_tiny_loop_passes_without_reads():
    op = load_structure(FN_TINY_LOOP).solve[0].sequence.ops[0]
    assert (op.op, op.gate, op.t, op.checkpoint_kind) == ("program", 18.0, 1e-6, "none")


def test_units_and_retain_any_gate(base):
    raw = copy.deepcopy(base)
    _seq(raw)["tunneling"] = {"barrier": "3.2 eV", "mass": 0.5}
    _seq(raw)["dvth_max"] = "20 mV"
    _seq(raw)["ops"].append({"op": "retain", "gate": "0 V", "t": "3.15e8 s"})
    seq = validate_structure(raw, "t.yaml").solve[0].sequence
    assert (seq.tunneling.barrier, seq.tunneling.mass, seq.dvth_max) == (3.2, 0.5, pytest.approx(0.02))
    assert seq.ops[3].checkpoint_kind == "none"


@pytest.mark.parametrize(("case", "change", "loc", "word"), REJECTIONS, ids=[r[0] for r in REJECTIONS])
def test_rejections(base, case, change, loc, word):
    raw = copy.deepcopy(base)
    change(raw)
    issues = _issues(raw)
    assert any(i_loc == loc and word in message for i_loc, message in issues), issues


@pytest.mark.parametrize("path", [DATA / "tiny-cyl-q0.yaml", EXAMPLES / "multicell" / "string1-s30-read-p.yaml", EXAMPLES / "mosfet2d.yaml"])
def test_dump_without_sequence_has_no_key(path):
    for entry in load_structure(path).model_dump(mode="json", by_alias=True)["solve"]:
        assert "sequence" not in entry


def test_sim_check_summary_line(capsys):
    assert cli.main(["check", str(FN_TINY)]) == 0
    assert "  pe: sequence: 셀 gate, op 3개(read, program, read), 시작 0.13 V, bias drain 0.05 V" in capsys.readouterr().out.splitlines()


def test_sim_check_rejects_positive_erase(tmp_path, base, capsys):
    raw = copy.deepcopy(base)
    _erase_gate(raw)
    path = tmp_path / "fn-tiny-erase.yaml"
    path.write_text(yaml.safe_dump(raw, allow_unicode=True), encoding="utf-8")
    assert cli.main(["check", str(path)]) == 1
    assert re.search(r"solve\.0\.sequence\.ops\.3\.gate: erase gate는", capsys.readouterr().err)


def test_batch_list_rejects_sequence_child(tmp_path):
    (tmp_path / "fn-tiny.yaml").write_bytes(FN_TINY.read_bytes())
    path = tmp_path / "list.yaml"
    path.write_text("batch_version: 1\nname: seq\nchildren: [fn-tiny.yaml]\n", encoding="utf-8")
    with pytest.raises(StructureError) as e:
        load_batch(path)
    assert [(i.loc, i.message) for i in e.value.issues] == [("children.0", f"fn-tiny.yaml: {SEQUENCE_CHILD_REJECT}")]


def test_run_batch_rejects_sequence_child(tmp_path):
    child = BatchChild("fn-tiny.pe", load_structure(FN_TINY), FN_TINY.read_text(encoding="utf-8"))
    with pytest.raises(ValueError, match=re.escape(f"children.0: {SEQUENCE_CHILD_REJECT}")):
        batch.run_batch([child], tmp_path / "out", name="t")
    assert not (tmp_path / "out").exists()
