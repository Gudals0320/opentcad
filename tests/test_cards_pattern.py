"""멀티셀 M3 카드 SM3-1a·SM3-1b·SM3-2와 패턴 배치 재계산·대조 도우미(계획 mc-m3 할 일 7). devsim을 부르지 않는다.

합성 배치는 `_pattern_synth`(할 일 6)로 만들고 `write_pattern_extraction`·`write_read_check_extraction`으로 추출해 읽는다.
판정 패턴 집합은 4상태 × 3셀 = 64패턴(`multicell.patterns.codes`)이고, 한도와 경계 값은 `CARDS_SM3`에서 읽는다.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest
from _pattern_compare import compare_children, recompute_subset
from _pattern_synth import label, make_batch, read_structure, sweep_structure

from opentcad import batch
from opentcad.multicell.patterns import codes, pattern_rule
from opentcad.multicell.string import MACARONI, string_structure
from opentcad.results import load_batch_meta
from opentcad.results.batch_pattern import write_pattern_extraction
from opentcad.results.batch_read_check import write_read_check_extraction
from opentcad.verify.cards_pattern import CARDS_SM3, run_cards_pattern, run_cards_read_check, write_verify_pattern

STATES = (0.0, -3.33e18, -6.67e18, -1e19)  # 판정 패턴 집합(상태 번호 0–3)
JUDGE = codes(3, len(STATES))
SEQ = ("000", "100", "200", "300", "010", "020", "030", "001", "002", "003", "111", "222", "333", "123", "321", "213")
LEVEL = 0.712  # 상태 한 칸의 V_th 차(V): 합성 값이라 마진이 이웃 간섭보다 크기만 하면 된다


def _vth(code: str, k: int) -> float:
    d = [int(c) for c in code]
    return -0.49 + LEVEL * d[k] + 0.005 * sum(d[j] for j in (k - 1, k + 1) if 0 <= j < len(d))


def _structure(code: str):
    return string_structure(MACARONI, pattern_rule(MACARONI, code, STATES))


def _pattern_batch(tmp: Path, patterns, judge: bool, name: str = "pattern-batch") -> Path:
    children = [(_structure(c), {f"wl{k}": _vth(c, k) for k in range(3)}) for c in patterns]
    batch_dir = make_batch(tmp, children, {"pattern": {"states": list(STATES), "judge": judge}}, name=name)
    write_pattern_extraction(batch_dir)
    return batch_dir


@pytest.fixture(scope="module")
def judge_batch(tmp_path_factory) -> Path:
    return _pattern_batch(tmp_path_factory.mktemp("judge"), JUDGE, True)


def _copy(batch_dir: Path, tmp_path: Path) -> Path:
    return shutil.copytree(batch_dir, tmp_path / "copy")


def _edit_extract(batch_dir: Path, edit) -> None:
    path = batch_dir / "batch-extract.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    edit(doc)
    path.write_text(json.dumps(doc), encoding="utf-8")


def _exit(batch_dir: Path, cards) -> int:
    """batch.exit_code: 합성 자식에 수거 단계가 채우는 exit_code·mesh_half를 넣는다(자식은 모두 ok)."""
    meta = load_batch_meta(batch_dir)
    for child in meta["children"]:
        child.update(exit_code=0, mesh_half=None)
    return batch.exit_code(meta, cards)


# --- SM3-2 -----------------------------------------------------------------------------------


def test_sm3_2_passes_on_judge_set(judge_batch):
    (card,) = run_cards_pattern(judge_batch)
    assert (card.id, card.passed, card.value, card.limit) == ("SM3-2", True, len(JUDGE), CARDS_SM3["SM3-2"][1])
    assert len(JUDGE) >= CARDS_SM3["SM3-2"][1]
    assert {k: card.details[k] for k in ("n_patterns", "n_missing_vth", "n_missing_dvth", "empty_groups", "incomplete_margins",
                                         "bound")} == {"n_patterns": len(JUDGE), "n_missing_vth": 0, "n_missing_dvth": 0,
                                                       "empty_groups": [], "incomplete_margins": [], "bound": "lower"}
    assert _exit(judge_batch, [card]) == 0


def test_sm3_2_fails_below_pattern_count(tmp_path):
    subset = _pattern_batch(tmp_path, SEQ, True)
    (card,) = run_cards_pattern(subset)
    assert card.passed is False and card.value == len(SEQ) < CARDS_SM3["SM3-2"][1]
    assert card.details["checks"] == {"n_patterns_at_least_limit": False, "no_missing": True, "no_empty_groups": True,
                                      "margins_complete": True}
    assert _exit(subset, [card]) == batch.EXIT_CARD


def test_sm3_2_fails_on_missing_cell(judge_batch, tmp_path):
    """셀 하나의 V_th가 null(재시작 실패)이면 누락 1로 실패한다."""
    copy = _copy(judge_batch, tmp_path)
    child = copy / label(_structure("123")) / "extract.json"
    doc = json.loads(child.read_text(encoding="utf-8"))
    (entry,) = doc["reads"].values()
    entry["cells"][1]["vth"] = {"error": "equilibrium-at-gate: 합성"}
    child.write_text(json.dumps(doc), encoding="utf-8")
    write_pattern_extraction(copy)
    (card,) = run_cards_pattern(copy)
    assert card.passed is False and card.value == len(JUDGE)
    assert card.details["n_missing_vth"] == 1 and card.details["n_missing_dvth"] >= 1
    assert card.details["checks"]["no_missing"] is False


def test_sm3_2_fails_on_empty_group(judge_batch, tmp_path):
    copy = _copy(judge_batch, tmp_path)
    _edit_extract(copy, lambda doc: doc["positions"][2]["vth"]["3"].update(count=0))
    (card,) = run_cards_pattern(copy)
    assert card.passed is False and card.details["empty_groups"] == ["wl2/3"]
    assert [k for k, ok in card.details["checks"].items() if not ok] == ["no_empty_groups"]


def test_sm3_2_fails_on_incomplete_margin(judge_batch, tmp_path):
    copy = _copy(judge_batch, tmp_path)
    _edit_extract(copy, lambda doc: doc["margin"]["all"][1].update(complete=False))
    (card,) = run_cards_pattern(copy)
    assert card.passed is False and card.details["incomplete_margins"] == ["all/1-2"]
    assert [k for k, ok in card.details["checks"].items() if not ok] == ["margins_complete"]


def test_sm3_2_not_applicable_and_unjudged(judge_batch, tmp_path):
    copy = _copy(judge_batch, tmp_path)
    meta = load_batch_meta(copy)
    meta["pattern"]["judge"] = False
    (copy / "batch.json").write_text(json.dumps(meta), encoding="utf-8")
    (card,) = run_cards_pattern(copy)
    assert (card.passed, card.details["reason"], card.details["bound"]) == (None, "목록 pattern.judge가 false다", "lower")
    meta.pop("pattern")
    (copy / "batch.json").write_text(json.dumps(meta), encoding="utf-8")
    assert run_cards_pattern(copy)[0].passed is None
    unjudged = _copy(judge_batch, tmp_path / "u")
    (unjudged / "batch-extract.json").unlink()
    (card,) = run_cards_pattern(unjudged)
    assert (card.passed, card.value, card.details["bound"]) == (False, None, "lower")
    assert _exit(unjudged, [card]) == batch.EXIT_CARD


def test_pattern_cards_write_verify_json(judge_batch, tmp_path):
    copy = _copy(judge_batch, tmp_path)
    cards = batch._pattern_cards(copy)
    doc = json.loads((copy / "verify.json").read_text(encoding="utf-8"))
    assert [(c["id"], c["passed"]) for c in doc["cards"]] == [(c.id, c.passed) for c in cards] == [("SM3-2", True)]


# --- SM3-1a·SM3-1b ---------------------------------------------------------------------------

V_READ = {"wl0": 0.11, "wl1": 0.02, "wl2": 0.13}


def _read_check_batch(tmp: Path, sweep_offset: float | None, order_offset: float, sweep=True, order=True) -> Path:
    """읽기 000 대 wl1 gate 스윕(V_th = 읽기 + sweep_offset), 읽기 000 대 역순 읽기(wl2 V_th + order_offset)."""
    read, rev, swept = read_structure("000"), read_structure("000", order=(2, 0, 1), name="rev"), sweep_structure("000", 1)
    v_read = dict(V_READ, wl1=None) if sweep_offset is None else V_READ
    v_rev = dict(V_READ, wl2=V_READ["wl2"] + order_offset)
    block = {"sweep": [{"read": label(read), "sweep": label(swept)}] if sweep else [],
             "order": [[label(read), label(rev)]] if order else []}
    batch_dir = make_batch(tmp, [(read, v_read), (rev, v_rev), (swept, V_READ["wl1"] + (sweep_offset or 0.0))],
                           {"read_check": block})
    write_read_check_extraction(batch_dir)
    return batch_dir


@pytest.mark.parametrize(("factor", "passed"), [(0.5, True), (2.0, False)])
def test_sm3_1_limit_boundary(tmp_path, factor, passed):
    lim_a, lim_b = CARDS_SM3["SM3-1a"][1], CARDS_SM3["SM3-1b"][1]
    batch_dir = _read_check_batch(tmp_path, factor * lim_a, factor * lim_b)
    cards = {c.id: c for c in run_cards_read_check(batch_dir)}
    assert list(cards) == ["SM3-1a", "SM3-1b"]
    assert cards["SM3-1a"].value == pytest.approx(factor * lim_a, rel=1e-9)
    assert cards["SM3-1b"].value == pytest.approx(factor * lim_b, rel=1e-6)
    for card_id, card in cards.items():
        assert card.passed is passed and card.limit == CARDS_SM3[card_id][1] and card.details["bound"] == "upper"
        assert len(card.details["rows"]) == 1
    assert _exit(batch_dir, list(cards.values())) == (0 if passed else batch.EXIT_CARD)


def test_sm3_1_not_applicable_without_rows(tmp_path):
    only_order = run_cards_read_check(_read_check_batch(tmp_path / "a", 0.0, 0.0, sweep=False))
    assert [(c.id, c.passed) for c in only_order] == [("SM3-1a", None), ("SM3-1b", True)]
    assert only_order[0].details["reason"] == "목록에 read_check.sweep이 없다"
    only_sweep = run_cards_read_check(_read_check_batch(tmp_path / "b", 0.0, 0.0, order=False))
    assert [(c.id, c.passed) for c in only_sweep] == [("SM3-1a", True), ("SM3-1b", None)]
    assert only_sweep[1].details["reason"] == "목록에 read_check.order가 없다"


def test_sm3_1_unjudged(tmp_path):
    batch_dir = _read_check_batch(tmp_path, None, 0.0)
    cards = {c.id: c for c in run_cards_read_check(batch_dir)}
    assert (cards["SM3-1a"].passed, cards["SM3-1a"].value) == (False, None)
    assert cards["SM3-1a"].details["rows"][0]["diff"] is None
    (batch_dir / "batch-extract.json").unlink()
    cards = run_cards_read_check(batch_dir)
    assert [(c.id, c.passed, c.value) for c in cards] == [("SM3-1a", False, None), ("SM3-1b", False, None)]
    assert _exit(batch_dir, cards) == batch.EXIT_CARD
    meta = load_batch_meta(batch_dir)
    meta.pop("read_check")
    (batch_dir / "batch.json").write_text(json.dumps(meta), encoding="utf-8")
    assert {c.passed for c in run_cards_read_check(batch_dir)} == {None}


# --- batch-extract.json을 못 읽거나 필요한 키가 없으면 판정 못 함(SM2와 같은 규칙, E-14 종료 4) ------


def _break_extract(batch_dir: Path, how: str, drop: tuple[str, ...]) -> None:
    path = batch_dir / "batch-extract.json"
    if how == "missing":
        path.unlink()
    elif how == "invalid-json":
        path.write_text("{\"kind\": ", encoding="utf-8")
    else:
        _edit_extract(batch_dir, lambda doc: [doc.pop(key) for key in drop])


@pytest.mark.parametrize("how", ["missing", "invalid-json", "missing-key"])
def test_sm3_2_unjudged_on_unreadable_extract(judge_batch, tmp_path, how):
    copy = _copy(judge_batch, tmp_path)
    _break_extract(copy, how, ("margin",))
    (card,) = run_cards_pattern(copy)
    assert (card.id, card.passed, card.value, card.details["bound"]) == ("SM3-2", False, None, "lower")
    assert card.details["reason"]
    assert _exit(copy, [card]) == batch.EXIT_CARD == 4
    write_verify_pattern(copy, [card])
    (written,) = json.loads((copy / "verify.json").read_text(encoding="utf-8"))["cards"]
    assert (written["passed"], written["value"]) == (False, None)


@pytest.mark.parametrize("how", ["missing", "invalid-json", "missing-key"])
def test_sm3_1_unjudged_on_unreadable_extract(tmp_path, how):
    batch_dir = _read_check_batch(tmp_path, 0.0, 0.0)
    _break_extract(batch_dir, how, ("sweep", "order"))
    cards = run_cards_read_check(batch_dir)
    assert [(c.id, c.passed, c.value, c.details["bound"]) for c in cards] == [("SM3-1a", False, None, "upper"),
                                                                             ("SM3-1b", False, None, "upper")]
    assert all(c.details["reason"] for c in cards)
    assert _exit(batch_dir, cards) == batch.EXIT_CARD == 4


# --- 재계산·대조 도우미 ----------------------------------------------------------------------


def test_recompute_subset_matches_sequential_batch(judge_batch, tmp_path):
    """판정 배치에서 부분 목록을 다시 계산한 폴더 = 같은 자식으로 따로 만든 부분 목록 배치(자식·집계 바이트)."""
    seq = _pattern_batch(tmp_path / "seq", SEQ, False, name="seq")
    write_verify_pattern(seq, run_cards_pattern(seq))
    out = recompute_subset(judge_batch, seq, tmp_path / "out")
    assert [c["label"] for c in load_batch_meta(out)["children"]] == [c["label"] for c in load_batch_meta(seq)["children"]]
    assert compare_children(seq, out) == []
    for name in ("batch-extract.json", "verify.json"):
        assert (out / name).read_bytes() == (seq / name).read_bytes()


def test_compare_children_reports_changed_value(judge_batch, tmp_path):
    base, copy = _copy(judge_batch, tmp_path / "a"), _copy(judge_batch, tmp_path / "b")
    assert compare_children(base, copy) == []
    for side, jobs in ((base, 1), (copy, 2)):
        run = side / label(_structure("000")) / "run.json"
        doc = json.loads(run.read_text(encoding="utf-8"))
        doc.update(parallel={"jobs": jobs}, provenance={"host": "h", "created": f"t{jobs}", "wall_time_s": float(jobs)})
        run.write_text(json.dumps(doc), encoding="utf-8")
    assert compare_children(base, copy) == []  # run.json은 내용 대조이고 parallel·created·wall_time_s를 뺀다
    child = label(_structure("123"))
    path = copy / child / "extract.json"
    path.write_text(path.read_text(encoding="utf-8").replace(repr(_vth("123", 1)), repr(_vth("123", 1) + 1e-6), 1),
                    encoding="utf-8")
    assert compare_children(base, copy) == [f"{child}/extract.json"]
