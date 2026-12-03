"""나노 카드 S6-1…S6-4(docs/testing.md 6단계 표, §0.8) 시험. devsim 불필요.

합성 배치 폴더는 `_nano_synth.make_nano_batch`다. 카드마다 통과·실패·해당 없음 사례를 두고, 기대값(DIBL, Ion, Ioff, ΔV_th,
E_1/q, 계면 n 비, 봉우리 깊이)은 합성 입력과 정의 식에서 다시 계산한다.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from _nano_synth import (
    LONG_INPUT,
    LONG_STOP,
    NM,
    PROFILE_DG,
    PROFILE_OFF,
    SHORT_INPUT,
    SHORT_L,
    V_DD,
    V_LIN,
    W_EFF,
    YS,
    drain_current,
    make_nano_batch,
)

from opentcad import pipeline
from opentcad.physics.density_gradient import estimate_subband_shift
from opentcad.results.batch import write_nano_extraction
from opentcad.verify import run_cards_nano, write_verify_nano

# 판정 허용치는 docs/testing.md 6단계 표(134–137행)의 값을 그대로 적는다(cards_nano의 상수를 import하지 않는다:
# 상수가 바뀌면 이 시험이 실패해야 한다). S6-1 59.3 ≤ SS ≤ 61.4 mV/dec, S6-2 SS ≥ 59.3 mV/dec, S6-3 7–63 mV.
S6_1_SS_RANGE = (59.3, 61.4)
S6_SS_MIN = 59.3
S6_3_RANGE = (7.0, 63.0)


def nano_cards(batch_dir: Path) -> dict:
    write_nano_extraction(batch_dir)
    cards = run_cards_nano(batch_dir)
    write_verify_nano(batch_dir, cards)
    return {card.id: card for card in cards}


def _expected_dibl(lin_vth: float, sat_vth: float) -> float:
    return (lin_vth - sat_vth) / (V_DD - V_LIN) * 1000.0  # §0.8, mV/V


# 시험 ------------------------------------------------------------------------------------------


def test_default_batch_passes_every_card_with_values_from_the_inputs(tmp_path):
    cards = nano_cards(make_nano_batch(tmp_path))
    assert list(cards) == ["S6-1", "S6-2/gaa-L20", "S6-2/fin-L20", "S6-3", "S6-4"]
    assert all(card.passed is True for card in cards.values())

    assert cards["S6-1"].value == pytest.approx(LONG_INPUT["off"]["ss_mv"], rel=1e-9)
    assert cards["S6-1"].limit == S6_1_SS_RANGE[1]

    s6_2 = cards["S6-2/gaa-L20"]
    lin, sat = SHORT_INPUT["lin"], SHORT_INPUT["sat"]
    assert s6_2.value == pytest.approx(lin["ss_mv"], rel=1e-9)
    assert s6_2.details["dibl"] == pytest.approx(_expected_dibl(lin["vth"], sat["vth"]), rel=1e-9)
    assert s6_2.details["ion"] == pytest.approx(drain_current(V_DD, length=SHORT_L, **sat), rel=1e-9)
    assert s6_2.details["ioff"] == pytest.approx(drain_current(0.0, length=SHORT_L, **sat), rel=1e-9)
    assert s6_2.details["w_eff"] == pytest.approx(W_EFF)
    assert s6_2.details["ioff_below_floor"] is False

    s6_3 = cards["S6-3"]
    dvth_mv = (LONG_INPUT["dg"]["vth"] - LONG_INPUT["off"]["vth"]) * 1e3
    e1_mv = estimate_subband_shift(3 * NM, 4 * NM) * 1e3  # tiny-box-gaa Si 단면 T = 3 nm ≤ W = 4 nm
    assert s6_3.value == pytest.approx(dvth_mv, rel=1e-9)
    assert s6_3.details["e1_mv"] == pytest.approx(e1_mv)
    assert s6_3.details["ratio"] == pytest.approx(dvth_mv / e1_mv, rel=1e-9)

    s6_4 = cards["S6-4"]
    assert s6_4.severity == "warning"
    assert s6_4.value == pytest.approx(PROFILE_DG[0] / PROFILE_OFF[0])
    assert s6_4.details["off"]["peak_depth_nm"] == pytest.approx(0.0)
    assert s6_4.details["dg"]["peak_depth_nm"] == pytest.approx((YS[1] - YS[0]) / NM)
    assert s6_4.details["dg"]["vg"] == pytest.approx(LONG_STOP)

    verify = json.loads((tmp_path / "nano-batch" / "verify.json").read_text(encoding="utf-8"))
    assert [c["id"] for c in verify["cards"]] == list(cards)


@pytest.mark.parametrize(
    ("ss_mv", "passed"),
    [
        (S6_1_SS_RANGE[0] - 0.05, False),
        (S6_1_SS_RANGE[0] + 0.05, True),
        (S6_1_SS_RANGE[1] - 0.05, True),
        (S6_1_SS_RANGE[1] + 0.05, False),
        (S6_1_SS_RANGE[0] - 0.5, False),
        (S6_1_SS_RANGE[1] + 0.5, False),
    ],
)
def test_s6_1_window_edges(tmp_path, ss_mv, passed):
    card = nano_cards(make_nano_batch(tmp_path, long={"off": {"ss_mv": ss_mv}}))["S6-1"]
    assert card.passed is passed and card.value == pytest.approx(ss_mv, rel=1e-9)


def test_s6_1_is_not_applicable_when_long_off_is_not_linear(tmp_path):
    card = nano_cards(make_nano_batch(tmp_path, long={"off": {"v_d": 0.1}}))["S6-1"]
    assert card.passed is None and "0.05 V" in card.details["reason"]


def test_s6_2_fails_on_negative_dibl_and_low_swing(tmp_path):
    sat = {"vth": SHORT_INPUT["lin"]["vth"] + 0.01}
    lin = {"ss_mv": S6_SS_MIN - 1.0}
    card = nano_cards(make_nano_batch(tmp_path, short={"lin": lin, "sat": sat}))["S6-2/gaa-L20"]
    assert card.passed is False
    assert card.details["dibl"] == pytest.approx(_expected_dibl(SHORT_INPUT["lin"]["vth"], sat["vth"]), rel=1e-9)
    assert card.details["checks"] == {"ss_lin": False, "dibl": False, "ion_gt_ioff": True}


def test_s6_2_is_not_applicable_without_short_and_unjudged_when_a_child_failed(tmp_path):
    cards = nano_cards(make_nano_batch(tmp_path / "a", with_short=False))
    assert cards["S6-2"].passed is None and cards["S6-1"].passed is True
    failed = nano_cards(make_nano_batch(tmp_path / "b", failed=("fin-L20.sat",)))
    assert failed["S6-2/fin-L20"].passed is False and "판정 못 함" in failed["S6-2/fin-L20"].details["reason"]
    assert failed["S6-2/gaa-L20"].passed is True


@pytest.mark.parametrize(
    ("shift_mv", "passed"),
    [(S6_3_RANGE[0] - 0.1, False), (S6_3_RANGE[0] + 0.1, True), (S6_3_RANGE[1] - 0.1, True), (S6_3_RANGE[1] + 0.1, False)],
)
def test_s6_3_window_edges(tmp_path, shift_mv, passed):
    vth_dg = LONG_INPUT["off"]["vth"] + shift_mv * 1e-3
    card = nano_cards(make_nano_batch(tmp_path, long={"dg": {"vth": vth_dg}}))["S6-3"]
    assert card.passed is passed and card.value == pytest.approx(shift_mv, rel=1e-6)


@pytest.mark.parametrize("shift", [S6_3_RANGE[1] * 1e-3 + 0.01, -0.01, S6_3_RANGE[0] * 1e-3 - 0.002])
def test_s6_3_fails_outside_the_window(tmp_path, shift):
    vth_dg = LONG_INPUT["off"]["vth"] + shift
    card = nano_cards(make_nano_batch(tmp_path, long={"dg": {"vth": vth_dg}}))["S6-3"]
    assert card.passed is False and card.value == pytest.approx(shift * 1e3, rel=1e-6)


def test_s6_3_and_s6_4_are_not_applicable_without_long(tmp_path):
    cards = nano_cards(make_nano_batch(tmp_path, with_long=False))
    assert [cards[c].passed for c in ("S6-1", "S6-3", "S6-4")] == [None, None, None]
    assert all("nano.long" in cards[c].details["reason"] for c in ("S6-1", "S6-3", "S6-4"))


def test_s6_4_failure_is_a_warning_that_does_not_change_the_exit_code(tmp_path):
    cards = nano_cards(make_nano_batch(tmp_path, long={"dg": {"profile": PROFILE_OFF}}))
    card = cards["S6-4"]
    assert card.passed is False and card.severity == "warning" and card.value == pytest.approx(1.0)
    assert card.details["checks"] == {"interface_n_reduced": False, "peak_inside": False}
    assert pipeline.exit_code("ok", list(cards.values())) == pipeline.EXIT_OK


def test_batch_without_nano_is_not_applicable(tmp_path):
    batch_dir = make_nano_batch(tmp_path, with_nano=False)
    cards = run_cards_nano(batch_dir)
    assert [c.id for c in cards] == ["S6-1", "S6-2", "S6-3", "S6-4"] and all(c.passed is None for c in cards)


def test_unreadable_extraction_leaves_every_card_unjudged(tmp_path):
    batch_dir = make_nano_batch(tmp_path)
    (batch_dir / "batch-extract.json").write_text("{", encoding="utf-8")
    cards = run_cards_nano(batch_dir)
    assert all(c.passed is False and "batch-extract.json" in c.details["reason"] for c in cards)
