"""멀티셀 M1 판정(계획 mc-m1 할 일 12): 갇힌 전하 배치 셋에서 SM1-1·SM1-2·SM1-3을 본다.

- trap-long(긴 게이트 원통 셀, 쌍 셋): SM1-1/<charged> 셋 통과. SM1-1d(진단)는 종료 코드 밖이다.
- planar(직교 쌍과 R0 0.1 µm·1 µm 원통 쌍): SM1-3 통과.
- trap-short(현실 셀 WL 30 nm, 쌍 둘): 해석식 전제 Q1 위반이라 SM1-1 해당 없음, ratio는 유한(진단).
- 모든 원통 자식: 실행 카드 SM1-2 통과(직교 자식에는 카드가 없다).
값은 batch-extract.json·verify.json에서 읽고 기대 허용치는 ``CARDS_SM1``에서 읽는다.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from opentcad.pipeline import EXIT_OK
from opentcad.verify.cards_multicell import CARDS_SM1

pytestmark = pytest.mark.slow

BATCH_FIXTURES = ("trap_long", "planar", "trap_short")


def _json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _cards(path: Path) -> dict[str, dict]:
    return {card["id"]: card for card in _json(path / "verify.json")["cards"]}


def _pairs(batch_dir: Path) -> list[dict]:
    return _json(batch_dir / "batch-extract.json")["pairs"]


@pytest.mark.parametrize("fixture", BATCH_FIXTURES)
def test_batch_exits_ok_with_every_child_ok(request, fixture):
    batch_dir, proc = request.getfixturevalue(fixture)
    output = proc["stdout"] + proc["stderr"]
    meta = _json(batch_dir / "batch.json")
    assert meta["status"] == "ok" and "diagnostics" not in meta, output
    for child in meta["children"]:
        assert child["status"] == "ok" and child["exit_code"] == EXIT_OK, child
    assert proc["returncode"] == EXIT_OK, output


@pytest.mark.parametrize("fixture", BATCH_FIXTURES)
def test_SM1_2_passes_on_every_cylindrical_child(request, fixture):
    batch_dir, _ = request.getfixturevalue(fixture)
    for child in _json(batch_dir / "batch.json")["children"]:
        run_dir = batch_dir / child["path"]
        cylindrical = _json(run_dir / "run.json")["device"].get("coordinates") == "cylindrical"
        card = _cards(run_dir).get("SM1-2")
        if not cylindrical:
            assert card is None, (child["label"], card)
            continue
        assert card is not None, child["label"]
        assert card["passed"] is True and card["limit"] == CARDS_SM1["SM1-2"][1], (child["label"], card)


def test_SM1_1_passes_for_every_long_gate_pair(trap_long):
    batch_dir, _ = trap_long
    cards = _cards(batch_dir)
    pairs = _pairs(batch_dir)
    assert len(pairs) == 3
    for row in pairs:
        card = cards[f"SM1-1/{row['charged']}"]
        assert row["premises"] == [] and row["ratio"] is not None, row
        assert card["passed"] is True and card["limit"] == CARDS_SM1["SM1-1"][1], card
        assert card["value"] == pytest.approx(abs(row["ratio"] - 1.0), rel=1e-12), (card, row)
        assert card["value"] <= CARDS_SM1["SM1-1"][1]


def test_SM1_3_planar_limit_passes(planar):
    batch_dir, _ = planar
    card = _cards(batch_dir)["SM1-3"]
    block = _json(batch_dir / "batch-extract.json")["planar_limit"]
    assert card["passed"] is True and card["limit"] == CARDS_SM1["SM1-3"][1], card
    expected = max(abs(e["ratio_sim"] / e["ratio_analytic"] - 1.0) for e in block["cylindrical"])
    assert len(block["cylindrical"]) == 2 and card["value"] == pytest.approx(expected, rel=1e-12), (card, block)


def test_short_cell_SM1_1_is_not_applicable_with_finite_ratio(trap_short):
    batch_dir, _ = trap_short
    cards = _cards(batch_dir)
    pairs = _pairs(batch_dir)
    assert len(pairs) == 2
    for row in pairs:
        card = cards[f"SM1-1/{row['charged']}"]
        assert row["premises"] and card["passed"] is None, (card, row)
        assert row["ratio"] is not None and math.isfinite(row["ratio"]), row
