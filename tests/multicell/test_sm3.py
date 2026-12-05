"""멀티셀 M3 판정(계획 mc-m3 할 일 11): 읽기 대조 배치(string-read-check, 이름에 ``check``)에서 SM3-1a·SM3-1b를 본다.

- SM3-1a: 읽기 셀 V_th와 같은 셀 gate 스윕 V_th의 차(batch-extract.json read_check sweep 행)의 max |diff|.
- SM3-1b: 읽는 차례만 다른 두 읽기(eepee·eepee-rev)의 셀 V_th 차(order 행)의 max.
- 모든 자식: 실행 카드 S3-3·S3-4·SM1-2 통과.
값은 자식 파일에서 다시 계산한다. 읽기 셀 V_th는 run.json 셀 결과의 평가점 구간 iv.csv 행을 셀 전압 오름차순으로 정렬한
``threshold_voltage``(results/format.md "셀 읽기(read)"), 스윕 V_th는 스윕 자식 extract.json 값이다. 허용치는 ``CARDS_SM3``에서 읽는다.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pytest

from opentcad.pipeline import EXIT_OK
from opentcad.results.extraction import threshold_voltage
from opentcad.verify.cards_pattern import CARDS_SM3

pytestmark = pytest.mark.slow

CHILD_CARDS = ("S3-3", "S3-4", "SM1-2")
N_READ_CHECK_CHILDREN = 13


def _json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _cards(path: Path) -> dict[str, dict]:
    return {card["id"]: card for card in _json(path / "verify.json")["cards"]}


def _children(batch_dir: Path) -> dict[str, dict]:
    return {child["label"]: child for child in _json(batch_dir / "batch.json")["children"]}


def _read_check(batch_dir: Path) -> tuple[dict, dict]:
    """(batch.json read_check 블록, batch-extract.json)."""
    return _json(batch_dir / "batch.json")["read_check"], _json(batch_dir / "batch-extract.json")


def _read_vth(batch_dir: Path, label: str, cell: str) -> float:
    """읽기 자식 하나의 셀 V_th: 그 셀 평가점 iv.csv 행을 셀 전압 오름차순으로 정렬한 threshold_voltage."""
    child = _children(batch_dir)[label]
    run_dir = batch_dir / child["path"]
    run = _json(run_dir / "run.json")
    (entry,) = [s for s in run["sweeps"] if s["name"] == child["solve"]]
    (result,) = [r for r in entry["read"]["results"] if r["cell"] == cell]
    assert result["status"] == "ok", (label, result)
    first, last = result["points"]
    with (run_dir / entry["iv"]).open(encoding="utf-8", newline="") as f:
        rows = sorted((r for r in csv.DictReader(f) if first <= int(r["point"]) <= last), key=lambda r: float(r[f"V_{cell}"]))
    drain = run["device"]["roles"]["drain"]
    vth, _ = threshold_voltage(np.array([float(r[f"V_{cell}"]) for r in rows]),
                               np.array([float(r[f"I_{drain}"]) for r in rows]), result["i_crit"])
    return vth


def _sweep_vth(batch_dir: Path, label: str) -> tuple[str, float]:
    """스윕 자식의 (gate 셀, extract.json V_th)."""
    child = _children(batch_dir)[label]
    run_dir = batch_dir / child["path"]
    cell = str(_json(run_dir / "run.json")["structure"]["device"]["gate"])
    return cell, _json(run_dir / "extract.json")["sweeps"][child["solve"]]["vth"]["value"]


def _passed_with_limit(card: dict, card_id: str) -> None:
    assert card["passed"] is True and card["limit"] == CARDS_SM3[card_id][1], card


def test_sm3_1_check_batch(string_read_check):
    batch_dir, proc = string_read_check
    output = proc["stdout"] + proc["stderr"]
    meta = _json(batch_dir / "batch.json")
    assert meta["status"] == "ok" and "diagnostics" not in meta, output
    assert len(meta["children"]) == N_READ_CHECK_CHILDREN
    for child in meta["children"]:
        assert child["status"] == "ok" and child["exit_code"] == EXIT_OK, child
    assert proc["returncode"] == EXIT_OK, output


def test_sm3_1a_check(string_read_check):
    """sweep 행마다 읽기·스윕 V_th와 diff를 자식 파일에서 다시 계산하고, 카드 값 = max |diff|."""
    batch_dir, _ = string_read_check
    block, doc = _read_check(batch_dir)
    rows = doc["sweep"]
    assert [(row["read"], row["sweep"]) for row in rows] == [(p["read"], p["sweep"]) for p in block["sweep"]], rows
    diffs = []
    for row in rows:
        cell, vth_sweep = _sweep_vth(batch_dir, row["sweep"])
        vth_read = _read_vth(batch_dir, row["read"], cell)
        assert row["cell"] == cell and row["errors"] == [], row
        assert row["vth_read"] == pytest.approx(vth_read, rel=1e-12) and row["vth_sweep"] == vth_sweep, row
        assert row["diff"] == pytest.approx(vth_read - vth_sweep, abs=1e-15), row
        diffs.append(abs(vth_read - vth_sweep))
    card = _cards(batch_dir)["SM3-1a"]
    _passed_with_limit(card, "SM3-1a")
    assert card["value"] == pytest.approx(max(diffs), rel=1e-12, abs=1e-15), (card, diffs)
    assert max(diffs) <= CARDS_SM3["SM3-1a"][1], diffs


def test_sm3_1b_check(string_read_check):
    """order 행마다 두 읽기의 셀 V_th를 다시 계산하고, 카드 값 = max(max |V_th,a − V_th,b|)."""
    batch_dir, _ = string_read_check
    block, doc = _read_check(batch_dir)
    rows = doc["order"]
    assert [[row["a"], row["b"]] for row in rows] == block["order"], rows
    maxima = []
    for row in rows:
        assert row["errors"] == [] and row["cells"], row
        vth_a = [_read_vth(batch_dir, row["a"], cell) for cell in row["cells"]]
        vth_b = [_read_vth(batch_dir, row["b"], cell) for cell in row["cells"]]
        assert row["vth_a"] == pytest.approx(vth_a, rel=1e-12) and row["vth_b"] == pytest.approx(vth_b, rel=1e-12), row
        maxima.append(max(abs(x - y) for x, y in zip(vth_a, vth_b, strict=True)))
        assert row["max_abs_diff"] == pytest.approx(maxima[-1], abs=1e-15), row
    card = _cards(batch_dir)["SM3-1b"]
    _passed_with_limit(card, "SM3-1b")
    assert card["value"] == pytest.approx(max(maxima), abs=1e-15), (card, maxima)
    assert max(maxima) <= CARDS_SM3["SM3-1b"][1], maxima


def test_sm3_check_child_cards(string_read_check):
    batch_dir, _ = string_read_check
    for label, child in _children(batch_dir).items():
        cards = _cards(batch_dir / child["path"])
        for card_id in CHILD_CARDS:
            assert cards[card_id]["passed"] is True, (label, cards.get(card_id))
