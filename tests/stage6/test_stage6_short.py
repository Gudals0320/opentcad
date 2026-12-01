"""6단계 6b 단채널 판정(docs/testing.md 6단계): GAA·FinFET(L = 20 nm)의 lin·sat 쌍 배치에서 S6-2를 소자마다 본다.

자식 4개가 모두 ok이고 S6-2 두 카드가 통과해야 종료 코드가 0이다. W_eff는 6b 기준 소자 표의 식(GAA 2(T + W), FinFET 2H + W)을
Si 상자 변 길이에서 다시 계산한다.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from opentcad.pipeline import EXIT_OK
from opentcad.structure import load_batch
from opentcad.structure.geometry import region_boxes

pytestmark = pytest.mark.slow

SPEC = load_batch(Path(__file__).resolve().parents[2] / "examples" / "nanosheet" / "short.yaml")
LABELS = [child.label for child in SPEC.children]


def _json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _failed(cards: list[dict]) -> list[dict]:
    return [c for c in cards if c["passed"] is False and c.get("severity", "error") != "warning"]


def _w_eff(label: str) -> float:
    """Si 상자 변 길이에서 W_eff를 다시 계산한다(cm). GAA 2(T + W), FinFET 2H + W (y = T 또는 H, z = W)."""
    structure = {child.label: child.structure for child in SPEC.children}[label]
    (box,) = [b for k, b in region_boxes(structure) if structure.regions[k].material == "Si"]
    dy, dz = box[1][1] - box[1][0], box[2][1] - box[2][0]
    return 2 * (dy + dz) if label.startswith("gaa") else 2 * dy + dz


def test_batch_exit_ok_and_four_children_ok(stage6_short_proc, stage6_short_batch):
    output = stage6_short_proc["stdout"] + stage6_short_proc["stderr"]
    meta = _json(stage6_short_batch / "batch.json")
    assert meta["status"] == "ok" and "diagnostics" not in meta, output
    children = meta["children"]
    assert len(children) == 4 and sorted(c["label"] for c in children) == sorted(LABELS)
    for child in children:
        failed = _failed(_json(stage6_short_batch / child["path"] / "verify.json")["cards"])
        assert child["status"] == "ok" and failed == [] and child["exit_code"] == EXIT_OK, (child, failed)
    assert _failed(_json(stage6_short_batch / "verify.json")["cards"]) == []
    assert stage6_short_proc["returncode"] == EXIT_OK, output


def test_S6_2_both_devices_pass(stage6_short_batch):
    cards = {c["id"]: c for c in _json(stage6_short_batch / "verify.json")["cards"]}
    expected = {f"S6-2/{pair[0].rsplit('.', 1)[0]}" for pair in SPEC.nano.short}
    assert len(expected) == 2
    assert expected <= set(cards)
    for card_id in expected:
        assert cards[card_id]["passed"] is True and cards[card_id]["value"] is not None, cards[card_id]


@pytest.mark.parametrize("label", LABELS)
def test_child_run_meta(stage6_short_batch, label):
    meta = _json(stage6_short_batch / label / "run.json")
    assert meta["parallel"]["mkl_cbwr"] == "AUTO,STRICT"
    assert meta["device"]["W"] == pytest.approx(_w_eff(label), rel=1e-9)
