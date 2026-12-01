"""6단계 6b 장채널 판정(docs/testing.md 6단계): GAA 나노시트(L = 1 um)의 density gradient 끔·켬 쌍 배치에서 S6-1·S6-3·S6-4를 본다.

S6-4는 진단(warning 등급)이라 값이 유한한 카드가 있는지만 본다.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from opentcad.pipeline import EXIT_OK
from opentcad.structure import load_batch

pytestmark = pytest.mark.slow

SPEC = load_batch(Path(__file__).resolve().parents[2] / "examples" / "nanosheet" / "long.yaml")


def _json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _failed(cards: list[dict]) -> list[dict]:
    return [c for c in cards if c["passed"] is False and c.get("severity", "error") != "warning"]


@pytest.fixture(scope="session")
def long_cards(stage6_long_batch):
    return {card["id"]: card for card in _json(stage6_long_batch / "verify.json")["cards"]}


def test_batch_exit_ok_and_two_children_ok(stage6_long_proc, stage6_long_batch):
    output = stage6_long_proc["stdout"] + stage6_long_proc["stderr"]
    meta = _json(stage6_long_batch / "batch.json")
    assert meta["status"] == "ok" and "diagnostics" not in meta, output
    children = meta["children"]
    assert len(children) == 2 and sorted(c["label"] for c in children) == sorted(child.label for child in SPEC.children)
    for child in children:
        failed = _failed(_json(stage6_long_batch / child["path"] / "verify.json")["cards"])
        assert child["status"] == "ok" and failed == [] and child["exit_code"] == EXIT_OK, (child, failed)
    assert _failed(_json(stage6_long_batch / "verify.json")["cards"]) == []
    assert stage6_long_proc["returncode"] == EXIT_OK, output


@pytest.mark.parametrize("card_id", ["S6-1", "S6-3"])
def test_S6_cards_pass(long_cards, card_id):
    card = long_cards[card_id]
    assert card["passed"] is True and card["value"] is not None, card


def test_S6_4_card_present_and_finite(long_cards):
    card = long_cards["S6-4"]
    assert card["severity"] == "warning" and card["value"] is not None and math.isfinite(card["value"]), card


def test_report_has_nano_section_and_on_off_figures(stage6_long_batch):
    text = (stage6_long_batch / "report.html").read_text(encoding="utf-8")
    start = text.index('<section id="nano-long">')
    section = text[start:text.index("</section>", start)]
    assert section.count('src="data:image/svg+xml;base64,') == 2
    assert "그림 없음" not in section
    for heading in ("ΔV_th와 부띠 어림(S6-3)", "계면 n과 봉우리(S6-4, 진단)"):
        assert f"<h3>{heading}</h3>" in section
