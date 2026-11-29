"""실행 1의 실제 1D 비교 배치에서 S4-4·S4-5와 모델별 리포트 진단을 확인한다."""

from __future__ import annotations

import json
import re

import pytest

pytestmark = pytest.mark.slow

BGN = "bandgap_narrowing.slotboom"
FD = "statistics.fermi_dirac"


@pytest.fixture(scope="session")
def comparison_cards(stage4b_batch):
    verify = json.loads((stage4b_batch / "verify.json").read_text(encoding="utf-8"))
    return {card["id"]: card for card in verify["cards"]}


def model_check(cards, model, quantity):
    card = cards[f"S4-5:{model}"]
    (check,) = (c for c in card["details"]["checks"] if c["quantity"] == quantity)
    assert check["passed"] is True, check
    return check


def test_S4_4_off_matches_baseline(comparison_cards):
    card = comparison_cards["S4-4"]
    assert card["passed"] is True and card["value"] <= card["limit"], card
    labels = card["details"]["labels"]
    assert list(labels) == ["diode-n20-off.forward"]
    assert labels["diode-n20-off.forward"]["passed"] is True


def test_S4_5_bgn_forward_increase(comparison_cards):
    check = model_check(comparison_cards, BGN, "i_fwd_rel")
    assert check["delta"] > 0 and 0.3 <= check["ratio"] <= 3, check


def test_S4_5_fd_vbi_increase(comparison_cards):
    check = model_check(comparison_cards, FD, "vbi_shift")
    assert check["delta"] > 0 and 0.3 <= check["ratio"] <= 3, check


def test_S4_5_fd_neutral_psi_unchanged(comparison_cards):
    check = model_check(comparison_cards, FD, "psi_p_neutral")
    assert 0 <= check["delta"] <= 1e-3, check


def test_model_report_shows_bias_path_and_newton_points(stage4b_batch):
    page = (stage4b_batch / "report.html").read_text(encoding="utf-8")
    missing_paths = []
    for model in (BGN, FD):
        section_id = re.sub(r"[^A-Za-z0-9]+", "-", model)
        start = page.index(f'<section id="model-{section_id}">')
        section = page[start:page.index("</section>", start)]
        tables = re.findall(r"<table\b[^>]*>.*?</table>", section, flags=re.S)
        (points,) = (table for table in tables if "<th>끈 반복</th>" in table and "<th>켬 반복</th>" in table)
        assert "<th>끈 시도</th>" in points and "<th>켬 시도</th>" in points
        assert re.findall(r'<th scope="row">(\d+)</th>', points) == [str(i) for i in range(13)], model
        paragraphs = re.findall(r"<p\b[^>]*>([^<]*)</p>", section)
        if not any(all(term in p for term in ("열평형", "anode", "0.6 V")) for p in paragraphs):
            missing_paths.append(model)
    assert not missing_paths, f"모델 절에 열평형 → anode 순방향 바이어스 경로 문장이 없다: {missing_paths}"
