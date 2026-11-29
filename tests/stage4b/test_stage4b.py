"""실제 모델 비교 배치에서 S4-4·S4-5와 리포트 진단을 확인한다."""

from __future__ import annotations

import json
import re
import shutil

import pytest
from test_stage1_invariance import BASELINE, SWEEPS, TOLERANCE, compare_to_baseline

from opentcad.results import load_run

pytestmark = pytest.mark.slow

BGN = "bandgap_narrowing.slotboom"
FD = "statistics.fermi_dirac"
VS = "velocity_saturation.philips_fulljac"
II = "impact_ionization.vanoverstraeten"
DG = "density_gradient.electron"

REFERENCE_LABELS = {
    "diode-n20-off.forward",
    "diode-off.forward",
    "diode-off.reverse",
    "mos-L0p50-vsoff.lin",
    "mos-L0p50-vsoff.sat",
    "mos-L0p50-off.sat",
    "mos-L2p00-off.idvg",
}


@pytest.fixture(scope="session")
def comparison_cards(stage4b_batch):
    verify = json.loads((stage4b_batch / "verify.json").read_text(encoding="utf-8"))
    return {card["id"]: card for card in verify["cards"]}


def model_check(cards, model, quantity):
    card = cards[f"S4-5:{model}"]
    assert card["passed"] is True, card
    (check,) = (c for c in card["details"]["checks"] if c["quantity"] == quantity)
    assert check["passed"] is True, check
    return check


def test_S4_4_off_matches_baseline(comparison_cards):
    card = comparison_cards["S4-4"]
    assert card["passed"] is True and card["value"] <= card["limit"], card
    labels = card["details"]["labels"]
    assert set(labels) == REFERENCE_LABELS
    assert all(label["passed"] is True for label in labels.values()), labels


def test_stage4b_diode_off_matches_stage1_baseline(stage4b_batch, tmp_path):
    for sweep in SWEEPS:
        filename = f"{sweep}.iv.csv"
        shutil.copyfile(stage4b_batch / f"diode-off.{sweep}" / filename, tmp_path / filename)
    result = compare_to_baseline(tmp_path, BASELINE)
    assert result["n_compared"] > 0 and result["max_e"] <= TOLERANCE, result


def test_S4_5_vs_ion_decrease(comparison_cards):
    check = model_check(comparison_cards, VS, "ion_rel")
    assert check["delta"] < 0 and 0.3 <= check["ratio"] <= 3, check
    assert check["relative_error"] == {"off": 1e-12, "on": 1e-12}, check


def test_S4_5_vs_linear_unchanged(comparison_cards):
    check = model_check(comparison_cards, VS, "id_lin_rel")
    assert abs(check["delta"]) <= 0.05, check
    assert check["relative_error"] == {"off": 1e-12, "on": 1e-12}, check


def test_S4_5_bgn_forward_increase(comparison_cards):
    check = model_check(comparison_cards, BGN, "i_fwd_rel")
    assert check["delta"] > 0 and 0.3 <= check["ratio"] <= 3, check


def test_S4_5_fd_vbi_increase(comparison_cards):
    check = model_check(comparison_cards, FD, "vbi_shift")
    assert check["delta"] > 0 and 0.3 <= check["ratio"] <= 3, check


def test_S4_5_fd_neutral_psi_unchanged(comparison_cards):
    check = model_check(comparison_cards, FD, "psi_p_neutral")
    assert 0 <= check["delta"] <= 1e-3, check


def test_S4_5_ii_body_current(comparison_cards):
    check = model_check(comparison_cards, II, "ib_rel")
    assert check["delta"] > 0 and 0.3 <= check["ratio"] <= 3, check


def test_S4_5_ii_drain_increase(comparison_cards):
    check = model_check(comparison_cards, II, "id_rel")
    assert check["delta"] > 0, check


def test_S4_5_ii_diode_unchanged(comparison_cards):
    check = model_check(comparison_cards, II, "diode_max_rel")
    assert 0 <= check["delta"] <= 0.01, check


def test_S4_5_dg_vth_increase(comparison_cards):
    check = model_check(comparison_cards, DG, "vth_shift")
    assert check["delta"] > 0 and 0.3 <= check["ratio"] <= 3, check


def test_S4_5_dg_interface_n_decrease(comparison_cards, stage4b_batch):
    check = model_check(comparison_cards, DG, "n_interface_ratio")
    assert 0 < check["delta"] < 1 and 0 < check["on_value"] < check["off_value"], check
    extract = json.loads((stage4b_batch / "batch-extract.json").read_text(encoding="utf-8"))
    (row,) = (r for r in extract["comparisons"] if r["model"] == DG and r["quantity"] == "n_interface_ratio")
    for side in ("off", "on"):
        run = load_run(stage4b_batch / check[side])
        (point,) = row["points"][side]
        (sweep,) = run.meta["sweeps"]
        assert point == sweep["n_requested"] - 1
        bias = run.fields(sweep["name"], point).meta["bias"]
        assert bias["gate"] == pytest.approx(2.5, abs=1e-9, rel=0)
        assert bias["drain"] == pytest.approx(0.05, abs=1e-9, rel=0)


def test_S4_5_dg_diode_unchanged(comparison_cards, stage4b_batch):
    check = model_check(comparison_cards, DG, "diode_max_rel")
    assert 0 <= check["delta"] <= 0.01, check
    extract = json.loads((stage4b_batch / "batch-extract.json").read_text(encoding="utf-8"))
    (row,) = (r for r in extract["comparisons"] if r["model"] == DG and r["quantity"] == "diode_max_rel")
    for side in ("off", "on"):
        assert set(row["points"][side]) <= set(range(6, 13)), row  # 0.05 V 격자의 0.3–0.6 V
        assert len(row["points"][side]) >= 6, row


def test_dg_report_shows_full_diode_sweeps_as_diagnostics(stage4b_batch):
    page = (stage4b_batch / "report.html").read_text(encoding="utf-8")
    start = page.index('<section id="model-density-gradient-electron">')
    section = page[start:page.index("</section>", start)]
    start = section.index("<h3>다이오드 점별 차(진단)</h3>")
    table = section[start:section.index("</table>", start)]
    assert "판정 범위(0.3–0.6 V)" in table
    assert table.count('<th scope="row">diode-dg.forward</th>') == 16
    assert table.count('<th scope="row">diode-dg.reverse</th>') == 20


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
