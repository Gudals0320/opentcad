"""5단계 판정(docs/testing.md 5단계): c20 단면 3D MOSFET과 같은 단면 2D Gmsh 자식의 폭 비교 배치에서 S5-1…S5-4를 본다.

c20 자식은 g_m 봉우리가 스윕 안에 있어 자식 S3 카드를 모두 구하므로 종료 코드는 0이어야 한다(_check_exit 규칙, E-14).
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from opentcad.pipeline import EXIT_OK
from opentcad.structure import load_batch

pytestmark = pytest.mark.slow

SPEC = load_batch(Path(__file__).resolve().parents[2] / "examples" / "mosfet3d" / "compare.yaml")
PAIRS = [{"3d": entry.three_d, "2d": entry.two_d} for entry in SPEC.width_compare]


def _json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _failed(cards: list[dict]) -> list[dict]:
    return [c for c in cards if c["passed"] is False and c.get("severity", "error") != "warning"]


@pytest.fixture(scope="session")
def batch_meta(stage5_batch):
    return _json(stage5_batch / "batch.json")


@pytest.fixture(scope="session")
def width_cards(stage5_batch):
    return {card["id"]: card for card in _json(stage5_batch / "verify.json")["cards"]}


def test_batch_exit_ok_and_four_children_ok(stage5_proc, stage5_batch, batch_meta):
    output = stage5_proc["stdout"] + stage5_proc["stderr"]
    assert batch_meta["status"] == "ok" and "diagnostics" not in batch_meta, output
    assert batch_meta["width_compare"] == PAIRS
    children = batch_meta["children"]
    assert sorted(c["label"] for c in children) == sorted(child.label for child in SPEC.children)
    assert len(children) == 4
    for child in children:
        failed = _failed(_json(stage5_batch / child["path"] / "verify.json")["cards"])
        assert child["status"] == "ok" and failed == [] and child["exit_code"] == EXIT_OK, (child, failed)
    assert _failed(_json(stage5_batch / "verify.json")["cards"]) == []
    assert stage5_proc["returncode"] == EXIT_OK, output


def test_S5_1_width_scaling(width_cards):
    card = width_cards["S5-1"]
    assert card["passed"] is True and card["value"] is not None and card["value"] <= card["limit"], card
    pairs = card["details"]["pairs"]
    assert set(pairs) == {f"{p['3d']}|{p['2d']}" for p in PAIRS}
    for row in pairs.values():
        assert set(row["contacts"]) == {"source", "drain", "body"}, row


def test_S5_2_vth_ss(width_cards):
    card = width_cards["S5-2"]
    assert card["passed"] is True and card["value"] is not None, card
    assert len(card["details"]["pairs"]) == len(PAIRS), card


def test_S5_3_equilibrium_kirchhoff(width_cards):
    card = width_cards["S5-3"]
    assert card["passed"] is True, card


def test_S5_4_z_uniformity_present(width_cards):
    card = width_cards["S5-4"]
    assert card["severity"] == "warning" and card["value"] is not None, card


def test_3d_children_run_meta(stage5_batch):
    structures = {child.label: child.structure for child in SPEC.children}
    for pair in PAIRS:
        structure = structures[pair["3d"]]
        meta = _json(stage5_batch / pair["3d"] / "run.json")
        assert meta["dimension"] == 3 == structure.dimension
        assert meta["units"]["terminal_current"] == "A"
        assert meta["device"]["W"] == pytest.approx(structure.z.width, rel=1e-12)
        assert meta["parallel"]["mkl_cbwr"] == "AUTO,STRICT"


def test_batch_report_has_width_sections(stage5_batch):
    text = (stage5_batch / "report.html").read_text(encoding="utf-8")
    for index, pair in enumerate(PAIRS):
        start = text.index(f'<section id="width-{index}">')
        section = text[start:text.index("</section>", start)]
        assert pair["3d"] in section and pair["2d"] in section
        assert section.count('src="data:image/svg+xml;base64,') == 2
        assert "그림 없음" not in section
        for heading in ("전극별 S5-1", "V_th·SS", "z 균일성(S5-4, 진단)"):
            assert f"<h3>{heading}</h3>" in section
