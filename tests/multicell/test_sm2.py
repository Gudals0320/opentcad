"""멀티셀 M2 판정(계획 mc-m2 할 일 10–11): 스트링 간섭 배치에서 SM2-1a·SM2-1b·SM2-2·SM2-2s·SM2-3을 본다.

- string-spacing(간격 목록, 이름에 ``spacing``): 간격 20–240 nm 이웃 하나 쌍, s30 거울·대칭 쌍, 단일 셀 기준.
- string-wl5(WL5 목록, 이름에 ``wl5``): 가운데 셀 거울(c2 eppee·eeppe)과 끝 셀 거울(c0 ppeee·c4 eeepp)은 같은 SM2-2
  허용치, 대칭 c2 eepee는 SM2-2s. 간격 묶음·single이 없어 SM2-1a·SM2-1b·SM2-3은 해당 없음이다.
- 모든 자식: 실행 카드 S3-3·S3-4·SM1-2 통과.
값은 batch-extract.json(식 S7–S8, multicell/string.md)에서 다시 계산해 verify.json 카드와 맞추고, 허용치는 ``CARDS_SM2``에서 읽는다.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from opentcad.pipeline import EXIT_OK
from opentcad.verify.cards_multicell import CARDS_SM2, NO_SPACING_GROUP

pytestmark = pytest.mark.slow

CHILD_CARDS = ("S3-3", "S3-4", "SM1-2")


def _json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _cards(path: Path) -> dict[str, dict]:
    return {card["id"]: card for card in _json(path / "verify.json")["cards"]}


def _extract(batch_dir: Path) -> dict:
    return _json(batch_dir / "batch-extract.json")


def _passed_with_limit(card: dict, table_id: str) -> None:
    assert card["passed"] is True and card["limit"] == CARDS_SM2[table_id][1], card


def _assert_batch_ok(batch: tuple[Path, dict], n_children: int) -> None:
    batch_dir, proc = batch
    output = proc["stdout"] + proc["stderr"]
    meta = _json(batch_dir / "batch.json")
    assert meta["status"] == "ok" and "diagnostics" not in meta, output
    assert len(meta["children"]) == n_children
    for child in meta["children"]:
        assert child["status"] == "ok" and child["exit_code"] == EXIT_OK, child
    assert proc["returncode"] == EXIT_OK, output


def _assert_mirror(card: dict, row: dict) -> None:
    """SM2-2: 거울 쌍 ΔV_th 상대 차 rel = |Δa − Δb| / 평균 |Δ|(식 S7)을 다시 계산해 카드와 맞춘다."""
    _passed_with_limit(card, "SM2-2")
    diff = abs(row["dvth_a"] - row["dvth_b"])
    rel = diff / (0.5 * (abs(row["dvth_a"]) + abs(row["dvth_b"])))
    assert card["value"] == pytest.approx(rel, rel=1e-12) and rel <= CARDS_SM2["SM2-2"][1], (card, row)


def _assert_symmetric(card: dict, row: dict) -> None:
    _passed_with_limit(card, "SM2-2s")
    assert row["unmatched"] == 0 and row["errors"] == [], row
    assert card["value"] == row["max_abs_dpsi"] and row["max_abs_dpsi"] <= CARDS_SM2["SM2-2s"][1], (card, row)


def _assert_child_run_cards(batch_dir: Path) -> None:
    for child in _json(batch_dir / "batch.json")["children"]:
        cards = _cards(batch_dir / child["path"])
        for card_id in CHILD_CARDS:
            assert cards[card_id]["passed"] is True, (child["label"], cards.get(card_id))


def test_spacing_batch_exits_ok_with_every_child_ok(string_spacing):
    _assert_batch_ok(string_spacing, 13)


def test_spacing_SM2_1a_single_cell(string_spacing):
    batch_dir, _ = string_spacing
    card = _cards(batch_dir)["SM2-1a"]
    single = _extract(batch_dir)["single"]
    _passed_with_limit(card, "SM2-1a")
    assert single["label"] == "string1-p.idvg" and single["dv"] == pytest.approx(single["vth_far"] - single["vth"], abs=1e-15), single
    assert card["value"] == pytest.approx(abs(single["dv"]), rel=1e-12), (card, single)
    assert "series" in card["details"], card


def _neighbor_group(doc: dict) -> dict:
    """선택 WL 가운데(1), 이웃 [-1]이 프로그램된 간격 묶음(간격 다섯)."""
    (group,) = [g for g in doc["groups"] if g["n_wl"] == 3 and g["selected"] == 1 and g["programmed"] == [-1]]
    assert len(group["pairs"]) == 5 and group["spacing"] == sorted(group["spacing"]), group
    return group


def test_spacing_SM2_1b_and_SM2_3_match_groups(string_spacing):
    batch_dir, _ = string_spacing
    cards = _cards(batch_dir)
    group = _neighbor_group(_extract(batch_dir))
    size = [abs(v) for v in group["dvth"]]
    far, nearest = cards["SM2-1b/n3c1p-1"], cards["SM2-3/n3c1p-1"]
    _passed_with_limit(far, "SM2-1b")
    _passed_with_limit(nearest, "SM2-3")
    assert far["value"] == pytest.approx(size[-1], rel=1e-12), (far, group)
    assert nearest["value"] == pytest.approx(size[0], rel=1e-12), (nearest, group)
    assert all(b < a for a, b in zip(size, size[1:])), group
    assert size[-1] <= CARDS_SM2["SM2-1b"][1] and size[0] >= CARDS_SM2["SM2-3"][1], group


def test_spacing_SM2_2_mirror_pair(string_spacing):
    batch_dir, _ = string_spacing
    card = _cards(batch_dir)["SM2-2/string3-s30-ppe.idvg"]
    (row,) = _extract(batch_dir)["mirror"]
    assert (row["a"], row["b"]) == ("string3-s30-ppe.idvg", "string3-s30-epp.idvg"), row
    _assert_mirror(card, row)


def test_spacing_SM2_2s_symmetric_potential(string_spacing):
    batch_dir, _ = string_spacing
    card = _cards(batch_dir)["SM2-2s/string3-s30-ppp.idvg"]
    (row,) = _extract(batch_dir)["symmetric"]
    _assert_symmetric(card, row)


def test_spacing_child_run_cards_pass(string_spacing):
    _assert_child_run_cards(string_spacing[0])


def test_spacing_superposition_diff_is_finite(string_spacing):
    batch_dir, _ = string_spacing
    (row,) = _extract(batch_dir)["superposition"]
    assert row["reference"] == "string3-s30-epe.idvg", row
    assert math.isfinite(row["diff"]) and row["diff"] == pytest.approx(row["both"] - row["sum"], abs=1e-15), row


def test_wl5_batch_exits_ok_with_every_child_ok(string_wl5):
    _assert_batch_ok(string_wl5, 7)


def test_wl5_SM2_2_middle_and_end_mirrors(string_wl5):
    batch_dir, _ = string_wl5
    cards = _cards(batch_dir)
    rows = _extract(batch_dir)["mirror"]
    assert [(row["a"], row["b"]) for row in rows] == [("string5-c2-eppee.idvg", "string5-c2-eeppe.idvg"),
                                                      ("string5-c0-ppeee.idvg", "string5-c4-eeepp.idvg")], rows
    for row in rows:
        _assert_mirror(cards[f"SM2-2/{row['a']}"], row)


def test_wl5_SM2_2s_symmetric_potential(string_wl5):
    batch_dir, _ = string_wl5
    (row,) = _extract(batch_dir)["symmetric"]
    assert row["label"] == "string5-c2-eepee.idvg", row
    _assert_symmetric(_cards(batch_dir)["SM2-2s/string5-c2-eepee.idvg"], row)


def test_wl5_spacing_cards_not_applicable(string_wl5):
    """간격 묶음·single이 없으니 접미사 없는 SM2-1a·SM2-1b·SM2-3이 해당 없음(passed None)과 까닭이다."""
    batch_dir, _ = string_wl5
    cards = _cards(batch_dir)
    assert _extract(batch_dir)["single"] is None
    assert not [card_id for card_id in cards if card_id.startswith(("SM2-1b/", "SM2-3/"))], sorted(cards)
    for card_id in ("SM2-1a", "SM2-1b", "SM2-3"):
        assert cards[card_id]["passed"] is None and cards[card_id]["value"] is None, cards[card_id]
        assert cards[card_id]["details"]["reason"], cards[card_id]
    assert cards["SM2-1b"]["details"]["reason"] == cards["SM2-3"]["details"]["reason"] == NO_SPACING_GROUP


def test_wl5_child_run_cards_pass(string_wl5):
    _assert_child_run_cards(string_wl5[0])
