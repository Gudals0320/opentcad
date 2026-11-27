"""3단계 시험(docs/testing.md 3단계 표): 기준 MOSFET(examples/mosfet2d.yaml)의 S3-1…S3-7 판정.

기준 실행은 세션에서 한 번이다(`conftest.stage3_reference`). 시험은 그 결과 폴더의 verify.json 카드와 run.json을 읽을 뿐
판정 값을 새로 계산하지 않는다. S3-5(메쉬 수렴)만 `meshcheck` 마커이고 나머지 판정은 `slow`다(사람 결정 A1):
  - `-m slow`: `--mesh-check` 없는 기준 실행 하나(약 27분)로 S3-1·2·3·4·6·7을 판정하고 S3-5가 해당 없음임을 확인한다.
  - `-m meshcheck`: `--mesh-check` 실행(기준·반분 동시, 약 97분)으로 S3-5를 판정한다.
  - `-m "slow or meshcheck"`: `--mesh-check` 실행 하나를 둘이 함께 쓴다.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from opentcad.results import load_run

SS_REF_RANGE = (79.70, 79.83)  # S3-1 details ss_ref(계획 단계 실측 79.765)
CONTACTS = {"gate", "source", "drain", "body"}


def cards_of(ref) -> dict[str, dict]:
    path = ref.run_dir / "verify.json"
    assert path.is_file(), f"verify.json이 없다(종료 코드 {ref.exit_code}):\n{ref.output[-3000:]}"
    return {card["id"]: card for card in json.loads(path.read_text(encoding="utf-8"))["cards"]}


class _Item:
    """`get_closest_marker`만 있는 가짜 시험 항목."""

    def __init__(self, *marks: str) -> None:
        self.marks = set(marks)

    def get_closest_marker(self, name: str):
        return object() if name in self.marks else None


def test_mesh_check_decision(mesh_check_wanted):
    """`meshcheck` 시험이 고른 시험에 있을 때만 `--mesh-check`를 붙인다(혼자든 slow와 함께든)."""
    assert mesh_check_wanted([_Item("slow"), _Item("slow")]) is False
    assert mesh_check_wanted([_Item("slow"), _Item("meshcheck")]) is True
    assert mesh_check_wanted([_Item("meshcheck")]) is True
    assert mesh_check_wanted([_Item()]) is False
    assert mesh_check_wanted([]) is False


@pytest.mark.slow
def test_stage3_reference_exit_code(stage3_reference):
    ref = stage3_reference
    assert ref.exit_code == 0, ref.output[-3000:]
    for name in ("report.html", "extract.json", "verify.json"):
        assert (ref.run_dir / name).is_file(), name


@pytest.mark.slow
def test_stage3_reference_mesh_and_points(stage3_reference):
    meta = load_run(stage3_reference.run_dir).meta
    regions = {r["name"]: r["n_nodes"] for r in meta["mesh"]["regions"]}
    assert regions["si"] == 15385
    sweep = meta["sweeps"][0]
    assert sweep["status"] == "ok" and sweep["n_requested"] == sweep["n_converged"] == 282
    assert meta["device"]["L"] == 2e-4 and meta["device"]["t_ox"] == 1e-6


@pytest.mark.slow
def test_S3_1_ss_vs_paosah(stage3_reference):
    card = cards_of(stage3_reference)["S3-1"]
    assert card["passed"] is True, card
    assert card["value"] <= 0.05
    assert SS_REF_RANGE[0] <= card["details"]["ss_ref"] <= SS_REF_RANGE[1], card["details"]


@pytest.mark.slow
def test_S3_2_gm_mobility(stage3_reference):
    card = cards_of(stage3_reference)["S3-2"]
    assert card["passed"] is True, card
    assert card["value"] <= 0.10


@pytest.mark.slow
def test_S3_3_equilibrium_current(stage3_reference):
    card = cards_of(stage3_reference)["S3-3"]
    assert card["passed"] is True, card
    assert set(card["details"]["per_contact"]) == CONTACTS
    assert all(value <= card["limit"] for value in card["details"]["per_contact"].values()), card["details"]


@pytest.mark.slow
def test_S3_4_kirchhoff(stage3_reference):
    card = cards_of(stage3_reference)["S3-4"]
    assert card["passed"] is True, card
    assert card["value"] <= 1e-3 and card["details"]["n_points"] > 0


@pytest.mark.meshcheck
def test_S3_5_mesh_convergence(stage3_reference):
    assert stage3_reference.mesh_check, "meshcheck 시험은 --mesh-check 실행을 쓴다"
    card = cards_of(stage3_reference)["S3-5"]
    assert card["passed"] is True, card
    assert all(card["details"][key] < 1.0 for key in ("d_ss", "d_mu", "d_vth")), card["details"]
    half = load_run(stage3_reference.run_dir / "mesh-half").meta
    assert {r["name"]: r["n_nodes"] for r in half["mesh"]["regions"]}["si"] == 61009


@pytest.mark.slow
def test_S3_5_card_matches_run_mode(stage3_reference):
    """`--mesh-check` 없이 돌린 실행에서 S3-5는 해당 없음이고 까닭이 그 옵션을 가리킨다. 있이 돌렸으면 판정한 카드다(판정은 meshcheck 시험)."""
    card = cards_of(stage3_reference)["S3-5"]
    if stage3_reference.mesh_check:
        assert card["passed"] is not None and "d_ss" in card["details"], card
    else:
        assert card["passed"] is None and "--mesh-check" in card["details"]["reason"], card


@pytest.mark.slow
def test_S3_6_vth_warning(stage3_reference):
    card = cards_of(stage3_reference)["S3-6"]
    assert card["passed"] is True, card
    assert card["severity"] == "warning"


@pytest.mark.slow
def test_S3_7_reported_on_reference(stage3_reference):
    """S3-7은 다시 돌리지 않고 같은 세션의 기준 실행 verify.json에 들어 있는 카드를 읽는다."""
    card = cards_of(stage3_reference)["S3-7"]
    assert card["passed"] is True, card
