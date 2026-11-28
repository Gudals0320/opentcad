"""4단계 시험(docs/testing.md 4단계 표): 기준 L 스윕 배치(examples/shortchannel/batch.yaml)의 S4-1…S4-3 판정.

기준 배치는 세션에서 한 번이다(`conftest.stage4_batch`). 시험은 배치 폴더의 verify.json 카드와 batch.json·run.json을 읽을 뿐
판정 값을 새로 계산하지 않는다. S4-3(메쉬 수렴)만 `meshcheck` 마커이고 나머지는 `slow`다(사람 결정 A1과 같은 규칙):
  - `-m slow`: `--mesh-check` 없는 배치 하나(약 37분)로 S4-1·S4-2를 판정하고 S4-3이 해당 없음임을 확인한다.
  - `-m meshcheck`: `--mesh-check` 배치(반분 두 실행 포함, 약 70-80분)로 S4-3을 판정한다.
  - `-m "slow or meshcheck"`: `--mesh-check` 배치 하나를 둘이 함께 쓴다.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from opentcad.results import load_batch_meta, load_run

LENGTHS = ["L2p00", "L1p00", "L0p50", "L0p35", "L0p25"]
LABELS = [f"mosfet-2d-{length}.{solve}" for length in LENGTHS for solve in ("idvg", "idvg-sat")]
X_NODES = {"L2p00": 181, "L1p00": 155, "L0p50": 151, "L0p35": 136, "L0p25": 126}  # L별 x 노드, y는 모두 85
Y_NODES = 85
SHORTEST = ("mosfet-2d-L0p25.idvg", "mosfet-2d-L0p25.idvg-sat")
HALF_SI_NODES = 251 * 169  # 가장 짧은 L의 간격 반분 메쉬(x·y 이분 예측)
LONG_CHANNEL_DVTH_MV = 10.0  # S4-1: |ΔV_th(1 µm)| (head 결정 Q-limits)
LONG_CHANNEL_DIBL = 10.0  # S4-2: DIBL(2 µm) (head 결정 Q-limits)


def cards_of(run_dir: Path) -> dict[str, dict]:
    path = run_dir / "verify.json"
    assert path.is_file(), f"{path}가 없다"
    return {card["id"]: card for card in json.loads(path.read_text(encoding="utf-8"))["cards"]}


def batch_cards(batch) -> dict[str, dict]:
    assert (batch.path / "verify.json").is_file(), f"verify.json이 없다(종료 코드 {batch.exit_code}):\n{batch.output[-3000:]}"
    return cards_of(batch.path)


def si_nodes(meta: dict) -> int:
    return {r["name"]: r["n_nodes"] for r in meta["mesh"]["regions"]}["si"]


@pytest.mark.slow
def test_stage4_batch_exit_code(stage4_batch):
    batch = stage4_batch
    assert batch.exit_code == 0, batch.output[-3000:]
    for name in ("report.html", "batch.json", "batch-extract.json", "verify.json"):
        assert (batch.path / name).is_file(), name


@pytest.mark.slow
def test_stage4_children_complete(stage4_batch):
    batch = stage4_batch
    meta = load_batch_meta(batch.path)
    assert meta["status"] == "ok" and meta["mesh_check"] is batch.mesh_check
    assert [child["label"] for child in meta["children"]] == LABELS
    for child in meta["children"]:
        assert (child["status"], child["exit_code"]) == ("ok", 0), child
        run = load_run(batch.path / child["path"]).meta
        [sweep] = run["sweeps"]
        assert sweep["status"] == "ok" and sweep["n_requested"] == sweep["n_converged"] == 282, child["label"]
        length = child["label"].split(".")[0].rsplit("-", 1)[1]
        assert si_nodes(run) == X_NODES[length] * Y_NODES, child["label"]


@pytest.mark.slow
def test_S4_1_vth_rolloff(stage4_batch):
    card = batch_cards(stage4_batch)["S4-1"]
    assert card["passed"] is True, card
    assert card["value"] > 2
    assert abs(card["details"]["dvth_1um_mv"]) <= LONG_CHANNEL_DVTH_MV, card["details"]


@pytest.mark.slow
def test_S4_2_dibl(stage4_batch):
    card = batch_cards(stage4_batch)["S4-2"]
    assert card["passed"] is True, card
    assert card["value"] > 2
    assert card["details"]["dibl_2um_mv_per_v"] <= LONG_CHANNEL_DIBL, card["details"]


@pytest.mark.meshcheck
def test_S4_3_mesh_convergence(stage4_batch):
    batch = stage4_batch
    assert batch.mesh_check, "meshcheck 시험은 --mesh-check 배치를 쓴다"
    assert batch.exit_code == 0, batch.output[-3000:]
    card = batch_cards(batch)["S4-3"]
    assert card["passed"] is True, card
    assert card["details"]["trend_with_half"]["holds"] is True, card["details"]
    for label in SHORTEST:
        half = load_run(batch.path / label / "mesh-half").meta
        assert si_nodes(half) == HALF_SI_NODES, label
    # 가장 짧은 L 두 자식의 메쉬 수렴은 S3-5가 아니라 S4-3이 판정한다(lin: P1 단채널, sat: P5 선형 게이트 스윕 없음)
    lin, sat = (cards_of(batch.path / label)["S3-5"] for label in SHORTEST)
    assert lin["passed"] is None and "단채널: 메쉬 수렴은 S4-3" in lin["details"]["reason"], lin
    assert sat["passed"] is None and "선형 게이트 스윕이 없다" in sat["details"]["reason"], sat


@pytest.mark.slow
def test_S4_3_card_matches_run_mode(stage4_batch):
    """`--mesh-check` 없이 돌린 배치에서 S4-3은 해당 없음이고 까닭이 그 옵션을 가리킨다. 있이 돌렸으면 판정한 카드다(판정은 meshcheck 시험)."""
    card = batch_cards(stage4_batch)["S4-3"]
    if stage4_batch.mesh_check:
        assert card["passed"] is not None and "trend_with_half" in card["details"], card
    else:
        assert card["passed"] is None and "--mesh-check" in card["details"]["reason"], card


@pytest.mark.slow
def test_stage4_L2_lin_child_matches_stage3_reference(stage4_batch, stage3_reference):
    """L = 2 µm, V_d = 0.05 V 자식은 3단계 기준 실행과 입력이 같아 같은 세션의 iv.csv가 바이트로 같다(1–3단계 불변)."""
    ref = stage3_reference.run_dir / "idvg.iv.csv"
    child = stage4_batch.path / "mosfet-2d-L2p00.idvg" / "idvg.iv.csv"
    assert ref.is_file() and child.is_file()
    assert child.read_bytes() == ref.read_bytes()
