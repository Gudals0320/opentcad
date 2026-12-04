"""멀티셀 M1 카드 SM1-1·SM1-1d·SM1-2·SM1-3과 S3 전제 P7(계획 mc-m1 할 일 9), M2 카드 SM2(계획 mc-m2 할 일 8). devsim을 부르지 않는다.

배치 카드는 `_trap_synth`의 합성 trap 배치(정전류법 V_th = 입력 V_th)를 `write_trap_extraction`으로 추출해 읽는다.
쌍의 전하 V_th는 기준 V_th + 목표 비 × 해석식 ΔV_th(fixed_charge.md 식 4–6, `verify.analytic`)로 정하고, 기대 limit은 `CARDS_SM1`에서 읽는다.
SM2 카드는 `_interference_synth`의 합성 간섭 배치를 `write_interference_extraction`으로 추출해 읽고, ΔV_th와 경계는 `CARDS_SM2` 한도의 배수다.
해석식 전제 Q1(L ≥ 10 × 게이트 거리)을 만족시키려고 셀의 y를 `STRETCH`배 늘린다(`cell` 그대로는 Q1 위반).
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest
from _interference_synth import make_interference_batch, structure
from _trap_synth import analytic_layers, cell, make_trap_batch, write_trap_child

from opentcad import batch
from opentcad.physics.params import MATERIALS
from opentcad.results import load_batch_meta, load_run
from opentcad.results.batch import write_interference_extraction, write_trap_extraction
from opentcad.verify import analytic, run_cards, run_cards_trap, write_verify_trap
from opentcad.verify.cards_mosfet import CELL_PREMISE, X_J_MISSING, premises
from opentcad.verify.cards_multicell import (
    CARDS_SM1,
    CARDS_SM2,
    GEOMETRY_SUMS,
    NO_SPACING_GROUP,
    run_cards_interference,
)

CONC = -1e18  # 해석식 ΔV_th ≈ 0.25–0.27 V: 전하 V_th가 합성 스윕 0–1.5 V 안에 든다
STRETCH = 3.0  # 게이트 100 nm → 300 nm ≥ 10 × 19 nm(Q1)
VTH_REF = 0.6
R0S = (None, 100.0, 1000.0)  # 직교, 원통 R0 0.1·1 µm(nm)
BASE_RATIO = 1.002  # 모든 쌍 같은 비이면 ratio_sim = ratio_analytic이다


def _stretch(data: dict) -> dict:
    def y(value: str) -> str:
        return f"{float(value.split()[0]) * STRETCH:g} nm"

    for line in data["mesh"]["y"]:
        line["at"], line["spacing"] = y(line["at"]), y(line["spacing"])
    for item in (*data["regions"], *data["doping"], *data["charges"], *data["contacts"]):
        item["y"] = [y(v) for v in item["y"]] if isinstance(item["y"], list) else y(item["y"])
    return data


def _analytic(r0: float | None) -> float:
    formula = analytic.dvth_planar if r0 is None else analytic.dvth_cylindrical
    return formula(CONC, *analytic_layers(r0))


def _batch(tmp_path: Path, ratios, *, r0s=R0S, planar_limit=True, long=True, failed=()) -> Path:
    """쌍 k: R0 r0s[k], 전하 V_th = VTH_REF + ratios[k] × 해석식. 추출(batch-extract.json)까지 쓴다."""
    shape = _stretch if long else (lambda data: data)
    pairs = [(shape(cell(f"p{k}-q0", r0=r0, conc=0.0)), VTH_REF, shape(cell(f"p{k}-qm", r0=r0, conc=CONC)),
              VTH_REF + ratio * _analytic(r0)) for k, (r0, ratio) in enumerate(zip(r0s, ratios, strict=True))]
    batch_dir = make_trap_batch(tmp_path, pairs, planar_limit=planar_limit, failed=failed)
    write_trap_extraction(batch_dir)
    return batch_dir


def _by_id(cards) -> dict:
    return {c.id: c for c in cards}


def _exit(batch_dir: Path, cards) -> int:
    """batch.exit_code: 합성 자식에 수거 단계가 채우는 exit_code·mesh_half를 넣는다(자식은 모두 ok, 카드 통과)."""
    meta = load_batch_meta(batch_dir)
    for child in meta["children"]:
        child.update(exit_code=0, mesh_half=None)
    return batch.exit_code(meta, cards)


# --- SM1-1·SM1-1d·SM1-3 통과 ------------------------------------------------------------------


def test_happy_batch_passes_sm1_1_and_sm1_3(tmp_path):
    batch_dir = _batch(tmp_path, [BASE_RATIO] * 3)
    cards = _by_id(run_cards_trap(batch_dir))
    assert list(cards) == [f"{t}/p{k}-qm.idvg" for k in range(3) for t in ("SM1-1", "SM1-1d")] + ["SM1-3"]
    for k in range(3):
        card = cards[f"SM1-1/p{k}-qm.idvg"]
        assert card.passed is True and card.limit == CARDS_SM1["SM1-1"][1]
        assert card.value == pytest.approx(BASE_RATIO - 1.0, abs=1e-7)
        assert cards[f"SM1-1d/p{k}-qm.idvg"].passed is True and cards[f"SM1-1d/p{k}-qm.idvg"].severity == "warning"
    sm1_3 = cards["SM1-3"]
    assert sm1_3.passed is True and sm1_3.limit == CARDS_SM1["SM1-3"][1]
    assert sm1_3.value <= 1e-7  # 같은 비라 ratio_sim / ratio_analytic = 1(V_th 보간 반올림만)
    gaps = [abs(1.0 - _analytic(r0) / _analytic(None)) for r0 in R0S[1:]]
    assert sm1_3.details["gap_by_r0"] == pytest.approx(gaps, abs=1e-7)
    assert _exit(batch_dir, list(cards.values())) == 0
    doc = json.loads(write_verify_trap(batch_dir, list(cards.values())).read_text(encoding="utf-8"))
    assert [c["id"] for c in doc["cards"]] == list(cards)


# --- SM1-1 실패·경고 -----------------------------------------------------------------------


def test_ratio_beyond_limit_fails_sm1_1_and_exit_4(tmp_path):
    ratio = 1.0 + CARDS_SM1["SM1-1"][1] + 0.01  # 1.06
    batch_dir = _batch(tmp_path, [ratio], r0s=(100.0,), planar_limit=False)
    cards = _by_id(run_cards_trap(batch_dir))
    card = cards["SM1-1/p0-qm.idvg"]
    assert card.passed is False and card.value == pytest.approx(ratio - 1.0, abs=1e-7)
    assert cards["SM1-3"].passed is None and "planar_limit" in cards["SM1-3"].details["reason"]
    assert _exit(batch_dir, list(cards.values())) == batch.EXIT_CARD


def test_sm1_1d_warning_stays_out_of_exit_code(tmp_path):
    ratio = 1.0 + 0.5 * (CARDS_SM1["SM1-1"][1] + CARDS_SM1["SM1-1d"][1])  # SM1-1d 허용치와 SM1-1 허용치 사이
    batch_dir = _batch(tmp_path, [ratio], r0s=(100.0,), planar_limit=False)
    cards = _by_id(run_cards_trap(batch_dir))
    assert cards["SM1-1/p0-qm.idvg"].passed is True
    assert cards["SM1-1d/p0-qm.idvg"].passed is False and cards["SM1-1d/p0-qm.idvg"].severity == "warning"
    assert _exit(batch_dir, list(cards.values())) == 0


# --- 해당 없음·판정 못 함 ---------------------------------------------------------------------


def test_q1_violation_is_not_applicable_with_ratio(tmp_path):
    batch_dir = _batch(tmp_path, [BASE_RATIO], r0s=(100.0,), planar_limit=False, long=False)
    for table_id in ("SM1-1", "SM1-1d"):
        card = _by_id(run_cards_trap(batch_dir))[f"{table_id}/p0-qm.idvg"]
        assert card.passed is None and "Q1" in card.details["reason"]
        assert card.details["ratio"] == pytest.approx(BASE_RATIO, abs=1e-7)


def test_missing_vth_is_unjudged(tmp_path):
    batch_dir = _batch(tmp_path, [BASE_RATIO] * 3, failed=("p1-qm.idvg",))
    cards = _by_id(run_cards_trap(batch_dir))
    assert cards["SM1-1/p1-qm.idvg"].passed is False and "판정 못 함" in cards["SM1-1/p1-qm.idvg"].details["reason"]
    assert cards["SM1-1/p0-qm.idvg"].passed is True
    assert cards["SM1-3"].passed is False and "쌍 1" in cards["SM1-3"].details["reason"]


def test_batch_without_trap_or_extract(tmp_path):
    batch_dir = _batch(tmp_path, [BASE_RATIO], r0s=(100.0,), planar_limit=False)
    (batch_dir / "batch-extract.json").unlink()
    assert {c.passed for c in run_cards_trap(batch_dir)} == {False}
    meta = json.loads((batch_dir / "batch.json").read_text(encoding="utf-8"))
    meta.pop("trap")
    (batch_dir / "batch.json").write_text(json.dumps(meta), encoding="utf-8")
    assert {c.passed for c in run_cards_trap(batch_dir)} == {None}


# --- SM1-3 실패 조건 --------------------------------------------------------------------------


def test_sm1_3_fails_when_cylinder_ratio_drifts(tmp_path):
    drift = 3.0 * CARDS_SM1["SM1-3"][1]
    batch_dir = _batch(tmp_path, [BASE_RATIO, BASE_RATIO * (1.0 + drift), BASE_RATIO])
    card = _by_id(run_cards_trap(batch_dir))["SM1-3"]
    assert card.passed is False and card.value == pytest.approx(drift, rel=1e-4)
    assert card.details["checks"] == {"ratio_vs_analytic": False, "pair_analytic": True, "gap_shrinks_with_r0": True}


def test_sm1_3_fails_when_a_pair_misses_analytic(tmp_path):
    ratio = 1.0 + 2.0 * CARDS_SM1["SM1-1d"][1]  # 모든 쌍 같은 비라 ratio_sim은 해석식 비와 같다
    card = _by_id(run_cards_trap(_batch(tmp_path, [ratio] * 3)))["SM1-3"]
    assert card.passed is False and card.value <= 1e-7
    assert card.details["checks"]["pair_analytic"] is False and "pair_analytic" in card.details["reason"]


def test_sm1_3_fails_when_gap_grows_with_r0(tmp_path):
    batch_dir = _batch(tmp_path, [BASE_RATIO] * 3)
    path = batch_dir / "batch-extract.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    entries = doc["planar_limit"]["cylindrical"]
    entries[0]["r0"], entries[1]["r0"] = entries[1]["r0"], entries[0]["r0"]  # 큰 차가 큰 R0에 붙는다
    path.write_text(json.dumps(doc), encoding="utf-8")
    card = _by_id(run_cards_trap(batch_dir))["SM1-3"]
    assert card.passed is False and card.details["checks"]["gap_shrinks_with_r0"] is False


# --- SM1-2와 전제 P7(실행 카드) ---------------------------------------------------------------


def _run(tmp_path: Path, r0: float | None, *, geometry: dict | None, body_null: bool = True) -> Path:
    """합성 셀 실행 하나(수직 gate). run.json에 geometry_check와 수직 gate 셀의 roles.body null을 넣는다."""
    path = write_trap_child(tmp_path / "run", _stretch(cell("run", r0=r0, conc=CONC)), VTH_REF)
    meta = json.loads((path / "run.json").read_text(encoding="utf-8"))
    if body_null:
        meta["device"]["roles"]["body"] = None
    if geometry is not None:
        meta["geometry_check"] = geometry
    (path / "run.json").write_text(json.dumps(meta, ensure_ascii=False), encoding="utf-8")
    return path


def _geometry(**override: float) -> dict:
    """원통 geometry_check 꼴. override는 region_volume 항목 값이다."""
    region = {"ch": 2.2e-16, "nit": -1.1e-16, **override}
    sums = {"region_volume": region, "contact_area": {"gate": 1e-16}, "interface_area": {"a@ch": -2e-16},
            "charge_total": {"charges.0": 0.0}}
    return {**sums, "node_volume_max": 3.1e-12, "max_rel": 3.1e-12}


def test_sm1_2_passes_on_sums_and_ignores_node_volume_max(tmp_path):
    geometry = _geometry()
    cards = run_cards(_run(tmp_path, 100.0, geometry=geometry))
    card = cards[-1]
    assert card.id == "SM1-2" and [c.id for c in cards[:-1]] == [f"S3-{k}" for k in range(1, 8)]
    expected = max(abs(v) for key in GEOMETRY_SUMS for v in geometry[key].values())
    assert card.passed is True and card.value == expected and card.limit == CARDS_SM1["SM1-2"][1]
    assert geometry["node_volume_max"] > card.limit and card.details["node_volume_max"] == geometry["node_volume_max"]


def test_sm1_2_fails_beyond_limit(tmp_path):
    bad = 2.0 * CARDS_SM1["SM1-2"][1]
    card = run_cards(_run(tmp_path, 100.0, geometry=_geometry(box=-bad)))[-1]
    assert card.id == "SM1-2" and card.passed is False and card.value == bad


def test_sm1_2_unjudged_without_sum_items(tmp_path):
    card = run_cards(_run(tmp_path, 100.0, geometry={"node_volume_max": 1e-14, "max_rel": 1e-14}))[-1]
    assert card.id == "SM1-2" and card.passed is False and card.value is None


def test_no_sm1_2_for_cartesian_or_missing_check(tmp_path):
    cartesian = run_cards(_run(tmp_path / "c", None, geometry={"charge_total": {"charges.0": 0.0}}))
    missing = run_cards(_run(tmp_path / "m", 100.0, geometry=None))
    for cards in (cartesian, missing):
        assert [c.id for c in cards] == [f"S3-{k}" for k in range(1, 8)]


@pytest.mark.parametrize(("r0", "body_null", "words"), [(100.0, True, ("원통 좌표", X_J_MISSING)),
                                                        (100.0, False, ("원통 좌표",)),
                                                        (None, True, (X_J_MISSING,))])
def test_p7_alone_gates_analytic_cards(tmp_path, r0, body_null, words):
    path = _run(tmp_path, r0, geometry=None, body_null=body_null)
    held = premises(load_run(path), {})
    assert list(held) == [CELL_PREMISE] and all(w in held[CELL_PREMISE] for w in words)
    cards = _by_id(run_cards(path))
    for card_id in ("S3-1", "S3-2", "S3-6", "S3-7"):
        assert cards[card_id].passed is None and f"{CELL_PREMISE}: " in cards[card_id].details["reason"]
    assert cards["S3-5"].passed is None and "--mesh-check" in cards["S3-5"].details["reason"]
    assert cards["S3-3"].passed is not None and cards["S3-4"].passed is not None


def test_vertical_gate_cell_with_body_is_p1_not_p7(tmp_path):
    """body 접촉이 있는 직교 수직 gate 셀은 P7 밖이고 x_j가 없어 P1 위반(해석식 카드 해당 없음)이다. 예외 없이 카드를 낸다."""
    data = cell("run", r0=None, conc=CONC)
    data["device"]["body"] = "body"
    data["contacts"].append({"name": "body", "type": "ohmic", "x": "0 nm", "y": ["60 nm", "140 nm"]})
    path = write_trap_child(tmp_path / "run", _stretch(data), VTH_REF)
    meta = json.loads((path / "run.json").read_text(encoding="utf-8"))
    # 실제 run.json처럼 Si.n_i를 넣는다(없으면 Brews 계산이 x_j보다 먼저 ValueError로 빠진다)
    n_i = MATERIALS["Si"]["n_i"].default
    meta["parameters"]["Si"]["n_i"] = {"value": n_i, "unit": "cm^-3", "source": "MATERIALS 기본값"}
    (path / "run.json").write_text(json.dumps(meta, ensure_ascii=False), encoding="utf-8")
    run = load_run(path)
    assert run.device["roles"]["body"] == "body" and run.device["x_j"] is None
    held = premises(run, {})
    assert CELL_PREMISE not in held and held["P1"] == X_J_MISSING
    cards = _by_id(run_cards(path))
    for card_id in ("S3-1", "S3-2", "S3-6", "S3-7"):
        assert cards[card_id].passed is None and f"P1: {X_J_MISSING}" in cards[card_id].details["reason"]


# --- SM2(스트링 간섭 배치) -------------------------------------------------------------------

L1A, L1B, L2, L3 = (CARDS_SM2[k][1] for k in ("SM2-1a", "SM2-1b", "SM2-2", "SM2-3"))
SPACINGS = (20, 30, 60, 120, 240)  # nm, 오름차순
GROUP = "n3c1p-1"  # WL 3·가운데 선택·이웃 [-1] 묶음
EPE30, PPE30 = "string3-s30-epe.idvg", "string3-s30-ppe.idvg"
# 간격 오름차순 ΔV_th: 최근접 2 × SM2-3 하한에서 최원 0.5 × SM2-1b 한도까지 등비로 줄어든다.
DVTH = [2.0 * L3 * (0.25 * L1B / L3) ** (k / (len(SPACINGS) - 1)) for k in range(len(SPACINGS))]
DV_SINGLE = 0.5 * L1A  # 최원 간격 기준 V_th − 단일 셀 V_th
DB = DVTH[1] * (1.0 + 0.5 * L2)  # s30 epp(이웃 [+1]) ΔV_th: 거울 쌍 상대 차가 한도 안


def _sm2_vth(spacings=SPACINGS, dvth=DVTH) -> dict[str, float]:
    """기준 V_th = 스윌 from + 0.25 V, 전하 V_th = 기준 + ΔV_th. single은 최원 기준 − DV_SINGLE, epp는 s30 기준 + DB."""
    vth = {}
    for s, d in zip(spacings, dvth, strict=True):
        ref = f"string3-s{s}-epe"
        vth[ref] = structure(ref).model_dump(by_alias=True)["solve"][0]["sweep"]["from"] + 0.25
        vth[f"string3-s{s}-ppe"] = vth[ref] + d
    vth["string3-s30-epp"] = vth["string3-s30-epe"] + DB
    vth["string1-p"] = vth[f"string3-s{spacings[-1]}-epe"] - DV_SINGLE
    return vth


def _sm2_block(spacings=SPACINGS) -> dict:
    pairs = [(f"string3-s{s}-epe.idvg", f"string3-s{s}-ppe.idvg") for s in spacings] + [(EPE30, "string3-s30-epp.idvg")]
    return {"pairs": [{"reference": r, "charged": c} for r, c in pairs], "single": "string1-p.idvg",
            "mirror": [[PPE30, "string3-s30-epp.idvg"]], "symmetric": [EPE30]}


def _sm2_batch(tmp_path: Path, spacings=SPACINGS) -> Path:
    batch_dir = make_interference_batch(tmp_path, _sm2_vth(spacings, DVTH[:len(spacings)]), _sm2_block(spacings))
    write_interference_extraction(batch_dir)
    return batch_dir


@pytest.fixture(scope="module")
def sm2_batch(tmp_path_factory):
    return _sm2_batch(tmp_path_factory.mktemp("sm2"))


def _edited(batch_dir: Path, tmp_path: Path, edit) -> Path:
    """batch_dir 사본의 batch-extract.json을 edit(doc)로 고친다."""
    copy = shutil.copytree(batch_dir, tmp_path / "copy")
    path = copy / "batch-extract.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    edit(doc)
    path.write_text(json.dumps(doc), encoding="utf-8")
    return copy


def test_sm2_happy_batch_passes(sm2_batch):
    cards = _by_id(run_cards_interference(sm2_batch))
    assert list(cards) == ["SM2-1a", f"SM2-1b/{GROUP}", f"SM2-2/{PPE30}", f"SM2-2s/{EPE30}", f"SM2-3/{GROUP}"]
    for card_id, card in cards.items():
        assert card.passed is True and card.limit == CARDS_SM2[card_id.split("/")[0]][1]
    assert cards["SM2-1a"].value == pytest.approx(DV_SINGLE, abs=1e-9)
    assert cards[f"SM2-1b/{GROUP}"].value == pytest.approx(DVTH[-1], abs=1e-9)
    assert cards[f"SM2-3/{GROUP}"].value == pytest.approx(DVTH[0], abs=1e-9)
    assert cards[f"SM2-2/{PPE30}"].value == pytest.approx((DB - DVTH[1]) / (0.5 * (DB + DVTH[1])), rel=1e-6)
    assert cards[f"SM2-2s/{EPE30}"].value == pytest.approx(0.0, abs=1e-12)
    details = cards["SM2-1a"].details
    assert details["series"]["errors"] == [] and details["series"]["dv_series"] > 0.0
    assert details["residual"] == pytest.approx(DV_SINGLE - details["series"]["dv_series"], abs=1e-9)
    assert _exit(sm2_batch, list(cards.values())) == 0


def test_interference_cards_write_verify_json(sm2_batch, tmp_path):
    copy = shutil.copytree(sm2_batch, tmp_path / "copy")
    cards = batch._interference_cards(copy)
    doc = json.loads((copy / "verify.json").read_text(encoding="utf-8"))
    assert [c["id"] for c in doc["cards"]] == [c.id for c in cards] == [c.id for c in run_cards_interference(sm2_batch)]


@pytest.mark.parametrize(("card_id", "keys"), [("SM2-1a", ("single", "dv")), (f"SM2-1b/{GROUP}", ("groups", 0, "dvth", -1)),
                                             (f"SM2-2/{PPE30}", ("mirror", 0, "rel")),
                                             (f"SM2-2s/{EPE30}", ("symmetric", 0, "max_abs_dpsi"))])
@pytest.mark.parametrize(("factor", "passed"), [(0.5, True), (2.0, False)])
def test_sm2_limit_boundary(sm2_batch, tmp_path, card_id, keys, factor, passed):
    value = factor * CARDS_SM2[card_id.split("/")[0]][1]

    def edit(doc: dict) -> None:
        *head, last = keys
        for key in head:
            doc = doc[key]
        doc[last] = value

    copy = _edited(sm2_batch, tmp_path, edit)
    cards = _by_id(run_cards_interference(copy))
    assert cards[card_id].passed is passed and cards[card_id].value == pytest.approx(value, rel=1e-12)
    assert _exit(copy, list(cards.values())) == (0 if passed else batch.EXIT_CARD)


def test_sm2_2s_fails_on_unmatched_node(sm2_batch, tmp_path):
    copy = _edited(sm2_batch, tmp_path, lambda doc: doc["symmetric"][0].update(unmatched=1))
    card = _by_id(run_cards_interference(copy))[f"SM2-2s/{EPE30}"]
    assert card.passed is False and card.value == pytest.approx(0.0, abs=1e-12)


def test_sm2_3_fails_when_order_breaks(sm2_batch, tmp_path):
    def swap(doc: dict) -> None:
        dvth = doc["groups"][0]["dvth"]
        dvth[1], dvth[2] = dvth[2], dvth[1]

    card = _by_id(run_cards_interference(_edited(sm2_batch, tmp_path, swap)))[f"SM2-3/{GROUP}"]
    spacing = card.details["spacing"]
    assert card.passed is False and card.value == pytest.approx(DVTH[0], abs=1e-9)
    assert card.details["checks"] == {"strictly_decreasing": False, "nearest_at_least_limit": True}
    assert card.details["broken"] == [[spacing[1], spacing[2]]]


def test_sm2_3_fails_when_nearest_is_small(sm2_batch, tmp_path):
    scale = 0.25  # 최근접 2 × 하한 → 0.5 × 하한, 단조는 그대로

    def shrink(doc: dict) -> None:
        doc["groups"][0]["dvth"] = [scale * v for v in doc["groups"][0]["dvth"]]

    card = _by_id(run_cards_interference(_edited(sm2_batch, tmp_path, shrink)))[f"SM2-3/{GROUP}"]
    assert card.passed is False and card.value == pytest.approx(scale * DVTH[0], abs=1e-9)
    assert card.details["checks"] == {"strictly_decreasing": True, "nearest_at_least_limit": False}


def test_sm2_not_applicable_with_two_spacings(tmp_path):
    """간격 점 2개: 간격 묶음이 없고 far_pair도 null이라 SM2-1a·SM2-1b·SM2-3이 해당 없음이다."""
    cards = _by_id(run_cards_interference(_sm2_batch(tmp_path, SPACINGS[:2])))
    assert list(cards) == ["SM2-1a", "SM2-1b", f"SM2-2/{PPE30}", f"SM2-2s/{EPE30}", "SM2-3"]
    assert [cards[k].passed for k in ("SM2-1a", "SM2-1b", "SM2-3")] == [None, None, None]
    assert cards["SM2-1b"].details["reason"] == cards["SM2-3"].details["reason"] == NO_SPACING_GROUP


def test_sm2_bound_direction_is_lower_for_sm2_3_in_every_state(sm2_batch, tmp_path):
    """details.bound: SM2-3은 통과·해당 없음·판정 못 함 모두 lower, 다른 SM2 카드는 upper."""
    def directions(cards):
        return {c.id: c.details["bound"] for c in cards}

    def expected(cards):
        return {c.id: "lower" if c.id.split("/")[0] == "SM2-3" else "upper" for c in cards}

    judged = run_cards_interference(sm2_batch)
    assert judged[-1].passed is True and directions(judged) == expected(judged)
    not_applicable_cards = run_cards_interference(_sm2_batch(tmp_path / "two", SPACINGS[:2]))
    assert [c.passed for c in not_applicable_cards if c.id == "SM2-3"] == [None]
    assert directions(not_applicable_cards) == expected(not_applicable_cards)
    copy = _edited(sm2_batch, tmp_path, lambda doc: None)
    (copy / "batch-extract.json").unlink()
    unjudged_cards = run_cards_interference(copy)
    assert [c.passed for c in unjudged_cards if c.id == "SM2-3"] == [False]
    assert directions(unjudged_cards) == expected(unjudged_cards)


def test_sm2_1a_not_applicable_without_single(sm2_batch, tmp_path):
    copy = _edited(sm2_batch, tmp_path, lambda doc: doc.update(single=None, mirror=[], symmetric=[]))
    cards = _by_id(run_cards_interference(copy))
    assert list(cards) == ["SM2-1a", f"SM2-1b/{GROUP}", f"SM2-3/{GROUP}"] and cards["SM2-1a"].passed is None


def test_sm2_unjudged(sm2_batch, tmp_path):
    copy = _edited(sm2_batch, tmp_path, lambda doc: doc["groups"][0]["dvth"].__setitem__(0, None))
    cards = _by_id(run_cards_interference(copy))
    for card_id in (f"SM2-1b/{GROUP}", f"SM2-3/{GROUP}"):
        assert cards[card_id].passed is False and cards[card_id].value is None
    (copy / "batch-extract.json").unlink()
    cards = run_cards_interference(copy)
    assert [(c.id, c.passed, c.value) for c in cards] == [(k, False, None) for k in ("SM2-1a", "SM2-1b", "SM2-3")]
    assert _exit(copy, cards) == batch.EXIT_CARD
    meta = json.loads((copy / "batch.json").read_text(encoding="utf-8"))
    meta.pop("interference")
    (copy / "batch.json").write_text(json.dumps(meta), encoding="utf-8")
    assert {c.passed for c in run_cards_interference(copy)} == {None}
