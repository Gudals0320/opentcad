"""멀티셀 M1 카드 SM1-1·SM1-1d·SM1-2·SM1-3(계획 mc-m1 할 일 9)과 M2 카드 SM2(계획 mc-m2 할 일 8). devsim을 import하지 않는다.

SM1-2는 실행 카드다: 원통 MOSFET 실행의 run.json `geometry_check`(run/device._check_cylindrical, physics/cylindrical.md 식 2·4,
전하 총량은 physics/fixed_charge.md 식 3)를 판정하고 `verify.cards.run_cards`가 S3 카드 뒤에 붙인다. 직교 실행에는 내지 않는다.

배치 카드는 갇힌 전하 배치(batch.json `trap`) 폴더의 batch-extract.json(kind `trap`, `results.batch.extract_trap`)만 읽는다.
SM1-1/<charged 레이블>(쌍마다): |ratio − 1|, ratio = ΔV_th / ΔV_th,해석(fixed_charge.md 식 4–6). 해석식 전제 Q1–Q3
      (`analytic.premises`)를 어기면 해당 없음과 까닭(details에 ratio), ratio가 없으면 판정 못 함.
SM1-1d/<charged 레이블>(진단, warning 등급이라 종료 코드에 들지 않는다): 같은 값을 더 좁은 허용치로 본다.
SM1-3(`planar_limit`일 때): 값 = 원통 쌍마다 |ratio_sim / ratio_analytic − 1|의 최댓값. 추가 조건: 모든 쌍(직교 포함)
      |ratio − 1| ≤ SM1-1d 허용치, |1 − ratio_sim|이 R0가 커질수록 줄어든다. 어기면 실패와 까닭이다.
판정하지 못하면 passed False와 까닭, 목록에 trap이 없으면 해당 없음(passed None)이다. 카드 세부에는 절대 경로를 쓰지 않는다.

SM2 카드는 스트링 간섭 배치(batch.json `interference`) 폴더의 batch-extract.json(kind `interference`, `results.batch.extract_interference`)
만 읽는다. 간격 묶음은 `groups` 가운데 간격 점이 셋 이상이고 programmed가 이웃 하나([-1] 또는 [+1])인 것이고 키는 `n<n_wl>c<selected>p<programmed>`다.
SM2-1a: 값 = |single.dv|(최원 간격 reference V_th − 단일 셀 V_th). details에 식 S8 직렬 저항 어림 series와 residual = dv − dv_series(진단).
SM2-1b/<키>: 값 = |최원 간격 ΔV_th|. SM2-2/<a>: 거울 쌍 ΔV_th 상대 차 rel. SM2-2s/<label>: 점 0 전위 거울 차 max_abs_dpsi, 짝 없는 노드 0.
SM2-3/<키>: 값 = |최근접 간격 ΔV_th|, 통과는 |ΔV_th|가 간격마다 엄격히 줄고 값 ≥ 허용치(하한)일 때다. 식은 multicell/string.md S7–S8.
간격 묶음이 없으면 접미사 없는 SM2-1b·SM2-3, single이 없거나 far_pair가 null이면 SM2-1a가 해당 없음이다. mirror·symmetric이 비면 그 카드는 없다.
값을 못 읽으면 판정 못 함(passed False), 목록에 interference가 없으면 해당 없음이다.
"""

from __future__ import annotations

import json
from itertools import pairwise
from pathlib import Path

from opentcad.results import ResultsError, Run
from opentcad.results.batch import INTERFERENCE_KIND, TRAP_KIND, load_batch_meta
from opentcad.verify.card import Card, card_factory, not_applicable, unjudged
from opentcad.verify.cards_compare import scrub, write_verify_compare

# id -> (제목, 허용치, 단위[, 등급]). 값은 docs/testing-multicell.md "M1" 절과 같아야 한다.
CARDS_SM1: dict[str, tuple] = {
    "SM1-1": ("ΔV_th 대 원통 해석식", 0.05, "상대"),
    "SM1-1d": ("ΔV_th 해석식 차(진단)", 0.01, "상대", "warning"),
    "SM1-2": ("원통 기하·전하 적분", 1e-12, "상대"),
    "SM1-3": ("평면 극한", 1e-3, "상대"),
}
# SM1-2가 판정하는 합 항목(이름 -> 상대 오차 표). node_volume_max는 판정하지 않는다(card_sm1_2 주석).
GEOMETRY_SUMS = ("region_volume", "contact_area", "interface_area", "charge_total")
# SM1-3의 쌍별 조건 |ΔV/ΔV_해석 − 1|은 SM1-1d와 같은 허용치다(계획 IS-8의 1%).
PAIR_TOL = CARDS_SM1["SM1-1d"][1]
# SM2 표(사람 결정 2026-12-04, 계획 mc-m2 할 일 8). SM2-3의 허용치는 최근접 |ΔV_th|의 하한(= 10 × SM2-1b 한도)이다.
CARDS_SM2: dict[str, tuple] = {
    "SM2-1a": ("분리 극한 V_th(최원 간격 대 단일 셀)", 5e-3, "V"),
    "SM2-1b": ("분리 극한 ΔV_th(최원 간격 이웃 하나)", 1e-3, "V"),
    "SM2-2": ("거울 쌍 ΔV_th", 0.10, "상대"),
    "SM2-2s": ("대칭 패턴 열평형 전위 거울", 1e-9, "V"),
    "SM2-3": ("간격 단조", 1e-2, "V"),
}
_TABLES = {**CARDS_SM1, **CARDS_SM2}
LOWER_BOUND_CARD = "SM2-3"  # 허용치가 하한인 SM2 카드(나머지는 상한)
LOWER_BOUND, UPPER_BOUND = "lower", "upper"  # SM2 카드 details.bound 값

_card_run = card_factory(CARDS_SM1)


class _Unjudged(Exception):
    """판정하지 못했다(카드는 passed False와 까닭)."""


def _card(card_id: str, passed: bool | None, value: float | None, details: dict, table_id: str) -> Card:
    title, limit, unit, *own = _TABLES[table_id]
    return Card(card_id, title, passed, value, limit, unit, details, own[0] if own else "error")


# SM1-2 ---------------------------------------------------------------------------------------


@_card_run("SM1-2")
def card_sm1_2(d: Run):
    """run.json geometry_check의 합 항목(영역 부피·전극 넓이·계면 넓이·전하 총량) 상대 오차 |·|의 최댓값."""
    check = d.meta["geometry_check"]
    sums = {key: check[key] for key in GEOMETRY_SUMS if key in check}
    values = [abs(float(v)) for table in sums.values() for v in table.values()]
    # node_volume_max(노드별 Pappus 대 중점 상자)는 보이기만 한다: 두 계산에 좌표 float 반올림이 다르게 들어가 1e-12를
    # 넘을 수 있다(cylindrical.md (ⅳ) 측정한 오차: cell-long 1.26e-12, R0 = 1 µm 3.1e-12). 합은 그 반올림이 상쇄돼 ≤ 2.2e-16이다.
    details = {**sums, "node_volume_max": check.get("node_volume_max"), "max_rel_run": check.get("max_rel")}
    if not values:
        return False, None, {**details, "reason": "판정 못 함: geometry_check에 합 항목이 없다"}
    value = max(values)
    return value <= CARDS_SM1["SM1-2"][1], value, details


def run_cards_geometry(d: Run) -> list[Card]:
    """원통 실행이고 run.json에 geometry_check가 있으면 [SM1-2], 아니면 빈 목록(직교 실행에는 카드가 없다)."""
    if d.device.get("coordinates") != "cylindrical" or "geometry_check" not in d.meta:
        return []
    return [card_sm1_2(d)]


# SM1-1·SM1-1d -------------------------------------------------------------------------------


def _pair_details(row: dict) -> dict:
    return {key: row[key] for key in ("reference", "charged", "coordinates", "vth_ref", "vth", "dvth", "dvth_analytic", "ratio",
                                      "premises", "errors")}


def _cards_sm1_1(row: dict, batch_dir: Path) -> list[Card]:
    """쌍 하나의 SM1-1/<charged>와 SM1-1d/<charged>."""
    cards = []
    for table_id in ("SM1-1", "SM1-1d"):
        card_id = f"{table_id}/{row['charged']}"
        details = _pair_details(row)
        if row["premises"]:
            details["reason"] = "전제 밖: " + "; ".join(row["premises"])
            cards.append(_card(card_id, None, None, details, table_id))
        elif row["ratio"] is None:
            why = "; ".join(row["errors"]) or "ΔV_th 또는 해석식이 없다"
            details["reason"] = scrub(f"판정 못 함: {why}", batch_dir)
            cards.append(_card(card_id, False, None, details, table_id))
        else:
            value = abs(row["ratio"] - 1.0)
            cards.append(_card(card_id, value <= CARDS_SM1[table_id][1], value, details, table_id))
    return cards


# SM1-3 --------------------------------------------------------------------------------------


def _card_sm1_3(block: dict, rows: list[dict]) -> Card:
    entries = block["cylindrical"]
    details: dict = {"cartesian": block["cartesian"], "cylindrical": entries, "pair_ratio": [row["ratio"] for row in rows],
                     "pair_tol": PAIR_TOL}
    missing = ([f"planar_limit: {e}" for e in block["errors"]]
               + [f"쌍 {e['pair']}의 {key}" for e in entries for key in ("r0", "ratio_sim", "ratio_analytic") if e[key] is None]
               + [f"쌍 {i}의 ratio" for i, row in enumerate(rows) if row["ratio"] is None])
    if not entries:
        missing.append("원통 쌍이 없다")
    if missing:
        details["reason"] = "판정 못 함: " + ", ".join(missing)
        return _card("SM1-3", False, None, details, "SM1-3")
    value = max(abs(e["ratio_sim"] / e["ratio_analytic"] - 1.0) for e in entries)
    gaps = [abs(1.0 - e["ratio_sim"]) for e in sorted(entries, key=lambda e: e["r0"])]
    checks = {
        "ratio_vs_analytic": value <= CARDS_SM1["SM1-3"][1],
        "pair_analytic": all(abs(row["ratio"] - 1.0) <= PAIR_TOL for row in rows),
        "gap_shrinks_with_r0": all(later < earlier for earlier, later in pairwise(gaps)),
    }
    details.update(checks=checks, gap_by_r0=gaps)
    failed = [key for key, ok in checks.items() if not ok]
    if failed:
        details["reason"] = "통과하지 못한 조건: " + ", ".join(failed)
    return _card("SM1-3", not failed, value, details, "SM1-3")


# 실행·기록 ----------------------------------------------------------------------------------

_BATCH_IDS = ("SM1-1", "SM1-1d", "SM1-3")


def _extract(batch_dir: Path, kind: str) -> dict:
    try:
        doc = json.loads((batch_dir / "batch-extract.json").read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise _Unjudged(f"batch-extract.json을 읽을 수 없다: {type(exc).__name__}") from None
    if not isinstance(doc, dict) or doc.get("kind") != kind or not isinstance(doc.get("pairs"), list):
        raise _Unjudged(f"batch-extract.json이 {kind} 형식이 아니다")
    return doc


def run_cards_trap(batch_dir: str | Path) -> list[Card]:
    """갇힌 전하 배치 폴더를 읽어 쌍마다 SM1-1/<charged>·SM1-1d/<charged>, 그 뒤 SM1-3을 만든다."""
    batch_dir = Path(batch_dir)
    try:
        meta = load_batch_meta(batch_dir)
    except ResultsError as exc:
        return [unjudged(CARDS_SM1, card_id, f"batch.json을 읽을 수 없다: {scrub(exc.reason, batch_dir)}") for card_id in _BATCH_IDS]
    if not meta.get("trap"):
        return [not_applicable(CARDS_SM1, card_id, "목록에 trap이 없다") for card_id in _BATCH_IDS]
    try:
        doc = _extract(batch_dir, TRAP_KIND)
    except _Unjudged as exc:
        return [unjudged(CARDS_SM1, card_id, str(exc)) for card_id in _BATCH_IDS]
    rows = doc["pairs"]
    cards = [card for row in rows for card in _cards_sm1_1(row, batch_dir)]
    block = doc.get("planar_limit")
    cards.append(_card_sm1_3(block, rows) if block else not_applicable(CARDS_SM1, "SM1-3", "전제 밖: trap.planar_limit이 아니다"))
    return cards


def write_verify_trap(batch_dir: str | Path, cards: list[Card]) -> Path:
    """batch_dir/verify.json을 쓴다(모델 비교 `write_verify_compare`와 같은 꼴, diagnostics.extraction "batch-extract.json")."""
    return write_verify_compare(batch_dir, cards)


# SM2 ----------------------------------------------------------------------------------------

_SM2_IDS = ("SM2-1a", "SM2-1b", "SM2-3")
NO_SPACING_GROUP = "간격 묶음(간격 셋 이상) 없음"
_SPACING_POINTS = 3


def group_key(group: dict) -> str:
    """간격 묶음 키 `n<n_wl>c<selected>p<programmed>`(예 `n3c1p-1`). programmed는 이웃 하나다."""
    (programmed,) = group["programmed"]
    return f"n{group['n_wl']}c{group['selected']}p{programmed}"


def _spacing_groups(groups: list[dict]) -> list[dict]:
    return [g for g in groups if len(g["pairs"]) >= _SPACING_POINTS and g["programmed"] in ([-1], [1])]


def _card_sm2_1a(single: dict | None, batch_dir: Path) -> Card:
    if single is None:
        return not_applicable(CARDS_SM2, "SM2-1a", "목록에 interference.single이 없다")
    if single["far_pair"] is None:
        return not_applicable(CARDS_SM2, "SM2-1a", scrub("far_pair가 없다: " + "; ".join(single["errors"]), batch_dir))
    series = {**single["series"], "errors": [scrub(e, batch_dir) for e in single["series"]["errors"]]}
    dv, dv_series = single["dv"], series["dv_series"]
    details = {key: single[key] for key in ("label", "vth", "far_pair", "vth_far", "dv")}
    details.update(series=series, residual=None if dv is None or dv_series is None else dv - dv_series)  # 식 S8 진단
    if dv is None:
        details["reason"] = scrub("판정 못 함: " + ("; ".join(single["errors"]) or "dv가 없다"), batch_dir)
        return _card("SM2-1a", False, None, details, "SM2-1a")
    return _card("SM2-1a", abs(dv) <= CARDS_SM2["SM2-1a"][1], abs(dv), details, "SM2-1a")


def _card_spacing(table_id: str, group: dict) -> Card:
    """간격 묶음 하나의 SM2-1b/<키>(최원 |ΔV_th| ≤ 한도) 또는 SM2-3/<키>(엄격 감소, 최근접 |ΔV_th| ≥ 한도)."""
    card_id, limit = f"{table_id}/{group_key(group)}", CARDS_SM2[table_id][1]
    details: dict = {"spacing": group["spacing"], "dvth": group["dvth"], "pairs": group["pairs"]}
    missing = [f"간격 {i}의 {key}" for key in ("spacing", "dvth") for i, v in enumerate(group[key]) if v is None]
    if missing:
        details["reason"] = "판정 못 함: " + ", ".join(missing)
        return _card(card_id, False, None, details, table_id)
    size = [abs(v) for v in group["dvth"]]
    if table_id == "SM2-1b":
        return _card(card_id, size[-1] <= limit, size[-1], details, table_id)
    broken = [[a, b] for (a, b), (da, db) in zip(pairwise(group["spacing"]), pairwise(size), strict=True) if db >= da]
    checks = {"strictly_decreasing": not broken, "nearest_at_least_limit": size[0] >= limit}
    details.update(checks=checks, broken=broken)
    failed = [key for key, ok in checks.items() if not ok]
    if failed:
        details["reason"] = "통과하지 못한 조건: " + ", ".join(failed)
    return _card(card_id, not failed, size[0], details, table_id)


def _card_sm2_2(row: dict) -> Card:
    card_id, details = f"SM2-2/{row['a']}", dict(row)
    if row["rel"] is None:
        details["reason"] = "판정 못 함: 거울 쌍의 ΔV_th가 없다"
        return _card(card_id, False, None, details, "SM2-2")
    return _card(card_id, row["rel"] <= CARDS_SM2["SM2-2"][1], row["rel"], details, "SM2-2")


def _card_sm2_2s(row: dict, batch_dir: Path) -> Card:
    card_id = f"SM2-2s/{row['label']}"
    details = {**row, "errors": [scrub(e, batch_dir) for e in row["errors"]]}
    value = row["max_abs_dpsi"]
    if value is None:
        details["reason"] = "판정 못 함: " + ("; ".join(details["errors"]) or "max_abs_dpsi가 없다")
        return _card(card_id, False, None, details, "SM2-2s")
    return _card(card_id, value <= CARDS_SM2["SM2-2s"][1] and row["unmatched"] == 0, value, details, "SM2-2s")


def run_cards_interference(batch_dir: str | Path) -> list[Card]:
    """스트링 간섭 배치 폴더를 읽어 SM2-1a, SM2-1b/<키>, SM2-2/<a>, SM2-2s/<label>, SM2-3/<키> 순으로 만든다.

    모든 카드 details에 한도 방향 `bound`가 있다: SM2-3은 상태와 무관하게 "lower"(값 ≥ 한도), 나머지는 "upper".
    """
    cards = _sm2_cards(Path(batch_dir))
    for card in cards:
        card.details["bound"] = LOWER_BOUND if card.id.split("/")[0] == LOWER_BOUND_CARD else UPPER_BOUND
    return cards


def _sm2_cards(batch_dir: Path) -> list[Card]:
    try:
        meta = load_batch_meta(batch_dir)
    except ResultsError as exc:
        return [unjudged(CARDS_SM2, card_id, f"batch.json을 읽을 수 없다: {scrub(exc.reason, batch_dir)}") for card_id in _SM2_IDS]
    if not meta.get("interference"):
        return [not_applicable(CARDS_SM2, card_id, "목록에 interference가 없다") for card_id in _SM2_IDS]
    try:
        doc = _extract(batch_dir, INTERFERENCE_KIND)
    except _Unjudged as exc:
        return [unjudged(CARDS_SM2, card_id, str(exc)) for card_id in _SM2_IDS]
    groups = _spacing_groups(doc["groups"])

    def spacing_cards(table_id: str) -> list[Card]:
        return [_card_spacing(table_id, g) for g in groups] or [not_applicable(CARDS_SM2, table_id, NO_SPACING_GROUP)]

    return [_card_sm2_1a(doc["single"], batch_dir), *spacing_cards("SM2-1b"), *map(_card_sm2_2, doc["mirror"]),
            *(_card_sm2_2s(row, batch_dir) for row in doc["symmetric"]), *spacing_cards("SM2-3")]


def write_verify_interference(batch_dir: str | Path, cards: list[Card]) -> Path:
    """batch_dir/verify.json을 쓴다(`write_verify_trap`과 같은 꼴)."""
    return write_verify_compare(batch_dir, cards)
