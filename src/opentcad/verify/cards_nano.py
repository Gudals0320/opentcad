"""나노 배치 카드 S6-1…S6-4(docs/testing.md 6단계 표, 추출 정의는 §0.8). devsim을 import하지 않는다.

값은 배치 폴더의 batch.json(`nano` 블록 `{long: {off, dg} | null, short: [{lin, sat}]}`·자식 목록), batch-extract.json(kind `nano`,
`results.batch.extract_nano`)에서 읽고, S6-3의 E_1/q 어림만 long.dg 자식 `input.yaml`의 구조에서 `estimate_subband_shift`로 계산한다.

S6-1: SS(long.off) ∈ [S6_1_SS_RANGE] mV/dec. 전제: long.off의 V_d = 0.05 V(아니면 해당 없음).
S6-2/<lin 구조 이름>(short 항목마다 카드 하나): SS(lin) ≥ S6_SS_MIN, DIBL ≥ 0, Ion > Ioff(Ioff가 바닥 아래면 상한 1000 I_floor와 비교).
S6-3: ΔV_th = V_th(dg) − V_th(off) > 0이고 S6_3_RANGE(mV) 안. 세부에 E_1/q와 비 ΔV_th/(E_1/q)를 적는다(판정에 쓰지 않는다).
S6-4(진단, warning 등급이라 종료 코드에 들지 않는다): 스윕 끝 필드의 채널 가운데 n(y)에서 계면 n(켬)/n(끔) < 1이고
      봉우리 깊이(켬) > 봉우리 깊이(끔)이면 통과 표시.

판정하지 못하면(자식 실패, 값 null) passed False와 까닭이다. 목록에 nano가 없거나 그 카드의 짝(long·short)이 없으면 해당 없음(passed None)이다.
nano 배치는 S6 카드만 낸다(S4·S5를 내지 않는다). 카드 세부에는 절대 경로를 쓰지 않는다.
"""

from __future__ import annotations

import json
from pathlib import Path

from opentcad.physics.density_gradient import estimate_subband_shift
from opentcad.physics.params import MATERIAL_CLASS
from opentcad.results import ResultsError
from opentcad.results.batch import NANO_KIND, load_batch_meta
from opentcad.results.extraction import BIAS_TOLERANCE, LINEAR_DRAIN_VOLTAGE
from opentcad.structure import StructureError, load_structure, mosfet_geometry
from opentcad.structure.geometry import GeometryError, region_boxes
from opentcad.verify.card import Card, not_applicable, unjudged
from opentcad.verify.cards_compare import _scrub, write_verify_compare

# 허용치는 docs/testing.md 6단계 표의 값이다(바꾸지 않는다).
S6_1_SS_RANGE = (59.3, 61.4)  # S6-1 장채널 GAA SS [mV/dec]
S6_SS_MIN = 59.3  # S6-2 단채널 SS(lin) 하한 [mV/dec]
S6_3_RANGE = (7.0, 63.0)  # S6-3 ΔV_th [mV](E_1/q ≈ 21 mV의 자릿수)
MV_PER_V = 1e3

# id -> (제목, 허용치, 단위[, 등급]). S6-2는 short 항목마다 `S6-2/<lin 구조 이름>`으로 낸다.
CARDS_S6: dict[str, tuple] = {
    "S6-1": ("장채널 GAA SS(L_g 1 µm, V_d 0.05 V)", S6_1_SS_RANGE[1], "mV/dec"),
    "S6-2": ("단채널 건전성: SS(lin)·DIBL·Ion/Ioff", S6_SS_MIN, "mV/dec"),
    "S6-3": ("양자 보정 켬·끔 ΔV_th", S6_3_RANGE[1], "mV"),
    "S6-4": ("운반자 분포(진단): 계면 n·봉우리 위치", None, "n(켬)/n(끔)", "warning"),
}


class _Unjudged(Exception):
    """판정하지 못했다(카드는 passed False와 까닭)."""


def _card(card_id: str, passed: bool | None, value: float | None, details: dict, table_id: str | None = None) -> Card:
    title, limit, unit, *own = CARDS_S6[table_id or card_id]
    return Card(card_id, title, passed, value, limit, unit, details, own[0] if own else "error")


def _unjudged_reason(missing: list[str], reason: str | None) -> str:
    return f"판정 못 함: 값이 없다({', '.join(missing)})" + (f": {reason}" if reason else "")


# S6-1 ---------------------------------------------------------------------------------------


def _card_s6_1(long: dict) -> Card:
    off = long["off"]
    details: dict = {"label": off["label"], "v_d": off["v_d"], "ss": off["ss"], "range": list(S6_1_SS_RANGE),
                     "points": off["points"]}
    if off["v_d"] is not None and abs(off["v_d"] - LINEAR_DRAIN_VOLTAGE) > BIAS_TOLERANCE:
        details["reason"] = f"전제 밖: long.off의 V_d가 {LINEAR_DRAIN_VOLTAGE:g} V가 아니다({off['v_d']:g} V)"
        return _card("S6-1", None, None, details)
    if off["ss"] is None:
        details["reason"] = _unjudged_reason(["ss"], long.get("reason"))
        return _card("S6-1", False, None, details)
    return _card("S6-1", S6_1_SS_RANGE[0] <= off["ss"] <= S6_1_SS_RANGE[1], off["ss"], details)


# S6-2 ---------------------------------------------------------------------------------------


def _card_s6_2(row: dict) -> Card:
    card_id = f"S6-2/{row['structure']}"
    lin, sat = row["lin"], row["sat"]
    details: dict = {"lin": lin["label"], "sat": sat["label"], "v_dd": row["v_dd"], "w_eff": lin["W"], "L": lin["L"],
                     "vth_lin": lin["vth"], "vth_sat": sat["vth"], "ss_lin": lin["ss"], "ss_sat": sat["ss"],
                     "dibl": row["dibl"], "ion": row["ion"], "ioff": row["ioff"], "ioff_below_floor": row["ioff_below_floor"],
                     "ratio": row["ratio"], "ratio_is_lower_bound": row["ratio_is_lower_bound"], "ss_min": S6_SS_MIN}
    missing = [key for key, value in (("ss_lin", lin["ss"]), ("dibl", row["dibl"]), ("ion", row["ion"]),
                                      ("ioff", row["ioff"])) if value is None]
    if missing:
        details["reason"] = _unjudged_reason(missing, row.get("reason"))
        return _card(card_id, False, None, details, "S6-2")
    checks = {"ss_lin": lin["ss"] >= S6_SS_MIN, "dibl": row["dibl"] >= 0.0, "ion_gt_ioff": row["ion"] > row["ioff"]}
    details["checks"] = checks
    failed = [key for key, ok in checks.items() if not ok]
    if failed:
        details["reason"] = "통과하지 못한 조건: " + ", ".join(failed)
    return _card(card_id, not failed, lin["ss"], details, "S6-2")


# S6-3 ---------------------------------------------------------------------------------------


def subband_estimate(structure_path: Path) -> float:
    """long.dg 자식 구조의 채널 가운데 Si 상자 단면(T ≤ W)으로 E_1/q [V](`estimate_subband_shift`, density_gradient.md 식 10)."""
    structure = load_structure(structure_path)
    center = mosfet_geometry(structure).center
    semiconductors = {k for k, r in enumerate(structure.regions) if MATERIAL_CLASS.get(r.material) == "semiconductor"}
    hosts = [box for k, box in region_boxes(structure)
             if k in semiconductors and all(span[0] <= c <= span[1] for span, c in zip(box, center, strict=True))]
    if not hosts:
        raise ValueError("채널 가운데 점을 담는 반도체 상자가 없다")
    thickness, width = sorted(hosts[0][a][1] - hosts[0][a][0] for a in (1, 2))
    return estimate_subband_shift(thickness, width)


def _card_s6_3(batch_dir: Path, children: dict, long: dict) -> Card:
    dvth = long["dvth"]
    details: dict = {"off": long["off"]["label"], "dg": long["dg"]["label"], "vth_off": long["off"]["vth"],
                     "vth_dg": long["dg"]["vth"], "range_mv": list(S6_3_RANGE), "e1_mv": None, "ratio": None}
    child = children.get(long["dg"]["label"]) or {}
    try:
        e1 = subband_estimate(batch_dir / child["path"] / "input.yaml") * MV_PER_V
        details["e1_mv"] = e1
        if dvth is not None:
            details["ratio"] = dvth * MV_PER_V / e1
    except (KeyError, OSError, ValueError, StructureError, GeometryError) as exc:
        details["e1_reason"] = _scrub(f"E_1 어림 실패: {type(exc).__name__}: {exc}", batch_dir)
    if dvth is None:
        details["reason"] = _unjudged_reason(["dvth"], long.get("reason"))
        return _card("S6-3", False, None, details)
    value = dvth * MV_PER_V
    return _card("S6-3", value > 0.0 and S6_3_RANGE[0] <= value <= S6_3_RANGE[1], value, details)


# S6-4 ---------------------------------------------------------------------------------------


def _card_s6_4(long: dict) -> Card:
    interface = long["interface"]
    details: dict = {"note": "진단: 종료 코드에 들지 않는다"}
    if interface["n_ratio"] is None:
        details["reason"] = f"판정 못 함: {interface.get('reason') or '계면 n 값이 없다'}"
        return _card("S6-4", False, None, details)
    off, dg = interface["off"], interface["dg"]
    details.update({side: {key: entry[key] for key in ("point", "vg", "n_interface", "peak_depth_nm")}
                    for side, entry in (("off", off), ("dg", dg))})
    checks = {"interface_n_reduced": interface["n_ratio"] < 1.0, "peak_inside": dg["peak_depth_nm"] > off["peak_depth_nm"]}
    details["checks"] = checks
    failed = [key for key, ok in checks.items() if not ok]
    if failed:
        details["reason"] = "통과하지 못한 조건: " + ", ".join(failed)
    return _card("S6-4", not failed, interface["n_ratio"], details)


# 실행·기록 ----------------------------------------------------------------------------------


def _extract(batch_dir: Path) -> dict:
    try:
        doc = json.loads((batch_dir / "batch-extract.json").read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise _Unjudged(f"batch-extract.json을 읽을 수 없다: {type(exc).__name__}") from None
    if not isinstance(doc, dict) or doc.get("kind") != NANO_KIND or not isinstance(doc.get("nano"), dict):
        raise _Unjudged(f"batch-extract.json이 {NANO_KIND} 형식이 아니다")
    return doc["nano"]


def run_cards_nano(batch_dir: str | Path) -> list[Card]:
    """나노 배치 폴더를 읽어 S6-1, S6-2/<구조>…, S6-3, S6-4를 이 순서로 만든다."""
    batch_dir = Path(batch_dir)
    try:
        meta = load_batch_meta(batch_dir)
    except ResultsError as exc:
        return [unjudged(CARDS_S6, card_id, f"batch.json을 읽을 수 없다: {_scrub(exc.reason, batch_dir)}")
                for card_id in CARDS_S6]
    if not meta.get("nano"):
        return [not_applicable(CARDS_S6, card_id, "목록에 nano가 없다") for card_id in CARDS_S6]
    try:
        nano = _extract(batch_dir)
        long, short = nano.get("long"), nano.get("short") or []
    except _Unjudged as exc:
        return [unjudged(CARDS_S6, card_id, str(exc)) for card_id in CARDS_S6]
    children = {c["label"]: c for c in meta["children"] if isinstance(c, dict) and isinstance(c.get("label"), str)}
    no_long = "전제 밖: nano.long이 없다"
    cards = [_card_s6_1(long) if long else not_applicable(CARDS_S6, "S6-1", no_long)]
    cards += [_card_s6_2(row) for row in short] or [not_applicable(CARDS_S6, "S6-2", "전제 밖: nano.short가 없다")]
    if long:
        cards += [_card_s6_3(batch_dir, children, long), _card_s6_4(long)]
    else:
        cards += [not_applicable(CARDS_S6, card_id, no_long) for card_id in ("S6-3", "S6-4")]
    return cards


def write_verify_nano(batch_dir: str | Path, cards: list[Card]) -> Path:
    """batch_dir/verify.json을 쓴다(모델 비교 `write_verify_compare`와 같은 꼴, diagnostics.extraction "batch-extract.json")."""
    return write_verify_compare(batch_dir, cards)
