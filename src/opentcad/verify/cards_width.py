"""폭 비교 배치 카드 S5-1…S5-4(docs/testing.md 5단계 표, 점별 비교 규칙은 §0.3·§0.4). devsim을 import하지 않는다.

값은 배치 폴더의 batch.json(`width_compare` 쌍 `{"3d", "2d"}`·자식 목록), batch-extract.json(kind `width_compare`의 `pairs`),
자식 run 폴더(run.json·iv.csv·필드·extract.json·verify.json)에서만 읽는다. 카드는 쌍마다가 아니라 카드 하나가 모든 쌍을 판정하고
details에 쌍(또는 3D 자식)별 값을 담는다.

S5-1: 쌍마다 3D 자식의 반도체 전극(run.json mesh.contacts type ohmic)마다 `compare_currents(3D, 2D, current=<전극>, scale_b=W)`.
      W는 3D 자식 run.json device.W(cm)다. §0.4: 제외 문턱 1000 × max(I_floor,3D, W·I_floor,2D), 스윕마다(V = 0 빼고) 덮개 80%.
      스윕 모두에서 비교한 점이 0인(덮개 0, status '비교 불가(잡음)') 전극은 전 구간 잡음 바닥 아래라 판정에서 빼고
      details에 EXCLUDED_NOISE와 제외 문턱·|I| 최댓값을 남긴다. 쌍마다 판정된 전극이 하나 이상이어야 하고(없으면 판정 못 함),
      판정된 전극이 모두 status ok이고 e_max ≤ S5_1_LIMIT이면 통과. 0 < 덮개 < 80%인 전극은 그대로 실패다.
      값은 판정된 전극 e_max의 최댓값.
S5-2: batch-extract.json pairs의 |dvth| ≤ S5_2_VTH_LIMIT와 |ss_rel| ≤ S5_2_SS_LIMIT 모두. 값 = 최대 max(|dvth|/2 mV, |ss_rel|/0.02)(허용 대비).
S5-3: 각 3D 자식 verify.json의 S3-3·S3-4가 모두 passed True면 통과(S3-3의 I_min은 3D 자식에서 이미 W배다). 값 = 최대 value/limit(허용 대비).
S5-4(진단, warning 등급이라 종료 코드에 들지 않고 늘 통과): 3D 자식의 k* 필드(extract.json mu_ext.point가 저장된 점이 아니면 마지막 저장 점)에서
      같은 (x, y) 노드 열마다 z 방향 max ψ − min ψ(V)와 (max n − min n)/max n의 최댓값과 그 (x, y).

판정하지 못하면(자식 실패, 파일 없음, 값 null) passed False와 까닭이다. width_compare가 없으면 해당 없음(passed None)이다.
카드 세부에는 절대 경로를 쓰지 않는다.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from opentcad.results import ResultsError, Run, load_run
from opentcad.results.batch import load_batch_meta
from opentcad.verify.card import Card, not_applicable, unjudged
from opentcad.verify.cards_compare import _scrub, write_verify_compare
from opentcad.verify.compare import FLOOR_FACTOR, STATUS_NOISE, STATUS_OK, compare_currents

WIDTH_COMPARE_KIND = "width_compare"  # batch-extract.json kind(results/format.md "폭 비교")

S5_1_LIMIT = 0.02  # 점별 상대 오차(testing 5단계 표)
EXCLUDED_NOISE = "잡음 바닥 아래(판정 제외)"  # S5-1: 전 구간 잡음 바닥 아래라 판정에서 뺀 전극
S5_2_VTH_LIMIT = 2e-3  # V_th 차 [V]
S5_2_SS_LIMIT = 0.02  # SS 상대 차

# id -> (제목, 허용치, 단위[, 등급]). S5-4는 보고만 하는 진단이라 허용치가 없다.
CARDS_S5: dict[str, tuple] = {
    "S5-1": ("전류: I_3D 대 W·I_2D(§0.4)", S5_1_LIMIT, "상대"),
    "S5-2": ("추출값: V_th 차·SS 상대 차", 1.0, "허용 대비"),
    "S5-3": ("열평형·키르히호프(S3-3·S3-4)", 1.0, "허용 대비"),
    "S5-4": ("z 균일성(진단)", None, "V", "warning"),
}


class _Unjudged(Exception):
    """판정하지 못했다(카드는 passed False와 까닭)."""


def _card(card_id: str, passed: bool | None, value: float | None, details: dict) -> Card:
    title, limit, unit, *own = CARDS_S5[card_id]
    return Card(card_id, title, passed, value, limit, unit, details, own[0] if own else "error")


def _child(batch_dir: Path, meta: dict, label: str) -> tuple[dict, Path]:
    child = next((c for c in meta["children"] if isinstance(c, dict) and c.get("label") == label), None)
    if child is None:
        raise _Unjudged(f"batch.json에 자식 {label}이 없다")
    if child.get("status") != "ok":
        raise _Unjudged(f"자식 {label} 실행 실패(status {child.get('status')})")
    return child, batch_dir / child["path"]


def _load(batch_dir: Path, meta: dict, label: str) -> Run:
    _, path = _child(batch_dir, meta, label)
    try:
        run = load_run(path)
    except ResultsError as exc:
        raise _Unjudged(f"자식 {label}: {_scrub(str(exc), batch_dir)}") from None
    if run.meta["status"] != "ok":
        raise _Unjudged(f"자식 {label} run.json status {run.meta['status']}")
    return run


def _reason(errors: dict[str, str]) -> str:
    return "판정 못 함: " + "; ".join(f"{key}: {why}" for key, why in errors.items())


def _pair_key(pair: dict) -> str:
    return f"{pair['3d']}|{pair['2d']}"


# S5-1 ---------------------------------------------------------------------------------------


def _s5_1_pair(batch_dir: Path, meta: dict, pair: dict) -> dict:
    run_3d, run_2d = _load(batch_dir, meta, pair["3d"]), _load(batch_dir, meta, pair["2d"])
    width = run_3d.device.get("W")
    if isinstance(width, bool) or not isinstance(width, (int, float)) or not width > 0.0:
        raise _Unjudged(f"3D 자식 run.json device.W가 양수가 아니다: {width!r}")
    contacts = [c["name"] for c in run_3d.meta["mesh"]["contacts"] if c.get("type") == "ohmic"]
    if not contacts:
        raise _Unjudged("3D 자식에 반도체 전극(type ohmic)이 없다")
    per_contact: dict[str, dict] = {}
    for contact in contacts:
        try:
            cmp = compare_currents(run_3d, run_2d, current=contact, scale_b=float(width))
        except (KeyError, ValueError) as exc:
            raise _Unjudged(f"전극 {contact}: {type(exc).__name__}: {exc}") from None
        result = per_contact[contact] = {
            "e_max": cmp.e_max, "status": cmp.status, "floor_3d": cmp.floor_a, "floor_2d_scaled": cmp.floor_b,
            "sweeps": {name: {"coverage": entry["coverage"], "n_compared": len(entry["compared"]),
                              "n_excluded": len(entry["excluded"]), "missing": entry["missing"], "status": entry["status"]}
                       for name, entry in cmp.per_sweep.items()},
        }
        if cmp.status == STATUS_NOISE and all(not s["compared"] for s in cmp.per_sweep.values()):
            column = f"I_{contact}"
            result.update(excluded=EXCLUDED_NOISE, threshold=FLOOR_FACTOR * max(cmp.floor_a, cmp.floor_b),
                         i_abs_max=max(max(float(np.max(np.abs(run_3d.sweeps[name].columns[column]), initial=0.0)),
                                           float(width) * float(np.max(np.abs(run_2d.sweeps[name].columns[column]),
                                                                       initial=0.0)))
                                       for name in cmp.per_sweep))
    judged = [c for c in per_contact.values() if "excluded" not in c]
    values = [c["e_max"] for c in judged if c["e_max"] is not None]
    row = {"3d": pair["3d"], "2d": pair["2d"], "width": float(width), "contacts": per_contact,
           "e_max": max(values) if values else None,
           "passed": bool(judged) and all(c["status"] == STATUS_OK and c["e_max"] <= S5_1_LIMIT for c in judged)}
    if not judged:
        row["reason"] = f"판정된 전극이 없다(반도체 전극 모두 {EXCLUDED_NOISE})"
    return row


def _card_s5_1(batch_dir: Path, meta: dict, pairs: list[dict]) -> Card:
    rows: dict[str, dict] = {}
    errors: dict[str, str] = {}
    for pair in pairs:
        try:
            rows[_pair_key(pair)] = _s5_1_pair(batch_dir, meta, pair)
        except _Unjudged as exc:
            errors[_pair_key(pair)] = str(exc)
    errors.update({key: row["reason"] for key, row in rows.items() if "reason" in row})
    details: dict = {"pairs": rows, "floor_factor": 1000.0, "coverage_min": 0.8}
    excluded = [f"{key}/{contact}" for key, row in rows.items() for contact, c in row["contacts"].items()
                if "excluded" in c]
    if excluded:
        details["excluded_contacts"] = excluded
    if errors:
        details["reason"] = _reason(errors)
        return _card("S5-1", False, None, details)
    noisy = [f"{key}/{contact}: {c['status']}" for key, row in rows.items() for contact, c in row["contacts"].items()
             if c["status"] != STATUS_OK and "excluded" not in c]
    if noisy:
        details["reason"] = "; ".join(noisy)
    values = [row["e_max"] for row in rows.values() if row["e_max"] is not None]
    return _card("S5-1", all(row["passed"] for row in rows.values()), max(values) if values else None, details)


# S5-2 ---------------------------------------------------------------------------------------


def _finite(value: object) -> float | None:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        return None
    return float(value)


def _extract_pairs(batch_dir: Path) -> list[dict]:
    try:
        doc = json.loads((batch_dir / "batch-extract.json").read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise _Unjudged(f"batch-extract.json을 읽을 수 없다: {type(exc).__name__}") from None
    if not isinstance(doc, dict) or doc.get("kind") != WIDTH_COMPARE_KIND or not isinstance(doc.get("pairs"), list):
        raise _Unjudged(f"batch-extract.json이 {WIDTH_COMPARE_KIND} 형식이 아니다")
    return [row for row in doc["pairs"] if isinstance(row, dict)]


def _card_s5_2(batch_dir: Path, pairs: list[dict]) -> Card:
    limits = {"dvth": S5_2_VTH_LIMIT, "ss_rel": S5_2_SS_LIMIT}
    try:
        extracted = _extract_pairs(batch_dir)
    except _Unjudged as exc:
        return _card("S5-2", False, None, {"limits": limits, "reason": str(exc)})
    rows: dict[str, dict] = {}
    errors: dict[str, str] = {}
    for pair in pairs:
        key = _pair_key(pair)
        found = [row for row in extracted if row.get("3d") == pair["3d"] and row.get("2d") == pair["2d"]]
        if not found:
            errors[key] = "batch-extract.json에 이 쌍이 없다"
            continue
        for row in found:
            dvth, ss_rel = _finite(row.get("dvth")), _finite(row.get("ss_rel"))
            name = f"{key}|{row.get('sweep')}"
            rows[name] = {"3d": pair["3d"], "2d": pair["2d"], "sweep": row.get("sweep"), "v_d": row.get("v_d"),
                          "vth_3d": row.get("vth_3d"), "vth_2d": row.get("vth_2d"), "dvth": row.get("dvth"),
                          "ss_3d": row.get("ss_3d"), "ss_2d": row.get("ss_2d"), "ss_rel": row.get("ss_rel")}
            if dvth is None or ss_rel is None:
                errors[name] = row.get("reason") or "dvth 또는 ss_rel 값이 없다"
                continue
            ratio = max(abs(dvth) / S5_2_VTH_LIMIT, abs(ss_rel) / S5_2_SS_LIMIT)
            rows[name].update(ratio=ratio, passed=abs(dvth) <= S5_2_VTH_LIMIT and abs(ss_rel) <= S5_2_SS_LIMIT)
    details: dict = {"limits": limits, "pairs": rows}
    if errors:
        details["reason"] = _reason(errors)
        return _card("S5-2", False, None, details)
    return _card("S5-2", all(r["passed"] for r in rows.values()), max(r["ratio"] for r in rows.values()), details)


# S5-3 ---------------------------------------------------------------------------------------


def _s5_3_child(batch_dir: Path, meta: dict, label: str) -> dict:
    _, path = _child(batch_dir, meta, label)
    try:
        doc = json.loads((path / "verify.json").read_text(encoding="utf-8"))
        cards = {c["id"]: c for c in doc["cards"]}
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise _Unjudged(f"자식 {label} verify.json을 읽을 수 없다: {type(exc).__name__}") from None
    row: dict = {}
    for card_id in ("S3-3", "S3-4"):
        if card_id not in cards:
            raise _Unjudged(f"자식 {label} verify.json에 {card_id}가 없다")
        card = cards[card_id]
        value, limit = _finite(card.get("value")), _finite(card.get("limit"))
        row[card_id] = {"passed": card.get("passed"), "value": card.get("value"), "limit": card.get("limit"),
                        "unit": card.get("unit"), "ratio": value / limit if value is not None and limit else None}
        if card.get("passed") is not True and "reason" in (card.get("details") or {}):
            row[card_id]["reason"] = card["details"]["reason"]
    row["passed"] = all(row[c]["passed"] is True for c in ("S3-3", "S3-4"))
    return row


def _card_s5_3(batch_dir: Path, meta: dict, pairs: list[dict]) -> Card:
    rows: dict[str, dict] = {}
    errors: dict[str, str] = {}
    for label in dict.fromkeys(pair["3d"] for pair in pairs):
        try:
            rows[label] = _s5_3_child(batch_dir, meta, label)
        except _Unjudged as exc:
            errors[label] = str(exc)
    details: dict = {"children": rows}
    if errors:
        details["reason"] = _reason(errors)
        return _card("S5-3", False, None, details)
    failed = [f"{label} {c}" for label, row in rows.items() for c in ("S3-3", "S3-4") if row[c]["passed"] is not True]
    if failed:
        details["reason"] = "통과하지 못한 카드: " + ", ".join(failed)
    ratios = [row[c]["ratio"] for row in rows.values() for c in ("S3-3", "S3-4") if row[c]["ratio"] is not None]
    return _card("S5-3", all(row["passed"] for row in rows.values()), max(ratios) if ratios else None, details)


# S5-4 ---------------------------------------------------------------------------------------


def _field_point(run: Run, sweep: str) -> int:
    """k*(extract.json mu_ext.point)가 저장된 필드 점이면 그 점, 아니면 마지막 저장 점."""
    decl = next(s for s in run.meta["sweeps"] if s["name"] == sweep)
    stored = decl["field_points"]
    if not stored:
        raise _Unjudged(f"스윕 {sweep}에 저장된 필드 점이 없다")
    try:
        doc = json.loads((run.path / "extract.json").read_text(encoding="utf-8"))
        kstar = int(doc["sweeps"][sweep]["mu_ext"]["point"])
    except (OSError, ValueError, KeyError, TypeError):
        kstar = None
    return kstar if kstar in stored else int(stored[-1])


def _column_spread(coords: np.ndarray, values: np.ndarray, relative: bool) -> tuple[float, list[float]]:
    """같은 (x, y) 열마다 z 방향 max − min(relative면 그 열의 max로 나눈다)의 최댓값과 그 (x, y)."""
    xy, inverse = np.unique(coords[:, :2], axis=0, return_inverse=True)
    inverse = inverse.ravel()
    high = np.full(len(xy), -np.inf)
    low = np.full(len(xy), np.inf)
    np.maximum.at(high, inverse, values)
    np.minimum.at(low, inverse, values)
    spread = high - low
    if relative:
        spread = np.divide(spread, np.abs(high), out=np.zeros_like(spread), where=high != 0.0)
    k = int(np.argmax(spread))
    return float(spread[k]), [float(v) for v in xy[k]]


def _s5_4_child(batch_dir: Path, meta: dict, label: str) -> dict:
    child, _ = _child(batch_dir, meta, label)
    run = _load(batch_dir, meta, label)
    if run.meta.get("dimension") != 3:
        raise _Unjudged(f"자식 {label}은 3D가 아니다")
    sweep = child.get("solve") or run.meta["sweeps"][0]["name"]
    point = _field_point(run, sweep)
    try:
        node = run.fields(sweep, point).node
    except ResultsError as exc:
        raise _Unjudged(_scrub(exc.reason, batch_dir)) from None
    psi, psi_at, n_rel, n_at = 0.0, None, 0.0, None
    for region, values in node.items():
        coords = run.mesh.regions[region].coords
        if "Potential" in values:
            spread, at = _column_spread(coords, values["Potential"], relative=False)
            if psi_at is None or spread > psi:
                psi, psi_at = spread, {"region": region, "xy": at}
        if "Electrons" in values:
            spread, at = _column_spread(coords, values["Electrons"], relative=True)
            if n_at is None or spread > n_rel:
                n_rel, n_at = spread, {"region": region, "xy": at}
    if psi_at is None:
        raise _Unjudged(f"점 {point}에 Potential 필드가 없다")
    return {"sweep": sweep, "point": point, "dpsi_max": psi, "dpsi_at": psi_at, "dn_rel_max": n_rel if n_at else None,
            "dn_at": n_at}


def _card_s5_4(batch_dir: Path, meta: dict, pairs: list[dict]) -> Card:
    rows: dict[str, dict] = {}
    errors: dict[str, str] = {}
    for label in dict.fromkeys(pair["3d"] for pair in pairs):
        try:
            rows[label] = _s5_4_child(batch_dir, meta, label)
        except _Unjudged as exc:
            errors[label] = str(exc)
    details: dict = {"children": rows, "note": "진단: 보고만 한다(허용치 없음)"}
    if errors:
        details["reason"] = _reason(errors)
    values = [row["dpsi_max"] for row in rows.values()]
    return _card("S5-4", True, max(values) if values else None, details)


# 실행·기록 ----------------------------------------------------------------------------------


def _pairs(meta: dict) -> list[dict] | None:
    pairs = meta.get("width_compare")
    if not pairs:
        return None
    if not isinstance(pairs, list) or not all(isinstance(p, dict) and isinstance(p.get("3d"), str)
                                               and isinstance(p.get("2d"), str) for p in pairs):
        raise _Unjudged("batch.json width_compare가 {\"3d\", \"2d\"} 쌍 목록이 아니다")
    return pairs


def _unjudged_all(reason: str) -> list[Card]:
    """배치 전체를 판정 못 할 때. 진단 카드 S5-4는 그래도 통과(보고만)이고 까닭을 남긴다."""
    cards = [unjudged(CARDS_S5, card_id, reason) for card_id in CARDS_S5]
    cards[-1].passed = True
    return cards


def run_cards_width(batch_dir: str | Path) -> list[Card]:
    """폭 비교 배치 폴더를 읽어 S5-1…S5-4를 이 순서로 만든다."""
    batch_dir = Path(batch_dir)
    try:
        meta = load_batch_meta(batch_dir)
        pairs = _pairs(meta)
    except ResultsError as exc:
        return _unjudged_all(f"batch.json을 읽을 수 없다: {_scrub(exc.reason, batch_dir)}")
    except _Unjudged as exc:
        return _unjudged_all(str(exc))
    if pairs is None:
        return [not_applicable(CARDS_S5, card_id, "목록에 width_compare가 없다") for card_id in CARDS_S5]
    return [_card_s5_1(batch_dir, meta, pairs), _card_s5_2(batch_dir, pairs), _card_s5_3(batch_dir, meta, pairs),
            _card_s5_4(batch_dir, meta, pairs)]


def write_verify_width(batch_dir: str | Path, cards: list[Card]) -> Path:
    """batch_dir/verify.json을 쓴다(모델 비교 `write_verify_compare`와 같은 꼴, diagnostics.extraction "batch-extract.json")."""
    return write_verify_compare(batch_dir, cards)
