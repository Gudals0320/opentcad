"""멀티셀 M3 카드 SM3-1a·SM3-1b·SM3-2(계획 mc-m3 할 일 7). devsim을 import하지 않는다.

카드는 배치 폴더의 batch-extract.json(`results.batch_pattern`·`results.batch_read_check`, format.md "패턴(pattern)"·"읽기 대조(read_check)")만 읽는다.
SM3-1a(read_check): 값 = sweep 행 max |diff|(읽기 V_th − 같은 셀 gate 스윕 V_th). 행이 없으면 해당 없음, diff가 null인 행이 있으면 판정 못 함.
SM3-1b(read_check): 값 = order 행 max(max_abs_diff)(읽는 차례만 다른 두 읽기의 셀 V_th 차). 행이 없으면 해당 없음.
SM3-2(pattern, judge true일 때만): 값 = 패턴 수(자식 행 수), 한도는 하한이다. 통과 = 값 ≥ 한도, V_th·ΔV_th 누락 0,
      모든 위치×상태 V_th 분포 count ≥ 1, 모든 인접 상태 마진(위치마다와 전체) complete. ΔV_th·마진은 multicell/string.md 식 S10a·S10b다.
batch.json·batch-extract.json을 못 읽으면 판정 못 함(passed False), 목록에 그 키가 없으면 해당 없음(passed None)이다.
모든 카드 details에 한도 방향 `bound`가 있다: SM3-2는 상태와 무관하게 "lower", 나머지는 "upper"(SM2-3과 같은 꼴).
"""

from __future__ import annotations

import json
from pathlib import Path

from opentcad.results import ResultsError
from opentcad.results.batch import load_batch_meta
from opentcad.results.batch_pattern import PATTERN_KIND
from opentcad.results.batch_read_check import READ_CHECK_KIND
from opentcad.verify.card import Card, not_applicable, unjudged
from opentcad.verify.cards_compare import scrub, write_verify_compare
from opentcad.verify.cards_multicell import LOWER_BOUND, UPPER_BOUND

# id -> (제목, 허용치, 단위). SM3-2의 허용치는 패턴 수의 하한이다(판정 패턴 집합 4상태 × 3셀 = 64).
CARDS_SM3: dict[str, tuple] = {
    "SM3-1a": ("읽기 대 스윕 V_th 차", 5e-5, "V"),
    "SM3-1b": ("읽는 차례 V_th 차", 1e-9, "V"),
    "SM3-2": ("패턴 수(하한)", 64, "개"),
}
LOWER_BOUND_CARD = "SM3-2"  # 허용치가 하한인 SM3 카드(나머지는 상한)
_READ_CHECK_IDS = ("SM3-1a", "SM3-1b")


class _Unjudged(Exception):
    """판정하지 못했다(카드는 passed False와 까닭)."""


def _card(card_id: str, passed: bool, value: float | None, details: dict) -> Card:
    title, limit, unit = CARDS_SM3[card_id]
    return Card(card_id, title, passed, value, limit, unit, details)


def _with_bound(cards: list[Card]) -> list[Card]:
    for card in cards:
        card.details["bound"] = LOWER_BOUND if card.id == LOWER_BOUND_CARD else UPPER_BOUND
    return cards


def _extract(batch_dir: Path, kind: str) -> dict:
    try:
        doc = json.loads((batch_dir / "batch-extract.json").read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise _Unjudged(f"batch-extract.json을 읽을 수 없다: {type(exc).__name__}") from None
    if not isinstance(doc, dict) or doc.get("kind") != kind:
        raise _Unjudged(f"batch-extract.json이 {kind} 형식이 아니다")
    return doc


def _malformed(exc: Exception) -> str:
    """batch-extract.json에 카드가 읽는 키·모양이 없을 때(SM2와 같은 규칙: 판정 못 함)."""
    return (f"batch-extract.json에 필요한 항목이 없거나 모양이 다르다: {type(exc).__name__} {exc}")


def _meta_block(batch_dir: Path, key: str, ids: tuple[str, ...]) -> tuple[dict | None, list[Card]]:
    """batch.json의 key 블록. 못 읽으면 판정 못 함 카드, 키가 없으면 해당 없음 카드를 함께 돌려준다."""
    try:
        meta = load_batch_meta(batch_dir)
    except ResultsError as exc:
        return None, [unjudged(CARDS_SM3, i, f"batch.json을 읽을 수 없다: {scrub(exc.reason, batch_dir)}") for i in ids]
    if not meta.get(key):
        return None, [not_applicable(CARDS_SM3, i, f"목록에 {key}이 없다") for i in ids]
    return meta[key], []


# SM3-1a·SM3-1b ------------------------------------------------------------------------------


def _card_max(card_id: str, rows: list[dict], key: str, batch_dir: Path) -> Card:
    """행마다 |row[key]|의 최댓값을 한도(상한)와 견준다. null인 행이 있으면 판정 못 함."""
    details: dict = {"rows": rows}
    missing = [i for i, row in enumerate(rows) if row[key] is None]
    if missing:
        why = "; ".join(e for i in missing for e in rows[i]["errors"]) or f"{key}가 없다"
        details["reason"] = scrub(f"판정 못 함: 행 {missing}: {why}", batch_dir)
        return _card(card_id, False, None, details)
    value = max(abs(row[key]) for row in rows)
    return _card(card_id, value <= CARDS_SM3[card_id][1], value, details)


def run_cards_read_check(batch_dir: str | Path) -> list[Card]:
    """읽기 대조 배치 폴더를 읽어 SM3-1a(sweep), SM3-1b(order)를 만든다."""
    batch_dir = Path(batch_dir)
    _, early = _meta_block(batch_dir, "read_check", _READ_CHECK_IDS)
    if early:
        return _with_bound(early)
    try:
        doc = _extract(batch_dir, READ_CHECK_KIND)
    except _Unjudged as exc:
        return _with_bound([unjudged(CARDS_SM3, i, str(exc)) for i in _READ_CHECK_IDS])
    cards = []
    for card_id, section, key, absent in (("SM3-1a", "sweep", "diff", "목록에 read_check.sweep이 없다"),
                                          ("SM3-1b", "order", "max_abs_diff", "목록에 read_check.order가 없다")):
        try:
            rows = doc[section]
            cards.append(_card_max(card_id, rows, key, batch_dir) if rows else not_applicable(CARDS_SM3, card_id, absent))
        except (KeyError, TypeError) as exc:
            cards.append(unjudged(CARDS_SM3, card_id, _malformed(exc)))
    return _with_bound(cards)


# SM3-2 --------------------------------------------------------------------------------------


def _card_sm3_2(doc: dict) -> Card:
    rows = doc["children"]
    n_states = len(doc["states"])
    empty = [f"{p['cell']}/{s}" for p in doc["positions"] for s in map(str, range(n_states)) if p["vth"][s]["count"] < 1]
    margins = [(p["cell"], p["pairs"]) for p in doc["margin"]["positions"]] + [("all", doc["margin"]["all"])]
    incomplete = [f"{where}/{m['low']}-{m['high']}" for where, pairs in margins for m in pairs if not m["complete"]]
    value = len(rows)
    details = {
        "n_patterns": value,
        "n_missing_vth": sum(v is None for row in rows for v in row["vth"]),
        "n_missing_dvth": sum(v is None for row in rows for v in row["dvth"]),
        "empty_groups": empty, "incomplete_margins": incomplete,
    }
    checks = {
        "n_patterns_at_least_limit": value >= CARDS_SM3["SM3-2"][1],
        "no_missing": details["n_missing_vth"] == 0 and details["n_missing_dvth"] == 0,
        "no_empty_groups": not empty, "margins_complete": not incomplete,
    }
    details["checks"] = checks
    failed = [key for key, ok in checks.items() if not ok]
    if failed:
        details["reason"] = "통과하지 못한 조건: " + ", ".join(failed)
    return _card("SM3-2", not failed, value, details)


def run_cards_pattern(batch_dir: str | Path) -> list[Card]:
    """셀 패턴 배치 폴더를 읽어 [SM3-2]를 만든다. pattern.judge가 false면 해당 없음이다."""
    batch_dir = Path(batch_dir)
    block, early = _meta_block(batch_dir, "pattern", ("SM3-2",))
    if early:
        return _with_bound(early)
    if not block.get("judge"):
        return _with_bound([not_applicable(CARDS_SM3, "SM3-2", "목록 pattern.judge가 false다")])
    try:
        doc = _extract(batch_dir, PATTERN_KIND)
    except _Unjudged as exc:
        return _with_bound([unjudged(CARDS_SM3, "SM3-2", str(exc))])
    try:
        return _with_bound([_card_sm3_2(doc)])
    except (KeyError, TypeError, IndexError) as exc:
        return _with_bound([unjudged(CARDS_SM3, "SM3-2", _malformed(exc))])


def write_verify_pattern(batch_dir: str | Path, cards: list[Card]) -> Path:
    """batch_dir/verify.json을 쓴다(`cards_multicell.write_verify_interference`와 같은 꼴)."""
    return write_verify_compare(batch_dir, cards)


def write_verify_read_check(batch_dir: str | Path, cards: list[Card]) -> Path:
    """batch_dir/verify.json을 쓴다(`write_verify_pattern`과 같은 꼴)."""
    return write_verify_compare(batch_dir, cards)
