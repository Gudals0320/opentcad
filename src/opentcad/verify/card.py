"""검증 카드의 공통 틀: `Card`, 카드 표를 받는 카드 만들기, 해당 없음·판정 못 함 카드.

S1(cards.py)과 S3(cards_mosfet.py)가 같이 쓴다. 카드 표는 id -> (제목, 허용치, 단위) 또는 (제목, 허용치, 단위, 등급)이다.
등급(severity)은 "error"(기본)나 "warning"이고, warning 카드는 실패해도 종료 코드에 넣지 않는다(D-18).
"""

from __future__ import annotations

import functools
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field

from opentcad.results import ResultsError, Run

SCHEMA_VERSION = 1

CardTable = Mapping[str, tuple]


@dataclass
class Card:
    id: str
    title: str
    passed: bool | None  # None = 해당 없음
    value: float | None
    limit: float
    unit: str
    details: dict = field(default_factory=dict)
    severity: str = "error"


def _entry(table: CardTable, card_id: str, severity: str | None) -> tuple[str, float, str, str]:
    title, limit, unit, *own = table[card_id]
    return title, limit, unit, own[0] if own else (severity or "error")


def card_factory(table: CardTable, severity: str | None = None):
    """card_id -> 데코레이터. fn(*runs) -> (passed, value, details)를 Card를 돌려주는 함수로 만든다. 판정 못 하면 passed False.

    severity는 표 항목에 등급이 없을 때 쓰는 기본 등급이다(없으면 "error").
    """

    def card(card_id: str):
        title, limit, unit, level = _entry(table, card_id, severity)

        def wrap(fn: Callable[..., tuple[bool | None, float | None, dict]]):
            @functools.wraps(fn)
            def inner(*runs: Run | None) -> Card:
                try:
                    passed, value, details = fn(*runs)
                except (ResultsError, ValueError, KeyError) as exc:
                    return Card(card_id, title, False, None, limit, unit,
                                {"reason": f"{type(exc).__name__}: {exc}"}, level)
                return Card(card_id, title, passed, value, limit, unit, details, level)

            return inner

        return wrap

    return card


def unjudged(table: CardTable, card_id: str, reason: str) -> Card:
    """판정 못 한 카드(passed False)."""
    title, limit, unit, level = _entry(table, card_id, None)
    return Card(card_id, title, False, None, limit, unit, {"reason": reason}, level)


def not_applicable(table: CardTable, card_id: str, reason: str) -> Card:
    """해당 없음 카드(passed None)."""
    title, limit, unit, level = _entry(table, card_id, None)
    return Card(card_id, title, None, None, limit, unit, {"reason": reason}, level)
