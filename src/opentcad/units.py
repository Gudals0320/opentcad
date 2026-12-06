"""단위 문자열 해석.

구조 YAML의 값은 ``"20 nm"``처럼 숫자와 단위를 공백으로 띄워 쓴다. 이 모듈은 작은 표로
단위를 내부 단위(DEVSIM 관례: cm, s, V, K, cm^-3, 에너지는 eV)로 바꾼다. 새 의존성(pint 등)을 쓰지 않는다.
"""

from __future__ import annotations

import math
import re

# 종류별 단위 표: 단위 문자열 → 내부 단위로 바꾸는 배율.
UNITS: dict[str, dict[str, float]] = {
    "length": {"nm": 1e-7, "um": 1e-4, "cm": 1.0},
    "voltage": {"V": 1.0, "mV": 1e-3},
    "time": {"s": 1.0},
    "temperature": {"K": 1.0},
    "concentration": {"cm^-3": 1.0},
    "mobility": {"cm^2/(V*s)": 1.0, "cm^2/V/s": 1.0},
    "velocity": {"cm/s": 1.0},
    "energy": {"eV": 1.0},
    "dimensionless": {},
}

# 내부 단위 이름(결과 파일과 오류 메시지에 쓴다).
INTERNAL_UNIT: dict[str, str] = {
    "length": "cm",
    "voltage": "V",
    "time": "s",
    "temperature": "K",
    "concentration": "cm^-3",
    "mobility": "cm^2/(V*s)",
    "velocity": "cm/s",
    "energy": "eV",
    "dimensionless": "1",
}

# 단위를 생략할 수 있는 종류: 생략하면 내부 단위로 읽는다.
BARE_ALLOWED = {"concentration", "mobility", "velocity", "dimensionless"}

_KIND_KO = {
    "length": "길이",
    "voltage": "전압",
    "time": "시간",
    "temperature": "온도",
    "concentration": "농도",
    "mobility": "이동도",
    "velocity": "속도",
    "energy": "에너지",
    "dimensionless": "무차원 수",
}

_NUMBER = re.compile(r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(.*?)\s*$")


class UnitError(ValueError):
    """단위를 해석할 수 없는 값."""


def parse_quantity(value: object, kind: str) -> float:
    """``value``를 ``kind`` 종류의 내부 단위 값(float)으로 바꾼다.

    숫자(int, float)는 단위가 없는 값으로 본다. 단위를 생략할 수 없는 종류(길이, 전압, 시간,
    온도)에서 단위가 없으면 거부한다.
    """
    if kind not in UNITS:
        raise KeyError(f"모르는 값 종류: {kind}")
    if isinstance(value, bool):
        raise UnitError(f"{_KIND_KO[kind]} 자리에 참/거짓 값 {value!r}이 왔다")
    if isinstance(value, (int, float)):
        number, unit = float(value), ""
    elif isinstance(value, str):
        m = _NUMBER.match(value)
        if not m:
            raise UnitError(f"숫자로 읽을 수 없다: {value!r}")
        number, unit = float(m.group(1)), m.group(2)
    else:
        raise UnitError(f"{_KIND_KO[kind]} 값이어야 하는데 {type(value).__name__}이 왔다: {value!r}")
    if not math.isfinite(number):
        raise UnitError(f"유한한 수가 아니다: {value!r}")
    table = UNITS[kind]
    if unit == "":
        if kind in BARE_ALLOWED:
            return number
        known = ", ".join(table)
        raise UnitError(f"{_KIND_KO[kind]}에 단위가 없다: {value!r} (쓸 수 있는 단위: {known})")
    if unit not in table:
        known = ", ".join(table) if table else "없음(단위 없이 쓴다)"
        raise UnitError(
            f"{_KIND_KO[kind]}에 쓸 수 없는 단위 '{unit}': {value!r} (쓸 수 있는 단위: {known})"
        )
    return number * table[unit]


def format_length(cm: float) -> str:
    """오류 메시지용 길이 표기(um)."""
    return f"{cm * 1e4:.6g} um"
