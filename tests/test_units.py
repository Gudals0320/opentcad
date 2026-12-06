"""단위 표 변환과 오류 시험."""

from __future__ import annotations

import pytest

from opentcad.units import UNITS, UnitError, format_length, parse_quantity


@pytest.mark.parametrize(
    "value, kind, expected",
    [
        ("20 nm", "length", 20e-7),
        ("1 um", "length", 1e-4),
        ("0.5 um", "length", 0.5e-4),
        ("2 cm", "length", 2.0),
        ("-2 V", "voltage", -2.0),
        ("50 mV", "voltage", 0.05),
        ("1e-7 s", "time", 1e-7),
        ("300 K", "temperature", 300.0),
        ("1e17", "concentration", 1e17),
        ("1e17 cm^-3", "concentration", 1e17),
        (1e17, "concentration", 1e17),
        ("400 cm^2/(V*s)", "mobility", 400.0),
        ("400 cm^2/V/s", "mobility", 400.0),
        ("1e7 cm/s", "velocity", 1e7),
        ("1e7", "velocity", 1e7),
        (1e7, "velocity", 1e7),
        (11.1, "dimensionless", 11.1),
        ("+.5 um", "length", 0.5e-4),
    ],
)
def test_변환(value, kind, expected):
    assert parse_quantity(value, kind) == pytest.approx(expected, rel=1e-15)


@pytest.mark.parametrize(
    "value, kind, fragment",
    [
        ("20", "length", "단위가 없다"),
        (20, "voltage", "단위가 없다"),
        ("1e-7", "time", "단위가 없다"),
        ("300", "temperature", "단위가 없다"),
        ("20 furlong", "length", "쓸 수 없는 단위"),
        ("1 V", "length", "쓸 수 없는 단위"),
        ("1 s", "dimensionless", "쓸 수 없는 단위"),
        ("1e7 m/s", "velocity", "쓸 수 없는 단위"),
        ("1e7 cm/s", "mobility", "쓸 수 없는 단위"),
        ("abc", "length", "숫자로 읽을 수 없다"),
        ("nan", "length", "숫자로 읽을 수 없다"),
        ("1e999 um", "length", "유한한 수가 아니다"),
        (True, "voltage", "참/거짓"),
        ([1], "length", "list"),
        (None, "length", "NoneType"),
    ],
)
def test_오류는_한국어_까닭을_낸다(value, kind, fragment):
    with pytest.raises(UnitError, match=fragment):
        parse_quantity(value, kind)


def test_모르는_종류는_KeyError():
    with pytest.raises(KeyError):
        parse_quantity("1 um", "mass")


def test_표의_종류():
    assert set(UNITS) == {"length", "voltage", "time", "temperature", "concentration", "mobility", "velocity", "energy", "dimensionless"}


def test_format_length는_um로_쓴다():
    assert format_length(0.5e-4) == "0.5 um"
