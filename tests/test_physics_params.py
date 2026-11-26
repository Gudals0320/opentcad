"""파라미터 표·출처·덮어쓰기 시험(devsim 없이)."""

from __future__ import annotations

import pytest

from opentcad.physics.models import MODELS, STAGE1_MODELS
from opentcad.physics.params import (
    CONSTANTS,
    MATERIALS,
    devsim_parameters,
    parse_overrides,
    resolve_material,
)

OVERRIDE = "input:physics.params"


def test_상수는_testing_0_1_표와_같다():
    assert CONSTANTS["q"].value == 1.6e-19
    assert CONSTANTS["k"].value == 1.3806503e-23
    assert CONSTANTS["eps_0"].value == 8.85e-14


def test_Si_기본값은_testing_0_1_표와_같다():
    r = resolve_material("Si")
    assert r["eps_r"].value == 11.1
    assert r["n_i"].value == 1.0e10
    assert (r["mu_n"].value, r["mu_p"].value) == (400.0, 200.0)
    assert (r["taun"].value, r["taup"].value) == (1e-5, 1e-5)
    assert (r["n1"].value, r["p1"].value) == (1.0e10, 1.0e10)
    assert set(r) == set(MATERIALS["Si"])


def test_기본값은_출처를_갖는다():
    r = resolve_material("Si")
    assert all("simple_physics.py" in p.source for p in r.values())
    assert r["n1"].source.endswith("(= n_i)")
    assert r["taun"].unit == "s" and r["n_i"].unit == "cm^-3" and r["mu_n"].unit == "cm^2/(V*s)"


def test_YAML_덮어쓰기와_출처():
    overrides, issues = parse_overrides({"Si": {"taun": "1e-7 s", "taup": "1e-7 s"}})
    assert issues == []
    r = resolve_material("Si", overrides["Si"], OVERRIDE)
    assert (r["taun"].value, r["taup"].value) == (1e-7, 1e-7)
    assert r["taun"].source == r["taup"].source == OVERRIDE
    assert r["mu_n"].source.startswith("DEVSIM 2.12.0")  # 덮어쓰지 않은 값은 기본 출처


def test_덮어쓴_출처_기본_문자열():
    r = resolve_material("Si", {"taun": 1e-7})
    assert r["taun"].source == OVERRIDE


def test_n1_p1은_n_i에서_유도된다():
    r = resolve_material("Si", {"n_i": 2e10}, OVERRIDE)
    assert (r["n1"].value, r["p1"].value) == (2e10, 2e10)
    assert "(= n_i)" in r["n1"].source  # 덮어쓴 n_i를 따르지만 출처는 유도 표기
    r = resolve_material("Si", {"n1": 5e9}, OVERRIDE)
    assert r["n1"].value == 5e9 and r["n1"].source == OVERRIDE
    assert r["p1"].value == 1.0e10


def test_as_dict는_JSON으로_쓸_수_있다():
    assert resolve_material("Si")["taun"].as_dict() == {
        "value": 1e-5,
        "unit": "s",
        "source": MATERIALS["Si"]["taun"].source,
    }


def test_devsim_parameters_이름과_값():
    r = resolve_material("Si")
    p = devsim_parameters(r, 300.0)
    assert set(p) == {
        "Permittivity", "ElectronCharge", "n_i", "T", "kT", "V_t",
        "mu_n", "mu_p", "n1", "p1", "taun", "taup",
    }  # fmt: skip
    assert p["Permittivity"] == 11.1 * 8.85e-14
    assert p["ElectronCharge"] == 1.6e-19
    assert p["T"] == 300.0


@pytest.mark.parametrize("temperature", [300.0, 350.0, 250.0])
def test_V_t는_항상_kT_q(temperature):
    p = devsim_parameters(resolve_material("Si"), temperature)
    assert p["kT"] == 1.3806503e-23 * temperature
    assert p["V_t"] == 1.3806503e-23 * temperature / 1.6e-19


def test_V_t_300K는_0_0258872():
    assert devsim_parameters(resolve_material("Si"), 300.0)["V_t"] == pytest.approx(0.0258872, abs=1e-7)


@pytest.mark.parametrize(
    "raw, loc, fragment",
    [
        ({"GaAs": {"taun": "1 s"}}, "physics.params.GaAs", "모르는 재료"),
        ({"Si": {"tau": "1 s"}}, "physics.params.Si.tau", "없는 파라미터"),
        ({"Si": {"taun": "1 V"}}, "physics.params.Si.taun", "쓸 수 없는 단위"),
        ({"Si": {"taun": "1e-7"}}, "physics.params.Si.taun", "단위가 없다"),
        ({"Si": {"taun": "0 s"}}, "physics.params.Si.taun", "양수"),
        ({"Si": {"taun": "-1 s"}}, "physics.params.Si.taun", "양수"),
        ({"Si": 3}, "physics.params.Si", "표여야"),
        ([1], "physics.params", "표여야"),
    ],
)
def test_parse_overrides_오류(raw, loc, fragment):
    _, issues = parse_overrides(raw)
    assert any(l == loc and fragment in m for l, m in issues), issues


def test_모델_카탈로그의_1단계_조합():
    assert STAGE1_MODELS == frozenset(
        {"poisson", "continuity", "srh", "mobility.constant"}
    )
    assert set(MODELS) == STAGE1_MODELS
