"""1D 원통 FN 과도 해석식(fn_tunneling.md 식 F7)과 긴 게이트 판정 long_gate 시험. DEVSIM 없음.

기대값은 fixed_charge.md 식 5와 fn_tunneling.md 식 F7에서 입력(셀 기하, FN 계수)으로 다시 계산한다.
"""

from __future__ import annotations

import math

import pytest
from scipy.integrate import solve_ivp

from opentcad.physics.fn_tunneling import fn_coefficients
from opentcad.physics.params import CONSTANTS
from opentcad.verify.analytic import (
    dvth_cylindrical,
    fn_program_transient,
    fn_stack_from_meta,
    fn_v0,
    long_gate,
)

NM = 1e-7  # cm


def _cell_meta(gate_y_nm: tuple[float, float]) -> dict:
    """MACARONI 셀 run.json 발췌. 반경 스택은 긴 셀과 같고 게이트 y 구간만 바꾼다(길이 cm)."""
    regions = [
        ("core", "SiO2", 0, 15),
        ("ch", "Si", 15, 25),
        ("tox", "SiO2", 25, 30),
        ("nit", "Si3N4", 30, 36),
        ("box", "SiO2", 36, 44),
    ]
    return {
        "device": {"semiconductor_region": "ch", "gate_region": "box"},
        "parameters": {m: {"eps_r": {"value": v}} for m, v in (("Si", 11.1), ("SiO2", 3.9), ("Si3N4", 7.5))},
        "structure": {
            "dimension": 2,
            "charges": [{"region": "nit", "conc": -1e19}],
            "device": {"gate": "gate"},
            "regions": [
                {"name": n, "material": m, "x": [a * NM, b * NM], "y": [0.0, 700 * NM]} for n, m, a, b in regions
            ],
            "contacts": [
                {"name": "gate", "type": "oxide", "x": 44 * NM, "y": [gate_y_nm[0] * NM, gate_y_nm[1] * NM]}
            ],
        },
    }


def _gate_length(meta: dict) -> float:
    y0, y1 = meta["structure"]["contacts"][0]["y"]
    return y1 - y0


A, B = fn_coefficients(3.1, 0.42)
LONG = _cell_meta((100, 600))
STACK = fn_stack_from_meta(LONG)
V_G = 18.0
V_0 = 0.6792


def _lsoda_dv(t_end: float) -> float:
    """식 F7과 독립인 참조: ΔV' = 2π r_a K_λ J(E), E = (V_G − V_0 − ΔV)/(r_a S')를 LSODA로 적분한 ΔV(t_end) [V]."""

    def rhs(_t: float, dv: list[float]) -> list[float]:
        e = (V_G - V_0 - dv[0]) / (STACK.r_a * STACK.s_prime)
        j = A * e * e * math.exp(-B / e) if e > 0 else 0.0
        return [2.0 * math.pi * STACK.r_a * STACK.k_lambda * j]

    sol = solve_ivp(rhs, (0.0, t_end), [0.0], method="LSODA", rtol=1e-10, atol=1e-12, t_eval=[t_end])
    return float(sol.y[0, -1])


def test_k_lambda_matches_fixed_charge_eq5() -> None:
    """셀 기하에서 만든 K_λ가 fixed_charge.md 식 5로 다시 계산한 −ΔV_th/λ와 상대 1e-12 안이다."""
    eps0 = CONSTANTS["eps_0"].value
    conc = -1e19
    r_c, r_n, r_g = 30 * NM, 36 * NM, 44 * NM
    layers = [(r_c, r_n, 7.5 * eps0), (r_n, r_g, 3.9 * eps0)]
    dvth = dvth_cylindrical(conc, r_c, r_n, layers, r_g)
    lam = CONSTANTS["q"].value * conc * math.pi * (r_n**2 - r_c**2)
    assert STACK.k_lambda == pytest.approx(-dvth / lam, rel=1e-12)


def test_v0_round_trip_and_transient_at_1e4() -> None:
    """V_0 = 0.6792 V 입력이 fn_v0 왕복과 식 F7 ΔV(1e-4 s)에서 1 mV 안이다."""
    e_center0 = (V_G - V_0) / (STACK.r_a * STACK.s_prime)
    assert fn_v0(V_G, e_center0, STACK) == pytest.approx(V_0, rel=1e-12)
    dv = fn_program_transient(V_G, V_0, [1e-4], A, B, STACK)
    assert float(dv[0]) == pytest.approx(_lsoda_dv(1e-4), abs=1e-3)


def test_transient_saturates() -> None:
    """포화: ΔV(1e-2) − ΔV(1e-3) < ΔV(1e-5) − ΔV(1e-6)."""
    dv = fn_program_transient(V_G, V_0, [1e-6, 1e-5, 1e-3, 1e-2], A, B, STACK)
    assert dv[3] - dv[2] < dv[1] - dv[0]


def test_long_gate_passes_cell_long_and_names_cause_for_cell_short() -> None:
    """긴 셀(L 500 nm)은 통과하고, 짧은 셀(WL 30 nm)은 Q1 까닭 문자열을 돌려준다."""
    assert long_gate(_gate_length(LONG), STACK.r_g, STACK.r_a) is None
    cause = long_gate(_gate_length(_cell_meta((40, 70))), STACK.r_g, STACK.r_a)
    assert cause is not None and cause.startswith("Q1")
