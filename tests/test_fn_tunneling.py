"""국소 FN 터널링·준정적 적분 순수 함수(physics/fn_tunneling.py) 시험. DEVSIM 없음.

기대값은 fn_tunneling.md 식(F1–F7)과 입력에서 다시 계산한다.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from opentcad.physics.fn_tunneling import (
    CylStack,
    current_density,
    fn_coefficients,
    heun_update,
    next_dt,
    read_times,
    shell_fields,
    slab_rates,
    step_times,
)
from opentcad.physics.params import CONSTANTS
from opentcad.verify.analytic import dvth_cylindrical

# MACARONI 셀 단면(cm)과 비유전율: 터널 산화막 3.9, 트랩층 7.5, 바깥 층 3.9.
STACK = CylStack(r_a=25e-7, r_c=30e-7, r_n=36e-7, r_g=44e-7, eps_tunnel=3.9, eps_trap=7.5, eps_block=3.9)


@pytest.mark.parametrize(("barrier", "mass"), [(3.1, 0.42), (3.15, 0.4)])
def test_coefficients_match_snow_1967(barrier: float, mass: float) -> None:
    """(a) 식 F2가 Snow 1967 수치 꼴 1.54e-6/(φ·m), 6.83e7·√m·φ^1.5과 상대 3e-3 안(상수 차이는 노트 S-5 표)."""
    a, b = fn_coefficients(barrier, mass)
    assert a == pytest.approx(1.54e-6 / (barrier * mass), rel=3e-3)
    assert b == pytest.approx(6.83e7 * math.sqrt(mass) * barrier**1.5, rel=3e-3)


def test_shell_fields_exact_for_log_potential() -> None:
    """(b) 식 F3: ψ(r) = c·ln(r/r_a)이면 E_a = −E_r(r_a) = c/r_a, E_c = E_r(r_c) = −c/r_c."""
    c = np.array([-3.0, 0.7, 12.5])
    psi_a = c * math.log(STACK.r_a / STACK.r_a)
    psi_c = c * math.log(STACK.r_c / STACK.r_a)
    e_a, e_c = shell_fields(psi_a, psi_c, STACK.r_a, STACK.r_c)
    np.testing.assert_allclose(e_a, c / STACK.r_a, rtol=1e-13, atol=0)
    np.testing.assert_allclose(e_c, -c / STACK.r_c, rtol=1e-13, atol=0)


def test_current_zero_for_nonpositive_field() -> None:
    """(c) 식 F1: E ≤ 0에서 J = 0, E > 0에서 A·E²·exp(−B/E). 식 F4는 음극 면 둘을 짝짓는다."""
    a, b = fn_coefficients(3.1, 0.42)
    e = np.array([-8e6, -1.0, 0.0, 7e6])
    j = current_density(e, a, b)
    assert j[:3].tolist() == [0.0, 0.0, 0.0]
    assert j[3] == pytest.approx(a * 7e6**2 * math.exp(-b / 7e6), rel=1e-15)
    dz = np.array([1e-7, 2e-7])
    rates = slab_rates(np.array([7e6, -7e6]), np.array([-5e6, 6e6]), dz, STACK.r_a, STACK.r_c, a, b)
    expect = [
        -2 * math.pi * STACK.r_a * dz[0] * a * 7e6**2 * math.exp(-b / 7e6),
        2 * math.pi * STACK.r_c * dz[1] * a * 6e6**2 * math.exp(-b / 6e6),
    ]
    np.testing.assert_allclose(rates, expect, rtol=1e-14, atol=0)


def test_k_lambda_matches_fixed_charge_eq5() -> None:
    """식 F7의 K_λ가 verify/analytic.dvth_cylindrical(fixed_charge.md 식 4)을 λ로 나눈 값의 부호 반대와 같다."""
    eps0 = CONSTANTS["eps_0"].value
    conc = -1e19
    layers = [(STACK.r_c, STACK.r_n, STACK.eps_trap * eps0), (STACK.r_n, STACK.r_g, STACK.eps_block * eps0)]
    dvth = dvth_cylindrical(conc, STACK.r_c, STACK.r_n, layers, STACK.r_g)
    lam = CONSTANTS["q"].value * conc * math.pi * (STACK.r_n**2 - STACK.r_c**2)
    assert STACK.k_lambda == pytest.approx(-dvth / lam, rel=1e-12)


def test_heun_matches_closed_form_program() -> None:
    """(d) 식 F6 Heun 걸음으로 식 F7 콜백(18 V, 1e-4 s, ΔV_cap 0.05 V)을 적분한 ΔV_th가 닫힌 꼴과 1 mV 안."""
    a, b = fn_coefficients(3.1, 0.42)
    v_g, v_0, t_end, dv_cap, l_gate = 18.0, 0.68, 1e-4, 0.05, 1.0  # λ는 단위 길이당이므로 L_g = 1 cm
    k_lam, s_p = STACK.k_lambda, STACK.s_prime

    def rate(lam: float) -> float:
        return float(-2 * math.pi * STACK.r_a * current_density(STACK.field_ra(v_g - v_0 + k_lam * lam), a, b))

    lam, t = 0.0, 0.0
    for t_next in step_times(t_end):
        while t < t_next:
            f0 = rate(lam)
            dt = next_dt(f0, dv_cap, k_lam, l_gate, t, t_next)
            f1 = rate(lam + f0 * dt)
            lam = float(heun_update(lam, f0, f1, dt))
            t = t_next if dt == t_next - t else t + dt
    e0 = STACK.field_ra(v_g - v_0)
    k = 2 * math.pi * a * k_lam / s_p
    # ln(e^{B/E0} + k·B·t)를 넘침 없이 계산한다.
    e_t = b / (b / e0 + math.log1p(k * b * t_end * math.exp(-b / e0)))
    dv_exact = (e0 - e_t) * STACK.r_a * s_p
    assert dv_exact > 1.0  # 판정이 의미 있는 크기(포화 쪽)
    assert abs(-k_lam * lam - dv_exact) < 1e-3


def test_step_and_read_times_literals() -> None:
    """(e) 식 F6 걸음 격자와 decade 읽기 시각."""
    assert step_times(1e-4) == [
        1e-10, 2e-10, 5e-10, 1e-9, 2e-9, 5e-9, 1e-8, 2e-8, 5e-8,
        1e-7, 2e-7, 5e-7, 1e-6, 2e-6, 5e-6, 1e-5, 2e-5, 5e-5, 1e-4,
    ]
    assert step_times(3e-10) == [1e-10, 2e-10, 3e-10]
    assert read_times(1e-4) == [1e-9, 1e-8, 1e-7, 1e-6, 1e-5]
    assert read_times(1e-9) == []


def test_next_dt_cap_and_zero_rate() -> None:
    """식 F6 Δt: 상한 ΔV_cap·L_g/(K_λ|Σf₀|)와 다음 격자 중 작은 것, Σf₀ = 0이면 다음 격자까지."""
    cap = 0.05 * 0.5e-4 / (STACK.k_lambda * 3e-12)
    assert next_dt(-3e-12, 0.05, STACK.k_lambda, 0.5e-4, 0.0, 1.0) == cap
    assert next_dt(-3e-12, 0.05, STACK.k_lambda, 0.5e-4, 2e-9, 5e-9) == 5e-9 - 2e-9
    assert next_dt(0.0, 0.05, STACK.k_lambda, 0.5e-4, 2e-9, 5e-9) == 5e-9 - 2e-9


def test_heun_update_conserves_sum() -> None:
    """(f) 식 F6: ΣΔλ = ½(Σf₀ + Σf₁)Δt가 상대 1e-14 안."""
    rng = np.random.default_rng(5)
    lam = rng.uniform(-4e-21, 0.0, 40)  # 걸음 증분과 같은 크기(큰 λ에서는 뺄셈 반올림이 비교를 가린다)
    f0 = rng.uniform(-1e-12, 0.0, 40)
    f1 = rng.uniform(-1e-12, 0.0, 40)
    dt = 3.7e-9
    new = heun_update(lam, f0, f1, dt)
    expect = 0.5 * (f0.sum() + f1.sum()) * dt
    assert (new - lam).sum() == pytest.approx(expect, rel=1e-14)
