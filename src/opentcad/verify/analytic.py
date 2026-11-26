"""검증 카드가 쓰는 해석식: 옴 접촉 전위(S1-2)와 짧은 다이오드 전류(S1-7).

접촉식은 DEVSIM 2.12.0 python_packages/simple_physics.py 31-32줄(celec, chole)과 같은 식을 독립으로
다시 쓴 것이다(Apache-2.0, 코드는 가져오지 않았다). S1-7 식은 docs/research/testing-basis.md "S1-7 해석식"이다.
단위는 cm·s·V·K, 전류 밀도는 A/cm^2다.
"""

from __future__ import annotations

import math


def contact_density(net_doping: float, n_i: float) -> tuple[float, float]:
    """옴 접촉의 (celec, chole), cm^-3. simple_physics의 접촉 경계 조건과 같다."""
    root = math.sqrt(net_doping**2 + 4.0 * n_i**2)
    celec = 1e-10 + 0.5 * abs(net_doping + root)
    chole = 1e-10 + 0.5 * abs(-net_doping + root)
    return celec, chole


def contact_potential(net_doping: float, n_i: float, v_t: float) -> float:
    """0 V 옴 접촉의 전위: N > 0이면 +V_t ln(celec/n_i), 아니면 -V_t ln(chole/n_i)."""
    celec, chole = contact_density(net_doping, n_i)
    if net_doping > 0:
        return v_t * math.log(celec / n_i)
    return -v_t * math.log(chole / n_i)


def builtin_potential(n_left: float, n_right: float, n_i: float, v_t: float) -> float:
    """열평형에서 양끝 전위차 ψ(끝) - ψ(0)의 기대값(S1-2). p가 어느 쪽이든 같은 식이다."""
    return contact_potential(n_right, n_i, v_t) - contact_potential(n_left, n_i, v_t)


def short_diode_current(
    voltage: float, *, n_a: float, n_d: float, w_p: float, w_n: float, params: dict[str, float]
) -> float:
    """짧은 다이오드의 접합 전압 V(p쪽 - n쪽)에서 p쪽 전극으로 들어가는 전류 밀도(S1-7).

    J = q n_i^2 [D_n / (N_A W_p') + D_p / (N_D W_n')] (exp(V/V_t) - 1), D = μ V_t,
    W = sqrt(2 ε (V_bi - V)(1/N_A + 1/N_D) / q), x_p = W N_D/(N_A + N_D), x_n = W N_A/(N_A + N_D),
    W_p' = w_p - x_p, W_n' = w_n - x_n. w_p·w_n은 접합에서 각 전극까지 거리(cm).
    params 키: q, V_t, n_i, mu_n, mu_p, eps(F/cm).
    """
    q, v_t, n_i = params["q"], params["V_t"], params["n_i"]
    v_bi = builtin_potential(-n_a, n_d, n_i, v_t)
    width = math.sqrt(2.0 * params["eps"] * (v_bi - voltage) * (1.0 / n_a + 1.0 / n_d) / q)
    w_p_eff = w_p - width * n_d / (n_a + n_d)
    w_n_eff = w_n - width * n_a / (n_a + n_d)
    d_n, d_p = params["mu_n"] * v_t, params["mu_p"] * v_t
    return q * n_i**2 * (d_n / (n_a * w_p_eff) + d_p / (n_d * w_n_eff)) * math.expm1(voltage / v_t)
