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


# §0.1 상수(DEVSIM 2.12.0 python_packages/simple_physics.py 값). verify는 physics를 import하지 않으므로 여기 적는다.
_Q = 1.6e-19
_K_B = 1.3806503e-23
_EPS_0 = 8.85e-14


def liu_reference(
    length: float,
    v_d: float,
    *,
    t_ox: float,
    n_a: float,
    n_d: float,
    eps_si: float,
    eps_ox: float,
    n_i: float,
    v_t: float,
    q: float,
) -> dict[str, float]:
    """Liu 특성 길이 모형의 ΔV_th·DIBL(E-11, docs/research/testing-basis.md "4단계 참고값").

    φ_F = V_t ln(p0/n_i), W_dmax = sqrt(2 ε_si 2φ_F/(q N_A)), l = sqrt(ε_si t_ox W_dmax/ε_ox),
    V_bi = V_t ln(N_D N_A/n_i^2), s = e^(-L/2l) + 2 e^(-L/l),
    ΔV_th = -[2(V_bi - 2φ_F) + V_d] s, DIBL = 1000 s (mV/V). 길이·두께 cm, 유전율 F/cm, 농도 cm^-3.
    판정에 쓰지 않는다. 리포트에 시뮬레이션 값과 나란히 적는 참고값이다.
    """
    _, p0 = contact_density(-n_a, n_i)
    phi_f = v_t * math.log(p0 / n_i)
    w_dmax = math.sqrt(2.0 * eps_si * 2.0 * phi_f / (q * n_a))
    l_char = math.sqrt(eps_si * t_ox * w_dmax / eps_ox)
    v_bi = v_t * math.log(n_d * n_a / n_i**2)
    s = math.exp(-length / (2.0 * l_char)) + 2.0 * math.exp(-length / l_char)
    return {
        "l": l_char,
        "v_bi": v_bi,
        "two_phi_f": 2.0 * phi_f,
        "dvth": -(2.0 * (v_bi - 2.0 * phi_f) + v_d) * s,
        "dibl": 1000.0 * s,
    }


def liu_inputs(run_meta: dict) -> dict:
    """MOSFET run.json에서 `liu_reference`의 키워드 인자를 만든다(E-11).

    계산할 수 없는 입력(n_a·n_d ≤ 0, 값 없음)이면 예외 없이 {"error": "<까닭>"}을 돌려준다.
    """
    try:
        device = run_meta["device"]
        n_a, n_d, t_ox = float(device["n_a"]), float(device["n_d"]), float(device["t_ox"])
        if not n_a > 0:
            return {"error": f"n_a <= 0 ({n_a:g})"}
        if not n_d > 0:
            return {"error": f"n_d <= 0 ({n_d:g})"}
        if not t_ox > 0:
            return {"error": f"t_ox <= 0 ({t_ox:g})"}
        material = {r["name"]: r["material"] for r in run_meta["mesh"]["regions"]}
        params = run_meta["parameters"]
        si = params[material[device["semiconductor_region"]]]
        ox = params[material[device["gate_region"]]]
        temperature = float(run_meta["temperature"])
        return {
            "t_ox": t_ox,
            "n_a": n_a,
            "n_d": n_d,
            "eps_si": float(si["eps_r"]["value"]) * _EPS_0,
            "eps_ox": float(ox["eps_r"]["value"]) * _EPS_0,
            "n_i": float(si["n_i"]["value"]),
            "v_t": _K_B * temperature / _Q,
            "q": _Q,
        }
    except (KeyError, TypeError, ValueError) as exc:
        return {"error": f"입력 없음 또는 형식 오류: {exc!r}"}
