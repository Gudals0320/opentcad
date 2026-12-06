"""검증 카드가 쓰는 해석식: 옴 접촉 전위(S1-2)와 짧은 다이오드 전류(S1-7).

접촉식은 DEVSIM 2.12.0 python_packages/simple_physics.py 31-32줄(celec, chole)과 같은 식을 독립으로
다시 쓴 것이다(Apache-2.0, 코드는 가져오지 않았다). S1-7 식은 docs/research/testing-basis.md "S1-7 해석식"이다.
단위는 cm·s·V·K, 전류 밀도는 A/cm^2다.
"""

from __future__ import annotations

import math

import numpy as np

from opentcad.physics.fn_tunneling import CylStack
from opentcad.physics.params import MATERIAL_CLASS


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


# --- 갇힌 전하 ΔV_th (fixed_charge.md 식 4–6) ---

_GEOMETRY_TOL = 1e-9  # 길이 비교의 상대 허용(구조 YAML 단위 변환 오차보다 충분히 크다)
_Layers = list[tuple[float, float, float]]  # (안쪽 끝, 바깥 끝, ε[F/cm]) 안에서 바깥 순서


def _trapped_integral(conc: float, a: float, b: float, layers: _Layers, g: float, *, radial: bool) -> float:
    """-∫_a^g Q_enc/(2π ε r) dr(원통, 식 4) 또는 -∫_a^g Q_enc/ε dx(평면)을 층마다 닫힌 꼴로 더한다.

    Q_enc/(2π)는 원통 ρ(min(r,b)²-a²)/2, 평면은 ρ(min(x,b)-a). 층 안에서 ε가 상수이므로 [a,b] 구간은 원시함수
    (r²/2 - a² ln r)·ρ/(2ε) 또는 (x²/2 - a x)·ρ/ε, 그 바깥은 (b²-a²)ρ/(2ε)·ln r 또는 (b-a)ρ x/ε다(식 5, 6은 층 둘일 때).
    """
    rho = _Q * conc
    total = 0.0
    for lo, hi, eps in layers:
        for u, v, inside in ((max(lo, a), min(hi, b, g), True), (max(lo, b, a), min(hi, g), False)):
            if not v > u:
                continue
            if radial and inside:
                part = (v**2 - u**2) / 2.0 - a**2 * math.log(v / u)
            elif radial:
                part = (b**2 - a**2) * math.log(v / u)
            elif inside:
                part = (v**2 - u**2) / 2.0 - a * (v - u)
            else:
                part = (b - a) * (v - u)
            total += rho * part / ((2.0 if radial else 1.0) * eps)
    return -total


def dvth_cylindrical(conc: float, r_a: float, r_b: float, layers: _Layers, r_g: float) -> float:
    """원통 갇힌 전하(질화막 r_a..r_b, conc cm^-3)가 옮기는 V_th(V). fixed_charge.md 식 4(닫힌 꼴은 식 5)."""
    return _trapped_integral(conc, r_a, r_b, layers, r_g, radial=True)


def dvth_planar(conc: float, t_a: float, t_b: float, layers: _Layers, x_g: float) -> float:
    """평면 갇힌 전하(x = t_a..t_b)가 옮기는 V_th(V). fixed_charge.md 식 6(층 둘일 때)의 층 일반형."""
    return _trapped_integral(conc, t_a, t_b, layers, x_g, radial=False)


def trap_inputs(run_meta: dict) -> dict:
    """수직 gate 셀 run.json에서 `dvth_cylindrical`·`dvth_planar` 인자를 만든다(키 conc·r_a·r_b·layers·r_g).

    전하 상자 하나, 반도체 x 위끝 `semi_top`, gate x, 게이트 y(축 방향) 가운데 선을 지나는 절연체 층과 ε(run.json parameters)를 읽는다.
    평면 인자는 같은 키를 쓴다(r_a=t_a, r_b=t_b, r_g=x_g). 적용 조건 판정용으로 `gate_y`·`charge_y`도 돌려준다.
    전제 위반(전하 상자 없음·둘 이상, 상자가 게이트 y 구간을 덮지 않음, 상자가 반도체와 gate 사이 밖, 수평 gate, 층 틈)은
    예외 없이 {"error": "<까닭>"}이다.
    """
    try:
        st = run_meta["structure"]
        if st["dimension"] != 2:
            return {"error": f"2D 구조만 다룬다(dimension {st['dimension']})"}
        boxes = [c for c in (st.get("charges") or []) if c["conc"] != 0]
        if len(boxes) != 1:
            return {"error": f"0이 아닌 전하 상자가 하나여야 한다({len(boxes)}개)"}
        box = boxes[0]
        gate = next(c for c in st["contacts"] if c["name"] == st["device"]["gate"])
        if not (isinstance(gate["y"], (list, tuple)) and isinstance(gate["x"], (int, float))):
            return {"error": "수직 gate(x 하나, y 구간)만 다룬다(수평 gate)"}
        gate_x, gate_y = float(gate["x"]), (float(gate["y"][0]), float(gate["y"][1]))
        regions = {r["name"]: r for r in st["regions"]}
        semi_top = float(regions[run_meta["device"]["semiconductor_region"]]["x"][1])
        tol = _GEOMETRY_TOL * (gate_x - semi_top)
        box_x, box_y = box["x"], box["y"]
        y_tol = _GEOMETRY_TOL * (gate_y[1] - gate_y[0])
        if box_y[0] > gate_y[0] + y_tol or box_y[1] < gate_y[1] - y_tol:
            return {"error": f"전하 상자 y {list(box_y)}가 게이트 y 구간 {list(gate_y)}를 덮지 않는다"}
        if box_x[0] < semi_top - tol or box_x[1] > gate_x + tol:
            return {"error": f"전하 상자 x {list(box_x)}가 반도체 위끝 {semi_top:g}와 gate {gate_x:g} 사이 밖이다"}
        y_mid = 0.5 * (gate_y[0] + gate_y[1])
        stack = sorted(
            (r for r in st["regions"] if r["x"][0] >= semi_top - tol and r["x"][1] <= gate_x + tol and r["y"][0] <= y_mid <= r["y"][1]),
            key=lambda r: r["x"][0],
        )
        edges = [semi_top] + [r["x"][1] for r in stack]
        if not stack or any(abs(r["x"][0] - e) > tol for r, e in zip(stack, edges)) or abs(edges[-1] - gate_x) > tol:
            return {"error": "게이트 y 가운데 선의 반도체 위끝에서 gate까지 층이 이어지지 않는다"}
        params = run_meta["parameters"]
        layers = [(float(r["x"][0]), float(r["x"][1]), float(params[r["material"]]["eps_r"]["value"]) * _EPS_0) for r in stack]
        return {
            "conc": float(box["conc"]),
            "r_a": float(box_x[0]),
            "r_b": float(box_x[1]),
            "layers": layers,
            "r_g": gate_x,
            "semi_top": semi_top,
            "gate_y": gate_y,
            "charge_y": (float(box_y[0]), float(box_y[1])),
        }
    except (KeyError, TypeError, ValueError, StopIteration) as exc:
        return {"error": f"입력 없음 또는 형식 오류: {exc!r}"}


def long_gate(length: float, r_g: float, r_s: float) -> str | None:
    """Q1 긴 게이트 판정: 길이 L ≥ 10 × (r_g − r_s)이면 None, 아니면 까닭 문자열(cm). SM1 카드와 premises가 함께 쓴다."""
    distance = r_g - r_s
    if length < 10.0 * distance:
        return f"Q1 긴 게이트: L {length:g} cm < 10 × {distance:g} cm"
    return None


# --- FN 프로그램 과도 해석식(fn_tunneling.md 식 F7) ---


def fn_program_transient(v_g: float, v_0: float, times, a: float, b: float, stack: CylStack) -> np.ndarray:
    """프로그램 전압 v_g에서 시각 times(s)의 ΔV_th(V) 배열. 시간 적분 없이 닫힌 꼴이다(식 F7).

    E0 = (v_g − v_0)/(r_a·S'), E(t) = B/ln(e^{B/E0} + k·B·t), k = 2π·A·K_λ/S', ΔV = (E0 − E(t))·r_a·S'.
    ln(e^{B/E0} + kBt) = B/E0 + log1p(kBt·e^{−B/E0})로 계산해 넘침을 피한다.
    """
    t = np.asarray(times, dtype=float)
    scale = stack.r_a * stack.s_prime
    e0 = (v_g - v_0) / scale
    k = 2.0 * math.pi * a * stack.k_lambda / stack.s_prime
    e_t = b / (b / e0 + np.log1p(k * b * t * np.exp(-b / e0)))
    return (e0 - e_t) * scale


def fn_v0(v_g: float, e_center0: float, stack: CylStack) -> float:
    """(식 F7) t = 0의 V_0 = V_G − E_a(0)·r_a·S'. e_center0는 게이트 중심 r_a의 t = 0 시뮬레이션 전계(V/cm)."""
    return v_g - e_center0 * stack.r_a * stack.s_prime


def fn_stack_from_meta(run_meta: dict) -> CylStack:
    """run.json 구조에서 원통 FN 스택을 만든다. 층은 structure/validate.py의 `_sequence_layer_issues`와 같은 규칙으로 찾는다.

    반도체 영역 바깥면 r_a에 붙어 축 방향 전체를 덮는 SiO2가 터널 산화막(r_a..r_c), r_c에 붙어 charges가 있는 절연체가
    트랩층(r_c..r_n), r_n에 붙은 영역이 바깥 층(r_n..r_g)이다. 0이 아닌 전하 상자는 보지 않는다(conc 0도 받는다).
    """
    st = run_meta["structure"]
    params = run_meta["parameters"]
    regions = st["regions"]
    gate_x = next(c for c in st["contacts"] if c["name"] == st["device"]["gate"])["x"]
    y_lo = min(r["y"][0] for r in regions)
    y_hi = max(r["y"][1] for r in regions)
    tol = 1e-9 * gate_x

    def attached(face: float, pick) -> list[dict]:
        return [
            r for r in regions
            if pick(r) and abs(r["x"][0] - face) <= tol and abs(r["y"][0] - y_lo) <= tol and abs(r["y"][1] - y_hi) <= tol
        ]

    def eps(region: dict) -> float:
        return float(params[region["material"]]["eps_r"]["value"])

    semi = next(r for r in regions if MATERIAL_CLASS.get(r["material"]) == "semiconductor")
    r_a = semi["x"][1]
    tox = attached(r_a, lambda r: r["material"] == "SiO2")[0]
    r_c = tox["x"][1]
    charged = {d["region"] for d in st.get("charges") or []}
    trap = next(
        r for r in attached(r_c, lambda r: MATERIAL_CLASS.get(r["material"]) == "insulator") if r["name"] in charged
    )
    r_n = trap["x"][1]
    outer = attached(r_n, lambda r: True)[0]
    return CylStack(
        r_a=r_a,
        r_c=r_c,
        r_n=r_n,
        r_g=gate_x,
        eps_tunnel=eps(tox),
        eps_trap=eps(trap),
        eps_block=eps(outer),
    )


def premises(inputs: dict, i_crit: tuple[float, float] | None = None) -> list[str]:
    """적용 조건 위반 목록(빈 목록이면 모두 만족). `inputs`는 `trap_inputs`의 정상 결과.

    Q1 긴 게이트: 게이트 길이 L ≥ 10 × (gate x - 반도체 x 위끝). Q2 같은 정전류 V_th: `i_crit` = (전하 실행, 기준 실행)의
    I_crit가 같아야 한다(None이면 판정하지 않는다). Q3 전하가 게이트 아래 스택 안: 상자 y가 게이트 y 구간 안이다.
    """
    out: list[str] = []
    length = inputs["gate_y"][1] - inputs["gate_y"][0]
    cause = long_gate(length, inputs["r_g"], inputs["semi_top"])
    if cause:
        out.append(cause)
    if i_crit is not None and not math.isclose(i_crit[0], i_crit[1], rel_tol=1e-9):
        out.append(f"Q2 같은 정전류: I_crit {i_crit[0]:g} ≠ {i_crit[1]:g}")
    lo, hi = inputs["charge_y"]
    tol = _GEOMETRY_TOL * length
    if lo < inputs["gate_y"][0] - tol or hi > inputs["gate_y"][1] + tol:
        out.append(f"Q3 전하가 게이트 아래: 상자 y [{lo:g}, {hi:g}]가 게이트 y 밖으로 나간다")
    return out
