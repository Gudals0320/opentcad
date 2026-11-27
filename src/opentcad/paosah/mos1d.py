"""장채널 1D MOS의 Pao-Sah 이중 적분(독립 기준점).

numpy·scipy·math만 쓰고 devsim과 다른 opentcad 모듈을 import하지 않는다. 식 번호 (식 N)은
같은 폴더 `derivation.md`의 번호다. 단위는 cm·s·V·K, 전류는 I_d L/W(A)로 돌려준다.
"""

import dataclasses
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


@dataclasses.dataclass(frozen=True)
class MosInputs:
    """Pao-Sah 계산의 입력. 길이 cm, 온도 K, 이동도 cm²/(V·s), 전압 V."""

    n_a: float
    t_ox: float
    temperature: float
    mu: float
    v_d: float
    q: float
    k: float
    eps_0: float
    eps_si_r: float
    eps_ox_r: float
    n_i: float


# testing-basis "SS_ref 재현"의 고정 입력(testing §0.1 상수, N_A = 1e17, t_ox = 10 nm).
BASIS = MosInputs(1e17, 1e-6, 300.0, 400.0, 0.05, 1.6e-19, 1.3806503e-23, 8.85e-14, 11.1, 3.9, 1e10)


@dataclasses.dataclass(frozen=True)
class _Setup:
    """입력에서 한 번만 계산하는 양(식 1)."""

    q: float
    vt: float
    eps_si: float
    c_ox: float
    p0: float
    n0: float
    phi_f: float
    e_pref: float


def _setup(p: MosInputs) -> _Setup:
    vt = p.k * p.temperature / p.q
    eps_si = p.eps_si_r * p.eps_0
    p0 = p.n_a / 2.0 + math.sqrt(p.n_a**2 / 4.0 + p.n_i**2)  # (식 1)
    return _Setup(
        q=p.q,
        vt=vt,
        eps_si=eps_si,
        c_ox=p.eps_ox_r * p.eps_0 / p.t_ox,
        p0=p0,
        n0=p.n_i**2 / p0,  # (식 1)
        phi_f=vt * math.log(p0 / p.n_i),  # (식 1), ψ_b = −φ_F
        e_pref=math.sqrt(2.0 * p.q * vt / eps_si),  # (식 3)의 앞인자
    )


def _g_exact(u: float) -> float:
    """g(u) = e^{-u} + u − 1 (식 3). u가 작으면 세 항이 상쇄해 유효숫자를 잃는다(식 7)."""
    return math.exp(-u) + u - 1.0


def _g_series(u: float) -> float:
    """g(u)의 작은 u 급수 u²(1/2 − u/6 + u²/24) (식 7)."""
    return u * u * (0.5 - u / 6.0 + u * u / 24.0)


def _g(u: float) -> float:
    return _g_series(u) if abs(u) < 1e-3 else _g_exact(u)


def _field(u: float, v: float, s: _Setup) -> float:
    """표면 전계의 크기 E(u, v), V/cm (식 3). n0 항도 expm1로 계산한다."""
    inner = s.p0 * _g(u) + s.n0 * (math.exp(-v) * math.expm1(u) - u)
    return s.e_pref * math.sqrt(inner)


def surface_field(u: float, v: float, p: MosInputs) -> float:
    """표면 전계의 크기 E(u, v), V/cm (식 3). u = (ψ − ψ_b)/V_t, v = V/V_t (식 2)."""
    return _field(u, v, _setup(p))


def _surface_u(vg: float, v: float, s: _Setup) -> float:
    """게이트 식 (식 4)를 u_s에 대해 푼다. ψ_s = ψ_b + u V_t."""

    def residual(u: float) -> float:
        return -s.phi_f + u * s.vt + s.eps_si * _field(u, v, s) / s.c_ox - vg

    return brentq(residual, 1e-9, 60.0, xtol=1e-14, rtol=4 * np.finfo(float).eps)


def _q_inv(vg: float, volt: float, s: _Setup, rtol: float) -> float:
    """반전 전하 Q_i(V_g, V), C/cm² (식 5)."""
    v = volt / s.vt  # (식 2)
    u_s = _surface_u(vg, v, s)
    integral, _ = quad(
        lambda u: math.expm1(u) / _field(u, v, s), 0.0, u_s, epsabs=0.0, epsrel=rtol * 0.1, limit=200
    )
    return s.q * s.vt * s.n0 * math.exp(-v) * integral


def drain_current(vg: np.ndarray, p: MosInputs, *, rtol: float = 1e-11) -> np.ndarray:
    """게이트 전압마다 I_d L/W (A)를 구한다: μ ∫_0^{V_d} Q_i dV (식 6)."""
    s = _setup(p)
    out = np.empty(len(vg))
    for i, v_g in enumerate(vg):
        integral, _ = quad(
            lambda volt: _q_inv(v_g, volt, s, rtol), 0.0, p.v_d, epsabs=0.0, epsrel=rtol, limit=200
        )
        out[i] = p.mu * integral
    return out


def basis_grid() -> np.ndarray:
    """기준 스윕 V_g: 0 → 2.5 V, 10 mV 간격, 0.6–0.9 V는 5 mV (281점)."""
    mv = list(range(0, 600, 10)) + list(range(600, 900, 5)) + list(range(900, 2501, 10))
    return np.array(mv, dtype=float) / 1000.0


def fit(vg: np.ndarray, idlw: np.ndarray, p: MosInputs) -> dict:
    """스윕에서 V_th·SS·μ_ext/μ를 뽑는다(식 8, testing §0.8과 같은 방식)."""
    log_id = np.log10(idlw)
    # V_th: I_d L/W = 1e-7 A가 되는 V_g, log10 I_d 선형 보간
    above = np.flatnonzero(idlw >= 1e-7)
    if len(above) == 0 or above[0] == 0:
        raise ValueError("I_d L/W = 1e-7 A 교차가 스윕 안에 없다")
    j = int(above[0])
    frac = (-7.0 - log_id[j - 1]) / (log_id[j] - log_id[j - 1])
    vth = float(vg[j - 1] + frac * (vg[j] - vg[j - 1]))
    # SS: I_d L/W ∈ [1e-10, 1e-8] A인 점들로 V_g = a + SS log10 I_d 최소제곱
    sel = (idlw >= 1e-10) & (idlw <= 1e-8)
    ss = float(np.polyfit(log_id[sel], vg[sel], 1)[0]) * 1000.0
    # μ_ext/μ: V_th + 1 V에 가장 가까운 격자 점의 중앙 차분 g_m / (C_ox V_d μ)
    k = int(np.argmin(np.abs(vg - (vth + 1.0))))
    gm = (idlw[k + 1] - idlw[k - 1]) / (vg[k + 1] - vg[k - 1])
    c_ox = p.eps_ox_r * p.eps_0 / p.t_ox
    return {
        "vth": vth,
        "ss": ss,
        "ss_points": int(sel.sum()),
        "mu_ratio": float(gm / (c_ox * p.v_d * p.mu)),
        "vg_mu": float(vg[k]),
    }


def textbook_ss(p: MosInputs) -> float:
    """교과서 SS = ln10 V_t (1 + C_dep/C_ox), mV/dec (식 9). C_dep는 최대 공핍폭 기준."""
    s = _setup(p)
    w_dmax = math.sqrt(2.0 * s.eps_si * 2.0 * s.phi_f / (p.q * p.n_a))  # (식 9)
    c_dep = s.eps_si / w_dmax
    return math.log(10.0) * s.vt * (1.0 + c_dep / s.c_ox) * 1000.0


def reproduce() -> dict:
    """S3-7: BASIS 입력과 기준 스윕으로 SS_ref·V_th·μ_ext/μ를 다시 계산한다."""
    vg = basis_grid()
    idlw = drain_current(vg, BASIS)
    out = fit(vg, idlw, BASIS)
    out["ss_textbook"] = textbook_ss(BASIS)
    out["id_vg0"] = float(idlw[0])
    return out
