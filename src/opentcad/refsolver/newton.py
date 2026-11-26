"""결합 Newton: ψ, n, p를 한 선형계로 함께 갱신한다.

식은 DEVSIM 2.12.0 python_packages/simple_physics.py·simple_dd.py(Apache-2.0)와 같게 독립 구현했다.
코드는 가져오지 않았다. 노트: src/opentcad/refsolver/derivation.md §9, 식 (30)–(33).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.sparse.linalg as spla

from .device import ContactState, Device1D
from .equations import ELECTRONS, HOLES, NVAR, PSI, assemble

# n·p 갱신이 0 이하로 가면 이전 값에 곱하는 수(식 (32))
POSITIVE_FALLBACK = 1.0e-3


@dataclass(frozen=True, eq=False)
class NewtonResult:
    psi: np.ndarray
    n: np.ndarray
    p: np.ndarray
    iterations: int  # 푼 선형계 수
    converged: bool
    update_norms: list[float] = field(default_factory=list)  # 반복마다 감쇠 전 갱신 크기(식 (33))


def newton(
    device: Device1D,
    state0: tuple[np.ndarray, np.ndarray, np.ndarray],
    contacts: dict[int, ContactState],
    *,
    max_iterations: int = 50,
    tol: float = 1e-10,
) -> NewtonResult:
    """state0 = (ψ, n, p)에서 시작해 F(u) = 0을 푼다.

    반복마다 J δ = -F(식 (30))를 CSC 직접 해법으로 풀고, 감쇠 전 갱신 크기
    max(|δψ|/V_t, |δn|/n, |δp|/p)(식 (33))가 tol 아래면 그 갱신을 적용하고 멈춘다.
    선형계가 유한한 해를 내지 못하면(특이 행렬) 그 반복에서 수렴 실패로 끝낸다.
    """
    vt = device.params.V_t
    psi, n, p = (np.array(a, dtype=float) for a in state0)
    norms: list[float] = []
    for iteration in range(1, max_iterations + 1):
        F, jac = assemble(device, psi, n, p, contacts)
        delta = spla.spsolve(jac.tocsc(), -F)
        if not np.all(np.isfinite(delta)):
            return NewtonResult(psi, n, p, iteration, False, norms)
        delta = delta.reshape(-1, NVAR)
        d_psi, d_n, d_p = delta[:, PSI], delta[:, ELECTRONS], delta[:, HOLES]
        norm = float(max(np.max(np.abs(d_psi)) / vt, np.max(np.abs(d_n) / n), np.max(np.abs(d_p) / p)))
        norms.append(norm)
        psi = psi + _log_damp(d_psi, vt)
        n = _positive_update(n, d_n)
        p = _positive_update(p, d_p)
        if norm < tol:
            return NewtonResult(psi, n, p, iteration, True, norms)
    return NewtonResult(psi, n, p, max_iterations, False, norms)


def _log_damp(d_psi: np.ndarray, vt: float) -> np.ndarray:
    """|δψ| > V_t이면 δψ ← sign(δψ) V_t ln(1 + |δψ|/V_t). 식 (31).

    DEVSIM의 log_damp는 문턱을 0.0259 V로 고정해 쓰지만, 감쇠는 반복 경로만 바꾸고 수렴한 해는 바꾸지 않는다(§9).
    """
    big = np.abs(d_psi) > vt
    damped = d_psi.copy()
    damped[big] = np.sign(d_psi[big]) * vt * np.log1p(np.abs(d_psi[big]) / vt)
    return damped


def _positive_update(c: np.ndarray, d_c: np.ndarray) -> np.ndarray:
    """c + δc가 0 이하인 노드는 1e-3 c로 둔다. 식 (32)."""
    updated = c + d_c
    return np.where(updated > 0.0, updated, POSITIVE_FALLBACK * c)
