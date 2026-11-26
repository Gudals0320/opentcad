"""이산화한 정상상태 드리프트-확산 식: 잔차 F(u)와 해석 Jacobian dF/du.

식은 DEVSIM 2.12.0 python_packages/simple_physics.py·simple_dd.py(Apache-2.0)와 같게 독립 구현했다.
코드는 가져오지 않았다. 노트: src/opentcad/refsolver/derivation.md §4–§8, 식 (8)–(29).

미지수와 식(행)은 노드별로 끼워 놓는다(식 (23)): u[3i] = ψ_i, u[3i+1] = n_i, u[3i+2] = p_i이고,
행 3i는 노드 i의 Poisson, 3i+1은 전자 연속, 3i+2는 정공 연속이다.
edge k는 노드 k(n0)에서 노드 k+1(n1)로 가는 선분이고, edge 플럭스는 +x 방향을 양으로 센다.
노드 i의 잔차는 "box에서 나가는 플럭스 합 + 노드 항 × V_i"이다. DEVSIM 조립 규약과 같게
edge 플럭스는 n0 행에 +, n1 행에 -로 더한다(식 (9)).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

from .bernoulli import bernoulli, bernoulli_derivative
from .device import ContactState, Device1D
from .params import Parameters

# 노드 안의 미지수·식 순서(식 (23))
PSI, ELECTRONS, HOLES = 0, 1, 2
NVAR = 3


@dataclass(frozen=True)
class EdgeFlux:
    """edge별 플럭스 f_k와 두 끝 노드 변수에 대한 도함수."""

    value: np.ndarray
    d_psi0: np.ndarray  # df_k/dψ_k
    d_psi1: np.ndarray  # df_k/dψ_{k+1}
    d_c0: np.ndarray | None = None  # df_k/dc_k (c는 n 또는 p)
    d_c1: np.ndarray | None = None  # df_k/dc_{k+1}


def displacement_flux(psi: np.ndarray, h: np.ndarray, prm: Parameters) -> EdgeFlux:
    """edge 전속 D_k = ε (ψ_k - ψ_{k+1}) / h_k, C/cm^2. 식 (8), 도함수 식 (24)."""
    g = prm.eps / h
    return EdgeFlux(value=g * (psi[:-1] - psi[1:]), d_psi0=g, d_psi1=-g)


def edge_potential_drop(psi: np.ndarray, prm: Parameters) -> np.ndarray:
    """v_k = (ψ_k - ψ_{k+1}) / V_t (무차원). 식 (10)."""
    return (psi[:-1] - psi[1:]) / prm.V_t


def electron_current(psi: np.ndarray, n: np.ndarray, h: np.ndarray, prm: Parameters) -> EdgeFlux:
    """Scharfetter–Gummel 전자 전류, A/cm^2. 식 (11), 도함수 식 (26).

    J_n,k = (q μ_n V_t / h_k) [n_{k+1} B(-v_k) - n_k B(v_k)].
    simple_dd.py의 q μ_n V_t / h (n1 B(v) + n1 v - n0 B(v))와 같은 식이다(식 (14)).
    """
    c = prm.q * prm.mu_n * prm.V_t / h
    v = edge_potential_drop(psi, prm)
    b_pos, b_neg = bernoulli(v), bernoulli(-v)
    db = bernoulli_derivative(v)
    n0, n1 = n[:-1], n[1:]
    # d B(-v)/dv = B'(v) + 1(식 (14)를 미분), dv/dψ_k = 1/V_t, dv/dψ_{k+1} = -1/V_t
    dj_dv = c * (n1 * (db + 1.0) - n0 * db)
    return EdgeFlux(
        value=c * (n1 * b_neg - n0 * b_pos),
        d_psi0=dj_dv / prm.V_t,
        d_psi1=-dj_dv / prm.V_t,
        d_c0=-c * b_pos,
        d_c1=c * b_neg,
    )


def hole_current(psi: np.ndarray, p: np.ndarray, h: np.ndarray, prm: Parameters) -> EdgeFlux:
    """Scharfetter–Gummel 정공 전류, A/cm^2. 식 (12), 도함수 식 (27).

    J_p,k = (q μ_p V_t / h_k) [p_k B(-v_k) - p_{k+1} B(v_k)].
    simple_dd.py의 -q μ_p V_t / h (p1 B(v) - p0 B(v) - p0 v)와 같은 식이다(식 (14)).
    """
    c = prm.q * prm.mu_p * prm.V_t / h
    v = edge_potential_drop(psi, prm)
    b_pos, b_neg = bernoulli(v), bernoulli(-v)
    db = bernoulli_derivative(v)
    p0, p1 = p[:-1], p[1:]
    dj_dv = c * (p0 * (db + 1.0) - p1 * db)
    return EdgeFlux(
        value=c * (p0 * b_neg - p1 * b_pos),
        d_psi0=dj_dv / prm.V_t,
        d_psi1=-dj_dv / prm.V_t,
        d_c0=c * b_neg,
        d_c1=-c * b_pos,
    )


def srh_rate(n: np.ndarray, p: np.ndarray, prm: Parameters) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """SRH 순재결합률 U와 dU/dn, dU/dp, cm^-3 s^-1. 식 (6), 도함수 식 (28).

    U = (n p - n_i^2) / (τ_p (n + n1) + τ_n (p + p1)).
    """
    excess = n * p - prm.n_i**2
    denom = prm.taup * (n + prm.n1) + prm.taun * (p + prm.p1)
    du_dn = (p * denom - excess * prm.taup) / denom**2
    du_dp = (n * denom - excess * prm.taun) / denom**2
    return excess / denom, du_dn, du_dp


class _Triplets:
    """희소 행렬을 (행, 열, 값) 세 쌍으로 모은다. 같은 자리 값은 더해진다."""

    def __init__(self) -> None:
        self.rows: list[np.ndarray] = []
        self.cols: list[np.ndarray] = []
        self.vals: list[np.ndarray] = []

    def add(self, rows: np.ndarray, cols: np.ndarray, vals: np.ndarray) -> None:
        rows, cols, vals = np.broadcast_arrays(rows, cols, vals)
        self.rows.append(rows.ravel())
        self.cols.append(cols.ravel())
        self.vals.append(vals.ravel())


def _add_edge_flux(F: np.ndarray, jac: _Triplets, equation: int, flux: EdgeFlux, carrier: int | None) -> None:
    """edge 플럭스를 두 끝 노드 행에 더한다: n0 행에 +f_k, n1 행에 -f_k(식 (9), (17), (18))."""
    node0 = np.arange(F.shape[0] - 1)
    node1 = node0 + 1
    F[node0, equation] += flux.value
    F[node1, equation] -= flux.value
    for sign, node in ((+1.0, node0), (-1.0, node1)):
        row = NVAR * node + equation
        jac.add(row, NVAR * node0 + PSI, sign * flux.d_psi0)
        jac.add(row, NVAR * node1 + PSI, sign * flux.d_psi1)
        if carrier is not None:
            jac.add(row, NVAR * node0 + carrier, sign * flux.d_c0)
            jac.add(row, NVAR * node1 + carrier, sign * flux.d_c1)


def assemble(
    device: Device1D,
    psi: np.ndarray,
    n: np.ndarray,
    p: np.ndarray,
    contacts: dict[int, ContactState],
) -> tuple[np.ndarray, sp.csr_matrix]:
    """잔차 F(u)(길이 3N, 식 (23) 순서)와 Jacobian dF/du(CSR)를 만든다. 식 (9), (17), (18), (24)–(29).

    접촉 노드의 세 행은 bulk 식 대신 Dirichlet 식 ψ - ψ_c, n - n_c, p - p_c다(DEVSIM contact_equation과 같다).
    """
    prm = device.params
    N = device.n_nodes
    h = device.edge_length
    volume = device.node_volume
    idx = NVAR * np.arange(N)
    F = np.zeros((N, NVAR))
    jac = _Triplets()

    # Poisson: Σ_out D - q ((N - n) + p) V_i = 0   (식 (9))
    _add_edge_flux(F, jac, PSI, displacement_flux(psi, h, prm), None)
    F[:, PSI] -= prm.q * ((device.net_doping - n) + p) * volume
    jac.add(idx + PSI, idx + ELECTRONS, prm.q * volume)  # 식 (25)
    jac.add(idx + PSI, idx + HOLES, -prm.q * volume)

    u, du_dn, du_dp = srh_rate(n, p, prm)

    # 전자 연속: Σ_out J_n - q U V_i = 0   (식 (17))
    _add_edge_flux(F, jac, ELECTRONS, electron_current(psi, n, h, prm), ELECTRONS)
    F[:, ELECTRONS] -= prm.q * u * volume
    jac.add(idx + ELECTRONS, idx + ELECTRONS, -prm.q * du_dn * volume)
    jac.add(idx + ELECTRONS, idx + HOLES, -prm.q * du_dp * volume)

    # 정공 연속: Σ_out J_p + q U V_i = 0   (식 (18))
    _add_edge_flux(F, jac, HOLES, hole_current(psi, p, h, prm), HOLES)
    F[:, HOLES] += prm.q * u * volume
    jac.add(idx + HOLES, idx + ELECTRONS, prm.q * du_dn * volume)
    jac.add(idx + HOLES, idx + HOLES, prm.q * du_dp * volume)

    # 접촉: 그 행의 bulk 항을 걸러 내고 단위 항을 붙인다   (식 (29))
    contact_rows = []
    for i, state in contacts.items():
        F[i] = (psi[i] - state.psi, n[i] - state.n, p[i] - state.p)
        contact_rows.extend(NVAR * i + np.arange(NVAR))
    contact_rows = np.asarray(contact_rows, dtype=int)
    rows = np.concatenate(jac.rows)
    cols = np.concatenate(jac.cols)
    vals = np.concatenate(jac.vals)
    keep = ~np.isin(rows, contact_rows)
    rows = np.concatenate([rows[keep], contact_rows])
    cols = np.concatenate([cols[keep], contact_rows])
    vals = np.concatenate([vals[keep], np.ones(contact_rows.size)])
    size = NVAR * N
    jacobian = sp.coo_matrix((vals, (rows, cols)), shape=(size, size)).tocsr()
    return F.ravel(), jacobian
