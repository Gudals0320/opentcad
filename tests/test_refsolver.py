"""1D 참조 솔버 시험. 식 번호는 src/opentcad/refsolver/derivation.md."""

from __future__ import annotations

from decimal import Decimal, getcontext

import numpy as np
import pytest

from opentcad.refsolver import (
    Device1D,
    Parameters,
    RefSolverError,
    edge_spread,
    refine_nodes,
    solve_equilibrium,
    solve_sweep,
)
from opentcad.refsolver.bernoulli import bernoulli, bernoulli_derivative
from opentcad.refsolver.equations import ELECTRONS, HOLES, PSI, assemble, srh_rate

UM = 1e-4  # cm
NM = 1e-7  # cm

# ---------------------------------------------------------------------------
# Bernoulli 함수(식 (13)–(16))
#
# 기준값은 decimal 50자리로 계산한다. 이 플랫폼(Windows)의 np.longdouble은 float64라 기준이 되지 못한다.

getcontext().prec = 50


def _b_exact(x: float) -> Decimal:
    d = Decimal(x)
    if d == 0:
        return Decimal(1)
    return d / (d.exp() - 1)


def _db_exact(x: float) -> Decimal:
    d = Decimal(x)
    if d == 0:
        return Decimal(-1) / 2
    e = d.exp()
    return ((e - 1) - d * e) / (e - 1) ** 2


def _rel(value: float, exact: Decimal) -> float:
    return abs(float((Decimal(float(value)) - exact) / exact))


_BOUNDARY = [
    x
    for b in (1e-2, -1e-2)
    for x in (float(np.nextafter(b, 0.0)), b, float(np.nextafter(b, 2 * b)), 0.5 * b, 1.5 * b)
]
_WIDE = [1e-8, -1e-8, 0.3, -0.3, 1.0, -1.0, 5.0, -5.0, 30.0, -30.0, 100.0, -100.0, 700.0, -700.0]


@pytest.mark.parametrize("x", _BOUNDARY + _WIDE)
def test_bernoulli_matches_exact(x):
    assert _rel(bernoulli(np.array([x]))[0], _b_exact(x)) <= 1e-14


@pytest.mark.parametrize("x", _BOUNDARY + _WIDE)
def test_bernoulli_derivative_matches_exact(x):
    # 정의식 B(x)(1 - B(-x))/x는 |x| = 1e-2 바로 위에서 1 - B(-x) ≈ -x/2의 자리 상쇄로 eps를 약 200배 키운다
    # (잰 값 최대 5e-14). B'는 Jacobian에만 쓰여 해를 바꾸지 않으므로 허용을 1e-13으로 둔다(derivation.md §5).
    assert _rel(bernoulli_derivative(np.array([x]))[0], _db_exact(x)) <= 1e-13


def test_bernoulli_at_zero_and_far_tails():
    assert bernoulli(np.array([0.0]))[0] == 1.0
    assert bernoulli_derivative(np.array([0.0]))[0] == -0.5
    x = np.array([-800.0, 800.0])
    # 넘침·0 나눗셈·무효 연산이 밖으로 새지 않는다(exp(-800)의 underflow는 무해하다)
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        b = bernoulli(x)
        db = bernoulli_derivative(x)
    assert np.all(np.isfinite(b)) and np.all(np.isfinite(db))
    assert b[0] == 800.0 and b[1] == 0.0
    assert db[0] == -1.0 and db[1] == 0.0


def test_bernoulli_identity_b_minus_x():
    # 식 (14): B(-x) = B(x) + x
    x = np.linspace(-20.0, 20.0, 401)
    assert np.allclose(bernoulli(-x), bernoulli(x) + x, rtol=1e-13, atol=1e-13)


# ---------------------------------------------------------------------------
# 해석 Jacobian 대 유한 차분(식 (23)–(29))


def _jacobian_case(tau: float = 1e-5):
    """노드 12개 비균일 급접합과 접촉값이 아닌 임의 상태.

    τ = 1e-5(기본)에서는 SRH 항이 행 크기의 1e-11 수준이라 FD 비교에 보이지 않는다.
    τ = 1e-12이면 SRH Jacobian 항이 행 크기의 1e-4 수준이 되어 dU/dn·dU/dp 오류도 걸린다.
    """
    rng = np.random.default_rng(20261126)
    h = NM * np.array([1.0, 2.0, 4.0, 3.0, 1.5, 1.0, 1.2, 2.5, 4.0, 2.0, 1.0])  # 간격 비 4
    x = np.concatenate([[0.0], np.cumsum(h)])
    doping = np.where(x >= x[6], 1e17, -1e17)
    device = Device1D(x=x, net_doping=doping, params=Parameters(taun=tau, taup=tau))
    vt = device.params.V_t
    psi0, _, _ = device.charge_neutral_equilibrium()
    psi = psi0 + rng.uniform(-0.1, 0.1, x.size)
    psi[3] = psi[2]  # edge 2: v = 0
    psi[9] = psi[8] - 4e-3 * vt  # edge 8: |v| < 1e-2(급수 구간)
    n = 10.0 ** rng.uniform(3.0, 17.0, x.size)
    p = 10.0 ** rng.uniform(3.0, 17.0, x.size)
    return device, psi, n, p


def _residual(device, contacts, u):
    state = u.reshape(-1, 3)
    return assemble(device, state[:, PSI], state[:, ELECTRONS], state[:, HOLES], contacts)[0]


def test_jacobian_case_covers_bernoulli_branches():
    device, psi, _, _ = _jacobian_case()
    v = np.abs(np.diff(psi)) / device.params.V_t
    assert np.any(v == 0.0)
    assert np.any((v > 0.0) & (v < 1e-2))
    assert np.any(v > 5.0)


@pytest.mark.parametrize("tau", [1e-5, 1e-12])
def test_jacobian_matches_finite_difference(tau):
    device, psi, n, p = _jacobian_case(tau)
    vt = device.params.V_t
    contacts = device.contact_states({})
    u = np.column_stack([psi, n, p]).ravel()  # 식 (23): u[3i] = ψ_i, u[3i+1] = n_i, u[3i+2] = p_i
    _, jac = assemble(device, psi, n, p, contacts)
    jac = jac.toarray()

    scale = np.column_stack([np.full_like(psi, vt), n, p]).ravel()  # s_j = (V_t, n, p)
    fd = np.empty_like(jac)
    for j in range(u.size):
        step = 1e-6 * scale[j]
        up, um = u.copy(), u.copy()
        up[j] += step
        um[j] -= step
        fd[:, j] = (_residual(device, contacts, up) - _residual(device, contacts, um)) / (2.0 * step)

    interior = np.arange(3, 3 * (device.n_nodes - 1))  # 접촉 노드(0, N-1)의 행은 뺀다
    err = np.abs(jac[interior] - fd[interior]) * scale
    norm = (np.abs(jac[interior]) * scale).sum(axis=1)
    worst = (err.max(axis=1) / norm).max()
    assert worst <= 1e-6, worst

    if tau < 1e-9:
        # 이 사례에서 SRH Jacobian 항(식 (28))이 행 크기에 견줘 FD 허용(1e-6)보다 충분히 크다
        prm = device.params
        _, du_dn, du_dp = srh_rate(n, p, prm)
        nodes = np.arange(1, device.n_nodes - 1)
        srh = prm.q * device.node_volume[nodes] * np.maximum(np.abs(du_dn[nodes]) * n[nodes], np.abs(du_dp[nodes]) * p[nodes])
        rows = 3 * nodes + HOLES
        assert (srh / (np.abs(jac[rows]) * scale).sum(axis=1)).max() >= 1e-5


@pytest.mark.parametrize(
    ("n", "p"),
    [
        (1e3, 1e3),  # n p < n_i^2
        (1e17, 1e2),  # n p < n_i^2, n ≫ p
        (1e5, 1e12),  # n p < n_i^2, p ≫ n
        (1e10, 1e10),  # n p = n_i^2
        (1e17, 1e17),  # n p > n_i^2
        (1e15, 1e16),  # n p > n_i^2
        (1e17, 1e6),  # n p > n_i^2, n ≫ p
    ],
)
def test_srh_derivatives_match_central_difference(n, p):
    # 식 (28)을 식 (6)의 중앙 차분과 직접 비교한다(τ_n ≠ τ_p로 두 수명의 자리를 가른다).
    # 차분의 기준 U는 simple_physics.py:257 식을 decimal 50자리로 계산한다. n p ≪ n_i^2(공핍 영역)에서는
    # n p의 변화가 n_i^2 옆에서 double 반올림 아래로 사라져 double 차분이 분자 도함수를 잃는다.
    prm = Parameters(taun=3e-7, taup=2e-6)

    def u_exact(nn: Decimal, pp: Decimal) -> Decimal:
        ni, n1, p1 = Decimal(prm.n_i), Decimal(prm.n1), Decimal(prm.p1)
        return (nn * pp - ni**2) / (Decimal(prm.taup) * (nn + n1) + Decimal(prm.taun) * (pp + p1))

    u, du_dn, du_dp = srh_rate(np.array([n]), np.array([p]), prm)
    dn, dp = Decimal(n), Decimal(p)
    hn, hp = dn * Decimal("1e-6"), dp * Decimal("1e-6")
    fd_n = (u_exact(dn + hn, dp) - u_exact(dn - hn, dp)) / (2 * hn)
    fd_p = (u_exact(dn, dp + hp) - u_exact(dn, dp - hp)) / (2 * hp)
    assert u[0] == pytest.approx(float(u_exact(dn, dp)), rel=1e-14, abs=0.0)
    assert du_dn[0] == pytest.approx(float(fd_n), rel=1e-6)
    assert du_dp[0] == pytest.approx(float(fd_p), rel=1e-6)


def test_unknowns_are_interleaved_per_node():
    device, psi, n, p = _jacobian_case()
    prm = device.params
    _, jac = assemble(device, psi, n, p, device.contact_states({}))
    i = 4
    # Poisson 행 3i의 dF/dn_i = q V_i(식 (25)), 접촉 행은 단위행(식 (29))
    assert jac[3 * i + PSI, 3 * i + ELECTRONS] == pytest.approx(prm.q * device.node_volume[i], rel=1e-15)
    assert jac[3 * i + PSI, 3 * i + HOLES] == pytest.approx(-prm.q * device.node_volume[i], rel=1e-15)
    last = device.n_nodes - 1
    for row in (0, 1, 2, 3 * last, 3 * last + 1, 3 * last + 2):
        line = jac.getrow(row).toarray().ravel()
        assert line[row] == 1.0
        assert np.count_nonzero(line) == 1


# ---------------------------------------------------------------------------
# 파라미터와 접촉(식 (1)–(2), (19)–(22))


def test_parameters_default_to_simple_physics_and_vt_follows_temperature():
    prm = Parameters()
    # testing.md §0.1 = simple_physics.py 34-44, 122-141줄
    assert (prm.q, prm.k, prm.eps_0, prm.eps_r, prm.n_i) == (1.6e-19, 1.3806503e-23, 8.85e-14, 11.1, 1.0e10)
    assert (prm.mu_n, prm.mu_p, prm.taun, prm.taup, prm.n1, prm.p1) == (400.0, 200.0, 1e-5, 1e-5, 1e10, 1e10)
    assert prm.V_t == prm.k * 300.0 / prm.q
    assert Parameters(T=350.0).V_t == prm.k * 350.0 / prm.q


@pytest.mark.parametrize("doping", [1e17, -1e17, 0.0])
def test_contact_state_matches_simple_physics_ifelse(doping):
    prm = Parameters()
    device = Device1D(x=np.array([0.0, 1.0, 2.0]) * NM, net_doping=np.full(3, doping))
    state = device.contact_state(0, 0.3)
    # simple_physics.py 31-32줄(celec, chole), 211-213줄(전위), 337-344줄(운반자)
    root = (doping**2 + 4 * prm.n_i**2) ** 0.5
    celec = 1e-10 + 0.5 * abs(doping + root)
    chole = 1e-10 + 0.5 * abs(-doping + root)
    if doping > 0:
        expected = (0.3 + prm.V_t * np.log(celec / prm.n_i), celec, prm.n_i**2 / celec)
    elif doping < 0:
        expected = (0.3 - prm.V_t * np.log(chole / prm.n_i), prm.n_i**2 / chole, chole)
    else:
        expected = (0.3 - prm.V_t * np.log(chole / prm.n_i), prm.n_i**2 / chole, prm.n_i**2 / celec)
    assert (state.psi, state.n, state.p) == pytest.approx(expected, rel=1e-15, abs=1e-15)
    # 식 (22): 접촉 전위 = V + V_t asinh(N / (2 n_i)) (1e-10 항을 무시하면)
    assert state.psi == pytest.approx(0.3 + prm.V_t * np.arcsinh(doping / (2 * prm.n_i)), rel=1e-12, abs=1e-12)


# ---------------------------------------------------------------------------
# 열평형과 스윕(식 (30)–(38))


def _diode() -> Device1D:
    """기준 소자(testing.md 1단계)와 같은 도핑·τ. 노드는 DEVSIM 없이: 양쪽 10 nm 등간격 + 접합 ±10 nm에 1 nm."""
    x = np.unique(
        np.concatenate(
            [
                np.linspace(0.0, 0.49 * UM, 50),
                np.linspace(0.49 * UM, 0.51 * UM, 21),
                np.linspace(0.51 * UM, 1.0 * UM, 50),
            ]
        )
    )
    doping = np.where(x >= 0.5 * UM, 1e17, -1e17)  # 반열린 구간: 접합 노드는 donor
    return Device1D(x=x, net_doping=doping, params=Parameters(taun=1e-7, taup=1e-7))


@pytest.fixture(scope="module")
def diode():
    device = _diode()
    return device, solve_equilibrium(device)


def test_equilibrium_has_no_current_and_contact_potential(diode):
    device, eq = diode
    prm = device.params
    assert eq.converged and eq.bias == {"anode": 0.0, "cathode": 0.0}
    assert abs(eq.currents.anode[2]) <= 1e-20
    assert eq.currents.cathode[2] == -eq.currents.anode[2]
    # S1-2 식: ψ(끝) - ψ(0) = V_t ln(celec(N_끝) chole(N_0) / n_i^2)
    root = (1e34 + 4 * prm.n_i**2) ** 0.5
    celec = 1e-10 + 0.5 * abs(1e17 + root)
    chole = 1e-10 + 0.5 * abs(1e17 + root)
    built_in = prm.V_t * np.log(celec * chole / prm.n_i**2)
    assert abs(eq.psi[-1] - eq.psi[0] - built_in) <= 1e-9
    # 열평형이면 모든 노드에서 n p = n_i^2(준페르미 준위가 평평)
    assert np.max(np.abs(np.log(eq.n * eq.p / prm.n_i**2))) <= 1e-9


def test_forward_sweep_converges_monotone_and_edges_agree(diode):
    device, eq = diode
    prm = device.params
    biases = [round(0.05 * k, 12) for k in range(17)]
    sweep = solve_sweep(device, "anode", biases, eq)
    assert [s.bias["anode"] for s in sweep] == biases
    assert all(s.converged and s.bias["cathode"] == 0.0 for s in sweep)
    current = np.array([s.currents.anode[2] for s in sweep])
    assert np.all(np.diff(current) > 0)
    assert all(s.currents.cathode[2] == -s.currents.anode[2] for s in sweep)
    for s in sweep:
        # edge 전류의 항 크기(식 (11), (12)의 두 항)에 대한 반올림 수준
        v = np.diff(-s.psi) / prm.V_t
        h = device.edge_length
        cn = prm.q * prm.mu_n * prm.V_t / h
        cp = prm.q * prm.mu_p * prm.V_t / h
        terms = np.concatenate(
            [
                cn * s.n[1:] * bernoulli(-v),
                cn * s.n[:-1] * bernoulli(v),
                cp * s.p[:-1] * bernoulli(-v),
                cp * s.p[1:] * bernoulli(v),
            ]
        )
        assert edge_spread(device, s.psi, s.n, s.p) <= 100 * np.finfo(float).eps * terms.max()


def test_sweep_raises_after_step_halving_fails(diode):
    device, eq = diode
    with pytest.raises(RefSolverError, match="풀지 못했다"):
        solve_sweep(device, "anode", [0.05], eq, max_iterations=1)


def test_sweep_rejects_unknown_contact(diode):
    device, eq = diode
    with pytest.raises(ValueError, match="모르는 전극"):
        solve_sweep(device, "gate", [0.1], eq)


# ---------------------------------------------------------------------------
# 메쉬 세분


def test_refine_nodes_twice_keeps_original_nodes():
    rng = np.random.default_rng(7)
    x = np.concatenate([[0.0], np.cumsum(rng.uniform(0.5, 10.0, 256))]) * NM
    assert x.size == 257
    fine = refine_nodes(x, 2)
    assert fine.size == 1025
    assert np.array_equal(fine[::4], x)
    assert np.allclose(fine[2::4], 0.5 * (x[:-1] + x[1:]), rtol=1e-15, atol=0.0)
    assert np.all(np.diff(fine) > 0)
