"""DEVSIM 1D: simple_physics pn 다이오드, solve(info=True) 수렴 기록, 수렴 실패 동작.

필요한 곳: BRIEF '무엇 > 하나의 흐름 > 실행'(바이어스를 조금씩 올리고 실패하면 스텝을 줄여 재시도,
바이어스 점마다 반복 횟수와 잔차 기록), 1단계(DEVSIM 1D 다이오드), PLAN 0단계 라이브러리 검증.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

import _cases as C

EQUATIONS = {C.PE, C.ECE, C.HCE}
FORWARD = [round(0.05 * k, 2) for k in range(1, 11)]  # 0.05 … 0.5 V
V_T = 1.3806503e-23 * 300.0 / 1.6e-19


def _equilibrium(ds):
    dev = C.diode_1d(ds)
    info_p, info_dd = C.equilibrium(ds, dev)
    return dev, info_p, info_dd


def _forward(ds, dev):
    rows = []
    for v in FORWARD:
        C.set_bias(ds, dev, "anode", v)
        info = C.solve_dc(ds, C.DD_TOL)
        rows.append({"v": v, "info": info, "anode": sum(C.contact_currents(ds, dev, "anode")),
                     "cathode": sum(C.contact_currents(ds, dev, "cathode"))})
    return rows


def test_global_info_parameter(ds):
    """get_parameter(name="info")가 버전·선형 솔버·수학 라이브러리를 알려 준다(결과 파일에 남길 실행 환경).

    필요한 곳: 공통 결과 형식의 devsim 버전 기록(PLAN 1단계 결과 형식 첫판).
    """
    info = ds.get_parameter(name="info")
    assert info["version"] == "2.12.0"
    for key in ("direct_solver", "math_libraries", "extended_precision"):
        assert key in info
    print("devsim info:", info)


def test_output_goes_through_python_stdout(ds):
    """DEVSIM의 진행 출력(Iteration: ...)은 파이썬 sys.stdout으로 나와 contextlib.redirect_stdout으로 받을 수 있다.

    필요한 곳: 실행 레이어가 엔진 출력을 화면 대신 실행 폴더의 로그 파일로 돌리는 일.
    """
    import contextlib
    import io

    dev = C.diode_1d(ds)
    C.setup_potential(ds, dev)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        C.solve_dc(ds, C.POTENTIAL_TOL)
    text = buf.getvalue()
    assert "Iteration: 0" in text and '"PotentialEquation"' in text


def test_solve_info_format_potential_only(ds):
    """전위만 푸는 첫 solve에서 info=True가 돌려주는 dict의 모양을 고정한다.

    {converged, number_of_equations, iterations: [{iteration, devices: [{name, absolute_error,
    relative_error, regions: [{name, absolute_error, relative_error, equations: [{name,
    absolute_error, relative_error, absolute_error_node, relative_error_node}]}]}]}]}
    필요한 곳: 실행 레이어의 점별 반복·잔차 기록(BRIEF 무엇>실행).
    """
    dev = C.diode_1d(ds)
    C.setup_potential(ds, dev)
    info = C.solve_dc(ds, C.POTENTIAL_TOL)
    n_nodes = len(C.node_array(ds, dev.device, "si", "x"))

    assert set(info) == {"converged", "iterations", "number_of_equations"}
    assert info["converged"] is True
    assert info["number_of_equations"] == n_nodes  # 노드마다 PotentialEquation 하나
    its = info["iterations"]
    assert [it["iteration"] for it in its] == list(range(len(its)))
    dev_info = its[-1]["devices"][0]
    assert dev_info["name"] == dev.device
    region = dev_info["regions"][0]
    assert region["name"] == "si"
    eq = region["equations"][0]
    assert set(eq) == {"name", "absolute_error", "relative_error", "absolute_error_node", "relative_error_node"}
    assert eq["name"] == C.PE
    assert 0 <= eq["absolute_error_node"] < n_nodes
    assert region["relative_error"] < C.POTENTIAL_TOL["relative_error"]
    assert region["absolute_error"] < C.POTENTIAL_TOL["absolute_error"]


def test_solve_info_per_bias_point(ds):
    """순방향 램프의 바이어스 점마다 반복 수와 방정식별 절대·상대 오차를 얻는다.

    DEVSIM의 오차는 Newton 갱신량 노름이다(solve 도움말: "Required update norm"). 잔차 노름이 아니다.
    영역·소자 단계의 값은 방정식 값의 합이다.
    필요한 곳: 실행 레이어의 점별 기록(BRIEF 무엇>실행), 1단계.
    """
    dev, _, info_dd = _equilibrium(ds)
    assert info_dd["number_of_equations"] == 3 * len(C.node_array(ds, dev.device, "si", "x"))
    rows = _forward(ds, dev)
    counts = []
    for row in rows:
        info = row["info"]
        assert info["converged"] is True, row["v"]
        n_it = len(info["iterations"])
        counts.append(n_it)
        assert 1 <= n_it <= C.DD_TOL["maximum_iterations"]
        errs = C.final_errors(info)
        assert {eq for (_, eq) in errs} == EQUATIONS
        for (_, eq), (_, r) in errs.items():
            assert r < C.DD_TOL["relative_error"], (row["v"], eq, r)
        last = info["iterations"][-1]["devices"][0]
        eq_sum_abs = sum(a for a, _ in errs.values())
        eq_sum_rel = sum(r for _, r in errs.values())
        assert last["absolute_error"] == pytest.approx(eq_sum_abs, rel=1e-12)
        assert last["relative_error"] == pytest.approx(eq_sum_rel, rel=1e-12)
    print("Newton iterations per forward point:", dict(zip(FORWARD, counts, strict=True)))


def test_forward_iv_is_physical(ds):
    """열평형 전류가 잡음 바닥 수준이고, 순방향 전류가 단조 증가하며, 두 전극 전류 합이 0에 가깝다.

    부호: get_contact_current는 전극에서 소자 안으로 흘러드는 전류를 +로 준다(순방향 양극 전류 > 0).
    1D 단위는 A/cm^2. 이 소자(1e17, 1 nm 격자)의 전류 잡음 바닥은 약 1e-10~4e-10 A/cm^2다.
    필요한 곳: 검증 카드(열평형 전류 ≈ 0, 단자 전류 합 = 0), 1단계 1% 비교의 잡음 바닥.
    """
    dev, _, _ = _equilibrium(ds)
    eq = {c: sum(C.contact_currents(ds, dev, c)) for c in dev.contacts}
    print("equilibrium currents (A/cm^2):", eq)
    assert all(abs(i) < 1e-8 for i in eq.values())

    rows = _forward(ds, dev)
    ia = np.array([r["anode"] for r in rows])
    ic = np.array([r["cathode"] for r in rows])
    assert np.all(ia > 0)
    assert np.all(np.diff(ia) > 0)
    kcl = np.abs(ia + ic)
    print("KCL |Ia+Ic| (A/cm^2):", dict(zip(FORWARD, kcl.tolist(), strict=True)))
    assert np.all(kcl < 1e-8)
    assert kcl[-1] / ia[-1] < 1e-6
    # 0.45→0.5 V 사이 이상 계수: 확산 전류가 지배하므로 1에 가깝다.
    n = (0.05 / V_T) / math.log(ia[-1] / ia[-2])
    assert 1.0 < n < 1.1, n
    print(f"I(0.5 V) = {ia[-1]:.6e} A/cm^2, ideality(0.45-0.5 V) = {n:.4f}")


def test_convergence_failure_without_info_raises(ds):
    """info 없이 수렴에 실패하면 devsim.error("Convergence failure!")가 나고 해는 이전 값으로 돌아간다.

    필요한 곳: 실패 시 스텝 축소 재시도(BRIEF 무엇>실행).
    """
    dev, _, _ = _equilibrium(ds)
    before = C.node_array(ds, dev.device, "si", "Potential").copy()
    C.set_bias(ds, dev, "anode", 5.0)
    with pytest.raises(ds.error, match="Convergence failure"):
        ds.solve(type="dc", absolute_error=1e10, relative_error=1e-10, maximum_iterations=5)
    assert np.array_equal(C.node_array(ds, dev.device, "si", "Potential"), before)


def test_convergence_failure_with_info_returns(ds):
    """info=True면 수렴 실패에도 예외 없이 converged=False와 반복 기록을 돌려주고, 해는 이전 값으로 돌아간다.

    실패한 뒤 바이어스를 되돌려 다시 풀면 곧바로 수렴한다(스텝 축소 재시도의 전제).
    필요한 곳: 실패 시 스텝 축소 재시도와 실패 점 기록(BRIEF 무엇>실행).
    """
    dev, _, _ = _equilibrium(ds)
    C.set_bias(ds, dev, "anode", 0.5)
    assert C.solve_dc(ds, C.DD_TOL)["converged"]
    before = C.node_array(ds, dev.device, "si", "Potential").copy()

    C.set_bias(ds, dev, "anode", 5.0)
    info = ds.solve(type="dc", absolute_error=1e10, relative_error=1e-10, maximum_iterations=5, info=True)
    assert info["converged"] is False
    assert len(info["iterations"]) == 5
    assert np.array_equal(C.node_array(ds, dev.device, "si", "Potential"), before)

    C.set_bias(ds, dev, "anode", 0.5)
    again = C.solve_dc(ds, C.DD_TOL)
    assert again["converged"] and len(again["iterations"]) <= 2
