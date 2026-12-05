"""V_th 목표 풀이(src/opentcad/run/target.py, 노트 target.md 식 T1–T5)를 합성 전류 곡선으로 본다. DEVSIM 없음.

기대값은 곡선 식에서 다시 계산한다: f(V) = log10 I − log10 I_target의 근이 해석 교차다.
"""

from __future__ import annotations

import math

from opentcad.run.sweep import RampResult
from opentcad.run.target import SETTINGS, crossing_estimate, find_crossing, read_currents

I_TARGET = 5e-7  # A
V0 = 1.6  # V, 해석 교차


def _curve(f):
    """f(V) → I(V) = I_target·10^f."""
    return lambda v: I_TARGET * 10.0 ** f(v)


def _exponential(v: float) -> float:
    return (v - V0) / SETTINGS.slope


def _concave(v: float) -> float:
    return (v - V0) / 0.45 - 0.35 * (v - V0) ** 2


def _solve(f, start: float, evaluate=None):
    current = _curve(f)
    return find_crossing(evaluate or current, start, current(start), I_TARGET)


def test_exponential_curve_hits_analytic_crossing():
    # (a) log10 I가 직선이면 보간이 정확하다: V* = V0
    result = _solve(_exponential, V0 - SETTINGS.step_max)
    assert result.status == "ok" and result.failure is None
    vstar, _, _ = crossing_estimate(result.points, I_TARGET)
    assert abs(vstar - V0) <= 1e-9
    assert len(result.points) <= 5


def test_concave_curve_error_within_curvature_bound():
    # (b) 식 T5: |V* − 근| ≤ (κ/2)·a·b, κ = max|f''| / min|f'| 구간 위. f'' = −0.7, f'는 V가 클수록 작다.
    # start − 0.3은 첫 걸음(step_max로 잘림)이 근에 정확히 닿아 a·b = 0이 되므로, 근을 비껴가는 V0 − 0.2에서 시작한다
    result = _solve(_concave, V0 - 0.2)
    assert result.status == "ok"
    vstar, lo, hi = crossing_estimate(result.points, I_TARGET)
    v_lo, v_hi = result.points[lo][0], result.points[hi][0]
    a, b = vstar - v_lo, v_hi - vstar
    assert v_hi - v_lo <= SETTINGS.span and a * b <= SETTINGS.ab_tol
    kappa = 0.7 / (1.0 / 0.45 - 0.7 * (v_hi - V0))
    # 1e-15 V: float 반올림 몫(V ≈ 1.6의 몇 ulp)
    assert abs(vstar - V0) <= kappa / 2.0 * a * b + 1e-15


def test_start_above_crossing_searches_downward():
    # (c) start가 교차 위면 첫 걸음이 음이다
    result = _solve(_exponential, V0 + SETTINGS.step_max)
    assert result.status == "ok"
    assert result.points[1][0] < result.points[0][0]
    assert abs(crossing_estimate(result.points, I_TARGET)[0] - V0) <= 1e-9


def test_nonpositive_start_steps_up_by_step_max():
    # (d) start에서 I ≤ 0이면 기울기가 없으니 +step_max
    start = V0 - 2 * SETTINGS.step_max
    current = _curve(_exponential)
    result = find_crossing(current, start, 0.0, I_TARGET)
    assert result.status == "ok"
    assert result.points[1][0] == round(start + SETTINGS.step_max, 12)
    assert abs(crossing_estimate(result.points, I_TARGET)[0] - V0) <= 1e-9


def test_decreasing_curve_is_non_monotonic():
    # (e) 전류가 V와 함께 줄면 첫 걸음 뒤 정렬한 I가 늘지 않는다
    result = _solve(lambda v: -_exponential(v), V0 + SETTINGS.step_max)
    assert result.status == "non_monotonic"
    assert result.failure == {"reason": "non_monotonic", "bias": result.points[-1][0]}


def test_second_evaluation_failure_reports_bias():
    # (f) 둘째 evaluate가 None이면 solve_failed, bias = 그 V
    current = _curve(_exponential)
    calls: list[float] = []

    def evaluate(v: float) -> float | None:
        calls.append(v)
        return None if len(calls) == 2 else current(v)

    result = find_crossing(evaluate, V0 - 0.3, current(V0 - 0.3), I_TARGET)
    assert result.status == "solve_failed"
    assert result.failure == {"reason": "solve_failed", "bias": calls[1]}
    assert len(result.points) == 2


def test_flat_curve_without_crossing_hits_max_points():
    # (g) I가 늘지만 I_target/2 아래에 머문다
    start = V0 - 0.3

    def flat(v: float) -> float:
        return I_TARGET * 0.5 * (1.0 - 0.5 * math.exp(-(v - start)))

    result = find_crossing(flat, start, flat(start), I_TARGET)
    assert result.status == "max_points"
    assert len(result.points) == SETTINGS.max_points


def test_same_input_gives_same_points():
    # (h) 결과는 전류 값에만 달린다(R16)
    assert _solve(_concave, V0 - 0.2).points == _solve(_concave, V0 - 0.2).points


def _fake_ramp(fail: dict[float, float]):
    """가짜 ``ramp_to``: v가 ``fail``에 있으면 그 값(last_converged_bias)에서 멈춘 실패, 아니면 닿아 합성 곡선 전류. 호출 기록을 함께 준다."""
    current = _curve(_exponential)
    calls: list[tuple[float, float]] = []

    def ramp_to(v_from: float, v: float):
        calls.append((v_from, v))
        if v in fail:
            last = fail[v]
            failure = {"target_bias": v, "last_converged_bias": last, "last_step": abs(v - last) / 2, "attempts": 2, "reason": "min_step"}
            return RampResult(status="failed", failure=failure), None
        return RampResult(points=[(0, v)]), current(v)

    return ramp_to, calls, current


def test_read_currents_all_reached_moves_in_order():
    # (i) 식 T6: 모두 닿으면 다음 출발은 앞 V_read, 항목은 at 차례
    ramp_to, calls, current = _fake_ramp({})
    at = [V0 - 0.1, V0, V0 + 0.15]
    rows = read_currents(ramp_to, V0 + 0.004, at)
    assert calls == [(V0 + 0.004, at[0]), (at[0], at[1]), (at[1], at[2])]
    assert rows == [{"bias": v, "status": "ok", "i_drain": current(v), "failure": None} for v in at]


def test_read_currents_continues_from_last_converged_bias_after_failure():
    # (j) 식 T6: 닿지 못하면 그 항목은 실패, 다음 V_read는 failure의 last_converged_bias에서 옮긴다
    at = [V0 - 0.1, V0, V0 + 0.15]
    last = (at[0] + at[1]) / 2
    ramp_to, calls, current = _fake_ramp({at[1]: last})
    rows = read_currents(ramp_to, V0, at)
    assert [c[0] for c in calls] == [V0, at[0], last]
    assert [c[1] for c in calls] == at
    assert [r["status"] for r in rows] == ["ok", "min_step", "ok"]
    assert (rows[1]["i_drain"], rows[1]["failure"]["last_converged_bias"]) == (None, last)
    assert rows[2]["i_drain"] == current(at[2])
