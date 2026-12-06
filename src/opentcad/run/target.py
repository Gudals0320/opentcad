"""V_th 목표 풀이: I_d = I_target인 게이트 전압을 기울기 외삽 구간 잡기와 할선으로 찾는다(DEVSIM 없이 시험할 수 있는 순수 로직).

유도와 상수 출처는 같은 폴더의 target.md(식 T1–T6)다. ``read_currents``는 목표 풀이 뒤 V_read 전류 경로(식 T6)다. 호출한 쪽이 ``evaluate(v)``로 그 바이어스까지 풀고 drain 전류를 돌려준다
(수렴 못 하면 None). 결과는 평가점의 전류 값에만 달린다(시간·스레드 수·난수를 쓰지 않는다). 보고값 V*는 평가점에
``crossing_estimate``를 부른 값으로, docs/testing.md §0.8과 같은 ``threshold_voltage`` 보간이다.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass

from opentcad.results.extraction import threshold_voltage


@dataclass(frozen=True)
class TargetSettings:
    slope: float = 0.45  # V/decade, 첫 외삽 기울기(식 T2, M2 국소 SS 0.443–0.466)
    step_min: float = 2e-3  # V
    step_max: float = 0.3  # V
    span: float = 1e-2  # V, 멈춤 구간 폭(식 T4)
    ab_tol: float = 1e-6  # V^2, 멈춤 a·b(식 T4)
    nudge: float = 2e-3  # V
    max_points: int = 12


SETTINGS = TargetSettings()


@dataclass(frozen=True)
class TargetResult:
    """``status``: "ok" | "non_monotonic" | "nonpositive_current" | "solve_failed" | "max_points".

    ``points``는 평가 순서의 (V_g, I_d)이고 첫 점이 start다. ``failure``는 ok가 아니면 {"reason": status, "bias": 마지막 시도 V}.
    """

    status: str
    points: tuple[tuple[float, float], ...]
    failure: dict | None


def _f(current: float, i_target: float) -> float:
    """식 T1: f = log10 I − log10 I_target. I ≤ 0은 호출한 쪽이 걸러 낸다."""
    return math.log10(current) - math.log10(i_target)


def crossing_estimate(points: Sequence[tuple[float, float]], i_target: float) -> tuple[float, int, int]:
    """식 T3: 평가점을 V 오름차순으로 정렬해 ``threshold_voltage``로 보간한 V*와 끼운 두 점 (L, U)의 평가 순서 번호."""
    order = sorted(range(len(points)), key=lambda k: points[k][0])
    vstar, (lo, hi) = threshold_voltage([points[k][0] for k in order], [points[k][1] for k in order], i_target)
    return vstar, order[lo], order[hi]


def _bracket_step(points: Sequence[tuple[float, float]], i_target: float, settings: TargetSettings) -> float | None:
    """식 T2: 모든 점이 한쪽일 때 다음 걸음 d. 외삽 기울기가 양의 유한값이 아니면 None(비단조)."""
    v1, i1 = points[-1]
    if i1 <= 0.0:
        return settings.step_max
    f1 = _f(i1, i_target)
    if len(points) == 1 or points[-2][1] <= 0.0:
        slope = settings.slope
    else:
        v0, i0 = points[-2]
        df = f1 - _f(i0, i_target)
        slope = (v1 - v0) / df if df != 0.0 else math.inf
    if not (math.isfinite(slope) and slope > 0.0):
        return None
    d = -f1 * slope
    return math.copysign(min(max(abs(d), settings.step_min), settings.step_max), d)


def _secant_root(points: Sequence[tuple[float, float]], i_target: float) -> float:
    """식 T4: I > 0인 점 가운데 |f|가 가장 작은 두 점(같으면 나중 평가가 앞)의 할선 근."""
    ranked = sorted(
        ((abs(_f(i, i_target)), -k, v, _f(i, i_target)) for k, (v, i) in enumerate(points) if i > 0.0),
    )
    (_, _, va, fa), (_, _, vb, fb) = ranked[:2]
    return va - fa * (vb - va) / (fb - fa) if fb != fa else math.nan


def _monotonic(points: Sequence[tuple[float, float]]) -> bool:
    currents = [i for _, i in sorted(points)]
    return all(b > a for a, b in zip(currents, currents[1:]))


def find_crossing(
    evaluate: Callable[[float], float | None],
    start: float,
    first_current: float,
    i_target: float,
    settings: TargetSettings = SETTINGS,
) -> TargetResult:
    """start(전류 first_current)에서 I_d = i_target인 V_g를 찾는다(식 T1–T4). V*는 결과 points에 ``crossing_estimate``."""
    points: list[tuple[float, float]] = [(start, first_current)]

    def stop(status: str, bias: float | None) -> TargetResult:
        return TargetResult(status, tuple(points), {"reason": status, "bias": bias})

    while True:
        below = [p for p in points if p[1] < i_target]
        above = [p for p in points if p[1] >= i_target]
        if not (below and above):
            d = _bracket_step(points, i_target, settings)
            if d is None:
                return stop("non_monotonic", points[-1][0])
            trial = points[-1][0] + d
        else:
            v_lo, i_lo = max(below)
            v_hi = min(above)[0]
            if i_lo <= 0.0:
                if v_hi - v_lo <= settings.span:
                    return stop("nonpositive_current", points[-1][0])
                trial = (v_lo + v_hi) / 2.0  # 식 T3: V*가 없으면 가운데
            else:
                vstar, _, _ = crossing_estimate(points, i_target)
                a, b = vstar - v_lo, v_hi - vstar
                if v_hi - v_lo <= settings.span and a * b <= settings.ab_tol:
                    return TargetResult("ok", tuple(points), None)
                if a * b <= settings.ab_tol:
                    trial = vstar + (settings.nudge if b > a else -settings.nudge)  # 식 T4: 먼 쪽 끝점으로
                else:
                    trial = _secant_root(points, i_target)
                    if not v_lo < trial < v_hi:
                        trial = vstar
        if len(points) >= settings.max_points:
            return stop("max_points", points[-1][0])
        trial = round(trial, 12)
        current = evaluate(trial)
        if current is None:
            return stop("solve_failed", trial)
        points.append((trial, current))
        if not _monotonic(points):
            return stop("non_monotonic", trial)


def read_currents(
    ramp_to: Callable[[float, float], tuple[object, float | None]], start: float, at: Sequence[float]
) -> list[dict]:
    """식 T6: 목표 풀이가 끝난 전압 start에서 V_read 목록 at을 차례로 옮겨 가며 drain 전류를 잰다.

    ``ramp_to(v_from, v)``는 호출한 쪽이 v_from에서 v로 옮겨 (``RampResult``, 닿으면 I_d 아니면 None)을 돌려준다.
    닿으면 다음 출발은 v, 못 닿으면 그 failure의 ``last_converged_bias``(해가 그 전압의 수렴 값이다)다.
    항목은 at과 같은 차례의 {"bias", "status": "ok" | ramp failure reason, "i_drain", "failure"}다.
    """
    rows: list[dict] = []
    v_from = start
    for v in at:
        moved, current = ramp_to(v_from, v)
        if moved.status == "ok":
            rows.append({"bias": v, "status": "ok", "i_drain": current, "failure": None})
            v_from = v
        else:
            rows.append({"bias": v, "status": moved.failure["reason"], "i_drain": None, "failure": moved.failure})
            v_from = moved.failure["last_converged_bias"]
    return rows
