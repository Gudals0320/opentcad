"""바이어스 목표 격자와 스텝 반분 재시도 램프(DEVSIM 없이 시험할 수 있는 순수 로직).

바이어스 점 규칙: 점 수 = round(|stop - start| / step) + 1, V_k = round(start + k*방향*step, 12),
마지막은 정확히 stop(``tests/libs/test_devsim_1d.py``의 반올림 관례). 한 번에 목표로 가 보고 수렴하지 않으면
마지막으로 수렴한 바이어스에서 목표 쪽으로 스텝을 반씩 줄여 중간 점을 거쳐 간다. 중간 점은 기록(log)만 하고
요청 점(point)으로 세지 않는다.
구간 격자(``grid``): 구간마다 (to, step)을 주고, 각 구간을 ``targets``로 만들어 둘째 구간부터 첫 점(앞 구간의 끝)을 빼고 잇는다.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field

# 목표 바로 앞까지 남은 거리가 스텝과 이만큼 안 차이나면 목표로 곧장 간다(부동소수점 잔여).
_REACH_TOLERANCE = 1e-12


@dataclass(frozen=True)
class SolveOutcome:
    """solve 한 번의 결과. ``errors``는 마지막 반복의 (영역, 방정식, absolute_error, relative_error)."""

    converged: bool
    iterations: int
    errors: tuple[tuple[str, str, float, float], ...] = ()


@dataclass
class RampResult:
    """``points``는 수렴한 요청 점 (번호, 바이어스). 실패하면 status failed와 failure dict(run.json 형식)."""

    points: list[tuple[int, float]] = field(default_factory=list)
    status: str = "ok"
    failure: dict | None = None


def targets(start: float, stop: float, step: float) -> list[float]:
    """start에서 stop까지 step 간격의 목표 바이어스 격자(start 포함). step은 크기(양수)다."""
    count = round(abs(stop - start) / step) + 1
    sign = 1.0 if stop >= start else -1.0
    grid = [round(start + k * sign * step, 12) for k in range(count)]
    grid[-1] = stop
    return grid


def grid(start: float, segments: Sequence[tuple[float, float]]) -> list[float]:
    """start에서 시작해 구간 (to, step)마다 다른 간격으로 잇는 목표 바이어스 격자(start 포함)."""
    points: list[float] = []
    current = start
    for to, step in segments:
        segment = targets(current, to, step)
        points.extend(segment if not points else segment[1:])
        current = to
    return points


def point_count(start: float, segments: Sequence[tuple[float, float]]) -> int:
    """``grid``와 같은 수. 목록을 만들지 않는다(구간마다 ``targets``와 같은 식으로 세고 이어 붙이는 앞 구간의 끝점을 뺀다)."""
    total = 0
    current = start
    for to, step in segments:
        total += round(abs(to - current) / step) + 1
        current = to
    return total - (len(segments) - 1)


def leading_points(bias: dict | None, start: float) -> int:
    """iv.csv에서 격자 점 앞에 오는 점 수: 점 1이 "고정 바이어스 + 스윕 전극 = from"이면 1이다.

    고정 바이어스가 있거나(D-9) from ≠ 0이다(H-10, 점 0은 0 V 열평형). 요청 점 수는 ``point_count`` + 이 값이다.
    """
    return 1 if bias or start != 0 else 0


def ramp(
    solve_at: Callable[[float], SolveOutcome],
    start_bias: float,
    targets: Sequence[float],
    *,
    min_step: float,
    max_retries: int,
    first_point: int = 1,
    log: Callable[..., None],
    on_point: Callable[[int, float], None],
) -> RampResult:
    """``start_bias``(수렴해 있는 점, 요청 점 0)에서 ``targets``를 차례로 따라간다.

    ``targets``는 시작점을 뺀 요청 격자이고 요청 점 번호는 ``first_point``(기본 1)부터다. ``solve_at(bias)``는 그 바이어스에서 풀어
    ``SolveOutcome``을 돌려준다(실패하면 해는 직전 수렴 값으로 남는다). ``log(point, bias, step, outcome)``는
    시도마다 부른다(point는 중간 점이면 None). ``on_point(point, bias)``는 목표에 닿을 때마다 부른다.
    실패 횟수는 목표마다 새로 세고(``max_retries``를 넘으면 실패), 반분한 스텝이 ``min_step`` 아래로
    내려가도 실패다. 목표에 닿으면 다음 목표는 다시 명목 스텝(목표 간격)으로 간다.
    """
    result = RampResult()
    current = start_bias
    for point, target in enumerate(targets, start=first_point):
        step = abs(target - current)
        sign = 1.0 if target > current else -1.0
        failures = 0
        attempts = 0
        while True:
            remaining = abs(target - current)
            if remaining <= step + _REACH_TOLERANCE:
                trial, used = target, remaining
            else:
                trial, used = round(current + sign * step, 12), step
            outcome = solve_at(trial)
            attempts += 1
            log(point=point if trial == target else None, bias=trial, step=used, outcome=outcome)
            if outcome.converged:
                current = trial
                if trial == target:
                    break
                continue
            failures += 1
            step = used / 2
            reason = "max_retries" if failures > max_retries else "min_step" if step < min_step else None
            if reason is not None:
                result.status = "failed"
                result.failure = {
                    "target_bias": target,
                    "last_converged_bias": current,
                    "last_step": used,
                    "attempts": attempts,
                    "reason": reason,
                }
                return result
        result.points.append((point, target))
        on_point(point, target)
    return result
