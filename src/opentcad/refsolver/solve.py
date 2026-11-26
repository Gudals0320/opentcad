"""열평형과 바이어스 스윕: 결합 Newton과 스텝 반분 연속법.

식은 DEVSIM 2.12.0 python_packages/simple_physics.py·simple_dd.py(Apache-2.0)와 같게 독립 구현했다.
코드는 가져오지 않았다. 노트: src/opentcad/refsolver/derivation.md §10, 식 (34)–(35).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from .device import Device1D
from .newton import NewtonResult, newton
from .terminal import TerminalCurrents, terminal_currents


class RefSolverError(RuntimeError):
    """참조 솔버가 요청한 점을 풀지 못했다."""


@dataclass(frozen=True, eq=False)
class Solution:
    """한 바이어스 점의 해. bias는 모든 전극의 전압(V), currents는 재결합 적분 꼴 단자 전류(식 (37))."""

    bias: dict[str, float]
    psi: np.ndarray
    n: np.ndarray
    p: np.ndarray
    iterations: int
    converged: bool
    currents: TerminalCurrents


def _solution(device: Device1D, bias: dict[str, float], result: NewtonResult) -> Solution:
    return Solution(
        bias=dict(bias),
        psi=result.psi,
        n=result.n,
        p=result.p,
        iterations=result.iterations,
        converged=result.converged,
        currents=terminal_currents(device, result.psi, result.n, result.p),
    )


def solve_equilibrium(device: Device1D, *, max_iterations: int = 50, tol: float = 1e-10) -> Solution:
    """모든 전극 0 V의 열평형. 전하 중성 초기값(식 (34))에서 결합 Newton으로 바로 푼다."""
    bias = {name: 0.0 for name in device.contacts}
    result = newton(
        device,
        device.charge_neutral_equilibrium(),
        device.contact_states(bias),
        max_iterations=max_iterations,
        tol=tol,
    )
    if not result.converged:
        raise RefSolverError(f"열평형이 {result.iterations}회 반복 안에 수렴하지 않았다(갱신 크기 {result.update_norms[-1:]})")
    return _solution(device, bias, result)


def solve_sweep(
    device: Device1D,
    contact: str,
    biases: Sequence[float],
    start: Solution,
    *,
    min_step: float = 1e-4,
    max_retries: int = 8,
    max_iterations: int = 50,
    tol: float = 1e-10,
) -> list[Solution]:
    """contact 전압을 biases 순서로 바꾸며 푼다. 다른 전극은 start.bias 값 그대로다. 식 (35).

    각 목표로 이전 해를 초기값 삼아 한 번에 가 보고, 실패하면 마지막 수렴 바이어스에서 목표 쪽으로
    스텝을 반씩 줄여 중간 점을 거쳐 간다(중간 점은 돌려주지 않는다). 스텝이 min_step보다 작아지거나
    연속 실패가 max_retries를 넘으면 RefSolverError. 목표마다 다시 전체 스텝으로 시작한다.
    """
    if contact not in device.contacts:
        raise ValueError(f"모르는 전극 이름: {contact!r} (있는 전극: {list(device.contacts)})")
    last = start
    solutions: list[Solution] = []
    for target in biases:
        target = float(target)
        step = target - last.bias[contact]
        failures = 0
        while True:
            here = last.bias[contact]
            trial = target if abs(target - here) <= abs(step) else round(here + step, 12)
            bias = {**last.bias, contact: trial}
            result = newton(
                device,
                (last.psi, last.n, last.p),
                device.contact_states(bias),
                max_iterations=max_iterations,
                tol=tol,
            )
            if result.converged:
                last = _solution(device, bias, result)
                failures = 0
                if trial == target:
                    break
                continue
            failures += 1
            step /= 2.0
            if abs(step) < min_step or failures > max_retries:
                raise RefSolverError(
                    f"{contact} = {target} V를 풀지 못했다: 마지막 수렴 {here} V, 다음 스텝 {step} V, "
                    f"연속 실패 {failures}회(min_step {min_step} V, max_retries {max_retries})"
                )
        solutions.append(last)
    return solutions
