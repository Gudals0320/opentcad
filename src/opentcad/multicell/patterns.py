"""스트링 패턴 API: 상태 코드에서 읽기 자식 규칙과 pattern·read_check 목록 파일을 만든다.

유도 노트: string.md 식 S9(읽기 시작점)·S10(ΔV_th 기준 패턴 p_k, 마진). 패턴 코드는 WL 순서(wl0 = source 쪽)의 상태 번호
숫자열이고 숫자 d는 질화막 전하 states[d](cm^-3)다. devsim을 import하지 않는다.
"""

from __future__ import annotations

from collections.abc import Sequence
from itertools import product
from pathlib import Path

from opentcad.multicell.string import CellTemplate, StringRule, write_batch

_DIGITS = "0123456789"
STATES = (0.0, -3.33e18, -6.67e18, -1e19)  # 상태 0–3 질화막 전하(cm^-3): 0 = 기준 지움, 3 = P(string.md 식 S10)


def _check_states(states: Sequence[float]) -> None:
    if len(states) < 2 or len(set(states)) != len(states):
        raise ValueError(f"states {list(states)}는 서로 다른 conc 둘 이상이어야 한다")
    if len(states) > len(_DIGITS):
        raise ValueError(f"상태 수 {len(states)}는 {len(_DIGITS)} 이하여야 한다(코드 한 자리 = 상태 하나)")


def codes(n_wl: int, n_states: int) -> list[str]:
    """WL n_wl개 × 상태 n_states개의 모든 코드, 사전순("0…0"부터)."""
    if not 2 <= n_states <= len(_DIGITS):
        raise ValueError(f"상태 수 {n_states}는 2–{len(_DIGITS)}이어야 한다")
    return ["".join(c) for c in product(_DIGITS[:n_states], repeat=n_wl)]


def reference_code(code: str, k: int) -> str:
    """셀 k의 상태만 남기고 나머지를 "0"(기준 지움)으로 둔 코드: 식 S10의 기준 패턴 p_k."""
    return "".join(c if j == k else "0" for j, c in enumerate(code))


def pattern_rule(
    t: CellTemplate,
    code: str,
    states: Sequence[float],
    *,
    order: Sequence[int] | None = None,
    name: str | None = None,
    pass_bias: float = 6.0,
    drain_bias: float = 0.05,
    at: Sequence[float] | None = None,
) -> StringRule:
    """코드의 읽기 규칙: 모든 셀을 order(기본 0..n−1) 차례로 읽는다(시작점 식 S9). at(V)을 주면 V_read 전류도 읽는다(식 S11)."""
    _check_states(states)
    bad = [d for d in code if d not in _DIGITS[: len(states)]]
    if bad:
        raise ValueError(f"코드 {code!r}의 상태 번호 {bad}는 0–{len(states) - 1}이어야 한다(상태 수 {len(states)})")
    read = tuple(range(len(code))) if order is None else tuple(order)
    return StringRule(
        n_wl=len(code),
        charges=tuple(float(states[int(d)]) for d in code),
        selected=read[0] if read else 0,  # 빈 read는 규칙을 쓸 때 검사(string._check)가 거부한다
        pass_bias=pass_bias,
        drain_bias=drain_bias,
        name=name or f"string{len(code)}-s{t.spacing:g}-{'read' if at is None else 'vread'}-{code}",
        read=read,
        at=None if at is None else tuple(float(v) for v in at),
    )


def write_pattern_batch(
    out_dir: Path, t: CellTemplate, codes: Sequence[str], states: Sequence[float], *, name: str, judge: bool = False,
    at: Sequence[float] | None = None,
) -> Path:
    """코드마다 읽기 자식과 목록 ``<name>.yaml``(``pattern: {states, judge}``)을 쓰고 목록 경로를 돌려준다. at은 모든 자식에 같다."""
    widths = {len(code) for code in codes}
    if len(widths) != 1:
        raise ValueError(f"코드 자리 수가 WL 수 하나여야 한다: {sorted(widths)}")
    children = [(t, pattern_rule(t, code, states, at=at)) for code in codes]
    keys = {"pattern": {"states": [float(s) for s in states], "judge": judge}}
    return write_batch(out_dir, children, name=name, keys=keys)


def write_read_check_batch(
    out_dir: Path,
    children: Sequence[tuple[CellTemplate, StringRule]],
    *,
    name: str,
    sweep: Sequence[tuple[str, str]],
    order: Sequence[tuple[str, str]],
) -> Path:
    """스윕·읽기 자식과 목록 ``<name>.yaml``(``read_check: {sweep: [{read, sweep}], order: [[a, b]]}``)을 쓴다.

    쌍의 값은 배치 레이블 그대로다(읽기 자식 ``<자식>.read``, 스윕 자식 ``<자식>.idvg``). 빈 쪽 키는 쓰지 않는다.
    """
    check: dict = {}
    if sweep:
        check["sweep"] = [{"read": a, "sweep": b} for a, b in sweep]
    if order:
        check["order"] = [[a, b] for a, b in order]
    return write_batch(out_dir, children, name=name, keys={"read_check": check})
