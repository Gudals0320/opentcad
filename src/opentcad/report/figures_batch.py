"""배치 리포트 그림(SVG 바이트): V_th·ΔV_th·DIBL 대 L과 L별 I_d–V_g 한 쌍(계획 E-13).

figures.py와 같은 RC·FIGSIZE·색 토큰·`_render`를 써서 같은 입력이면 바이트가 같고, 그림 안 글자는 ASCII(와 mathtext)뿐이다.
음수 눈금의 부호는 U+2212가 아니라 ASCII 하이픈-마이너스다(`axes.unicode_minus`를 배치 그림에서만 끈다. 공용 RC는 그대로다).
값은 `batch.py`가 batch-extract.json과 Liu 참고값(`verify.analytic`)에서 모아 `LengthPoint`로 넘긴다. 여기서는 계산하지 않는다.
x축은 L(µm) 로그, 값이 없는 L은 그 곡선에서 빠진다. 곡선이 하나도 없는 그림은 "no data"로 비우고 한글 까닭은 HTML이 그림 아래에 보인다.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
from matplotlib import rc_context
from matplotlib.axes import Axes
from matplotlib.ticker import NullLocator

from opentcad.report.figures import COLOR_DEVSIM, COLOR_LIMIT, COLOR_REF, GRID, UM_PER_CM, _empty, _legend
from opentcad.report.figures import _render as _render_shared
from opentcad.results import Run, extraction


def _render(draw: Callable[[Axes], None]) -> bytes:
    """공용 `_render`를 ASCII 마이너스로 부른다. 눈금 글자는 저장(savefig) 때 만들어지므로 그 호출 전체를 감싼다."""
    with rc_context({"axes.unicode_minus": False}):
        return _render_shared(draw)


@dataclass(frozen=True)
class LengthPoint:
    """L 하나의 그림 값. 값이 없으면 None이다. ΔV_th·Liu ΔV_th는 mV, DIBL은 mV/V, V_th는 V다."""

    l_um: float
    vth_lin: float | None
    vth_sat: float | None
    dvth_mv: float | None
    liu_dvth_mv: float | None
    dibl: float | None
    liu_dibl: float | None


# 그림 함수 이름 -> 그리는 값(시뮬레이션) 필드. Liu 참고선은 시뮬레이션 곡선이 있을 때만 의미가 있어 여기에 넣지 않는다.
FIGURE_FIELDS = {
    "vth_vs_l": ("vth_lin", "vth_sat"),
    "dvth_vs_l": ("dvth_mv",),
    "dibl_vs_l": ("dibl",),
}
LIN_MARKER, SAT_MARKER = "o", "s"


def blank(name: str, points: Sequence[LengthPoint]) -> bool:
    """그림 `name`에 그릴 시뮬레이션 값이 하나도 없는가."""
    return not any(getattr(p, field) is not None for p in points for field in FIGURE_FIELDS[name])


def _series(points: Sequence[LengthPoint], field: str) -> tuple[list[float], list[float]]:
    pairs = sorted((p.l_um, getattr(p, field)) for p in points if getattr(p, field) is not None)
    return [x for x, _ in pairs], [y for _, y in pairs]


def _length_axes(ax: Axes, points: Sequence[LengthPoint], ylabel: str) -> None:
    """x축은 L 로그. 눈금은 시뮬레이션한 L만 찍는다(로그 축의 자동 부눈금 글자가 겹치지 않게)."""
    lengths = sorted({p.l_um for p in points})
    ax.set_xscale("log")
    ax.set_xticks(lengths, [f"{x:g}" for x in lengths])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel("L (um)")
    ax.set_ylabel(ylabel)
    ax.grid(True, **GRID)


def vth_vs_l(points: Sequence[LengthPoint], v_dd: float | None) -> bytes:
    """V_th(L). V_d = 0.05 V 원, V_DD 사각형."""

    def draw(ax: Axes) -> None:
        if blank("vth_vs_l", points):
            _empty(ax)
            return
        for field, marker, color, label in (
            ("vth_lin", LIN_MARKER, COLOR_DEVSIM, "$V_d$ = 0.05 V"),
            ("vth_sat", SAT_MARKER, COLOR_REF, "$V_d$ = " + ("$V_{DD}$" if v_dd is None else f"{v_dd:g} V")),
        ):
            x, y = _series(points, field)
            if x:
                ax.plot(x, y, marker=marker, markersize=4, color=color, label=label)
        _length_axes(ax, points, "$V_{th}$ (V)")
        _legend(ax)

    return _render(draw)


def _versus_liu(points: Sequence[LengthPoint], name: str, sim: str, liu: str, ylabel: str) -> bytes:
    def draw(ax: Axes) -> None:
        if blank(name, points):
            _empty(ax)
            return
        x, y = _series(points, sim)
        ax.plot(x, y, marker=LIN_MARKER, markersize=4, color=COLOR_DEVSIM, label="simulation")
        x, y = _series(points, liu)
        if x:
            ax.plot(x, y, marker="x", markersize=5, linestyle="--", color=COLOR_LIMIT, label="Liu")
        _length_axes(ax, points, ylabel)
        _legend(ax)

    return _render(draw)


def dvth_vs_l(points: Sequence[LengthPoint]) -> bytes:
    """ΔV_th(L)(mV, V_d = 0.05 V). 시뮬레이션과 Liu 참고값."""
    return _versus_liu(points, "dvth_vs_l", "dvth_mv", "liu_dvth_mv", "$\\Delta V_{th}$ (mV)")


def dibl_vs_l(points: Sequence[LengthPoint]) -> bytes:
    """DIBL(L)(mV/V). 시뮬레이션과 Liu 참고값."""
    return _versus_liu(points, "dibl_vs_l", "dibl", "liu_dibl", "DIBL (mV/V)")


# I_d–V_g ------------------------------------------------------------------------------------


def gate_curve(run: Run) -> tuple[float, np.ndarray, np.ndarray] | None:
    """자식 run의 게이트 스윕 (V_d, V_g, I_d). 고정 바이어스 행이 없으면 None이다."""
    roles = run.device["roles"]
    decl = next((s for s in run.meta["sweeps"] if s["contact"] == roles["gate"]), None)
    if decl is None:
        return None
    _, vg, i_d = extraction.sweep_curve(run, decl)
    if len(vg) == 0:
        return None
    return float((decl.get("bias") or {}).get(roles["drain"], 0.0)), vg, i_d


def id_vg_pair(child_lin: Run | None, child_sat: Run | None) -> bytes:
    """한 L의 |I_d|–V_g 로그: V_d = 0.05 V 자식(원)과 V_DD 자식(사각형)의 곡선. 그릴 곡선이 없으면 "no data"다."""
    curves = [(None if run is None else gate_curve(run), run, marker, color)
              for run, marker, color in ((child_lin, LIN_MARKER, COLOR_DEVSIM), (child_sat, SAT_MARKER, COLOR_REF))]

    def draw(ax: Axes) -> None:
        drawn = False
        for curve, _, marker, color in curves:
            if curve is None:
                continue
            v_d, vg, i_d = curve
            keep = i_d != 0  # 로그 축에는 0만 못 그린다. 음수 표본은 절댓값으로 그린다
            if keep.any():
                ax.plot(vg[keep], np.abs(i_d[keep]), marker=marker, markersize=3, color=color, label=f"$V_d$ = {v_d:g} V")
                drawn = True
        if not drawn:
            _empty(ax)
            return
        length = next(run.device["L"] for _, run, _, _ in curves if run is not None)
        ax.set_yscale("log")
        ax.set_xlabel("$V_g$ (V)")
        ax.set_ylabel("$|I_d|$ (A/cm)")
        ax.set_title(f"L = {length * UM_PER_CM:g} um", fontsize=9)
        ax.grid(True, **GRID)
        _legend(ax)

    return _render(draw)
