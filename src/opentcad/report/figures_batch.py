"""배치 리포트 그림(SVG 바이트): V_th·ΔV_th·DIBL 대 L과 L별 I_d–V_g 한 쌍(계획 E-13).

figures.py와 같은 RC·FIGSIZE·색 토큰·`_render`를 써서 같은 입력이면 바이트가 같고, 그림 안 글자는 ASCII(와 mathtext)뿐이다.
음수 눈금의 부호는 U+2212가 아니라 ASCII 하이픈-마이너스다(`axes.unicode_minus`를 배치 그림에서만 끈다. 공용 RC는 그대로다).
값은 `batch.py`가 batch-extract.json과 Liu 참고값(`verify.analytic`)에서 모아 `LengthPoint`로 넘긴다. 여기서는 계산하지 않는다.
x축은 L(µm) 로그, 값이 없는 L은 그 곡선에서 빠진다. 곡선이 하나도 없는 그림은 "no data"로 비우고 한글 까닭은 HTML이 그림 아래에 보인다.
전류 축의 단위는 자식 run.json `units.terminal_current`다(2D 직교 A/cm, 원통·3D A).
갇힌 전하 배치(멀티셀 M1)는 쌍의 기준·전하 자식 I_d–V_g 겹침 그림 하나(`id_vg_trap`)를 쓴다.
스트링 간섭 배치(멀티셀 M2)는 |ΔV_th| 대 WL 간격 그림 하나(`interference_vs_spacing`)를 쓰고 그리는 값은 `interference_series`가 만든다.
"""

from __future__ import annotations

import re
from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
from matplotlib import rc_context
from matplotlib.axes import Axes
from matplotlib.ticker import NullLocator

from opentcad.report.figures import COLOR_DEVSIM, COLOR_FINE, COLOR_LIMIT, COLOR_REF, GRID, LEGEND, UM_PER_CM, _empty, _legend
from opentcad.report.figures import _render as _render_shared
from opentcad.results import Run, extraction
from opentcad.verify.cards_multicell import CARDS_SM2


def _render(draw: Callable[[Axes], None]) -> bytes:
    """공용 `_render`를 ASCII 마이너스로 부른다. 눈금 글자는 저장(savefig) 때 만들어지므로 그 호출 전체를 감싼다."""
    with rc_context({"axes.unicode_minus": False}):
        return _render_shared(draw)


def unit_label(unit: str) -> str:
    """run.json 단위 글자를 그림 라벨로: 지수(`^2`)만 mathtext 위첨자로 바꾼다(A/cm^2 -> A/cm$^2$)."""
    return re.sub(r"\^(-?\d+)", r"$^\1$", unit)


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
        first = next(run for _, run, _, _ in curves if run is not None)
        ax.set_yscale("log")
        ax.set_xlabel("$V_g$ (V)")
        ax.set_ylabel(f"$|I_d|$ ({unit_label(first.meta['units']['terminal_current'])})")
        ax.set_title(f"L = {first.device['L'] * UM_PER_CM:g} um", fontsize=9)
        ax.grid(True, **GRID)
        _legend(ax)

    return _render(draw)


# 갇힌 전하 쌍 ------------------------------------------------------------------------------


@dataclass(frozen=True)
class GateCurve:
    """갇힌 전하 겹침 그림의 곡선 하나. name은 범례 이름(ASCII), unit은 그 자식의 단자 전류 단위다."""

    name: str
    vg: np.ndarray
    i_d: np.ndarray
    unit: str
    reference: bool  # 기준(전하 없는) 자식인가


# 역할(기준·전하) 안에서 자식 순서대로 도는 색. 색만으로 구분하지 않게 기준 자식은 점·실선, 전하 자식은 x·파선이다.
TRAP_COLORS = (COLOR_DEVSIM, COLOR_REF, COLOR_FINE, COLOR_LIMIT)
TRAP_LEGEND_COLUMNS = 2


def id_vg_trap(curves: Sequence[GateCurve]) -> bytes:
    """쌍의 기준·전하 자식 |I_d|–V_g 로그 겹침. 단위가 섞이면(직교 A/cm와 원통 A) 범례 이름에 단위를 붙인다."""
    units = list(dict.fromkeys(curve.unit for curve in curves))

    def draw(ax: Axes) -> None:
        drawn = False
        seen = {True: 0, False: 0}  # 역할마다 따로 세어 색을 돌린다(같은 역할 안에서 색이 갈린다)
        for curve in curves:
            k, seen[curve.reference] = seen[curve.reference], seen[curve.reference] + 1
            keep = curve.i_d != 0  # 로그 축에는 0만 못 그린다. 음수 표본은 절댓값으로 그린다
            if not keep.any():
                continue
            style = ({"marker": "o", "markersize": 3, "linestyle": "-"} if curve.reference
                     else {"marker": "x", "markersize": 4, "linestyle": "--"})
            name = curve.name if len(units) == 1 else f"{curve.name} [{unit_label(curve.unit)}]"
            ax.plot(curve.vg[keep], np.abs(curve.i_d[keep]), color=TRAP_COLORS[k % len(TRAP_COLORS)], label=name, **style)
            drawn = True
        if not drawn:
            _empty(ax)
            return
        ax.set_yscale("log")
        ax.set_xlabel("$V_g$ (V)")
        ax.set_ylabel(f"$|I_d|$ ({', '.join(unit_label(unit) for unit in units)})")
        ax.grid(True, **GRID)
        ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.02, 1.0, 0.2), mode="expand", ncols=TRAP_LEGEND_COLUMNS,
                  borderaxespad=0.0, **LEGEND)

    return _render(draw)


# 스트링 간섭 ------------------------------------------------------------------------------

NM_PER_CM = 1e7
MV_PER_V = 1e3
SINGLE_SPACING_MARGIN = 0.1  # 간격 점이 하나뿐일 때 점 둘레 x 여백(점 값의 비율)
COLLAPSED_SPACING_RTOL = 1e-6  # 간격이 이 상대 폭 안에 모이면 자동 x 범위가 무너져 오프셋 눈금이 나온다
SPACING_MARKERS = ("o", "s", "^", "D")  # 색만으로 구분하지 않게 묶음마다 표식도 돈다
# 카드 한도 수평선: (CARDS_SM2 id, 범례 글자, 선 꼴). SM2-1b는 최원 간격 값의 상한, SM2-3은 최근접 간격 값의 하한이다.
SPACING_LIMITS = (("SM2-1b", "SM2-1b limit (farthest, max)", ":"), ("SM2-3", "SM2-3 limit (nearest, min)", "--"))


def interference_series(groups: Sequence[dict]) -> list[tuple[str, np.ndarray, np.ndarray]]:
    """batch-extract.json `groups`의 묶음마다 (이름, 간격 nm, |ΔV_th| mV). 간격 오름차순은 추출이 정한 그대로다.

    이름은 `n<n_wl>c<selected>p<programmed>`(이웃 하나인 묶음은 SM2 카드 키와 같다). 간격이나 ΔV_th가 없는 점과 ΔV_th = 0인 점
    (로그 축에 못 그린다)은 빼고, 남는 점이 없는 묶음도 뺀다.
    """
    series = []
    for group in groups:
        points = [(s * NM_PER_CM, abs(dv) * MV_PER_V) for s, dv in zip(group["spacing"], group["dvth"], strict=True)
                  if s is not None and dv]
        if points:
            name = f"n{group['n_wl']}c{group['selected']}p{','.join(str(p) for p in group['programmed'])}"
            series.append((name, np.array([s for s, _ in points]), np.array([dv for _, dv in points])))
    return series


def spacing_xlim(series: Sequence[tuple[str, np.ndarray, np.ndarray]]) -> tuple[float, float] | None:
    """모든 점이 한 간격에 모이면(점 하나짜리 묶음뿐, 부동소수 잡음은 `COLLAPSED_SPACING_RTOL`까지 같은 값) 그 둘레 `SINGLE_SPACING_MARGIN` 여백의 x 범위, 아니면 None(자동 범위).

    한 값으로 무너진 자동 범위는 눈금이 오프셋 꼴(1e-11+3e1)로 나온다.
    """
    spacings = np.concatenate([spacing for _, spacing, _ in series]) if series else np.empty(0)
    if spacings.size == 0 or np.ptp(spacings) > COLLAPSED_SPACING_RTOL * spacings.max():
        return None
    centre = float(spacings.mean())
    return centre * (1.0 - SINGLE_SPACING_MARGIN), centre * (1.0 + SINGLE_SPACING_MARGIN)


def interference_vs_spacing(groups: Sequence[dict]) -> bytes:
    """|ΔV_th|(mV, 로그) 대 WL 간격(nm). 묶음마다 한 선과 점, SM2-1b·SM2-3 한도(`CARDS_SM2`)는 수평선이다."""
    series = interference_series(groups)

    def draw(ax: Axes) -> None:
        if not series:
            _empty(ax)
            return
        for k, (name, spacing, dvth) in enumerate(series):
            ax.plot(spacing, dvth, color=TRAP_COLORS[k % len(TRAP_COLORS)], marker=SPACING_MARKERS[k % len(SPACING_MARKERS)],
                    markersize=4, linestyle="-", label=name)
        for card_id, label, linestyle in SPACING_LIMITS:
            ax.axhline(CARDS_SM2[card_id][1] * MV_PER_V, color=COLOR_LIMIT, linestyle=linestyle, linewidth=1.0, label=label)
        ax.set_yscale("log")
        if (xlim := spacing_xlim(series)) is not None:
            ax.set_xlim(*xlim)
        ax.set_xlabel("WL spacing (nm)")
        ax.set_ylabel("$|\\Delta V_{th}|$ (mV)")
        ax.grid(True, **GRID)
        ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.02, 1.0, 0.2), mode="expand", ncols=TRAP_LEGEND_COLUMNS,
                  borderaxespad=0.0, **LEGEND)

    return _render(draw)
