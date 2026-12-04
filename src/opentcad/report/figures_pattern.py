"""셀 패턴 배치 리포트 그림(SVG 바이트): 위치별 V_th 점·상자 그림과 상태별 ΔV_th 히스토그램(멀티셀 M3).

figures_batch.py와 같은 RC·FIGSIZE·색 토큰·ASCII 마이너스를 써서 같은 입력이면 바이트가 같고, 그림 안 글자는 ASCII(와 mathtext)뿐이다.
값은 batch-extract.json(kind `pattern`, format.md "패턴(pattern)")에서 읽기만 한다: 점은 자식 행의 셀 V_th·ΔV_th,
상자는 `positions`의 분포 통계(p25–p75, p50, min–max)다. 여기서는 통계를 다시 계산하지 않는다.
점의 가로 흔듦은 같은 위치·상태 안에서 값 순서 번호로 정한 오프셋이다(난수 없음, 자식 순서와 무관).
그릴 값이 없으면 "no data"로 비우고 한글 까닭은 HTML이 그림 아래에 보인다.
"""

from __future__ import annotations

import io
import math
from collections.abc import Sequence

import numpy as np
from matplotlib import rc_context
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

from opentcad.report.figures import FIGSIZE, GRID, RC, _empty, _legend
from opentcad.report.figures_batch import MV_PER_V, SPACING_MARKERS, TRAP_COLORS, _render

GROUP_WIDTH = 0.8  # 위치 하나(x 간격 1) 안에서 상태 칸들이 차지하는 폭
BOX_FILL = 0.9  # 상태 칸 폭 가운데 상자가 차지하는 비율
JITTER_FILL = 0.6  # 상태 칸 폭 가운데 점이 퍼지는 비율
BIN_MV = 0.5  # ΔV_th 히스토그램 구간 폭(mV)
PANEL_COLUMNS = 2  # 히스토그램 패널 열 수
PANEL_FONT = 7.5  # 패널 눈금·제목 글자 크기(pt)


def _state_rows(extract: dict, key: str, position: int, state: int) -> list[float]:
    """그 위치의 셀이 그 상태인 자식들의 값(null과 코드 없는 자식은 뺀다)."""
    return [row[key][position] for row in extract.get("children") or []
            if row["code"] is not None and row["code"][position] == str(state) and row[key][position] is not None]


def _slot(n_states: int, state: int) -> tuple[float, float]:
    """상태 칸의 (가운데 x 오프셋, 폭)."""
    width = GROUP_WIDTH / n_states
    return (state - (n_states - 1) / 2) * width, width


def position_points(extract: dict) -> list[tuple[int, int, np.ndarray, np.ndarray]]:
    """(위치 번호, 상태 번호, x, V_th V) 목록. 값이 없는 위치·상태는 뺀다.

    x = 위치 번호 + 상태 칸 가운데 + 값 순서 번호 k(0..n−1)의 오프셋 ((k + 1/2)/n − 1/2)·`JITTER_FILL`·칸 폭.
    """
    n_states = len(extract.get("states") or [])
    out = []
    for position in range(len(extract.get("cells") or [])):
        for state in range(n_states):
            values = np.array(sorted(_state_rows(extract, "vth", position, state)))
            if values.size == 0:
                continue
            centre, width = _slot(n_states, state)
            offsets = ((np.arange(values.size) + 0.5) / values.size - 0.5) * JITTER_FILL * width
            out.append((position, state, position + centre + offsets, values))
    return out


def _boxes(extract: dict) -> list[tuple[int, int, dict]]:
    """(위치 번호, 상태 번호, `Axes.bxp` 통계) 목록: batch-extract.json `positions`의 V_th 분포 통계 그대로다."""
    out = []
    for position, entry in enumerate(extract.get("positions") or []):
        for state, stats in sorted(entry["vth"].items(), key=lambda item: int(item[0])):
            if stats["count"]:
                out.append((position, int(state), {"med": stats["p50"], "q1": stats["p25"], "q3": stats["p75"],
                                                    "whislo": stats["min"], "whishi": stats["max"], "fliers": []}))
    return out


def vth_by_position(extract: dict) -> bytes:
    """x = WL 위치, y = V_th(V). 상태마다 색·표식이 다른 점과 상자(p25–p75, p50 선, min–max 수염)."""
    points = position_points(extract)
    cells = extract.get("cells") or []
    n_states = len(extract.get("states") or [])

    def draw(ax: Axes) -> None:
        if not points:
            _empty(ax)
            return
        for position, state, stats in _boxes(extract):
            centre, width = _slot(n_states, state)
            line = {"color": TRAP_COLORS[state % len(TRAP_COLORS)], "linewidth": 0.8}
            ax.bxp([stats], positions=[position + centre], widths=BOX_FILL * width, showfliers=False, manage_ticks=False,
                   boxprops=line, medianprops=line, whiskerprops=line, capprops=line)
        for _, state, x, vth in points:
            ax.plot(x, vth, linestyle="none", marker=SPACING_MARKERS[state % len(SPACING_MARKERS)], markersize=2.5,
                    color=TRAP_COLORS[state % len(TRAP_COLORS)], label=f"state {state}", zorder=3)
        ax.set_xticks(range(len(cells)), cells)
        ax.set_xlim(-0.5, len(cells) - 0.5)
        ax.set_xlabel("WL position")
        ax.set_ylabel("$V_{th}$ (V)")
        ax.grid(True, axis="y", **GRID)
        _legend(ax, above=True)

    return _render(draw)


def dvth_by_state(extract: dict) -> list[np.ndarray]:
    """상태마다 모든 위치의 ΔV_th(mV)(null은 뺀다). 순서는 상태 번호다."""
    n_positions = len(extract.get("cells") or [])
    return [np.array([v * MV_PER_V for position in range(n_positions) for v in _state_rows(extract, "dvth", position, state)])
            for state in range(len(extract.get("states") or []))]


def histogram_edges(groups: Sequence[np.ndarray]) -> np.ndarray | None:
    """모든 상태의 값 최소–최대를 덮는 `BIN_MV` 폭 구간 경계(`BIN_MV`의 정수배). 값이 없으면 None이다."""
    values = np.concatenate(list(groups)) if groups else np.empty(0)
    if values.size == 0:
        return None
    first = math.floor(values.min() / BIN_MV)
    n_bins = max(1, math.ceil(values.max() / BIN_MV) - first)
    return (first + np.arange(n_bins + 1)) * BIN_MV


def dvth_histogram(extract: dict) -> bytes:
    """상태마다 한 패널의 ΔV_th(mV) 히스토그램. 구간은 `histogram_edges`이고 모든 패널의 x 범위가 같다."""
    groups = dvth_by_state(extract)
    edges = histogram_edges(groups)
    if edges is None:
        return _render(_empty)
    columns = min(len(groups), PANEL_COLUMNS)
    rows = -(-len(groups) // columns)
    with rc_context({**RC, "axes.unicode_minus": False}):
        fig = Figure(figsize=FIGSIZE, layout="constrained")
        axes = fig.subplots(rows, columns, squeeze=False).ravel()
        for ax in axes[len(groups):]:
            ax.set_axis_off()
        for state, (ax, values) in enumerate(zip(axes, groups, strict=False)):
            ax.hist(values, bins=edges, color=TRAP_COLORS[state % len(TRAP_COLORS)])
            ax.set_xlim(edges[0], edges[-1])
            ax.set_title(f"state {state} (n = {values.size})", fontsize=PANEL_FONT)
            ax.tick_params(labelsize=PANEL_FONT)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
            ax.grid(True, axis="y", **GRID)
        fig.supxlabel("$\\Delta V_{th}$ (mV)", fontsize=RC["font.size"])
        fig.supylabel("count", fontsize=RC["font.size"])
        buf = io.BytesIO()
        fig.savefig(buf, format="svg", metadata={"Date": None})
    return buf.getvalue()
