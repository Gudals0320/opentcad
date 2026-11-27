"""리포트 그림 7개(SVG 바이트). pyplot 없이 matplotlib.figure.Figure만 쓴다.

같은 입력이면 바이트가 같다(svg.hashsalt 고정, 날짜 메타데이터 제거, 글자는 path). 그림 안 글자는 ASCII와 mathtext만
쓴다(한글은 HTML의 figcaption·카드에 둔다). 입력은 결과 파일을 읽은 Run뿐이고 devsim을 import하지 않는다.
"""

from __future__ import annotations

import io
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from matplotlib import rc_context
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

from opentcad.results import ResultsError, Run, Sweep
from opentcad.verify import compare_currents, noise_floor, zero_bias_points
from opentcad.verify.compare import FLOOR_FACTOR
from opentcad.verify.reference import single_region

FIGSIZE = (4.0, 3.0)  # inch. 288 x 216 pt를 폭 384 x 288 px <img>로 보인다
RC = {
    "svg.fonttype": "path",
    "svg.hashsalt": "opentcad",
    "font.family": "DejaVu Sans",
    "mathtext.fontset": "dejavusans",
    "font.size": 10,
    "axes.formatter.use_mathtext": True,
    "lines.linewidth": 1.2,
}

# 그림 색 토큰. 색만으로 구분하지 않도록 표식 모양도 다르게 쓴다.
COLOR_DEVSIM = "#1b4f8a"
COLOR_REF = "#c2571a"
COLOR_FINE = "#2d7d46"
COLOR_LIMIT = "#6b7280"
GRID = {"which": "major", "alpha": 0.3, "linewidth": 0.5}
LEGEND = {"fontsize": 7.5, "framealpha": 0.85}
UM_PER_CM = 1e4
ERROR_LIMIT = 0.01  # S1-3·S1-6 허용치(그림 3의 기준선)


@dataclass
class FigureData:
    """그림에 쓰는 실행들. ref·fine은 없을 수 있다."""

    primary: Run
    ref: Run | None
    fine: Run | None

    @classmethod
    def from_run(cls, primary: Run) -> FigureData:
        def child(label: str) -> Run | None:
            try:
                return primary.child(label)
            except ResultsError:
                return None

        return cls(primary, child("ref"), child("ref-fine"))


def _render(draw: Callable[[Axes], None], *, dpi: float | None = None) -> bytes:
    """dpi는 래스터로 그린 부분(figures_mosfet의 단면 맵)의 해상도다. 벡터 그림은 영향이 없다."""
    with rc_context(RC):
        fig = Figure(figsize=FIGSIZE, layout="constrained")
        draw(fig.subplots())
        buf = io.BytesIO()
        fig.savefig(buf, format="svg", metadata={"Date": None}, dpi=dpi)
    return buf.getvalue()


def _empty(ax: Axes) -> None:
    ax.text(0.5, 0.5, "no data", ha="center", va="center", transform=ax.transAxes, color=COLOR_LIMIT)
    ax.set_axis_off()


def _legend(ax: Axes, *, above: bool = False) -> None:
    """같은 이름의 항목(스윕마다 그린 같은 계열)은 하나로 합친다. above면 범례를 축 위에 가로로 둔다(점을 가리지 않게)."""
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        unique = dict(zip(labels, handles))
        if above:
            ax.legend(unique.values(), unique.keys(), loc="lower left", bbox_to_anchor=(0.0, 1.02, 1.0, 0.2),
                      mode="expand", ncols=max(1, len(unique)), borderaxespad=0.0, **LEGEND)
        else:
            ax.legend(unique.values(), unique.keys(), **LEGEND)


# I-V --------------------------------------------------------------------------------------


def _iv(sweep: Sweep, contact: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(point, 바이어스, |I|). 바이어스 = 스윕 전극 전압 - 다른 전극 전압. 모든 전극 0 V인 점은 뺀다."""
    contacts = [name[2:] for name in sweep.columns if name.startswith("V_")]
    bias = sweep.columns[f"V_{contact}"] - sum(
        (sweep.columns[f"V_{c}"] for c in contacts if c != contact), np.zeros_like(sweep.columns["point"], dtype=float))
    keep = ~np.isin(sweep.columns["point"], list(zero_bias_points(sweep)))
    return sweep.columns["point"][keep], bias[keep], np.abs(sweep.columns[f"I_{contact}"][keep])


def _iv_figure(data: FigureData, *, forward: bool) -> bytes:
    declared = [d for d in data.primary.meta["sweeps"] if (d["to"] > 0) == forward]
    other = data.ref or data.fine

    def draw(ax: Axes) -> None:
        cmp = compare_currents(other, data.primary) if other is not None else None
        plotted = False
        for decl in declared:
            name, contact = decl["name"], decl["contact"]
            point, bias, current = _iv(data.primary.sweeps[name], contact)
            if len(point) == 0:
                continue
            plotted = True
            ax.plot(bias, current, color=COLOR_DEVSIM, label="DEVSIM")
            for run, marker, color, label in ((data.ref, "x", COLOR_REF, "ref"), (data.fine, "^", COLOR_FINE, "ref-fine")):
                if run is not None and name in run.sweeps:
                    _, b, i = _iv(run.sweeps[name], contact)
                    ax.plot(b, i, linestyle="none", marker=marker, markersize=4, color=color, label=label)
            if cmp is not None:
                rows = {int(p): r for r, p in enumerate(point)}
                excluded = [rows[k] for k, _ in cmp.per_sweep[name]["excluded"] if k in rows]
                if excluded:
                    ax.plot(bias[excluded], current[excluded], linestyle="none", marker="o", markersize=6,
                            markerfacecolor="none", color=COLOR_DEVSIM, label="excluded")
        if not plotted:
            _empty(ax)
            return
        floor = max(cmp.floor_a, cmp.floor_b) if cmp is not None else noise_floor(data.primary)
        if floor > 0:
            ax.axhline(floor, color=COLOR_LIMIT, linestyle="--", linewidth=0.8, label="$I_{floor}$")
            ax.axhline(FLOOR_FACTOR * floor, color=COLOR_LIMIT, linestyle=":", linewidth=0.8,
                       label=f"${FLOOR_FACTOR:.0f}\\,I_{{floor}}$")
        ax.set_yscale("log")
        ax.set_xlabel("$V$ (V)")
        ax.set_ylabel("$|I_{anode}|$ (A/cm$^2$)")
        ax.set_title("forward" if forward else "reverse")
        ax.grid(True, **GRID)
        _legend(ax)

    return _render(draw)


def forward_iv(data: FigureData) -> bytes:
    """(1) 순방향 |I_anode| 로그."""
    return _iv_figure(data, forward=True)


def reverse_iv(data: FigureData) -> bytes:
    """(2) 역방향 |I_anode| 로그."""
    return _iv_figure(data, forward=False)


def relative_error(data: FigureData) -> bytes:
    """(3) 점별 상대 오차 e_k(ref·ref-fine 대 DEVSIM), 로그, 1 % 선."""

    def draw(ax: Axes) -> None:
        plotted = False
        for run, marker, color, label in ((data.ref, "x", COLOR_REF, "ref"), (data.fine, "^", COLOR_FINE, "ref-fine")):
            if run is None:
                continue
            cmp = compare_currents(run, data.primary)
            bias = np.array([entry["bias"][k] for entry in cmp.per_sweep.values() for k in entry["e"]])
            err = np.array([e for entry in cmp.per_sweep.values() for e in entry["e"].values()])
            keep = err > 0
            if keep.any():
                plotted = True
                ax.plot(bias[keep], err[keep], linestyle="none", marker=marker, markersize=4, color=color, label=label)
        if not plotted:
            _empty(ax)
            return
        ax.axhline(ERROR_LIMIT, color=COLOR_LIMIT, linestyle="--", linewidth=0.8, label="1%")
        ax.set_yscale("log")
        ax.set_xlabel("$V$ (V)")
        ax.set_ylabel("$e_k$ vs DEVSIM")
        ax.set_title("pointwise relative error")
        ax.grid(True, **GRID)
        _legend(ax)

    return _render(draw)


# 열평형 -----------------------------------------------------------------------------------


def _equilibrium(run: Run | None) -> tuple[np.ndarray, dict[str, np.ndarray]] | None:
    """(x [um], 노드 필드). 모든 전극 0 V로 저장된 첫 점. 없으면 None."""
    if run is None:
        return None
    region = single_region(run)
    for name, sweep in run.sweeps.items():
        points = sorted(zero_bias_points(sweep))
        if points:
            return run.mesh.regions[region].coords[:, 0] * UM_PER_CM, run.fields(name, points[0]).node[region]
    return None


def equilibrium_potential(data: FigureData) -> bytes:
    """(4) 열평형 ψ(x), x는 um."""

    def draw(ax: Axes) -> None:
        plotted = False
        for run, style, color, label in ((data.primary, "-", COLOR_DEVSIM, "DEVSIM"), (data.ref, "--", COLOR_REF, "ref"),
                                         (data.fine, ":", COLOR_FINE, "ref-fine")):
            eq = _equilibrium(run)
            if eq is not None:
                plotted = True
                ax.plot(eq[0], eq[1]["Potential"], linestyle=style, color=color, label=label)
        if not plotted:
            _empty(ax)
            return
        ax.set_xlabel("$x$ ($\\mu$m)")
        ax.set_ylabel("$\\psi$ (V)")
        ax.set_title("equilibrium")
        ax.grid(True, **GRID)
        _legend(ax)

    return _render(draw)


def equilibrium_carriers(data: FigureData) -> bytes:
    """(5) 열평형 n·p 로그."""

    def draw(ax: Axes) -> None:
        eq = _equilibrium(data.primary)
        if eq is None:
            _empty(ax)
            return
        ax.plot(eq[0], eq[1]["Electrons"], color=COLOR_DEVSIM, label="$n$")
        ax.plot(eq[0], eq[1]["Holes"], color=COLOR_REF, linestyle="--", label="$p$")
        ax.set_yscale("log")
        ax.set_xlabel("$x$ ($\\mu$m)")
        ax.set_ylabel("$n,\\ p$ (cm$^{-3}$)")
        ax.set_title("equilibrium")
        ax.grid(True, **GRID)
        _legend(ax)

    return _render(draw)


# 수렴 기록 --------------------------------------------------------------------------------


def _converged_totals(log: dict[str, np.ndarray]) -> np.ndarray:
    """요청 점에 수렴한 시도의 총계 행 번호."""
    return np.flatnonzero((log["region"] == "") & (log["point"] >= 0) & log["converged"])


def newton_iterations(data: FigureData) -> bytes:
    """(6) 점별 Newton 반복 수(primary)."""

    def draw(ax: Axes) -> None:
        log = data.primary.solver_log()
        rows = _converged_totals(log)
        if len(rows) == 0:
            _empty(ax)
            return
        for name in dict.fromkeys(log["sweep"][rows]):
            sel = rows[log["sweep"][rows] == name]
            ax.plot(log["point"][sel], log["iterations"][sel], marker="o", markersize=2.5, label=str(name))
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_xlabel("point")
        ax.set_ylabel("Newton iterations")
        ax.grid(True, **GRID)
        _legend(ax, above=True)

    return _render(draw)


def final_rel_error(data: FigureData) -> bytes:
    """(7) 점별 마지막 반복의 rel_error(영역·방정식 중 최댓값, primary), 로그."""

    def draw(ax: Axes) -> None:
        log = data.primary.solver_log()
        rows = _converged_totals(log)
        worst: dict[tuple[str, int], float] = {}
        for r in np.flatnonzero(log["region"] != ""):
            value = float(log["rel_error"][r])
            if np.isfinite(value) and value > 0:
                key = (str(log["sweep"][r]), int(log["attempt"][r]))
                worst[key] = max(worst.get(key, 0.0), value)
        drawn = False
        for name in dict.fromkeys(log["sweep"][rows]):
            sel = [r for r in rows if log["sweep"][r] == name and (str(name), int(log["attempt"][r])) in worst]
            if sel:
                drawn = True
                ax.plot(log["point"][sel], [worst[(str(name), int(log["attempt"][r]))] for r in sel],
                        marker="o", markersize=2.5, label=str(name))
        if not drawn:
            _empty(ax)
            return
        ax.set_yscale("log")
        ax.set_xlabel("point")
        ax.set_ylabel("last rel_error")
        ax.grid(True, **GRID)
        _legend(ax)

    return _render(draw)


# 리포트가 싣는 순서
FIGURES: tuple[Callable[[FigureData], bytes], ...] = (
    forward_iv, reverse_iv, relative_error, equilibrium_potential, equilibrium_carriers,
    newton_iterations, final_rel_error,
)
