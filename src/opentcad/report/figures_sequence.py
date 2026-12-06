"""동작 시퀀스 리포트 그림 둘(SVG 바이트): V_th–log t와 FN 그림. pyplot 없이 figures._render를 쓴다.

입력은 run.json의 시퀀스 항목(ops·model), extract.json `sequences` 값(체크포인트 V_th), seq.csv 걸음 시계열뿐이고 devsim을 import하지 않는다.
같은 입력이면 바이트가 같다(figures.RC의 hashsalt·날짜 메타데이터 제거·글자는 path). 그림 안 글자는 ASCII와 mathtext만 쓴다.
FN 그림은 physics/fn_tunneling.md 식 F1: ln(|I|/E^2) = ln(η·2π r_a L·A) − B/E이므로 x = 1/E에서 기울기가 −B인 직선이다.
"""

from __future__ import annotations

import numpy as np
from matplotlib.axes import Axes

from opentcad.report.figures import COLOR_DEVSIM, COLOR_LIMIT, GRID, LEGEND, _empty, _render

# op마다 색과 표식(색만으로 구분하지 않는다)
OP_STYLES = {
    "program": ("#c2571a", "o"),
    "erase": ("#1b4f8a", "s"),
    "retain": ("#2d7d46", "^"),
}


def op_vth_series(ops: list[dict], checkpoints: list[dict]) -> list[dict]:
    """op마다의 (t, V_th) 점. read가 아닌 op의 decade 체크포인트는 (t_op, V_th), op 끝은 바로 뒤 read op의 체크포인트(t = op의 t)다.
    V_th가 없는 체크포인트(error)는 뺀다. 점이 없는 op는 목록에 없다."""
    series = []
    for k, op in enumerate(ops):
        if op["op"] == "read":
            continue
        points = [(c["t_op"], c["vth"]["value"]) for c in checkpoints
                  if c["op_index"] == k and c["t_op"] is not None and "value" in c["vth"]]
        points += [(op["t"], c["vth"]["value"]) for c in checkpoints
                   if c["op_index"] == k + 1 and ops[k + 1]["op"] == "read" and "value" in c["vth"]]
        if points:
            series.append({"op_index": k, "op": op["op"], "points": sorted(points)})
    return series


def vth_time_figure(ops: list[dict], checkpoints: list[dict], vth0: float | None) -> bytes:
    """V_th(V)–t(s, 로그). op마다 선과 체크포인트 점, V_th0는 점선이다."""
    series = op_vth_series(ops, checkpoints)

    def draw(ax: Axes) -> None:
        if not series:
            _empty(ax)
            return
        if vth0 is not None:
            ax.axhline(vth0, color=COLOR_LIMIT, linestyle=":", label="$V_{th0}$")
        for item in series:
            color, marker = OP_STYLES[item["op"]]
            t, v = zip(*item["points"], strict=True)
            ax.plot(t, v, color=color, marker=marker, markersize=4, label=f"op{item['op_index']} {item['op']}")
        ax.set_xscale("log")
        ax.set_xlabel("t in op [s]")
        ax.set_ylabel("$V_{th}$ [V]")
        ax.grid(**GRID)
        ax.legend(**LEGEND)

    return _render(draw)


def fn_figure(e_center: np.ndarray, i_total: np.ndarray, b: float) -> bytes:
    """ln(|I|/E^2)–1/E (program 걸음). 기울기 −B 선은 점의 평균을 지난다(식 F1). 쓸 걸음(E·I가 0이 아닌)이 없으면 빈 그림이다."""
    e, i = np.abs(np.asarray(e_center, dtype=float)), np.abs(np.asarray(i_total, dtype=float))
    keep = (e > 0) & (i > 0)
    x, y = 1.0 / e[keep], np.log(i[keep] / e[keep] ** 2)

    def draw(ax: Axes) -> None:
        if not len(x):
            _empty(ax)
            return
        ax.plot(x, y, color=COLOR_DEVSIM, marker="o", markersize=3, linestyle="none", label="steps")
        span = np.array([x.min(), x.max()])
        ax.plot(span, y.mean() - b * (span - x.mean()), color=COLOR_LIMIT, linestyle="--", label="slope $-B$")
        ax.set_xlabel("1/E [cm/V]")
        ax.set_ylabel("ln(|I|/$E^2$)")
        ax.grid(**GRID)
        ax.legend(**LEGEND)

    return _render(draw)
