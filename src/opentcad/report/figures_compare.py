"""모델 비교 리포트 그림(SVG 바이트): 켬·끔 겹친 곡선과 점별 Newton 반복 수(계획 B-15). 폭 비교 배치는 같은 겹친 곡선(I_3D와 W·I_2D)과
점별 상대 오차 e_k 대 V_g(허용선)를 쓴다.

figures_batch.py와 같은 RC·색 토큰·`_render`(ASCII 마이너스)를 써서 같은 입력이면 바이트가 같고, 그림 안 글자는 ASCII(와 mathtext)뿐이다.
값은 `batch.py`가 결과 파일에서 읽어 `Curve`·`PointCounts`로 넘긴다. 여기서는 읽거나 계산하지 않는다.
곡선이 하나도 없는 그림은 "no data"로 비우고 한글 까닭은 HTML이 그림 아래에 보인다.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from matplotlib.axes import Axes
from matplotlib.ticker import MaxNLocator

from opentcad.report.figures import COLOR_DEVSIM, COLOR_FINE, COLOR_LIMIT, COLOR_REF, GRID, _empty, _legend
from opentcad.report.figures_batch import _render


@dataclass(frozen=True)
class Curve:
    """곡선 하나(x, y 같은 길이 배열)."""

    x: np.ndarray
    y: np.ndarray


@dataclass(frozen=True)
class PointCounts:
    """요청 점마다의 Newton 기록: 점 번호, 마지막 시도의 반복 수, 그 점의 시도 수."""

    point: np.ndarray
    iterations: np.ndarray
    attempts: np.ndarray


# 끔은 점 있는 실선, 켬은 x 있는 파선이라 겹쳐도 둘 다 보인다(색만으로 구분하지 않는다).
OFF_STYLE = {"label": "off", "marker": "o", "markersize": 3, "linestyle": "-", "color": COLOR_REF}
ON_STYLE = {"label": "on", "marker": "x", "markersize": 4, "linestyle": "--", "color": COLOR_DEVSIM}


def overlay(off: Curve | None, on: Curve | None, *, xlabel: str, ylabel: str, title: str, log_y: bool = False,
            labels: tuple[str, str] = ("off", "on")) -> bytes:
    """끔·켬 곡선을 한 축에 겹쳐 그린다. log_y이면 |y|를 그리고 0은 뺀다. 둘 다 없으면 "no data"다.

    labels는 범례 이름(첫째 곡선, 둘째 곡선)이다. 폭 비교는 ("3D", "W x 2D")를 넘긴다. 기본값이면 모델 비교 그림 바이트가 그대로다.
    """

    def draw(ax: Axes) -> None:
        drawn = False
        for curve, style, label in ((off, OFF_STYLE, labels[0]), (on, ON_STYLE, labels[1])):
            if curve is None:
                continue
            y = np.abs(curve.y) if log_y else curve.y
            keep = np.isfinite(y) & (y != 0 if log_y else True)
            if keep.any():
                ax.plot(curve.x[keep], y[keep], **{**style, "label": label})
                drawn = True
        if not drawn:
            _empty(ax)
            return
        if log_y:
            ax.set_yscale("log")
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=9)
        ax.grid(True, **GRID)
        _legend(ax)

    return _render(draw)


# 점별 오차 그림의 전극 계열(순서대로 색·표지를 돌려 쓴다).
ERROR_STYLES = (
    {"marker": "o", "markersize": 3, "linestyle": "-", "color": COLOR_DEVSIM},
    {"marker": "x", "markersize": 4, "linestyle": "--", "color": COLOR_REF},
    {"marker": "s", "markersize": 3, "linestyle": ":", "color": COLOR_FINE},
)


def pointwise_error(series: dict[str, Curve], *, limit: float, xlabel: str) -> bytes:
    """전극마다 점별 상대 오차 e_k(로그 축)와 허용선 limit. e_k = 0인 점은 로그 축에 없어 뺀다. 그릴 점이 없으면 "no data"다."""

    def draw(ax: Axes) -> None:
        drawn = False
        for i, (name, curve) in enumerate(series.items()):
            keep = np.isfinite(curve.y) & (curve.y > 0)
            if keep.any():
                ax.plot(curve.x[keep], curve.y[keep], label=name, **ERROR_STYLES[i % len(ERROR_STYLES)])
                drawn = True
        if not drawn:
            _empty(ax)
            return
        ax.axhline(limit, color=COLOR_LIMIT, linestyle="-.", linewidth=1.0, label=f"limit {limit:g}")
        ax.set_yscale("log")
        ax.set_xlabel(xlabel)
        ax.set_ylabel("$e_k$")
        ax.grid(True, **GRID)
        _legend(ax, above=True)

    return _render(draw)


def iterations(off: PointCounts | None, on: PointCounts | None) -> bytes:
    """점별 마지막 시도의 Newton 반복 수. 시도가 둘 이상이었던 점은 속 빈 원으로 겹쳐 표시한다."""

    def draw(ax: Axes) -> None:
        drawn = False
        for counts, style in ((off, OFF_STYLE), (on, ON_STYLE)):
            if counts is None or len(counts.point) == 0:
                continue
            drawn = True
            ax.plot(counts.point, counts.iterations, **style)
            retried = counts.attempts > 1
            if retried.any():
                ax.plot(counts.point[retried], counts.iterations[retried], linestyle="none", marker="o", markersize=7,
                        markerfacecolor="none", color=style["color"], label="attempts > 1")
        if not drawn:
            _empty(ax)
            return
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_xlabel("point")
        ax.set_ylabel("Newton iterations")
        ax.grid(True, **GRID)
        _legend(ax, above=True)

    return _render(draw)
