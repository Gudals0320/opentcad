"""MOSFET 리포트 그림 9개(3D는 11개, SVG 바이트). figures.py와 같은 RC·FIGSIZE·색 토큰을 쓰고 devsim을 import하지 않는다.

입력은 결과 파일을 읽은 Run과 추출 단계가 쓴 extract.json(형식은 results/format.md)이다. 선형 게이트 스윕(D-15)의 고정
바이어스 행으로 I_d–V_g·g_m을 그리고, 단면 맵은 점 0과 k*(D-11)의 저장 필드를 쓴다.
k*는 다시 구하지 않고 기록된 값만 쓴다(extract.json mu_ext.point, 없으면 run.json의 field_points·diagnostics.field_point). 그릴 수 없는 그림은 "no data"로
비우고(그림 안 글자는 ASCII·mathtext뿐) 한글 까닭은 `notes`에 담아 HTML이 그림 아래에 보인다.
추출값·카드 판정은 계산하지 않는다(extract.json과 verify.json에서 읽기만 한다).

3D 실행(dimension 3)은 사면체 메쉬를 노드 층에서 잘라 그린다: 맵 넷은 z = W/2에 가장 가까운 층의 x–y 단면이고, 맵 둘
(`map_*_cross_kstar`)은 게이트 산화막 x 구간 가운데에 가장 가까운 x 층의 y–z 단면이다. 1D·2D 그림은 그대로다.

원통 실행(run.json device.coordinates cylindrical)은 단면 맵의 축 라벨이 r·z다. 고정 전하 영역이 있는 실행(mesh.npz
`FixedCharge`)은 맵 넷 뒤에 고정 전하 단면 맵 하나를 더한다. 직교·전하 없는 실행의 그림 목록과 바이트는 그대로다.

스트링 실행(run.json device.cells)은 r–z 단면 맵마다 WL gate 구간(`wl_marks`)을 gate r 위치의 선분으로 겹쳐 그리고 선택 WL은
색이 다르다. cells가 없는 실행의 그림 바이트는 그대로다.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from matplotlib.axes import Axes
from matplotlib.colors import Normalize
from matplotlib.tri import Triangulation

from opentcad.report.figures import (
    COLOR_DEVSIM,
    COLOR_LIMIT,
    COLOR_REF,
    GRID,
    UM_PER_CM,
    _empty,
    _legend,
    _render,
    final_rel_error,
    newton_iterations,
)
from opentcad.results import Fields, ResultsError, Run, extraction
from opentcad.results.reader import Region
from opentcad.verify.compare import FLOOR_FACTOR

EXTRACT_FILE = "extract.json"
MAP_DPI = 200  # 맵의 래스터 해상도(그림 폭 4 inch)
NO_LINEAR_SWEEP = "선형 게이트 스윕 없음"
READ_NO_CURVE = "읽기 실행은 스윕 곡선이 없다"
NO_POINTS = "선형 게이트 스윕에 고정 바이어스 점이 없다"
LOG_FLOOR = 1e-30  # log10 전자 농도 아래쪽 자름(양수 보장)
CMAP = "viridis"
NOT_TETRAHEDRAL = "3D 메쉬가 아니다(coords (N, 3)과 elements (M, 4) 사면체가 있어야 한다)"
NO_SECTION_FACES = "단면 층에 놓인 사면체 면이 없다"
NO_GATE_REGION = "3D 채널 가로 단면에는 메쉬에 있는 run.json device.gate_region이 필요하다"
_TET_FACES = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
_AXIS_NAMES = "xyz"
WL_LINEWIDTH = 4.0  # 맵 가장자리(gate r)에 겹치는 WL 선분의 굵기(pt)


@dataclass(frozen=True)
class Section:
    """3D 메쉬를 좌표축 하나에 수직인 노드 층에서 자른 단면."""

    axis: int  # 단면에 수직인 축(0: x, 2: z)
    value: float  # 그 층의 좌표(cm)
    n_layers: int  # 그 축 방향 노드 층 수
    triangles: dict[str, np.ndarray]  # 영역 이름 -> (T, 3) 영역 안 노드 번호


def section_triangles(region: Region, axis: int, value: float) -> np.ndarray:
    """사면체의 면 중 세 노드가 모두 coords[:, axis] == value인 면. 노드 번호를 정렬하고 중복을 없애 결정적이다."""
    on = region.coords[:, axis] == value
    faces = np.concatenate([region.elements[:, face] for face in _TET_FACES])
    return np.unique(np.sort(faces[on[faces].all(axis=1)], axis=1), axis=0)


def _section(run: Run, axis: int, target: float) -> Section:
    regions = run.mesh.regions
    layers = np.unique(np.concatenate([r.coords[:, axis] for r in regions.values()]))
    value = float(layers[np.argmin(np.abs(layers - target))])  # 거리가 같으면 작은 쪽(argmin은 첫 최솟값)
    return Section(axis, value, len(layers), {name: section_triangles(r, axis, value) for name, r in regions.items()})


def z_section(run: Run) -> Section:
    """z = W/2(3D 상자 모드는 run.json device.center의 z)에 가장 가까운 노드 층의 x–y 단면."""
    if "center" in run.device:
        return _section(run, 2, run.device["center"][2])
    return _section(run, 2, 0.5 * run.device["W"])


def cross_section(run: Run) -> Section:
    """게이트 산화막 x 구간 가운데(3D 상자 모드는 device.center의 x)에 가장 가까운 x 층의 y–z 단면(채널을 가로지른다)."""
    if "center" in run.device:
        return _section(run, 0, run.device["center"][0])
    x = run.mesh.regions[run.device["gate_region"]].coords[:, 0]
    return _section(run, 0, 0.5 * (float(x.min()) + float(x.max())))


@dataclass
class MosfetFigureData:
    """그림에 쓰는 값. 선형 게이트 스윕이 없으면 sweep이 None이고 vg·i_d·points는 비어 있다."""

    primary: Run
    extract: dict | None
    sweep: str | None
    vg: np.ndarray
    i_d: np.ndarray
    points: np.ndarray  # vg·i_d 행의 point 번호
    kstar: int | None  # k*의 point 번호(extract.json mu_ext.point)
    fields0: Fields | None  # 점 0의 필드
    fields_k: Fields | None  # 점 k*의 필드
    notes: dict[str, str] = field(default_factory=dict)  # 그림 함수 이름 -> 비운 까닭(한글)
    kstar_reason: str | None = None  # k*가 없을 때 그 까닭(표에 보인다)
    section_z: Section | None = None  # 3D만: 맵 넷의 x–y 단면
    section_x: Section | None = None  # 3D만: 채널 가로 맵 둘의 y–z 단면

    @property
    def is_read(self) -> bool:
        """게이트 스윕 없이 읽기 항목(format.md "셀 읽기(read)")이나 동작 시퀀스 항목만 있는 실행: 곡선·k* 그림(`CURVE_FIGURES`)이
        없다(둘 다 점 0 뒤에는 읽기 평가점만 있고 필드는 점 0뿐이다)."""
        return self.sweep is None and _has_read(self.primary.meta)

    @classmethod
    def from_run(cls, primary: Run) -> MosfetFigureData:
        meta = primary.meta
        path = primary.path / EXTRACT_FILE
        extract = extraction.load_extraction(primary.path) if path.is_file() else None
        sweep = extraction.linear_gate_sweep(meta)
        notes: dict[str, str] = {}
        empty = np.array([])
        vg = i_d = empty
        points = np.array([], dtype=np.int64)
        kstar = None
        kstar_reason = None
        fields_k = None
        is_3d = meta["dimension"] == 3
        kstar_figures = _KSTAR_FIGURES + (_CROSS_FIGURES if is_3d else ())
        if sweep is None:
            reason = READ_NO_CURVE if _has_read(meta) else NO_LINEAR_SWEEP
            for name in _LINEAR_FIGURES + kstar_figures:
                notes[name] = reason
        else:
            roles = primary.device["roles"]
            decl = next(s for s in meta["sweeps"] if s["name"] == sweep)
            columns = primary.sweeps[sweep].columns
            rows = extraction.fixed_bias_rows(columns, decl.get("bias") or {})
            vg, i_d, points = columns[f"V_{roles['gate']}"][rows], columns[f"I_{roles['drain']}"][rows], columns["point"][rows]
            if len(points) == 0:
                for name in _LINEAR_FIGURES:
                    notes[name] = NO_POINTS
            kstar, reason = _recorded_kstar(meta, decl, _entry(extract, sweep, "mu_ext"))
            if kstar is None:
                kstar_reason = reason
            else:
                fields_k, reason = _load(primary, sweep, kstar)
            if reason:
                for name in kstar_figures:
                    notes[name] = reason
        base_sweep = sweep or meta["sweeps"][0]["name"]
        fields0, why = _load(primary, base_sweep, 0)
        if why:
            for name in _EQ_FIGURES:
                notes[name] = why
        section_z = section_x = None
        tetrahedral = is_3d and all(r.coords.shape[1] == 3 and r.elements.ndim == 2 and r.elements.shape[1] == 4
                                    for r in primary.mesh.regions.values())
        if tetrahedral:
            section_z = z_section(primary)
            section_x = cross_section(primary) if primary.device.get("gate_region") in primary.mesh.regions else None
        # 필드 파일은 읽히지만 그림이 요구하는 양이 없는 경우: 그 그림만 비운다
        for name, fields, quantity in _MAP_QUANTITIES + (_CROSS_QUANTITIES if is_3d else ()):
            if tetrahedral and name in _CROSS_FIGURES and section_x is None:  # gate_region이 없거나 메쉬에 없어 단면을 못 잡는다
                notes.setdefault(name, NO_GATE_REGION)
                continue
            fields = {"fields0": fields0, "fields_k": fields_k}[fields]
            if fields is None:
                continue
            regions = [rname for rname, values in fields.node.items() if quantity in values]
            if not regions:
                notes[name] = f"필드에 {quantity}가 없다"
            elif is_3d and not tetrahedral:
                notes[name] = NOT_TETRAHEDRAL
            elif is_3d:
                section = section_x if name in _CROSS_FIGURES else section_z
                if not any(len(section.triangles[rname]) for rname in regions):
                    notes[name] = NO_SECTION_FACES
        return cls(primary, extract, sweep, vg, i_d, points, kstar, fields0, fields_k, notes, kstar_reason,
                   section_z, section_x)

    def entry(self, key: str) -> dict | None:
        """선형 스윕의 추출 항목(vth·ss·mu_ext·vth_max_gm). 없거나 못 구했으면(`error`) None."""
        value = _entry(self.extract, self.sweep, key)
        return None if value is None or "error" in value else value

    @property
    def unit(self) -> str:
        return self.primary.meta["units"]["terminal_current"]


def _has_read(meta: dict) -> bool:
    """읽기 항목이나 동작 시퀀스 항목(읽기 평가점을 iv.csv에 쓴다)이 있는가."""
    return any("read" in s or "sequence" in s for s in meta["sweeps"])


def _entry(extract: dict | None, sweep: str | None, key: str) -> dict | None:
    if extract is None or sweep is None:
        return None
    return ((extract.get("sweeps") or {}).get(sweep) or {}).get(key)


def _recorded_kstar(meta: dict, decl: dict, mu: dict | None) -> tuple[int | None, str | None]:
    """기록된 k*(D-11)와 없을 때의 까닭. 러너가 k*를 못 정했거나 그 점에 닿기 전에 멈췄으면(diagnostics.field_point)
    k*의 필드는 저장되지 않았으니 다른 점으로 바꿔 짚지 않는다."""
    stored = decl["field_points"]  # 보통 [0, k*, 마지막 점]
    unreached = (meta.get("diagnostics") or {}).get("field_point")
    if unreached is not None and unreached.get("sweep") != decl["name"]:
        unreached = None
    if mu is not None and "error" not in mu:
        kstar = int(mu["point"])
    elif unreached is None and len(stored) > 1:
        kstar = int(stored[1])
    else:
        kstar = None
    if unreached is not None and kstar not in stored:
        return None, unreached["reason"]
    if kstar is None:
        return None, "run.json에 k*의 필드가 기록되지 않았다"
    return kstar, None


def _load(run: Run, sweep: str, point: int) -> tuple[Fields | None, str | None]:
    try:
        return run.fields(sweep, point), None
    except ResultsError as exc:
        return None, f"점 {point}의 필드를 읽을 수 없다: {exc.reason}"


# I_d-V_g ----------------------------------------------------------------------------------


def _vg_axes(ax: Axes) -> None:
    ax.set_xlabel("$V_g$ (V)")
    ax.grid(True, **GRID)


def id_vg_log(data: MosfetFigureData) -> bytes:
    """(1) |I_d|–V_g 로그. SS 구간 점, I_crit·V_th, I_floor·1000 I_floor."""

    def draw(ax: Axes) -> None:
        if "id_vg_log" in data.notes:
            _empty(ax)
            return
        keep = data.i_d != 0  # 로그 축에는 0만 못 그린다. 음수 표본은 절댓값으로 그린다
        mag = np.abs(data.i_d)
        ax.plot(data.vg[keep], mag[keep], color=COLOR_DEVSIM, label="$I_d$")
        ss = data.entry("ss")
        if ss is not None:
            sel = keep & np.isin(data.points, ss["points"])
            ax.plot(data.vg[sel], mag[sel], linestyle="none", marker="o", markersize=4, color=COLOR_DEVSIM,
                    label="SS window")
        extract = data.extract or {}
        i_crit = extract.get("i_crit") or extraction.critical_current(data.primary.device["L"], data.primary.device["W"])
        ax.axhline(i_crit, color=COLOR_LIMIT, linestyle="--", linewidth=0.8, label="$I_{crit}$")
        vth = data.entry("vth")
        if vth is not None:
            ax.axvline(vth["value"], color=COLOR_REF, linewidth=0.8, label="$V_{th}$")
        floor = extract.get("i_floor") or 0.0
        if floor > 0:
            ax.axhline(floor, color=COLOR_LIMIT, linestyle=":", linewidth=0.8, label="$I_{floor}$")
            ax.axhline(FLOOR_FACTOR * floor, color=COLOR_LIMIT, linestyle=":", linewidth=0.8,
                       label=f"${FLOOR_FACTOR:.0f}\\,I_{{floor}}$")
        ax.set_yscale("log")
        _vg_axes(ax)
        ax.set_ylabel(f"$|I_d|$ ({data.unit})")
        _legend(ax)

    return _render(draw)


def _kstar_row(data: MosfetFigureData) -> int | None:
    rows = np.flatnonzero(data.points == data.kstar) if data.kstar is not None else []
    return int(rows[0]) if len(rows) else None


def id_vg_linear(data: MosfetFigureData) -> bytes:
    """(2) I_d–V_g 선형. V_th + 1 V 점(k*)에 표식."""

    def draw(ax: Axes) -> None:
        if "id_vg_linear" in data.notes:
            _empty(ax)
            return
        ax.plot(data.vg, data.i_d, color=COLOR_DEVSIM, label="$I_d$")
        k = _kstar_row(data)
        if k is not None:
            ax.plot(data.vg[k], data.i_d[k], linestyle="none", marker="x", markersize=7, color=COLOR_REF,
                    label="$V_{th}$ + 1 V")
        _vg_axes(ax)
        ax.set_ylabel(f"$I_d$ ({data.unit})")
        _legend(ax)

    return _render(draw)


def gm_vg(data: MosfetFigureData) -> bytes:
    """(3) g_m–V_g. 인접 두 점의 중앙 차분(extraction.gm_mobility와 같은 정의), k*에 표식."""

    def draw(ax: Axes) -> None:
        if "gm_vg" in data.notes or len(data.vg) < 3:
            _empty(ax)
            return
        v, i = data.vg, data.i_d
        gm = (i[2:] - i[:-2]) / (v[2:] - v[:-2])
        ax.plot(v[1:-1], gm, color=COLOR_DEVSIM, label="$g_m$")
        k = _kstar_row(data)
        if k is not None and 1 <= k <= len(v) - 2:
            ax.plot(v[k], gm[k - 1], linestyle="none", marker="x", markersize=7, color=COLOR_REF, label="$k^*$")
        _vg_axes(ax)
        ax.set_ylabel(f"$g_m$ ({data.unit.replace('A', 'S', 1)})")  # A/cm -> S/cm(2D), A -> S(3D)
        _legend(ax)

    return _render(draw)


# 단면 맵 ----------------------------------------------------------------------------------


def _wl_contacts(run: Run) -> list[tuple[dict, bool]]:
    """스트링 실행의 WL 전극(run.json structure.contacts 항목)과 선택 WL인가, device.cells 순서. 스트링이 아니면 빈 목록."""
    device = run.device
    cells = device.get("cells")
    if not cells:
        return []
    contacts = {contact["name"]: contact for contact in run.meta["structure"]["contacts"]}
    return [(contacts[name], name == device["cell"]) for name in cells]


def wl_marks(run: Run) -> list[tuple[float, float, bool]]:
    """스트링 실행의 WL마다 gate z 구간 (y0, y1, 선택 WL인가)(cm, device.cells 순서). 스트링이 아니면 빈 목록."""
    return [(float(contact["y"][0]), float(contact["y"][1]), selected) for contact, selected in _wl_contacts(run)]


def _draw_wl(ax: Axes, run: Run) -> None:
    """WL gate 구간을 gate r 위치의 세로 선분으로 겹친다(선택 WL은 다른 색). 축 범위는 바꾸지 않는다.

    gate r이 그린 r 범위 밖인 맵(반도체만 그리는 전자 농도 맵)은 가까운 가장자리에 그린다(축 밖 선분은 그림 배치를 무너뜨린다).
    """
    labels = {True: "selected WL", False: "WL"}
    low, high = sorted(ax.get_xlim())
    for contact, selected in _wl_contacts(run):
        r = min(max(float(contact["x"]) * UM_PER_CM, low), high)
        ax.plot([r, r], [float(y) * UM_PER_CM for y in contact["y"]], color=COLOR_REF if selected else COLOR_LIMIT, linewidth=WL_LINEWIDTH,
                solid_capstyle="butt", clip_on=False, scalex=False, scaley=False, label=labels[selected])
    _legend(ax)


def _map(data: MosfetFigureData, values: dict[str, np.ndarray], *, log: bool, title: str, label: str,
         section: Section | None = None) -> bytes:
    """values는 영역 이름 -> 노드 값이다. section이 없으면 2D 메쉬 전체를, 있으면 그 단면의 삼각형만 그린다.

    가로축은 단면 안의 x 또는 z, 세로축은 y다. 원통 실행은 같은 좌표를 r·z로 적는다(x = r, y = z).
    """
    run, device = data.primary, data.primary.device
    across = 2 if section is not None and section.axis == 0 else 0  # 가로축 좌표
    horizontal, vertical = ("r", "z") if device.get("coordinates") == "cylindrical" else (_AXIS_NAMES[across], "y")

    def draw(ax: Axes) -> None:
        parts = [(run.mesh.regions[name], value) for name, value in values.items()]
        if section is not None:
            parts = [(region, v) for region, v in parts if len(section.triangles[region.name])]
        triangles = [region.elements if section is None else section.triangles[region.name] for region, _ in parts]
        colors = [np.log10(np.clip(v, LOG_FLOOR, None)) if log else v for _, v in parts]
        # 색 범위: 2D는 영역 전체, 3D는 단면에 놓인 노드만
        shown = colors if section is None else [c[np.unique(t)] for c, t in zip(colors, triangles, strict=True)]
        norm = Normalize(min(float(c.min()) for c in shown), max(float(c.max()) for c in shown))
        for (region, _), color, elements in zip(parts, colors, triangles, strict=True):
            tri = Triangulation(region.coords[:, across] * UM_PER_CM, region.coords[:, 1] * UM_PER_CM, elements)
            mappable = ax.tripcolor(tri, color, shading="gouraud", norm=norm, cmap=CMAP, rasterized=True)
        x = np.concatenate([r.coords[:, across] for r, _ in parts]) * UM_PER_CM
        ax.set_xlim(float(x.min()), float(x.max()))
        if device["x_j"] is None:  # 3D 상자 모드: 접합 깊이가 없어 그린 영역의 y 범위
            y = np.concatenate([r.coords[:, 1] for r, _ in parts]) * UM_PER_CM
            ax.set_ylim(float(y.max()), float(y.min()))
        else:
            ax.set_ylim(2.0 * device["x_j"] * UM_PER_CM, -device["t_ox"] * UM_PER_CM)  # y는 아래로 증가
        if section is None and device.get("cells"):
            _draw_wl(ax, run)
        ax.set_xlabel(f"${horizontal}$ ($\\mu$m)")
        ax.set_ylabel(f"${vertical}$ ($\\mu$m)")
        ax.set_title(title)
        ax.figure.colorbar(mappable, ax=ax, label=label)

    return _render(draw, dpi=MAP_DPI)


def _map_title(fields: Fields, gate: str, symbol: str, name: str) -> str:
    return f"{symbol}, {name} ($V_g$ = {fields.meta['bias'][gate]:.3g} V)"


def _eq_or_empty(data: MosfetFigureData, key: str, *, fields: Fields | None, quantity: str, log: bool, symbol: str,
                 name: str, label: str) -> bytes:
    if key in data.notes or fields is None:
        return _render(_empty)
    gate = data.primary.device["roles"]["gate"]
    title = _map_title(fields, gate, symbol, name)
    section = data.section_x if key in _CROSS_FIGURES else data.section_z
    if section is not None:  # 3D: 단면의 자리를 제목 둘째 줄에 적는다
        title += f"\n{_AXIS_NAMES[section.axis]} = {section.value * UM_PER_CM:.3g} um"
    values = {region: node[quantity] for region, node in fields.node.items() if quantity in node}
    return _map(data, values, log=log, title=title, label=label, section=section)


_PSI = "$\\psi$ (V)"
_LOG_N = "$\\log_{10}\\,n$ (cm$^{-3}$)"


def map_potential_eq(data: MosfetFigureData) -> bytes:
    """(4) 점 0의 전위(Si + 산화막)."""
    return _eq_or_empty(data, "map_potential_eq", fields=data.fields0, quantity="Potential", log=False, symbol="$\\psi$",
                        name="point 0", label=_PSI)


def map_potential_kstar(data: MosfetFigureData) -> bytes:
    """(5) 점 k*의 전위(Si + 산화막)."""
    return _eq_or_empty(data, "map_potential_kstar", fields=data.fields_k, quantity="Potential", log=False,
                        symbol="$\\psi$", name="$k^*$", label=_PSI)


def map_electrons_eq(data: MosfetFigureData) -> bytes:
    """(6) 점 0의 log10 전자 농도(Si)."""
    return _eq_or_empty(data, "map_electrons_eq", fields=data.fields0, quantity="Electrons", log=True, symbol="$\\log_{10}\\,n$",
                        name="point 0", label=_LOG_N)


def map_electrons_kstar(data: MosfetFigureData) -> bytes:
    """(7) 점 k*의 log10 전자 농도(Si)."""
    return _eq_or_empty(data, "map_electrons_kstar", fields=data.fields_k, quantity="Electrons", log=True,
                        symbol="$\\log_{10}\\,n$", name="$k^*$", label=_LOG_N)


def map_potential_cross_kstar(data: MosfetFigureData) -> bytes:
    """(3D) 점 k*의 전위, 채널을 가로지르는 y–z 단면(Si + 산화막)."""
    return _eq_or_empty(data, "map_potential_cross_kstar", fields=data.fields_k, quantity="Potential", log=False,
                        symbol="$\\psi$", name="$k^*$", label=_PSI)


def map_electrons_cross_kstar(data: MosfetFigureData) -> bytes:
    """(3D) 점 k*의 log10 전자 농도, 채널을 가로지르는 y–z 단면(Si)."""
    return _eq_or_empty(data, "map_electrons_cross_kstar", fields=data.fields_k, quantity="Electrons", log=True,
                        symbol="$\\log_{10}\\,n$", name="$k^*$", label=_LOG_N)


def map_fixed_charge(data: MosfetFigureData) -> bytes:
    """(고정 전하 실행) mesh.npz `FixedCharge`(노드 고정 전하 농도, fixed_charge.md 식 3) 단면 맵. 전하 상자 밖과 다른 영역은 0이다."""
    values = {name: np.zeros(len(region.coords)) if region.fixed_charge is None else region.fixed_charge
              for name, region in data.primary.mesh.regions.items()}
    return _map(data, values, log=False, title="fixed charge", label="$\\rho_f/q$ (cm$^{-3}$)")


_LINEAR_FIGURES = ("id_vg_log", "id_vg_linear", "gm_vg")
_CROSS_FIGURES = ("map_potential_cross_kstar", "map_electrons_cross_kstar")  # 3D에만 있다
_CROSS_QUANTITIES = (
    ("map_potential_cross_kstar", "fields_k", "Potential"), ("map_electrons_cross_kstar", "fields_k", "Electrons"),
)
_KSTAR_FIGURES = ("map_potential_kstar", "map_electrons_kstar")
_EQ_FIGURES = ("map_potential_eq", "map_electrons_eq")
# 읽기 실행(MosfetFigureData.is_read) 리포트가 빼는 그림: 게이트 스윕 곡선과 k* 필드 맵(필드는 점 0만 있다)
CURVE_FIGURES = _LINEAR_FIGURES + _KSTAR_FIGURES + _CROSS_FIGURES
# (그림 함수 이름, 필드 속성 이름, 필요한 양)
_MAP_QUANTITIES = (
    ("map_potential_eq", "fields0", "Potential"), ("map_potential_kstar", "fields_k", "Potential"),
    ("map_electrons_eq", "fields0", "Electrons"), ("map_electrons_kstar", "fields_k", "Electrons"),
)

# 리포트가 싣는 순서. (8)·(9)는 primary만 쓰므로 다이오드 그림 함수를 그대로 부른다.
MOSFET_FIGURES: tuple[Callable[[MosfetFigureData], bytes], ...] = (
    id_vg_log, id_vg_linear, gm_vg, map_potential_eq, map_potential_kstar, map_electrons_eq, map_electrons_kstar,
    newton_iterations, final_rel_error,
)

# (alt, figcaption) 순서는 MOSFET_FIGURES와 같다.
MOSFET_CAPTIONS = (
    ("|I_d|–V_g 로그 그래프",
     "선형 게이트 스윕의 |I_d|–V_g(로그). 채운 점은 SS 구간, 파선은 I_crit, 세로선은 V_th, 점선은 I_floor와 1000·I_floor."),
    ("I_d–V_g 선형 그래프", "선형 게이트 스윕의 I_d–V_g(선형). x 표식은 V_th + 1 V에 가장 가까운 점 k*."),
    ("g_m–V_g 그래프", "g_m–V_g. 이웃한 두 점의 중앙 차분이고, x 표식은 이동도를 구한 점 k*."),
    ("점 0 전위 단면 맵",
     "점 0(열평형)의 전위 ψ 단면 맵(Si + 산화막). x·y는 µm이고 y는 아래로 증가하며 범위는 [−t_ox, 2 x_j]."),
    ("점 k* 전위 단면 맵", "점 k*(V_th + 1 V 부근)의 전위 ψ 단면 맵. 축은 점 0 맵과 같다."),
    ("점 0 전자 농도 단면 맵", "점 0(열평형)의 log10 전자 농도 단면 맵(Si). 축은 전위 맵과 같다."),
    ("점 k* 전자 농도 단면 맵", "점 k*(V_th + 1 V 부근)의 log10 전자 농도 단면 맵(Si). 채널의 반전층이 보인다."),
    ("점별 Newton 반복 수 그래프", "점별 Newton 반복 수(DEVSIM 실행). 스윕마다 한 선."),
    ("점별 마지막 rel_error 로그 그래프",
     "점별 마지막 반복의 rel_error(영역·방정식 중 최댓값, 로그, DEVSIM 실행)."),
)

# 3D 리포트가 단면 맵 넷 뒤에 더 싣는 그림과 (alt, figcaption)
MOSFET_CROSS_FIGURES: tuple[Callable[[MosfetFigureData], bytes], ...] = (map_potential_cross_kstar, map_electrons_cross_kstar)
MOSFET_CROSS_CAPTIONS = (
    ("점 k* 전위 채널 가로 단면 맵",
     "점 k*의 전위 ψ y–z 단면 맵(Si + 산화막): 게이트 산화막 x 구간 가운데에 가장 가까운 x 층에서 채널을 가로지른다. "
     "가로축은 z, 세로축은 y(µm, 아래로 증가)이고 y 범위는 x–y 맵과 같다."),
    ("점 k* 전자 농도 채널 가로 단면 맵",
     "점 k*의 log10 전자 농도 y–z 단면 맵(Si). 축은 전위 가로 단면 맵과 같고, 반전층이 폭 방향으로 고른지 보인다."),
)
_N_BEFORE_CROSS = MOSFET_FIGURES.index(map_electrons_kstar) + 1

# 고정 전하 영역이 있는 실행이 단면 맵 뒤에 더 싣는 그림과 (alt, figcaption)
FIXED_CHARGE_CAPTION = (
    "고정 전하 단면 맵",
    "고정 전하 농도 ρ_f/q(cm⁻³, 부호 있음) 단면 맵(mesh.npz FixedCharge). 전하 상자 밖은 0이고 축은 전위 맵과 같다.")
# 원통 실행에서 바꿔 싣는 캡션(그림 함수 -> (alt, figcaption)). 나머지 맵 캡션은 이 맵의 축을 가리킨다.
CYLINDRICAL_CAPTIONS = {
    map_potential_eq: (
        "점 0 전위 r–z 단면 맵",
        "점 0(열평형)의 전위 ψ r–z 단면 맵(반도체 + 절연체). 가로축은 반지름 r, 세로축은 축 방향 z(µm, 아래로 증가)이고 "
        "범위는 메쉬 전체다."),
}


def mosfet_figures(dimension: int, *, fixed_charge: bool = False, cylindrical: bool = False,
                   ) -> tuple[tuple[Callable[[MosfetFigureData], bytes], ...], tuple[tuple[str, str], ...]]:
    """리포트가 싣는 그림 함수와 캡션.

    dimension 3이면 채널 가로 단면 맵 둘을, fixed_charge(고정 전하 영역이 있는 실행)이면 고정 전하 맵 하나를 기존 맵 뒤에 넣는다.
    cylindrical(원통 실행)이면 축을 설명하는 캡션을 r·z로 바꾼다. 셋 다 아니면 기본 묶음 그대로다.
    """
    if dimension != 3 and not fixed_charge and not cylindrical:
        return MOSFET_FIGURES, MOSFET_CAPTIONS
    k = _N_BEFORE_CROSS
    figures = (MOSFET_CROSS_FIGURES if dimension == 3 else ()) + ((map_fixed_charge,) if fixed_charge else ())
    captions = (MOSFET_CROSS_CAPTIONS if dimension == 3 else ()) + ((FIXED_CHARGE_CAPTION,) if fixed_charge else ())
    figures, captions = MOSFET_FIGURES[:k] + figures + MOSFET_FIGURES[k:], MOSFET_CAPTIONS[:k] + captions + MOSFET_CAPTIONS[k:]
    if cylindrical:
        captions = tuple(CYLINDRICAL_CAPTIONS.get(figure, caption) for figure, caption in zip(figures, captions, strict=True))
    return figures, captions
