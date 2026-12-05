"""배치 폴더 하나에서 오프라인 단일 report.html을 만든다(계획 E-13).

입력은 batch.json, batch-extract.json, 배치 verify.json과 L별 I_d–V_g를 그릴 자식 run뿐이다. 값은 다시 구하지 않고 읽기만 한다.
Liu 참고값(ΔV_th·DIBL)만 카드와 같은 함수(`verify.analytic.liu_inputs`·`liu_reference`)로 L마다 자식 run.json에서 계산한다.
그림은 SVG base64 data URI <img>이고 JS·외부 링크·외부 파일이 없다. 스타일·배지·카드 행·그림 상자는 `report.html`을 다시 쓴다.
같은 입력이면 바이트가 같다(시각·경로·호스트를 넣지 않는다). 계산할 수 없는 칸은 "해당 없음"과 까닭이고, 그릴 수 없는 그림은 비우고 "그림 없음: 까닭"이다.

모델 비교 배치(batch-extract.json kind `model_compare`, 계획 B-15)는 같은 머리·카드·자식 절에 L 절 대신 모델마다 한 절(겹친 곡선, 차이 표, 바뀌지 않을 곳,
그 모델 카드, 점별 Newton 반복)과 진단 자식 표를 쓴다. 4a 배치의 출력 바이트는 그대로다.
폭 비교 배치(kind `width_compare`, 5단계)는 같은 머리·카드·자식 절에 width_compare 쌍마다 한 절(I_3D와 W·I_2D 겹친 I_d–V_g, 점별 e_k,
전극별 S5-1, V_th·SS 표, S5-4 표)을 쓴다. 전류 단위는 A다(2D 자식 전류 A/cm에 3D 자식 W(cm)를 곱한다).
나노 배치(kind `nano`, 6단계)는 같은 머리·카드·자식 절에 추출 표(V_th, SS, DIBL, Ion, Ioff, Ion/Ioff, W_eff), 단채널 소자마다
겹친 lin·sat I_d–V_g(로그), 양자 보정 켬·끔 비교(겹친 I_d–V_g, ΔV_th와 E_1/q, 채널 가운데 n(y) 두 곡선, S6-4)를 쓴다.
갇힌 전하 배치(kind `trap`, 멀티셀 M1)는 같은 머리·카드·자식 절에 trap 절(쌍마다 conc·V_th·ΔV_th·해석식·ratio·SM1-1·SM1-1d 표,
planar_limit이면 R0별 ratio_sim·ratio_analytic 표, 쌍의 기준·전하 자식 겹친 I_d–V_g 하나)을 쓴다.
스트링 간섭 배치(batch.json `interference`, 멀티셀 M2)는 같은 머리·카드·자식 절에 interference 절(쌍 표, |ΔV_th| 대 간격 그림,
단일 셀·거울·대칭·중첩 표)을 쓴다. 값은 batch-extract.json(kind `interference`)과 verify.json SM2 카드에서 읽기만 하고,
batch-extract.json을 못 읽어도 카드 절(판정 못 함과 까닭)과 빈 표로 페이지를 만든다.
전류 단위 글자는 자식 run.json `units.terminal_current`에서 읽는다(2D 직교 A/cm, 1D A/cm^2, 원통·3D A).
"""

from __future__ import annotations

import json
import math
import re
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from functools import partial
from pathlib import Path
from string import Template
from urllib.parse import quote

import numpy as np

from opentcad.physics.impact_ionization import hu_body_current_ratio
from opentcad.physics.params import MATERIAL_CLASS
from opentcad.report import figures_batch, figures_compare
from opentcad.report.figures_batch import GateCurve, LengthPoint, blank, gate_curve, unit_label
from opentcad.report.figures_compare import Curve, PointCounts
from opentcad.report.html import (
    CSS,
    MOSFET_CSS,
    STATUS_LABEL,
    SWEEP_STATUS,
    VERIFY_SCHEMA_VERSION,
    _badge,
    _card_row,
    _esc,
    _figure,
    _is_warning,
    _num,
    _sci,
)
from opentcad.results import ResultsError, Run, load_batch_meta, load_run
from opentcad.results.batch import INTERFERENCE_KIND, LENGTH_RTOL, MODEL_COMPARE_KIND, NANO_KIND, TRAP_KIND, WIDTH_COMPARE_KIND
from opentcad.results.extraction import BIAS_TOLERANCE, LINEAR_DRAIN_VOLTAGE, fixed_bias_rows
from opentcad.structure import load_structure
from opentcad.verify.analytic import liu_inputs, liu_reference, trap_inputs
from opentcad.verify.cards_compare import BGN, DG_DIODE_RANGE, FD, VS, VS_FULLJAC, VTH_L0P50_LIN
from opentcad.verify.cards_multicell import CARDS_SM2, LOWER_BOUND, spacing_groups
from opentcad.verify.cards_width import S5_1_LIMIT
from opentcad.verify.compare import compare_currents

UM_PER_CM = 1e4
NM_PER_CM = 1e7

# 10열 L 표는 머리글을 줄바꿈해 960 px 폭에 담고, 좁은 화면에서는 html.py와 같은 인라인 overflow-x 상자 안에서 가로로 민다.
BATCH_CSS = "table.xwide{min-width:44rem}\ntable.xwide thead th{white-space:normal}\n"

SERIES_CAPTIONS = {
    "vth_vs_l": ("V_th 대 L 그래프",
                 "V_th(L). V_d = 0.05 V 원, V_DD 사각형. x축은 L(µm, 로그)."),
    "dvth_vs_l": ("ΔV_th 대 L 그래프",
                  "ΔV_th(L) = V_th(L) − V_th(기준 L), V_d = 0.05 V. 시뮬레이션 실선, Liu 참고값 점선(판정에 쓰지 않는다)."),
    "dibl_vs_l": ("DIBL 대 L 그래프",
                  "DIBL(L)(mV/V). 시뮬레이션 실선, Liu 참고값 점선(판정에 쓰지 않는다)."),
}

LIU_FIGURES = ("dvth_vs_l", "dibl_vs_l")

# 4a 배치 페이지와 모델 비교 페이지가 머리·카드 절·자식 절을 함께 쓴다(붙인 글은 4a 페이지 원문과 같다).
_PAGE_HEAD = """<!doctype html>
<html lang="ko">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>$title</title>
<style>$css</style>
</head>
<body>
<main>
<header>
<h1>$title</h1>
<p class="sub">$subtitle</p>
<div class="stats">$stats</div>
</header>
<section id="cards">
<h2>검증 카드</h2>
<div style="overflow-x:auto">
<table class="wide">
<thead><tr><th>ID</th><th>제목</th><th>판정</th><th>값</th><th>허용</th><th>I_floor</th><th>제외한 점</th></tr></thead>
<tbody>
$cards
</tbody>
</table>
</div>
</section>
"""

_PAGE_LENGTHS = """<section id="lengths">
<h2>L 표</h2>
<div style="overflow-x:auto">
<table class="wide xwide">
<thead><tr><th>L (µm)</th><th>V_th(0.05 V) (V)</th><th>V_th(V_DD) (V)</th><th>ΔV_th (mV)</th><th>Liu ΔV_th (mV)</th><th>DIBL (mV/V)</th><th>Liu DIBL (mV/V)</th><th>Ion ($unit)</th><th>Ioff ($unit)</th><th>Ion/Ioff</th></tr></thead>
<tbody>
$lengths
</tbody>
</table>
</div>$problems
</section>
<section id="figures">
<h2>그림</h2>
<div class="figs">
$figures
</div>
</section>
<section id="idvg">
<h2>L별 I_d–V_g</h2>
<div class="figs">
$idvg
</div>
</section>
"""

_PAGE_CHILDREN = """<section id="children">
<h2>자식 실행</h2>
<div style="overflow-x:auto">
<table class="wide">
<thead><tr><th>레이블</th><th>상태</th><th>까닭</th><th>리포트</th></tr></thead>
<tbody>
$children
</tbody>
</table>
</div>
</section>
</main>
</body>
</html>
"""

PAGE = Template(_PAGE_HEAD + _PAGE_LENGTHS + _PAGE_CHILDREN)

_PAGE_MODELS = """<section id="reference">
<h2>기준 비교(S4-4)</h2>
<div style="overflow-x:auto">
<table class="wide xwide">
<thead><tr><th>레이블</th><th>판정</th><th>허용 대비</th><th>S2-1 e_max</th><th>덮개</th><th>S2-2 ψ (V)</th><th>S2-3 상대차</th><th>까닭</th></tr></thead>
<tbody>
$reference
</tbody>
</table>
</div>
</section>
$models
<section id="diagnostics">
<h2>진단 자식</h2>
<div style="overflow-x:auto">
<table class="wide">
<thead><tr><th>레이블</th><th>상태</th><th>마지막 수렴점</th><th>실패 까닭</th></tr></thead>
<tbody>
$diagnostics
</tbody>
</table>
</div>
</section>
"""

COMPARE_PAGE = Template(_PAGE_HEAD + _PAGE_MODELS + _PAGE_CHILDREN)


def _read_json(path: Path) -> dict:
    try:
        doc = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        raise ResultsError(path.parent, f"{path.name}이 없다") from None
    except (OSError, ValueError) as exc:  # JSONDecodeError·UnicodeDecodeError
        raise ResultsError(path.parent, f"{path.name}을 읽을 수 없다: {type(exc).__name__}") from None
    if not isinstance(doc, dict):
        raise ResultsError(path.parent, f"{path.name} 최상위가 객체가 아니다")
    return doc


def _finite(value: object) -> float | None:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    return float(value) if math.isfinite(value) else None


def _current_unit(batch_dir: Path, children: Iterable[dict]) -> str:
    """자식 run.json `units.terminal_current`(읽히는 첫 자식). 읽을 자식이 없으면 "-"다."""
    for child in children:
        try:
            return _read_json(batch_dir / child["path"] / "run.json")["units"]["terminal_current"]
        except (ResultsError, KeyError, TypeError):
            continue
    return "-"


# Liu 참고값 ----------------------------------------------------------------------------------


def _liu(batch_dir: Path, children: dict[str, dict], row: dict, l_ref: float | None) -> tuple[float | None, float | None, str | None]:
    """L 행의 (Liu ΔV_th mV, Liu DIBL mV/V, 못 구한 까닭). 값은 V_d = 0.05 V 자식 run.json 입력으로 계산하고 ΔV_th는 기준 L 대비다.

    Liu 값은 그 L의 두 V_d 자식을 함께 쓰므로 V_DD 자식의 입력이 계산 불가여도 그 L의 Liu 칸은 해당 없음이다(E-11).
    실패한 V_DD 자식은 입력이 없고 그 실패는 자식 표와 I_d–V_g 주석이 말하므로 여기서 까닭으로 삼지 않는다.
    """
    labels = row.get("labels") or {}
    if labels.get("lin") not in children:
        return None, None, "V_d = 0.05 V 자식이 없다"
    if l_ref is None:
        return None, None, "기준 L이 없다"
    inputs: dict = {}
    for kind in ("lin", "sat"):
        child = children.get(labels.get(kind))
        if child is None or (kind == "sat" and child["status"] != "ok"):
            continue
        label = child["label"]
        try:
            meta = _read_json(batch_dir / child["path"] / "run.json")
        except ResultsError as exc:
            return None, None, f"{label}: {exc.reason}"
        child_inputs = liu_inputs(meta)
        if "error" in child_inputs:
            return None, None, f"{label}: {child_inputs['error']}"
        inputs = inputs or child_inputs  # 값은 V_d = 0.05 V 자식 입력으로 계산한다
    label = labels["lin"]
    try:
        value = liu_reference(row["L"], LINEAR_DRAIN_VOLTAGE, **inputs)
        ref = liu_reference(l_ref, LINEAR_DRAIN_VOLTAGE, **inputs)
        dvth, dibl = (value["dvth"] - ref["dvth"]) * 1e3, value["dibl"]
    except (ValueError, ZeroDivisionError, OverflowError) as exc:
        return None, None, f"{label}: Liu 값을 계산할 수 없다({type(exc).__name__}: {exc})"
    if _finite(dvth) is None or _finite(dibl) is None:
        return None, None, f"{label}: Liu 값이 유한한 수가 아니다"
    return dvth, dibl, None


def _points(batch_dir: Path, children: dict[str, dict], extract: dict) -> tuple[list[LengthPoint], dict[float, str | None]]:
    """L 표 행마다 그림 값과 Liu를 못 구한 까닭(L cm -> 까닭)."""
    points, why = [], {}
    for row in extract["table"]:
        dvth_liu, dibl_liu, reason = _liu(batch_dir, children, row, _finite(extract.get("l_ref")))
        why[row["L"]] = reason
        dvth = _finite(row.get("dvth_lin"))
        points.append(LengthPoint(
            l_um=row["L"] * UM_PER_CM, vth_lin=_finite(row.get("vth_lin")), vth_sat=_finite(row.get("vth_sat")),
            dvth_mv=None if dvth is None else dvth * 1e3, liu_dvth_mv=dvth_liu,
            dibl=_finite(row.get("dibl")), liu_dibl=dibl_liu))
    return points, why


# 절 ------------------------------------------------------------------------------------------


def _value(value: float | None) -> str:
    return f'<td class="num">{_num(value)}</td>'


def _liu_cell(value: float | None, reason: str | None) -> str:
    if value is not None:
        return _value(value)
    return f'<td>{_badge("na", "해당 없음")}<small>{_esc(reason)}</small></td>'


def _length_row(row: dict, point: LengthPoint, reason: str | None) -> str:
    ioff = _finite(row.get("ioff"))
    ratio = _finite(row.get("ratio"))
    ioff_text = "-" if ioff is None else ("< " if row.get("ioff_below_floor") else "") + _num(ioff)
    ratio_text = "-" if ratio is None else ("> " if row.get("ratio_is_lower_bound") else "") + _num(ratio)
    return (f'<tr><th scope="row">{_num(point.l_um)}</th>{_value(point.vth_lin)}{_value(point.vth_sat)}'
            f'{_value(point.dvth_mv)}{_liu_cell(point.liu_dvth_mv, reason)}'
            f'{_value(point.dibl)}{_liu_cell(point.liu_dibl, reason)}'
            f'{_value(_finite(row.get("ion")))}<td class="num">{_esc(ioff_text)}</td><td class="num">{_esc(ratio_text)}</td></tr>')


def _blank_reason(extract: dict) -> str:
    if not extract["table"]:
        return "L 표가 비었다" + (f": {extract['errors'][0]}" if extract["errors"] else "")
    return "값을 읽은 L이 없다"


def _load_child(batch_dir: Path, path: str) -> Run | None:
    try:
        return load_run(batch_dir / path)
    except ResultsError:
        return None


def _idvg_figure(batch_dir: Path, children: dict[str, dict], extract: dict, row: dict, v_dd: float | None) -> str:
    """L 하나의 I_d–V_g 상자. 곡선을 못 그린 V_d는 그 까닭을 "그림 없음" 주석으로 적는다(둘 다 없으면 그림이 빈다)."""
    # 표에서 빠진 자식(실패해 V_d를 못 읽은 자식)은 같은 L의 실패 행에서 찾는다
    lost = [c["label"] for c in extract["children"]
            if c["v_d"] is None and c["L"] is not None and math.isclose(c["L"], row["L"], rel_tol=LENGTH_RTOL)]
    runs: dict[str, Run | None] = {}
    reasons = []
    for kind, v_d in (("lin", LINEAR_DRAIN_VOLTAGE), ("sat", v_dd)):
        label = (row.get("labels") or {}).get(kind)
        v_text = "V_DD" if v_d is None else f"{v_d:g} V"
        child = children.get(label)
        why = None
        if child is None:
            runs[kind] = None
            why = "; ".join(_failure(children[name]) for name in lost) or "자식이 없다"
        elif child["status"] != "ok":
            runs[kind], why = None, _failure(child)
        else:
            runs[kind] = _load_child(batch_dir, child["path"])
            if runs[kind] is None:
                why = f"{label}: run.json을 읽을 수 없다"
            elif gate_curve(runs[kind]) is None:
                runs[kind], why = None, f"{label}: 게이트 스윕의 고정 바이어스 점이 없다"
        if why:
            reasons.append(f"V_d = {v_text} 곡선: {why}")
    length = _num(row["L"] * UM_PER_CM)
    caption = f"L = {length} µm의 |I_d|–V_g(로그). V_d = 0.05 V 원, V_DD 사각형."
    return _figure(figures_batch.id_vg_pair(runs["lin"], runs["sat"]),
                   (f"L = {length} µm I_d–V_g 로그 그래프", caption), "; ".join(reasons))


def _failure(child: dict) -> str:
    return f"{child['label']}: 자식 실행 실패(status {child['status']})"


def _missing_lengths(name: str, points: list[LengthPoint]) -> str:
    """그림 `name`의 곡선에서 값이 없어 빠진 L(µm) 목록 주석. 빠진 L이 없으면 빈 글이다."""
    fields = figures_batch.FIGURE_FIELDS[name]
    lost = [_num(p.l_um) for p in points if any(getattr(p, f) is None for f in fields)]
    return "값이 없어 빠진 L(µm): " + ", ".join(lost) if lost else ""


def _liu_dropped(points: list[LengthPoint], liu_why: dict[float, str | None], rows: list[dict]) -> str:
    """Liu 참고선에서 점을 뺀 L과 까닭 주석. 뺀 L이 없으면 빈 글이다."""
    dropped = [f"L = {_num(p.l_um)} µm({liu_why[r['L']]})" for r, p in zip(rows, points, strict=True) if liu_why[r["L"]]]
    return "Liu 참고값 해당 없음, 점을 뺐다: " + "; ".join(dropped) if dropped else ""


def _figure_note(name: str, points: list[LengthPoint], extract: dict, liu_note: str) -> str:
    """그림 `name` 아래 "그림 없음" 주석: 시뮬레이션 값이 없어 빠진 L과, Liu 곡선이 있는 그림이면 Liu 점을 뺀 L."""
    if blank(name, points):
        return _blank_reason(extract)
    notes = [_missing_lengths(name, points), liu_note if name in LIU_FIGURES else ""]
    return "; ".join(note for note in notes if note)


REPORT_ERROR_CHARS = 120  # 상태 칸에 보이는 리포트 실패 까닭의 앞부분 글자 수


def _child_row(batch_dir: Path, child: dict, extract_rows: dict[str, dict]) -> str:
    kind, label = SWEEP_STATUS.get(child["status"], ("na", child["status"]))
    error = (extract_rows.get(child["label"], {}).get("vth") or {}).get("error")
    reason = child.get("reason") if child["status"] != "ok" else error
    half = child.get("mesh_half")
    half_note = ""
    if half:
        half_kind, half_label = SWEEP_STATUS.get(half["status"], ("na", half["status"]))
        detail = f": {half['reason']}" if half.get("reason") else ""
        half_note = f"<small>mesh-half {_esc(half_label)}{_esc(detail)}</small>"
    report_note = ""
    if child.get("report_error"):
        report_note = f"<small>리포트 실패: {_esc((child.get('reason') or '')[:REPORT_ERROR_CHARS])}</small>"
    href = quote(child["path"], safe="/") + "/report.html"
    link = (f'<a href="{_esc(href)}">{_esc(child["label"])}</a>'
            if (batch_dir / child["path"] / "report.html").is_file() else "(리포트 없음)")
    return (f'<tr class="{kind if kind == "fail" else ""}"><th scope="row">{_esc(child["label"])}</th>'
            f'<td>{_badge(kind, label)}{half_note}{report_note}</td><td>{_esc(reason or "-")}</td>'
            f'<td>{link}</td></tr>')


def _summary(meta: dict, cards: list[dict]) -> tuple[str, str]:
    children = [c for c in meta["children"] if not c.get("diagnostic")]  # 진단 자식(B-12)의 실패는 자식 성공에 넣지 않는다(표시는 진단 자식 표)
    diagnostic = [c for c in meta["children"] if c.get("diagnostic")]
    ok = sum(1 for c in children if c["status"] == "ok")
    warnings = sum(1 for c in cards if c["passed"] is False and c.get("severity", "error") == "warning")
    failed = sum(1 for c in cards if c["passed"] is False) - warnings
    passed = sum(1 for c in cards if c["passed"] is True)
    tiles = [
        ("pass" if meta["status"] == "ok" else "fail", {"ok": "완료", "failed": "실패"}.get(meta["status"], meta["status"]), "배치 상태"),
        ("pass" if ok == len(children) else "fail", f"{ok} / {len(children)}", "자식 성공"),
        ("pass" if passed == len(cards) else "", f"{passed} / {len(cards)}", "카드 통과"),
        ("fail" if failed else "", str(failed), "카드 실패"),
        ("", str(sum(1 for c in cards if c["passed"] is None)), "해당 없음"),
        *([("", f"{sum(1 for c in diagnostic if c['status'] == 'ok')} / {len(diagnostic)}", "진단 자식 성공")] if diagnostic else []),
    ]
    stats = "".join(f'<div class="stat {kind}"><b>{_esc(value)}</b><span>{label}</span></div>' for kind, value, label in tiles)
    return stats, f'배치 · mesh-check {"예" if meta.get("mesh_check") else "아니오"}'


# 모델 비교(B-12·B-15) ---------------------------------------------------------------------

IMPACT_IONIZATION = "impact_ionization.vanoverstraeten"
DENSITY_GRADIENT = "density_gradient.electron"
INTERFACE_WINDOW_CM = 5e-6  # 계면 근처 n(y) 단면이 보이는 깊이(50 nm)
NODE_TOLERANCE_CM = 1e-12  # y = 0 계면 노드와 같은 x 열을 가르는 좌표 허용치(results.batch의 계면 노드 규칙과 같다)
# 좋은 화면에서 h2가 넘치지 않게(모델 이름이 길다)하고 소절 제목 크기를 정한다. 모델 비교 페이지에만 더해 4a 페이지 바이트를 지킨다.
COMPARE_CSS = "h2{overflow-wrap:anywhere}\nh3{margin:var(--s4) 0 var(--s2);font-size:var(--fs-m)}\n"
TURN_ON_ORDER = ("켜는 순서: 열평형(모든 전극 0 V) → 고정 바이어스 drain을 0 V에서 목표까지 ramp → gate 스윕. "
                 "끈 자식도 같은 바이어스 경로다.")


class _Unreadable(Exception):
    """그림에 쓸 값을 읽을 수 없다(까닭이 글이다)."""


_READ_ERRORS = (ResultsError, _Unreadable, KeyError, IndexError, StopIteration, ValueError)


def _read_reason(exc: Exception) -> str:
    if isinstance(exc, ResultsError):
        return exc.reason
    if isinstance(exc, KeyError):
        return f"결과에 필요한 키가 없다: {exc.args[0]}"
    return str(exc) if isinstance(exc, _Unreadable) else f"{type(exc).__name__}: {exc}"


def _decl(run: Run, solve: str) -> dict:
    return next(d for d in run.meta["sweeps"] if d["name"] == solve)


def _sweep_curve(run: Run, solve: str, role: str | None = None) -> Curve:
    """스윕의 (스윕 전극 전압, 전류). role이 None이면 스윕 전극 자신의 전류(다이오드, 0 V 열평형 점은 뺀다), 아니면 MOSFET의 그 역할 전극 전류다. 고정 바이어스 행만이다."""
    decl = _decl(run, solve)
    columns = run.sweeps[solve].columns
    rows = fixed_bias_rows(columns, decl.get("bias") or {})
    voltage = columns[f"V_{decl['contact']}"]
    if role is None:
        rows &= np.abs(voltage) > BIAS_TOLERANCE  # 열평형 점의 전류는 잡음 수준이라 로그 축을 늘린다
    contact = decl["contact"] if role is None else run.device["roles"][role]
    return Curve(voltage[rows], columns[f"I_{contact}"][rows])


def _equilibrium_potential(run: Run, solve: str) -> Curve:
    """점 0(열평형)의 반도체 영역 ψ(x). x는 µm이다."""
    region = next(name for name, r in run.mesh.regions.items() if MATERIAL_CLASS.get(r.material) == "semiconductor")
    x = run.mesh.regions[region].coords[:, 0]
    order = np.argsort(x, kind="stable")
    return Curve(x[order] * UM_PER_CM, run.fields(solve, 0).node[region]["Potential"][order])


def _interface_profile(run: Run, solve: str) -> Curve:
    """마지막 점에서 계면 채널 가운데 노드의 x 열을 따라 계면에서 INTERFACE_WINDOW_CM 까지의 n(y). y는 nm다.

    계면 채널 가운데 노드는 results.batch `n_interface_ratio`가 쓰는 규칙(y = 0이고 x가 게이트 영역 가운데에 가장 가까운 노드)이다.
    """
    device = run.device
    region = device["semiconductor_region"]
    gate_region = device.get("gate_region")
    if gate_region not in run.mesh.regions:
        raise _Unreadable(f"run.json device.gate_region이 없거나 메쉬에 없다({gate_region})")
    gate_x = run.mesh.regions[gate_region].coords[:, 0]
    middle = (float(np.min(gate_x)) + float(np.max(gate_x))) / 2
    coords = run.mesh.regions[region].coords
    channel = np.flatnonzero(np.abs(coords[:, 1]) <= NODE_TOLERANCE_CM)
    if channel.size == 0:
        raise _Unreadable("y = 0인 계면 채널 노드가 없다")
    x0 = coords[channel[np.argmin(np.abs(coords[channel, 0] - middle))], 0]
    column = np.flatnonzero((np.abs(coords[:, 0] - x0) <= NODE_TOLERANCE_CM) & (coords[:, 1] <= INTERFACE_WINDOW_CM))
    if column.size < 2:
        raise _Unreadable(f"계면 열에 {INTERFACE_WINDOW_CM * NM_PER_CM:g} nm 안의 노드가 둘 미만이다")
    column = column[np.argsort(coords[column, 1], kind="stable")]
    decl = _decl(run, solve)
    columns = run.sweeps[solve].columns
    point = int(columns["point"][fixed_bias_rows(columns, decl.get("bias") or {})][-1])
    electrons = run.fields(solve, point).node[region]["Electrons"]
    return Curve(coords[column, 1] * NM_PER_CM, electrons[column])


def _point_counts(run: Run, solve: str) -> PointCounts:
    """요청 점마다 마지막 시도의 반복 수와 그 점의 시도 수(solver_log.csv 총계 행).

    스윕 전극의 행만 본다(고정 바이어스 ramp는 다른 전극이다). 반분 중간 시도는 point 칸이 비어 있으므로 버리지 않고,
    요청 점에 수렴한 행(point 칸이 있고 converged true)까지의 시도를 그 점의 한 묶음으로 센다.
    """
    log = run.solver_log()
    contact = _decl(run, solve)["contact"]
    rows = np.flatnonzero((log["sweep"] == solve) & (log["contact"] == contact) & (log["region"] == ""))
    last: dict[int, int] = {}
    attempts: dict[int, int] = {}
    pending = 0
    for r in rows:
        pending += 1
        if log["point"][r] >= 0 and log["converged"][r]:
            point = int(log["point"][r])
            last[point], attempts[point], pending = int(log["iterations"][r]), pending, 0
    if not last:
        raise _Unreadable("solver_log.csv에 이 스윕의 점 기록이 없다")
    points = sorted(last)
    return PointCounts(np.array(points), np.array([last[k] for k in points]), np.array([attempts[k] for k in points]))


def _point_biases(run: Run, solve: str) -> dict[int, float]:
    """요청 점 번호 -> 그 점의 스윕 전극 전압(고정 바이어스 행만)."""
    decl = _decl(run, solve)
    columns = run.sweeps[solve].columns
    rows = fixed_bias_rows(columns, decl.get("bias") or {})
    return {int(p): float(v) for p, v in zip(columns["point"][rows], columns[f"V_{decl['contact']}"][rows], strict=True)}


@dataclass(frozen=True)
class _FigureSpec:
    """쌓 그림 하나: 자식 한쪽에서 곡선을 읽는 함수와 그리는 함수, HTML alt·설명."""

    getter: Callable[[Run, str], Curve]
    draw: Callable[..., bytes]
    ylabel: str  # `{unit}` 자리에 자식 run.json units.terminal_current가 들어간다(전류 축만 쓴다)
    alt: str
    caption: str


_ID_VG_LIN = _FigureSpec(
    partial(_sweep_curve, role="drain"),
    partial(figures_compare.overlay, xlabel="$V_g$ (V)", title="Id-Vg (linear)"), "$I_d$ ({unit})",
    "I_d–V_g 켜·끈 겹친 그래프", "I_d–V_g(선형 축).")
_ID_VG_LOG = _FigureSpec(
    partial(_sweep_curve, role="drain"),
    partial(figures_compare.overlay, xlabel="$V_g$ (V)", title="Id-Vg (log)", log_y=True), "$|I_d|$ ({unit})",
    "|I_d|–V_g 켜·끈 겹친 로그 그래프", "|I_d|–V_g(로그 축).")
_IBODY_VG = _FigureSpec(
    partial(_sweep_curve, role="body"),
    partial(figures_compare.overlay, xlabel="$V_g$ (V)", title="Ibody-Vg (log)", log_y=True), "$|I_{body}|$ ({unit})",
    "|I_body|–V_g 켜·끈 겹친 로그 그래프", "|I_body|–V_g(로그 축).")
_IV_LOG = _FigureSpec(
    _sweep_curve,
    partial(figures_compare.overlay, xlabel="$V$ (V)", title="I-V (log)", log_y=True), "$|I|$ ({unit})",
    "|I|–V 켜·끈 겹친 로그 그래프", "스윕 전극 전류 |I|–V(로그 축).")
_PSI_X = _FigureSpec(
    _equilibrium_potential,
    partial(figures_compare.overlay, xlabel="$x$ ($\\mu$m)", title="equilibrium"), "$\\psi$ (V)",
    "열평형 전위 켜·끈 겹친 그래프", "열평형 전위 ψ(x). x는 µm.")
_INTERFACE_N = _FigureSpec(
    _interface_profile,
    partial(figures_compare.overlay, xlabel="$y$ (nm)", title="n(y) at interface column", log_y=True), "$n$ (cm$^{-3}$)",
    "계면 근처 n(y) 켜·끈 겹친 로그 그래프",
    f"마지막 점에서 계면 채널 가운데 노드 열의 n(y)(계면에서 {INTERFACE_WINDOW_CM * NM_PER_CM:g} nm 까지, 로그 축).")

# (모델, invariant) -> 그 쌍의 그림. 해당하는 쌍 종류는 B-12 표와 같다(충돌 이온화 쌍은 sat만 있다).
FIGURE_SPECS: dict[tuple[str, bool], tuple[_FigureSpec, ...]] = {
    (VS, False): (_ID_VG_LIN,),
    (VS, True): (_ID_VG_LIN,),
    (VS_FULLJAC, False): (_ID_VG_LIN,),  # 같은 모델의 완전 Jacobian 판(B-19): philips 절과 내용이 같다
    (VS_FULLJAC, True): (_ID_VG_LIN,),
    (BGN, False): (_IV_LOG,),
    (FD, False): (_PSI_X,),
    (IMPACT_IONIZATION, False): (_ID_VG_LOG, _IBODY_VG),
    (IMPACT_IONIZATION, True): (_IV_LOG,),
    (DENSITY_GRADIENT, False): (_ID_VG_LOG, _INTERFACE_N),
    (DENSITY_GRADIENT, True): (_IV_LOG,),
}


def _compare_run(batch_dir: Path, children: dict[str, dict], label: str) -> tuple[Run | None, str | None]:
    """비교 자식 하나의 (run, 못 읽은 까닭)."""
    child = children.get(label)
    if child is None:
        return None, f"{label}: 자식이 없다"
    if child["status"] != "ok":
        return None, _failure(child)
    run = _load_child(batch_dir, child["path"])
    return (run, None) if run is not None else (None, f"{label}: run.json을 읽을 수 없다")


def _bias_text(runs: dict[str, tuple[Run | None, str | None]], solves: dict[str, str | None]) -> str:
    """스윕 선언의 고정 바이어스 문장(읽을 수 있는 첫 자식 기준). 고정 바이어스가 없으면 빈 글이다."""
    for side in ("off", "on"):
        run = runs[side][0]
        if run is None:
            continue
        try:
            bias = _decl(run, solves[side]).get("bias") or {}
        except _READ_ERRORS:
            continue
        return " 고정 바이어스 " + ", ".join(f"V_{c} = {v:g} V" for c, v in bias.items()) + "." if bias else ""
    return ""


def _entry_figures(runs: dict[str, tuple[Run | None, str | None]], solves: dict[str, str | None], entry: dict) -> list[str]:
    """compare 항목 하나의 겹친 곡선 그림. 못 읽은 쪽은 그리지 않고 그 까닭을 그림 아래에 적는다(둘 다 없으면 그림이 빈다)."""
    figures = []
    bias = _bias_text(runs, solves)
    # 두 자식은 같은 구조라 단위가 같다. 둘 다 못 읽으면 그림이 비어 라벨을 쓰지 않는다.
    unit = next((run.meta["units"]["terminal_current"] for run, _ in runs.values() if run is not None), "")
    for spec in FIGURE_SPECS.get((entry["model"], bool(entry.get("invariant"))), ()):
        curves: dict[str, Curve | None] = {}
        reasons = []
        for side in ("off", "on"):
            run, why = runs[side]
            curves[side] = None
            if run is not None:
                try:
                    curves[side] = spec.getter(run, solves[side])
                except _READ_ERRORS as exc:
                    why = f"{entry[side]}: {_read_reason(exc)}"
            if why:
                reasons.append(why)
        caption = f"{entry['off']} → {entry['on']}: {spec.caption}{bias} 끈 점·실선, 켬 x·파선."
        svg = spec.draw(curves["off"], curves["on"], ylabel=spec.ylabel.replace("{unit}", unit_label(unit)))
        figures.append(_figure(svg, (spec.alt, caption), "; ".join(reasons)))
    return figures


def _cell(value: object, suffix: str = "") -> str:
    number = _finite(value)
    return f'<td class="num">{_num(number)}{suffix if number is not None else ""}</td>'


def _newton_row(entry: dict, side: str, run: Run | None, counts: PointCounts | None, why: str | None) -> str:
    error = None if run is None else (run.meta.get("solver_settings") or {}).get("relative_error")
    head = (f'<tr><th scope="row">{_esc(entry["off"])} → {_esc(entry["on"])}</th><td>{side} {_esc(entry[side])}</td>'
            f"{_cell(error)}")
    if counts is None:
        return f'{head}<td colspan="5">{_esc(why or "-")}</td></tr>'
    return (f"{head}{_cell(len(counts.point))}{_cell(int(counts.iterations.max()))}"
            f"{_cell(float(counts.iterations.mean()))}{_cell(int(counts.attempts.sum()))}"
            f"{_cell(int((counts.attempts > 1).sum()))}</tr>")


def _point_table(entry: dict, counts: dict[str, PointCounts | None], biases: dict[str, dict[int, float]]) -> str:
    """compare 항목 하나의 점별 표: 점마다 스윕 전극 전압과 끈·켬의 마지막 시도 반복 수·시도 수. 못 읽은 쪽 칸은 "-"다."""
    found = {side: {} if c is None else {int(p): (int(i), int(a)) for p, i, a in zip(c.point, c.iterations, c.attempts, strict=True)}
             for side, c in counts.items()}
    volts = {**biases["on"], **biases["off"]}
    rows = [f'<tr><th scope="row">{point}</th>{_cell(volts.get(point))}'
            + "".join(_cell(v) for side in ("off", "on") for v in found[side].get(point, (None, None))) + "</tr>"
            for point in sorted(found["off"].keys() | found["on"].keys())]
    if not rows:
        return ""
    head = _headers("점", "V (V)", "끈 반복", "끈 시도", "켬 반복", "켬 시도")
    return f'<p class="sub">{_esc(entry["off"])} → {_esc(entry["on"])}: 점마다 마지막 시도의 반복 수와 그 점의 시도 수</p>\n' + _table(head, "\n".join(rows))


def _newton(runs: dict[str, tuple[Run | None, str | None]], solves: dict[str, str | None], entry: dict) -> tuple[str, str, str]:
    """compare 항목 하나의 점별 Newton 반복 수 그림, 요약 표 행(끈·켬 두 줄), 점별 표."""
    counts: dict[str, PointCounts | None] = {}
    biases: dict[str, dict[int, float]] = {}
    reasons, rows = [], []
    for side in ("off", "on"):
        run, why = runs[side]
        counts[side], biases[side] = None, {}
        if run is not None:
            try:
                counts[side], biases[side] = _point_counts(run, solves[side]), _point_biases(run, solves[side])
            except _READ_ERRORS as exc:
                counts[side], why = None, f"{entry[side]}: {_read_reason(exc)}"
        if why:
            reasons.append(why)
        rows.append(_newton_row(entry, side, run, counts[side], why))
    caption = (f"{entry['off']} → {entry['on']}: 점별 마지막 시도의 Newton 반복 수. 끈 점·실선, 켬 x·파선, "
               "속 빈 원은 시도가 둘 이상인 점.")
    figure = _figure(figures_compare.iterations(counts["off"], counts["on"]), ("점별 Newton 반복 수 그래프", caption), "; ".join(reasons))
    return figure, "\n".join(rows), _point_table(entry, counts, biases)


def _find_check(card: dict | None, row: dict) -> dict | None:
    for check in ((card or {}).get("details") or {}).get("checks") or []:
        if (check.get("quantity"), check.get("off"), check.get("on")) == (row.get("quantity"), row.get("off"), row.get("on")):
            return check
    return None


def _judge_cell(check: dict | None, row: dict) -> str:
    reason = (check or {}).get("reason") or row.get("reason")
    if check is None:
        return f'<td>{_badge("na", "해당 없음")}<small>{_esc(reason or "카드에 이 양의 판정이 없다")}</small></td>'
    kind, label = STATUS_LABEL[bool(check.get("passed"))]
    return f'<td>{_badge(kind, label)}{f"<small>{_esc(reason)}</small>" if reason else ""}</td>'


def _pair_cell(row: dict) -> str:
    return f"<td>{_esc(row.get('off'))} → {_esc(row.get('on'))}</td>"


def _ratio_row(row: dict, check: dict | None) -> str:
    suffix = " V" if row.get("unit") == "V" else ""
    check = check or {}
    sign = "-" if "sign" not in check else f"{'+' if check['sign'] > 0 else '-'} {'맞음' if check.get('sign_ok') else '어긋남'}"
    return (f'<tr><th scope="row">{_esc(row.get("quantity"))}</th>{_pair_cell(row)}{_cell(row.get("off_value"))}'
            f'{_cell(row.get("on_value"))}{_cell(row.get("delta"), suffix)}{_cell(check.get("estimate"))}'
            f'{_cell(check.get("ratio"))}<td>{sign}</td>{_judge_cell(check or None, row)}</tr>')


def _unchanged_row(row: dict, check: dict | None) -> str:
    suffix = " V" if row.get("unit") == "V" else ""
    return (f'<tr><th scope="row">{_esc(row.get("quantity"))}</th>{_pair_cell(row)}{_cell(row.get("off_value"))}'
            f'{_cell(row.get("on_value"))}{_cell(row.get("delta"), suffix)}{_cell((check or {}).get("limit"), suffix)}'
            f"{_judge_cell(check, row)}</tr>")


def _table(head: str, body: str, css_class: str = "wide") -> str:
    return (f'<div style="overflow-x:auto">\n<table class="{css_class}">\n<thead><tr>{head}</tr></thead>\n<tbody>\n{body}\n</tbody>\n'
            "</table>\n</div>")


def _headers(*names: str) -> str:
    return "".join(f"<th>{name}</th>" for name in names)


def _cards_table(cards: list[dict]) -> str:
    head = _headers("ID", "제목", "판정", "값", "허용", "I_floor", "제외한 점")
    return _table(head, "\n".join(_card_row(c) for c in cards))


def _stem(child: dict) -> str:
    return child["label"].removesuffix(f".{child['solve']}")


def _diode_pairs(children: dict[str, dict], entry: dict) -> list[tuple[str, str]]:
    """스윕만 다른 같은 쌍(순방향 쌍과 그 구조의 다른 스윕 레이블 쌍, 예: 역방향)을 순서대로 돌려준다."""
    pairs = [(entry["off"], entry["on"])]
    off, on = children.get(entry["off"]), children.get(entry["on"])
    if off is None or on is None:
        return pairs
    for other in children.values():
        if _stem(other) == _stem(off) and other["solve"] != off["solve"]:
            twin = children.get(f"{_stem(on)}.{other['solve']}")
            if twin is not None:
                pairs.append((other["label"], twin["label"]))
    return pairs


def _anode_points(run: Run, solve: str) -> dict[int, tuple[float, float]]:
    columns = run.sweeps[solve].columns
    contact = _decl(run, solve)["contact"]
    return {int(p): (float(v), float(i)) for p, v, i in zip(columns["point"], columns[f"V_{contact}"], columns[f"I_{contact}"], strict=True)}


def _diode_diagnostic(batch_dir: Path, children: dict[str, dict], entries: list[dict]) -> str:
    """density gradient 절의 1단계 다이오드 스윕 점별 차 진단 표(판정은 DG_DIODE_RANGE만). 실패한 켬 스윕은 마지막 수렴점까지만 보이고 실패 행이 따른다."""
    lo, hi = DG_DIODE_RANGE
    body = []
    for entry in entries:
        if not entry.get("invariant"):
            continue
        for off_label, on_label in _diode_pairs(children, entry):
            runs = {}
            for side, label in (("off", off_label), ("on", on_label)):
                child = children.get(label)
                runs[side] = None if child is None else _load_child(batch_dir, child["path"])
            if runs["off"] is None or runs["on"] is None:
                missing = [label for label, side in ((off_label, "off"), (on_label, "on")) if runs[side] is None]
                body.append(f'<tr class="fail"><th scope="row">{_esc(on_label)}</th><td colspan="5">결과를 읽을 수 없다: {_esc(", ".join(missing))}</td></tr>')
                continue
            try:
                off = _anode_points(runs["off"], children[off_label]["solve"])
                on = _anode_points(runs["on"], children[on_label]["solve"])
            except _READ_ERRORS as exc:
                body.append(f'<tr class="fail"><th scope="row">{_esc(on_label)}</th><td colspan="5">{_esc(_read_reason(exc))}</td></tr>')
                continue
            for point in sorted(off):
                volts, i_off = off[point]
                if abs(volts) <= BIAS_TOLERANCE:
                    continue  # 열평형 점은 비교 대상이 아니다(B-13 다이오드 최대차와 같은 규칙)
                i_on = on.get(point, (None, None))[1]
                relative = None if i_on is None or i_off == 0.0 else abs(i_on / i_off - 1.0)
                in_range = "예" if lo - BIAS_TOLERANCE <= volts <= hi + BIAS_TOLERANCE else ""
                body.append(f'<tr><th scope="row">{_esc(on_label)}</th>{_cell(volts)}{_cell(i_off)}'
                            f'{_cell(i_on) if i_on is not None else "<td>수렴 안 함</td>"}{_cell(relative)}<td>{in_range}</td></tr>')
            if children[on_label]["status"] != "ok":
                reason = children[on_label].get("reason") or "-"
                body.append(f'<tr class="fail"><td colspan="6">{_esc(_failure(children[on_label]))}: {_esc(reason)}</td></tr>')
    if not body:
        return ""
    head = _headers("켬 스윕", "V (V)", "I 끈", "I 켬", "|켬/끈 − 1|", f"판정 범위({lo:g}–{hi:g} V)")
    return "<h3>다이오드 점별 차(진단)</h3>\n" + _table(head, "\n".join(body))


def _is_mosfet_entry(entry: dict) -> bool:
    return entry["model"] in (VS, VS_FULLJAC) or (entry["model"] in (IMPACT_IONIZATION, DENSITY_GRADIENT) and not entry.get("invariant"))


def _sweep_path(run: Run, solve: str) -> str:
    """스윕 선언의 바이어스 경로(다이오드): 열평형에서 스윕 전극을 시작 전압에서 끝 전압까지."""
    decl = _decl(run, solve)
    return f"열평형 → {decl['contact']} {'순방향' if decl['to'] >= 0 else '역방향'} {decl['from']:g}–{decl['to']:g} V"


def _bias_path_line(entries: list[dict], runs: list[dict], solves: list[dict]) -> str:
    """MOSFET 항목이 없는 절의 바이어스 경로 한 줄. 읽을 수 있는 자식 스윕 선언마다 경로를 만들어 서로 다르면 모두 쓴다."""
    paths = []
    for entry, entry_runs, entry_solves in zip(entries, runs, solves, strict=True):
        for side in ("off", "on"):
            run = entry_runs[side][0]
            if run is None:
                continue
            try:
                paths.append(_sweep_path(run, entry_solves[side]))
            except _READ_ERRORS:
                continue
    return f'<p class="sub">켜는 순서: {_esc(" / ".join(dict.fromkeys(paths)))}</p>' if paths else ""


def _hu_reference(batch_dir: Path, children: dict[str, dict], entries: list[dict], rows: list[dict]) -> str:
    """충돌 이온화 절의 진단 행: Hu 해석식 I_b/I_d(impact_ionization.md 식 7)와 시뮬레이션 ib_rel / Hu 비. 판정이 아니고 batch-extract.json·verify.json에는 넣지 않는다."""
    lines = []
    for entry in entries:
        if entry.get("invariant"):
            continue
        pair = f'{_esc(entry["off"])} → {_esc(entry["on"])}'
        try:
            hu = hu_body_current_ratio(load_structure(batch_dir / children[entry["off"]]["path"] / "input.yaml"), VTH_L0P50_LIN)
            ib_rel = next(_finite(r.get("delta")) for r in rows
                          if r.get("quantity") == "ib_rel" and (r.get("off"), r.get("on")) == (entry["off"], entry["on"]))
        except (KeyError, StopIteration, OSError, ValueError) as exc:
            lines.append(f'<p class="sub">{pair}: Hu 참고값을 계산할 수 없다({_esc(type(exc).__name__)})</p>')
            continue
        ratio = None if ib_rel is None else ib_rel / hu
        lines.append(f'<p class="sub">{pair}: Hu 해석식 I_b/I_d = {_num(hu)}, 시뮬레이션 ib_rel/Hu = {_num(ratio)}. 진단 참고값이고 판정이 아니다.</p>')
    return "\n".join(lines)


def _model_section(batch_dir: Path, children: dict[str, dict], model: str, entries: list[dict], rows: list[dict],
                   card: dict | None) -> str:
    """모델 하나의 절: 겹친 곡선, 차이 표, 바뀌지 않을 곳, 그 모델 카드, 점별 Newton 반복."""
    figures, newton_figures, newton_rows, point_tables, entry_runs, entry_solves = [], [], [], [], [], []
    for entry in entries:
        runs = {side: _compare_run(batch_dir, children, entry[side]) for side in ("off", "on")}
        solves = {side: (children.get(entry[side]) or {}).get("solve") for side in ("off", "on")}
        entry_runs.append(runs)
        entry_solves.append(solves)
        figures += _entry_figures(runs, solves, entry)
        figure, newton, point_table = _newton(runs, solves, entry)
        newton_figures.append(figure)
        newton_rows.append(newton)
        point_tables.append(point_table)
    diff, unchanged = [], []
    for row in rows:
        check = _find_check(card, row)
        if (check or {}).get("kind") == "unchanged" or (check is None and row.get("invariant")):
            unchanged.append(_unchanged_row(row, check))
        else:
            diff.append(_ratio_row(row, check))
    parts = [f'<section id="model-{re.sub(r"[^A-Za-z0-9]+", "-", model)}">', f"<h2>{_esc(model)}</h2>"]
    if any(_is_mosfet_entry(e) for e in entries):
        parts.append(f'<p class="sub">{TURN_ON_ORDER}</p>')
    else:
        parts.append(_bias_path_line(entries, entry_runs, entry_solves))
    parts += ["<h3>겹친 곡선</h3>", f'<div class="figs">\n{chr(10).join(figures)}\n</div>']
    parts += ["<h3>차이 표</h3>", _table(_headers("양", "쌍", "끈", "켬", "차이", "어림", "비", "부호", "판정"),
                                        "\n".join(diff) or '<tr><td colspan="9">판정하는 양이 없다</td></tr>', "wide xwide")]
    if model == IMPACT_IONIZATION:
        parts.append(_hu_reference(batch_dir, children, entries, rows))
    if unchanged:
        parts += ["<h3>바뀌지 않을 곳</h3>",
                  _table(_headers("양", "쌍", "끈", "켬", "값", "한도", "판정"), "\n".join(unchanged), "wide xwide")]
    parts += ["<h3>카드</h3>", _cards_table([card]) if card else '<p class="note">카드 없음</p>']
    parts += ["<h3>점별 Newton 반복</h3>", f'<div class="figs">\n{chr(10).join(newton_figures)}\n</div>',
              _table(_headers("쌍", "자식", "relative_error", "점", "반복 최대", "반복 평균", "시도 합", "재시도 점"), "\n".join(newton_rows), "wide xwide"),
              *point_tables]
    if model == DENSITY_GRADIENT:
        parts.append(_diode_diagnostic(batch_dir, children, entries))
    parts.append("</section>")
    return "\n".join(part for part in parts if part)


def _reference_rows(card: dict | None) -> str:
    """S4-4 카드 세부에서 기준 폴더 레이블마다 한 줄(판정·허용 대비 값·S2-1 덮개·S2-2·S2-3 최대차)."""
    details = (card or {}).get("details") or {}
    labels = details.get("labels")
    if not labels:
        return f'<tr><td colspan="8">{_esc(details.get("reason") or "목록에 reference가 없다")}</td></tr>'
    out = []
    for label, info in labels.items():
        s21, fields = info.get("s2_1") or {}, info.get("s2_2_s2_3") or {}
        kind, text = STATUS_LABEL[bool(info.get("passed"))]
        coverage = (f"{s21['n_points_compared']}/{s21['n_points']} ({s21['coverage']:.1%})"
                    if {"n_points_compared", "n_points", "coverage"} <= s21.keys() else "-")
        out.append(f'<tr class="{kind if kind == "fail" else ""}"><th scope="row">{_esc(label)}</th><td>{_badge(kind, text)}</td>'
                   f'{_cell(info.get("value"))}{_cell(s21.get("e_max"))}<td>{_esc(coverage)}</td>'
                   f'{_cell(fields.get("psi_max_v"))}{_cell(fields.get("carrier_rel_max"))}<td>{_esc(info.get("reason") or "-")}</td></tr>')
    return "\n".join(out)


def _diagnostic_rows(meta: dict) -> str:
    """batch.json `diagnostics_children`(레이블, 상태, 마지막 수렴점, 까닭)의 표 행."""
    out = []
    for row in meta.get("diagnostics_children") or []:
        kind, label = SWEEP_STATUS.get(row["status"], ("na", row["status"]))
        last = "-"
        if row.get("n_converged") is not None:
            last = f"{row['n_converged']}/{row['n_requested']}점"
            if row.get("last_converged_bias") is not None:
                last += f", V = {row['last_converged_bias']:g} V"
        out.append(f'<tr class="{kind if kind == "fail" else ""}"><th scope="row">{_esc(row["label"])}</th>'
                   f'<td>{_badge(kind, label)}</td><td>{_esc(last)}</td><td>{_esc(row.get("reason") or "-")}</td></tr>')
    return "\n".join(out) or '<tr><td colspan="4">진단 자식이 없다</td></tr>'


def _compare_page(batch_dir: Path, meta: dict, extract: dict, cards: list[dict]) -> str:
    children = {c["label"]: c for c in meta["children"]}
    entries = [e for e in meta.get("compare") or [] if isinstance(e, dict)]
    models = list(dict.fromkeys(e["model"] for e in entries))
    rows = [r for r in extract.get("comparisons") or [] if isinstance(r, dict)]
    by_id = {c["id"]: c for c in cards}
    section_cards = {f"S4-5:{model}" for model in models}
    sections = [
        _model_section(batch_dir, children, model, [e for e in entries if e["model"] == model],
                       [r for r in rows if r.get("model") == model], by_id.get(f"S4-5:{model}"))
        for model in models
    ]
    stats, _ = _summary(meta, cards)
    return COMPARE_PAGE.substitute(
        title=_esc(meta["name"]), css=CSS + MOSFET_CSS + BATCH_CSS + COMPARE_CSS,
        subtitle=f"모델 비교 배치 · 모델 {len(models)}개", stats=stats,
        cards="\n".join(_card_row(c) for c in cards if c["id"] not in section_cards),
        reference=_reference_rows(by_id.get("S4-4")), models="\n".join(sections), diagnostics=_diagnostic_rows(meta),
        children="\n".join(_child_row(batch_dir, c, {}) for c in meta["children"]),
    )


# 폭 비교(5단계) ---------------------------------------------------------------------------------

WIDTH_PAGE = Template(_PAGE_HEAD + "$pairs\n" + _PAGE_CHILDREN)
WIDTH_SIDES = ("3d", "2d")


def _width_curves(runs: dict[str, tuple[Run | None, str | None]], pair: dict, solve: str | None,
                  width: float | None) -> tuple[dict[str, Curve | None], list[str]]:
    """쌍 하나의 (I_3D, W·I_2D) 드레인 곡선(A)과 못 그린 쪽의 까닭. W가 없으면 2D 곡선은 그리지 않는다."""
    curves: dict[str, Curve | None] = {}
    reasons = []
    for side in WIDTH_SIDES:
        run, why = runs[side]
        curves[side] = None
        if run is not None:
            try:
                curve = _sweep_curve(run, solve, role="drain")
                if side == "2d":
                    if width is None:
                        raise _Unreadable("3D 자식 W가 없어 W·I_2D를 낼 수 없다")
                    curve = Curve(curve.x, curve.y * width)
                curves[side] = curve
            except _READ_ERRORS as exc:
                why = f"{pair[side]}: {_read_reason(exc)}"
        if why:
            reasons.append(why)
    return curves, reasons


def _width_errors(runs: dict[str, tuple[Run | None, str | None]], solve: str | None, width: float | None) -> dict[str, Curve]:
    """3D 자식 반도체 전극마다 점별 e_k = |I_3D − W·I_2D| / |W·I_2D| 대 V_g. S5-1과 같은 `compare_currents`로 바닥 아래 점은 뺀다."""
    run3, run2 = runs["3d"][0], runs["2d"][0]
    if run3 is None or run2 is None:
        raise _Unreadable("; ".join(why for _, why in runs.values() if why))
    if width is None:
        raise _Unreadable("3D 자식 W가 없다")
    volts = _point_biases(run3, solve)
    series = {}
    for contact in (c["name"] for c in run3.meta["mesh"]["contacts"] if c.get("type") == "ohmic"):
        entry = compare_currents(run3, run2, current=contact, scale_b=width).per_sweep[solve]
        points = [k for k in entry["compared"] if k in volts]
        series[contact] = Curve(np.array([volts[k] for k in points]), np.array([entry["e"][k] for k in points]))
    return series


def _width_contact_rows(card: dict | None, key: str, solve: str | None) -> str:
    """S5-1 카드 세부에서 이 쌍의 전극마다 e_max·덮개·비교한 점·제외한 점·상태 한 줄."""
    details = (card or {}).get("details") or {}
    row = (details.get("pairs") or {}).get(key)
    if not row:
        return f'<tr><td colspan="6">{_esc(details.get("reason") or "S5-1 카드에 이 쌍이 없다")}</td></tr>'
    out = []
    for contact, info in (row.get("contacts") or {}).items():
        sweep = (info.get("sweeps") or {}).get(solve) or {}
        coverage = _finite(sweep.get("coverage"))
        e_max = _finite(info.get("e_max"))
        if info.get("excluded"):
            # 전 스윕이 잡음 바닥 아래라 S5-1이 판정에서 뺀 전극: 실패가 아니라 중립 행이다.
            out.append(f'<tr><th scope="row">{_esc(contact)}</th>{_cell(e_max)}'
                       f'<td class="num">{"-" if coverage is None else f"{coverage:.1%}"}</td>{_cell(sweep.get("n_compared"))}'
                       f'{_cell(sweep.get("n_excluded"))}<td>{_badge("na", "판정 제외")}<small>{_esc(info["excluded"])}; '
                       f'max |I| {_num(_finite(info.get("i_abs_max")))} A, 문턱 {_num(_finite(info.get("threshold")))} A</small></td></tr>')
            continue
        ok = info.get("status") == "ok" and e_max is not None and e_max <= S5_1_LIMIT
        kind, text = STATUS_LABEL[ok]
        out.append(f'<tr class="{kind if kind == "fail" else ""}"><th scope="row">{_esc(contact)}</th>{_cell(e_max)}'
                   f'<td class="num">{"-" if coverage is None else f"{coverage:.1%}"}</td>{_cell(sweep.get("n_compared"))}'
                   f'{_cell(sweep.get("n_excluded"))}<td>{_badge(kind, text)}<small>{_esc(info.get("status"))}</small></td></tr>')
    return "\n".join(out) or '<tr><td colspan="6">전극이 없다</td></tr>'


def _width_value_row(row: dict | None, check: dict | None) -> str:
    """batch-extract.json 쌍 행(V_th V, SS mV/dec)과 S5-2 판정 한 줄."""
    if row is None:
        return '<tr><td colspan="10">batch-extract.json에 이 쌍이 없다</td></tr>'
    dvth = _finite(row.get("dvth"))
    if check is None or "passed" not in check:
        judge = f'<td>{_badge("na", "해당 없음")}</td>'
    else:
        kind, label = STATUS_LABEL[bool(check["passed"])]
        judge = f"<td>{_badge(kind, label)}</td>"
    return (f'<tr><th scope="row">{_esc(row.get("sweep") or "-")}</th>{_cell(row.get("v_d"))}{_cell(row.get("vth_3d"))}'
            f'{_cell(row.get("vth_2d"))}{_cell(None if dvth is None else dvth * 1e3)}{_cell(row.get("ss_3d"))}'
            f'{_cell(row.get("ss_2d"))}{_cell(row.get("ss_rel"))}{judge}<td>{_esc(row.get("reason") or "-")}</td></tr>')


def _xy_um(at: dict | None) -> str:
    if not at or not isinstance(at.get("xy"), list):
        return "-"
    return f"{at.get('region')} (" + ", ".join(_num(v * UM_PER_CM) for v in at["xy"]) + ")"


def _width_uniformity_row(card: dict | None, label: str) -> str:
    """S5-4 카드 세부에서 3D 자식 하나의 z 방향 최대 차(진단) 한 줄. 위치는 영역과 (x, y) µm다."""
    details = (card or {}).get("details") or {}
    row = (details.get("children") or {}).get(label)
    if not row:
        return f'<tr><td colspan="6">{_esc(details.get("reason") or "S5-4 카드에 이 자식이 없다")}</td></tr>'
    return (f'<tr><th scope="row">{_esc(row.get("sweep"))}</th>{_cell(row.get("point"))}{_cell(row.get("dpsi_max"))}'
            f'<td>{_esc(_xy_um(row.get("dpsi_at")))}</td>{_cell(row.get("dn_rel_max"))}<td>{_esc(_xy_um(row.get("dn_at")))}</td></tr>')


def _width_section(index: int, batch_dir: Path, children: dict[str, dict], pair: dict, row: dict | None,
                   cards: dict[str, dict]) -> str:
    """width_compare 쌍 하나의 절: 겹친 I_d–V_g(A), 점별 e_k, 전극별 S5-1, V_th·SS 표, S5-4 표."""
    runs = {side: _compare_run(batch_dir, children, pair[side]) for side in WIDTH_SIDES}
    solve = (children.get(pair["3d"]) or {}).get("solve")
    width = _finite((row or {}).get("width"))
    key = f"{pair['3d']}|{pair['2d']}"
    bias = _bias_text({"off": runs["3d"], "on": runs["2d"]}, {"off": solve, "on": (children.get(pair["2d"]) or {}).get("solve")})
    width_text = "-" if width is None else _num(width * UM_PER_CM)

    curves, reasons = _width_curves(runs, pair, solve, width)
    overlay = _figure(
        figures_compare.overlay(curves["3d"], curves["2d"], xlabel="$V_g$ (V)", ylabel="$|I_d|$ (A)", title="Id-Vg (log)",
                                log_y=True, labels=("3D", "W x 2D")),
        ("I_3D와 W·I_2D 겹친 |I_d|–V_g 로그 그래프",
         f"|I_d|–V_g(로그 축, A). 3D 자식 점·실선, 2D 자식 전류(A/cm) × W = {width_text} µm x·파선.{bias}"),
        "; ".join(reasons))
    try:
        series, why = _width_errors(runs, solve, width), ""
    except (*_READ_ERRORS, TypeError) as exc:
        series, why = {}, _read_reason(exc)
    if not why and not any(len(c.x) for c in series.values()):
        why = "바닥 위에서 비교한 점이 없다"
    errors = _figure(
        figures_compare.pointwise_error(series, limit=S5_1_LIMIT, xlabel="$V_g$ (V)"),
        ("점별 상대 오차 e_k 대 V_g 로그 그래프",
         (f"전극마다 e_k = |I_3D − W·I_2D| / |W·I_2D| 대 V_g(로그 축). 일점쇄선은 허용 {S5_1_LIMIT:.0%}. "
          "잡음 바닥(1000 × max(I_floor,3D, W·I_floor,2D)) 아래 점과 e_k = 0인 점은 뺀다.")),
        why)
    check = ((cards.get("S5-2") or {}).get("details") or {}).get("pairs", {}).get(f"{key}|{(row or {}).get('sweep')}")
    parts = [
        f'<section id="width-{index}">', f"<h2>{_esc(pair['3d'])} ↔ {_esc(pair['2d'])}</h2>",
        f'<p class="sub">W = {width_text} µm(3D 자식 run.json device.W). 전류 단위 A.</p>',
        "<h3>겹친 I_d–V_g와 점별 오차</h3>", f'<div class="figs">\n{overlay}\n{errors}\n</div>',
        "<h3>전극별 S5-1</h3>",
        _table(_headers("전극", "e_max", "덮개", "비교한 점", "제외한 점", "판정"), _width_contact_rows(cards.get("S5-1"), key, solve)),
        "<h3>V_th·SS</h3>",
        _table(_headers("스윕", "V_d (V)", "V_th 3D (V)", "V_th 2D (V)", "ΔV_th (mV)", "SS 3D (mV/dec)", "SS 2D (mV/dec)",
                        "SS 상대차", "S5-2", "까닭"), _width_value_row(row, check), "wide xwide"),
        "<h3>z 균일성(S5-4, 진단)</h3>",
        _table(_headers("스윕", "점", "max Δψ_z (V)", "위치 (µm)", "max Δn/n", "위치 (µm)"),
               _width_uniformity_row(cards.get("S5-4"), pair["3d"])),
        "</section>",
    ]
    return "\n".join(parts)


def _width_page(batch_dir: Path, meta: dict, extract: dict, cards: list[dict]) -> str:
    children = {c["label"]: c for c in meta["children"]}
    pairs = [p for p in meta.get("width_compare") or [] if isinstance(p, dict)]
    rows = [r for r in extract.get("pairs") or [] if isinstance(r, dict)]
    by_id = {c["id"]: c for c in cards}
    sections = [
        _width_section(i, batch_dir, children, pair,
                       next((r for r in rows if (r.get("3d"), r.get("2d")) == (pair["3d"], pair["2d"])), None), by_id)
        for i, pair in enumerate(pairs)
    ]
    stats, _ = _summary(meta, cards)
    return WIDTH_PAGE.substitute(
        title=_esc(meta["name"]), css=CSS + MOSFET_CSS + BATCH_CSS + COMPARE_CSS,
        subtitle=f"폭 비교 배치 · 쌍 {len(pairs)}개", stats=stats,
        cards="\n".join(_card_row(c) for c in cards), pairs="\n".join(sections),
        children="\n".join(_child_row(batch_dir, c, {}) for c in meta["children"]),
    )


# 나노(6단계 S6) ---------------------------------------------------------------------------

NANO_PAGE = Template(_PAGE_HEAD + "$nano\n" + _PAGE_CHILDREN)


def _nano_curves(batch_dir: Path, children: dict[str, dict], labels: tuple[str, str]) -> tuple[list[Curve | None], list[str]]:
    """두 자식의 드레인 곡선(A, 고정 바이어스 행)과 못 그린 쪽의 까닭."""
    curves: list[Curve | None] = []
    reasons = []
    for label in labels:
        run, why = _compare_run(batch_dir, children, label)
        curve = None
        if run is not None:
            try:
                curve = _sweep_curve(run, children[label]["solve"], role="drain")
            except _READ_ERRORS as exc:
                why = f"{label}: {_read_reason(exc)}"
        curves.append(curve)
        if why:
            reasons.append(why)
    return curves, reasons


def _ioff_cell(row: dict) -> str:
    ioff = _finite(row.get("ioff"))
    if ioff is not None and row.get("ioff_below_floor"):
        return f'<td class="num">&lt; 1000 I_floor ({_num(ioff)})</td>'
    return _cell(ioff)


def _ratio_cell(row: dict) -> str:
    ratio = _finite(row.get("ratio"))
    if ratio is not None and row.get("ratio_is_lower_bound"):
        return f'<td class="num">≥ {_num(ratio)}</td>'
    return _cell(ratio)


def _nano_length(side: dict) -> str:
    value = _finite(side.get("L"))
    return "-" if value is None else _num(value * NM_PER_CM)


def _nano_rows(nano: dict) -> str:
    """추출 표: 단채널 소자마다 한 줄(lin·sat), 장채널 끔·켬 한 줄씩(V_d 0.05 V 값만)."""
    out = []
    for row in nano.get("short") or []:
        lin, sat = row["lin"], row["sat"]
        out.append(
            f'<tr><th scope="row">{_esc(row["structure"])}</th><td>{_esc(_nano_length(lin))}</td>{_cell(_scaled(lin.get("W"), NM_PER_CM))}'
            f'{_cell(lin.get("vth"))}{_cell(sat.get("vth"))}{_cell(lin.get("ss"))}{_cell(row.get("dibl"))}'
            f'{_cell(row.get("ion"))}{_ioff_cell(row)}{_ratio_cell(row)}<td>{_esc(row.get("reason") or "-")}</td></tr>')
    long = nano.get("long")
    if long:
        for role in ("off", "dg"):
            side = long[role]
            reason = long.get("reason") if role == "dg" else None
            out.append(
                f'<tr><th scope="row">{_esc(side["label"])} (DG {"켬" if role == "dg" else "끔"})</th><td>{_esc(_nano_length(side))}</td>'
                f'{_cell(_scaled(side.get("W"), NM_PER_CM))}{_cell(side.get("vth"))}<td>-</td>{_cell(side.get("ss"))}'
                f'<td>-</td><td>-</td><td>-</td><td>-</td><td>{_esc(reason or "-")}</td></tr>')
    return "\n".join(out) or '<tr><td colspan="11">추출 행이 없다</td></tr>'


def _scaled(value: object, factor: float) -> float | None:
    number = _finite(value)
    return None if number is None else number * factor


def _nano_short_figure(batch_dir: Path, children: dict[str, dict], row: dict) -> str:
    labels = (row["lin"]["label"], row["sat"]["label"])
    (lin, sat), reasons = _nano_curves(batch_dir, children, labels)
    v_dd = _finite(row.get("v_dd"))
    sat_text = "-" if v_dd is None else f"{v_dd:g}"
    return _figure(
        figures_compare.overlay(lin, sat, xlabel="$V_g$ (V)", ylabel="$|I_d|$ (A)", title="Id-Vg (log)", log_y=True,
                                labels=("lin", "sat")),
        (f"{row['structure']} lin·sat |I_d|–V_g 로그 그래프",
         f"{row['structure']}: |I_d|–V_g(로그 축, A). lin(V_d = 0.05 V) 점·실선, sat(V_d = V_DD = {sat_text} V) x·파선."),
        "; ".join(reasons))


def _nano_long_section(batch_dir: Path, children: dict[str, dict], long: dict, cards: dict[str, dict]) -> str:
    """양자 보정 켬·끔 비교: 겹친 I_d–V_g, ΔV_th와 E_1/q(S6-3 카드 세부), 채널 가운데 n(y) 두 곡선, S6-4 표."""
    labels = (long["off"]["label"], long["dg"]["label"])
    (off, dg), reasons = _nano_curves(batch_dir, children, labels)
    idvg = _figure(
        figures_compare.overlay(off, dg, xlabel="$V_g$ (V)", ylabel="$|I_d|$ (A)", title="Id-Vg (log)", log_y=True,
                                labels=("DG off", "DG on")),
        ("양자 보정 켬·끔 |I_d|–V_g 겹친 로그 그래프",
         f"{labels[0]} → {labels[1]}: |I_d|–V_g(로그 축, A). density gradient 끔 점·실선, 켬 x·파선."),
        "; ".join(reasons))
    interface = long.get("interface") or {}
    profiles = []
    for role in ("off", "dg"):
        entry = interface.get(role) or {}
        profile = entry.get("profile")
        profiles.append(None if not profile else Curve(np.array(profile["depth_nm"]), np.array(profile["n"])))
    vg = _finite((interface.get("dg") or {}).get("vg"))
    profile_figure = _figure(
        figures_compare.overlay(*profiles, xlabel="depth from interface (nm)", ylabel="$n$ (cm$^{-3}$)",
                                title="n(y) at channel center", log_y=True, labels=("DG off", "DG on")),
        ("채널 가운데 n(y) 켬·끔 겹친 로그 그래프",
         "스윕 끝 필드에서 채널 가운데 x·z 선을 따라 계면에서의 깊이(nm)에 대한 전자 농도(로그 축)"
         + (f", V_g = {vg:g} V." if vg is not None else ".") + " 끔 점·실선, 켬 x·파선."),
        interface.get("reason") or "")
    s6_3 = (cards.get("S6-3") or {}).get("details") or {}
    shift = (f"<tr>{_cell(_scaled(long.get('dvth'), 1e3))}{_cell(s6_3.get('e1_mv'))}{_cell(s6_3.get('ratio'))}"
             f"<td>{_esc(s6_3.get('e1_reason') or '-')}</td></tr>")
    rows = []
    for role in ("off", "dg"):
        entry = interface.get(role) or {}
        rows.append(f'<tr><th scope="row">DG {"켬" if role == "dg" else "끔"}</th>{_cell(entry.get("point"))}{_cell(entry.get("vg"))}'
                    f'{_cell(entry.get("n_interface"))}{_cell(entry.get("peak_depth_nm"))}</tr>')
    parts = [
        '<section id="nano-long">', "<h2>양자 보정 켬·끔(장채널)</h2>",
        f'<div class="figs">\n{idvg}\n{profile_figure}\n</div>',
        "<h3>ΔV_th와 부띠 어림(S6-3)</h3>",
        _table(_headers("ΔV_th (mV)", "E_1/q (mV)", "ΔV_th/(E_1/q)", "어림 까닭"), shift),
        "<h3>계면 n과 봉우리(S6-4, 진단)</h3>",
        _table(_headers("쪽", "점", "V_g (V)", "계면 n (cm⁻³)", "봉우리 깊이 (nm)"), "\n".join(rows)),
        f'<p class="sub">계면 n(켬)/n(끔) = {_num(_finite(interface.get("n_ratio")))}.</p>',
        "</section>",
    ]
    return "\n".join(parts)


def _nano_page(batch_dir: Path, meta: dict, extract: dict, cards: list[dict]) -> str:
    children = {c["label"]: c for c in meta["children"]}
    nano = extract.get("nano") or {}
    short = [row for row in nano.get("short") or [] if isinstance(row, dict)]
    long = nano.get("long")
    by_id = {c["id"]: c for c in cards}
    sections = [
        '<section id="nano-table">', "<h2>추출 표</h2>",
        _table(_headers("소자", "L (nm)", "W_eff (nm)", "V_th lin (V)", "V_th sat (V)", "SS lin (mV/dec)", "DIBL (mV/V)",
                        "Ion (A)", "Ioff (A)", "Ion/Ioff", "까닭"), _nano_rows(nano), "wide xwide"),
        "</section>",
    ]
    if short:
        figures = "\n".join(_nano_short_figure(batch_dir, children, row) for row in short)
        sections += ['<section id="nano-short">', "<h2>단채널 소자 I_d–V_g</h2>", f'<div class="figs">\n{figures}\n</div>', "</section>"]
    if long:
        sections.append(_nano_long_section(batch_dir, children, long, by_id))
    stats, _ = _summary(meta, cards)
    return NANO_PAGE.substitute(
        title=_esc(meta["name"]), css=CSS + MOSFET_CSS + BATCH_CSS + COMPARE_CSS,
        subtitle=f"나노 배치 · 단채널 {len(short)}개 · 장채널 켬·끔 {'있음' if long else '없음'}", stats=stats,
        cards="\n".join(_card_row(c) for c in cards), nano="\n".join(sections),
        children="\n".join(_child_row(batch_dir, c, {}) for c in meta["children"]),
    )


# 갇힌 전하(멀티셀 M1) ----------------------------------------------------------------------

TRAP_PAGE = Template(_PAGE_HEAD + "$trap\n" + _PAGE_CHILDREN)
# 12열 쌍 표: 좁은 열에서 한글 낱말이 글자마다 꺾이지 않게 하고 가로로 민다(BATCH_CSS와 같은 overflow-x 상자 안). trap 페이지에만 더한다.
TRAP_CSS = "table.trap{min-width:68rem}\ntable.trap th,table.trap td{word-break:keep-all}\n"
MISSING = "값 없음"
TRAP_VALUES = ("vth_ref", "vth", "dvth", "dvth_analytic", "ratio")  # batch-extract.json 쌍 행에서 표에 싣는 값(열 순서)
COORDINATES = {"cartesian": "직교", "cylindrical": "원통"}


def _value_cell(value: object) -> str:
    """숫자 칸. 값이 없으면 "값 없음" 배지다(까닭은 그 행의 까닭 칸)."""
    number = _finite(value)
    return _cell(number) if number is not None else f'<td>{_badge("na", MISSING)}</td>'


def _trap_conc(batch_dir: Path, children: dict[str, dict], label: str) -> tuple[float | None, str | None]:
    """전하 자식 run.json의 전하 상자 농도(cm^-3)와 못 읽은 까닭. 추출·카드와 같은 `analytic.trap_inputs`로 읽는다."""
    child = children.get(label)
    if child is None:
        return None, f"{label}: 자식이 없다"
    try:
        inputs = trap_inputs(_read_json(batch_dir / child["path"] / "run.json"))
    except ResultsError as exc:
        return None, f"{label}: {exc.reason}"
    if "error" in inputs:
        return None, f"{label}: {inputs['error']}"
    return inputs["conc"], None


def _judge_badge(card: dict) -> str:
    """verify.json 카드 하나의 판정 배지(warning 등급의 실패는 경고)."""
    kind, label = STATUS_LABEL[card["passed"]]
    if card["passed"] is False and _is_warning(card):
        kind, label = "warn", "경고"
    return _badge(kind, label)


def _trap_judge(cards: dict[str, dict], card_id: str) -> str:
    """쌍 행의 SM1-1·SM1-1d 칸: verify.json 카드의 판정 배지와 값 |ratio − 1|. 까닭은 카드 절이 보인다."""
    card = cards.get(card_id)
    if card is None:
        return f'<td>{_badge("na", "해당 없음")}<small>verify.json에 이 카드가 없다</small></td>'
    value = _finite(card.get("value"))
    return f'<td>{_judge_badge(card)}{"" if value is None else f"<small>|ratio − 1| = {_num(value)}</small>"}</td>'


def _trap_missing(row: dict) -> list[str]:
    """쌍 행에서 값이 없는 표 열의 키."""
    return [key for key in TRAP_VALUES if _finite(row.get(key)) is None]


def _trap_row(batch_dir: Path, children: dict[str, dict], row: dict, cards: dict[str, dict]) -> str:
    """쌍 하나의 표 행. 값은 batch-extract.json 쌍 행에서 읽기만 하고, 없는 값은 "값 없음"과 까닭 칸이다.

    '까닭' 칸은 값 없음·판정 못 함의 까닭만 보인다. 값이 다 있는 쌍의 추출 경고(예: SS 창)는 `_pair_notes`가 보인다.
    """
    charged = str(row.get("charged"))
    conc, conc_why = _trap_conc(batch_dir, children, charged)
    missing = _trap_missing(row)
    reasons = [*(row.get("errors") or [] if missing else []), *(f"전제 밖: {premise}" for premise in row.get("premises") or [])]
    if missing:
        reasons.append("batch-extract.json에 값이 없다: " + ", ".join(missing))
    conc_cell = _cell(conc) if conc is not None else f'<td>{_badge("na", MISSING)}<small>{_esc(conc_why)}</small></td>'
    return (f'<tr><th scope="row">{_esc(charged)}</th><td>{_esc(row.get("reference"))}</td>'
            f'<td>{COORDINATES.get(row.get("coordinates"), "-")}</td>{conc_cell}'
            + "".join(_value_cell(row.get(key)) for key in TRAP_VALUES)
            + f'{_trap_judge(cards, f"SM1-1/{charged}")}{_trap_judge(cards, f"SM1-1d/{charged}")}'
            f'<td>{_esc("; ".join(reasons) or "-")}</td></tr>')


def _pair_notes(rows: list[dict], missing: Callable[[dict], list[str]]) -> str:
    """값이 다 있는 쌍의 추출 경고를 쌍 레이블과 문구로 보이는 '추출 참고' 목록(없으면 빈 글)."""
    items = [f"<li>{_esc(row.get('charged'))}: {_esc(error)}</li>" for row in rows if not missing(row) for error in row.get("errors") or []]
    return "<h3>추출 참고</h3>\n<ul>\n" + "\n".join(items) + "\n</ul>" if items else ""


def _trap_planar(block: dict, rows: list[dict]) -> str:
    """평면 극한 소절: 원통 쌍마다 R0(nm)·ratio_sim·ratio_analytic과 그 둘의 상대차(SM1-3 값의 항)."""

    def label(index: object) -> str:
        known = isinstance(index, int) and not isinstance(index, bool) and 0 <= index < len(rows)
        return str(rows[index].get("charged")) if known else f"쌍 {index}"

    body = []
    for entry in block.get("cylindrical") or []:
        sim, analytic = _finite(entry.get("ratio_sim")), _finite(entry.get("ratio_analytic"))
        gap = None if sim is None or not analytic else sim / analytic - 1.0
        body.append(f'<tr><th scope="row">{_esc(label(entry.get("pair")))}</th>{_value_cell(_scaled(entry.get("r0"), NM_PER_CM))}'
                    f"{_value_cell(sim)}{_value_cell(analytic)}{_value_cell(gap)}</tr>")
    base = block.get("cartesian")
    base_text = "직교 기준 쌍이 없다" if base is None else f"직교 기준 쌍: {label(base)}"
    notes = "".join(f'\n<p class="note">{_esc(error)}</p>' for error in block.get("errors") or [])
    head = _headers("원통 쌍(전하 자식)", "R0 (nm)", "ratio_sim", "ratio_analytic", "ratio_sim/ratio_analytic − 1")
    return ("<h3>평면 극한(SM1-3)</h3>\n"
            '<p class="sub">ratio_sim = ΔV_th(원통)/ΔV_th(직교), ratio_analytic = 해석식끼리의 같은 비. R0는 채널 안쪽 반지름. '
            f"{_esc(base_text)}.</p>\n"
            + _table(head, "\n".join(body) or '<tr><td colspan="5">원통 쌍이 없다</td></tr>') + notes)


def _legend_name(label: str) -> str:
    """그림 범례에 쓸 자식 이름: 그림 안 글자는 ASCII뿐이고 `$`는 mathtext를 열지 않게 막는다."""
    return label.encode("ascii", "replace").decode("ascii").replace("$", "\\$")


def _trap_figure(batch_dir: Path, children: dict[str, dict], rows: list[dict]) -> str:
    """쌍의 기준·전하 자식 겹친 |I_d|–V_g 하나. 여러 쌍이 같이 쓰는 자식은 한 번만 그리고, 못 그린 자식은 까닭을 적는다."""
    roles: dict[str, bool] = {}  # 레이블 -> 기준 자식인가(처음 나온 역할)
    for row in rows:
        for key, reference in (("reference", True), ("charged", False)):
            roles.setdefault(str(row.get(key)), reference)
    curves, reasons = [], []
    for label, reference in roles.items():
        run, why = _compare_run(batch_dir, children, label)
        if run is not None:
            try:
                curve = _sweep_curve(run, children[label]["solve"], role="drain")
                curves.append(GateCurve(_legend_name(label), curve.x, curve.y, run.meta["units"]["terminal_current"], reference))
            except _READ_ERRORS as exc:
                why = f"{label}: {_read_reason(exc)}"
        if why:
            reasons.append(why)
    units = ", ".join(dict.fromkeys(curve.unit for curve in curves)) or "-"
    caption = f"쌍의 기준·전하 자식 |I_d|–V_g(로그 축, {units}). 기준(전하 없는) 자식 점·실선, 전하 자식 x·파선."
    return _figure(figures_batch.id_vg_trap(curves), ("갇힌 전하 쌍 기준·전하 |I_d|–V_g 겹친 로그 그래프", caption), "; ".join(reasons))


def _trap_page(batch_dir: Path, meta: dict, extract: dict, cards: list[dict]) -> str:
    children = {c["label"]: c for c in meta["children"]}
    rows = [row for row in extract.get("pairs") or [] if isinstance(row, dict)]
    by_id = {c["id"]: c for c in cards}
    block = extract.get("planar_limit")
    head = _headers("전하 자식", "기준 자식", "좌표계", "conc (cm⁻³)", "V_th 기준 (V)", "V_th (V)", "ΔV_th (V)", "해석식 ΔV_th (V)",
                    "ratio", "SM1-1", "SM1-1d", "까닭")
    body = "\n".join(_trap_row(batch_dir, children, row, by_id) for row in rows) or '<tr><td colspan="12">쌍이 없다</td></tr>'
    parts = [
        '<section id="trap">', "<h2>갇힌 전하 ΔV_th</h2>",
        '<p class="sub">ΔV_th = V_th(전하 자식) − V_th(기준 자식)(정전류법), ratio = ΔV_th / 해석식 ΔV_th'
        "(fixed_charge.md 식 4–6). conc는 전하 상자의 고정 전하 농도(부호 있음).</p>",
        _table(head, body, "wide xwide trap"),
        _pair_notes(rows, _trap_missing),
        *([_trap_planar(block, rows)] if isinstance(block, dict) else []),
        "<h3>겹친 I_d–V_g</h3>", f'<div class="figs">\n{_trap_figure(batch_dir, children, rows)}\n</div>',
        "</section>",
    ]
    stats, _ = _summary(meta, cards)
    return TRAP_PAGE.substitute(
        title=_esc(meta["name"]), css=CSS + MOSFET_CSS + BATCH_CSS + COMPARE_CSS + TRAP_CSS,
        subtitle=f"갇힌 전하 배치 · 쌍 {len(rows)}개 · 평면 극한 {'있음' if isinstance(block, dict) else '없음'}", stats=stats,
        cards="\n".join(_card_row(c) for c in cards), trap="\n".join(parts),
        children="\n".join(_child_row(batch_dir, c, {}) for c in meta["children"]),
    )


# 스트링 간섭(멀티셀 M2) -------------------------------------------------------------------

INTERFERENCE_PAGE = Template(_PAGE_HEAD + "$interference\n" + _PAGE_CHILDREN)
# 12열 쌍 표: 좁은 열에서 한글 낱말이 글자마다 꺾이지 않게 한다(좁은 화면은 overflow-x 상자 안에서 가로로 민다).
# interference 페이지에만 더한다.
INTERFERENCE_CSS = "table.pairs th,table.pairs td{word-break:keep-all}\n"
PAIR_CARDS = ("SM2-1b", "SM2-3")  # 쌍 표의 판정 열: 그 쌍이 든 간격 묶음의 카드(카드 id는 `<이 이름>/<묶음 키>`)
MV_PER_V = 1e3
SPACING_FIGURE = "interference_vs_spacing"  # 그림 상자 id `fig-<키>`
# 쌍 행에서 표에 싣는 값: (batch-extract.json 키, 표 단위로 바꾸는 배수)(열 순서). 간격 nm, V_th V, ΔV_th mV.
PAIR_VALUES = (("spacing", NM_PER_CM), ("vth_ref", 1.0), ("vth", 1.0), ("dvth", MV_PER_V))


def _batch_extract(batch_dir: Path, kind: str, mismatch: str = "batch-extract.json이 {kind} 형식이 아니다") -> tuple[dict, str | None]:
    """batch-extract.json(그 kind)과 못 읽은 까닭. 못 읽으면 빈 문서다(페이지는 카드 절과 빈 표로 만든다).

    간섭 페이지와 셀 패턴·읽기 대조 페이지(`report.batch_pattern`)가 같이 쓴다. `mismatch`는 kind가 다를 때의 까닭 문구(`{kind}` 자리에 kind)다.
    """
    try:
        doc = _read_json(batch_dir / "batch-extract.json")
    except ResultsError as exc:
        return {}, exc.reason
    if doc.get("kind") != kind:
        return {}, mismatch.format(kind=kind)
    return doc, None


def _bound_card_row(card: dict) -> str:
    """카드 절의 행. 한도가 하한인 카드(details.bound가 `LOWER_BOUND`, 상태와 무관)는 허용 칸을 "≥ 한도"로 적는다."""
    row = _card_row(card)
    if (card.get("details") or {}).get("bound") != LOWER_BOUND:
        return row
    limit = f'{_sci(card["limit"])} {_esc(card["unit"])}</td>'
    return row.replace(f'<td class="num">{limit}', f'<td class="num">≥ {limit}', 1)


def _card_cell(card: dict | None) -> str:
    """판정 칸: 카드의 판정 배지(값과 까닭은 카드 절이 보인다). 카드가 없으면 "-"다."""
    return f"<td>{'-' if card is None else _judge_badge(card)}</td>"


def _pair_missing(row: dict) -> list[str]:
    """쌍 행에서 값이 없는 표 열의 키."""
    return [key for key, _ in PAIR_VALUES if _finite(row.get(key)) is None]


def _reasons(missing: list[str], errors: list[str]) -> str:
    """'까닭' 칸: 값이 없을 때만 추출 까닭과 없는 키를 보인다(값이 다 있으면 "-")."""
    if not missing:
        return "<td>-</td>"
    return f'<td>{_esc("; ".join([*errors, "batch-extract.json에 값이 없다: " + ", ".join(missing)]))}</td>'


def _pair_row(index: int, row: dict, cards: list[dict]) -> str:
    """간섭 쌍 하나의 표 행. 판정 칸은 details.pairs에 이 쌍 번호가 든 카드(간격 묶음의 SM2-1b·SM2-3)다."""
    programmed = row.get("programmed")
    where = _esc(", ".join(f"{p:+d}" for p in programmed)) if programmed is not None else _badge("na", MISSING)
    judged = {card["id"].split("/")[0]: card for card in cards if index in ((card.get("details") or {}).get("pairs") or [])}
    return (f'<tr><th scope="row">{_esc(row.get("charged"))}</th><td>{_esc(row.get("reference"))}</td>'
            f'<td>{_esc(row.get("cell") or "-")}</td>{_cell(row.get("n_wl"))}'
            f'{_value_cell(_scaled(row.get("spacing"), NM_PER_CM))}<td>{where}</td>'
            + "".join(_value_cell(_scaled(row.get(key), factor)) for key, factor in PAIR_VALUES[1:])
            + "".join(_card_cell(judged.get(name)) for name in PAIR_CARDS)
            + f'{_reasons(_pair_missing(row), row.get("errors") or [])}</tr>')


def _spacing_figure(groups: list[dict]) -> str:
    limits = ", ".join(f"{card_id} {_num(CARDS_SM2[card_id][1] * MV_PER_V)} mV" for card_id, _, _ in figures_batch.SPACING_LIMITS)
    caption = ("|ΔV_th|(mV, 로그 축) 대 선택 WL과 가장 가까운 WL의 간격(nm). 묶음(WL 수·선택 셀·프로그램 이웃이 같은 쌍)마다 한 선. "
               f"수평선은 카드 한도({limits}): SM2-1b는 최원 간격 값의 상한, SM2-3은 최근접 간격 값의 하한.")
    note = "" if figures_batch.interference_series(groups) else "간격과 ΔV_th가 다 있는 쌍이 없다"
    return _figure(figures_batch.interference_vs_spacing(groups), ("|ΔV_th| 대 WL 간격 로그 그래프", caption), note)


def _single_table(single: dict, rows: list[dict], card: dict | None) -> str:
    """단일 셀 소절: 최원 간격 기준 자식 V_th와 단일 셀 V_th의 차 dv, 식 S8 어림 dv_series와 잔차(SM2-1a details, 진단)."""
    far = single.get("far_pair")
    known = isinstance(far, int) and not isinstance(far, bool) and 0 <= far < len(rows)
    series = single.get("series") or {}
    values = {"vth": single.get("vth"), "vth_far": single.get("vth_far"), "dv": _scaled(single.get("dv"), MV_PER_V),
              "dv_series": _scaled(series.get("dv_series"), MV_PER_V),
              "residual": _scaled(((card or {}).get("details") or {}).get("residual"), MV_PER_V)}
    missing = [key for key, value in values.items() if _finite(value) is None]
    body = (f'<tr><th scope="row">{_esc(single.get("label"))}</th>{_value_cell(values["vth"])}'
            f'<td>{_esc(rows[far].get("reference")) if known else _badge("na", MISSING)}</td>'
            + "".join(_value_cell(values[key]) for key in ("vth_far", "dv", "dv_series", "residual"))
            + f'{_card_cell(card)}'
            f'{_reasons(missing, [*(single.get("errors") or []), *(series.get("errors") or [])])}</tr>')
    head = _headers("단일 셀 자식", "V_th (V)", "최원 간격 기준 자식", "최원 V_th (V)", "dv (mV)", "dv_series (mV)", "잔차 (mV)",
                    "SM2-1a", "까닭")
    return ("<h3>단일 셀 대조</h3>\n"
            '<p class="sub">dv = V_th(최원 간격 기준 자식) − V_th(단일 셀). dv_series는 통과 WL 직렬 저항 어림'
            "(multicell/string.md 식 S8), 잔차 = dv − dv_series(진단, 판정에 쓰지 않는다).</p>\n" + _table(head, body, "wide xwide"))


def _mirror_table(mirror: list[dict], cards: dict[str, dict]) -> str:
    body = []
    for row in mirror:
        card = cards.get(f"SM2-2/{row.get('a')}")
        body.append(f'<tr><th scope="row">{_esc(row.get("a"))}</th><td>{_esc(row.get("b"))}</td>'
                    f'{_value_cell(_scaled(row.get("dvth_a"), MV_PER_V))}{_value_cell(_scaled(row.get("dvth_b"), MV_PER_V))}'
                    f'{_value_cell(row.get("rel"))}{_card_cell(card)}</tr>')
    head = _headers("a", "b", "ΔV_th a (mV)", "ΔV_th b (mV)", "rel", "SM2-2")
    return ('<h3>거울 쌍</h3>\n<p class="sub">rel = |ΔV_th a − ΔV_th b| / 두 |ΔV_th|의 평균.</p>\n' + _table(head, "\n".join(body)))


def _symmetric_table(symmetric: list[dict], cards: dict[str, dict]) -> str:
    body = []
    for row in symmetric:
        card = cards.get(f"SM2-2s/{row.get('label')}")
        missing = [key for key in ("max_abs_dpsi", "unmatched") if _finite(row.get(key)) is None]
        body.append(f'<tr><th scope="row">{_esc(row.get("label"))}</th>{_value_cell(row.get("max_abs_dpsi"))}'
                    f'{_value_cell(row.get("unmatched"))}{_card_cell(card)}'
                    f'{_reasons(missing, row.get("errors") or [])}</tr>')
    head = _headers("대칭 패턴 자식", "max|Δψ| (V)", "짝 없는 노드", "SM2-2s", "까닭")
    return ('<h3>대칭 패턴 열평형 전위</h3>\n<p class="sub">점 0 전위를 (r, z)와 (r, Z − z)로 짝지은 |ψ − ψ_거울|의 최댓값.</p>\n'
            + _table(head, "\n".join(body)))


def _superposition_table(entries: list[dict]) -> str:
    body = [f'<tr><th scope="row">{_esc(entry.get("reference"))}</th>'
            + "".join(_value_cell(_scaled(entry.get(key), MV_PER_V)) for key in ("both", "sum", "diff")) + "</tr>" for entry in entries]
    head = _headers("기준 자식", "두 이웃 ΔV_th (mV)", "한 이웃씩의 합 (mV)", "차 (mV)")
    return "<h3>중첩</h3>\n" + _table(head, "\n".join(body))


def _interference_page(batch_dir: Path, meta: dict, cards: list[dict]) -> str:
    extract, unreadable = _batch_extract(batch_dir, INTERFERENCE_KIND)
    rows = [row for row in extract.get("pairs") or [] if isinstance(row, dict)]
    groups = extract.get("groups") or []
    by_id = {c["id"]: c for c in cards}
    single, mirror, symmetric, superposition = (extract.get(key) for key in ("single", "mirror", "symmetric", "superposition"))
    head = _headers("전하 자식", "기준 자식", "셀", "WL 수", "간격 (nm)", "프로그램 이웃", "V_th 기준 (V)", "V_th (V)", "ΔV_th (mV)",
                    *PAIR_CARDS, "까닭")
    body = "\n".join(_pair_row(i, row, cards) for i, row in enumerate(rows)) or '<tr><td colspan="12">쌍이 없다</td></tr>'
    parts = [
        '<section id="interference">', "<h2>이웃 셀 간섭 ΔV_th</h2>",
        '<p class="sub">ΔV_th = V_th(전하 자식) − V_th(기준 자식)(정전류법, 선택 셀). 프로그램 이웃은 선택 WL에서 센 WL 자리'
        "(−1·+1이 바로 옆)이고 간격은 선택 WL과 가장 가까운 WL의 gate 사이 거리다.</p>",
        *([f'<p class="note">{_esc(unreadable)}</p>'] if unreadable else []),
        _table(head, body, "wide xwide pairs"),
        _pair_notes(rows, _pair_missing),
        "<h3>간격에 따른 간섭</h3>", f'<div class="figs" id="fig-{SPACING_FIGURE}">\n{_spacing_figure(groups)}\n</div>',
        *([_single_table(single, rows, by_id.get("SM2-1a"))] if isinstance(single, dict) else []),
        *([_mirror_table(mirror, by_id)] if mirror else []),
        *([_symmetric_table(symmetric, by_id)] if symmetric else []),
        *([_superposition_table(superposition)] if superposition else []),
        "</section>",
    ]
    stats, _ = _summary(meta, cards)
    return INTERFERENCE_PAGE.substitute(
        title=_esc(meta["name"]), css=CSS + MOSFET_CSS + BATCH_CSS + COMPARE_CSS + INTERFERENCE_CSS,
        subtitle=f"스트링 간섭 배치 · 쌍 {len(rows)}개 · 간격 묶음 {len(spacing_groups(groups))}개", stats=stats,
        cards="\n".join(_bound_card_row(c) for c in cards), interference="\n".join(part for part in parts if part),
        children="\n".join(_child_row(batch_dir, c, {}) for c in meta["children"]),
    )


def _write_report(batch_dir: Path, page: str) -> Path:
    path = batch_dir / "report.html"
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(page)
    return path


def _verify_cards(batch_dir: Path) -> list[dict]:
    verify = _read_json(batch_dir / "verify.json")
    if verify.get("schema_version") != VERIFY_SCHEMA_VERSION:
        raise ValueError(f"{batch_dir / 'verify.json'}: 지원하지 않는 schema_version {verify.get('schema_version')!r}"
                         f"(지원: {VERIFY_SCHEMA_VERSION})")
    return verify["cards"]


def build_batch_report(batch_dir: Path) -> Path:
    """batch_dir/report.html을 쓰고 경로를 돌려준다. batch.json·batch-extract.json·verify.json이 있어야 한다(모델 비교 배치는 비교 추출이 있어야 한다).

    스트링 간섭 배치(batch.json `interference`)는 batch-extract.json을 못 읽어도 verify.json 카드로 페이지를 만든다.
    셀 패턴·읽기 대조 배치(batch.json `pattern`·`read_check`, 멀티셀 M3)의 페이지는 `report.batch_pattern`이 만들고 같은 규칙이다.
    """
    batch_dir = Path(batch_dir)
    meta = load_batch_meta(batch_dir)
    if meta.get("interference"):
        return _write_report(batch_dir, _interference_page(batch_dir, meta, _verify_cards(batch_dir)))
    if meta.get("pattern") or meta.get("read_check"):
        from opentcad.report import batch_pattern  # 그 모듈이 이 모듈의 페이지 틀을 쓴다(순환 import를 피해 여기서 부른다)

        page = batch_pattern.pattern_page if meta.get("pattern") else batch_pattern.read_check_page
        return _write_report(batch_dir, page(batch_dir, meta, _verify_cards(batch_dir)))
    extract = _read_json(batch_dir / "batch-extract.json")
    cards = _verify_cards(batch_dir)
    if extract.get("kind") == MODEL_COMPARE_KIND:
        return _write_report(batch_dir, _compare_page(batch_dir, meta, extract, cards))
    if extract.get("kind") == WIDTH_COMPARE_KIND:
        return _write_report(batch_dir, _width_page(batch_dir, meta, extract, cards))
    if extract.get("kind") == NANO_KIND:
        return _write_report(batch_dir, _nano_page(batch_dir, meta, extract, cards))
    if extract.get("kind") == TRAP_KIND:
        return _write_report(batch_dir, _trap_page(batch_dir, meta, extract, cards))
    children = {c["label"]: c for c in meta["children"]}
    points, liu_why = _points(batch_dir, children, extract)
    v_dd = _finite(extract.get("v_dd"))
    liu_note = _liu_dropped(points, liu_why, extract["table"])

    series = {"vth_vs_l": figures_batch.vth_vs_l(points, v_dd), "dvth_vs_l": figures_batch.dvth_vs_l(points),
              "dibl_vs_l": figures_batch.dibl_vs_l(points)}
    figures = [_figure(series[name], captions, _figure_note(name, points, extract, liu_note)) for name, captions in SERIES_CAPTIONS.items()]
    extract_rows = {r["label"]: r for r in extract["children"]}
    problems = "".join(f'\n<p class="note">{_esc(e)}</p>' for e in extract["errors"])
    stats, subtitle = _summary(meta, cards)
    page = PAGE.substitute(
        title=_esc(meta["name"]), css=CSS + MOSFET_CSS + BATCH_CSS, subtitle=subtitle, stats=stats,
        cards="\n".join(_card_row(c) for c in cards),
        lengths="\n".join(_length_row(r, p, liu_why[r["L"]]) for r, p in zip(extract["table"], points, strict=True))
        or '<tr><td colspan="10">L 표가 비었다</td></tr>',
        problems=problems, figures="\n".join(figures), unit=_esc(_current_unit(batch_dir, meta["children"])),
        idvg="\n".join(_idvg_figure(batch_dir, children, extract, r, v_dd) for r in extract["table"])
        or '<p class="note">그림 없음: L 표가 비었다</p>',
        children="\n".join(_child_row(batch_dir, c, extract_rows) for c in meta["children"]),
    )
    return _write_report(batch_dir, page)
