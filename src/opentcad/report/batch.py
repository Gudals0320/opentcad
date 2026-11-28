"""배치 폴더 하나에서 오프라인 단일 report.html을 만든다(계획 E-13).

입력은 batch.json, batch-extract.json, 배치 verify.json과 L별 I_d–V_g를 그릴 자식 run뿐이다. 값은 다시 구하지 않고 읽기만 한다.
Liu 참고값(ΔV_th·DIBL)만 카드와 같은 함수(`verify.analytic.liu_inputs`·`liu_reference`)로 L마다 자식 run.json에서 계산한다.
그림은 SVG base64 data URI <img>이고 JS·외부 링크·외부 파일이 없다. 스타일·배지·카드 행·그림 상자는 `report.html`을 다시 쓴다.
같은 입력이면 바이트가 같다(시각·경로·호스트를 넣지 않는다). 계산할 수 없는 칸은 "해당 없음"과 까닭이고, 그릴 수 없는 그림은 비우고 "그림 없음: 까닭"이다.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from string import Template
from urllib.parse import quote

from opentcad.report import figures_batch
from opentcad.report.figures_batch import LengthPoint, blank, gate_curve
from opentcad.report.html import (
    CSS,
    MOSFET_CSS,
    SWEEP_STATUS,
    VERIFY_SCHEMA_VERSION,
    _badge,
    _card_row,
    _esc,
    _figure,
    _num,
)
from opentcad.results import ResultsError, Run, load_batch_meta, load_run
from opentcad.results.batch import LENGTH_RTOL
from opentcad.results.extraction import LINEAR_DRAIN_VOLTAGE
from opentcad.verify.analytic import liu_inputs, liu_reference

UM_PER_CM = 1e4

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

PAGE = Template("""<!doctype html>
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
<section id="lengths">
<h2>L 표</h2>
<div style="overflow-x:auto">
<table class="wide xwide">
<thead><tr><th>L (µm)</th><th>V_th(0.05 V) (V)</th><th>V_th(V_DD) (V)</th><th>ΔV_th (mV)</th><th>Liu ΔV_th (mV)</th><th>DIBL (mV/V)</th><th>Liu DIBL (mV/V)</th><th>Ion (A/cm)</th><th>Ioff (A/cm)</th><th>Ion/Ioff</th></tr></thead>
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
<section id="children">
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
""")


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
    children = meta["children"]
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
    ]
    stats = "".join(f'<div class="stat {kind}"><b>{_esc(value)}</b><span>{label}</span></div>' for kind, value, label in tiles)
    return stats, f'배치 · mesh-check {"예" if meta.get("mesh_check") else "아니오"}'


def build_batch_report(batch_dir: Path) -> Path:
    """batch_dir/report.html을 쓰고 경로를 돌려준다. batch.json·batch-extract.json·verify.json이 있어야 한다."""
    batch_dir = Path(batch_dir)
    meta = load_batch_meta(batch_dir)
    extract = _read_json(batch_dir / "batch-extract.json")
    verify = _read_json(batch_dir / "verify.json")
    if verify.get("schema_version") != VERIFY_SCHEMA_VERSION:
        raise ValueError(f"{batch_dir / 'verify.json'}: 지원하지 않는 schema_version {verify.get('schema_version')!r}"
                         f"(지원: {VERIFY_SCHEMA_VERSION})")
    cards = verify["cards"]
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
        problems=problems, figures="\n".join(figures),
        idvg="\n".join(_idvg_figure(batch_dir, children, extract, r, v_dd) for r in extract["table"])
        or '<p class="note">그림 없음: L 표가 비었다</p>',
        children="\n".join(_child_row(batch_dir, c, extract_rows) for c in meta["children"]),
    )
    path = batch_dir / "report.html"
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(page)
    return path
