"""셀 패턴(pattern)·읽기 대조(read_check) 배치의 report.html 페이지(멀티셀 M3). `report.batch.build_batch_report`가 부른다.

머리·카드 절·자식 절은 다른 배치 페이지와 같은 틀(`report.batch`)이다. 값은 batch-extract.json(kind `pattern`·`read_check`,
format.md "패턴(pattern)"·"읽기 대조(read_check)")과 verify.json SM3 카드에서 읽기만 한다.
패턴 페이지는 pattern 절(위치별 V_th 그림, 상태별 ΔV_th 히스토그램, 위치×상태 V_th 통계 표, 인접 상태 마진 표, 거울·중첩 진단 표,
패턴 자식 표)을, 읽기 대조 페이지는 read-check 절(읽기 대 스윕 표, 읽는 차례 표)을 쓴다.
batch-extract.json을 못 읽어도 카드 절(판정 못 함과 까닭)과 빈 표로 페이지를 만든다. 같은 입력이면 바이트가 같다.
"""

from __future__ import annotations

from pathlib import Path
from string import Template

from opentcad.report import figures_pattern
from opentcad.report.batch import (
    _PAGE_CHILDREN,
    _PAGE_HEAD,
    BATCH_CSS,
    COMPARE_CSS,
    MISSING,
    MV_PER_V,
    _bound_card_row,
    _child_row,
    _finite,
    _headers,
    _read_json,
    _scaled,
    _summary,
    _table,
    _value_cell,
)
from opentcad.report.html import CSS, MOSFET_CSS, _badge, _esc, _figure, _sci
from opentcad.results import ResultsError
from opentcad.results.batch_pattern import PATTERN_KIND, READ_CHECK_KIND

PATTERN_PAGE = Template(_PAGE_HEAD + "$body\n" + _PAGE_CHILDREN)
# 열이 많은 표: 좁은 열에서 한글 낱말이 글자마다 꺾이지 않게 한다(좁은 화면은 overflow-x 상자 안에서 가로로 민다).
PATTERN_CSS = "table.pattern th,table.pattern td{word-break:keep-all}\n"
UV_PER_V = 1e6
STATS = ("mean", "std", "min", "max", "p05", "p50", "p95")  # 통계 표의 값 열(batch-extract.json stats 키, count 다음 순서)
MARGIN_VALUES = ("max_low", "min_high", "margin", "v_read")  # 마진 표의 값 열(batch-extract.json 마진 키)
ALL_POSITIONS = "전체"
FIGURES = {
    "vth_by_position": (figures_pattern.vth_by_position, "위치별 V_th 점·상자 그래프",
                        "WL 위치마다 셀 V_th(V). 상태마다 색과 표식이 다르다. 점은 그 위치의 셀이 그 상태인 패턴 하나이고 "
                        "가로 자리는 값 순서다. 상자는 p25–p75, 가운데 선은 p50, 수염은 최소–최대."),
    "dvth_histogram": (figures_pattern.dvth_histogram, "상태별 ΔV_th 히스토그램",
                       f"상태마다 한 패널의 ΔV_th(mV) 분포(모든 위치). 구간 폭 {figures_pattern.BIN_MV:g} mV, n은 값의 수."),
}


def _extract(batch_dir: Path, kind: str) -> tuple[dict, str | None]:
    """batch-extract.json(그 kind)과 못 읽은 까닭. 못 읽으면 빈 문서다(페이지는 카드 절과 빈 표로 만든다)."""
    try:
        doc = _read_json(batch_dir / "batch-extract.json")
    except ResultsError as exc:
        return {}, f"batch-extract.json을 읽지 못함: {exc.reason}"
    if doc.get("kind") != kind:
        return {}, f"batch-extract.json을 읽지 못함: {kind} 형식이 아니다"
    return doc, None


def _why(errors: list[str] | None) -> str:
    return f'<td>{_esc("; ".join(errors)) if errors else "-"}</td>'


def _rows(body: list[str], columns: int, empty: str) -> str:
    return "\n".join(body) or f'<tr><td colspan="{columns}">{empty}</td></tr>'


def _page(batch_dir: Path, meta: dict, cards: list[dict], subtitle: str, body: list[str]) -> str:
    stats, _ = _summary(meta, cards)
    return PATTERN_PAGE.substitute(
        title=_esc(meta["name"]), css=CSS + MOSFET_CSS + BATCH_CSS + COMPARE_CSS + PATTERN_CSS, subtitle=subtitle, stats=stats,
        cards="\n".join(_bound_card_row(c) for c in cards), body="\n".join(part for part in body if part),
        children="\n".join(_child_row(batch_dir, c, {}) for c in meta["children"]),
    )


# 패턴(pattern) -----------------------------------------------------------------------------


def _figures(extract: dict) -> str:
    drawn = bool(figures_pattern.position_points(extract)), figures_pattern.histogram_edges(figures_pattern.dvth_by_state(extract)) is not None
    notes = ("V_th가 있는 패턴 셀이 없다", "ΔV_th가 있는 패턴 셀이 없다")
    boxes = [_figure(render(extract), (alt, caption), "" if ok else note).replace("<figure>", f'<figure id="fig-{key}">', 1)
             for (key, (render, alt, caption)), ok, note in zip(FIGURES.items(), drawn, notes, strict=True)]
    return '<div class="figs">\n' + "\n".join(boxes) + "\n</div>"


def _stats_table(extract: dict) -> str:
    """위치×상태 V_th 분포 통계 표(행 = 위치 수 × 상태 수)."""
    body = [f'<tr><th scope="row">{_esc(position["cell"])}</th><td class="num">{_esc(state)}</td>'
            f'<td class="num">{_esc(stats["count"])}</td>' + "".join(_value_cell(stats[key]) for key in STATS) + "</tr>"
            for position in extract.get("positions") or []
            for state, stats in sorted(position["vth"].items(), key=lambda item: int(item[0]))]
    head = _headers("위치", "상태", "count", *(f"{key} (V)" for key in STATS))
    return ("<h3>위치·상태별 V_th 통계</h3>\n"
            + _table(head, _rows(body, 3 + len(STATS), "통계 행이 없다"), "wide xwide pattern"))


def _margin_table(extract: dict) -> str:
    """인접 상태 마진 표: 위치마다와 전체, 상태 쌍마다 한 행(multicell/string.md 식 S10b)."""
    margin = extract.get("margin") or {}
    groups = [(p["cell"], p["pairs"]) for p in margin.get("positions") or []] + [(ALL_POSITIONS, margin.get("all") or [])]
    body = [f'<tr><th scope="row">{_esc(where)}</th><td>{_esc(pair["low"])} → {_esc(pair["high"])}</td>'
            + "".join(_value_cell(pair[key]) for key in MARGIN_VALUES)
            + f'<td>{_badge("pass", "완전") if pair["complete"] else _badge("fail", "누락")}</td></tr>'
            for where, pairs in groups for pair in pairs]
    head = _headers("위치", "low → high", "max_low (V)", "min_high (V)", "margin (V)", "V_read (V)", "분포")
    return ("<h3>인접 상태 마진</h3>\n"
            '<p class="sub">margin = min_high − max_low, V_read = (min_high + max_low)/2(multicell/string.md 식 S10b). '
            "분포가 누락이면 그 상태의 V_th가 비었거나 빠진 셀이 있다.</p>\n"
            + _table(head, _rows(body, 3 + len(MARGIN_VALUES), "마진 행이 없다"), "wide xwide pattern"))


def _diagnostic_table(extract: dict) -> str:
    """거울 쌍 V_th 차와 중첩 잔차의 분포(진단, 판정에 쓰지 않는다). 둘 다 없으면 빈 글이다."""
    mirror, superposition = extract.get("mirror"), extract.get("superposition")
    entries = [("거울 쌍 V_th 차", "쌍", mirror, "pairs", "diff"), ("중첩 잔차", "항", superposition, "count", "residual")]
    body = [f'<tr><th scope="row">{name}</th><td class="num">{_esc(block[count])} {unit}</td>'
            f'<td class="num">{_esc(block[key]["count"])}</td>'
            + "".join(_value_cell(_scaled(block[key][stat], MV_PER_V)) for stat in STATS) + "</tr>"
            for name, unit, block, count, key in entries if isinstance(block, dict)]
    if not body:
        return ""
    head = _headers("진단", "수", "count", *(f"{key} (mV)" for key in STATS))
    return ("<h3>거울·중첩</h3>\n"
            '<p class="sub">거울: 코드 c의 셀 k와 뒤집은 코드의 셀 n−1−k V_th 차. '
            "중첩: ΔV_th(c, k) − 이웃 하나씩만 남긴 패턴의 ΔV_th 합(지움이 아닌 다른 셀이 둘 이상인 항).</p>\n"
            + _table(head, "\n".join(body), "wide xwide pattern"))


def _children_table(extract: dict) -> str:
    """패턴 자식 표: 레이블, 코드, 셀별 V_th(V)·ΔV_th(mV), 까닭."""
    cells = extract.get("cells") or []
    body = [f'<tr><th scope="row">{_esc(row["label"])}</th>'
            f'<td>{_esc(row["code"]) if row["code"] is not None else _badge("na", MISSING)}</td>'
            + "".join(_value_cell(v) for v in row["vth"])
            + "".join(_value_cell(_scaled(v, MV_PER_V)) for v in row["dvth"]) + _why(row.get("errors")) + "</tr>"
            for row in extract.get("children") or []]
    head = _headers("레이블", "코드", *(f"V_th {_esc(c)} (V)" for c in cells), *(f"ΔV_th {_esc(c)} (mV)" for c in cells), "까닭")
    return ("<h3>패턴 자식</h3>\n"
            '<p class="sub">코드는 WL 순서(wl0이 source 쪽)의 상태 번호다. ΔV_th = V_th − 그 셀만 남긴 기준 패턴의 V_th'
            "(multicell/string.md 식 S10a).</p>\n"
            + _table(head, _rows(body, 3 + 2 * len(cells), "패턴 자식 행이 없다"), "wide xwide pattern"))


def pattern_page(batch_dir: Path, meta: dict, cards: list[dict]) -> str:
    """셀 패턴 배치(batch.json `pattern`) 페이지."""
    extract, unreadable = _extract(batch_dir, PATTERN_KIND)
    states = [s for s in (meta.get("pattern") or {}).get("states") or [] if _finite(s) is not None]
    legend = ", ".join(f"{k} = {_sci(conc)}" for k, conc in enumerate(states))
    shown = {error for row in extract.get("children") or [] for error in row["errors"]}  # 자식 표 까닭 칸에 보이는 문구
    body = [
        '<section id="pattern">', "<h2>셀 패턴 V_th 분포</h2>",
        f'<p class="sub">셀 V_th는 읽기(read) 실행의 정전류법 값이다. 상태 번호와 전하 conc(cm^-3): {_esc(legend)}.</p>',
        *([f'<p class="note">{_esc(unreadable)}</p>'] if unreadable else []),
        *(f'<p class="note">{_esc(error)}</p>' for error in extract.get("errors") or [] if error not in shown),
        _figures(extract), _stats_table(extract), _margin_table(extract), _diagnostic_table(extract), _children_table(extract),
        "</section>",
    ]
    subtitle = (f"셀 패턴 배치 · 패턴 {len(extract.get('children') or [])}개 · 상태 {len(states)}개 · "
                f"WL {len(extract.get('cells') or [])}개")
    return _page(batch_dir, meta, cards, subtitle, body)


# 읽기 대조(read_check) ---------------------------------------------------------------------


def _sweep_table(rows: list[dict]) -> str:
    body = [f'<tr><th scope="row">{_esc(row["read"])}</th><td>{_esc(row["sweep"])}</td><td>{_esc(row["cell"] or "-")}</td>'
            f'{_value_cell(row["vth_read"])}{_value_cell(row["vth_sweep"])}{_value_cell(_scaled(row["diff"], UV_PER_V))}'
            f'{_why(row.get("errors"))}</tr>' for row in rows]
    head = _headers("읽기 자식", "스윕 자식", "셀", "V_th 읽기 (V)", "V_th 스윕 (V)", "차 (µV)", "까닭")
    return ("<h3>읽기 대 스윕</h3>\n"
            '<p class="sub">차 = V_th(읽기) − V_th(같은 셀 gate 스윕). SM3-1a는 |차|의 최댓값을 본다.</p>\n'
            + _table(head, _rows(body, 7, "스윕 대조 쌍이 없다"), "wide xwide pattern"))


def _order_table(rows: list[dict]) -> str:
    body = [f'<tr><th scope="row">{_esc(row["a"])}</th><td>{_esc(row["b"])}</td><td>{_esc(", ".join(row["cells"]) or "-")}</td>'
            f'{_value_cell(_scaled(row["max_abs_diff"], UV_PER_V))}{_why(row.get("errors"))}</tr>' for row in rows]
    head = _headers("읽기 자식 a", "읽기 자식 b", "셀(a의 읽는 차례)", "max |차| (µV)", "까닭")
    return ("<h3>읽는 차례</h3>\n"
            '<p class="sub">읽는 차례만 다른 두 읽기의 셀 V_th 차의 최댓값. SM3-1b는 이 값의 최댓값을 본다.</p>\n'
            + _table(head, _rows(body, 5, "차례 대조 쌍이 없다"), "wide xwide pattern"))


def read_check_page(batch_dir: Path, meta: dict, cards: list[dict]) -> str:
    """읽기 대조 배치(batch.json `read_check`) 페이지."""
    extract, unreadable = _extract(batch_dir, READ_CHECK_KIND)
    sweep, order = extract.get("sweep") or [], extract.get("order") or []
    body = [
        '<section id="read-check">', "<h2>읽기 대조</h2>",
        *([f'<p class="note">{_esc(unreadable)}</p>'] if unreadable else []),
        _sweep_table(sweep), _order_table(order), "</section>",
    ]
    return _page(batch_dir, meta, cards, f"읽기 대조 배치 · 스윕 대조 {len(sweep)}쌍 · 차례 대조 {len(order)}쌍", body)
