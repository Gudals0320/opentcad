"""멀티셀 M3 리포트 시험(계획 mc-m3 할 일 8): 셀 패턴 배치의 pattern 절과 읽기 대조 배치의 read-check 절. devsim을 부르지 않는다.

합성 배치는 `test_cards_pattern`의 도우미(판정 64패턴, 읽기 대조 한 쌍씩)로 만들고 추출·카드까지 쓴 뒤 report.html의 표 칸을 파싱해
batch-extract.json 값과 견준다. 표 값은 리포트 표기(유효숫자 4자리)라 상대 허용 `SHOWN_RTOL`로 본다.
기존 배치 페이지 바이트 불변은 `tests/test_report_batch.py`의 GOLDEN이 지킨다.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pytest
from _pattern_synth import make_batch
from test_batch_pattern import AT, BLOCK, VTH, _currents, _vread_children
from test_cards_pattern import JUDGE, STATES, _pattern_batch, _read_check_batch
from test_report_multicell import SHOWN_RTOL, _card_row_ids, _figure_texts, _ids, _records, _svgs, section_tables

from opentcad.report import build_batch_report
from opentcad.report.figures_pattern import BIN_MV, GROUP_WIDTH, dvth_by_state, histogram_edges, position_points
from opentcad.results.batch_pattern import write_pattern_extraction
from opentcad.verify.cards_pattern import (
    CARDS_SM3,
    run_cards_pattern,
    run_cards_read_check,
    write_verify_pattern,
    write_verify_read_check,
)

pytestmark = pytest.mark.filterwarnings("error::UserWarning")

N_WL = len(JUDGE[0])
MV_PER_V, UV_PER_V = 1e3, 1e6
UNREADABLE = "읽지 못함"


def _extract(batch_dir: Path) -> dict:
    return json.loads((batch_dir / "batch-extract.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def pattern_batch(tmp_path_factory) -> Path:
    """판정 64패턴(WL3 × 4상태) 합성 배치를 추출·카드까지 쓴다."""
    batch_dir = _pattern_batch(tmp_path_factory.mktemp("pattern"), JUDGE, True)
    write_verify_pattern(batch_dir, run_cards_pattern(batch_dir))
    return batch_dir


@pytest.fixture(scope="module")
def read_check_batch(tmp_path_factory) -> Path:
    """스윕 대조 한 쌍·차례 대조 한 쌍의 합성 읽기 대조 배치(차는 카드 한도의 절반)를 추출·카드까지 쓴다."""
    batch_dir = _read_check_batch(tmp_path_factory.mktemp("read-check"), 0.5 * CARDS_SM3["SM3-1a"][1], 0.5 * CARDS_SM3["SM3-1b"][1])
    write_verify_read_check(batch_dir, run_cards_read_check(batch_dir))
    return batch_dir


@pytest.fixture(scope="module")
def pattern_html(pattern_batch) -> str:
    return build_batch_report(pattern_batch).read_text(encoding="utf-8")


def _shown(text: str, value: float) -> bool:
    return float(text) == pytest.approx(value, rel=SHOWN_RTOL)


VREAD_HEAD = "V_read (V)"  # V_read 전류 표의 첫 열 머리(마진 표의 V_read 열은 첫 열이 아니다)


def _vread_tables(html: str) -> list[list[list[str]]]:
    return [table for table in section_tables(html, "pattern") if table[0][0] == VREAD_HEAD]


def test_pattern_report_vread_table(tmp_path):
    batch_dir = make_batch(tmp_path, _vread_children(VTH, _currents(VTH)), BLOCK)
    write_pattern_extraction(batch_dir)
    write_verify_pattern(batch_dir, run_cards_pattern(batch_dir))
    html = build_batch_report(batch_dir).read_text(encoding="utf-8")
    vread = _extract(batch_dir)["vread"]
    (table,) = _vread_tables(html)
    unit = vread["unit"]
    assert table[0] == [VREAD_HEAD, "low → high", f"min I(low) ({unit})", f"max I(high) ({unit})", "비", "low ≥ I_crit", "high < I_crit"]
    rows = _records(table)
    assert len(rows) == len(vread["pairs"]) == len(AT)
    for row, pair in zip(rows, vread["pairs"], strict=True):
        assert (float(row[VREAD_HEAD]), row["low → high"]) == (pair["at"], f"{pair['low']} → {pair['high']}")
        assert _shown(row[f"min I(low) ({unit})"], pair["min_low"]) and _shown(row[f"max I(high) ({unit})"], pair["max_high"])
        assert _shown(row["비"], pair["ratio"])
        assert row["low ≥ I_crit"] == f"{pair['n_low_on']}/{pair['n_low']}" and row["high < I_crit"] == f"{pair['n_high_off']}/{pair['n_high']}"


def test_pattern_report_without_vread_has_no_vread_table(pattern_html):
    assert _vread_tables(pattern_html) == [] and "V_read 전류" not in pattern_html


def test_pattern_report_sections_figures_and_tables(pattern_batch, pattern_html):
    html = pattern_html
    extract = _extract(pattern_batch)
    ids = _ids(html)
    assert ("section", "pattern") in ids and ("figure", "fig-vth_by_position") in ids and ("figure", "fig-dvth_histogram") in ids
    assert len(_svgs(html)) == 2 and "그림 없음" not in html
    stats, margin, diagnostic, children = section_tables(html, "pattern")

    rows = _records(stats)
    assert len(rows) == N_WL * len(STATES)
    expected = [(p["cell"], state, p["vth"][state]) for p in extract["positions"] for state in map(str, range(len(STATES)))]
    for row, (cell, state, values) in zip(rows, expected, strict=True):
        assert (row["위치"], row["상태"], int(row["count"])) == (cell, state, values["count"])
        assert all(_shown(row[f"{key} (V)"], values[key]) for key in ("mean", "std", "min", "max", "p05", "p50", "p95")), (cell, state)

    rows = _records(margin)
    pairs = [(p["cell"], m) for p in extract["margin"]["positions"] for m in p["pairs"]] + [("전체", m) for m in extract["margin"]["all"]]
    assert len(rows) == (N_WL + 1) * (len(STATES) - 1) == len(pairs)
    for row, (where, m) in zip(rows, pairs, strict=True):
        assert (row["위치"], row["low → high"], row["분포"]) == (where, f"{m['low']} → {m['high']}", "완전")
        assert _shown(row["margin (V)"], m["margin"]) and _shown(row["V_read (V)"], m["v_read"])
        assert _shown(row["max_low (V)"], m["max_low"]) and _shown(row["min_high (V)"], m["min_high"])

    assert [row[0] for row in diagnostic[1:]] == ["거울 쌍 V_th 차", "중첩 잔차"]
    rows = _records(children)
    assert [(row["레이블"], row["코드"]) for row in rows] == [(c["label"], c["code"]) for c in extract["children"]]
    assert len(rows) == len(JUDGE)
    for row, child in zip(rows, extract["children"], strict=True):
        for k, cell in enumerate(extract["cells"]):
            assert _shown(row[f"V_th {cell} (V)"], child["vth"][k]), child["label"]
            assert float(row[f"ΔV_th {cell} (mV)"]) == pytest.approx(child["dvth"][k] * MV_PER_V, rel=SHOWN_RTOL, abs=1e-9)
        assert row["까닭"] == "-"

    assert _card_row_ids(html) == ["SM3-2"]
    head, card = section_tables(html, "cards")[0]
    assert card[len(head) - 3].startswith("≥")  # SM3-2의 한도는 하한이다
    assert len(section_tables(html, "children")[0]) - 1 == len(JUDGE)
    assert 'id="lengths"' not in html and 'id="interference"' not in html and "<script" not in html


def test_pattern_figures_show_every_position_and_state(pattern_batch, pattern_html):
    by_position, histogram = (_figure_texts(svg) for svg in _svgs(pattern_html))
    extract = _extract(pattern_batch)
    assert set(extract["cells"]) <= set(by_position)  # x 눈금이 WL 이름이다
    assert {f"state {s}" for s in range(len(STATES))} <= set(by_position)
    groups = dvth_by_state(extract)
    assert [f"state {s} (n = {values.size})" for s, values in enumerate(groups)] == [t for t in histogram if t.startswith("state")]


def test_position_points_are_ordered_by_value_not_by_child_order(pattern_batch):
    extract = _extract(pattern_batch)
    points = position_points(extract)
    assert [(k, s) for k, s, _, _ in points] == [(k, s) for k in range(N_WL) for s in range(len(STATES))]
    for position, state, x, vth in points:
        expected = sorted(c["vth"][position] for c in extract["children"] if c["code"][position] == str(state))
        assert list(vth) == expected and len(expected) == len(JUDGE) // len(STATES)
        assert np.all(np.diff(x) > 0) and np.all(np.abs(x - position) < GROUP_WIDTH / 2)  # 값 순서대로, 제 위치 칸 안
    shuffled = {**extract, "children": extract["children"][::-1]}
    for (_, _, x, vth), (_, _, x2, vth2) in zip(points, position_points(shuffled), strict=True):
        assert np.array_equal(x, x2) and np.array_equal(vth, vth2)


def test_histogram_edges_cover_the_data_in_fixed_bins(pattern_batch):
    extract = _extract(pattern_batch)
    groups = dvth_by_state(extract)
    values = np.concatenate(groups)
    dvth = [v * MV_PER_V for c in extract["children"] for v in c["dvth"]]
    assert sorted(values) == pytest.approx(sorted(dvth)) and len(dvth) == N_WL * len(JUDGE)
    edges = histogram_edges(groups)
    assert edges[0] <= values.min() and values.max() <= edges[-1]
    assert values.min() - edges[0] < BIN_MV and edges[-1] - values.max() < BIN_MV
    assert np.diff(edges) == pytest.approx(BIN_MV) and edges / BIN_MV == pytest.approx(np.round(edges / BIN_MV))
    assert histogram_edges([np.empty(0)]) is None and histogram_edges([]) is None
    assert len(histogram_edges([np.array([1.2])])) == 2  # 값 하나도 구간 하나다


def test_pattern_report_without_extract_keeps_cards_and_empty_tables(pattern_batch, tmp_path):
    batch_dir = shutil.copytree(pattern_batch, tmp_path / "no-extract")
    (batch_dir / "batch-extract.json").unlink()
    cards = run_cards_pattern(batch_dir)
    write_verify_pattern(batch_dir, cards)
    html = build_batch_report(batch_dir).read_text(encoding="utf-8")
    assert [card.passed for card in cards] == [False] and _card_row_ids(html) == ["SM3-2"]
    assert UNREADABLE in html and html.count("그림 없음") == 2
    tables = section_tables(html, "pattern")
    assert len(tables) == 3  # 통계·마진·자식 표(진단 표는 값이 있을 때만)
    assert all([row for row in table[1:] if len(row) == len(table[0])] == [] for table in tables)
    assert len(section_tables(html, "children")[0]) - 1 == len(JUDGE)


def test_pattern_report_shows_missing_cell_and_reason(pattern_batch, tmp_path):
    batch_dir = shutil.copytree(pattern_batch, tmp_path / "missing")
    path = batch_dir / "batch-extract.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    why = f"{doc['children'][5]['label']} wl1: 합성 까닭"
    doc["children"][5]["vth"][1] = doc["children"][5]["dvth"][1] = None
    doc["children"][5]["errors"] = [why]
    doc["errors"] = [why, "배치 수준 합성 문구"]
    doc["margin"]["all"][0]["complete"] = False
    path.write_text(json.dumps(doc), encoding="utf-8")
    html = build_batch_report(batch_dir).read_text(encoding="utf-8")
    _, margin, _, children = section_tables(html, "pattern")
    row = _records(children)[5]
    assert (row["V_th wl1 (V)"], row["ΔV_th wl1 (mV)"], row["까닭"]) == ("값 없음", "값 없음", why)
    assert [r["분포"] for r in _records(margin) if r["위치"] == "전체"][0] == "누락"
    assert html.count(why) == 1 and html.count("배치 수준 합성 문구") == 1  # 자식 까닭은 표에만, 배치 문구는 절 머리에


@pytest.mark.parametrize(("fixture", "kind"), [("pattern_batch", "pattern"), ("read_check_batch", "read_check")])
def test_report_of_another_kind_of_extract_names_the_file_once(fixture, kind, request, tmp_path):
    batch_dir = shutil.copytree(request.getfixturevalue(fixture), tmp_path / "other-kind")
    path = batch_dir / "batch-extract.json"
    path.write_text(json.dumps({**json.loads(path.read_text(encoding="utf-8")), "kind": "interference"}), encoding="utf-8")
    html = build_batch_report(batch_dir).read_text(encoding="utf-8")
    assert f'<p class="note">batch-extract.json을 읽지 못함: {kind} 형식이 아니다</p>' in html


def test_read_check_report_tables(read_check_batch):
    html = build_batch_report(read_check_batch).read_text(encoding="utf-8")
    extract = _extract(read_check_batch)
    assert ("section", "read-check") in _ids(html) and 'id="pattern"' not in html
    sweep, order = (_records(table) for table in section_tables(html, "read-check"))
    assert len(sweep) == len(extract["sweep"]) == 1 and len(order) == len(extract["order"]) == 1
    for row, pair in zip(sweep, extract["sweep"], strict=True):
        assert (row["읽기 자식"], row["스윕 자식"], row["셀"]) == (pair["read"], pair["sweep"], pair["cell"])
        assert _shown(row["V_th 읽기 (V)"], pair["vth_read"]) and _shown(row["V_th 스윕 (V)"], pair["vth_sweep"])
        assert _shown(row["차 (µV)"], pair["diff"] * UV_PER_V)
    for row, pair in zip(order, extract["order"], strict=True):
        assert (row["읽기 자식 a"], row["읽기 자식 b"]) == (pair["a"], pair["b"])
        assert row["셀(a의 읽는 차례)"].split(", ") == pair["cells"]
        assert _shown(row["max |차| (µV)"], pair["max_abs_diff"] * UV_PER_V)
    assert _card_row_ids(html) == ["SM3-1a", "SM3-1b"]
    assert build_batch_report(read_check_batch).read_text(encoding="utf-8") == html  # 같은 입력이면 같은 바이트


def test_read_check_report_without_extract_keeps_cards_and_empty_tables(read_check_batch, tmp_path):
    batch_dir = shutil.copytree(read_check_batch, tmp_path / "no-extract")
    (batch_dir / "batch-extract.json").unlink()
    cards = run_cards_read_check(batch_dir)
    write_verify_read_check(batch_dir, cards)
    html = build_batch_report(batch_dir).read_text(encoding="utf-8")
    assert [card.passed for card in cards] == [False, False] and _card_row_ids(html) == ["SM3-1a", "SM3-1b"]
    assert UNREADABLE in html
    tables = section_tables(html, "read-check")
    assert len(tables) == 2 and all([row for row in table[1:] if len(row) == len(table[0])] == [] for table in tables)
