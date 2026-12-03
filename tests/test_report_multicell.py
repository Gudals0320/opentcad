"""멀티셀 M1 리포트 시험(계획 mc-m1 할 일 11): 갇힌 전하 배치의 trap 절과 원통 실행의 r·z 단면 맵.

trap 절은 `_trap_synth`의 합성 trap 배치(devsim 없음)를 추출·카드까지 쓴 뒤 report.html의 표 칸을 파싱해 batch-extract.json 값과 견준다.
표 값은 리포트 표기(유효숫자 4자리)라 상대 허용 `SHOWN_RTOL`로 본다. 원통 실행은 `test_runner_cylindrical`의 세션 fixture(tiny-cyl-qm1e19 실행
하나)를 같이 쓴다. 그림 글자는 path지만 matplotlib이 글자마다 원문을 SVG 주석으로 남기므로 축 라벨은 그 주석에서 읽는다.
직교 배치 리포트 바이트 불변은 `tests/test_report_batch.py`의 GOLDEN이 지킨다.

`trap_rows`·`section_tables`는 실제 trap 배치 리포트를 읽는 시험(할 일 12)도 쓴다.
"""

from __future__ import annotations

import base64
import json
import re
import shutil
from html.parser import HTMLParser
from pathlib import Path

import pytest
from _trap_synth import cell, make_trap_batch
from test_runner_cylindrical import QM1E19, cyl_run  # noqa: F401  세션 fixture를 이 모듈에서도 쓴다

from opentcad.report import build_batch_report, build_report
from opentcad.report.figures_mosfet import MosfetFigureData, map_fixed_charge, map_potential_eq, mosfet_figures
from opentcad.results import load_run
from opentcad.results.batch import write_trap_extraction
from opentcad.structure import load_structure
from opentcad.verify import run_cards_trap, write_verify_trap

pytestmark = pytest.mark.filterwarnings("error::UserWarning")

SHOWN_RTOL = 5e-4  # 표는 유효숫자 4자리로 보인다
CONC = -1e18
VTH_REF = 0.6
SHIFTS = (0.25, 0.27, 0.26)  # 쌍마다 넣는 ΔV_th(V). 리포트는 값을 읽기만 하므로 해석식과 맞출 필요가 없다
R0S = (None, 100.0, 1000.0)  # 직교, 원통 R0(nm)
MISSING = "값 없음"


class _Tables(HTMLParser):
    """`<section id=...>` 하나 안의 표를 [표][행][칸 글자]로 모은다(칸 글자는 태그를 벗겨 이어 붙인 것)."""

    def __init__(self, section: str) -> None:
        super().__init__()
        self.section, self.inside, self.cell = section, False, None
        self.tables: list[list[list[str]]] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag == "section":
            self.inside = dict(attrs).get("id") == self.section
        elif not self.inside:
            return
        elif tag == "table":
            self.tables.append([])
        elif tag == "tr":
            self.tables[-1].append([])
        elif tag in ("th", "td"):
            self.cell = []

    def handle_endtag(self, tag: str) -> None:
        if tag == "section":
            self.inside = False
        elif self.inside and tag in ("th", "td"):
            self.tables[-1][-1].append(" ".join(self.cell))
            self.cell = None

    def handle_data(self, data: str) -> None:
        if self.cell is not None and data.strip():
            self.cell.append(data.strip())


def section_tables(html: str, section: str) -> list[list[list[str]]]:
    """report.html `<section id="section">` 안의 표마다 행 목록(첫 행은 머리글)."""
    parser = _Tables(section)
    parser.feed(html)
    return parser.tables


def _records(table: list[list[str]]) -> list[dict[str, str]]:
    head, *rows = table
    return [dict(zip(head, row, strict=True)) for row in rows]


def trap_rows(html: str) -> list[dict[str, str]]:
    """trap 절 쌍 표의 행마다 {머리글: 칸 글자}."""
    return _records(section_tables(html, "trap")[0])


def _svgs(html: str) -> list[str]:
    return [base64.b64decode(p).decode("utf-8") for p in re.findall(r'src="data:image/svg\+xml;base64,([^"]+)"', html)]


def _figure_texts(svg: str) -> list[str]:
    """그림 안 글자의 원문(matplotlib이 path로 그린 글자마다 남기는 주석)."""
    return re.findall(r"<!-- (.*?) -->", svg)


# trap 절 --------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def trap_batch(tmp_path_factory) -> Path:
    """쌍 셋(직교, 원통 R0 0.1·1 µm)의 합성 trap 배치를 추출·카드까지 쓴다."""
    pairs = [(cell(f"p{k}-q0", r0=r0, conc=0.0), VTH_REF, cell(f"p{k}-qm", r0=r0, conc=CONC), VTH_REF + shift)
             for k, (r0, shift) in enumerate(zip(R0S, SHIFTS, strict=True))]
    batch_dir = make_trap_batch(tmp_path_factory.mktemp("trap"), pairs, planar_limit=True)
    write_trap_extraction(batch_dir)
    write_verify_trap(batch_dir, run_cards_trap(batch_dir))
    return batch_dir


def _extract(batch_dir: Path) -> dict:
    return json.loads((batch_dir / "batch-extract.json").read_text(encoding="utf-8"))


def test_trap_report_table_shows_batch_extract_values(trap_batch):
    html = build_batch_report(trap_batch).read_text(encoding="utf-8")
    extract = _extract(trap_batch)
    rows = trap_rows(html)
    assert [row["전하 자식"] for row in rows] == [pair["charged"] for pair in extract["pairs"]] and len(rows) == len(R0S)
    for row, pair in zip(rows, extract["pairs"], strict=True):
        assert row["기준 자식"] == pair["reference"]
        assert float(row["conc (cm⁻³)"]) == CONC
        for column, key in (("V_th 기준 (V)", "vth_ref"), ("V_th (V)", "vth"), ("ΔV_th (V)", "dvth"),
                            ("해석식 ΔV_th (V)", "dvth_analytic"), ("ratio", "ratio")):
            assert float(row[column]) == pytest.approx(pair[key], rel=SHOWN_RTOL), (pair["charged"], column)
        assert row["SM1-1"] and row["SM1-1d"]
    assert [row["좌표계"] for row in rows] == ["직교", "원통", "원통"]
    assert 'id="lengths"' not in html and "<script" not in html  # L 배치 길로 빠지지 않는다


def test_trap_report_planar_table_and_overlay_figure(trap_batch):
    html = build_batch_report(trap_batch).read_text(encoding="utf-8")
    extract = _extract(trap_batch)
    planar = _records(section_tables(html, "trap")[1])
    entries = extract["planar_limit"]["cylindrical"]
    assert [row["원통 쌍(전하 자식)"] for row in planar] == [extract["pairs"][e["pair"]]["charged"] for e in entries]
    for row, entry in zip(planar, entries, strict=True):
        assert float(row["R0 (nm)"]) == pytest.approx(entry["r0"] * 1e7, rel=SHOWN_RTOL)
        assert float(row["ratio_sim"]) == pytest.approx(entry["ratio_sim"], rel=SHOWN_RTOL)
        assert float(row["ratio_analytic"]) == pytest.approx(entry["ratio_analytic"], rel=SHOWN_RTOL)
    section = re.search(r'<section id="trap">(.*?)</section>', html, re.S).group(1)
    (svg,) = _svgs(section)
    texts = _figure_texts(svg)
    labels = {label for pair in extract["pairs"] for label in (pair["reference"], pair["charged"])}
    assert {text for text in texts if text.endswith(".idvg")} == labels  # 쌍의 기준·전하 곡선이 모두 있다
    assert "$|I_d|$ (A/cm)" in texts and "그림 없음" not in section  # 합성 자식의 run.json 단위


def test_trap_report_marks_a_missing_vth_without_raising(trap_batch, tmp_path):
    batch_dir = tmp_path / "broken"
    shutil.copytree(trap_batch, batch_dir)
    extract = _extract(batch_dir)
    del extract["pairs"][1]["vth"]
    (batch_dir / "batch-extract.json").write_text(json.dumps(extract), encoding="utf-8")
    rows = trap_rows(build_batch_report(batch_dir).read_text(encoding="utf-8"))
    assert len(rows) == len(R0S)
    assert rows[1]["V_th (V)"] == MISSING and "batch-extract.json에 값이 없다: vth" in rows[1]["까닭"]
    assert float(rows[1]["ΔV_th (V)"]) == pytest.approx(extract["pairs"][1]["dvth"], rel=SHOWN_RTOL)  # 남은 값은 그대로
    assert all(MISSING not in row["V_th (V)"] for row in (rows[0], rows[2]))


def test_trap_report_reason_column_holds_only_missing_value_reasons(trap_batch, tmp_path):
    batch_dir = tmp_path / "warned"
    shutil.copytree(trap_batch, batch_dir)
    extract = _extract(batch_dir)
    ss_warning = "ss: SS 구간 하한 3.14e-11이 1000 I_leak = 8.19e-10보다 작다"
    for pair in extract["pairs"]:
        pair["errors"] = [f"reference {pair['reference']}: {ss_warning}"]
    del extract["pairs"][1]["vth"]
    (batch_dir / "batch-extract.json").write_text(json.dumps(extract), encoding="utf-8")
    html = build_batch_report(batch_dir).read_text(encoding="utf-8")
    rows = trap_rows(html)
    assert "ss:" not in rows[0]["까닭"] + rows[2]["까닭"]  # 값이 다 있는 쌍은 SS 경고를 까닭으로 삼지 않는다(전제 밖 까닭은 남는다)
    assert ss_warning in rows[1]["까닭"] and "batch-extract.json에 값이 없다: vth" in rows[1]["까닭"]
    notes = re.search(r"<h3>추출 참고</h3>\s*<ul>(.*?)</ul>", html, re.S).group(1)
    assert [pair["charged"] for pair in extract["pairs"] if "vth" in pair] == re.findall(r"<li>(.*?): ", notes)
    assert notes.count(ss_warning) == 2


def test_trap_report_without_extraction_warnings_has_no_notes_list(trap_batch):
    assert "추출 참고" not in build_batch_report(trap_batch).read_text(encoding="utf-8")


# 원통 실행 ------------------------------------------------------------------------------------


@pytest.mark.slow  # 예산(head 결정 C, 2026-12-04)
def test_cylindrical_run_report_maps_use_r_z_axes_and_add_the_fixed_charge_map(cyl_run, tmp_path):  # noqa: F811
    run_dir = tmp_path / "run"
    shutil.copytree(cyl_run, run_dir)
    verify = {"schema_version": 1, "cards": [], "noise_floor": {}, "diagnostics": {}}
    (run_dir / "verify.json").write_text(json.dumps(verify), encoding="utf-8")
    html = build_report(run_dir).read_text(encoding="utf-8")
    maps = [_figure_texts(svg) for svg in _svgs(html) if "<image" in svg]
    assert len(maps) == 5  # 전위·전자 맵 넷과 고정 전하 맵
    for texts in maps:
        assert "$r$ ($\\mu$m)" in texts and "$z$ ($\\mu$m)" in texts
        assert "$x$ ($\\mu$m)" not in texts and "$y$ ($\\mu$m)" not in texts
    assert sum("fixed charge" in texts for texts in maps) == 1
    run = load_run(run_dir)
    figures, captions = mosfet_figures(2, fixed_charge=True, cylindrical=True)  # 리포트가 쓰는 그림 목록
    assert figures.count(map_fixed_charge) == 1 and len(figures) == len(captions)
    assert html.count("<figure>") == len(figures)
    (width_row,) = [row for row in section_tables(html, "extraction")[0] if row[:1] == ["W"]]
    assert float(width_row[1]) == pytest.approx(run.device["W"], rel=SHOWN_RTOL)  # 표의 W는 run.json device.W(= 2π·r)
    structure = load_structure(QM1E19)
    assert any(charge.conc != 0 for charge in structure.charges)  # 이 실행은 전하가 있어 맵이 하나 는다
    assert load_run(run_dir).meta["units"]["terminal_current"] == "A" and "I_floor (A)" in html


@pytest.mark.slow  # 예산(head 결정 C, 2026-12-04)
def test_cartesian_run_map_keeps_x_y_axes(stage3_smoke_run):
    texts = _figure_texts(map_potential_eq(MosfetFigureData.from_run(load_run(stage3_smoke_run))).decode("utf-8"))
    assert "$x$ ($\\mu$m)" in texts and "$y$ ($\\mu$m)" in texts and "$r$ ($\\mu$m)" not in texts
