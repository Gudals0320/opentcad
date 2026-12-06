"""동작 시퀀스 리포트 절(멀티셀 M5 할 일 9). DEVSIM 없음.

test_extract_sequence의 합성 sequence 실행 폴더에 extract·verify·report까지 써서 "동작 시퀀스" 절(그림 둘·op별 표)을 본다.
표 값은 입력(합성 체크포인트·extract.json)에서 다시 계산해 대조하고, 같은 입력을 두 번 쓰면 바이트가 같다.
extract.json에 sequences가 없으면 절이 없다.
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
import pytest
import test_runner_read
from test_extract_read import _fill_run_meta, _triangle_region
from test_extract_sequence import ETA, N_PROGRAM, OPS, _structure, write_sequence_run

from opentcad.report import build_report
from opentcad.report.figures_sequence import fn_figure, op_vth_series
from opentcad.report.figures_mosfet import MosfetFigureData
from opentcad.report.html import SEQUENCE_CSS, _sequence_section
from opentcad.results import load_run
from opentcad.results.extraction import write_extraction
from opentcad.verify import run_cards, write_verify


def _build(run_dir: Path, structure) -> dict:
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(test_runner_read, "_region", _triangle_region)
        written = write_sequence_run(run_dir, structure)
    _fill_run_meta(run_dir, structure)
    write_extraction(run_dir)
    write_verify(run_dir, run_cards(run_dir))
    build_report(run_dir)
    return written


@pytest.fixture(scope="module")
def report_run(tmp_path_factory) -> tuple[Path, dict]:
    tmp = tmp_path_factory.mktemp("seqreport")
    structure = _structure(tmp / "fn-tiny-seq.yaml")
    return tmp / "run", _build(tmp / "run", structure)


def _html(run_dir: Path) -> str:
    return (run_dir / "report.html").read_text(encoding="utf-8")


def _section(html: str) -> str:
    return re.search(r'<section id="sequence">.*?</section>', html, re.S).group(0)


def _rows(section: str) -> list[list[str]]:
    body = re.search(r"<tbody>(.*?)</tbody>", section, re.S).group(1)
    return [re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", row) for row in re.findall(r"<tr>(.*?)</tr>", body, re.S)]


def test_절에_그림_둘과_op별_표가_있고_값은_입력에서_다시_계산한_것이다(report_run):
    run_dir, written = report_run
    html = _html(run_dir)
    section = _section(html)
    seq = json.loads((run_dir / "extract.json").read_text(encoding="utf-8"))["sequences"]["pe"]
    vth = {c["op_index"]: c["vth"]["value"] for c in seq["checkpoints"]}
    rows = _rows(section)

    assert section.count("<figure>") == 2 and section.count("data:image/svg+xml;base64,") == 2
    assert [r[0] for r in rows] == [f"{k} {op['op']}" for k, op in enumerate(OPS)]
    assert [r[3] for r in rows] == [f"{vth[k]:.4g}" if k in vth else f"{vth[k + 1]:.4g}" for k in range(len(OPS))]
    assert rows[1][4] == f"{vth[2] - vth[0]:.4g}"  # program 창 = V_th(program 뒤 읽기) − V_th0
    assert rows[5][4] == f"{vth[6] - vth[4]:.4g}"  # erase 창
    assert rows[3][5] == f"{1.0 - written['q_total'][4] / written['q_total'][2]:.4g}"  # 유지 손실 = 1 − Σλ끝/Σλ시작
    assert rows[0][4] == rows[0][5] == "-"
    assert SEQUENCE_CSS in html


def test_같은_입력으로_다시_만든_절은_리포트_속_절과_바이트가_같다(report_run):
    run_dir, _ = report_run
    run = load_run(run_dir)
    data = MosfetFigureData.from_run(run)

    assert _sequence_section(run, data) in _html(run_dir)


def test_V_th_op별_점은_decade와_op_끝_읽기다():
    ops = [{"op": "read"}, {"op": "program", "gate": 18.0, "t": 1e-4}, {"op": "read"}, {"op": "retain", "gate": 0.0, "t": 1e4}]

    def ckpt(index: int, op_index: int, t_op: float | None, value: float | None) -> dict:
        return {"index": index, "op_index": op_index, "t_op": t_op, "vth": {"value": value} if value is not None else {"error": "x"}}

    checkpoints = [ckpt(0, 0, None, 0.4), ckpt(1, 1, 1e-6, 0.9), ckpt(2, 1, 1e-5, 1.5), ckpt(3, 2, None, 2.0)]
    series = op_vth_series(ops, checkpoints)

    assert series == [{"op_index": 1, "op": "program", "points": [(1e-6, 0.9), (1e-5, 1.5), (1e-4, 2.0)]}]


def test_FN_그림은_같은_입력이면_바이트가_같다():
    e = np.linspace(1.4e7, 0.9e7, N_PROGRAM)
    b = 2.4e8
    i = -ETA * 2.0 * math.pi * 1e-12 * e**2 * np.exp(-b / e)  # 식 F1(상수 인자는 기울기에 무관)

    assert fn_figure(e, i, b) == fn_figure(e, i, b)


def test_extract에_sequences가_없으면_절은_빈_문자열이다(report_run):
    run = load_run(report_run[0])
    data = MosfetFigureData.from_run(run)
    data.extract = {key: value for key, value in data.extract.items() if key != "sequences"}

    assert _sequence_section(run, data) == ""
