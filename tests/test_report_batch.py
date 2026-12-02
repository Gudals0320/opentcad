"""배치 리포트 시험(합성 배치 폴더, devsim 없음). 계획 E-13.

기본 합성 배치는 L ∈ {2, 1, 0.5, 0.35, 0.25} µm, V_d = 0.05·1.5 V 자식 10개다. 리포트는 batch-extract.json·verify.json과
자식 run을 읽기만 하므로 카드 값은 시험용 숫자(`write_batch_verify` 기본)이고 판정 계산은 이 시험의 대상이 아니다.
"""

from __future__ import annotations

import base64
import hashlib
import json
import re
import shutil
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from _batch_synth import (
    COMPARISON_CASES,
    V_DD,
    default_label,
    edit_run_json,
    make_batch,
    make_comparison_batch,
    write_batch_verify,
)

from opentcad.report import batch as report_batch
from opentcad.report.batch import TURN_ON_ORDER
from opentcad.report import build_batch_report, figures_compare
from opentcad.results import (
    Run,
    RunWriter,
    load_batch_meta,
    write_batch_extraction,
    write_batch_meta,
    write_comparison_extraction,
)
from opentcad.run import sweep
from opentcad.run.sweep import SolveOutcome
from opentcad.verify import run_cards_compare, write_verify_compare
from opentcad.verify.cards_compare import DG_DIODE_RANGE, II_DIODE_RANGE

pytestmark = pytest.mark.filterwarnings("error::UserWarning")

UM = 1e-4
V_LIN = 0.05
LIN = {2.0: 0.900, 1.0: 0.895, 0.5: 0.880, 0.35: 0.840, 0.25: 0.780}
SAT = {2.0: 0.890, 1.0: 0.870, 0.5: 0.800, 0.35: 0.700, 0.25: 0.580}
LENGTHS = tuple(LIN)
FEW = (2.0, 0.5, 0.25)  # 경계 사례 시험은 L 셋만 쓴다(그림 수에 비례하는 시간을 줄인다)
DATA_URI = "data:image/svg+xml;base64,"
EXAMPLE_MOS_OFF = Path(__file__).resolve().parents[1] / "examples" / "models" / "mos-L0p50-off.yaml"


def _label(length_um: float, v_d: float) -> str:
    return default_label(length_um * UM, v_d)


def _build(tmp: Path, *, failed=(), lengths=LENGTHS) -> Path:
    rows = [{"L": length * UM, "v_d": v_d, "vth": (LIN if v_d == V_LIN else SAT)[length]}
            for length in lengths for v_d in (V_LIN, V_DD)]
    batch = make_batch(tmp, rows, failed=failed)
    write_batch_extraction(batch)
    write_batch_verify(batch)
    return batch


@pytest.fixture(scope="module")
def _base(tmp_path_factory) -> Path:
    return _build(tmp_path_factory.mktemp("base"))


@pytest.fixture(scope="module")
def html(_base) -> str:
    return build_batch_report(_base).read_text(encoding="utf-8")


def _section(text: str, name: str) -> str:
    return re.search(rf'<section id="{name}">(.*?)</section>', text, re.S).group(1)


def test_report_has_cards_length_table_figures_and_child_links(html, _base):
    assert (_base / "report.html").is_file()
    assert len(re.findall(r'<tr id="card-S4-[123]"', html)) == 3
    lengths = _section(html, "lengths")
    assert len(re.findall(r'<tr><th scope="row">', lengths)) == len(LENGTHS)
    assert "Liu ΔV_th" in lengths and "Liu DIBL" in lengths and "해당 없음" not in lengths
    assert html.count(f'<img src="{DATA_URI}') == 3 + len(LENGTHS)
    assert len(re.findall(r"<img ", _section(html, "figures"))) == 3
    assert len(re.findall(r"<img ", _section(html, "idvg"))) == len(LENGTHS)
    for length in LENGTHS:
        for v_d in (V_LIN, V_DD):
            label = _label(length, v_d)
            assert f'<a href="{label}/report.html">' in html
    assert "그림 없음" not in html


def test_length_table_lists_extracted_values_in_descending_length_order(html):
    rows = re.findall(r'<tr><th scope="row">([^<]+)</th>(.*?)</tr>', _section(html, "lengths"), re.S)
    assert [r[0] for r in rows] == ["2", "1", "0.5", "0.35", "0.25"]
    first = re.findall(r'<td class="num">([^<]*)</td>', rows[0][1])
    assert first[0] == "0.9" and first[1] == "0.89"  # V_th(0.05 V), V_th(V_DD)
    assert first[2] == "0"  # 기준 L의 ΔV_th


def test_failed_children_get_a_missing_figure_note(tmp_path):
    batch = _build(tmp_path, failed=[_label(0.5, V_DD)], lengths=FEW)
    text = build_batch_report(batch).read_text(encoding="utf-8")
    idvg = _section(text, "idvg")
    assert "그림 없음: V_d = 1.5 V 곡선" in idvg and f"{_label(0.5, V_DD)}: 자식 실행 실패" in idvg
    assert "값이 없어 빠진 L(µm): 0.5" in _section(text, "figures")
    assert text.count(f'<a href="{_label(0.5, V_DD)}/report.html">') == 1
    assert "실패" in re.search(rf"<tr[^>]*><th scope=\"row\">{re.escape(_label(0.5, V_DD))}</th>.*?</tr>", text, re.S).group(0)


def _child_row_html(text: str, label: str) -> str:
    return re.search(rf'<tr[^>]*><th scope="row">{re.escape(label)}</th>.*?</tr>', text, re.S).group(0)


def test_ok_child_with_report_error_shows_the_reason_in_the_status_cell(tmp_path):
    batch = _build(tmp_path, lengths=FEW)
    label = _label(0.5, V_DD)
    meta = load_batch_meta(batch)
    child = next(c for c in meta["children"] if c["label"] == label)
    reason = "리포트 생성 실패(합성): " + "".join(chr(0x4E00 + i) for i in range(150))
    child.update(report_error=True, exit_code=5, reason=reason)
    write_batch_meta(batch, meta)
    text = build_batch_report(batch).read_text(encoding="utf-8")
    status = re.findall(r"<td>(.*?)</td>", _child_row_html(text, label), re.S)[0]
    assert "리포트 생성 실패(합성)" in status
    assert reason[:120] in status and reason[:121] not in status
    healthy = _child_row_html(text, _label(0.5, V_LIN))
    assert "<small>" not in healthy


def test_child_without_report_html_has_no_link_and_others_keep_theirs(tmp_path):
    batch = _build(tmp_path, lengths=FEW)
    label = _label(0.5, V_DD)
    (batch / label / "report.html").unlink()
    text = build_batch_report(batch).read_text(encoding="utf-8")
    row = _child_row_html(text, label)
    assert "<a" not in row and "(리포트 없음)" in row
    assert text.count("(리포트 없음)") == 1
    for length in FEW:
        for v_d in (V_LIN, V_DD):
            other = _label(length, v_d)
            if other != label:
                assert f'<a href="{other}/report.html">' in text


def test_batch_without_any_usable_child_still_reports(tmp_path):
    every = [_label(length, v_d) for length in FEW for v_d in (V_LIN, V_DD)]
    text = build_batch_report(_build(tmp_path, failed=every, lengths=FEW)).read_text(encoding="utf-8")
    assert len(re.findall(r"<img ", text)) == 3
    assert _section(text, "figures").count("그림 없음: L 표가 비었다") == 3
    assert "그림 없음: L 표가 비었다" in _section(text, "idvg")


def _figure_uris(text: str) -> list[str]:
    return re.findall(rf'<img src="({re.escape(DATA_URI)}[^"]+)"', _section(text, "figures"))


@pytest.mark.parametrize("v_d", (V_LIN, V_DD), ids=("vd0.05", "vdd"))
def test_zero_acceptor_doping_in_either_child_gives_not_applicable_liu_cells_and_figure_notes(tmp_path, html, v_d):
    batch = _build(tmp_path, lengths=FEW)
    edit_run_json(batch / _label(0.5, v_d), lambda doc: doc["device"].update(n_a=0.0))
    text = build_batch_report(batch).read_text(encoding="utf-8")
    rows = {m[0]: m[1] for m in re.findall(r'<tr><th scope="row">([^<]+)</th>(.*?)</tr>', _section(text, "lengths"), re.S)}
    assert rows["0.5"].count("해당 없음") == 2 and f"{_label(0.5, v_d)}: n_a &lt;= 0" in rows["0.5"]
    assert "해당 없음" not in rows["2"] and "해당 없음" not in rows["0.25"]
    assert text.count(f'<img src="{DATA_URI}') == 3 + len(FEW)
    # Liu 점이 빠진 ΔV_th·DIBL 그림은 그 L과 까닭을 주석으로 말하고, V_th 그림과 L별 Id–Vg는 그대로다
    figures = _section(text, "figures")
    notes = re.findall(r'<p class="note">([^<]*)</p>', figures)
    assert len(notes) == 2 and all("Liu 참고값 해당 없음" in n and "L = 0.5 µm" in n and f"{_label(0.5, v_d)}: n_a &lt;= 0" in n for n in notes)
    assert "해당 없음" not in _section(text, "idvg")
    base_uris, new_uris = _figure_uris(html), _figure_uris(text)
    assert new_uris[1] != base_uris[1] and new_uris[2] != base_uris[2]  # 곡선에서 그 L의 Liu 점이 빠졌다


def test_healthy_batch_has_no_liu_note(html):
    assert "Liu 참고값 해당 없음" not in html


def test_same_input_gives_same_bytes(html, _base, tmp_path):
    first = (_base / "report.html").read_bytes()
    copy = Path(shutil.copytree(_base, tmp_path / "again"))
    (copy / "report.html").unlink()
    assert build_batch_report(copy).read_bytes() == first


def test_every_figure_text_is_ascii_with_hyphen_minus_for_negative_ticks(html):
    svgs = [base64.b64decode(u[len(DATA_URI):]).decode("utf-8") for u in re.findall(rf'<img src="({re.escape(DATA_URI)}[^"]+)"', html)]
    assert len(svgs) == 3 + len(LENGTHS)
    for svg in svgs:
        assert svg.isascii()  # <text>·눈금 레이블 주석 모두
        assert "DejaVuSans-2212" not in svg  # 음수 부호 글리프 id(U+2212)


def test_report_is_offline(html):
    assert "<script" not in html and "http://" not in html and "https://" not in html
    assert 'src="http' not in html and "<link" not in html and "@import" not in html
    assert not re.search(r'href="(?!\S+/report\.html")', html)  # 링크는 자식 리포트의 상대 경로뿐이다


# 모델 비교 배치(합성, 계획 B-15) -------------------------------------------------------------

# 4a 합성 배치(위 `_build` 기본 L 다섯)의 report.html SHA-256. 모델 비교 분기를 넣기 전에 잸 값이고 4a 출력을 일부러 바꿀 때만 고친다(followup-v1 할 일 11 카드 제목 칸 CSS).
GOLDEN_4A_SHA256 = "65fc3d42a64560ae656581b7c4a1c61a3551d2a738fc4c72a69e3776dee0d3e0"
# 모델 -> 그 절의 그림 수(compare 항목마다 겹친 곡선 그림과 Newton 반복 그림 하나)
MODEL_FIGURES = {
    "velocity_saturation.philips": 4,
    "bandgap_narrowing.slotboom": 2,
    "statistics.fermi_dirac": 2,
    "impact_ionization.vanoverstraeten": 5,
    "density_gradient.electron": 5,
}


def _build_compare(tmp: Path, cases=tuple(COMPARISON_CASES), *, failed=()) -> Path:
    batch = make_comparison_batch(tmp, cases, failed=failed)
    write_comparison_extraction(batch, ii_diode_range=II_DIODE_RANGE, dg_diode_range=DG_DIODE_RANGE)
    write_verify_compare(batch, run_cards_compare(batch))
    return batch


def _model_html(text: str, model: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9]+", "-", model)
    return re.search(rf'<section id="model-{slug}">(.*?)</section>', text, re.S).group(1)


def _figures(section: str) -> list[str]:
    return re.findall(r"<figure>.*?</figure>", section, re.S)


def _tile(text: str, label: str) -> str:
    return re.search(rf"<b>([^<]*)</b><span>{label}</span>", text).group(1)


@pytest.fixture(scope="module")
def cmp_batch(tmp_path_factory) -> Path:
    batch = _build_compare(tmp_path_factory.mktemp("cmp"))
    for label in ("vs-off", "vs-on"):  # 자식 링크는 리포트가 있는 자식에만 걸린다
        (batch / label / "report.html").write_text("", encoding="utf-8")
    return batch


@pytest.fixture(scope="module")
def cmp_html(cmp_batch) -> str:
    return build_batch_report(cmp_batch).read_text(encoding="utf-8")


def test_4a_batch_report_bytes_are_unchanged_by_the_model_compare_branch(_base, html):
    assert hashlib.sha256((_base / "report.html").read_bytes()).hexdigest() == GOLDEN_4A_SHA256
    assert 'id="reference"' not in html and "model-" not in html and "진단 자식" not in html


def test_compare_report_has_s4_4_on_top_and_a_section_with_figures_table_and_card_per_model(cmp_html):
    cards = _section(cmp_html, "cards")
    assert 'id="card-S4-4"' in cards and 'id="card-S4-5' not in cards
    assert cmp_html.index('id="card-S4-4"') < cmp_html.index('<section id="model-')
    assert 'id="lengths"' not in cmp_html and "L 표" not in cmp_html  # 4a L 절은 모델 비교 배치에 없다
    for model, count in MODEL_FIGURES.items():
        section = _model_html(cmp_html, model)
        assert len(re.findall(r"<img ", section)) == count, model
        assert f'id="card-S4-5:{model}"' in section and "<h3>차이 표</h3>" in section, model
        assert section.count("켜는 순서") == 1, model  # 모든 모델 절에 바이어스 경로 한 줄(MOSFET 문장은 그대로)
        assert (TURN_ON_ORDER in section) == (model in ("velocity_saturation.philips", "impact_ionization.vanoverstraeten",
                                                        "density_gradient.electron")), model
    # 바뀌지 않을 곳 표: 속도 포화 선형 쌈, 충돌 이온화 다이오드 쌈
    assert "id_lin_rel" in _model_html(cmp_html, "velocity_saturation.philips").split("<h3>바뀌지 않을 곳</h3>")[1]
    assert "diode_max_rel" in _model_html(cmp_html, "impact_ionization.vanoverstraeten").split("<h3>바뀌지 않을 곳</h3>")[1]
    assert "diode_max_rel" in _model_html(cmp_html, "density_gradient.electron").split("<h3>바뀌지 않을 곳</h3>")[1]


def test_compare_report_children_links_and_empty_diagnostics_table(cmp_html):
    assert cmp_html.count('<a href="vs-off/report.html">') == 1 and cmp_html.count("(리포트 없음)") == 14
    assert _section(cmp_html, "diagnostics").count("진단 자식이 없다") == 1
    assert _tile(cmp_html, "자식 성공") == "16 / 16" and "진단 자식 성공" not in cmp_html


def test_compare_report_is_offline_and_figure_text_is_ascii(cmp_html):
    assert "<script" not in cmp_html and "http://" not in cmp_html and "https://" not in cmp_html
    assert 'src="http' not in cmp_html and "<link" not in cmp_html and "@import" not in cmp_html
    assert not re.search(r'href="(?!\S+/report\.html")', cmp_html)
    uris = re.findall(rf'<img src="({re.escape(DATA_URI)}[^"]+)"', cmp_html)
    assert len(uris) == sum(MODEL_FIGURES.values())
    for uri in uris:
        svg = base64.b64decode(uri[len(DATA_URI):]).decode("utf-8")
        assert svg.isascii() and "DejaVuSans-2212" not in svg


def test_compare_report_same_input_gives_same_bytes(tmp_path):
    batch = _build_compare(tmp_path / "a", ("bgn", "fd"))
    first = build_batch_report(batch).read_bytes()
    copy = Path(shutil.copytree(batch, tmp_path / "b" / batch.name))
    (copy / "report.html").unlink()
    assert build_batch_report(copy).read_bytes() == first


def test_failed_child_leaves_a_reason_in_place_of_the_figure_and_the_values(tmp_path):
    batch = _build_compare(tmp_path, ("bgn", "fd"), failed=["bgn-on"])
    text = build_batch_report(batch).read_text(encoding="utf-8")  # 그림 하나가 못 그려져도 리포트는 만들어진다
    bgn, fd = _model_html(text, "bandgap_narrowing.slotboom"), _model_html(text, "statistics.fermi_dirac")
    reason = "bgn-on: 자식 실행 실패(status failed)"
    assert f"그림 없음: {reason}" in _figures(bgn)[0]  # 켬 곡선이 없는 까닭이 그림 아래에 있다(끔 곡선만 그려진다)
    assert "그림 없음" not in _figures(fd)[0]
    table = bgn.split("<h3>차이 표</h3>")[1].split("<h3>카드</h3>")[0]
    assert reason in table and "실패" in table and 'class="num">-</td>' in table  # 값 null은 "-"와 까닭이다
    assert 'id="card-S4-5:bandgap_narrowing.slotboom" class="fail"' in bgn
    assert 'class="fail"' not in fd.split("<h3>카드</h3>")[0]


def _append_solver_rows(run_dir: Path, rows: list[tuple[int, int, bool, int]]) -> None:
    """합성 자식 solver_log.csv에 forward 스윕의 총계 행(점, 시도, 수렴, 반복 수)을 덧붙인다."""
    with (run_dir / "solver_log.csv").open("a", encoding="utf-8", newline="") as fh:
        for point, attempt, converged, iterations in rows:
            fh.write(f"forward,{attempt},{point},anode,{point * 0.1},0.1,{'true' if converged else 'false'},{iterations},,,,\n")


def test_newton_table_and_figure_come_from_the_solver_log_and_relative_error(tmp_path):
    batch = _build_compare(tmp_path, ("bgn",))
    _append_solver_rows(batch / "bgn-off", [(1, 1, True, 4), (2, 2, True, 5), (3, 3, True, 6)])
    _append_solver_rows(batch / "bgn-on", [(1, 1, True, 5), (2, 2, False, 100), (2, 3, True, 9), (3, 4, True, 7)])
    edit_run_json(batch / "bgn-on", lambda doc: doc.update(solver_settings={"relative_error": 1e-10}))
    section = _model_html(build_batch_report(batch).read_text(encoding="utf-8"), "bandgap_narrowing.slotboom")
    assert "그림 없음" not in _figures(section)[1]
    rows = {side: re.findall(r"<td[^>]*>([^<]*)</td>", rest) for side, rest in re.findall(
        r'<tr><th scope="row">bgn-off → bgn-on</th><td>(off|on) bgn-(?:off|on)</td>(.*?)</tr>', section, re.S)}
    off, on = rows["off"], rows["on"]
    assert off == ["-", "3", "6", "5", "3", "0"]  # relative_error, 점, 반복 최대·평균, 시도 합, 재시도 점
    assert on == ["1.000e-10", "3", "9", "7", "4", "1"]  # 점 2는 시도 둘, 마지막 시도의 반복 수 9


def _bias_path_line(section: str) -> str:
    (line,) = re.findall(r'<p class="sub">(켜는 순서[^<]*)</p>', section)
    return line


def test_diode_sections_have_one_bias_path_line_built_from_the_children_sweeps(tmp_path):
    batch = _build_compare(tmp_path, ("bgn", "fd"))
    text = build_batch_report(batch).read_text(encoding="utf-8")
    for model in ("bandgap_narrowing.slotboom", "statistics.fermi_dirac"):
        assert _bias_path_line(_model_html(text, model)) == "켜는 순서: 열평형 → anode 순방향 0–0.8 V", model
    for label, to in (("bgn-off", 0.6), ("bgn-on", 0.6)):  # 줄은 자식 스윕 선언을 따른다
        edit_run_json(batch / label, lambda doc, to=to: doc["sweeps"][0].update({"to": to}))
    edit_run_json(batch / "fd-off", lambda doc: doc["sweeps"][0].update({"from": 0.0, "to": -0.4}))
    (batch / "report.html").unlink()
    text = build_batch_report(batch).read_text(encoding="utf-8")
    assert _bias_path_line(_model_html(text, "bandgap_narrowing.slotboom")) == "켜는 순서: 열평형 → anode 순방향 0–0.6 V"
    assert _bias_path_line(_model_html(text, "statistics.fermi_dirac")) == (
        "켜는 순서: 열평형 → anode 역방향 0–-0.4 V / 열평형 → anode 순방향 0–0.8 V")  # 끈·켠 경로가 다르면 둘 다 쓴다


def test_dg_section_has_the_diode_point_by_point_table_with_the_judged_range_and_failed_on_rows(tmp_path):
    batch = _build_compare(tmp_path / "ok", ("dg-diode",))
    section = _model_html(build_batch_report(batch).read_text(encoding="utf-8"), "density_gradient.electron")
    assert "판정 범위(0.3–0.6 V)" in section
    rows = re.findall(r'<tr><th scope="row">dg-diode-on</th>' + r'<td class="num">([^<]*)</td>' * 4 + r"<td>([^<]*)</td></tr>", section)
    assert [r[0] for r in rows] == ["0.1", "0.2", "0.3", "0.4", "0.5", "0.6", "0.7", "0.8"]  # 열평형 점 0은 빠진다
    assert [r[4] for r in rows] == ["", "", "예", "예", "예", "예", "", ""]
    assert rows[4][3] == "0.125" and rows[1][3] == "3"  # |켜/끈 − 1|: 점 5는 7/8, 점 2는 4배
    failed = _build_compare(tmp_path / "failed", ("dg-diode",), failed=["dg-diode-on"])
    section = _model_html(build_batch_report(failed).read_text(encoding="utf-8"), "density_gradient.electron")
    assert section.count("<td>수렴 안 함</td>") == 8 and "dg-diode-on: 자식 실행 실패(status failed)" in section


def test_diode_pairs_follow_the_other_sweeps_of_the_same_structures():
    def child(structure, solve):
        return {"label": f"{structure}.{solve}", "solve": solve}

    children = {c["label"]: c for c in (child("d-off", "forward"), child("d-off", "reverse"), child("d-dg", "forward"),
                                         child("d-dg", "reverse"), child("m-off", "idvg"))}
    entry = {"off": "d-off.forward", "on": "d-dg.forward"}
    assert report_batch._diode_pairs(children, entry) == [("d-off.forward", "d-dg.forward"), ("d-off.reverse", "d-dg.reverse")]
    del children["d-dg.reverse"]  # 켬 쪽에 쌍이 없으면 순방향 쌍뿐이다
    assert report_batch._diode_pairs(children, entry) == [("d-off.forward", "d-dg.forward")]


def test_diagnostic_children_table_shows_last_converged_point_and_reason_without_failing_the_batch(tmp_path):
    batch = _build_compare(tmp_path, ("bgn",))
    meta = load_batch_meta(batch)
    meta["children"].append({"label": "diode-dg.reverse", "path": "diode-dg.reverse", "solve": "reverse", "status": "failed",
                             "reason": "수렴 실패(합성)", "diagnostic": True})
    meta["diagnostics_children"] = [{"label": "diode-dg.reverse", "status": "failed", "n_converged": 3, "n_requested": 9,
                                     "last_converged_bias": -0.4, "reason": "수렴 실패(합성)"}]
    write_batch_meta(batch, meta)
    text = build_batch_report(batch).read_text(encoding="utf-8")
    row = re.search(r'<tr class="fail"><th scope="row">diode-dg\.reverse</th>(.*?)</tr>', _section(text, "diagnostics"), re.S).group(1)
    assert "3/9점, V = -0.4 V" in row and "수렴 실패(합성)" in row
    assert (_tile(text, "배치 상태"), _tile(text, "자식 성공"), _tile(text, "진단 자식 성공")) == ("완료", "2 / 2", "0 / 1")


def test_interface_profile_follows_the_column_of_the_interface_middle_node():
    xs, ys = [0.0, 1e-6, 2e-6, 3e-6], [0.0, 1e-7, 2e-7, 1e-5, 2e-5]  # 마지막 둘은 50 nm 창 밖
    coords = np.array([[x, y] for x in xs for y in ys])
    electrons, asked = 1e3 * (1.0 + np.arange(len(coords))), []
    columns = {"point": np.array([0, 1, 2]), "V_gate": np.array([0.0, 1.0, 2.0]), "V_drain": np.array([0.0, 0.05, 0.05])}
    run = SimpleNamespace(
        device={"semiconductor_region": "si", "gate_region": "ox"},
        mesh=SimpleNamespace(regions={"si": SimpleNamespace(coords=coords), "ox": SimpleNamespace(coords=np.array([[1e-6, 0.0], [2.4e-6, 0.0]]))}),
        meta={"sweeps": [{"name": "idvg", "contact": "gate", "bias": {"drain": 0.05}}]},
        sweeps={"idvg": SimpleNamespace(columns=columns)},
        fields=lambda solve, point: asked.append(point) or SimpleNamespace(node={"si": {"Electrons": electrons}}),
    )
    curve = report_batch._interface_profile(run, "idvg")
    assert np.allclose(curve.x, [0.0, 1.0, 2.0])  # nm
    assert np.array_equal(curve.y, electrons[10:13])  # 게이트 가운데 1.7 µm에 가장 가까운 열 x = 2 µm, 마지막 고정 바이어스 점 2
    assert asked == [2]


def test_overlay_and_iteration_figures_draw_what_they_are_given():
    curve = figures_compare.Curve(np.array([0.0, 1.0, 2.0]), np.array([1.0, 10.0, 100.0]))
    zero = figures_compare.Curve(np.array([0.0, 1.0]), np.array([0.0, 0.0]))
    kw = {"xlabel": "x", "ylabel": "y", "title": "t"}
    blank = figures_compare.overlay(None, None, **kw)
    both, only_off, only_on = (figures_compare.overlay(*pair, **kw) for pair in ((curve, curve), (curve, None), (None, curve)))
    assert len({blank, both, only_off, only_on}) == 4
    assert figures_compare.overlay(zero, None, log_y=True, **kw) == blank  # 로그 축에는 0을 그리지 않는다
    counts = figures_compare.PointCounts(np.array([1, 2]), np.array([4, 5]), np.array([1, 1]))
    retried = figures_compare.PointCounts(np.array([1, 2]), np.array([4, 5]), np.array([1, 2]))
    assert len({figures_compare.iterations(None, None), figures_compare.iterations(counts, None),
                figures_compare.iterations(retried, None)}) == 3


def _producer_log(run_dir: Path, failures: tuple[int, int], last: tuple[int, int]) -> Path:
    """실제 생산자(sweep.ramp, RunWriter.log_attempt)가 forward 스윕(목표 0.1, 0.2 V)에 쓴 solver_log.csv 경로.

    목표마다 실패 f번 뒤 2**f번 성공해야 목표에 닿으므로 시도 수는 f + 2**f(f = 1이면 3, 2이면 6)이고 마지막 시도의 반복 수는 last다."""
    meta = {"name": "synthetic", "solver": "devsim", "role": "primary", "dimension": 1, "units": {"length": "cm"},
            "current_method": "contact_current",
            "sweeps": [{"name": "forward", "contact": "anode", "from": 0.0, "to": 0.2, "step": 0.1, "n_requested": 3}]}
    writer = RunWriter(run_dir, meta)
    script = [outcome for f, final in zip(failures, last, strict=True)
              for outcome in (*[SolveOutcome(False, 100)] * f, *[SolveOutcome(True, 2)] * (2**f - 1), SolveOutcome(True, final))]
    outcomes, attempts = iter(script), 0

    def log(point, bias, step, outcome):
        nonlocal attempts
        attempts += 1
        writer.log_attempt(sweep="forward", attempt=attempts, point=point, contact="anode", bias=bias, step=step,
                           converged=outcome.converged, iterations=outcome.iterations)

    sweep.ramp(lambda bias: next(outcomes), 0.0, [0.1, 0.2], min_step=1e-6, max_retries=3, log=log,
               on_point=lambda point, bias: None)
    return run_dir / "solver_log.csv"


def test_per_point_newton_table_shows_each_points_last_iterations_and_attempts_for_off_and_on(tmp_path):
    """시도 수 [3, 6]과 [6, 3]은 마지막 반복 수가 같아도 서로 다른 리포트여야 하고, 점마다 한 줄이 그 값을 보인다."""
    off_last, on_last = (9, 7), (8, 6)
    sections = {}
    for name, (off_failures, on_failures) in {"a": ((1, 2), (2, 1)), "b": ((2, 1), (1, 2))}.items():
        batch = _build_compare(tmp_path / name, ("bgn",))
        for side, failures, last in (("off", off_failures, off_last), ("on", on_failures, on_last)):
            shutil.copyfile(_producer_log(tmp_path / f"log-{name}-{side}", failures, last), batch / f"bgn-{side}" / "solver_log.csv")
        sections[name] = _model_html(build_batch_report(batch).read_text(encoding="utf-8"), "bandgap_narrowing.slotboom")
    assert sections["a"] != sections["b"]
    row = r'<tr><th scope="row">(\d+)</th>' + r'<td class="num">([^<]*)</td>' * 5 + "</tr>"
    # 점, 스윕 전극 전압, 끈 마지막 반복·시도, 켬 마지막 반복·시도
    assert re.findall(row, sections["a"]) == [("1", "0.1", "9", "3", "8", "6"), ("2", "0.2", "7", "6", "6", "3")]
    assert re.findall(row, sections["b"]) == [("1", "0.1", "9", "6", "8", "3"), ("2", "0.2", "7", "3", "6", "6")]


@pytest.mark.parametrize("fixed_bias", [False, True])
def test_point_counts_count_halving_attempts_with_a_blank_point_cell(tmp_path, fixed_bias):
    """실제 생산자(sweep.ramp, RunWriter.log_attempt)가 쓴 로그: 반분 중간 시도(point 빈 칸)는 다음 요청 점의 시도로 센다.

    fixed_bias이면 다른 전극의 고정 바이어스 ramp(반분 한 번, 마지막 시도가 점 1)가 앞에 있어도 그 행은 세지 않는다."""
    meta = {
        "name": "synthetic", "solver": "devsim", "role": "primary", "dimension": 1,
        "units": {"length": "cm"}, "current_method": "contact_current",
        "sweeps": [{"name": "idvg", "contact": "gate", "from": 0.0, "to": 0.2, "step": 0.1, "n_requested": 3,
                    **({"bias": {"drain": 0.05}} if fixed_bias else {})}],
    }
    writer = RunWriter(tmp_path, meta)
    attempts = {"gate": 0, "drain": 0}

    def sweep_log(contact: str, last: bool):
        def log(point, bias, step, outcome):
            attempts[contact] += 1
            base = {"sweep": "idvg", "attempt": attempts[contact], "point": point if last else None,
                    "contact": contact, "bias": bias, "step": step}
            writer.log_attempt(**base, converged=outcome.converged, iterations=outcome.iterations)
            writer.log_attempt(**base, region="si", equation="Potential", abs_error=1.0, rel_error=1.0)
        return log

    def ramp_with(outcomes, start, targets, contact, last):
        script = iter(outcomes)
        return sweep.ramp(lambda bias: next(script), start, targets, min_step=1e-6, max_retries=3,
                          log=sweep_log(contact, last), on_point=lambda point, bias: None)

    if fixed_bias:  # 점 1에 닿는 마지막 시도가 있지만 스윕 전극이 아니다
        ramp_with([SolveOutcome(False, 100), SolveOutcome(True, 3), SolveOutcome(True, 5)], 0.0, [0.05], "drain", True)
    ramp_with([SolveOutcome(False, 100), SolveOutcome(True, 4), SolveOutcome(True, 9), SolveOutcome(True, 7)],
              0.0, [0.1, 0.2], "gate", True)
    run = SimpleNamespace(meta=meta, solver_log=lambda: Run.solver_log(SimpleNamespace(path=tmp_path)))
    counts = report_batch._point_counts(run, "idvg")
    assert counts.point.tolist() == [1, 2]
    assert counts.iterations.tolist() == [9, 7]  # 점마다 마지막 시도
    assert counts.attempts.tolist() == [3, 1]  # (1, 0.1, false), (빈 칸, 0.05, true), (1, 0.1, true)


def test_ii_section_shows_the_hu_diagnostic_row_without_touching_extract_or_verify_json(tmp_path):
    batch = make_comparison_batch(tmp_path, ("ii", "ii-diode"))
    write_comparison_extraction(batch, ii_diode_range=II_DIODE_RANGE, dg_diode_range=DG_DIODE_RANGE)
    write_verify_compare(batch, run_cards_compare(batch))
    shutil.copy(EXAMPLE_MOS_OFF, batch / "ii-off" / "input.yaml")  # 합성 자식에는 구조 파일이 없다. Hu 값은 끈 자식의 구조로 계산한다
    section = _model_html(build_batch_report(batch).read_text(encoding="utf-8"), "impact_ionization.vanoverstraeten")
    [row] = re.findall(r'<p class="sub">ii-off → ii-on: Hu[^<]*</p>', section)
    hu, ratio = (float(v) for v in re.search(r"I_b/I_d = (\S+), 시뮬레이션 ib_rel/Hu = (\S+)\.", row).groups())
    assert hu == pytest.approx(3.94e-4, rel=2e-3)  # impact_ionization.md 식 7의 값(계획의 3.98e-4는 반올림)
    extract = json.loads((batch / "batch-extract.json").read_text(encoding="utf-8"))
    ib_rel = next(r["delta"] for r in extract["comparisons"] if r["quantity"] == "ib_rel")
    assert ratio == pytest.approx(ib_rel / hu, rel=1e-3) and "진단 참고값이고 판정이 아니다" in row
    assert "ii-diode" not in row  # invariant 쌍에는 행이 없다
    for name in ("batch-extract.json", "verify.json"):
        assert "Hu" not in (batch / name).read_text(encoding="utf-8")

def test_fulljac_section_has_the_same_content_as_the_philips_section(tmp_path):
    """B-19: fulljac은 philips와 같은 모델이라 절의 그림(겹친 곡선 포함)·표·카드·바이어스 경로(drain ramp)가 같다."""
    philips, fulljac = "velocity_saturation.philips", "velocity_saturation.philips_fulljac"
    sections = {}
    for model in (philips, fulljac):
        batch = make_comparison_batch(tmp_path / model, ("vs", "vs-lin"))
        meta = json.loads((batch / "batch.json").read_text(encoding="utf-8"))
        for entry in meta["compare"]:
            entry["model"] = model
        (batch / "batch.json").write_text(json.dumps(meta), encoding="utf-8")
        write_comparison_extraction(batch, ii_diode_range=II_DIODE_RANGE, dg_diode_range=DG_DIODE_RANGE)
        write_verify_compare(batch, run_cards_compare(batch))
        sections[model] = _model_html(build_batch_report(batch).read_text(encoding="utf-8"), model)
    assert len(re.findall(r"<img ", sections[fulljac])) == MODEL_FIGURES[philips]
    assert TURN_ON_ORDER in sections[fulljac]
    renamed = sections[fulljac].replace(fulljac, philips).replace(re.sub(r"[^A-Za-z0-9]+", "-", fulljac), re.sub(r"[^A-Za-z0-9]+", "-", philips))
    assert renamed == sections[philips]


def test_width_contact_table_shows_excluded_electrode_as_excluded_not_failed():
    """S5-1이 잡음 바닥 아래로 뺀 전극은 중립 행의 '판정 제외'이고, 일부만 덮인 실패 전극은 그대로 fail 행이다."""
    sweep = {"coverage": 1.0, "n_compared": 5, "n_excluded": 0}
    excluded_text = "잡음 바닥 아래(판정 제외)"
    card = {"details": {"pairs": {"w": {"contacts": {
        "gate": {"status": "비교 불가(잡음)", "e_max": None, "sweeps": {"s": sweep},
                 "excluded": excluded_text, "threshold": 1.5e-12, "i_abs_max": 3.0e-14},
        "drain": {"status": "ok", "e_max": 0.5, "sweeps": {"s": {"coverage": 0.4, "n_compared": 2, "n_excluded": 3}}},
    }}}}}
    rows = {m.group(1): m.group(0) for m in re.finditer(r'<tr[^>]*><th scope="row">(\w+)</th>.*?</tr>',
                                                         report_batch._width_contact_rows(card, "w", "s"), re.S)}
    assert 'class="fail"' not in rows["gate"]
    assert "판정 제외" in rows["gate"] and excluded_text in rows["gate"]
    assert report_batch._num(3.0e-14) in rows["gate"] and report_batch._num(1.5e-12) in rows["gate"]
    assert 'class="fail"' in rows["drain"]


def _nano_report(batch: Path) -> str:
    from opentcad.results.batch import write_nano_extraction
    from opentcad.verify import run_cards_nano, write_verify_nano

    write_nano_extraction(batch)
    write_verify_nano(batch, run_cards_nano(batch))
    return build_batch_report(batch).read_text(encoding="utf-8")


def test_nano_report_has_table_figures_comparison_and_child_links(tmp_path):
    """나노 배치 리포트(계획 m6-nano 할 일 11 (d)): 추출 표, 단채널 소자마다 lin·sat 그림, 켬·끔 비교 그림 둘, 자식 링크."""
    from _nano_synth import LONG, SHORTS, make_nano_batch

    batch = make_nano_batch(tmp_path)
    for child in [*LONG.values(), *(label for _, lin, sat in SHORTS for label in (lin, sat))]:
        (batch / child / "report.html").write_text("", encoding="utf-8")
    html = _nano_report(batch)
    for section in ('id="nano-table"', 'id="nano-short"', 'id="nano-long"', 'id="children"'):
        assert section in html
    images = re.findall(r'<img [^>]*src="data:image/svg\+xml;base64,([^"]+)"', html)
    assert len(images) == len(SHORTS) + 2
    assert all(base64.b64decode(image).isascii() for image in images)  # 그림 글자는 ASCII
    for card_id in ("S6-1", *(f"S6-2/{structure}" for structure, _, _ in SHORTS), "S6-3", "S6-4"):
        assert card_id in html
    assert "E_1/q (mV)" in html and "봉우리 깊이 (nm)" in html
    for label in LONG.values():
        assert f'href="{label}/report.html"' in html
    assert html == _nano_report(batch)  # 같은 입력이면 바이트가 같다


def test_nano_report_marks_ioff_below_floor_and_failed_long_child(tmp_path):
    from _nano_synth import make_nano_batch

    html = _nano_report(make_nano_batch(tmp_path, floor=1e-16, failed=("gaa-L1000-dg.lin",)))
    assert "&lt; 1000 I_floor" in html and "≥ " in html
    assert "자식 실행 실패(status failed)" in html
    assert len(re.findall(r"<img ", html)) == 4  # 실패한 쪽은 그리지 않고 그림 자리는 남는다


def _dg_interface_figures(batch: Path) -> list[str]:
    section = _model_html(build_batch_report(batch).read_text(encoding="utf-8"), "density_gradient.electron")
    return [fig for fig in _figures(section) if "계면 근처 n(y)" in fig]


@pytest.mark.parametrize("gate_region", [None, "nope"], ids=["missing", "not-in-mesh"])
def test_interface_figure_without_usable_gate_region_is_empty_with_the_reason(tmp_path, gate_region):
    batch = _build_compare(tmp_path, ("dg",))
    (intact,) = _dg_interface_figures(batch)
    assert "device.gate_region" not in intact  # 합성 메쉬의 계면 열은 짧아 그림이 비어도 gate_region 까닭은 없다
    edit_run_json(batch / "dg-on", lambda doc: doc["device"].pop("gate_region") if gate_region is None
                  else doc["device"].update(gate_region=gate_region))
    (batch / "report.html").unlink()
    (figure,) = _dg_interface_figures(batch)  # 리포트는 만들어지고 그림 자리는 그대로다
    assert f"dg-on: run.json device.gate_region이 없거나 메쉬에 없다({gate_region})" in figure
