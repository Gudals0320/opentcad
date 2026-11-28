"""배치 리포트 시험(합성 배치 폴더, devsim 없음). 계획 E-13.

기본 합성 배치는 L ∈ {2, 1, 0.5, 0.35, 0.25} µm, V_d = 0.05·1.5 V 자식 10개다. 리포트는 batch-extract.json·verify.json과
자식 run을 읽기만 하므로 카드 값은 시험용 숫자(`write_batch_verify` 기본)이고 판정 계산은 이 시험의 대상이 아니다.
"""

from __future__ import annotations

import base64
import re
import shutil
from pathlib import Path

import pytest
from _batch_synth import V_DD, default_label, edit_run_json, make_batch, write_batch_verify

from opentcad.report import build_batch_report
from opentcad.results import load_batch_meta, write_batch_extraction, write_batch_meta

pytestmark = pytest.mark.filterwarnings("error::UserWarning")

UM = 1e-4
V_LIN = 0.05
LIN = {2.0: 0.900, 1.0: 0.895, 0.5: 0.880, 0.35: 0.840, 0.25: 0.780}
SAT = {2.0: 0.890, 1.0: 0.870, 0.5: 0.800, 0.35: 0.700, 0.25: 0.580}
LENGTHS = tuple(LIN)
FEW = (2.0, 0.5, 0.25)  # 경계 사례 시험은 L 셋만 쓴다(그림 수에 비례하는 시간을 줄인다)
DATA_URI = "data:image/svg+xml;base64,"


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
