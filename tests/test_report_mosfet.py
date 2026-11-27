"""MOSFET report.html 시험.

스모크 소자 실행(세션 fixture ``stage3_smoke_run``, 실제 DEVSIM)의 복사본에 extract.json과 verify.json을 더해 리포트를 만든다.
extract.json은 `extraction` 순수 함수로 results/format.md 형식대로 만들고, verify.json은 손으로 쓴 카드(S3-6 경고 실패 포함)다.
카드 값은 시험용 숫자이고 판정 계산은 이 시험의 대상이 아니다. 글리프 경고(UserWarning)는 실패로 본다.
"""

import base64
import dataclasses
import json
import re
import shutil
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pytest
from matplotlib.axes import Axes

from opentcad.report import build_report
from opentcad.report.html import _summary
from opentcad.report.figures_mosfet import MOSFET_CAPTIONS, MOSFET_FIGURES, MosfetFigureData, id_vg_log
from opentcad.results import extraction, load_run

pytestmark = pytest.mark.filterwarnings("error::UserWarning")

DATA_URI = "data:image/svg+xml;base64,"
MAPS = slice(3, 7)  # 9개 중 단면 맵 4개
STALL_ABOVE = 1.45  # 실패 스윕 시험: 이 게이트 전압 위에서는 solve가 수렴하지 않는다
K_STAR_MAPS = (4, 6)


def _extract_doc(run_dir: Path) -> dict:
    """선형 게이트 스윕의 추출값을 순수 함수로 구해 extract.json 형식(할 일 7)의 dict로 돌려준다."""
    run = load_run(run_dir)
    device, roles = run.device, run.device["roles"]
    name = extraction.linear_gate_sweep(run.meta)
    decl = next(s for s in run.meta["sweeps"] if s["name"] == name)
    columns = run.sweeps[name].columns
    rows = extraction.fixed_bias_rows(columns, decl["bias"])
    pts = [int(p) for p in columns["point"][rows]]
    vg, i_d = columns[f"V_{roles['gate']}"][rows], columns[f"I_{roles['drain']}"][rows]
    v_d = decl["bias"][roles["drain"]]
    i_crit = extraction.critical_current(device["L"], device["W"])
    i_floor, i_leak = 1e-13, extraction.leakage_current(i_d)

    vth, (a, b) = extraction.threshold_voltage(vg, i_d, i_crit)
    ss, used = extraction.subthreshold_swing(vg, i_d, i_crit, i_floor=i_floor, i_leak=i_leak)
    mu = extraction.gm_mobility(vg, i_d, vth, length=device["L"], width=device["W"], c_ox=device["C_ox"], v_d=v_d)
    vmax, rows3 = extraction.vth_max_gm(vg, i_d, v_d)
    return {
        "schema_version": 1, "kind": "opentcad.extraction",
        "device": {k: device[k] for k in ("kind", "channel", "L", "t_ox", "W", "C_ox")},
        "i_crit": i_crit, "i_floor": i_floor, "i_leak": i_leak, "linear_sweep": name,
        "sweeps": {name: {
            "v_d": v_d, "points": pts,
            "vth": {"value": vth, "points": [pts[a], pts[b]]},
            "ss": {"value": ss, "points": [pts[k] for k in used], "n_points": len(used)},
            "mu_ext": {"value": mu["mu_ext"], "gm": mu["gm"], "point": pts[mu["point"]],
                       "points": [pts[k] for k in mu["points"]], "vg": mu["vg"]},
            "vth_max_gm": {"value": vmax, "points": [pts[k] for k in rows3]},
        }},
    }


def _verify_doc(extract: dict) -> dict:
    """손으로 쓴 verify.json: 오류 등급 카드는 통과, S3-6(경고)만 실패."""
    sweep = extract["sweeps"][extract["linear_sweep"]]
    ss, mu = sweep["ss"]["value"], sweep["mu_ext"]["value"]

    def card(cid, title, passed, value, limit, unit, details, severity="error"):
        return {"id": cid, "title": title, "passed": passed, "value": value, "limit": limit, "unit": unit,
                "details": details, "severity": severity}

    return {
        "schema_version": 1,
        "cards": [
            card("S3-1", "SS가 Pao–Sah와 같다", True, 0.004, 0.01, "비",
                 {"ss": ss, "ss_ref": ss / 1.004, "ss_textbook": 79.77, "ss_points": sweep["ss"]["points"],
                  "ss_ref_points": sweep["ss"]["points"]}),
            card("S3-2", "μ_ext가 μ_in과 같다", True, 0.03, 0.05, "비",
                 {"mu_ext": mu, "mu_in": 1417.0, "ratio": mu / 1417.0, "mu_ratio_ref": 0.95}),
            card("S3-3", "열평형 전류", True, 1e-11, 5e-10, "A/cm", {"per_contact": {}, "i_min": 1e-13}),
            card("S3-6", "V_th가 Pao–Sah와 같다", False, 0.05, 0.02, "V",
                 {"vth": sweep["vth"]["value"], "vth_ref": sweep["vth"]["value"] - 0.05, "vth_testing": 0.946},
                 severity="warning"),
            card("S3-7", "SS_ref 재현", None, None, None, "", {"reason": "해당 없음: 시험용"}),
        ],
        "noise_floor": {"devsim": extract["i_floor"], "mesh_half": None},
        "diagnostics": {"premises": {}, "extraction": "extract.json"},
    }


def _write(run_dir: Path, extract: dict | None, verify: dict) -> None:
    if extract is not None:
        (run_dir / "extract.json").write_text(json.dumps(extract, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    (run_dir / "verify.json").write_text(json.dumps(verify, ensure_ascii=False, allow_nan=False), encoding="utf-8")


@pytest.fixture(scope="module")
def mosfet_dir(stage3_smoke_run, tmp_path_factory) -> Path:
    path = tmp_path_factory.mktemp("report-mosfet") / "run"
    shutil.copytree(stage3_smoke_run, path)
    extract = _extract_doc(path)
    _write(path, extract, _verify_doc(extract))
    return path  # report.html은 variant_dirs가 프로세스 풀에서 함께 만든다


@pytest.fixture(scope="module")
def variant_dirs(mosfet_dir, tmp_path_factory) -> dict[str, Path]:
    """기본 실행과 입력을 바꾼 사본들의 리포트를 프로세스 풀에서 동시에 한 번씩 만든다(리포트 빌드가 시험 시간의 대부분이다).

    사본마다 report.html이 들어 있고, 시험은 각자 자기 사본의 결과만 검사한다. 글리프 경고(UserWarning)는 일꾼 프로세스에서도 실패다.
    """
    base = tmp_path_factory.mktemp("report-mosfet-variants")
    extract = json.loads((mosfet_dir / "extract.json").read_text(encoding="utf-8"))
    k_star = extract["sweeps"]["idvg"]["mu_ext"]["point"]
    dirs: dict[str, Path] = {"base": mosfet_dir}

    def copy(name: str, *ignore: str) -> Path:
        dirs[name] = base / name
        shutil.copytree(mosfet_dir, dirs[name], ignore=shutil.ignore_patterns("report.html", *ignore))
        return dirs[name]

    (copy("missing_kstar") / "fields" / "idvg" / f"{k_star:04d}.npz").unlink()

    run_dir = copy("no_linear")
    meta = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    meta["sweeps"][0]["bias"] = {"drain": 0.1}  # 드레인이 0.05 V가 아니라 D-15 선형 게이트 스윕이 아니다
    (run_dir / "run.json").write_text(json.dumps(meta, ensure_ascii=False), encoding="utf-8")

    copy("no_extract", "extract.json")

    run_dir = copy("mu_error")
    extract["sweeps"]["idvg"]["mu_ext"] = {"error": "k*가 끝 점이라 중앙 차분을 할 수 없다"}
    (run_dir / "extract.json").write_text(json.dumps(extract, ensure_ascii=False), encoding="utf-8")

    path = copy("no_electrons") / "fields" / "idvg" / f"{k_star:04d}.npz"
    with np.load(path) as npz:
        kept = {k: npz[k] for k in npz.files if not k.endswith("Electrons")}
        assert len(kept) < len(npz.files)
    np.savez(path, **kept)

    with ProcessPoolExecutor(max_workers=len(dirs), initializer=warnings.simplefilter, initargs=("error", UserWarning)) as pool:
        for future in [pool.submit(build_report, run_dir) for run_dir in dirs.values()]:
            future.result()
    return dirs


@pytest.fixture(scope="module")
def html_text(mosfet_dir, variant_dirs) -> str:
    return (mosfet_dir / "report.html").read_text(encoding="utf-8")


def _svgs(html: str) -> list[str]:
    return [base64.b64decode(p).decode("utf-8") for p in re.findall(r'src="data:image/svg\+xml;base64,([^"]+)"', html)]


def test_nine_inline_svg_images(html_text):
    assert len(MOSFET_FIGURES) == len(MOSFET_CAPTIONS) == 9
    assert html_text.count(DATA_URI) == 9
    images = re.findall(r"<img [^>]*>", html_text)
    assert len(images) == 9
    for tag in images:
        assert 'width="384"' in tag and 'height="288"' in tag and "alt=" in tag
    for svg in _svgs(html_text):
        assert svg.lstrip().startswith("<?xml") and "<svg" in svg


def test_report_is_offline_and_static(html_text):
    assert "http://" not in html_text and "https://" not in html_text
    assert "<script" not in html_text and "<link" not in html_text
    assert not re.search(r'(?:src|href)\s*=\s*"(?!data:image/svg\+xml;base64,)', html_text)
    for svg in _svgs(html_text):
        assert "<script" not in svg
        assert all(href.startswith(("data:image/png;base64,", "#")) for href in re.findall(r'href="([^"]*)"', svg))


def test_cross_section_maps_are_raster_and_the_rest_are_vector(html_text):
    svgs = _svgs(html_text)
    for k, svg in enumerate(svgs):
        assert ("<image" in svg) == (k in range(MAPS.start, MAPS.stop)), k


def test_viewport_charset_and_sections(html_text):
    assert '<meta name="viewport" content="width=device-width, initial-scale=1">' in html_text
    assert '<meta charset="utf-8">' in html_text
    for heading in ("검증 카드", "추출값", "그림", "스윕 상태", "파라미터", "실행 환경"):
        assert f"<h2>{heading}</h2>" in html_text


def test_warning_card_badge_and_summary_tiles(html_text):
    row = re.search(r'<tr id="card-S3-6".*?</tr>', html_text, re.DOTALL).group(0)
    assert 'class="warn"' in row and '<span class="badge warn">경고</span>' in row and "실패" not in row
    assert '<div class="stat "><b>0</b><span>카드 실패</span></div>' in html_text
    assert '<div class="stat warn"><b>1</b><span>경고</span></div>' in html_text
    assert "통과" in re.search(r'<tr id="card-S3-1".*?</tr>', html_text, re.DOTALL).group(0)


def test_extraction_table(html_text, mosfet_dir):
    section = re.search(r'<section id="extraction">.*?</section>', html_text, re.DOTALL).group(0)
    assert "W = 1 cm" in section and "SS_ref" in section
    extract = json.loads((mosfet_dir / "extract.json").read_text(encoding="utf-8"))
    sweep = extract["sweeps"]["idvg"]
    assert f"{sweep['vth']['value']:.4g}" in section and f"{sweep['ss']['value']:.4g}" in section
    for label in ("V_th", "SS", "μ_ext", "μ_ext/μ_in", "SS 교과서 식", "V_th,ref", "최대 g_m 외삽", "I_crit", "I_floor", "SS 점 수"):
        assert label in section, label
    assert "A/cm" in section  # I_floor 단위는 run.json units.terminal_current


def test_sweep_table_shows_segments_and_fixed_bias(html_text):
    sweeps = re.search(r'<section id="sweeps">.*?</section>', html_text, re.DOTALL).group(0)
    assert "고정 drain 0.05 V" in sweeps and "0 → 0.7 (0.35)" in sweeps and "None" not in sweeps


def test_same_input_builds_the_same_bytes(mosfet_dir, variant_dirs):
    """같은 경로에 다시 빌드해도(기존 report.html을 덮어써야 한다) 바이트가 같다."""
    p1 = build_report(mosfet_dir)
    b1 = p1.read_bytes()
    p2 = build_report(mosfet_dir)
    b2 = p2.read_bytes()
    assert p1 == p2 == mosfet_dir / "report.html"
    assert b1 == b2


def test_missing_kstar_field_gives_empty_figures_with_reason(mosfet_dir, variant_dirs):
    k_star = json.loads((mosfet_dir / "extract.json").read_text(encoding="utf-8"))["sweeps"]["idvg"]["mu_ext"]["point"]
    run_dir = variant_dirs["missing_kstar"]
    data = MosfetFigureData.from_run(load_run(run_dir))
    assert set(data.notes) == {"map_potential_kstar", "map_electrons_kstar"} and data.fields_k is None
    html = (run_dir / "report.html").read_text(encoding="utf-8")
    svgs = _svgs(html)
    for k in K_STAR_MAPS:
        assert "<image" not in svgs[k]
        assert f"점 {k_star}의 필드를 읽을 수 없다: 필드 파일이 없다" in html
    assert html.count("그림 없음:") == 2
    assert "<image" in svgs[3] and "<image" in svgs[5] and "<image" not in svgs[0]
    print("notes:", data.notes)


def test_without_linear_sweep_linear_figures_and_kstar_maps_are_empty(variant_dirs):
    html = (variant_dirs["no_linear"] / "report.html").read_text(encoding="utf-8")
    svgs = _svgs(html)
    assert html.count("그림 없음: 선형 게이트 스윕 없음") == 5
    assert [("<image" in svg) for svg in svgs[:7]] == [False, False, False, True, False, True, False]
    assert "선형 게이트 스윕" in re.search(r'<section id="extraction">.*?</section>', html, re.DOTALL).group(0)


def test_without_extract_json_takes_kstar_from_run_json(mosfet_dir, variant_dirs):
    """extract.json이 없어도 k*는 run.json이 기록한 값(field_points의 둘째 점)이라 맵이 그려진다."""
    full = MosfetFigureData.from_run(load_run(mosfet_dir))
    run_dir = variant_dirs["no_extract"]
    data = MosfetFigureData.from_run(load_run(run_dir))
    assert data.kstar == full.kstar and data.notes == {} and data.kstar_reason is None
    html = (run_dir / "report.html").read_text(encoding="utf-8")
    assert html.count(DATA_URI) == 9 and "그림 없음:" not in html


def test_kstar_maps_are_drawn_when_mobility_is_impossible(mosfet_dir, variant_dirs):
    """k*가 끝 점이면 extract.json mu_ext가 error지만 k*의 필드는 저장돼 있으므로 맵·표식은 그려야 한다."""
    full = MosfetFigureData.from_run(load_run(mosfet_dir))
    run_dir = variant_dirs["mu_error"]
    data = MosfetFigureData.from_run(load_run(run_dir))
    assert data.kstar == full.kstar and data.fields_k is not None and data.notes == {}
    assert data.entry("mu_ext") is None  # g_m에서 나오는 값만 없다
    svgs = _svgs((run_dir / "report.html").read_text(encoding="utf-8"))
    assert all("<image" in svgs[k] for k in range(MAPS.start, MAPS.stop))


def test_field_missing_one_quantity_empties_only_that_figure(variant_dirs):
    run_dir = variant_dirs["no_electrons"]
    data = MosfetFigureData.from_run(load_run(run_dir))
    assert data.fields_k is not None and set(data.notes) == {"map_electrons_kstar"}
    html = (run_dir / "report.html").read_text(encoding="utf-8")
    svgs = _svgs(html)
    assert "<image" in svgs[4] and "<image" not in svgs[6]  # 전위 맵은 그려지고 전자 맵만 빔
    assert "그림 없음: 필드에 Electrons가 없다" in html and html.count("그림 없음:") == 1


def test_log_plot_draws_magnitude_of_negative_current(mosfet_dir, monkeypatch):
    data = MosfetFigureData.from_run(load_run(mosfet_dir))
    i_d = data.i_d.copy()
    i_d[0] = -1e-12  # 음수 표본
    i_d[1] = 0.0  # 정확한 0만 버린다
    plotted: list[np.ndarray] = []
    original = Axes.plot

    def spy(self, *args, **kwargs):
        if kwargs.get("label") == "$I_d$":
            plotted.append(np.asarray(args[1]))
        return original(self, *args, **kwargs)

    monkeypatch.setattr(Axes, "plot", spy)
    id_vg_log(dataclasses.replace(data, i_d=i_d))
    assert len(plotted) == 1 and len(plotted[0]) == len(i_d) - 1
    assert plotted[0][0] == 1e-12 and np.all(plotted[0] > 0)


def test_warning_tile_follows_severity_not_failure(mosfet_dir):
    run = load_run(mosfet_dir)
    card = {"id": "S3-6", "title": "t", "passed": True, "value": 0.0, "limit": 1.0, "unit": "V", "details": {}}
    stats, _ = _summary(run, [{**card, "severity": "warning"}])
    assert '<div class="stat warn"><b>0</b><span>경고</span></div>' in stats  # 통과한 경고 카드도 0건으로 보인다
    stats, _ = _summary(run, [{**card, "severity": "warning", "passed": None}])
    assert "<span>경고</span>" in stats
    stats, _ = _summary(run, [card, {**card, "id": "x", "passed": False}])  # severity 없는 다이오드 꼴 카드
    assert "경고" not in stats and '<b>1</b><span>카드 실패</span>' in stats


@pytest.fixture(scope="module")
def failed_sweep_dir(stage3_smoke_run, mosfet_dir, tmp_path_factory) -> Path:
    """실패 스윕 사본(DEVSIM 없음): 스모크 실행을 복사해 게이트 스윕이 점 12(1.45 V)에서 멈춘 실제 러너 기록 꼴로 고친다.

    러너가 정한 k*는 점 13(2.0 V)이라 닿기 전에 멈췄다는 까닭이 diagnostics.field_point에 남고, 점 13·14의 필드는 없다.
    """
    out = tmp_path_factory.mktemp("report-mosfet-failed") / "run"
    shutil.copytree(stage3_smoke_run, out, ignore=shutil.ignore_patterns("report.html"))
    last = 12
    for name in ("idvg.iv.csv", "solver_log.csv"):
        lines = (out / name).read_text(encoding="utf-8").splitlines(keepends=True)
        col = lines[0].split(",").index("point")
        keep = [line for line in lines[1:] if not line.split(",")[col] or int(line.split(",")[col]) <= last]
        (out / name).write_text(lines[0] + "".join(keep), encoding="utf-8")
    for k in (13, 14):
        (out / "fields" / "idvg" / f"{k:04d}.npz").unlink()
    meta = json.loads((out / "run.json").read_text(encoding="utf-8"))
    reason = "k* = 점 13의 필드를 저장하지 못했다(스윕이 그 점에 닿기 전에 멈췄다)"
    decl = meta["sweeps"][0]
    decl.update(status="failed", n_converged=last + 1, field_points=[0], failure={
        "target_bias": 2.0, "last_converged_bias": STALL_ABOVE, "last_step": 0.55, "attempts": 8,
        "reason": "최소 스텝 미만으로 줄여도 수렴하지 않았다"})
    meta["status"] = "failed"
    meta["diagnostics"] = {"field_point": {"sweep": "idvg", "reason": reason}}
    (out / "run.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    doc = extraction.extract_run(load_run(out))  # 실제 추출기: 수렴한 행만으로 V_th는 구하나 mu_ext는 중앙 차분 오류다
    (out / "extract.json").write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    full = json.loads((mosfet_dir / "extract.json").read_text(encoding="utf-8"))  # 카드 값은 시험용
    (out / "verify.json").write_text(json.dumps(_verify_doc(full), ensure_ascii=False, allow_nan=False), encoding="utf-8")
    return out


def test_failed_sweep_shows_no_kstar_instead_of_last_converged_point(failed_sweep_dir, mosfet_dir):
    meta = load_run(failed_sweep_dir).meta
    decl, reached = meta["sweeps"][0], load_run(failed_sweep_dir).sweeps["idvg"].columns["point"]
    full_k = MosfetFigureData.from_run(load_run(mosfet_dir)).kstar
    assert decl["status"] == "failed" and decl["field_points"] == [0] and int(reached.max()) < full_k
    reason = meta["diagnostics"]["field_point"]["reason"]
    assert f"k* = 점 {full_k}의 필드를 저장하지 못했다" in reason
    # extract.json이 마지막 수렴 행(점 12)을 k*로 보더라도 리포트는 러너가 기록한 k*만 따른다
    for mu in (None, {"value": 1.0, "gm": 1.0, "point": int(reached.max()), "points": [], "vg": 1.0}):
        run_dir = failed_sweep_dir.parent / f"mu-{mu is None}"
        shutil.copytree(failed_sweep_dir, run_dir, ignore=shutil.ignore_patterns("report.html"))
        if mu is not None:
            extract = json.loads((run_dir / "extract.json").read_text(encoding="utf-8"))
            extract["sweeps"]["idvg"]["mu_ext"] = mu
            (run_dir / "extract.json").write_text(json.dumps(extract, ensure_ascii=False), encoding="utf-8")
        data = MosfetFigureData.from_run(load_run(run_dir))
        assert data.kstar is None and data.fields_k is None and data.kstar_reason == reason
        assert set(data.notes) == {"map_potential_kstar", "map_electrons_kstar"}
        assert all(note == reason for note in data.notes.values())


def test_failed_sweep_report_has_no_marker_and_shows_the_recorded_reason(failed_sweep_dir, monkeypatch):
    run = load_run(failed_sweep_dir)
    reason = run.meta["diagnostics"]["field_point"]["reason"]
    labels: list[str | None] = []
    original = Axes.plot
    monkeypatch.setattr(Axes, "plot", lambda self, *a, **kw: (labels.append(kw.get("label")), original(self, *a, **kw))[1])
    html = build_report(failed_sweep_dir).read_text(encoding="utf-8")
    assert "$V_{th}$ + 1 V" not in labels and "$k^*$" not in labels  # 다른 점에 표식을 찍지 않는다
    svgs = _svgs(html)
    assert all("<image" not in svgs[k] for k in K_STAR_MAPS) and "<image" in svgs[3] and "<image" in svgs[5]
    assert html.count("그림 없음:") == 2 and html.count(_esc_reason(reason)) == 3  # 맵 사유 2개 + 추출값 표의 k* 행
    section = re.search(r'<section id="extraction">.*?</section>', html, re.DOTALL).group(0)
    assert "<th scope=\"row\">k*</th>" in section and _esc_reason(reason) in section


def _esc_reason(reason: str) -> str:
    return reason.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
