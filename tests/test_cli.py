"""``sim check``·``sim run`` 명령과 종료 코드.

명령은 subprocess(``python -m opentcad.cli``)로 돌려 실제 종료 코드와 출력 인코딩을 본다. 결과를 쓰는 시험은
모두 ``tmp_path``를 현재 작업 폴더로 해서 저장소의 ``runs/``를 건드리지 않는다.
"""

from __future__ import annotations

import json
import multiprocessing
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

from opentcad import cli, pipeline
from opentcad.engine import EngineError
from opentcad.results import load_run
from opentcad.verify import Card

EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "diode1d.yaml"
EXAMPLE_2D = Path(__file__).resolve().parent.parent / "examples" / "mosfet2d.yaml"
STAGE3 = Path(__file__).resolve().parent / "data" / "stage3"
STAGE6 = Path(__file__).resolve().parent / "data" / "stage6"
TINY = STAGE3 / "mosfet2d_tiny.yaml"


def sim(args: list[str], cwd: Path, env: dict[str, str] | None = None) -> subprocess.CompletedProcess:
    if env is None:
        env = {**os.environ, "PYTHONIOENCODING": "utf-8"}
    return subprocess.run(
        [sys.executable, "-m", "opentcad.cli", *args],
        cwd=cwd, env=env, capture_output=True, encoding="utf-8", check=False, stdin=subprocess.DEVNULL,
    )


def write_variant(tmp_path: Path, old: str, new: str, name: str = "variant.yaml") -> Path:
    """기준 예제에서 한 군데를 바꾼 YAML을 tmp_path에 쓴다."""
    text = EXAMPLE.read_text(encoding="utf-8")
    assert old in text
    path = tmp_path / name
    path.write_text(text.replace(old, new, 1), encoding="utf-8")
    return path


# (a) check 성공 ---------------------------------------------------------------------------


def test_check_example_summary(tmp_path):
    result = sim(["check", str(EXAMPLE)], tmp_path)
    assert result.returncode == 0, result.stderr
    assert "pn-diode-1d" in result.stdout
    assert "300 K" in result.stdout  # 온도
    assert "acceptor" in result.stdout and "donor" in result.stdout  # 도핑 표
    assert "17점" in result.stdout and "21점" in result.stdout  # 스윕 점 수
    assert "Si.taun" in result.stdout  # 덮어쓴 파라미터
    assert not (tmp_path / "runs").exists()


def test_check_does_not_import_devsim(tmp_path):
    code = "import sys; from opentcad import cli; code = cli.main(['check', sys.argv[1]]); print('devsim' in sys.modules, code)"
    result = subprocess.run([sys.executable, "-c", code, str(EXAMPLE)], cwd=tmp_path, capture_output=True,
                            encoding="utf-8", env={**os.environ, "PYTHONIOENCODING": "utf-8"}, check=False,
                            stdin=subprocess.DEVNULL)
    assert result.returncode == 0, result.stderr
    assert result.stdout.splitlines()[-1] == "False 0"


def test_check_mosfet2d_summary(tmp_path):
    result = sim(["check", str(EXAMPLE_2D)], tmp_path)
    assert result.returncode == 0, result.stderr
    for word in ("mosfet-2d", "2D", "L = 2 um", "t_ox = 10 nm", "W = 1 cm", "노드 181개", "282점", "si_ox", "고정 drain 0.05 V"):
        assert word in result.stdout, (word, result.stdout)
    assert not (tmp_path / "runs").exists()


def test_check_mosfet2d_summary_counts_silicon_end_node_within_d5_tolerance(tmp_path):
    """Si y 상한이 끝 노드보다 1e-14 cm 안쪽이어도 D-5가 같은 노드로 보므로 요약의 y 최대 이웃비는 끝 간격 쌍을 센다."""
    text = EXAMPLE_2D.read_text(encoding="utf-8")
    old_lines = "    - {at: 0.2 um, spacing: 10 nm}\n    - {at: 1 um,   spacing: 50 nm}\n"
    new_lines = (
        "    - {at: 0.11 um, spacing: 10 nm}\n    - {at: 0.12 um, spacing: 50 nm}\n    - {at: 0.17 um, spacing: 50 nm}\n"
    )
    assert old_lines in text and text.count("y: [0 um, 1 um]") == 2 and text.count("y: 1 um}") == 1
    text = text.replace(old_lines, new_lines).replace("y: [0 um, 1 um]", "y: [0 um, 0.1699999999 um]")
    path = tmp_path / "edge.yaml"
    path.write_text(text.replace("y: 1 um}", "y: 0.1699999999 um}"), encoding="utf-8")
    result = sim(["check", str(path)], tmp_path)
    assert result.returncode == 0, result.stderr
    (line,) = [row for row in result.stdout.splitlines() if row.startswith("메쉬 y:")]
    assert line.endswith("최대 이웃비 5"), line


def test_check_mosfet2d_summary_snaps_silicon_bounds_with_region_extent_tolerance(tmp_path):
    """마지막 x 메쉬 선이 1e-9 um 안쪽이고 Si y 하한이 3e-13 cm여도 D-5(영역 범위 기준)가 통과시키므로 요약도 종료 0이다."""
    text = EXAMPLE_2D.read_text(encoding="utf-8")
    assert text.count("at: 3 um,") == 1 and text.count("y: [0 um, 1 um]") == 2
    text = text.replace("at: 3 um,", "at: 2.9999999985 um,").replace("y: [0 um, 1 um]", "y: [2.999999999e-13 cm, 1 um]")
    path = tmp_path / "bounds.yaml"
    path.write_text(text, encoding="utf-8")
    result = sim(["check", str(path)], tmp_path)
    assert result.returncode == 0, result.stderr


def test_check_mosfet2d_does_not_import_devsim(tmp_path):
    code = "import sys; from opentcad import cli; code = cli.main(['check', sys.argv[1]]); print('devsim' in sys.modules, code)"
    result = subprocess.run([sys.executable, "-c", code, str(EXAMPLE_2D)], cwd=tmp_path, capture_output=True,
                            encoding="utf-8", env={**os.environ, "PYTHONIOENCODING": "utf-8"}, check=False,
                            stdin=subprocess.DEVNULL)
    assert result.returncode == 0, result.stderr
    assert result.stdout.splitlines()[-1] == "False 0"


def test_check_1d_large_finite_sweep_still_passes(tmp_path):
    """기준 커밋가 100002점으로 요약하던 유한 1D 입력(상한은 오버플로 보호용이다)."""
    path = write_variant(tmp_path, "to: 0.8 V, step: 0.05 V", "to: 1.00001 V, step: 0.01 mV")
    result = sim(["check", str(path)], tmp_path)
    assert result.returncode == 0, result.stderr
    assert "100002점" in result.stdout


@pytest.mark.parametrize(
    ("to", "step", "summary"),
    [("2e-13 V", "1e-13 V", "0 V -> 2e-13 V, step 1e-13 V, 3점"), ("1.0000001 V", "0.0000001 V", "0 V -> 1 V, step 1e-07 V, 10000002점")],
    ids=["극소-step", "점-1천만"],
)
def test_check_1d_single_sweep_extremes_match_base_behavior(tmp_path, capsys, to, step, summary):
    """1D 단일 to·step는 기준(9b3566e)처럼 정수 등분만 본다: 극소 step·점 수 상한을 거부하지 않는다(실행하지 않는 check라 격자를 만들지 않는다)."""
    path = write_variant(tmp_path, "to: 0.8 V, step: 0.05 V", f"to: {to}, step: {step}")
    assert cli.main(["check", str(path)]) == 0
    out = capsys.readouterr()
    assert out.err == "" and f"forward: 전극 anode, {summary}" in out.out


def test_check_1d_ten_million_points_summary_allocates_no_grid(tmp_path, capsys):
    """점 수 1천만 요약은 점 수만 세고 목록을 만들지 않는다(tracemalloc 최대 20 MB 아래)."""
    import tracemalloc

    path = write_variant(tmp_path, "to: 0.8 V, step: 0.05 V", "to: 1.0000001 V, step: 0.0000001 V")
    tracemalloc.start()
    try:
        code = cli.main(["check", str(path)])
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert code == 0
    assert "10000002점" in capsys.readouterr().out
    assert peak < 20 * 2**20, peak


# 1D에서 거부하는 2D 문법(고정 바이어스·구간 스윙·oxide 전극): 실행 전에 종료 1로 막는다.
@pytest.mark.parametrize(
    ("old", "new", "line"),
    [
        ("sweep: {contact: anode, from: 0 V, to: 0.8 V, step: 0.05 V}",
         "bias: {cathode: 0.05 V}\n    sweep: {contact: anode, from: 0 V, to: 0.8 V, step: 0.05 V}",
         "solve.0.bias: 1D에서는 bias"),
        ("sweep: {contact: anode, from: 0 V, to: 0.8 V, step: 0.05 V}",
         "sweep: {contact: anode, from: 0 V, segments: [{to: 0.4 V, step: 0.05 V}, {to: 0.8 V, step: 0.1 V}]}",
         "solve.0.sweep.segments: 1D에서는 segments"),
        ("{name: anode,   type: ohmic, x: 0 um}", "{name: anode,   type: oxide, x: 0 um}",
         "contacts.0.type: 1D 전극은 ohmic"),
    ],
    ids=["bias", "segments", "oxide-전극"],
)
def test_check_rejects_2d_syntax_in_1d(tmp_path, old, new, line):
    result = sim(["check", str(write_variant(tmp_path, old, new))], tmp_path)
    assert result.returncode == 1, result.stdout
    assert any(line in row for row in result.stderr.splitlines()), result.stderr
    assert result.stdout == ""


# (b) 잘못된 구조 -------------------------------------------------------------------------


def test_check_rejects_invalid_structure(tmp_path):
    path = write_variant(tmp_path, "x: [0 um, 1 um]}", "x: [0, 1 um]}")  # 영역 구간에 단위 없는 길이
    text = path.read_text(encoding="utf-8").replace("sweep: {contact: anode, from: 0 V, to: 0.8 V",
                                                    "sweep: {contact: gate, from: 0 V, to: 0.8 V")
    path.write_text(text, encoding="utf-8")
    result = sim(["check", str(path)], tmp_path)
    assert result.returncode == 1
    lines = result.stderr.splitlines()
    assert len(lines) == 2, result.stderr
    assert all(line.startswith(f"{path}: ") for line in lines)
    assert any("regions.0.x" in line and "단위" in line for line in lines)
    assert any("solve.0.sweep.contact" in line and "gate" in line for line in lines)
    assert result.stdout == ""


def test_run_rejects_invalid_structure_before_solving(tmp_path):
    path = write_variant(tmp_path, "contact: anode, from: 0 V, to: 0.8 V", "contact: gate, from: 0 V, to: 0.8 V")
    result = sim(["run", str(path)], tmp_path)
    assert result.returncode == 1
    assert "solve.0.sweep.contact" in result.stderr
    assert not (tmp_path / "runs").exists()


# (c) 없는 파일, (d) 인자 없음 --------------------------------------------------------------


def test_check_missing_file(tmp_path):
    result = sim(["check", str(tmp_path / "none.yaml")], tmp_path)
    assert result.returncode == 1
    assert "파일을 찾을 수 없다" in result.stderr


def test_no_arguments_is_usage_error(tmp_path):
    assert sim([], tmp_path).returncode == 2


# (e) 스윕 실패 -> 3, 리포트는 만든다 ---------------------------------------------------------


def test_run_sweep_failure_exits_3_and_still_reports(tmp_path):
    path = write_variant(tmp_path, "solve:\n", "solver: {max_iterations: 1, min_step: 0.05 V}\n\nsolve:\n")
    result = sim(["run", str(path), "--threads", "1"], tmp_path)  # 기본 --out은 현재 작업 폴더의 runs
    assert result.returncode == 3, result.stderr
    run_dir = tmp_path / "runs" / "pn-diode-1d"
    meta = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    assert meta["status"] == "failed"
    assert (run_dir / "verify.json").is_file()
    assert (run_dir / "report.html").is_file()
    assert "스윕 forward: failed" in result.stdout
    assert "리포트:" in result.stdout


# (f) run.json 없는 출력 폴더는 건드리지 않는다 -------------------------------------------------


def test_run_refuses_directory_without_run_json(tmp_path):
    target = tmp_path / "runs" / "pn-diode-1d"
    target.mkdir(parents=True)
    (target / "keep.txt").write_text("내 파일", encoding="utf-8")
    result = sim(["run", str(EXAMPLE)], tmp_path)
    assert result.returncode == 1
    assert "덮어쓰지 않는다" in result.stderr
    assert [p.name for p in target.iterdir()] == ["keep.txt"]
    assert (target / "keep.txt").read_text(encoding="utf-8") == "내 파일"


# (j) 참조 솔버가 풀 수 없는 모델 조합 -> ref 없이 해당 없음 카드, 종료 0 ----------------------------------

KLAASSEN_BACKGROUND = (  # Klaassen은 donor·acceptor가 영역 전체에 있어야 한다: 반대 종 배경 1e5 cm^-3
    "  - {region: si, species: donor,    profile: uniform, conc: 1e5, x: [0 um, 0.5 um]}\n"
    "  - {region: si, species: acceptor, profile: uniform, conc: 1e5, x: [0.5 um, 1 um]}\n"
)


def write_no_srh(tmp_path: Path) -> Path:
    return write_variant(tmp_path, "[poisson, continuity, srh, mobility.constant]", "[poisson, continuity, mobility.constant]")


def write_klaassen(tmp_path: Path) -> Path:
    path = write_variant(tmp_path, "mobility.constant", "mobility.klaassen")
    text = path.read_text(encoding="utf-8")
    anchor = "conc: 1e17, x: [0.5 um, 1 um]}\n"  # 마지막 도핑 줄
    assert text.count(anchor) == 1
    path.write_text(text.replace(anchor, anchor + KLAASSEN_BACKGROUND), encoding="utf-8")
    return path


@pytest.mark.parametrize(
    "write",
    [pytest.param(write_no_srh, id="srh-off", marks=pytest.mark.slow), pytest.param(write_klaassen, id="klaassen", marks=pytest.mark.slow)],
)
def test_run_unsolvable_models_skips_reference_and_marks_six_cards_not_applicable(tmp_path, write):
    path = write(tmp_path)
    result = sim(["run", str(path)], tmp_path)
    assert result.returncode == 0, result.stderr
    run_dir = tmp_path / "runs" / "pn-diode-1d"
    doc = json.loads((run_dir / "verify.json").read_text(encoding="utf-8"))
    passed = {c["id"]: c["passed"] for c in doc["cards"]}
    assert [k for k, v in passed.items() if v is None] == ["S1-1", "S1-3", "S1-4", "S1-6", "S1-7", "S1-8"]
    assert [k for k, v in passed.items() if v is True] == ["S1-2", "S1-5"]
    assert json.loads((run_dir / "run.json").read_text(encoding="utf-8"))["children"] == []
    assert not (run_dir / "ref").exists() and (run_dir / "report.html").is_file()
    card_lines = [line for line in result.stdout.splitlines() if line.startswith("S1-")]
    assert sum("해당 없음" in line for line in card_lines) == 6 and sum("통과" in line for line in card_lines) == 2


# (g) 종료 코드 표 --------------------------------------------------------------------------


def card(spec: bool | None | tuple[bool, str]) -> Card:
    """spec이 (passed, severity) 쌍이면 그 등급, 아니면 error 등급 카드."""
    passed, severity = spec if isinstance(spec, tuple) else (spec, "error")
    return Card("S1-x", "시험 카드", passed, None if passed is None else 0.0, 1.0, "상대", severity=severity)


@pytest.mark.parametrize(
    ("status", "passed", "expected"),
    [
        ("ok", [True, True], 0),
        ("ok", [True, None], 0),  # 해당 없음(null)은 실패가 아니다
        ("ok", [True, False, None], 4),
        ("failed", [True, True], 3),
        ("failed", [False, True], 3),  # 3이 4보다 앞선다
        ("ok", [True, (False, "warning")], 0),  # 경고 카드는 실패해도 종료 코드에 넣지 않는다(D-18)
        ("ok", [(False, "warning"), False], 4),  # 오류 등급 실패는 경고와 섞여도 4
        ("failed", [(False, "warning")], 3),  # 스윕 실패(3)는 그대로
    ],
)
def test_exit_code_table(status, passed, expected):
    assert pipeline.exit_code(status, [card(p) for p in passed], mesh_half_failed=False) == expected


@pytest.mark.parametrize(
    ("status", "passed", "expected"),
    [
        ("ok", [True, True], 4),  # 기준 ok + 반분 실패는 카드와 상관없이 4(E-14)
        ("ok", [None], 4),  # 카드가 해당 없음이어도 반분 실패가 숨지 않는다
        ("failed", [True, True], 3),  # 기준 실패가 앞선다
    ],
)
def test_exit_code_table_with_mesh_half_failed(status, passed, expected):
    assert pipeline.exit_code(status, [card(p) for p in passed], mesh_half_failed=True) == expected


def test_card_line_shows_failed_warning_card_as_warning():
    warned = cli._card_line(card((False, "warning")))
    assert "경고" in warned and "실패" not in warned
    failed = cli._card_line(card(False))
    assert "실패" in failed and "경고" not in failed
    assert "통과" in cli._card_line(card((True, "warning")))


# (h) cp949 환경 --------------------------------------------------------------------------


def test_check_under_non_utf8_environment(tmp_path):
    env = {k: v for k, v in os.environ.items() if k != "PYTHONIOENCODING"}
    env["PYTHONUTF8"] = "0"
    result = sim(["check", str(EXAMPLE)], tmp_path, env=env)
    assert result.returncode == 0, result.stderr
    assert "구조 검사 통과" in result.stdout


# (i) 엔진 오류 -> 5 -----------------------------------------------------------------------


def test_run_foreign_out_dir_exits_1(tmp_path, capsys):
    # 출력 폴더 거부(OutputDirExistsError)는 입력 오류 1이다.
    out_dir = tmp_path / "out" / "pn-diode-1d"
    out_dir.mkdir(parents=True)
    (out_dir / "keep.txt").write_text("x", encoding="utf-8")
    assert cli.main(["run", str(EXAMPLE), "--out", str(tmp_path / "out")]) == 1
    assert "덮어쓰지 않는다" in capsys.readouterr().err
    assert (out_dir / "keep.txt").exists()


def test_run_file_exists_error_inside_run_one_exits_5(tmp_path, monkeypatch, capsys):
    # run_one 안의 다른 FileExistsError는 출력 폴더 거부가 아니라 내부 오류 5다.
    def broken(*args, **kwargs):
        raise FileExistsError("other")

    monkeypatch.setattr(pipeline, "run_one", broken)
    assert cli.main(["run", str(EXAMPLE), "--out", str(tmp_path)]) == 5
    assert "내부 오류: FileExistsError" in capsys.readouterr().err


def test_run_engine_error_exits_5(tmp_path, monkeypatch, capsys):
    def broken():
        raise EngineError("devsim이 없다")

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("opentcad.run.runner.load_devsim", broken)
    assert cli.main(["run", str(EXAMPLE)]) == 5
    err = capsys.readouterr().err
    assert "EngineError" in err and "Traceback" in err
    assert not (tmp_path / "runs" / "pn-diode-1d" / "report.html").exists()


# (k) --mesh-check와 MOSFET 검증 사슬(D-19, D-23, D-25) --------------------------------------------


def _smoke_copy(stage3_smoke_run: Path, dst: Path) -> Path:
    return shutil.copytree(stage3_smoke_run, dst)


def _edit_run_json(run_dir: Path, edit) -> None:
    path = run_dir / "run.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    edit(doc)
    path.write_text(json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def test_run_mesh_check_on_diode_is_usage_error(tmp_path):
    result = sim(["run", str(EXAMPLE), "--mesh-check", "--out", str(tmp_path / "out")], tmp_path)
    assert result.returncode == 2, result.stderr
    assert "sim run: --mesh-check는 dimension 2 MOSFET에만 쓴다" in result.stderr
    assert not (tmp_path / "out").exists()


def test_run_mesh_check_runs_bisected_child_and_judges_s3_5(tmp_path):
    """tiny 구조: 반분 하위 프로세스가 같은 구조를 이분 메쉬로 풀어 children에 오르고, S3-5는 까닭을 달고 판정한다."""
    code = cli.main(["run", str(TINY), "--out", str(tmp_path), "--mesh-check", "--threads", "1"])
    run_dir = tmp_path / "mosfet-2d-tiny"
    assert code == 4  # tiny는 V_th 교차가 없어 추출이 오류이므로 S3-5가 판정 못 함(passed False)
    primary, half = load_run(run_dir), load_run(run_dir / "mesh-half")
    assert half.meta["role"] == "mesh-half" and half.meta["status"] == "ok"
    assert {"label": "mesh-half", "path": "mesh-half", "role": "mesh-half"} in primary.meta["children"]
    coords = primary.mesh.regions["si"].coords
    nx, ny = (np.unique(coords[:, axis]).size for axis in (0, 1))
    assert (nx, ny) == (33, 14)
    assert half.mesh.regions["si"].coords.shape[0] == (2 * nx - 1) * (2 * ny - 1)  # 이분 예측
    assert (run_dir / "mesh-half" / "extract.json").is_file() and (run_dir / "extract.json").is_file()
    s3_5 = {c["id"]: c for c in json.loads((run_dir / "verify.json").read_text(encoding="utf-8"))["cards"]}["S3-5"]
    assert s3_5["passed"] is not None and s3_5["details"]["reason"]  # 해당 없음이 아니고 까닭이 있다
    assert (run_dir / "report.html").is_file()
    assert not (run_dir / "mesh-half.error.txt").exists()
    assert multiprocessing.active_children() == []


def test_run_non_uniform_substrate_tiny_writes_verify_json_with_p2_reasons(tmp_path):
    """acceptor 상자가 source n+ 아래를 덮지 않는 유효한 입력: 종료 0, 전제 P2 위반은 해당 없음의 까닭이고 자기 조건 카드는 계속 판정한다."""
    text = TINY.read_text(encoding="utf-8")
    old = "species: acceptor, profile: uniform, conc: 1e17, x: [0 um, 3 um]"
    assert old in text
    variant = tmp_path / "non_uniform.yaml"
    variant.write_text(text.replace(old, old.replace("[0 um, 3 um]", "[0.5 um, 3 um]"), 1), encoding="utf-8")
    assert cli.main(["check", str(variant)]) == 0
    assert cli.main(["run", str(variant), "--out", str(tmp_path / "out"), "--threads", "1"]) == 0
    doc = json.loads((tmp_path / "out" / "mosfet-2d-tiny" / "verify.json").read_text(encoding="utf-8"))
    cards = {c["id"]: c for c in doc["cards"]}
    for card_id in ("S3-1", "S3-2", "S3-6", "S3-7"):
        assert cards[card_id]["passed"] is None and "균일 기판이 아니다" in cards[card_id]["details"]["reason"], card_id
    assert cards["S3-3"]["passed"] is True


def test_verify_and_report_runs_mosfet_chain_on_smoke_copy(tmp_path, stage3_smoke_run):
    run_dir = _smoke_copy(stage3_smoke_run, tmp_path / "run")
    meta, cards, report = pipeline.verify_and_report(run_dir)
    assert [c.id for c in cards] == [f"S3-{i}" for i in range(1, 8)]
    assert meta["device"]["kind"] == "mosfet" and meta["children"] == []
    assert (run_dir / "extract.json").is_file() and (run_dir / "verify.json").is_file()
    assert report == run_dir / "report.html" and report.is_file()
    assert not (run_dir / "ref").exists()  # MOSFET은 참조 솔버를 부르지 않는다(D-19)
    lines = [cli._card_line(c) for c in cards]
    assert sum(line.startswith("S3-") for line in lines) == 7


def test_collect_mesh_half_registers_child_on_clean_exit(tmp_path, stage3_smoke_run):
    run_dir = _smoke_copy(stage3_smoke_run, tmp_path / "run")
    _smoke_copy(stage3_smoke_run, run_dir / "mesh-half")
    assert pipeline.collect_mesh_half(run_dir, 0) is None
    children = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))["children"]
    assert children == [{"label": "mesh-half", "path": "mesh-half", "role": "mesh-half"}]


def test_collect_mesh_half_with_error_file_does_not_register(tmp_path, stage3_smoke_run, capsys):
    run_dir = _smoke_copy(stage3_smoke_run, tmp_path / "run")
    (run_dir / "mesh-half.error.txt").write_text("RuntimeError: 수렴하지 않았다\n", encoding="utf-8")
    assert pipeline.collect_mesh_half(run_dir, 1) == "RuntimeError: 수렴하지 않았다"
    assert json.loads((run_dir / "run.json").read_text(encoding="utf-8"))["children"] == []
    assert "수렴하지 않았다" in capsys.readouterr().err


def test_collect_mesh_half_killed_child_without_file_records_exit_code(tmp_path, stage3_smoke_run):
    run_dir = _smoke_copy(stage3_smoke_run, tmp_path / "run")
    assert pipeline.collect_mesh_half(run_dir, -9) == "exit code -9"
    assert (run_dir / "mesh-half.error.txt").read_text(encoding="utf-8").strip() == "exit code -9"
    assert json.loads((run_dir / "run.json").read_text(encoding="utf-8"))["children"] == []


def test_mesh_half_child_records_swept_failure_that_returns_normally(tmp_path, stage3_smoke_run, monkeypatch):
    """스윕 미수렴은 예외 없이 run.json status failed로 닫힌다: 오류 파일에 까닭을 쓰고, S3-5는 판정 못 함으로 실패한다."""
    run_dir = _smoke_copy(stage3_smoke_run, tmp_path / "run")
    seen = {}

    def failed_run(structure, out, *, source_text, mesh, role, **kwargs):
        seen.update(mesh=mesh, role=role, out=out)
        shutil.copytree(stage3_smoke_run, out)

        def edit(doc):
            doc["status"] = "failed"
            doc["sweeps"][0].update(status="failed", failure={"reason": "수렴 실패: dt 바닥"})

        _edit_run_json(out, edit)
        return out

    monkeypatch.setattr(pipeline, "run_structure", failed_run)
    with pytest.raises(SystemExit) as exc:
        pipeline.child_main(
            TINY.read_text(encoding="utf-8"), run_dir / "mesh-half", mesh="bisect", role="mesh-half", threads=1, jobs=2,
            error_file=run_dir / "mesh-half.error.txt",
        )
    assert exc.value.code == 1
    assert seen == {"mesh": "bisect", "role": "mesh-half", "out": run_dir / "mesh-half"}
    error = (run_dir / "mesh-half.error.txt").read_text(encoding="utf-8").strip()
    assert error == "run status failed: idvg: 수렴 실패: dt 바닥"
    assert pipeline.collect_mesh_half(run_dir, 1) == error
    assert json.loads((run_dir / "run.json").read_text(encoding="utf-8"))["children"] == []
    _, cards, _ = pipeline.verify_and_report(run_dir)
    s3_5 = next(c for c in cards if c.id == "S3-5")
    assert s3_5.passed is False and "수렴 실패: dt 바닥" in s3_5.details["reason"]


def test_mesh_half_child_exception_writes_one_line_error_file(tmp_path, monkeypatch):
    def broken(structure, out, **kwargs):
        raise RuntimeError("수렴하지 않았다\n두 번째 줄")

    monkeypatch.setattr(pipeline, "run_structure", broken)
    with pytest.raises(SystemExit) as exc:
        pipeline.child_main(
            TINY.read_text(encoding="utf-8"), tmp_path / "mesh-half", mesh="bisect", role="mesh-half", threads=1, jobs=2,
            error_file=tmp_path / "mesh-half.error.txt",
        )
    assert exc.value.code == 1
    assert (tmp_path / "mesh-half.error.txt").read_text(encoding="utf-8") == "RuntimeError: 수렴하지 않았다 두 번째 줄\n"


def test_primary_failure_terminates_mesh_half_child_and_exits_5(tmp_path, monkeypatch):
    """기준 실행이 예외로 끝나면 100분을 기다리지 않고 하위 프로세스를 끊고 종료 5(1분 안)."""

    def broken(structure, out, **kwargs):
        raise RuntimeError("기준 실행 폭발")

    monkeypatch.setattr(pipeline, "run_structure", broken)
    start = time.monotonic()
    assert cli.main(["run", str(TINY), "--out", str(tmp_path), "--mesh-check"]) == 5
    assert time.monotonic() - start < 60
    assert multiprocessing.active_children() == []
    error = tmp_path / "mosfet-2d-tiny" / "mesh-half.error.txt"
    assert error.read_text(encoding="utf-8").strip() == "기준 실행 실패로 중단"


# (l) --threads와 병렬 기록(E-1·E-9), 단채널 반분 실패(E-14) --------------------------------------------


def test_run_threads_out_of_range_is_usage_error(tmp_path):
    for value in ("0", "65", "x"):
        result = sim(["run", str(EXAMPLE), "--threads", value, "--out", str(tmp_path / "out")], tmp_path)
        assert result.returncode == 2, (value, result.stderr)
        assert "--threads는 1–64 정수다" in result.stderr
    assert not (tmp_path / "out").exists()


def test_run_threads_is_recorded_in_run_json_parallel(tmp_path):
    assert cli.main(["run", str(TINY), "--out", str(tmp_path), "--threads", "2"]) == 4  # tiny는 V_th 교차가 없어 S3-1·2가 판정 못 함
    parallel = load_run(tmp_path / "mosfet-2d-tiny").meta["parallel"]
    assert parallel["threads"] == 2 and parallel["jobs"] == 1
    assert parallel["mkl_num_threads"] in (1, None)  # MKL이 없는 플랫폼이면 None


def test_run_mesh_check_runs_both_processes_with_jobs_2(tmp_path):
    cli.main(["run", str(TINY), "--out", str(tmp_path), "--mesh-check", "--threads", "1"])
    run_dir = tmp_path / "mosfet-2d-tiny"
    for path in (run_dir, run_dir / "mesh-half"):
        parallel = load_run(path).meta["parallel"]
        assert parallel["threads"] == 1 and parallel["jobs"] == 2, path


class _FinishedChild:
    """``pipeline._start_child`` 대역이 돌려주는, 이미 끝난 하위 프로세스."""

    def __init__(self, exitcode: int) -> None:
        self.exitcode = exitcode

    def is_alive(self) -> bool:
        return False

    def join(self) -> None:
        pass

    def terminate(self) -> None:
        pass


def _short_channel_text() -> str:
    """tiny를 L = 0.5 um로 줄인 원문: n+ 상자 [0, 0.5)·[1, 1.5], 게이트 [0.4, 1.1], drain 전극 [1.1, 1.5], Si·body [0, 1.5]."""
    text = TINY.read_text(encoding="utf-8")
    edits = [
        ("    - {at: 1.5 um, spacing: 250 nm}\n    - {at: 2.5 um, spacing: 50 nm}\n    - {at: 2.6 um, spacing: 50 nm}\n    - {at: 3 um,   spacing: 100 nm}\n",
         "    - {at: 1 um,   spacing: 50 nm}\n    - {at: 1.1 um, spacing: 50 nm}\n    - {at: 1.5 um, spacing: 100 nm}\n"),
        ("name: mosfet-2d-tiny", "name: mosfet-2d-short"),
        ("x: [0 um, 3 um],     y: [0 um, 1 um]}\n  - {name: ox, material: SiO2, x: [0.4 um, 2.6 um]",
         "x: [0 um, 1.5 um],   y: [0 um, 1 um]}\n  - {name: ox, material: SiO2, x: [0.4 um, 1.1 um]"),
        ("conc: 1e17, x: [0 um, 3 um],", "conc: 1e17, x: [0 um, 1.5 um],"),
        ("conc: 1e20, x: [2.5 um, 3 um]", "conc: 1e20, x: [1 um, 1.5 um]"),
        ("type: oxide, x: [0.4 um, 2.6 um]", "type: oxide, x: [0.4 um, 1.1 um]"),
        ("x: [2.6 um, 3 um],   y: 0 um", "x: [1.1 um, 1.5 um], y: 0 um"),
        ("name: body,   type: ohmic, x: [0 um, 3 um],", "name: body,   type: ohmic, x: [0 um, 1.5 um],"),
    ]
    for old, new in edits:
        assert text.count(old) == 1, old
        text = text.replace(old, new)
    return text


def _fail_half(monkeypatch, started: dict) -> None:
    """``pipeline._start_child`` 대역: 반분만 실패시킨다(오류 파일을 쓰고 exit code 1로 끝난 하위 프로세스)."""

    def failing_half(source_text, out_dir, *, threads, jobs):
        started.update(threads=threads, jobs=jobs, half_dir=(out_dir / "mesh-half").is_dir())
        (out_dir / "mesh-half.error.txt").write_text("RuntimeError: 반분 수렴 실패\n", encoding="utf-8")
        return _FinishedChild(1)

    monkeypatch.setattr(pipeline, "_start_child", failing_half)


def _write_short_channel(tmp_path: Path) -> Path:
    structure = tmp_path / "short.yaml"
    structure.write_text(_short_channel_text(), encoding="utf-8")
    assert cli.main(["check", str(structure)]) == 0
    return structure


def test_run_mesh_check_short_channel_half_failure_exits_4_with_reason(tmp_path, monkeypatch, capsys):
    """단채널(L < 0.64 um)이어도 반분이 실패하면 종료 4이고 까닭이 stderr에 나온다(E-14). 반분 폴더는 시작 전에 만들어져 있다."""
    structure = _write_short_channel(tmp_path)
    capsys.readouterr()
    started: dict = {}
    _fail_half(monkeypatch, started)
    assert cli.main(["run", str(structure), "--out", str(tmp_path / "out"), "--mesh-check", "--threads", "1"]) == 4
    assert "mesh-half 실행 실패: RuntimeError: 반분 수렴 실패" in capsys.readouterr().err
    assert started == {"threads": 1, "jobs": 2, "half_dir": True}
    run_dir = tmp_path / "out" / "mosfet-2d-short"
    assert load_run(run_dir).meta["children"] == [] and (run_dir / "report.html").is_file()
    # 종료 4는 pipeline.exit_code(mesh_half_failed)가 내고, S3-5 카드는 단채널이라 반분 실패와 무관하게 해당 없음(P1)이다.
    cards = {c["id"]: c for c in json.loads((run_dir / "verify.json").read_text(encoding="utf-8"))["cards"]}
    assert cards["S3-5"]["passed"] is None and cards["S3-5"]["value"] is None
    assert "해당 없음(단채널: 메쉬 수렴은 S4-3이 판정)" in cards["S3-5"]["details"]["reason"]
    assert "판정 못 함" not in cards["S3-5"]["details"]["reason"]


def test_run_mesh_check_half_failure_exits_4_even_when_every_card_passes(tmp_path, monkeypatch):
    """카드가 모두 통과·해당 없음이어도 반분 실패가 종료 코드 4를 낸다(카드가 아니라 반분 실패 자체가 근거다)."""
    structure = _write_short_channel(tmp_path)
    _fail_half(monkeypatch, {})
    real = pipeline.verify_and_report

    def all_cards_pass(out_dir):
        meta, _, report = real(out_dir)
        return meta, [card(True), card(None)], report

    monkeypatch.setattr(pipeline, "verify_and_report", all_cards_pass)
    assert cli.main(["run", str(structure), "--out", str(tmp_path / "out"), "--mesh-check", "--threads", "1"]) == 4

# H-10: 3D gate 스윕 점 수는 runner 규칙(`leading_points`)으로 센다: 고정 바이어스가 있거나 from ≠ 0이면 격자 앞에 점이 하나 더 온다.
TINY_BOX_GAA = STAGE6 / "tiny-box-gaa.yaml"


def _check_idvg_points(tmp_path, capsys, start: float, bias: str | None) -> int:
    """tiny-box-gaa의 idvg를 from=`start`·bias 문자열로 바꾼 사본의 `sim check` 요약 점 수."""
    text = TINY_BOX_GAA.read_text(encoding="utf-8")
    old = "    bias: {drain: 0.05 V}\n    sweep: {contact: gate, from: 0 V, to: 0.4 V, step: 0.2 V}"
    assert old in text
    new = ("" if bias is None else f"    bias: {{{bias}}}\n") + f"    sweep: {{contact: gate, from: {start:g} V, to: 0.4 V, step: 0.2 V}}"
    path = tmp_path / "tiny-box-gaa-variant.yaml"
    path.write_text(text.replace(old, new), encoding="utf-8")
    assert cli.main(["check", str(path)]) == 0
    (line,) = [row for row in capsys.readouterr().out.splitlines() if row.startswith("  idvg:")]
    return int(re.search(r"(\d+)점$", line).group(1))


@pytest.mark.parametrize(
    ("start", "bias", "leading"),
    [(0.0, None, 0), (-0.2, None, 1), (-0.2, "drain: 0.05 V", 1), (0.0, "drain: 0.05 V", 1)],
    ids=["from0-바이어스없음", "from-0.2-바이어스없음", "from-0.2-drain", "from0-drain"],
)
def test_check_3d_gate_sweep_points_follow_runner_leading_points(tmp_path, capsys, start, bias, leading):
    to, step = 0.4, 0.2
    grid_points = round(abs(to - start) / step) + 1
    assert _check_idvg_points(tmp_path, capsys, start, bias) == grid_points + leading

