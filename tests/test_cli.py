"""``sim check``·``sim run`` 명령과 종료 코드.

명령은 subprocess(``python -m opentcad.cli``)로 돌려 실제 종료 코드와 출력 인코딩을 본다. 결과를 쓰는 시험은
모두 ``tmp_path``를 현재 작업 폴더로 해서 저장소의 ``runs/``를 건드리지 않는다.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from opentcad import cli
from opentcad.engine import EngineError
from opentcad.verify import Card

EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "diode1d.yaml"
EXAMPLE_2D = Path(__file__).resolve().parent.parent / "examples" / "mosfet2d.yaml"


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
    result = sim(["run", str(path)], tmp_path)  # 기본 --out은 현재 작업 폴더의 runs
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


@pytest.mark.parametrize("write", [write_no_srh, write_klaassen], ids=["srh-off", "klaassen"])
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


def card(passed: bool | None) -> Card:
    return Card("S1-x", "시험 카드", passed, None if passed is None else 0.0, 1.0, "상대")


@pytest.mark.parametrize(
    ("status", "passed", "expected"),
    [
        ("ok", [True, True], 0),
        ("ok", [True, None], 0),  # 해당 없음(null)은 실패가 아니다
        ("ok", [True, False, None], 4),
        ("failed", [True, True], 3),
        ("failed", [False, True], 3),  # 3이 4보다 앞선다
    ],
)
def test_exit_code_table(status, passed, expected):
    assert cli.exit_code(status, [card(p) for p in passed]) == expected


# (h) cp949 환경 --------------------------------------------------------------------------


def test_check_under_non_utf8_environment(tmp_path):
    env = {k: v for k, v in os.environ.items() if k != "PYTHONIOENCODING"}
    env["PYTHONUTF8"] = "0"
    result = sim(["check", str(EXAMPLE)], tmp_path, env=env)
    assert result.returncode == 0, result.stderr
    assert "구조 검사 통과" in result.stdout


# (i) 엔진 오류 -> 5 -----------------------------------------------------------------------


def test_run_engine_error_exits_5(tmp_path, monkeypatch, capsys):
    def broken():
        raise EngineError("devsim이 없다")

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("opentcad.run.runner.load_devsim", broken)
    assert cli.main(["run", str(EXAMPLE)]) == 5
    err = capsys.readouterr().err
    assert "EngineError" in err and "Traceback" in err
    assert not (tmp_path / "runs" / "pn-diode-1d" / "report.html").exists()
