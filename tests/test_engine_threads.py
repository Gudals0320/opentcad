"""엔진 스레드 규칙(E-1), 실행 중 MKL 1 보장(E-2), run.json ``parallel``(E-3), 스레드 불변(E-4).

실제 실행은 examples/diode1d.yaml(extended 정밀도 37점)을 푼다. 스레드 1과 4의 결과 파일이 바이트로 같음을
보이고, 환경 변수 ``MKL_NUM_THREADS=4``인 하위 프로세스에서도 실행 중 MKL이 1임을 본다.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from opentcad.engine import configure_threads, default_threads
from opentcad.run import run_structure
from opentcad.structure import load_structure

EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "diode1d.yaml"

CHILD_SCRIPT = """
import sys
from pathlib import Path
from opentcad.run import run_structure
from opentcad.structure import load_structure

example = Path(sys.argv[1])
run_structure(load_structure(example), Path(sys.argv[2]), source_text=example.read_text(encoding="utf-8"), threads=1)
"""


def solve(out: Path, threads: int) -> Path:
    return run_structure(
        load_structure(EXAMPLE), out, source_text=EXAMPLE.read_text(encoding="utf-8"), threads=threads
    )


def result_files(root: Path) -> list[str]:
    """E-4의 바이트 비교 대상(iv.csv, 필드 npz, 메쉬, solver_log)의 상대 경로."""
    names = [p for p in root.rglob("*") if p.is_file()]
    keep = [p for p in names if p.name.endswith(".iv.csv") or p.suffix == ".npz" or p.name == "solver_log.csv"]
    return sorted(p.relative_to(root).as_posix() for p in keep)


def run_json(root: Path) -> dict:
    return json.loads((root / "run.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    base = tmp_path_factory.mktemp("threads")
    return solve(base / "t1", 1), solve(base / "t4", 4)


@pytest.mark.parametrize(
    ("jobs", "expected"), [(1, 6), (2, 6), (5, 2), (10, 1), (12, 1), (20, 1)]
)
def test_default_threads_table_24_logical_cores(monkeypatch, jobs, expected):
    monkeypatch.setattr(os, "cpu_count", lambda: 24)
    assert default_threads(jobs) == expected


def test_default_threads_without_cpu_count_is_one(monkeypatch):
    monkeypatch.setattr(os, "cpu_count", lambda: None)
    assert default_threads(1) == 1


def test_default_threads_four_logical_cores(monkeypatch):
    monkeypatch.setattr(os, "cpu_count", lambda: 4)
    assert default_threads(1) == 2


@pytest.mark.parametrize("threads", [0, 65, 2.5, True, "4"])
def test_configure_threads_rejects_out_of_range_before_touching_engine(threads):
    """ds를 쓰기 전에 거부한다: object()는 set_parameter가 없어 AttributeError였을 것이다."""
    with pytest.raises(ValueError, match="threads"):
        configure_threads(object(), threads)


def test_threads_do_not_change_result_bytes(runs):
    one, four = runs
    files = result_files(one)
    assert any(name.endswith(".iv.csv") for name in files) and any(name.endswith(".npz") for name in files)
    assert files == result_files(four)
    for name in [*files, "mesh.npz"]:
        assert (one / name).read_bytes() == (four / name).read_bytes(), name


def test_run_json_parallel_records_threads_and_mkl(runs):
    one, four = runs
    for out, threads in ((one, 1), (four, 4)):
        parallel = run_json(out)["parallel"]
        assert parallel["threads"] == threads
        assert parallel["jobs"] == 1
        # MKL이 없는 플랫폼이면 None이다. 이 환경(Windows, mkl 패키지)에서는 1이어야 한다.
        assert parallel["mkl_num_threads"] in (1, None), "실행 중 MKL 스레드는 1 또는(MKL 없음) None"
        if os.name == "nt":
            assert parallel["mkl_num_threads"] == 1


def test_mkl_is_one_inside_run_when_environment_asks_for_four(runs, tmp_path):
    one, _ = runs
    env = {**os.environ, "MKL_NUM_THREADS": "4"}
    out = tmp_path / "child"
    done = subprocess.run(
        [sys.executable, "-c", CHILD_SCRIPT, str(EXAMPLE), str(out)],
        env=env,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=120,
    )
    assert done.returncode == 0, done.stderr
    mkl = run_json(out)["parallel"]["mkl_num_threads"]
    assert mkl in (1, None), "환경 4가 실행 중에도 남았다"
    if os.name == "nt":
        assert mkl == 1
    for name in result_files(one):
        if name.endswith(".iv.csv"):
            assert (one / name).read_bytes() == (out / name).read_bytes(), name


@pytest.mark.skipif((os.cpu_count() or 1) < 6, reason="물리 코어(SMT면 논리의 절반)가 3개보다 적으면 DEVSIM·MKL이 스레드 수를 줄인다(GitHub 러너 4논리·2물리)")
def test_configure_threads_dimension_3_keys_and_share():
    """3D: threads_available = MKL = threads, mkl_cbwr 키가 붙는다. 2D는 키가 늘지 않는다(하위 프로세스: CBWR은 프로세스 전역)."""
    script = (
        "import json\n"
        "from opentcad.engine import configure_threads, load_devsim\n"
        "ds = load_devsim()\n"
        "out = configure_threads(ds, 3, dimension=3)\n"
        "out['threads_available'] = ds.get_parameter(name='threads_available')\n"
        "print('RESULT ' + json.dumps(out))\n"
    )
    done = subprocess.run(
        [sys.executable, "-c", script],
        env={**os.environ, "MKL_NUM_THREADS": "1"},
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=120,
    )
    assert done.returncode == 0, done.stderr
    out = json.loads(next(s for s in done.stdout.splitlines() if s.startswith("RESULT "))[len("RESULT "):])
    assert out["threads"] == out["threads_available"] == 3
    if os.name == "nt":
        assert out["mkl_num_threads"] == 3
        assert out["mkl_cbwr"] == "AUTO,STRICT"
    else:
        assert out["mkl_cbwr"] in ("AUTO,STRICT", None)


def test_configure_threads_dimension_2_keys_unchanged():
    script = (
        "from opentcad.engine import configure_threads, load_devsim\n"
        "print('KEYS', sorted(configure_threads(load_devsim(), 2, dimension=2)))\n"
    )
    done = subprocess.run(
        [sys.executable, "-c", script],
        env={**os.environ, "MKL_NUM_THREADS": "1"},
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=120,
    )
    assert done.returncode == 0, done.stderr
    assert "KEYS ['mkl_num_threads', 'threads']" in done.stdout


def test_shared_ds_fixture_sets_threads_to_one_after_reset(ds):
    """B-16: fixture가 reset한 뒤 첫 조립 전에 모델 평가 스레드가 1이다(리셋이 기본값으로 되돌리므로 실제 값을 읽는다)."""
    assert ds.get_parameter(name="threads_available") == 1


def test_stage2_run_example_records_threads_one(tmp_path):
    """B-16: tests/stage2/run_example.py가 조립 전에 정한 threads_available을 결과 JSON에 남긴다."""
    script = Path(__file__).resolve().parent / "stage2" / "run_example.py"
    stem = tmp_path / "side"
    done = subprocess.run(
        [sys.executable, str(script), "--example", "diode_1d", "--backend", "N", "--out", str(stem), "--stop-after", "po"],
        env={**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"},
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=120,
    )
    assert done.returncode == 0, done.stderr
    assert json.loads(stem.with_suffix(".json").read_text(encoding="utf-8"))["threads_available"] == 1
