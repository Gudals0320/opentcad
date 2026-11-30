"""3D 결과 바이트 불변(E-4): 스레드 수와 재실행에 대해 결과 파일의 바이트가 같다.

tests/data/stage5/tiny3d.yaml의 짧은 스윕 사본(tests/test_run_3d.py와 같은 사본, solve만 바꾼다)을
하위 프로세스로 푼다. 기본 묶음은 ``--threads 1``과 ``--threads 4`` 두 실행만 동시에 띄우고,
재실행(``--threads 1`` 두 번) 비교는 slow 시험 하나로 따로 둔다.
3D는 MKL CBWR(AUTO,STRICT)을 켜므로 MKL 스레드 수와 재실행이 비트를 바꾸지 않아야 한다.
종료 코드는 짧은 스윕에서 값을 구하지 못한 카드가 정한 값이다(test_run_3d._check_exit).
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from test_run_3d import TINY3D, _check_exit, _finish, _short_copy, _start_sim

BYTE_NAMES = ("mesh.npz", "mesh.msh", "solver_log.csv", "extract.json")


def _collect(process: subprocess.Popen) -> tuple[subprocess.CompletedProcess, Path]:
    result = _finish(process, timeout=60)
    assert " -> " in result.stdout, result.stdout + result.stderr
    return result, Path(result.stdout.split(" -> ")[1].splitlines()[0])


def result_files(root: Path) -> list[str]:
    """E-4 대상 파일의 상대 경로: *.iv.csv, fields/**/*.npz, mesh.npz, mesh.msh, solver_log.csv, extract.json."""
    keep = [
        p for p in root.rglob("*")
        if p.is_file() and (p.name.endswith(".iv.csv") or p.name in BYTE_NAMES
                            or (p.suffix == ".npz" and "fields" in p.relative_to(root).parts))
    ]
    return sorted(p.relative_to(root).as_posix() for p in keep)


def _run_concurrently(tmp_path_factory, thread_counts) -> list[tuple[int, subprocess.CompletedProcess, Path]]:
    path = _short_copy(TINY3D, tmp_path_factory.mktemp("invariance-input"))
    started = [
        (threads, _start_sim(path, tmp_path_factory.mktemp(f"run{i}-t{threads}"), threads))
        for i, threads in enumerate(thread_counts)
    ]
    out = []
    for threads, process in started:
        result, folder = _collect(process)
        out.append((threads, result, folder))
    return out


def _assert_bytes_equal(runs) -> None:
    files = result_files(runs[0][2])
    names = set(files)
    assert any(n.endswith(".iv.csv") for n in names) and any(n.startswith("fields/") for n in names)
    assert set(BYTE_NAMES) <= names, sorted(names)
    for _, _, folder in runs[1:]:
        assert result_files(folder) == files
    first = runs[0][2]
    for name in files:
        reference = (first / name).read_bytes()
        for threads, _, folder in runs[1:]:
            assert (folder / name).read_bytes() == reference, f"{name} (threads {threads})"


def _assert_run_json_parallel(runs) -> None:
    for threads, result, folder in runs:
        _check_exit(result, folder)
        parallel = json.loads((folder / "run.json").read_text(encoding="utf-8"))["parallel"]
        assert parallel["threads"] == threads
        assert parallel["mkl_num_threads"] == threads
        assert parallel["mkl_cbwr"] == "AUTO,STRICT"


@pytest.fixture(scope="module")
def runs(tmp_path_factory) -> list[tuple[int, subprocess.CompletedProcess, Path]]:
    return _run_concurrently(tmp_path_factory, (1, 4))


@pytest.fixture(scope="module")
def rerun_runs(tmp_path_factory) -> list[tuple[int, subprocess.CompletedProcess, Path]]:
    return _run_concurrently(tmp_path_factory, (1, 1))


def test_3d_result_bytes_equal_across_threads(runs):
    _assert_bytes_equal(runs)


def test_3d_run_json_parallel_threads_and_cbwr(runs):
    _assert_run_json_parallel(runs)


@pytest.mark.slow
def test_3d_result_bytes_equal_on_rerun(rerun_runs):
    _assert_bytes_equal(rerun_runs)
    _assert_run_json_parallel(rerun_runs)
