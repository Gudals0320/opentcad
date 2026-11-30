"""3D 결과 바이트 불변(E-4): 스레드 수와 재실행에 대해 결과 파일의 바이트가 같다.

tests/data/stage5/tiny3d.yaml의 짧은 스윕 사본(tests/test_run_3d.py와 같은 사본, solve만 바꾼다)을
하위 프로세스로 ``--threads 1``, ``--threads 4``, ``--threads 1``(재실행) 세 번 푼다.
3D는 MKL CBWR(AUTO,STRICT)을 켜므로 MKL 스레드 수와 재실행이 비트를 바꾸지 않아야 한다.
종료 코드는 짧은 스윕에서 값을 구하지 못한 카드가 정한 값이다(test_run_3d._check_exit).
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from test_run_3d import ROOT, TINY3D, _check_exit, _short_copy

BYTE_NAMES = ("mesh.npz", "mesh.msh", "solver_log.csv", "extract.json")


def _sim_run(yaml_path: Path, out: Path, threads: int) -> tuple[subprocess.CompletedProcess, Path]:
    env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
    result = subprocess.run(
        [sys.executable, "-m", "opentcad.cli", "run", str(yaml_path), "--out", str(out), "--threads", str(threads)],
        cwd=ROOT, env=env, capture_output=True, encoding="utf-8", check=False, stdin=subprocess.DEVNULL,
        timeout=60,
    )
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


@pytest.fixture(scope="module")
def runs(tmp_path_factory) -> list[tuple[int, subprocess.CompletedProcess, Path]]:
    path = _short_copy(TINY3D, tmp_path_factory.mktemp("invariance-input"))
    out = []
    for threads in (1, 4, 1):
        result, folder = _sim_run(path, tmp_path_factory.mktemp(f"run-t{threads}"), threads)
        out.append((threads, result, folder))
    return out


def test_3d_result_bytes_equal_across_threads_and_rerun(runs):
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


def test_3d_run_json_parallel_threads_and_cbwr(runs):
    for threads, result, folder in runs:
        _check_exit(result, folder)
        parallel = json.loads((folder / "run.json").read_text(encoding="utf-8"))["parallel"]
        assert parallel["threads"] == threads
        assert parallel["mkl_num_threads"] == threads
        assert parallel["mkl_cbwr"] == "AUTO,STRICT"
