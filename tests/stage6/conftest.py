"""6단계 판정의 나노 배치(examples/nanosheet/short.yaml, long.yaml)를 세션에서 배치마다 한 번만 하위 프로세스 ``sim batch``로 돌린다.

종료 코드와 출력 꼬리는 배치 폴더 옆 ``batch-proc.json``에 남겨 시험이 판정한다(xdist 워커 사이에서도 같은 값, tests/stage5/conftest.py 꼴).
``--basetemp``를 주면 결과 폴더가 그 아래에 남는다.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from _shared import shared_dir

from opentcad.structure import load_batch

REPO = Path(__file__).resolve().parents[2]
SHORT = REPO / "examples" / "nanosheet" / "short.yaml"
LONG = REPO / "examples" / "nanosheet" / "long.yaml"
# 배치마다 어림 약 2 h(계획 m6-nano 할 일 12), 하위 프로세스 한도는 3.5 h다.
STAGE6_TIMEOUT = 12600
PROC_FILE = "batch-proc.json"


def _run_batch(batch: Path):
    def build(out: Path) -> None:
        cmd = [sys.executable, "-m", "opentcad.cli", "batch", str(batch), "--out", str(out)]
        proc = subprocess.run(
            cmd, cwd=REPO, env={**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"},
            stdin=subprocess.DEVNULL, capture_output=True, encoding="utf-8", timeout=STAGE6_TIMEOUT,
        )
        record = {"returncode": proc.returncode, "stdout": proc.stdout[-3000:], "stderr": proc.stderr[-3000:]}
        (out / PROC_FILE).write_text(json.dumps(record, ensure_ascii=False, indent=1), encoding="utf-8")

    return build


@pytest.fixture(scope="session")
def stage6_short_out(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> Path:
    """단채널 배치 출력 상위 폴더(``batch-proc.json``과 배치 폴더가 있다)."""
    return shared_dir(tmp_path_factory, worker_id, "stage6-short", _run_batch(SHORT))


@pytest.fixture(scope="session")
def stage6_short_batch(stage6_short_out: Path) -> Path:
    return stage6_short_out / load_batch(SHORT).name


@pytest.fixture(scope="session")
def stage6_short_proc(stage6_short_out: Path) -> dict:
    return json.loads((stage6_short_out / PROC_FILE).read_text(encoding="utf-8"))


@pytest.fixture(scope="session")
def stage6_long_out(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> Path:
    """장채널 배치 출력 상위 폴더(``batch-proc.json``과 배치 폴더가 있다)."""
    return shared_dir(tmp_path_factory, worker_id, "stage6-long", _run_batch(LONG))


@pytest.fixture(scope="session")
def stage6_long_batch(stage6_long_out: Path) -> Path:
    return stage6_long_out / load_batch(LONG).name


@pytest.fixture(scope="session")
def stage6_long_proc(stage6_long_out: Path) -> dict:
    return json.loads((stage6_long_out / PROC_FILE).read_text(encoding="utf-8"))
