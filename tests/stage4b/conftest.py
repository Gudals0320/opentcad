"""4b 판정의 모델 비교 배치를 세션에서 한 번만 하위 프로세스로 돌린다."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest
from _shared import shared_dir

from opentcad.structure import load_batch

REPO = Path(__file__).resolve().parents[2]
COMPARE = REPO / "examples" / "models" / "compare.yaml"
# 할 일 20의 전체 비교 배치 한도는 jobs ≥ 3에서 6268.5초다.
BATCH_TIMEOUT = 10800


@pytest.fixture(scope="session")
def stage4b_batch(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> Path:
    def build(out: Path) -> None:
        cmd = [
            sys.executable, "-m", "opentcad.cli", "batch", str(COMPARE), "--out", str(out),
            "--jobs", "6", "--threads", "1",
        ]
        proc = subprocess.run(
            cmd, cwd=REPO, env={**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"},
            stdin=subprocess.DEVNULL, capture_output=True, encoding="utf-8", timeout=BATCH_TIMEOUT,
        )
        assert proc.returncode == 0, f"비교 배치 종료 코드 {proc.returncode}:\n{proc.stdout[-3000:]}\n{proc.stderr[-3000:]}"

    out = shared_dir(tmp_path_factory, worker_id, "stage4b", build)
    return out / load_batch(COMPARE).name
