"""5단계 판정의 폭 비교 배치(examples/mosfet3d/compare.yaml)를 세션에서 한 번만 하위 프로세스로 돌린다.

종료 코드와 출력 꼬리는 배치 폴더 옆 ``batch-proc.json``에 남겨 시험이 판정한다(xdist 워커 사이에서도 같은 값).
``--basetemp``를 주면 결과 폴더가 그 아래에 남는다(shared_dir는 tmp_path_factory를 따른다).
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
COMPARE = REPO / "examples" / "mosfet3d" / "compare.yaml"
# 차례로 어림 약 1–1.6 h(계획 할 일 12), 벽시계 한도 2.5 h보다 넉넉히 잡는다.
STAGE5_TIMEOUT = 10800
PROC_FILE = "batch-proc.json"


@pytest.fixture(scope="session")
def stage5_out(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> Path:
    """배치 출력 상위 폴더(``batch-proc.json``과 배치 폴더가 있다)."""

    def build(out: Path) -> None:
        cmd = [sys.executable, "-m", "opentcad.cli", "batch", str(COMPARE), "--out", str(out)]
        proc = subprocess.run(
            cmd, cwd=REPO, env={**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"},
            stdin=subprocess.DEVNULL, capture_output=True, encoding="utf-8", timeout=STAGE5_TIMEOUT,
        )
        record = {"returncode": proc.returncode, "stdout": proc.stdout[-3000:], "stderr": proc.stderr[-3000:]}
        (out / PROC_FILE).write_text(json.dumps(record, ensure_ascii=False, indent=1), encoding="utf-8")

    return shared_dir(tmp_path_factory, worker_id, "stage5", build)


@pytest.fixture(scope="session")
def stage5_batch(stage5_out: Path) -> Path:
    return stage5_out / load_batch(COMPARE).name


@pytest.fixture(scope="session")
def stage5_proc(stage5_out: Path) -> dict:
    return json.loads((stage5_out / PROC_FILE).read_text(encoding="utf-8"))
