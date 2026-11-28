"""4단계 시험 fixture: 기준 L 스윕 배치(examples/shortchannel/batch.yaml, 자식 10개)를 세션에서 한 번만 돌린다(계획 E-16).

``stage4_batch``: `sim batch`와 같은 명령을 하위 프로세스 하나로 돌려 배치 폴더를 준다(`MKL_NUM_THREADS=1`, 이 프로세스에서는 DEVSIM을
부르지 않는다). 부모와는 배치 폴더의 파일로만 주고받고, 종료 코드·벽시계·출력은 공유 폴더의 파일에서 다시 읽는다.
`--mesh-check`를 붙일지는 3단계 기준 실행과 같은 규칙이다(`tests/conftest.py`의 `wants_mesh_check`): `meshcheck` 마커 시험이 고른 시험에
하나라도 있으면 붙이고(반분 두 실행이 더해진다), `slow`만 있으면 붙이지 않는다. 동시 수와 스레드는 배치 기본값이다.
"""

from __future__ import annotations

import os
import subprocess
import sys
import time
from collections.abc import Callable, Iterable
from pathlib import Path
from typing import NamedTuple

import pytest
from _shared import shared_dir

from opentcad.structure import load_batch

REPO = Path(__file__).resolve().parent.parent.parent
STAGE4_LIST = REPO / "examples" / "shortchannel" / "batch.yaml"
STAGE4_TIMEOUT = 4 * 3600  # 계획의 실패 시 올리기 한도(초)


class Stage4Batch(NamedTuple):
    mesh_check: bool  # `--mesh-check`로 돌렸는가
    exit_code: int
    path: Path  # <tmp>/shortchannel-L(배치 폴더)
    wall_s: float
    output: str  # 하위 프로세스 stdout·stderr(UTF-8)


@pytest.fixture(scope="session")
def stage4_batch(
    request: pytest.FixtureRequest,
    tmp_path_factory: pytest.TempPathFactory,
    worker_id: str,
    mesh_check_wanted: Callable[[Iterable], bool],
) -> Stage4Batch:
    mesh_check = mesh_check_wanted(request.session.items)

    def build(out: Path) -> None:
        cmd = [sys.executable, "-m", "opentcad.cli", "batch", str(STAGE4_LIST), "--out", str(out)]
        if mesh_check:
            cmd.append("--mesh-check")
        env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
        start = time.monotonic()
        try:
            proc = subprocess.run(
                cmd, cwd=REPO, env=env, stdin=subprocess.DEVNULL, capture_output=True, timeout=STAGE4_TIMEOUT
            )
        except subprocess.TimeoutExpired:
            pytest.fail(f"기준 배치가 {STAGE4_TIMEOUT} s 안에 끝나지 않았다: {' '.join(cmd)}")
        wall = time.monotonic() - start
        (out / "stage4-wall.txt").write_text(f"{wall:.1f} s mesh_check={mesh_check}\n", encoding="utf-8")
        (out / "stage4-run.log").write_bytes(proc.stdout + proc.stderr)
        (out / "exit_code.txt").write_text(str(proc.returncode), encoding="utf-8")

    name = "stage4-meshcheck" if mesh_check else "stage4-base"
    out = shared_dir(tmp_path_factory, worker_id, name, build)
    wall = float((out / "stage4-wall.txt").read_text(encoding="utf-8").split()[0])
    output = (out / "stage4-run.log").read_bytes().decode("utf-8", errors="replace")
    code = int((out / "exit_code.txt").read_text(encoding="utf-8"))
    return Stage4Batch(mesh_check, code, out / load_batch(STAGE4_LIST).name, wall, output)
