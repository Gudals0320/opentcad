"""3단계 fixture: 기준 MOSFET(examples/mosfet2d.yaml)을 `sim run`으로 세션에서 한 번만 돌려 결과 폴더를 준다.

실행은 하위 프로세스 하나다(`MKL_NUM_THREADS=1`, 이 프로세스에서는 DEVSIM을 부르지 않는다). 부모와는 결과 폴더의 파일로만 주고받는다.
`--mesh-check`를 붙일지는 세션에 고른 시험으로 정한다(사람 결정 A1): `meshcheck` 마커 시험이 하나라도 있으면(`slow`와 함께든 혼자든)
붙여서 기준·반분 두 실행을 한 번 돌리고(약 97분), `slow`만 있으면 붙이지 않는다(약 27분, S3-5는 해당 없음).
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

REPO = Path(__file__).resolve().parents[2]
EXAMPLE = REPO / "examples" / "mosfet2d.yaml"
TIMEOUT = 4 * 3600  # 계획의 실패 시 올리기 한도(초)


class Stage3Reference(NamedTuple):
    mesh_check: bool  # `--mesh-check`로 돌렸는가
    exit_code: int
    run_dir: Path  # <tmp>/mosfet-2d
    wall_s: float
    output: str  # 하위 프로세스 stdout·stderr(UTF-8)


def wants_mesh_check(items: Iterable) -> bool:
    """고른 시험에 `meshcheck` 마커 시험이 있으면 `--mesh-check`로 돌린다."""
    return any(item.get_closest_marker("meshcheck") for item in items)


@pytest.fixture(scope="session")
def mesh_check_wanted() -> Callable[[Iterable], bool]:
    """`wants_mesh_check`(결정 함수)를 시험이 직접 확인하게 건넨다."""
    return wants_mesh_check


@pytest.fixture(scope="session")
def stage3_reference(request: pytest.FixtureRequest, tmp_path_factory: pytest.TempPathFactory) -> Stage3Reference:
    mesh_check = wants_mesh_check(request.session.items)
    out = tmp_path_factory.mktemp("stage3")
    cmd = [sys.executable, "-m", "opentcad.cli", "run", str(EXAMPLE), "--out", str(out)]
    if mesh_check:
        cmd.append("--mesh-check")
    env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
    start = time.monotonic()
    try:
        proc = subprocess.run(
            cmd, cwd=REPO, env=env, stdin=subprocess.DEVNULL, capture_output=True, timeout=TIMEOUT
        )
    except subprocess.TimeoutExpired:
        pytest.fail(f"기준 실행이 {TIMEOUT} s 안에 끝나지 않았다: {' '.join(cmd)}")
    wall = time.monotonic() - start
    output = (proc.stdout + proc.stderr).decode("utf-8", errors="replace")
    (out / "stage3-wall.txt").write_text(f"{wall:.1f} s mesh_check={mesh_check}\n", encoding="utf-8")
    (out / "stage3-run.log").write_text(output, encoding="utf-8")
    return Stage3Reference(mesh_check, proc.returncode, out / "mosfet-2d", wall, output)
