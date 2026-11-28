"""tests 공통 fixture.

``ds``: DEVSIM 모듈. 시작과 끝에 ``reset_devsim()``을 부르고, 끝에서는 정밀도 파라미터도 먼저 꺼
같은 프로세스의 뒤 시험이 double로 돈다. tests/libs는 정밀도를 다루지 않는 자기 ``ds``(tests/libs/conftest.py)를 쓴다.

세션 fixture ``stage1_run``·``stage3_smoke_run``·``stage3_reference``는 xdist 워커 사이에서도 한 번만 만든다
(``_shared.shared_dir``, 계획 E-16). 반환 꼴은 직렬 실행과 같고, 종료 코드·벽시계·출력은 공유 폴더의 파일에서 다시 읽는다.
기본 묶음 fixture가 프로세스 안에서 DEVSIM을 돌릴 때는 스레드 1로 고정해 xdist 워커를 과다 구독하지 않는다(head 결정 2026-11-28).
결과 바이트는 스레드 수와 무관하다(E-4).

``stage1_run``: 기준 소자 examples/diode1d.yaml을 ``sim run``과 같은 경로(``cli.main``)로 한 번만 풀어
S1 시험 여럿이 같은 결과를 읽는다. run_structure가 시작과 끝에 스스로 ``reset_devsim()``을 부르므로
tests/libs의 ``ds`` fixture와 엉키지 않는다(tests/libs는 자기 conftest를 쓴다).

``stage3_smoke_run``: 3단계 스모크 소자 tests/data/stage3/mosfet2d_smoke.yaml을 ``run_structure``로 한 번만 풀어
2D 실행 시험 여럿이 같은 결과를 읽는다(extended, 약 15 s).

``stage3_reference``: 기준 MOSFET(examples/mosfet2d.yaml)을 `sim run`으로 세션에서 한 번만 돌려 결과 폴더를 준다.
실행은 하위 프로세스 하나다(`MKL_NUM_THREADS=1`, 이 프로세스에서는 DEVSIM을 부르지 않는다). 부모와는 결과 폴더의 파일로만 주고받는다.
`--mesh-check`를 붙일지는 세션에 고른 시험으로 정한다(사람 결정 A1): `meshcheck` 마커 시험이 하나라도 있으면(`slow`와 함께든 혼자든)
붙여서 기준·반분 두 실행을 한 번 돌리고(약 97분), `slow`만 있으면 붙이지 않는다(약 27분, S3-5는 해당 없음).
`stage3_reference`와 도우미는 tests/stage4의 시험도 쓰므로 이 파일에 있다(conftest fixture는 그 폴더 아래에서만 보인다).

``batch_smoke``: 4단계 배치 스모크 목록 tests/data/stage4/batch.yaml(자식 4개)을 ``run_batch``(jobs 4, threads 1)로 한 번만 풀어
배치 시험 여럿이 같은 결과를 읽는다(약 18 s). 종료 코드·벽시계는 공유 폴더의 파일에서 다시 읽는다. 이 fixture를 쓰는 시험은 slow다.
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

from opentcad import cli
from opentcad.batch import run_batch
from opentcad.engine import configure_threads, load_devsim, set_precision
from opentcad.run import run_structure
from opentcad.structure import load_batch, load_structure

REPO = Path(__file__).resolve().parent.parent
EXAMPLE = REPO / "examples" / "diode1d.yaml"
STAGE3_SMOKE = Path(__file__).resolve().parent / "data" / "stage3" / "mosfet2d_smoke.yaml"
STAGE3_EXAMPLE = REPO / "examples" / "mosfet2d.yaml"
STAGE3_TIMEOUT = 4 * 3600  # 계획의 실패 시 올리기 한도(초)
STAGE4_SMOKE = Path(__file__).resolve().parent / "data" / "stage4" / "batch.yaml"


def pytest_xdist_auto_num_workers(config: pytest.Config) -> int:
    """`-n auto`의 워커 수(계획 B-16): 환경 변수 PYTEST_XDIST_AUTO_NUM_WORKERS가 있으면 그 값, 없으면 논리 코어의 절반(1…12)."""
    env = os.environ.get("PYTEST_XDIST_AUTO_NUM_WORKERS")
    if env:
        return int(env)
    return max(1, min(12, (os.cpu_count() or 2) // 2))


@pytest.fixture
def ds():
    devsim = load_devsim()
    devsim.reset_devsim()
    configure_threads(devsim, 1)
    yield devsim
    set_precision(devsim, False)
    devsim.reset_devsim()


class Stage1Run(NamedTuple):
    exit_code: int
    path: Path  # <tmp>/pn-diode-1d


@pytest.fixture(scope="session")
def stage1_run(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> Stage1Run:
    def build(out: Path) -> None:
        code = cli.main(["run", str(EXAMPLE), "--out", str(out), "--threads", "1"])
        (out / "exit_code.txt").write_text(str(code), encoding="utf-8")

    out = shared_dir(tmp_path_factory, worker_id, "stage1", build)
    code = int((out / "exit_code.txt").read_text(encoding="utf-8"))
    return Stage1Run(code, out / "pn-diode-1d")


@pytest.fixture(scope="session")
def stage3_smoke_run(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> Path:
    """스모크 2D 실행 결과 폴더(<tmp>/mosfet-2d-smoke)."""

    def build(out: Path) -> None:
        run_structure(
            load_structure(STAGE3_SMOKE), out / "mosfet-2d-smoke", source_text=STAGE3_SMOKE.read_text(encoding="utf-8"),
            threads=1,
        )

    return shared_dir(tmp_path_factory, worker_id, "stage3-smoke", build) / "mosfet-2d-smoke"


class BatchSmoke(NamedTuple):
    exit_code: int
    path: Path  # <tmp>/smoke-L(배치 폴더)
    wall_s: float


@pytest.fixture(scope="session")
def batch_smoke(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> BatchSmoke:
    spec = load_batch(STAGE4_SMOKE)

    def build(out: Path) -> None:
        start = time.monotonic()
        result = run_batch(spec.children, out, name=spec.name, jobs=4, threads=1, source_text=spec.source_text)
        (out / "batch-wall.txt").write_text(f"{time.monotonic() - start:.1f}\n", encoding="utf-8")
        (out / "exit_code.txt").write_text(str(result.exit_code), encoding="utf-8")

    out = shared_dir(tmp_path_factory, worker_id, "stage4-smoke", build)
    code = int((out / "exit_code.txt").read_text(encoding="utf-8"))
    wall = float((out / "batch-wall.txt").read_text(encoding="utf-8"))
    return BatchSmoke(code, out / spec.name, wall)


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
def stage3_reference(
    request: pytest.FixtureRequest, tmp_path_factory: pytest.TempPathFactory, worker_id: str
) -> Stage3Reference:
    mesh_check = wants_mesh_check(request.session.items)

    def build(out: Path) -> None:
        cmd = [sys.executable, "-m", "opentcad.cli", "run", str(STAGE3_EXAMPLE), "--out", str(out)]
        if mesh_check:
            cmd.append("--mesh-check")
        env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
        start = time.monotonic()
        try:
            proc = subprocess.run(
                cmd, cwd=REPO, env=env, stdin=subprocess.DEVNULL, capture_output=True, timeout=STAGE3_TIMEOUT
            )
        except subprocess.TimeoutExpired:
            pytest.fail(f"기준 실행이 {STAGE3_TIMEOUT} s 안에 끝나지 않았다: {' '.join(cmd)}")
        wall = time.monotonic() - start
        (out / "stage3-wall.txt").write_text(f"{wall:.1f} s mesh_check={mesh_check}\n", encoding="utf-8")
        (out / "stage3-run.log").write_bytes(proc.stdout + proc.stderr)
        (out / "exit_code.txt").write_text(str(proc.returncode), encoding="utf-8")

    name = "stage3-meshcheck" if mesh_check else "stage3-base"
    out = shared_dir(tmp_path_factory, worker_id, name, build)
    wall = float((out / "stage3-wall.txt").read_text(encoding="utf-8").split()[0])
    output = (out / "stage3-run.log").read_bytes().decode("utf-8", errors="replace")
    code = int((out / "exit_code.txt").read_text(encoding="utf-8"))
    return Stage3Reference(mesh_check, code, out / "mosfet-2d", wall, output)
