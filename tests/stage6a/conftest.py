"""6단계 a fixture: devsim_3dmos cubit01 MOSFET의 O·N 하위 프로세스(`run_6a.py`)를 세션에서 한 번만 돌려 결과(Side)를 준다.

3D 판정 자식은 약 6.5 GiB를 쓰므로 O·N을 동시에 돌리지 않고 차례로 돌린다(2단계는 동시). 부모와는 npz·json 파일로만
주고받고 이 프로세스에서는 DEVSIM을 부르지 않는다. 결과는 xdist 워커 사이에서도 한 번만 만든다(`_shared.shared_dir`).
원본 소스(`tests/_devsim_src.dmos_src()`)가 없으면 건너뛰지 않고 실패한다(4b test_dg_moscap 꼴).
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest
from _devsim_src import dmos_src
from _shared import shared_dir

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stage2"))  # s2_harness·s2_compare 재사용

import s6a_drivers  # noqa: E402
from s2_harness import read_side  # noqa: E402

RUN_6A = HERE / "run_6a.py"
# 경로별 하위 프로세스 하나의 제한 시간(초). short 19 solve 약 16분, full 약 100 solve(계획 실측 7.94 s/반복, 걸음마다 5반복).
TIMEOUTS = {"short": 2400, "full": 3 * 3600}


@pytest.fixture(scope="session")
def dmos() -> Path:
    src = dmos_src()
    if src is None or not s6a_drivers.mesh_file(src).exists():
        pytest.fail(f"devsim_3dmos 405b058 원본 소스가 없다: {src} (OPENTCAD_DEVSIM_3DMOS_SRC 또는 네트워크를 확인한다)")
    return src


def run_side(backend: str, path: str, workdir: Path, src: Path) -> None:
    """하위 프로세스 하나를 돌린다(exit 0이어야 한다). 결과는 `<workdir>/<path>-<backend>.json·.npz`다."""
    stem = workdir / f"{path}-{backend}"
    log = workdir / f"{path}-{backend}.log"
    cmd = [sys.executable, str(RUN_6A), "--backend", backend, "--path", path, "--out", str(stem), "--src", str(src)]
    env = dict(os.environ, MKL_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONIOENCODING="utf-8")
    with log.open("wb") as handle:
        try:
            proc = subprocess.run(
                cmd, cwd=workdir, env=env, stdin=subprocess.DEVNULL, stdout=handle, stderr=subprocess.STDOUT, timeout=TIMEOUTS[path]
            )
        except subprocess.TimeoutExpired:
            pytest.fail(f"6a {path} {backend} 하위 프로세스가 {TIMEOUTS[path]} s 안에 끝나지 않았다: {log}")
    if proc.returncode != 0:
        pytest.fail(f"6a {path} {backend} exit {proc.returncode}: {log}\n{log.read_text(encoding='utf-8', errors='replace')[-3000:]}")


@pytest.fixture(scope="session")
def stage6a_pair(dmos: Path, tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> dict[str, dict]:
    """full 경로의 O·N Side(S2-1…S2-4). O를 먼저, N을 뒤에 차례로 돌린다."""

    def build(workdir: Path) -> None:
        for backend in ("O", "N"):
            run_side(backend, "full", workdir, dmos)

    workdir = shared_dir(tmp_path_factory, worker_id, "stage6a-full", build)
    return {backend: read_side(workdir / f"full-{backend}") for backend in ("O", "N")}


@pytest.fixture(scope="session")
def stage6a_o_short(dmos: Path, tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> dict:
    """short 경로의 O Side(충실도 고정본과 비교)."""

    def build(workdir: Path) -> None:
        run_side("O", "short", workdir, dmos)

    workdir = shared_dir(tmp_path_factory, worker_id, "stage6a-o-short", build)
    return read_side(workdir / "short-O")
