"""2단계 fixture: 예제마다 O·N 하위 프로세스를 세션에서 한 번만 돌려 결과(Side)와 조립 스냅샷을 준다.

O·N은 `run_example.py` 하위 프로세스 둘이고(`MKL_NUM_THREADS=1`) 동시에 돌린다. 부모와는 npz·json 파일로만 주고받는다
(stdout 파싱 없음). 이 프로세스에서는 DEVSIM을 부르지 않는다. 예제마다 xdist 워커 사이에서도 한 번만 돈다(`_shared.shared_dir`,
이름 `stage2-<예제>`). 먼저 `--assemble-only`로 싼 조립 비교용 스냅샷을 만들고,
이어서 전체 풀이를 돌린다(조립이 달라도 풀이는 건너뛰지 않고, 두 시험이 각자 실패를 보고한다).
"""

from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path
from typing import NamedTuple

import pytest
from _devsim_src import devsim_src
from _shared import shared_dir
from s2_harness import read_payload, read_side

RUN_EXAMPLE = Path(__file__).resolve().parent / "run_example.py"

# 예제별 하위 프로세스 제한 시간(초). 넘으면 죽이고 실패로 보고한다.
TIMEOUTS = {"diode_1d": 300, "diode_2d": 300, "gmsh_mos2d": 900, "gmsh_mos2d_kla": 1800}
# 메쉬를 DEVSIM 저장소에서 읽는 예제(다이오드는 메쉬·도핑 코드를 옮겨 저장소가 필요 없다).
NEEDS_SRC = frozenset({"gmsh_mos2d", "gmsh_mos2d_kla"})


class Stage2Pair(NamedTuple):
    o: dict  # 원본 Side
    n: dict  # opentcad.physics Side
    assembly_o: dict  # `--assemble-only` 스냅샷
    assembly_n: dict


def _run_pair(example: str, tag: str, workdir: Path, src: Path | None, extra: list[str]) -> tuple[Path, Path]:
    """O·N 하위 프로세스를 동시에 돌리고 둘 다 exit 0이어야 한다. 결과 파일 머리 둘을 돌려준다."""
    env = dict(os.environ, MKL_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONIOENCODING="utf-8")
    stems: dict[str, Path] = {}
    procs: dict[str, tuple[subprocess.Popen, Path]] = {}
    for backend in ("O", "N"):
        stems[backend] = workdir / f"{tag}-{backend}"
        log = workdir / f"{tag}-{backend}.log"
        cmd = [sys.executable, str(RUN_EXAMPLE), "--example", example, "--backend", backend, "--out", str(stems[backend]), *extra]
        if src is not None:
            cmd += ["--src", str(src)]
        with log.open("wb") as handle:
            procs[backend] = (subprocess.Popen(
                cmd, cwd=workdir, env=env, stdin=subprocess.DEVNULL, stdout=handle, stderr=subprocess.STDOUT
            ), log)
    deadline = time.monotonic() + TIMEOUTS[example]
    failures: list[str] = []
    for backend, (proc, log) in procs.items():
        try:
            code = proc.wait(timeout=max(0.0, deadline - time.monotonic()))
        except subprocess.TimeoutExpired:
            for other, _ in procs.values():
                other.kill()
            pytest.fail(f"{example} {backend} 하위 프로세스가 {TIMEOUTS[example]} s 안에 끝나지 않았다: {log}")
        if code != 0:
            failures.append(f"{example} {backend} exit {code}: {log}\n{log.read_text(encoding='utf-8', errors='replace')[-3000:]}")
    if failures:
        pytest.fail("\n".join(failures))
    return stems["O"], stems["N"]


@pytest.fixture(scope="session")
def stage2_pair(
    request: pytest.FixtureRequest, tmp_path_factory: pytest.TempPathFactory, worker_id: str
) -> Stage2Pair:
    example: str = request.param
    src = None
    if example in NEEDS_SRC:
        src = devsim_src()
        if src is None:
            pytest.fail("DEVSIM v2.12.0rc2 저장소가 없다: OPENTCAD_DEVSIM_SRC를 설정한다")

    def build(workdir: Path) -> None:
        _run_pair(example, "assemble", workdir, src, ["--assemble-only"])
        _run_pair(example, "solve", workdir, src, [])

    workdir = shared_dir(tmp_path_factory, worker_id, f"stage2-{example}", build)
    assembly_o, assembly_n = workdir / "assemble-O", workdir / "assemble-N"
    solve_o, solve_n = workdir / "solve-O", workdir / "solve-N"
    return Stage2Pair(
        o=read_side(solve_o),
        n=read_side(solve_n),
        assembly_o=read_payload(assembly_o),
        assembly_n=read_payload(assembly_n),
    )
