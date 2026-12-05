"""멀티셀 M1 판정(SM1-1·SM1-2·SM1-3)의 갇힌 전하 배치(examples/multicell/trap-long.yaml, planar.yaml, trap-short.yaml)와
M2 판정(SM2)의 스트링 간섭 배치(string-spacing.yaml, string-wl5.yaml)와 M3 판정(SM3)의 읽기 대조·셀 패턴 배치
(string-read-check.yaml, string-patterns.yaml, string-patterns-seq.yaml)를 세션에서 배치마다 한 번만 하위 프로세스 ``sim batch``로 돌린다(tests/stage6/conftest.py 꼴).

종료 코드와 출력 꼬리는 배치 폴더 옆 ``batch-proc.json``에 남겨 시험이 판정한다(xdist 워커 사이에서도 같은 값).
``--basetemp``를 주면 결과 폴더가 그 아래에 남는다.

판정 약 33–50분(2026-12 실측, jobs 2): 10 s 메모리 감시를 붙인 배치 벽시계 trap-long 1160 s, planar 1385 s,
trap-short 458 s(합 50분), 감시 없는 ``uv run pytest -m slow -n 0 tests/multicell`` 한 번 1960 s.
자식 하나의 최대 PeakPagedMemorySize64는 약 2.05 GiB(cell-long), 긴 게이트 0 전하 V_th0는 0.4772 V다(시제품 0.477 V).
string-spacing(자식 13개, jobs 2): 배치 벽시계 2838 s(관문 실측), ``-k spacing`` 판정 한 번 2725 s,
자식 최대 PeakPagedMemorySize64 2.66 GiB(2026-12 실측).
string-wl5(자식 7개, jobs 2): ``-k wl5`` 판정 한 번 2544 s(자식 564–654 s), 자식 최대 PeakPagedMemorySize64 2.86 GiB
(2026-12 실측). 한도는 할 일 11 실측 벽시계 2573.7 s × 1.5의 올림으로 잡았다(아래 BATCH_TIMEOUT_S).
string-read-check(자식 13개, jobs 2): ``-k check`` 판정 한 번 2401.5 s(자식 20–646 s), 프로세스 트리 최대 PeakPagedMemorySize64
2.87 GiB(2026-12 실측). string-patterns(자식 64개, jobs 2)와 string-patterns-seq(자식 16개, jobs 1)는
``-k "patterns or sequential"`` ``-n 2`` 판정 한 번에 함께 돌아 8350.7 s(배치 벽시계 8337.5 s·4126.1 s), 프로세스 트리
최대 PeakPagedMemorySize64 2.37 GiB, 트리 작업 집합 합 최대 3.05 GiB(2026-12 실측).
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
EXAMPLES = REPO / "examples" / "multicell"
# 동시 자식 수. 계획은 4였으나 사람이 같은 PC를 쓰고 실측 때 가용 물리 메모리(10.3 GiB)가 4 × 1.5 GiB + 6 GiB에
# 못 미쳤다. 실측 자식 최대 약 2.05 GiB라 4면 약 8.2 GiB다. 아래 한도는 jobs 2 실측이다.
JOBS = 2
# 배치별 동시 자식 수(없으면 JOBS). string-patterns-seq는 jobs 1 출력을 판정 배치(jobs 2) 자식과 견주려고 1이다(SM3-3).
BATCH_JOBS = {"string-patterns-seq": 1}
# 배치별 하위 프로세스 한도 = 2026-12 실측 벽시계(jobs 2: 1160 s, 1385 s, 458 s, 2838 s) × 1.5.
# string-wl5 = 할 일 11 실측 벽시계 2573.7 s × 1.5의 올림(3861 s).
# M3 배치 = 2026-12 실측 batch.json provenance.wall_time_s(string-read-check 2399.6 s, string-patterns 8337.5 s,
# string-patterns-seq 4126.1 s) × 1.5의 올림.
BATCH_TIMEOUT_S = {
    "trap-long": 1740, "planar": 2080, "trap-short": 690, "string-spacing": 4257, "string-wl5": 3861,
    "string-read-check": 3600, "string-patterns": 12507, "string-patterns-seq": 6190,
}
PROC_FILE = "batch-proc.json"


def batch_list(name: str) -> Path:
    return EXAMPLES / f"{name}.yaml"


def _run_batch(name: str):
    def build(out: Path) -> None:
        cmd = [sys.executable, "-m", "opentcad.cli", "batch", str(batch_list(name)), "--out", str(out), "--jobs", str(BATCH_JOBS.get(name, JOBS))]
        proc = subprocess.run(
            cmd, cwd=REPO, env={**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"},
            stdin=subprocess.DEVNULL, capture_output=True, encoding="utf-8", timeout=BATCH_TIMEOUT_S[name],
        )
        record = {"returncode": proc.returncode, "stdout": proc.stdout[-3000:], "stderr": proc.stderr[-3000:]}
        (out / PROC_FILE).write_text(json.dumps(record, ensure_ascii=False, indent=1), encoding="utf-8")

    return build


def _batch_fixture(name: str):
    @pytest.fixture(scope="session")
    def fixture(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> tuple[Path, dict]:
        """(배치 폴더, batch-proc.json 내용)."""
        out = shared_dir(tmp_path_factory, worker_id, f"multicell-{name}", _run_batch(name))
        proc = json.loads((out / PROC_FILE).read_text(encoding="utf-8"))
        return out / load_batch(batch_list(name)).name, proc

    return fixture


trap_long = _batch_fixture("trap-long")
planar = _batch_fixture("planar")
trap_short = _batch_fixture("trap-short")
string_spacing = _batch_fixture("string-spacing")
string_wl5 = _batch_fixture("string-wl5")
string_read_check = _batch_fixture("string-read-check")
string_patterns = _batch_fixture("string-patterns")
string_patterns_seq = _batch_fixture("string-patterns-seq")
