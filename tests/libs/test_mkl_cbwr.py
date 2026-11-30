"""MKL CBWR(AUTO,STRICT) 켜기·확인(``enable_cbwr``)과 1D·2D 실행과의 배타.

CBWR은 MKL이 첫 계산을 하기 전에만 켤 수 있고(그 뒤 MKL_CBWR_Set = -8), 켜면 2D 결과 바이트가 바뀐다
(계획 실측 6·7절). 그래서 시험마다 새 하위 프로세스를 쓴다(ds fixture는 쓰지 않는다).
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

from opentcad.engine import CBWR_MODE, MKL_CBWR_AUTO, MKL_CBWR_STRICT

HERE = Path(__file__).parent

PRELUDE = f"""
import sys
sys.path.insert(0, {str(HERE)!r})
from opentcad.engine import EngineError, configure_threads, enable_cbwr, load_devsim
ds = load_devsim()

def solve_1d():
    import contextlib, io
    import _cases as C
    with contextlib.redirect_stdout(io.StringIO()):
        C.equilibrium(ds, C.diode_1d(ds))
"""


def run(body: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-c", PRELUDE + body],
        env={**os.environ, "MKL_NUM_THREADS": "1"},
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=120,
    )


def test_cbwr_mode_is_auto_or_strict():
    assert CBWR_MODE == MKL_CBWR_AUTO | MKL_CBWR_STRICT == 65538


def test_enable_cbwr_in_fresh_process():
    done = run("print('RESULT', enable_cbwr(ds))")
    assert done.returncode == 0, done.stderr
    assert f"RESULT {CBWR_MODE}" in done.stdout


def test_enable_cbwr_after_compute_raises_with_new_process_hint():
    """계산 뒤 켜기: 실패 문구에 '새 프로세스'가 있다."""
    done = run(
        "solve_1d()\n"
        "try:\n"
        "    enable_cbwr(ds)\n"
        "except EngineError as e:\n"
        "    print('ERROR', e)\n"
    )
    assert done.returncode == 0, done.stderr
    line = next(s for s in done.stdout.splitlines() if s.startswith("ERROR "))
    assert "새 프로세스" in line
    print(line)


def test_enable_cbwr_is_idempotent_after_compute():
    done = run("a = enable_cbwr(ds)\nsolve_1d()\nprint('RESULT', a, enable_cbwr(ds))")
    assert done.returncode == 0, done.stderr
    assert f"RESULT {CBWR_MODE} {CBWR_MODE}" in done.stdout


def test_configure_threads_2d_after_cbwr_raises():
    done = run(
        "enable_cbwr(ds)\n"
        "try:\n"
        "    configure_threads(ds, 1, dimension=2)\n"
        "except EngineError as e:\n"
        "    print('ERROR', e)\n"
    )
    assert done.returncode == 0, done.stderr
    line = next(s for s in done.stdout.splitlines() if s.startswith("ERROR "))
    assert "CBWR이 꺼진" in line
