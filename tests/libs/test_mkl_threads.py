"""MKL 스레드 수와 결과 재현성, 1D 다이오드 실행 시간.

DEVSIM 2.12.0은 Windows에서 mkl_pardiso(MKL 직접 솔버)를 쓴다. MKL 스레드 수(MKL_NUM_THREADS)는
프로세스가 MKL을 불러올 때 정해지므로 하위 프로세스로 따로 돌려 비교한다.
필요한 곳: BRIEF '정한 것 > 수학 라이브러리', 결과 재현성(검증 카드·참조 솔버 비교가 실행 환경에
흔들리지 않아야 한다), 배치 실행의 병렬화 판단.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.slow

HERE = Path(__file__).parent

SCRIPT = r"""
import contextlib, io, json, sys, time
sys.path.insert(0, sys.argv[1])
from opentcad.engine import load_devsim
ds = load_devsim()
import _cases as C
out = {"direct_solver": ds.get_parameter(name="info")["direct_solver"]}
with contextlib.redirect_stdout(io.StringIO()):
    t = time.perf_counter()
    dev = C.diode_1d(ds)
    C.equilibrium(ds, dev)
    iv = []
    for k in range(1, 11):
        C.set_bias(ds, dev, "anode", 0.05 * k)
        assert C.solve_dc(ds, C.DD_TOL)["converged"]
        iv.append(sum(C.contact_currents(ds, dev, "anode")))
    out["t_1d"] = time.perf_counter() - t
    out["iv_1d"] = iv
    out["pot_1d"] = C.node_array(ds, dev.device, "si", "Potential").tolist()
    ds.reset_devsim()
    t = time.perf_counter()
    dev = C.mos_2d(ds)
    C.equilibrium(ds, dev, C.MOS_POTENTIAL_TOL, C.MOS_DD_TOL)
    C.set_bias(ds, dev, "gate", 1.0)
    assert C.solve_dc(ds, C.MOS_DD_TOL)["converged"]
    out["t_2d"] = time.perf_counter() - t
    out["n_2d"] = C.node_array(ds, dev.device, "silicon", "Electrons").tolist()
print("RESULT " + json.dumps(out))
"""


def _run(threads: int) -> dict:
    env = dict(os.environ, MKL_NUM_THREADS=str(threads), OMP_NUM_THREADS=str(threads))
    p = subprocess.run([sys.executable, "-c", SCRIPT, str(HERE)], env=env, capture_output=True, text=True, timeout=600,
                       stdin=subprocess.DEVNULL)
    assert p.returncode == 0, p.stderr[-3000:]
    line = [s for s in p.stdout.splitlines() if s.startswith("RESULT ")][-1]
    return json.loads(line[len("RESULT "):])


def test_mkl_threads_do_not_change_results():
    """MKL_NUM_THREADS=1과 4에서 1D I–V·전위, 2D 전자 농도가 (거의) 같고, 1D 다이오드 풀이가 빠르다."""
    one, four = _run(1), _run(4)
    iv1, iv4 = np.array(one["iv_1d"]), np.array(four["iv_1d"])
    pot1, pot4 = np.array(one["pot_1d"]), np.array(four["pot_1d"])
    n1, n4 = np.array(one["n_2d"]), np.array(four["n_2d"])
    print(
        f"solver {one['direct_solver']}; cpu {os.cpu_count()}; "
        f"1D time 1t {one['t_1d']:.3f}s / 4t {four['t_1d']:.3f}s; 2D time 1t {one['t_2d']:.3f}s / 4t {four['t_2d']:.3f}s; "
        f"bitwise equal: iv {np.array_equal(iv1, iv4)}, pot {np.array_equal(pot1, pot4)}, n2d {np.array_equal(n1, n4)}; "
        f"max rel diff: iv {np.max(np.abs(iv1 - iv4) / np.abs(iv1)):.2e}, n2d {np.max(np.abs(n1 - n4) / n1):.2e}"
    )
    # 1D 전류 잡음 바닥(약 1e-9 A/cm^2) 위의 점은 상대 1e-9 안에서 같아야 한다.
    big = np.abs(iv1) > 1e-6
    assert np.allclose(iv4[big], iv1[big], rtol=1e-9)
    assert np.allclose(iv4, iv1, rtol=0, atol=1e-9)
    assert np.allclose(pot4, pot1, rtol=0, atol=1e-12)
    assert np.allclose(n4, n1, rtol=1e-9)
    assert one["t_1d"] < 10 and four["t_1d"] < 10
