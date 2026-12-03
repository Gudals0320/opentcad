"""2D density gradient + 충돌 이온화(tests/data/stage6/dg-ii-2d.yaml)를 V_g 0 → 1.2 V(0.2 V 걸음)로 늘려 `sim run` 하위 프로세스로 푼다.

두 모델이 내장 EdgeNodeVolume을 함께 쓰고 DG 항은 dim × 그 부피로 적분한다(src/opentcad/physics/density_gradient.md 식 2).
종료 코드 0, 열평형 연속 단계 전부와 스윕의 모든 점이 수렴해야 한다.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.physics.density_gradient import CONTINUATION, CONTINUATION_LABEL
from opentcad.pipeline import EXIT_OK
from opentcad.results import load_run

pytestmark = pytest.mark.slow

REPO = Path(__file__).resolve().parents[2]
DG_II_2D = REPO / "tests" / "data" / "stage6" / "dg-ii-2d.yaml"
GATE_TO, GATE_STEP = 1.2, 0.2  # V


def test_2D_DG와_충돌_이온화_idvg_0에서_1p2V가_모든_점에서_수렴한다(tmp_path):
    data = yaml.safe_load(DG_II_2D.read_text(encoding="utf-8"))
    (solve,) = data["solve"]
    solve["sweep"].update({"from": "0 V", "to": f"{GATE_TO} V", "step": f"{GATE_STEP} V"})
    source = tmp_path / "dg-ii-2d-1p2.yaml"
    source.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
    proc = subprocess.run(
        [sys.executable, "-m", "opentcad.cli", "run", str(source), "--out", str(tmp_path / "out"), "--threads", "1"],
        cwd=REPO, env={**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"},
        stdin=subprocess.DEVNULL, capture_output=True, encoding="utf-8", timeout=900,
    )
    output = proc.stdout[-3000:] + proc.stderr[-3000:]
    assert proc.returncode == EXIT_OK, output

    run = load_run(tmp_path / "out" / data["name"])
    sweep = run.sweeps[solve["name"]]
    grid = np.arange(round(GATE_TO / GATE_STEP) + 1) * GATE_STEP  # 0, 0.2, ..., 1.2 V
    assert run.meta["status"] == "ok" and sweep.status == "ok", output
    # 점 0은 모든 접촉 0 V 열평형이고(drain 고정 바이어스), 점 1부터 V_d = 0.05 V에서 V_g 격자를 매 점 수렴해 기록한다.
    gate = sweep.columns["V_gate"][1:]
    assert len(gate) == len(grid) and np.allclose(gate, grid, rtol=0.0, atol=1e-12), sweep.columns["V_gate"]

    log = run.solver_log()
    steps = [bool(log["converged"][i]) for i in range(len(log["sweep"]))
             if log["sweep"][i] == "equilibrium" and log["contact"][i] == CONTINUATION_LABEL and log["region"][i] == ""]
    assert steps == [True] * len(CONTINUATION), steps
