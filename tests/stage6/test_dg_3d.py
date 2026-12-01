"""density gradient 3D 확인(계획 할 일 9 (d)): 늘이기 3D DG 대 같은 단면 2D Gmsh DG × W.

tests/data/stage6/tiny3d-dg.yaml(tests/data/stage5/tiny3d.yaml에 DG)과 tiny2d-dg.yaml(같은 단면 2D Gmsh에 DG)을 하위 프로세스
(``python -m opentcad.cli run``)로 함께 푼다. 두 쪽 모두 edge 부피 계수 0.5 그대로다(덮어쓰기 없음, density_gradient.md 식 2).
z 방향으로 균일한 3D는 2D 해를 z로 늘인 것이므로 3D 조립(AtOx, SurfaceArea/NodeVolume, 계수 적용)이 2D 경로와 같다면
점마다 I_3D = W·I_2D(§0.4 잡음 바닥 제외)이고 같은 (x, y) 열의 Λ_n(`Le`)이 z로 같다. 3D 실행은 약 30 s, 최고 약 1.9 GiB(실측).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from test_run_3d import REL_TOL, TERMINALS, _check_exit, _finish, _start_sim

from opentcad.physics.density_gradient import CONTINUATION, CONTINUATION_LABEL
from opentcad.results import extraction, load_run
from opentcad.verify.cards_width import _column_spread
from opentcad.verify.compare import FLOOR_FACTOR

pytestmark = pytest.mark.slow

ROOT = Path(__file__).resolve().parents[2]
STAGE6 = ROOT / "tests" / "data" / "stage6"
TINY3D_DG = STAGE6 / "tiny3d-dg.yaml"
TINY2D_DG = STAGE6 / "tiny2d-dg.yaml"
LE_Z_TOL = 1e-9  # V, 같은 (x, y) 열의 Le max − min
TIMEOUT = 1200  # s, 3D 실측 약 30 s


@pytest.fixture(scope="module")
def runs(tmp_path_factory) -> dict[str, tuple]:
    processes = {key: _start_sim(path, tmp_path_factory.mktemp(f"dg-{key}")) for key, path in (("3d", TINY3D_DG), ("2d", TINY2D_DG))}
    out = {}
    for key, process in processes.items():
        result = _finish(process, timeout=TIMEOUT)
        assert " -> " in result.stdout, result.stdout + result.stderr
        out[key] = (result, Path(result.stdout.split(" -> ")[1].splitlines()[0]))
    return out


@pytest.mark.parametrize("key", ["3d", "2d"])
def test_종료_코드와_DG_연속_단계가_모두_수렴한다(runs, key):
    result, folder = runs[key]
    _check_exit(result, folder)
    log = load_run(folder).solver_log()
    steps = [(float(log["bias"][i]), bool(log["converged"][i])) for i in range(len(log["sweep"]))
             if log["sweep"][i] == "equilibrium" and log["contact"][i] == CONTINUATION_LABEL and log["region"][i] == ""]
    assert steps == [(factor, True) for factor in CONTINUATION]


def test_3D_DG_전류는_같은_단면_2D_DG_전류의_W배다(runs):
    """점마다·전극마다 |I_3D − W·I_2D| ≤ 1e-6 |W·I_2D|. §0.4 잡음 바닥(1000 × max(I_floor))보다 작은 점은 뺀다."""
    run3, run2 = load_run(runs["3d"][1]), load_run(runs["2d"][1])
    width = run3.device["W"]
    floor = FLOOR_FACTOR * max(extraction.noise_floor(run3), width * extraction.noise_floor(run2))
    compared = {c: 0 for c in TERMINALS}
    for name, sweep in run3.sweeps.items():
        a, b = sweep.columns, run2.sweeps[name].columns
        assert np.array_equal(a["point"], b["point"])
        for c in TERMINALS:
            expected = width * b[f"I_{c}"]
            keep = np.abs(expected) >= floor
            compared[c] += int(keep.sum())
            rel = np.abs(a[f"I_{c}"][keep] - expected[keep]) / np.abs(expected[keep])
            assert rel.max(initial=0.0) <= REL_TOL, (name, c, rel)
    assert compared["source"] > 0 and compared["drain"] > 0, compared


def test_3D_Lambda는_같은_xy_열에서_z로_같고_계면에서_양수다(runs):
    run = load_run(runs["3d"][1])
    coords = run.mesh.regions["si"].coords
    checked = 0
    for decl in run.meta["sweeps"]:
        for point in decl["field_points"]:
            le = run.fields(decl["name"], int(point)).node["si"]["Le"]
            spread, where = _column_spread(coords, le, relative=False)
            assert spread <= LE_Z_TOL, (decl["name"], point, spread, where)
            assert le.max() > 0.0  # 식 1: 산화막 계면 노드는 Λ_n > 0
            checked += 1
    assert checked > 0
