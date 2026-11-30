"""3D·2D Gmsh 실행: 사면체 메쉬 조립과 기하 검사, 3D 단자 전류(A)·W·좌표, I_3D = W·I_2D(Kuhn 분할의 회귀 시험).

tests/data/stage5/tiny3d.yaml과 tiny2d-gmsh.yaml(같은 단면)을 하위 프로세스(``python -m opentcad.cli run``)로 푼다.
3D는 MKL CBWR을 MKL 계산 전에 켜야 해서 새 프로세스가 필요하다. 원래 스윕(77점)은 3D에서 약 80 s라
기본 묶음에는 무겁다. 그래서 두 파일을 읽어 solve만 같은 짧은 선형 스윕 하나로 바꾼 사본을 돈다.
상자·도핑·전극·메쉬 선·z 폭·층은 원래 파일 그대로다.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.results import extraction, load_run
from opentcad.run.device import check_contact_measure, check_region_geometry
from opentcad.structure import axis_nodes, load_structure
from opentcad.verify.compare import FLOOR_FACTOR

ROOT = Path(__file__).resolve().parents[1]
STAGE5 = ROOT / "tests" / "data" / "stage5"
TINY3D = STAGE5 / "tiny3d.yaml"
TINY2D = STAGE5 / "tiny2d-gmsh.yaml"
# 짧은 선형 스윕: V_d = 0.05 V에서 V_g 0 → 1.2 V, 0.4 V 걸음(점 0 열평형, 점 1 고정 바이어스, 점 2–4)
SHORT_SOLVE = [{"name": "lin", "bias": {"drain": "0.05 V"},
                "sweep": {"contact": "gate", "from": "0 V", "to": "1.2 V", "step": "0.4 V"}}]
TERMINALS = ("source", "drain", "body")
REL_TOL = 1e-6  # |I_3D − W·I_2D| / |W·I_2D|(계획 실측 1.5e-10)
EXIT_OK, EXIT_CARD = 0, 4


def _short_copy(source: Path, directory: Path) -> Path:
    data = yaml.safe_load(source.read_text(encoding="utf-8"))
    data["solve"] = SHORT_SOLVE
    path = directory / source.name
    path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return path


def _start_sim(yaml_path: Path, out: Path, threads: int = 1) -> subprocess.Popen:
    """하위 프로세스를 시작만 한다. 여러 실행을 동시에 띄운 뒤 ``_finish``로 차례로 거둔다."""
    env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
    return subprocess.Popen(
        [sys.executable, "-m", "opentcad.cli", "run", str(yaml_path), "--out", str(out), "--threads", str(threads)],
        cwd=ROOT, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, encoding="utf-8",
        stdin=subprocess.DEVNULL,
    )


def _finish(process: subprocess.Popen, timeout: float | None = None) -> subprocess.CompletedProcess:
    try:
        stdout, stderr = process.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        process.kill()
        process.communicate()
        raise
    return subprocess.CompletedProcess(process.args, process.returncode, stdout, stderr)


@pytest.fixture(scope="module")
def runs(tmp_path_factory) -> dict[str, tuple[subprocess.CompletedProcess, Path]]:
    inputs = tmp_path_factory.mktemp("stage5-inputs")
    paths = {key: _short_copy(source, inputs) for key, source in (("3d", TINY3D), ("2d", TINY2D))}
    processes = {key: _start_sim(path, tmp_path_factory.mktemp(f"run-{key}")) for key, path in paths.items()}
    out = {}
    for key, path in paths.items():
        result = _finish(processes[key])
        name = yaml.safe_load(path.read_text(encoding="utf-8"))["name"]
        folder = Path(result.stdout.split(" -> ")[1].splitlines()[0]) if " -> " in result.stdout else None
        out[key] = (result, folder)
        assert folder is not None and folder.name == name, result.stdout + result.stderr
    return out


def _check_exit(result: subprocess.CompletedProcess, folder: Path) -> None:
    """종료 코드는 verify.json 카드가 정한 값이다. 실패 카드는 짧은 스윕에서 값을 구하지 못한 카드뿐이다(값이 있는 실패 없음)."""
    meta = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    assert meta["status"] == "ok"
    cards = json.loads((folder / "verify.json").read_text(encoding="utf-8"))["cards"]
    failed = [c for c in cards if c["passed"] is False and c["severity"] != "warning"]
    assert result.returncode == (EXIT_CARD if failed else EXIT_OK), result.stdout + result.stderr
    assert all(c["value"] is None for c in failed), failed
    s3_3 = next(c for c in cards if c["id"] == "S3-3")
    assert s3_3["passed"] is True and s3_3["unit"] == meta["units"]["terminal_current"]


def test_3d_run_json_units_width_and_mesh(runs):
    result, folder = runs["3d"]
    _check_exit(result, folder)
    structure = load_structure(TINY3D)
    meta = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    assert meta["dimension"] == 3
    assert meta["units"]["terminal_current"] == "A"
    assert meta["device"]["W"] == structure.z.width == pytest.approx(0.2e-4, rel=1e-12)
    assert meta["parallel"]["mkl_cbwr"] == "AUTO,STRICT"
    assert meta["solver_settings"]["mesher"] == "gmsh" and meta["solver_settings"]["mesh"] == "base"
    assert (folder / "mesh.msh").is_file()
    run = load_run(folder)
    nodes = axis_nodes(structure)
    z_nodes = structure.z.n_layers + 1
    for region in run.mesh.regions.values():
        assert region.coords.shape[1] == 3 and region.elements.shape[1] == 4
        assert region.elements.min() >= 0 and region.elements.max() < len(region.coords)
    si = run.mesh.regions["si"]
    assert len(si.coords) == len(nodes["x"]) * int(np.count_nonzero(nodes["y"] >= 0.0)) * z_nodes
    assert np.unique(si.coords[:, 2]).size == z_nodes
    assert si.coords[:, 2].max() == pytest.approx(structure.z.width, rel=1e-12)


def test_3d_current_is_width_times_2d(runs):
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


def test_2d_gmsh_run_json(runs):
    result, folder = runs["2d"]
    _check_exit(result, folder)
    meta = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    assert meta["dimension"] == 2
    assert meta["solver_settings"]["mesher"] == "gmsh"
    assert meta["units"]["terminal_current"] == "A/cm" and meta["device"]["W"] == 1.0
    assert "mkl_cbwr" not in meta["parallel"]
    assert (folder / "mesh.msh").is_file()
    run = load_run(folder)
    for region in run.mesh.regions.values():
        assert region.coords.shape[1] == 2 and region.elements.shape[1] == 3


def test_check_gmsh_rejects_wrong_box_volume():
    """식 (3)의 비가 1이 아니면(사면체 분할 오류의 실측 4/3) 위치·값을 담은 RuntimeError다."""
    volume = np.full(6, 1e-18 / 6)
    check_region_geometry("si", volume, np.zeros(4), 1e-18)
    with pytest.raises(RuntimeError, match=r"영역 'si'의 box 부피 합이 상자 부피와 다르다\(비 1\.3333.*gmsh_mesh\.md 식 3"):
        check_region_geometry("si", volume * 4 / 3, np.zeros(4), 1e-18)
    with pytest.raises(RuntimeError, match="영역 'ox'에 음수 EdgeCouple"):
        check_region_geometry("ox", volume, np.array([1e-12, -1e-15]), 1e-18)
    check_contact_measure("drain", 0.4e-4 * 0.2e-4, 0.4e-4 * 0.2e-4)
    with pytest.raises(RuntimeError, match="전극 'drain'의 ContactSurfaceArea 합"):
        check_contact_measure("drain", 2 * 0.4e-4 * 0.2e-4, 0.4e-4 * 0.2e-4)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
def test_check_gmsh_rejects_non_finite(bad):
    """NaN·inf는 'min < 0'을 통과하므로 유한성을 먼저 본다: EdgeCouple·NodeVolume·전극 측도 모두 RuntimeError(위치·값)."""
    volume = np.full(6, 1e-18 / 6)
    with pytest.raises(RuntimeError, match="영역 'si'.*EdgeCouple.*유한.*gmsh_mesh\\.md 식 3"):
        check_region_geometry("si", volume, np.array([1e-12, bad, 2e-12]), 1e-18)
    with pytest.raises(RuntimeError, match="영역 'si'"):
        check_region_geometry("si", np.array([bad, *volume[1:]]), np.zeros(4), 1e-18)
    with pytest.raises(RuntimeError, match="전극 'drain'"):
        check_contact_measure("drain", bad, 0.4e-4 * 0.2e-4)
