"""전자 density gradient 시험: 계수·어림 함수(노트 손 계산 값), 1D 다이오드 조립 스모크, 열평형 연속 단계 기록, MOSCAP 재현 스모크.

다이오드 입력은 tests/data/stage4b/n20-small.yaml(노드 257개)의 donor를 1e17로 바꾼 1단계 다이오드꼴이다. 손 계산 값은
src/opentcad/physics/density_gradient.md 식 5·7·9다. MOSCAP 스모크(tox 3 nm, N_A 1e17, 5점)는 tests/stage4b/test_dg_moscap.py의 드라이버를 쓴다.
"""

from __future__ import annotations

import importlib.util
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.physics.density_gradient import (
    CONTINUATION,
    SUBBANDS,
    coefficients,
    estimate_diode_low_bias,
    estimate_subband_shift,
    estimate_vth_shift,
)
from opentcad.physics.params import CONSTANTS
from opentcad.results import load_run
from opentcad.run import run_structure
from opentcad.structure import load_structure, validate_structure
from opentcad.verify.cards import CARDS, card_s1_5

ROOT = Path(__file__).resolve().parent.parent
N20_SMALL = ROOT / "tests" / "data" / "stage4b" / "n20-small.yaml"
MOSFET_OFF = ROOT / "examples" / "models" / "mos-L2p00-off.yaml"
DIODE_OFF = ROOT / "examples" / "models" / "diode-off.yaml"
DG = "density_gradient.electron"
II = "impact_ionization.vanoverstraeten"
BASE = ["poisson", "continuity", "srh", "mobility.constant"]
DEFAULTS = {"dg_gamma_n": 3.6, "dg_gamma_nox": 1.0, "dg_m_n": 1.0903, "dg_m_nox": 0.14, "dg_m_tunnel": 0.4, "dg_barrier_n": 3.15}


def _with_dg(path: Path):
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    data["physics"]["models"] = [*data["physics"]["models"], DG]
    return validate_structure(data, path.name)


# (a) 계수·어림 함수 -------------------------------------------------------------------------------------


def test_계수는_노트_식_5의_값이다():
    b_n, b_nox, x_np = coefficients(DEFAULTS)
    assert b_n == pytest.approx(4.1990252525e-16, rel=1e-9)
    assert b_nox == pytest.approx(9.0837246683e-16, rel=1e-9)
    assert x_np == pytest.approx(1.7400885675e-8, rel=1e-9)


def test_문턱_전압_이동_어림은_노트_식_7의_손_계산_값이다():
    assert estimate_vth_shift(_with_dg(MOSFET_OFF)) == pytest.approx(44.487e-3, rel=1e-4)  # Δψ_s 34.724 mV × 1.28116
    assert estimate_vth_shift(load_structure(MOSFET_OFF)) == pytest.approx(44.487e-3, rel=1e-4)  # Γ는 쓰지 않는다


def test_다이오드_낮은_바이어스_어림은_노트_식_9의_손_계산_값이다():
    assert estimate_diode_low_bias(_with_dg(DIODE_OFF)) == pytest.approx(0.04112, rel=1e-3)  # Λ_m = −2.129 mV


def test_다이오드_어림은_Gamma_n에_비례한다():
    data = yaml.safe_load(DIODE_OFF.read_text(encoding="utf-8"))
    data["physics"]["models"].append(DG)
    data["physics"]["params"]["Si"]["dg_gamma_n"] = 1.8
    assert estimate_diode_low_bias(validate_structure(data, "d.yaml")) == pytest.approx(0.04112 / 2, rel=1e-3)


def test_나노시트_부띠_어림은_노트_식_10을_상수와_입력에서_다시_계산한_값이다():
    hbar, m_0, q = CONSTANTS["hbar"].value, CONSTANTS["m_0"].value, CONSTANTS["q"].value
    m_l, m_t = 0.916, 0.19  # (100) Si Δ2: 종·횡 질량(식 10)
    assert (SUBBANDS[0][0], SUBBANDS[0][2]) == (m_l, m_t)
    thickness, width = 5e-7, 20e-7  # T 5 nm, W 20 nm(cm)
    term_t = hbar**2 * math.pi**2 / (2 * m_l * m_0 * (thickness * 1e-2) ** 2) / q
    term_w = hbar**2 * math.pi**2 / (2 * m_t * m_0 * (width * 1e-2) ** 2) / q
    assert estimate_subband_shift(thickness, width) == pytest.approx(term_t + term_w, rel=1e-12, abs=0.0)
    assert estimate_subband_shift(thickness, math.inf) == pytest.approx(term_t, rel=1e-12, abs=0.0)  # 두께 항만
    assert round(term_t * 1e3, 1) == 16.4 and round(term_w * 1e3, 1) == 5.0  # 노트 손 계산 16.4 + 5.0 meV
    assert round(estimate_subband_shift(thickness, width) * 1e3) == 21  # ≈ 21 meV
    assert estimate_subband_shift(thickness / 2, math.inf) == pytest.approx(4 * term_t, rel=1e-12, abs=0.0)  # 1/T²


# (a2) edge 부피 계수: 이산 Dirichlet 항등식(노트 식 2) ------------------------------------------------------

# 하위 프로세스에서 작은 소자 셋(1D·2D 균일 격자, 3D Kuhn 사면체 상자 메쉬 tiny-box-gaa)에 create_density_gradient를 부르고
# DEVSIM이 만든 edge 모델 EdgeNodeVolume·EdgeCouple·EdgeLength와 edge 끝 좌표를 읽는다(3D DEVSIM은 새 프로세스에서 돈다).
# 카탈로그 차원 검사(assemble.check)를 거치지 않고 조립 함수만 본다.
_IDENTITY_DRIVER = r'''
import json
from dataclasses import replace
from pathlib import Path
import sys
import numpy as np
import yaml
from opentcad.engine import load_devsim
from opentcad.physics import assemble, density_gradient, poisson
from opentcad.physics.assemble import DeviceSpec, RegionSpec, set_doping, set_parameters
from opentcad.physics.model_create import create_solution
from opentcad.run import device as run_device, extract
from opentcad.structure import load_structure, validate_structure

DG = "density_gradient.electron"
ds = load_devsim()


def grid(dimension):
    mesh = f"m{dimension}"
    if dimension == 1:
        ds.create_1d_mesh(mesh=mesh)
        ds.add_1d_mesh_line(mesh=mesh, pos=0.0, ps=1e-7, tag="l")
        ds.add_1d_mesh_line(mesh=mesh, pos=1e-6, ps=1e-7, tag="r")
        ds.add_1d_region(mesh=mesh, material="Si", region="si", tag1="l", tag2="r")
        for tag in ("l", "r"):  # 1D 메쉬는 양 끝 접촉이 있어야 한다(Λ 접촉 방정식은 만들지 않는다)
            ds.add_1d_contact(mesh=mesh, name=tag, tag=tag, material="metal")
    else:
        ds.create_2d_mesh(mesh=mesh)
        for axis, end, step in (("x", 1e-6, 1e-7), ("y", 5e-7, 5e-8)):
            ds.add_2d_mesh_line(mesh=mesh, dir=axis, pos=0.0, ps=step)
            ds.add_2d_mesh_line(mesh=mesh, dir=axis, pos=end, ps=step)
        ds.add_2d_region(mesh=mesh, material="Si", region="si")
    ds.finalize_mesh(mesh=mesh)
    ds.create_device(mesh=mesh, device="d")
    spec = DeviceSpec(device="d", dimension=dimension, models=("poisson", "continuity", "mobility.constant", DG),
                      regions=(RegionSpec("si", "Si"),), contacts=())
    n = len(ds.get_node_model_values(device="d", region="si", name="x"))
    set_doping(ds, "d", "si", [0.0] * n, [1e15] * n)
    set_parameters(ds, spec)
    volume = 1e-6 if dimension == 1 else 1e-6 * 5e-7
    return "d", (), volume


def box(path):
    structure = load_structure(Path(path))
    spec = run_device.structure_spec(structure)
    spec = replace(spec, models=(*spec.models, DG))
    info = run_device.build_device(ds, structure, spec, msh_path=Path(sys.argv[2]) / "box.msh")
    oxide = tuple(i.name for i in spec.interfaces if i.type == "semiconductor_insulator")
    si = next(r for r in structure.regions if r.name == "si")
    return info.device, oxide, float(np.prod([b - a for a, b in (si.x, si.y, si.z)]))


out = {}
for dimension in (1, 2, 3):
    ds.reset_devsim()
    try:
        device, oxide, volume = grid(dimension) if dimension < 3 else box(sys.argv[1])
        create_solution(ds, device, "si", "Potential")
        poisson.create_potential_only(ds, device, "si")
        before = float(np.sum(ds.get_node_model_values(device=device, region="si", name="NodeVolume")))
        density_gradient.create_density_gradient(ds, device, "si", oxide)
        # 해를 다시 넣어 모델을 다시 평가하게 한다(내장 NodeVolume이 edge 부피 모델 이름에 기대면 여기서 바뀐다)
        psi = ds.get_node_model_values(device=device, region="si", name="Potential")
        ds.set_node_values(device=device, region="si", name="Potential", values=list(psi))
        edge = lambda name: np.asarray(ds.get_edge_model_values(device=device, region="si", name=name)).tolist()
        steps = []
        for axis in "xyz"[:dimension]:
            ds.edge_from_node_model(device=device, region="si", node_model=axis)
            steps.append((np.asarray(edge(f"{axis}@n1")) - np.asarray(edge(f"{axis}@n0"))).tolist())
        nodes = np.asarray(ds.get_node_model_values(device=device, region="si", name="NodeVolume"))
        out[dimension] = {"dimension": ds.get_dimension(device=device), "volume": volume, "node_volume": float(nodes.sum()),
                          "node_volume_before": before,
                          "EdgeNodeVolume": edge(density_gradient.EDGE_VOLUME), "EdgeCouple": edge("EdgeCouple"),
                          "EdgeLength": edge("EdgeLength"), "steps": steps}
    except Exception as error:
        out[dimension] = {"error": f"{type(error).__name__}: {error}"}

# 런너 흐름(전위 전용 solve → DG 조립 → 연속 단계 첫 solve) 뒤 내장 NodeVolume. solve가 내장 모델을 다시 평가한다.
for path in json.loads(sys.argv[3]):
    ds.reset_devsim()
    try:
        data = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
        data["physics"]["models"] = [*data["physics"]["models"], DG]
        structure = validate_structure(data, Path(path).name)
        spec = run_device.structure_spec(structure)
        info = run_device.build_device(ds, structure, spec, msh_path=Path(sys.argv[2]) / f"flow-{Path(path).stem}.msh")
        volume = lambda: float(np.sum(ds.get_node_model_values(device=info.device, region="si", name="NodeVolume")))
        before = volume()
        s = structure.solver
        assemble.potential_only(ds, spec)
        ok = extract.dc_solve(ds, absolute_error=s.potential_absolute_error, relative_error=s.relative_error, maximum_iterations=50).converged
        assemble.quantum_potential_only(ds, spec)
        for region, values in assemble.continuation(spec)[0]["parameters"].items():
            for name, value in values.items():
                ds.set_parameter(device=info.device, region=region, name=name, value=value)
        ok = ok and extract.dc_solve(ds, absolute_error=s.potential_absolute_error, relative_error=s.relative_error, maximum_iterations=50).converged
        out[f"flow:{Path(path).name}"] = {"converged": ok, "before": before, "after": volume()}
    except Exception as error:
        out[f"flow:{Path(path).name}"] = {"error": f"{type(error).__name__}: {error}"}
print("RESULT " + json.dumps(out))
'''
FLOW_CASES = tuple(ROOT / "tests" / "data" / "stage5" / name for name in ("tiny2d-gmsh.yaml", "tiny3d.yaml"))  # DG를 더해 런너 흐름으로 푼다
BOX_GAA = ROOT / "tests" / "data" / "stage6" / "tiny-box-gaa.yaml"
GRADIENT = (1.0e5, -2.0e5, 3.0e5)  # 선형 f의 기울기(모든 방향 성분이 0이 아니다)


@pytest.fixture(scope="module")
def edge_volumes(tmp_path_factory) -> dict[int, dict]:
    folder = tmp_path_factory.mktemp("dg-identity")
    result = subprocess.run(
        [sys.executable, "-c", _IDENTITY_DRIVER, str(BOX_GAA), str(folder), json.dumps([str(p) for p in FLOW_CASES])],
        cwd=ROOT, capture_output=True, encoding="utf-8",
        env={**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}, stdin=subprocess.DEVNULL, timeout=300,
    )
    lines = [line for line in result.stdout.splitlines() if line.startswith("RESULT ")]
    assert result.returncode == 0 and lines, result.stdout + result.stderr
    return {(int(k) if k.isdigit() else k): v for k, v in json.loads(lines[0][len("RESULT "):]).items()}


def _case(edge_volumes, dimension: int) -> dict:
    case = edge_volumes[dimension]
    assert "error" not in case, case
    assert case["dimension"] == dimension
    return {k: np.asarray(v) for k, v in case.items()}


def _dirichlet_sum(case: dict, node_share: np.ndarray, dimension: int) -> float:
    """Σ_edge (두 끝 노드의 edge 부피 합)·(Δf/EdgeLength)², f = GRADIENT·r(식 2)."""
    delta = sum(g * step for g, step in zip(GRADIENT[:dimension], case["steps"], strict=True))
    return float(np.sum(2.0 * node_share * (delta / case["EdgeLength"]) ** 2))


@pytest.mark.parametrize("dimension", [1, 2, 3])
def test_edge_부피_모델은_선형_f의_Dirichlet_적분을_정확히_만들고_1_over_2d는_1_over_d배로_틀린다(edge_volumes, dimension):
    case = _case(edge_volumes, dimension)
    exact = float(np.dot(GRADIENT[:dimension], GRADIENT[:dimension])) * case["volume"]  # ∫|∇f|² dV
    assert np.all(case["EdgeCouple"] >= 0.0)
    assert _dirichlet_sum(case, case["EdgeNodeVolume"], dimension) == pytest.approx(exact, rel=1e-12, abs=0.0)
    box_share = case["EdgeCouple"] * case["EdgeLength"] / (2 * dimension)  # 등방 노드량의 box 부피 몫(대조)
    assert _dirichlet_sum(case, box_share, dimension) == pytest.approx(exact / dimension, rel=1e-12, abs=0.0)


@pytest.mark.parametrize("dimension", [1, 2, 3])
def test_box_부피_항등식은_기하_검사다(edge_volumes, dimension):
    """두 끝 노드의 Σ EC·EL/(2·dim) = Σ NodeVolume = 영역 부피. 메쉬 기하만 본다(edge 부피 계수의 근거가 아니다, 노트 식 2)."""
    case = _case(edge_volumes, dimension)
    box_shares = 2.0 * case["EdgeCouple"] * case["EdgeLength"] / (2 * dimension)  # edge마다 n0·n1 몫
    assert float(np.sum(box_shares)) == pytest.approx(float(case["node_volume"]), rel=1e-12, abs=0.0)
    assert float(case["node_volume"]) == pytest.approx(float(case["volume"]), rel=1e-12, abs=0.0)


@pytest.mark.parametrize("dimension", [1, 2, 3])
def test_DG_조립은_내장_NodeVolume을_바꾸지_않는다(edge_volumes, dimension):
    """DEVSIM 내장 NodeVolume은 내장 edge 모델 EdgeNodeVolume(EC·EL/(2·dim))에 기단다. DG edge 부피는 다른 이름이어야 한다(노트 식 2)."""
    from opentcad.physics import density_gradient

    case = _case(edge_volumes, dimension)
    assert float(case["node_volume"]) == pytest.approx(float(case["node_volume_before"]), rel=1e-12, abs=0.0)
    assert density_gradient.EDGE_VOLUME != "EdgeNodeVolume"  # 1D는 값이 같아 NodeVolume 대조로 드러나지 않는다


@pytest.mark.parametrize("path", FLOW_CASES, ids=lambda p: p.name)
def test_DG_연속_단계_solve뒤에도_내장_NodeVolume이_그대로다(edge_volumes, path):
    """solve가 내장 NodeVolume을 다시 평가한다. 내장 EdgeNodeVolume을 다시 정의하면 여기서 dim배(2D ×2, 3D ×3)가 된다."""
    case = edge_volumes[f"flow:{path.name}"]
    assert "error" not in case and case["converged"] is True, case
    assert case["after"] == pytest.approx(case["before"], rel=1e-12, abs=0.0)


@pytest.mark.parametrize("dimension", [1, 2, 3])
def test_edge_부피_계수는_모든_차원_0p5다(edge_volumes, dimension):
    from opentcad.physics import density_gradient

    assert density_gradient.EDGE_VOLUME_COEFFICIENT == "0.5"  # 1D 문자열 바이트 그대로
    case = _case(edge_volumes, dimension)
    assert np.allclose(case["EdgeNodeVolume"], 0.5 * case["EdgeCouple"] * case["EdgeLength"], rtol=1e-15, atol=0.0)


# (b) 1D 다이오드 조립 스모크 ------------------------------------------------------------------------------


def _data(models: list[str], sweep_to: str = "0.6 V", step: str = "0.1 V") -> dict:
    data = yaml.safe_load(N20_SMALL.read_text(encoding="utf-8"))
    data["physics"]["models"] = models
    data["doping"][1]["conc"] = 1e17
    data["solve"] = [{"name": "forward", "sweep": {"contact": "anode", "from": "0 V", "to": sweep_to, "step": step}}]
    return data


def _run(tmp_path_factory, name: str, data: dict) -> Path:
    structure = validate_structure(data, "n20-small.yaml")
    return run_structure(structure, tmp_path_factory.mktemp(name) / "run", source_text="", threads=1)


@pytest.fixture(scope="module")
def forward(tmp_path_factory):
    return _run(tmp_path_factory, "dg-fwd-off", _data(BASE)), _run(tmp_path_factory, "dg-fwd-on", _data([*BASE, DG]))


def _equilibrium_attempts(path: Path) -> list[tuple[str, float, bool]]:
    log = load_run(path).solver_log()
    return [(str(log["contact"][i]), float(log["bias"][i]), bool(log["converged"][i]))
            for i in range(len(log["sweep"])) if log["sweep"][i] == "equilibrium" and log["region"][i] == ""]


def test_다이오드_켬_순방향_0p3에서_0p6V_전류가_끈_것과_1퍼센트_안이다(forward):
    off, on = (load_run(path).sweeps["forward"] for path in forward)
    assert off.status == on.status == "ok" and len(off.columns["point"]) == 7
    k = (off.columns["V_anode"] >= 0.3 - 1e-9) & (off.columns["V_anode"] <= 0.6 + 1e-9)
    error = np.abs(on.columns["I_anode"][k] - off.columns["I_anode"][k]) / np.abs(off.columns["I_anode"][k])
    assert k.sum() == 4 and error.max() <= 0.01, error
    low = (on.columns["I_anode"][1] - off.columns["I_anode"][1]) / off.columns["I_anode"][1]  # 0.1 V: 식 9 어림(4.1%)과 같은 자릿수
    assert 0.01 < low < 0.1, low


def test_다이오드_켬_열평형_전류가_0이고_계면이_없어_Lambda가_공핍층에서_음수다(forward):
    run = load_run(forward[1])
    card = card_s1_5(run)  # DG 평형 SRH(식 8)
    assert run.meta["status"] == "ok" and card.passed is True and card.value <= CARDS["S1-5"][1], card.value
    le = run.fields("forward", 0).node["si"]["Le"]
    assert le.min() == pytest.approx(-2.1e-3, rel=0.1) and le.max() < 1e-4  # 식 9: Λ_m ≈ −2.13 mV
    assert "Le" not in load_run(forward[0]).fields("forward", 0).node["si"]  # 끈 실행의 필드 키는 그대로


def test_연속_단계가_solver_log에_순서대로_남고_끈_실행은_열평형_두_시도다(forward):
    on = _equilibrium_attempts(forward[1])
    assert on[0] == ("", 0.0, True) and on[-1] == ("", 0.0, True)
    assert on[1:-1] == [("density_gradient", factor, True) for factor in CONTINUATION]
    assert _equilibrium_attempts(forward[0]) == [("", 0.0, True), ("", 0.0, True)]


def test_srh_끔은_DG에서도_모든_점에서_USRH가_0이다(tmp_path_factory):
    path = _run(tmp_path_factory, "dg-nosrh", _data(["poisson", "continuity", "mobility.constant", DG], "0.2 V"))
    run = load_run(path)
    assert run.meta["status"] == "ok"
    for k in run.sweeps["forward"].columns["point"]:
        assert np.all(run.fields("forward", int(k)).node["si"]["USRH"] == 0.0), k


def test_II와_함께_켠_열평형이_수렴하고_열평형_전류가_0이다(tmp_path_factory):
    run = load_run(_run(tmp_path_factory, "dg-ii", _data([*BASE, II, DG], "0.1 V")))
    assert run.meta["status"] == "ok" and run.sweeps["forward"].status == "ok"
    card = card_s1_5(run)
    assert card.passed is True and card.value <= CARDS["S1-5"][1], card.value


# (c) MOSCAP 재현 스모크 ---------------------------------------------------------------------------------


def test_MOSCAP_스모크_tox_3nm_1e17_5점이_원본과_같다(tmp_path):
    spec = importlib.util.spec_from_file_location("dg_moscap", ROOT / "tests" / "stage4b" / "test_dg_moscap.py")
    moscap = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(moscap)
    from _devsim_src import dg_src

    src = dg_src()
    assert src is not None, "devsim_density_gradient 58bc1bb 소스를 찾지 못했다(네트워크 또는 캐시 확인)"
    worst = moscap.compare(moscap.run_pair(tmp_path, src, 3.0, (-1e17,), -0.6))
    assert worst["points"] == 5, worst
    assert worst["psi"] <= moscap.TOL and worst["le"] <= moscap.TOL and worst["n_rel"] <= moscap.TOL, worst
