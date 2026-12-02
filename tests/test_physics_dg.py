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
    assert estimate_subband_shift(thickness / 2, math.inf) == pytest.approx(4 * term_t, rel=1e-12, abs=0.0)  # 1/T²


# (a2) edge 부피 계수: 이산 Dirichlet 항등식(노트 식 2) ------------------------------------------------------

# 하위 프로세스에서 작은 소자 셋(1D·2D 균일 격자, 3D Kuhn 사면체 상자 메쉬 tiny-box-gaa)에 create_density_gradient를 부르고
# 내장 edge 모델 EdgeNodeVolume·EdgeCouple·EdgeLength, edge 끝 좌표, 영역 파라미터 edge_node0·1_volume_model을 읽는다(3D DEVSIM은 새 프로세스에서 돈다).
# DG 노드 몫은 dim × 내장 EdgeNodeVolume이다(노트 식 2). 카탈로그 차원 검사(assemble.check)를 거치지 않고 조립 함수만 본다.
# 끝으로 dg-ii-2d(2D DG + 충돌 이온화)를 런너 흐름(전위 전용 → DG 연속 단계 → 드리프트-확산)으로 조립·solve한 뒤 같은 값을 읽는다.
_IDENTITY_DRIVER = r'''
import json
from dataclasses import replace
from pathlib import Path
import sys
import numpy as np
import yaml
from opentcad.engine import load_devsim, set_precision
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


def parameters(device):
    return [ds.get_parameter(device=device, region="si", name=f"edge_node{node}_volume_model") for node in (0, 1)]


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
                          "node_volume_before": before, "parameters": parameters(device),
                          "EdgeNodeVolume": edge("EdgeNodeVolume"), "EdgeCouple": edge("EdgeCouple"),
                          "EdgeLength": edge("EdgeLength"), "steps": steps}
        # 선형 ln n: Le = 0에서 Potential = V_t·g·(r − r_min)이면 ln n = ψ/V_t + 상수(노트 식 6)의 기울기가 g다. 조립된 del_log_n2를 읽는다.
        names = ("V_t", "ElectronCharge", "dg_gamma_n", "dg_m_n")
        values = {name: ds.get_parameter(device=device, region="si", name=name) for name in names}
        coords = [np.asarray(ds.get_node_model_values(device=device, region="si", name=axis)) for axis in "xyz"[:dimension]]
        psi = values["V_t"] * sum(g * (c - c.min()) for g, c in zip(json.loads(sys.argv[5]), coords))
        ds.set_node_values(device=device, region="si", name="Potential", values=psi.tolist())
        out[dimension].update({"dg_parameters": values, "del_log_n2": edge("del_log_n2")})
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

# dg-ii-2d: 런너 _equilibrate와 같은 순서(전위 전용 solve → DG 조립 → 연속 단계 전부 → 드리프트-확산 조립(충돌 이온화 포함) → solve)
ds.reset_devsim()
set_precision(ds, True)  # 런너와 같은 extended 정밀도
try:
    structure = load_structure(Path(sys.argv[4]))
    spec = run_device.structure_spec(structure)
    info = run_device.build_device(ds, structure, spec, msh_path=Path(sys.argv[2]) / "dg-ii.msh")
    s = structure.solver
    solve = lambda error: extract.dc_solve(ds, absolute_error=error, relative_error=s.relative_error, maximum_iterations=50).converged
    assemble.potential_only(ds, spec)
    ok = [solve(s.potential_absolute_error)]
    assemble.quantum_potential_only(ds, spec)
    for step in assemble.continuation(spec):
        for region, values in step["parameters"].items():
            for name, value in values.items():
                ds.set_parameter(device=info.device, region=region, name=name, value=value)
        ok.append(solve(s.absolute_error))
    assemble.drift_diffusion(ds, spec)
    ok.append(solve(s.absolute_error))
    edge = lambda name: np.asarray(ds.get_edge_model_values(device=info.device, region="si", name=name)).tolist()
    steps = []
    for axis in "xy":
        ds.edge_from_node_model(device=info.device, region="si", node_model=axis)
        steps.append((np.asarray(edge(f"{axis}@n1")) - np.asarray(edge(f"{axis}@n0"))).tolist())
    si = next(r for r in structure.regions if r.name == "si")
    out["dg-ii"] = {"converged": ok, "dimension": ds.get_dimension(device=info.device),
                    "volume": float(np.prod([b - a for a, b in (si.x, si.y)])), "parameters": parameters(info.device),
                    "EdgeNodeVolume": edge("EdgeNodeVolume"), "EdgeCouple": edge("EdgeCouple"), "EdgeLength": edge("EdgeLength"),
                    "steps": steps}
except Exception as error:
    out["dg-ii"] = {"error": f"{type(error).__name__}: {error}"}
print("RESULT " + json.dumps(out))
'''
FLOW_CASES = tuple(ROOT / "tests" / "data" / "stage5" / name for name in ("tiny2d-gmsh.yaml", "tiny3d.yaml"))  # DG를 더해 런너 흐름으로 푼다
BOX_GAA = ROOT / "tests" / "data" / "stage6" / "tiny-box-gaa.yaml"
DG_II_2D = ROOT / "tests" / "data" / "stage6" / "dg-ii-2d.yaml"
BUILTIN = "EdgeNodeVolume"  # DEVSIM 내장 edge 모델 이름(EC·EL/(2·dim))
GRADIENT = (1.0e5, -2.0e5, 3.0e5)  # 선형 f의 기울기(모든 방향 성분이 0이 아니다)


@pytest.fixture(scope="module")
def edge_volumes(tmp_path_factory) -> dict[int, dict]:
    folder = tmp_path_factory.mktemp("dg-identity")
    result = subprocess.run(
        [sys.executable, "-c", _IDENTITY_DRIVER, str(BOX_GAA), str(folder), json.dumps([str(p) for p in FLOW_CASES]), str(DG_II_2D),
         json.dumps(GRADIENT)],
        cwd=ROOT, capture_output=True, encoding="utf-8",
        env={**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}, stdin=subprocess.DEVNULL, timeout=300,
    )
    lines = [line for line in result.stdout.splitlines() if line.startswith("RESULT ")]
    assert result.returncode == 0 and lines, result.stdout + result.stderr
    return {(int(k) if k.isdigit() else k): v for k, v in json.loads(lines[0][len("RESULT "):]).items()}


def _case(edge_volumes, dimension: int, key: int | str | None = None) -> dict:
    case = edge_volumes[dimension if key is None else key]
    assert "error" not in case, case
    assert case["dimension"] == dimension
    return {k: np.asarray(v) for k, v in case.items()}


def _dirichlet_sum(case: dict, node_share: np.ndarray, dimension: int) -> float:
    """Σ_edge (두 끝 노드의 edge 부피 합)·(Δf/EdgeLength)², f = GRADIENT·r(식 2)."""
    delta = sum(g * step for g, step in zip(GRADIENT[:dimension], case["steps"], strict=True))
    return float(np.sum(2.0 * node_share * (delta / case["EdgeLength"]) ** 2))


def _identity(case: dict, dimension: int) -> None:
    """DG 노드 몫 dim × 내장 EdgeNodeVolume의 Dirichlet 합 = |g|²·부피, 내장 몫만 쓰면 1/dim배(노트 식 2)."""
    exact = float(np.dot(GRADIENT[:dimension], GRADIENT[:dimension])) * case["volume"]  # ∫|∇f|² dV
    assert np.all(case["EdgeCouple"] >= 0.0)
    assert _dirichlet_sum(case, dimension * case["EdgeNodeVolume"], dimension) == pytest.approx(exact, rel=1e-12, abs=0.0)
    assert _dirichlet_sum(case, case["EdgeNodeVolume"], dimension) == pytest.approx(exact / dimension, rel=1e-12, abs=0.0)


@pytest.mark.parametrize("dimension", [1, 2, 3])
def test_dim_곱하기_내장_EdgeNodeVolume은_선형_f의_Dirichlet_적분을_정확히_만들고_내장_몫만은_1_over_d배다(edge_volumes, dimension):
    _identity(_case(edge_volumes, dimension), dimension)


@pytest.mark.parametrize("dimension", [1, 2, 3])
def test_조립한_del_log_n2는_선형_ln_n에서_dim_곱하기_4분의_1_b_기울기_제곱이고_적분은_4분의_1_b_g제곱_V다(edge_volumes, dimension):
    """조립된 edge 부피 적분 대상 del_log_n2 = dim·¼·b_n·(g·Δr/EdgeLength)²(노트 식 2)이고, 내장 EdgeNodeVolume으로 적분한
    Σ_edge 2·EdgeNodeVolume·del_log_n2 = ¼·b_n·|g|²·V다(식 1의 ½|∇ln n|² 항에 b_n/2를 곱한 값). dim을 빼면 둘 다 1/dim배가 된다."""
    case = _case(edge_volumes, dimension)
    p = edge_volumes[dimension]["dg_parameters"]
    hbar, m_0 = CONSTANTS["hbar"].value, CONSTANTS["m_0"].value
    b_n = 1e4 * p["dg_gamma_n"] * hbar**2 / (6.0 * p["ElectronCharge"] * p["dg_m_n"] * m_0)  # (식 5) 영역 파라미터 값에서
    component = sum(g * step for g, step in zip(GRADIENT[:dimension], case["steps"], strict=True)) / case["EdgeLength"]
    # ψ 차의 반올림(ψ 범위 대 edge 차 비)이 제곱에 들어 edge별로는 최댓값 대비 1e-10을 쓴다(3D에는 기대값 0인 edge가 있다).
    # dim 누락(상대 1/2·2/3)은 이보다 훨씬 크다.
    expected = dimension * 0.25 * b_n * component**2  # (식 2)
    assert np.allclose(case["del_log_n2"], expected, rtol=1e-10, atol=1e-10 * float(np.max(expected)))
    exact = 0.25 * b_n * float(np.dot(GRADIENT[:dimension], GRADIENT[:dimension])) * case["volume"]
    assert float(np.sum(2.0 * case["EdgeNodeVolume"] * case["del_log_n2"])) == pytest.approx(exact, rel=1e-10, abs=0.0)


def test_2D_DG와_충돌_이온화를_런너_흐름으로_조립한_뒤에도_Dirichlet_항등식이_맞다(edge_volumes):
    """충돌 이온화가 내장 이름 EdgeNodeVolume을 같은 값(1/(2·dim))으로 다시 정의해도 DG 항의 적분은 그대로다(노트 식 2)."""
    case = _case(edge_volumes, 2, "dg-ii")
    assert case["converged"].tolist() == [True] * len(case["converged"]), case["converged"]  # 전위 전용, 연속 단계, 드리프트-확산
    assert case["parameters"].tolist() == [BUILTIN, BUILTIN]
    _identity(case, 2)


@pytest.mark.parametrize("dimension", [1, 2, 3])
def test_box_부피_항등식은_기하_검사다(edge_volumes, dimension):
    """두 끝 노드의 Σ EC·EL/(2·dim) = Σ NodeVolume = 영역 부피. 메쉬 기하만 본다(edge 부피 계수의 근거가 아니다, 노트 식 2)."""
    case = _case(edge_volumes, dimension)
    box_shares = 2.0 * case["EdgeCouple"] * case["EdgeLength"] / (2 * dimension)  # edge마다 n0·n1 몫
    assert float(np.sum(box_shares)) == pytest.approx(float(case["node_volume"]), rel=1e-12, abs=0.0)
    assert float(case["node_volume"]) == pytest.approx(float(case["volume"]), rel=1e-12, abs=0.0)


@pytest.mark.parametrize("dimension", [1, 2, 3])
def test_DG_조립_뒤_edge_부피_파라미터는_내장_EdgeNodeVolume이고_NodeVolume은_그대로다(edge_volumes, dimension):
    """DEVSIM 내장 NodeVolume은 내장 edge 모델 EdgeNodeVolume(EC·EL/(2·dim))에 기댄다. DG는 그 이름을 다시 정의하지 않고
    영역 파라미터가 그 이름을 가리킨다(노트 식 2)."""
    case = _case(edge_volumes, dimension)
    assert case["parameters"].tolist() == [BUILTIN, BUILTIN]
    assert float(case["node_volume"]) == pytest.approx(float(case["node_volume_before"]), rel=1e-12, abs=0.0)


@pytest.mark.parametrize("path", FLOW_CASES, ids=lambda p: p.name)
def test_DG_연속_단계_solve뒤에도_내장_NodeVolume이_그대로다(edge_volumes, path):
    """solve가 내장 NodeVolume을 다시 평가한다. 내장 EdgeNodeVolume을 다시 정의하면 여기서 dim배(2D ×2, 3D ×3)가 된다."""
    case = edge_volumes[f"flow:{path.name}"]
    assert "error" not in case and case["converged"] is True, case
    assert case["after"] == pytest.approx(case["before"], rel=1e-12, abs=0.0)


def test_edge_volume_deviation은_일치하면_0이고_한_edge를_바꾼_상대_차를_돌려준다():
    from opentcad.physics.density_gradient import edge_volume_deviation

    rng = np.random.default_rng(7)
    couple, length = rng.uniform(1e-9, 1e-8, 40), rng.uniform(1e-6, 1e-5, 40)
    for dimension in (1, 2, 3):
        volume = couple * length / (2 * dimension)
        assert edge_volume_deviation(volume, couple, length, dimension) <= 1e-15
        changed = volume.copy()
        changed[11] *= 1 + 1e-9
        expected = abs(changed[11] - volume[11]) / float(np.max(np.abs(changed)))  # 입력에서 다시 계산한 상대 차
        assert edge_volume_deviation(changed, couple, length, dimension) == pytest.approx(expected, rel=1e-12, abs=0.0)
    assert edge_volume_deviation([], [], [], 2) == 0.0


# 내장 EdgeNodeVolume을 다른 값으로 다시 정의한 2D 작은 소자(원통 좌표처럼 항등식이 깨진 경우를 흉내낸다)에서 DG를 조립한다.
_FAULT_DRIVER = r'''
import json
import sys
from opentcad.engine import load_devsim
from opentcad.physics import assemble
from opentcad.physics.assemble import DeviceSpec, PhysicsError, RegionSpec, set_doping, set_parameters

ds = load_devsim()
ds.create_2d_mesh(mesh="m")
for axis, end, step in (("x", 1e-6, 1e-7), ("y", 5e-7, 5e-8)):
    ds.add_2d_mesh_line(mesh="m", dir=axis, pos=0.0, ps=step)
    ds.add_2d_mesh_line(mesh="m", dir=axis, pos=end, ps=step)
ds.add_2d_region(mesh="m", material="Si", region="si")
ds.finalize_mesh(mesh="m")
ds.create_device(mesh="m", device="d")
spec = DeviceSpec(device="d", dimension=2, models=("poisson", "continuity", "mobility.constant", "density_gradient.electron"),
                  regions=(RegionSpec("si", "Si"),), contacts=())
n = len(ds.get_node_model_values(device="d", region="si", name="x"))
set_doping(ds, "d", "si", [0.0] * n, [1e15] * n)
set_parameters(ds, spec)
assemble.potential_only(ds, spec)
ds.edge_model(device="d", region="si", name="EdgeNodeVolume", equation=sys.argv[1] + "*EdgeCouple*EdgeLength")
try:
    assemble.quantum_potential_only(ds, spec)
    out = {"raised": False}
except PhysicsError as error:
    out = {"raised": True, "issues": error.issues}
print("RESULT " + json.dumps(out))
'''


def test_내장_EdgeNodeVolume이_항등식에서_벗어나면_DG_조립이_PhysicsError를_던진다():
    coefficient = 0.3  # 내장 값 1/(2·dim) = 0.25 대신
    result = subprocess.run(
        [sys.executable, "-c", _FAULT_DRIVER, repr(coefficient)], cwd=ROOT, capture_output=True, encoding="utf-8",
        env={**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}, stdin=subprocess.DEVNULL, timeout=300,
    )
    lines = [line for line in result.stdout.splitlines() if line.startswith("RESULT ")]
    assert result.returncode == 0 and lines, result.stdout + result.stderr
    out = json.loads(lines[0][len("RESULT "):])
    assert out["raised"] is True, out
    deviation = abs(coefficient - 1 / (2 * 2)) / coefficient  # max|ENV − EC·EL/4| / max|ENV|, 모든 edge가 같은 비율
    (issue,) = out["issues"]
    assert issue.startswith(f"{DG}: 영역 si의 내장 EdgeNodeVolume"), issue
    assert f"상대 {deviation:.3g}만큼" in issue, issue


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
