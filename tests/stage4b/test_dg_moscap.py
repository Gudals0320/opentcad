"""density gradient MOSCAP 재현(slow): 원본 devsim_density_gradient test_1d.py의 전자 경로와 이 저장소 `density_gradient` 함수를 같은 메쉬·같은 파라미터·같은 램프 순서로 풀어 비교한다.

원본(O)은 저장소의 dg_common·dg_physics·moscap·ramp를 그대로 부르고(하위 프로세스, `tests/_devsim_src.dg_src()`), 이 저장소(N)는
poisson·contacts·interfaces·density_gradient 함수로 같은 소자를 만든다. 파라미터는 params.py 값이 아니라 원본 스크립트의 값이다
(n_i = 원본 NIE 식, Γ_n 10 → 3.6, Γ_nox 1, 질량비·장벽은 dg_common.py). 바이어스 점마다 실리콘 Potential·Le·IntrinsicElectrons와 산화막
Potential을 비교한다: max|Δψ| ≤ 1e-6 V, max|ΔΛ| ≤ 1e-6 V, max|Δn|/n ≤ 1e-6(S2-2·S2-3 꼴). 이 파일은 하위 프로세스 드라이버이기도 하다
(`python test_dg_moscap.py <original|ours> <tox nm> <vstop V> <out.json> <src|-> <doping>...`). 기본 묶음 스모크(tox 3 nm, N_A 1e17, 5점)는
tests/test_physics_dg.py가 이 파일의 `run_pair`·`compare`를 쓴다.

출처: devsim_density_gradient 58bc1bb test_1d.py set_default_models·setup_potential_only·ActivateLe2·gamma_ramp_n·simulate_charge와
DG 바이어스 루프(전자 경로), moscap.py make_moscap(메쉬 줄), ramp.py rampparam, Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 고전 바이어스 루프와 PDF 그림은 뺐다(DG 루프가 도핑마다 전위·Λ를 0에서 다시 시작해 결과에 닿지 않는다). 콜백은 그 점의 값을 기록한 뒤
원본과 같은 dv 걸음 solve를 한다(다음 걸음의 시작점이 원본과 같게). N 쪽 rampparam은 출력(print)이 없는 같은 꼴이다.
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve()
REPO = HERE.parents[2]
TOL = 1e-6
TIMEOUT = 300

DEVICE, REGION_OX, REGION_SI, INTERFACE, CONTACT_OX, CONTACT_SI = "MyDevice", "MyOxRegion", "MySiRegion", "MySiOx", "top", "bot"
TSI = 60e-7
DG_SOLVER = {"type": "dc", "relative_error": 1e-5, "absolute_error": 1, "maximum_iterations": 50}  # test_1d.py dg_solver_params
VNEG, QSTEP, DV = -1.1, 0.1, 0.001  # test_1d.py 전자 경로(vneg, qstep, dv)
GAMMA_START = {"n": 10.0, "nox": 1.0}  # test_1d.py DG 루프의 Gamman·Gammanox 첫 값


# 드라이버(하위 프로세스) ------------------------------------------------------------------------------------


def _record(ds, points: list, v: float) -> None:
    def values(region: str, name: str) -> list[float]:
        return list(ds.get_node_model_values(device=DEVICE, region=region, name=name))

    points.append({
        "v": v,
        "psi_si": values(REGION_SI, "Potential"),
        "psi_ox": values(REGION_OX, "Potential"),
        "le": values(REGION_SI, "Le"),
        "n": values(REGION_SI, "IntrinsicElectrons"),
    })


def _charge_step(ds, points: list) -> None:
    """test_1d.py simulate_charge: 지금 점을 기록하고 top 바이어스를 dv 올려 한 번 푼다(원본 경로 그대로)."""
    v1 = ds.get_parameter(device=DEVICE, name=f"{CONTACT_OX}_bias")
    _record(ds, points, v1)
    ds.set_parameter(name=f"{CONTACT_OX}_bias", value=v1 + DV)
    ds.solve(**DG_SOLVER)


def _ramp_param(ds, device, region, param, stop, step_size, min_step, callback=None) -> None:
    """ramp.py rampparam과 같은 꼴(출력 없음)."""
    last = ds.get_parameter(device=device, region=region, name=param)
    sign = 1 if last < stop else -1
    while abs(last - stop) > min_step:
        nxt = last + sign * step_size
        if (1 if nxt < stop else -1) != sign:
            nxt = stop
        ds.set_parameter(device=device, region=region, name=param, value=nxt)
        try:
            ds.solve(**DG_SOLVER)
        except ds.error as msg:
            if str(msg).find("Convergence failure") != 0:
                raise
            ds.set_parameter(device=device, region=region, name=param, value=last)
            step_size *= 0.5
            if step_size < min_step:
                raise RuntimeError("Min step size too small") from None
            continue
        last = nxt
        if callback:
            callback()


def _make_mesh(ds, tox: float) -> None:
    """moscap.py make_moscap(else 가지)의 메쉬 줄 그대로."""
    ds.create_1d_mesh(mesh="moscap")
    ds.add_1d_mesh_line(mesh="moscap", pos=-tox, ps=1e-7, tag="d0")
    ds.add_1d_mesh_line(mesh="moscap", pos=0.0, ps=1e-9, ns=1e-7, tag="d1")
    ds.add_1d_mesh_line(mesh="moscap", pos=1e-6, ps=5e-9)
    ds.add_1d_mesh_line(mesh="moscap", pos=TSI, ps=1e-7, tag="d2")
    ds.add_1d_contact(mesh="moscap", name=CONTACT_OX, tag="d0", material="metal")
    ds.add_1d_contact(mesh="moscap", name=CONTACT_SI, tag="d2", material="metal")
    ds.add_1d_interface(mesh="moscap", name=INTERFACE, tag="d1")
    ds.add_1d_region(mesh="moscap", material="Ox", region=REGION_OX, tag1="d0", tag2="d1")
    ds.add_1d_region(mesh="moscap", material="Si", region=REGION_SI, tag1="d1", tag2="d2")
    ds.finalize_mesh(mesh="moscap")
    ds.create_device(mesh="moscap", device=DEVICE)


def _dg_loop(ds, dopings, vstop, gamma_names: tuple[str, str], extra_zero: tuple[str, ...]) -> list[dict]:
    """test_1d.py의 DG 바이어스 루프(전자): 도핑마다 0에서 시작, Γ 램프, top −1.1 V, −1.1 V → vstop을 0.1 V로(점마다 기록)."""
    gamma_n, gamma_nox = gamma_names
    out = []
    for doping in dopings:
        points: list = []
        ds.set_parameter(device=DEVICE, region=REGION_SI, name="Nconstant", value=float(doping))
        for region, name in ((REGION_SI, "Potential"), (REGION_SI, "Le"), *((REGION_SI, n) for n in extra_zero), (REGION_OX, "Potential")):
            ds.set_node_values(device=DEVICE, region=region, name=name, init_from="zero")
        ds.set_parameter(name=f"{CONTACT_OX}_bias", value=0.0)
        ds.set_parameter(device=DEVICE, region=REGION_SI, name=gamma_n, value=GAMMA_START["n"])
        ds.set_parameter(device=DEVICE, region=REGION_SI, name=gamma_nox, value=GAMMA_START["nox"])
        ds.solve(**DG_SOLVER)
        _ramp_param(ds, DEVICE, REGION_SI, gamma_nox, 1, 0.1, 0.001)  # gamma_ramp_n
        _ramp_param(ds, DEVICE, REGION_SI, gamma_n, 3.6, 1, 0.05)
        _ramp_param(ds, "", "", f"{CONTACT_OX}_bias", VNEG, 0.1, 0.01)
        _ramp_param(ds, "", "", f"{CONTACT_OX}_bias", vstop, QSTEP, 0.01, callback=lambda: _charge_step(ds, points))
        out.append({"doping": doping, "points": points})
    return out


def run_original(src: Path, tox: float, dopings, vstop: float) -> list[dict]:
    """원본 함수로 조립(test_1d.py set_default_models·setup_potential_only·DG 조립·ActivateLe2)."""
    sys.path.insert(0, str(src))
    from opentcad.engine import load_devsim

    ds = load_devsim()
    import dg_common
    import dg_physics
    import moscap

    moscap.make_moscap(device=DEVICE, region_ox=REGION_OX, region_si=REGION_SI, contact_ox=CONTACT_OX, contact_si=CONTACT_SI,
                       interface_siox=INTERFACE, tox=tox, tsi=TSI, ox_material="Ox", si_material="Si")
    for region in (REGION_SI, REGION_OX):  # set_default_models
        ds.edge_from_node_model(device=DEVICE, region=region, node_model="x")
        dg_physics.CreateEdgeModel(device=DEVICE, region=region, model="xmid", expression="0.5*(x@n0 + x@n1)")
    ds.set_parameter(name="T", value=300.0)
    dg_physics.CreateSolution(device=DEVICE, region=REGION_SI, name="Potential")
    dg_physics.CreateSolution(device=DEVICE, region=REGION_OX, name="Potential")
    for region in (REGION_SI, REGION_OX):
        for variable in ("Le", "Lh"):
            dg_common.setup_dg_variable(DEVICE, region, variable)
    dg_physics.CreateNodeModel(device=DEVICE, region=REGION_SI, model="NetDoping", expression="Nconstant")
    ds.set_parameter(name=f"{CONTACT_SI}_bias", value=0.0)
    ds.set_parameter(name=f"{CONTACT_OX}_bias", value=0.0)
    ds.node_solution(name="zero", device=DEVICE, region=REGION_OX)
    ds.node_solution(name="zero", device=DEVICE, region=REGION_SI)
    dg_physics.CreateOxidePotentialOnly(device=DEVICE, region=REGION_OX, update_type="default")  # setup_potential_only
    dg_physics.CreateSiliconPotentialOnly(device=DEVICE, region=REGION_SI)
    dg_physics.CreateSiliconOxideInterface(device=DEVICE, interface=INTERFACE)
    dg_physics.CreateOxideContact(device=DEVICE, region=REGION_OX, contact=CONTACT_OX)
    dg_physics.CreateSiliconPotentialOnlyContact(device=DEVICE, region=REGION_SI, contact=CONTACT_SI)
    dg_physics.SetSiliconParameters(device=DEVICE, region=REGION_SI)
    dg_physics.SetOxideParameters(device=DEVICE, region=REGION_OX)
    dg_common.set_dg_parameters(DEVICE, REGION_SI)  # DG 조립
    dg_common.set_dg_parameters(DEVICE, REGION_OX)
    dg_common.setup_atox(DEVICE, REGION_SI)
    dg_common.setup_dg_si_potential_only(DEVICE, REGION_SI)
    dg_common.setup_dg_ox(DEVICE, REGION_OX)
    dg_common.setup_dg_equation(DEVICE, REGION_SI, "Lambda_e", "Le", "del_log_n1", "del_log_n2", "Le_eqn")  # ActivateLe2
    dg_common.setup_dg_contact(DEVICE, CONTACT_SI, "Lambda_e", "Le")
    return _dg_loop(ds, dopings, vstop, ("Gamman", "Gammanox"), ("Lh",))


def original_nie() -> float:
    """원본 CreateDensityOfStates의 NIE(T = 300 K, DEG = 0): sqrt(NC300·NV300)·exp(−EG300/(2 V_t)), V_t = k T/q."""
    v_t = 1.3806503e-23 * 300.0 / 1.6e-19
    return math.sqrt(2.8e19 * 3.1e19) * math.exp(-1.12 / (2.0 * v_t))


def run_ours(tox: float, dopings, vstop: float) -> list[dict]:
    """이 저장소 함수로 같은 소자를 만든다(파라미터는 원본 값)."""
    from opentcad.engine import load_devsim
    from opentcad.physics import contacts, density_gradient, interfaces, poisson
    from opentcad.physics.model_create import create_node_model, create_solution

    ds = load_devsim()
    _make_mesh(ds, tox)
    q, eps_0 = 1.6e-19, 8.85e-14
    silicon = {
        "Permittivity": 11.1 * eps_0, "ElectronCharge": q, "n_i": original_nie(), "V_t": 1.3806503e-23 * 300.0 / q,
        "dg_m_n": 1.0903, "dg_m_nox": 0.14, "dg_m_tunnel": 0.4, "dg_barrier_n": 3.15, "dg_gamma_n": 1.0, "dg_gamma_nox": 1.0,
    }
    for name, value in silicon.items():
        ds.set_parameter(device=DEVICE, region=REGION_SI, name=name, value=value)
    for name, value in (("Permittivity", 3.9 * eps_0), ("ElectronCharge", q)):
        ds.set_parameter(device=DEVICE, region=REGION_OX, name=name, value=value)
    create_solution(ds, DEVICE, REGION_SI, "Potential")
    create_solution(ds, DEVICE, REGION_OX, "Potential")
    create_node_model(ds, DEVICE, REGION_SI, "NetDoping", "Nconstant")
    ds.set_parameter(name=f"{CONTACT_SI}_bias", value=0.0)
    ds.set_parameter(name=f"{CONTACT_OX}_bias", value=0.0)
    ds.node_solution(name="zero", device=DEVICE, region=REGION_OX)
    ds.node_solution(name="zero", device=DEVICE, region=REGION_SI)
    poisson.create_insulator(ds, DEVICE, REGION_OX, variable_update="default")
    poisson.create_potential_only(ds, DEVICE, REGION_SI)
    interfaces.create_potential_continuity(ds, DEVICE, INTERFACE)
    contacts.create_oxide(ds, DEVICE, REGION_OX, CONTACT_OX)
    contacts.create_ohmic_potential(ds, DEVICE, REGION_SI, CONTACT_SI)
    density_gradient.create_density_gradient(ds, DEVICE, REGION_SI, [INTERFACE])
    density_gradient.create_contact(ds, DEVICE, CONTACT_SI)
    return _dg_loop(ds, dopings, vstop, density_gradient.GAMMA, ())


def _main(argv: list[str]) -> None:
    side, tox_nm, vstop, out, src, *dopings = argv
    tox, vstop, dopings = float(tox_nm) * 1e-7, float(vstop), [float(d) for d in dopings]
    data = run_original(Path(src), tox, dopings, vstop) if side == "original" else run_ours(tox, dopings, vstop)
    Path(out).write_text(json.dumps(data), encoding="utf-8")


# 시험 쪽 ----------------------------------------------------------------------------------------------------


def run_pair(tmp_path: Path, src: Path, tox_nm: float, dopings, vstop: float) -> dict[str, list[dict]]:
    """원본·이 저장소 드라이버를 하위 프로세스 둘로 함께 돌리고 결과를 읽는다."""
    env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
    procs = {}
    for side in ("original", "ours"):
        out = tmp_path / f"{side}-{tox_nm:g}nm.json"
        args = [sys.executable, str(HERE), side, repr(tox_nm), repr(vstop), str(out), str(src), *(repr(float(d)) for d in dopings)]
        procs[side] = (out, subprocess.Popen(args, cwd=tmp_path, env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                             stderr=subprocess.STDOUT, encoding="utf-8", errors="replace"))
    results = {}
    for side, (out, proc) in procs.items():
        log = proc.communicate(timeout=TIMEOUT)[0]
        assert proc.returncode == 0, f"{side} 드라이버 종료 코드 {proc.returncode}:\n{log[-3000:]}"
        results[side] = json.loads(out.read_text(encoding="utf-8"))
    return results


def compare(results: dict[str, list[dict]]) -> dict[str, float]:
    """점마다 원본과 비교한 최대 차: Potential(Si·산화막)·Le 절대(V), IntrinsicElectrons 상대. 점 목록과 바이어스가 같아야 한다."""
    original, ours = results["original"], results["ours"]
    assert [c["doping"] for c in original] == [c["doping"] for c in ours]
    worst = {"psi": 0.0, "le": 0.0, "n_rel": 0.0, "points": 0, "le_max": 0.0}
    for a, b in zip(original, ours, strict=True):
        assert [p["v"] for p in a["points"]] == pytest.approx([p["v"] for p in b["points"]], abs=1e-12)
        for p, r in zip(a["points"], b["points"], strict=True):
            worst["points"] += 1
            for key in ("psi_si", "psi_ox"):
                worst["psi"] = max(worst["psi"], max(abs(x - y) for x, y in zip(p[key], r[key], strict=True)))
            worst["le"] = max(worst["le"], max(abs(x - y) for x, y in zip(p["le"], r["le"], strict=True)))
            worst["n_rel"] = max(worst["n_rel"], max(abs(x - y) / abs(x) for x, y in zip(p["n"], r["n"], strict=True)))
            worst["le_max"] = max(worst["le_max"], max(r["le"]))
    return worst


@pytest.fixture(scope="module")
def dg_repo() -> Path:
    sys.path.insert(0, str(REPO / "tests"))
    from _devsim_src import dg_src

    src = dg_src()
    if src is None:
        pytest.skip("devsim_density_gradient 58bc1bb 저장소를 받지 못했다(네트워크)")
    return src


@pytest.mark.slow
def test_dg_moscap_전자_경로가_원본과_점마다_같다(tmp_path, dg_repo):
    dopings = (-1e17, -1e18, -1e19)
    for tox_nm in (1.5, 3.0):
        worst = compare(run_pair(tmp_path, dg_repo, tox_nm, dopings, 5.0))
        assert worst["points"] == 3 * 61, worst  # −1.1 → 5 V, 0.1 V 걸음 61점 × 도핑 셋
        assert worst["psi"] <= TOL and worst["le"] <= TOL and worst["n_rel"] <= TOL, (tox_nm, worst)
        assert worst["le_max"] > 0.0  # 계면 Λ_n > 0(양자 구속)


if __name__ == "__main__":
    _main(sys.argv[1:])
