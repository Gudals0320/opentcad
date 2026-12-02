"""요소 계열 모듈 등가 시험: 전류 방향 전계, Philips 표면 이동도, 속도 포화, 요소 기반 전자·정공 연속.

2D 소자 o에는 원본(devsim.python_packages)을, 소자 n에는 옮긴 함수를 같은 인자·순서로 불러 `_equiv.snapshot`을
비트 단위로 비교한다. 선행 상태(Klaassen bulk 이동도, 전위, 드리프트-확산, 접촉 방정식)는 두 소자에 원본으로 같게 깐다.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys

import numpy as np
import pytest
from _equiv import assert_same_devices, devices_1d, devices_2d, seed, snapshot

from opentcad.physics import continuity, current_direction, element_continuity, philips_surface, velocity_saturation
from opentcad.physics.model_create import create_element_model_derivative

DEVICES = ("o", "n")
CONTACTS = ("a", "b")
REGION = "r"


@pytest.fixture
def old(ds):
    """원본 모듈 묶음(소자 o에 쓴다). 원본은 모듈 수준에서 devsim 함수를 가져오므로 devsim을 불러온 뒤에 가져온다."""
    from devsim.python_packages import Klaassen, mos_physics, simple_physics

    return type("Old", (), {"klaassen": Klaassen, "mos": mos_physics, "sp": simple_physics})


DOPING_FLOOR = 1e3  # cm^-3. Klaassen의 Z_D = 1 + 1/(c_D + (Nref_D/Donors)^2)는 Donors = 0에서 pow(0, -1)이라 평가되지 않는다.


def _floor_doping(ds, device):
    """`seed`가 0으로 둔 쪽의 Donors·Acceptors를 작은 양수로 올린다."""
    for name in ("Donors", "Acceptors"):
        values = np.asarray(ds.get_node_model_values(device=device, region=REGION, name=name))
        ds.set_node_values(device=device, region=REGION, name=name, values=np.maximum(values, DOPING_FLOOR).tolist())


def _setup_2d_prerequisites(ds, old):
    """두 소자에 같은 선행 상태: seed, Klaassen bulk 이동도, 전위, 드리프트-확산, 접촉 a·b의 전위·캐리어 방정식."""
    devices_2d(ds)
    for device in DEVICES:
        seed(ds, device, REGION)
        _floor_doping(ds, device)
        old.klaassen.Set_Mobility_Parameters(device, REGION)
        old.klaassen.Klaassen_Mobility(device, REGION)
        old.sp.CreateSiliconPotentialOnly(device, REGION)
        old.sp.CreateSiliconDriftDiffusion(device, REGION, "mu_bulk_e", "mu_bulk_h")
        for contact in CONTACTS:
            ds.set_parameter(device=device, name=f"{contact}_bias", value=0.0)
            old.sp.CreateSiliconPotentialOnlyContact(device, REGION, contact)
            old.sp.CreateSiliconDriftDiffusionAtContact(device, REGION, contact)


def test_equiv_kla_element_sequence(ds, old):
    """원본 gmsh_mos2d_kla.py의 요소 계열 호출 순서(전류 방향 전계 → 표면 이동도 → 속도 포화 → 요소 전류·방정식·접촉)."""
    _setup_2d_prerequisites(ds, old)

    old.mos.CreateNormalElectricFieldFromCurrentFlow("o", REGION, "ElectronCurrent")
    old.mos.CreateNormalElectricFieldFromCurrentFlow("o", REGION, "HoleCurrent")
    old.klaassen.Philips_Surface_Mobility("o", REGION, "Enormal_ElectronCurrent", "Enormal_HoleCurrent")
    old.klaassen.Philips_VelocitySaturation("o", REGION, "mu_vsat_e", "mu_e_0", "Eparallel_ElectronCurrent", "vsat_e")
    old.mos.CreateElementElectronCurrent2d("o", REGION, "ElementElectronCurrent", "mu_vsat_e")
    old.mos.CreateElementElectronContinuityEquation("o", REGION, "ElementElectronCurrent")
    for contact in CONTACTS:
        old.mos.CreateElementContactElectronContinuityEquation("o", contact, "ElementElectronCurrent")

    current_direction.create_from_current_flow(ds, "n", REGION, "ElectronCurrent")
    current_direction.create_from_current_flow(ds, "n", REGION, "HoleCurrent")
    philips_surface.create_philips_surface(ds, "n", REGION, "Enormal_ElectronCurrent", "Enormal_HoleCurrent")
    velocity_saturation.create_philips_vsat(
        ds, "n", REGION, velocity_saturation.ELECTRON, philips_surface.ELECTRON, "Eparallel_ElectronCurrent", "vsat_e"
    )
    element_continuity.create_electron_current(ds, "n", REGION, element_continuity.CURRENT, velocity_saturation.ELECTRON)
    element_continuity.create_electron_equation(ds, "n", REGION, element_continuity.CURRENT)
    for contact in CONTACTS:
        element_continuity.create_contact(ds, "n", contact, element_continuity.CURRENT)

    snap = snapshot(ds, "n")
    for key in (
        "region/r/element/Enormal_ElectronCurrent",
        "region/r/element/Eparallel_ElectronCurrent",
        "region/r/element/mu_e_0",
        "region/r/element/mu_h_0",
        "region/r/element/mu_vsat_e",
        "region/r/element/ElementElectronCurrent:Potential@en2",
        "region/r/equation/ElectronContinuityEquation",
        "contact/a/equation/ElectronContinuityEquation",
        "contact/b/equation/ElectronContinuityEquation",
    ):
        assert key in snap, key
    # 요소 방정식이 edge 기반 정의를 대체했다(같은 이름, 요소 전류 모델을 쓴다).
    assert snap["region/r/equation/ElectronContinuityEquation"]["element_model"] == "ElementElectronCurrent"
    assert np.all(np.isfinite(snap["region/r/element/mu_vsat_e"]))
    assert_same_devices(ds)


def test_equiv_vsat_without_surface_mobility(ds, old):
    """표면 이동도 없이 속도 포화만: 입력 이동도는 Klaassen bulk `mu_bulk_e`."""
    _setup_2d_prerequisites(ds, old)

    old.mos.CreateNormalElectricFieldFromCurrentFlow("o", REGION, "ElectronCurrent")
    old.klaassen.Philips_VelocitySaturation("o", REGION, "mu_vsat_e", "mu_bulk_e", "Eparallel_ElectronCurrent", "vsat_e")

    current_direction.create_from_current_flow(ds, "n", REGION, "ElectronCurrent")
    velocity_saturation.create_philips_vsat(
        ds, "n", REGION, velocity_saturation.ELECTRON, "mu_bulk_e", "Eparallel_ElectronCurrent", "vsat_e"
    )

    snap = snapshot(ds, "n")
    assert "region/r/element/mu_vsat_e:Holes@en0" in snap
    assert "region/r/element/mu_e_0" not in snap
    assert_same_devices(ds)


def test_equiv_element_current_with_constant_mobility(ds, old):
    """요소 전류를 상수 이동도 이름 `mu_n`으로: 요소 전류·방정식·접촉만 부른다."""
    _setup_2d_prerequisites(ds, old)

    old.mos.CreateElementElectronCurrent2d("o", REGION, "ElementElectronCurrent", "mu_n")
    old.mos.CreateElementElectronContinuityEquation("o", REGION, "ElementElectronCurrent")
    for contact in CONTACTS:
        old.mos.CreateElementContactElectronContinuityEquation("o", contact, "ElementElectronCurrent")

    element_continuity.create_electron_current(ds, "n", REGION, element_continuity.CURRENT, "mu_n")
    element_continuity.create_electron_equation(ds, "n", REGION, element_continuity.CURRENT)
    for contact in CONTACTS:
        element_continuity.create_contact(ds, "n", contact, element_continuity.CURRENT)

    assert "region/r/element/ElementElectronCurrent" in snapshot(ds, "n")
    assert_same_devices(ds)


def test_equiv_hole_element_current_2d(ds, old):
    """정공 요소 전류(식 4)는 원본 CreateElementHoleCurrent2d와 비트 단위로 같고, 정공 방정식·접촉(식 5·6)은 요소 전류를 쓴다."""
    _setup_2d_prerequisites(ds, old)

    old.mos.CreateElementHoleCurrent2d("o", REGION, element_continuity.HOLE_CURRENT, "mu_bulk_h")
    element_continuity.create_hole_current(ds, "n", REGION, element_continuity.HOLE_CURRENT, "mu_bulk_h")
    assert_same_devices(ds)

    element_continuity.create_hole_equation(ds, "n", REGION, element_continuity.HOLE_CURRENT)
    for contact in CONTACTS:
        element_continuity.create_hole_contact(ds, "n", contact, element_continuity.HOLE_CURRENT)
    region_eq = ds.get_equation_command(device="n", region=REGION, name="HoleContinuityEquation")
    assert (region_eq["element_model"], region_eq["edge_model"], region_eq["variable_name"]) == ("ElementHoleCurrent", "", "Holes")
    assert (region_eq["node_model"], region_eq["time_node_model"]) == ("HoleGeneration", "PCharge")
    for contact in CONTACTS:
        command = ds.get_contact_equation_command(device="n", contact=contact, name="HoleContinuityEquation")
        assert (command["element_current_model"], command["node_model"]) == ("ElementHoleCurrent", f"{contact}nodeholes")


FD_STEP = {"Holes": 1e-6, "Electrons": 1e-6, "Potential": 1e-6}  # 상대 걸음(농도)·절대 걸음(V) 배율


def _element_values(ds, device: str, name: str) -> np.ndarray:
    return np.asarray(ds.get_element_model_values(device=device, region=REGION, name=name))


@pytest.mark.parametrize("variable", ["Holes", "Potential", "Electrons"])
def test_hole_element_current_jacobian_matches_finite_difference(ds, variable):
    """정공 요소 전류(식 4)의 도함수 모델을 방향 중앙 차분과 비교한다(작은 2D 메쉬).

    소자 셋(n: 기준 x, p: x + h, m: x − h)에 같은 메쉬·seed를 깔고 변수만 바꾼 뒤 모델을 만든다. 차분
    (J_p − J_m) / 2를 Σ_K J:변수@enK · h@enK와 비교한다. h@enK는 DEVSIM element_from_node_model이 요소 edge마다
    만드는 값이다. Electrons는 식에 없으므로 도함수와 차분이 모두 0이다.
    """
    devices_2d(ds, names=("n", "p", "m"))
    for device in ("n", "p", "m"):
        seed(ds, device, REGION)
    base = np.asarray(ds.get_node_model_values(device="n", region=REGION, name=variable))
    direction = np.random.default_rng(7).uniform(-1.0, 1.0, base.size)
    step = direction * (FD_STEP[variable] * base if variable != "Potential" else FD_STEP[variable])
    for device, sign in (("p", 1.0), ("m", -1.0)):
        ds.set_node_values(device=device, region=REGION, name=variable, values=(base + sign * step).tolist())
    for device in ("n", "p", "m"):
        continuity.create_bernoulli(ds, device, REGION)
        element_continuity.create_hole_current(ds, device, REGION, element_continuity.HOLE_CURRENT, "mu_p")
    ds.node_solution(device="n", region=REGION, name="fd_h")
    ds.set_node_values(device="n", region=REGION, name="fd_h", values=step.tolist())
    ds.element_from_node_model(device="n", region=REGION, node_model="fd_h")
    analytic = sum(
        _element_values(ds, "n", f"{element_continuity.HOLE_CURRENT}:{variable}@en{k}") * _element_values(ds, "n", f"fd_h@en{k}")
        for k in range(3)
    )
    numeric = (_element_values(ds, "p", element_continuity.HOLE_CURRENT) - _element_values(ds, "m", element_continuity.HOLE_CURRENT)) / 2.0

    if variable == "Electrons":
        assert np.all(analytic == 0.0) and np.all(numeric == 0.0)
    else:
        assert np.max(np.abs(analytic)) > 0.0  # 방향 도함수가 0이 아니어야 비교가 뜻이 있다
        np.testing.assert_allclose(analytic, numeric, rtol=0, atol=1e-5 * np.max(np.abs(analytic)))


def test_element_derivative_rejects_1d(ds):
    """1D 소자에는 원본 3dmos CreateElementModelDerivative처럼 RuntimeError."""
    devices_1d(ds, names=("n",))
    seed(ds, "n", REGION)
    with pytest.raises(RuntimeError, match="DIMENSION 1 not supported"):
        create_element_model_derivative(ds, "n", REGION, "x_el", "Potential@en0", "Potential")


# 사면체 두 개(국소 꼭짓점 번호)를 gmsh 요소로 넣은 작은 3D 영역. 3D 시험은 새 프로세스에서 돈다(CBWR은 프로세스 전역).
_SCRIPT_3D = r'''
import json
from opentcad.engine import configure_threads, load_devsim
from opentcad.physics import continuity, element_continuity
from opentcad.physics.model_create import create_element_model, create_element_model_derivative

ds = load_devsim()
configure_threads(ds, 1, dimension=3)
L = 1e-5
coordinates = [0, 0, 0, L, 0, 0, 0, L, 0, 0, 0, L, L, L, L]
ds.create_gmsh_mesh(mesh="m", coordinates=coordinates, physical_names=["r"], elements=[3, 0, 0, 1, 2, 3, 3, 0, 1, 2, 3, 4])
ds.add_gmsh_region(mesh="m", gmsh_name="r", region="r", material="Si")
ds.finalize_mesh(mesh="m")
ds.create_device(mesh="m", device="d")
for name, value in (("V_t", 0.0258), ("ElectronCharge", 1.6e-19), ("mu_p", 400.0)):
    ds.set_parameter(device="d", region="r", name=name, value=value)
for name, values in (("Potential", [0.0, 0.1, 0.2, 0.3, 0.4]), ("Electrons", [1e10] * 5), ("Holes", [1e15, 2e15, 3e15, 4e15, 5e15])):
    ds.node_solution(device="d", region="r", name=name)
    ds.edge_from_node_model(device="d", region="r", node_model=name)
    ds.set_node_values(device="d", region="r", name=name, values=values)
create_element_model(ds, "d", "r", "x_el", "Potential@en0 + Potential@en3")
create_element_model_derivative(ds, "d", "r", "x_el", "Potential@en0 + Potential@en3", "Potential")
continuity.create_bernoulli(ds, "d", "r")
element_continuity.create_hole_current(ds, "d", "r", element_continuity.HOLE_CURRENT, "mu_p")
names = sorted(ds.get_element_model_list(device="d", region="r"))
derivative = ds.get_element_model_values(device="d", region="r", name="x_el:Potential@en3")
current = ds.get_element_model_values(device="d", region="r", name=element_continuity.HOLE_CURRENT)
print("RESULT " + json.dumps({"dimension": ds.get_dimension(device="d"), "names": names, "derivative": list(derivative), "current": list(current)}))
'''


def test_element_derivative_names_3d_use_en3():
    """3D 소자에서 요소 도함수는 꼭짓점 넷(`@en0..@en3`)이고 정공 요소 전류도 만들어진다(element_continuity.md 식 4)."""
    done = subprocess.run(
        [sys.executable, "-c", _SCRIPT_3D],
        env={**os.environ, "MKL_NUM_THREADS": "1"},
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=120,
    )
    assert done.returncode == 0, done.stderr
    out = json.loads(next(s for s in done.stdout.splitlines() if s.startswith("RESULT "))[len("RESULT "):])
    assert out["dimension"] == 3
    names = set(out["names"])
    assert {f"x_el:Potential@en{k}" for k in range(4)} <= names
    for variable in ("Electrons", "Holes", "Potential"):
        assert {f"ElementHoleCurrent:{variable}@en{k}" for k in range(4)} <= names, variable
        assert f"ElementHoleCurrent:{variable}@en4" not in names
    # d(Potential@en0 + Potential@en3)/dPotential@en3 = 1: 사면체 2개 × edge 6개
    assert out["derivative"] == [1.0] * 12
    assert len(out["current"]) == 12 and all(np.isfinite(out["current"]))


def test_create_from_current_flow_rejects_1d(ds):
    """1D 소자에서는 원본과 같이 ValueError("Supported in 2d only")."""
    devices_1d(ds)
    seed(ds, "n", REGION)
    with pytest.raises(ValueError, match="Supported in 2d only"):
        current_direction.create_from_current_flow(ds, "n", REGION, "ElectronCurrent")
