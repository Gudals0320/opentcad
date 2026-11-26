"""2D 모델 토글 시험: diode_2d 메쉬에서 모델 조합을 `assemble`로 조립하고 풀어, 켜고 끈 모델이 소자 상태에 나타나는지 본다.

메쉬는 `s2_drivers`의 diode_2d 메쉬, 정밀도는 double, 조립은 `opentcad.physics.assemble`만 쓴다(원본 호출 없음).
조합마다 전위 단계(abs 1, rel 1e-10)와 DD 열평형(abs 1e10, rel 1e-10) solve가 수렴해야 한다.

도핑: 이 시험의 diode_2d 도핑(1e18 step, 반대쪽 0)은 Donors 또는 Acceptors가 정확히 0인 노드를 만든다. 원본 Klaassen 식은 그
노드에서 0으로 나눠(klaassen.md 가정 절) DEVSIM이 치명 오류를 낸다. 그래서 시험 설정에서만(src/opentcad/physics/에는 두지 않는다)
두 종류 모두에 1e5 cm^-3의 background 도핑을 더한다(`tests/test_physics_klaassen.py`·`tests/test_stage1_models.py`와 같은 방식).
모든 조합에 같게 적용해 조합 사이의 차이는 켠 모델만의 것이다. O/N 비교(S2)에는 이 background가 없다(원본 예제 도핑 그대로).

(T1) srh 끔, (T2) mobility.constant 대 mobility.klaassen, (T3) continuity.electron_element, (T4) klaassen+element+vsat(표면 끔),
(T5) klaassen+element+surface(vsat 끔)와, 허용 조합 전체(element 켠 6개·끈 2개)의 수렴을 본다.
"""

from __future__ import annotations

import numpy as np
import pytest
from s2_drivers import SETUPS, _mesh_2d
from s2_harness import bias_name

from opentcad.engine import load_devsim, set_precision
from opentcad.physics import assemble, models as catalog
from opentcad.physics.assemble import ContactSpec, DeviceSpec, RegionSpec

DEVICE, REGION = "MyDevice", "MyRegion"
BACKGROUND = 1e5  # cm^-3, 모듈 docstring의 도핑 설명 참고
REL = 1e-10
BASE = ("poisson", "continuity", "srh")
KLA = "mobility.klaassen"
CONST = "mobility.constant"
ELEMENT = "continuity.electron_element"
SURFACE = "mobility.philips_surface"
VSAT = "velocity_saturation.philips"

# (이름, 모델): element 켠 6개와 끈 2개(모두 srh 켬).
ALLOWED = {
    "constant": (*BASE, CONST),
    "klaassen": (*BASE, KLA),
    "element+constant": (*BASE, CONST, ELEMENT),
    "element+constant+vsat": (*BASE, CONST, ELEMENT, VSAT),
    "element+klaassen": (*BASE, KLA, ELEMENT),
    "element+klaassen+vsat": (*BASE, KLA, ELEMENT, VSAT),
    "element+klaassen+surface": (*BASE, KLA, ELEMENT, SURFACE),
    "element+klaassen+surface+vsat": (*BASE, KLA, ELEMENT, SURFACE, VSAT),
}


@pytest.fixture
def ds():
    devsim = load_devsim()
    devsim.reset_devsim()
    yield devsim
    set_precision(devsim, False)
    devsim.reset_devsim()


def _spec(models: tuple[str, ...]) -> DeviceSpec:
    setup = SETUPS["diode_2d"]
    return DeviceSpec(
        device=DEVICE,
        dimension=2,
        models=models,
        regions=tuple(RegionSpec(*r) for r in setup.regions),
        contacts=tuple(ContactSpec(*c) for c in setup.contacts),
    )


def _solve(ds, absolute_error: float) -> dict:
    info = ds.solve(type="dc", absolute_error=absolute_error, relative_error=REL, maximum_iterations=30, info=True)
    assert info["converged"], f"solve가 수렴하지 않았다(abs {absolute_error})"
    return info


def build(ds, models: tuple[str, ...]) -> DeviceSpec:
    """메쉬, background 도핑, 파라미터, 전위 단계와 그 solve, DD 단계와 열평형 solve까지 한다."""
    _mesh_2d(ds, DEVICE, REGION)
    ds.node_model(device=DEVICE, region=REGION, name="Acceptors", equation=f"1.0e18*step(0.5e-5-x) + {BACKGROUND:.1e}")
    ds.node_model(device=DEVICE, region=REGION, name="Donors", equation=f"1.0e18*step(x-0.5e-5) + {BACKGROUND:.1e}")
    ds.node_model(device=DEVICE, region=REGION, name="NetDoping", equation="Donors-Acceptors")
    spec = _spec(models)
    assemble.set_parameters(ds, spec)
    assemble.potential_only(ds, spec)
    _solve(ds, 1.0)
    assemble.drift_diffusion(ds, spec)
    _solve(ds, 1e10)
    return spec


def _edge_models(ds) -> list[str]:
    return ds.get_edge_model_list(device=DEVICE, region=REGION)


def _element_models(ds) -> list[str]:
    return ds.get_element_model_list(device=DEVICE, region=REGION)


def test_T1_srh_off_zeroes_generation(ds):
    build(ds, ("poisson", "continuity", CONST))
    for name in ("ElectronGeneration", "HoleGeneration", "USRH"):
        values = np.asarray(ds.get_node_model_values(device=DEVICE, region=REGION, name=name))
        assert values.size > 0 and not values.any(), f"{name}이 0이 아니다: max|{name}| = {np.abs(values).max():.3e}"
    print(f"\nT1 srh 끔: ElectronGeneration·HoleGeneration·USRH {values.size}개 노드 값이 모두 0")


def test_T2_mobility_constant_vs_klaassen(ds):
    build(ds, (*BASE, CONST))
    assert "mu_bulk_e" not in _edge_models(ds) and "mu_bulk_h" not in _edge_models(ds)
    ds.reset_devsim()
    build(ds, (*BASE, KLA))
    assert "mu_bulk_e" in _edge_models(ds) and "mu_bulk_h" in _edge_models(ds)
    print("\nT2 constant: mu_bulk_e·mu_bulk_h edge 모델 없음 / klaassen: 있음")


def test_T3_electron_element_replaces_edge_equation(ds):
    build(ds, (*BASE, CONST, ELEMENT))
    electron = ds.get_equation_command(device=DEVICE, region=REGION, name="ElectronContinuityEquation")
    hole = ds.get_equation_command(device=DEVICE, region=REGION, name="HoleContinuityEquation")
    assert electron["element_model"] == "ElementElectronCurrent"
    assert electron["edge_model"] == ""
    assert hole["edge_model"] == "HoleCurrent"
    contacts = ds.get_contact_list(device=DEVICE)
    assert contacts
    for contact in contacts:
        command = ds.get_contact_equation_command(device=DEVICE, contact=contact, name="ElectronContinuityEquation")
        assert command["element_current_model"] == "ElementElectronCurrent", contact
    print(f"\nT3 전자 방정식 element_model={electron['element_model']!r}, edge_model={electron['edge_model']!r}, 정공 edge_model={hole['edge_model']!r}")
    print(f"T3 ohmic 접촉 {list(contacts)}의 element_current_model이 모두 ElementElectronCurrent")


def test_T4_vsat_without_surface(ds):
    build(ds, (*BASE, KLA, ELEMENT, VSAT))
    elements = _element_models(ds)
    assert "mu_e_0" not in elements
    assert "mu_vsat_e" in elements
    print("\nT4 klaassen+element+vsat: mu_vsat_e 있음, mu_e_0 없음")


def test_T5_surface_without_vsat(ds):
    build(ds, (*BASE, KLA, ELEMENT, SURFACE))
    elements = _element_models(ds)
    assert "mu_vsat_e" not in elements
    assert "mu_e_0" in elements
    print("\nT5 klaassen+element+surface: mu_e_0 있음, mu_vsat_e 없음")


@pytest.mark.parametrize("combination", ALLOWED)
def test_allowed_combination_converges(ds, combination):
    """허용 조합은 조립·열평형에 이어 `top` 0.1 V 한 스텝(rel 1e-10)까지 수렴한다."""
    models = ALLOWED[combination]
    assert catalog.check(models, 2) == []
    build(ds, models)
    ds.set_parameter(device=DEVICE, name=bias_name("top"), value=0.1)
    info = _solve(ds, 1e10)
    print(f"\n{combination}: 열평형 수렴, top 0.1 V {len(info['iterations'])}회 수렴")
