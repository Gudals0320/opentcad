"""핵심 모델 모듈 등가 시험: 원본(devsim.python_packages.simple_physics 등)과 옮긴 함수가 같은 DEVSIM 상태를 만든다.

소자 o에는 원본을, 소자 n에는 opentcad.physics의 옮긴 함수를 부르고 `_equiv.snapshot`을 비트 단위로 비교한다.
선행 상태(해·파라미터, 앞 단계 모델)는 두 소자에 같은 호출(원본 함수)로 깐다.
"""

from __future__ import annotations

import numpy as np
import pytest
from _equiv import assert_same, devices_1d, devices_1d_two_regions, seed, snapshot

from opentcad.engine import load_devsim, set_precision
from opentcad.physics import contacts, continuity, interfaces, mobility_constant, poisson, srh
from opentcad.physics import model_create as mc

DEVICES = ("o", "n")
CONTACTS = ("a", "b")


@pytest.fixture
def ds():
    """시작과 끝에 reset. 끝에서는 정밀도 파라미터도 먼저 꺼 같은 프로세스의 뒤 시험이 double로 돈다."""
    devsim = load_devsim()
    devsim.reset_devsim()
    yield devsim
    set_precision(devsim, False)
    devsim.reset_devsim()


@pytest.fixture
def sp(ds):
    """원본 simple_physics(소자 o와 선행 상태에 쓴다). 원본은 모듈 수준에서 devsim 함수를 가져오므로 devsim을 불러온 뒤에 가져온다."""
    from devsim.python_packages import simple_physics

    return simple_physics


def _same(ds):
    assert_same(snapshot(ds, "o"), snapshot(ds, "n"))


def _setup_1d(ds, solutions=("Potential", "Electrons", "Holes")):
    devices_1d(ds)
    for device in DEVICES:
        seed(ds, device, "r", solutions)


def _potential_only_both(sp):
    """선행 상태: 두 소자에 원본 CreateSiliconPotentialOnly."""
    for device in DEVICES:
        sp.CreateSiliconPotentialOnly(device, "r")


def _drift_diffusion_both(sp):
    """선행 상태: 두 소자에 원본 전위만 + 드리프트-확산."""
    for device in DEVICES:
        sp.CreateSiliconPotentialOnly(device, "r")
        sp.CreateSiliconDriftDiffusion(device, "r")


def test_equiv_potential_only(ds, sp):
    """(1) CreateSiliconPotentialOnly 대 poisson.create_potential_only (Potential 해만 seed)."""
    _setup_1d(ds, solutions=("Potential",))
    sp.CreateSiliconPotentialOnly("o", "r")
    poisson.create_potential_only(ds, "n", "r")
    snap = snapshot(ds, "n")
    assert "region/r/equation/PotentialEquation" in snap
    assert "region/r/node/PotentialIntrinsicCharge:Potential" in snap
    _same(ds)


def test_equiv_potential_only_creates_missing_solution(ds, sp):
    """Potential 해가 없으면 두 쪽 다 해를 만든다(원본 동작 유지)."""
    devices_1d(ds)
    for device in DEVICES:
        seed(ds, device, "r", solutions=())
    sp.CreateSiliconPotentialOnly("o", "r")
    poisson.create_potential_only(ds, "n", "r")
    assert "region/r/node/Potential" in snapshot(ds, "n")
    _same(ds)


def test_equiv_drift_diffusion_assembly(ds, sp):
    """(2) CreateSiliconDriftDiffusion 대 create_dd_charge → bernoulli → srh → ECE → HCE (mu_n, mu_p)."""
    _setup_1d(ds)
    _potential_only_both(sp)
    sp.CreateSiliconDriftDiffusion("o", "r")
    poisson.create_dd_charge(ds, "n", "r")
    continuity.create_bernoulli(ds, "n", "r")
    srh.create_srh(ds, "n", "r")
    continuity.create_electron_equation(ds, "n", "r", mobility_constant.ELECTRON)
    continuity.create_hole_equation(ds, "n", "r", mobility_constant.HOLE)
    snap = snapshot(ds, "n")
    for key in (
        "region/r/edge/ElectronCurrent:Potential@n0",
        "region/r/edge/HoleCurrent:Electrons@n1",
        "region/r/node/USRH:Holes",
        "region/r/node/NCharge:Electrons",
        "region/r/equation/ElectronContinuityEquation",
        "region/r/equation/HoleContinuityEquation",
    ):
        assert key in snap
    _same(ds)


def test_equiv_drift_diffusion_with_mobility_edge_model_names(ds, sp):
    """(3) 이동도를 edge 모델 이름 mu_bulk_e·mu_bulk_h로 넘긴 같은 조립."""
    _setup_1d(ds)
    _potential_only_both(sp)
    for device in DEVICES:
        mc.create_edge_model(ds, device, "r", "mu_bulk_e", "400")
        mc.create_edge_model(ds, device, "r", "mu_bulk_h", "200")
    sp.CreateSiliconDriftDiffusion("o", "r", mu_n="mu_bulk_e", mu_p="mu_bulk_h")
    poisson.create_dd_charge(ds, "n", "r")
    continuity.create_bernoulli(ds, "n", "r")
    srh.create_srh(ds, "n", "r")
    continuity.create_electron_equation(ds, "n", "r", "mu_bulk_e")
    continuity.create_hole_equation(ds, "n", "r", "mu_bulk_h")
    _same(ds)


def test_equiv_ohmic_potential_contacts(ds, sp):
    """(4) CreateSiliconPotentialOnlyContact 대 contacts.create_ohmic_potential, 바이어스 0 설정 포함."""
    _setup_1d(ds, solutions=("Potential",))
    _potential_only_both(sp)
    for contact in CONTACTS:
        ds.set_parameter(device="o", name=f"{contact}_bias", value=0.0)
        contacts.set_bias(ds, "n", contact, 0.0)
        sp.CreateSiliconPotentialOnlyContact("o", "r", contact)
        contacts.create_ohmic_potential(ds, "n", "r", contact)
    snap = snapshot(ds, "n")
    assert "contact/a/equation/PotentialEquation" in snap
    assert "region/r/edge/contactcharge_edge" in snap
    _same(ds)


def test_equiv_ohmic_carrier_contacts(ds, sp):
    """(5) CreateSiliconDriftDiffusionAtContact 대 contacts.create_ohmic_dd."""
    _setup_1d(ds)
    _drift_diffusion_both(sp)
    for contact in CONTACTS:
        sp.CreateSiliconDriftDiffusionAtContact("o", "r", contact)
        contacts.create_ohmic_dd(ds, "n", "r", contact)
    snap = snapshot(ds, "n")
    assert "contact/b/equation/ElectronContinuityEquation" in snap
    assert "contact/b/equation/HoleContinuityEquation" in snap
    _same(ds)


def _setup_si_oxide(ds, sp):
    """r0은 Si(전위만), r1은 산화막. 계면 i, 접촉 a(r0)·b(r1)."""
    devices_1d_two_regions(ds)
    for device in DEVICES:
        seed(ds, device, "r0", solutions=("Potential",))
        seed(ds, device, "r1", solutions=("Potential",), oxide=True)
        sp.CreateSiliconPotentialOnly(device, "r0")


def test_equiv_oxide_potential_contact_and_interface(ds, sp):
    """(6) CreateOxidePotentialOnly("log_damp"), CreateOxideContact, CreateSiliconOxideInterface 대 옮긴 함수."""
    _setup_si_oxide(ds, sp)
    sp.CreateOxidePotentialOnly("o", "r1", "log_damp")
    poisson.create_insulator(ds, "n", "r1", "log_damp")
    ds.set_parameter(device="o", name="b_bias", value=0.0)
    contacts.set_bias(ds, "n", "b", 0.0)
    sp.CreateOxideContact("o", "r1", "b")
    contacts.create_oxide(ds, "n", "r1", "b")
    sp.CreateSiliconOxideInterface("o", "i")
    interfaces.create_potential_continuity(ds, "n", "i")
    snap = snapshot(ds, "n")
    for key in (
        "region/r1/equation/PotentialEquation",
        "contact/b/equation/PotentialEquation",
        "interface/i/equation/PotentialEquation",
        "interface/i/model/continuousPotential",
    ):
        assert key in snap
    _same(ds)


def test_equiv_insulator_default_update(ds, sp):
    """create_insulator의 기본 variable_update("default")도 원본 기본 인자와 같다."""
    _setup_si_oxide(ds, sp)
    sp.CreateOxidePotentialOnly("o", "r1")
    poisson.create_insulator(ds, "n", "r1")
    _same(ds)


def test_equiv_silicon_silicon_interface(ds, sp):
    """(7) CreateSiliconSiliconInterface 대 create_potential_continuity + create_carrier_continuity."""
    devices_1d_two_regions(ds)
    for device in DEVICES:
        for region in ("r0", "r1"):
            seed(ds, device, region)
            sp.CreateSiliconPotentialOnly(device, region)
            sp.CreateSiliconDriftDiffusion(device, region)
    sp.CreateSiliconSiliconInterface("o", "i")
    interfaces.create_potential_continuity(ds, "n", "i")
    interfaces.create_carrier_continuity(ds, "n", "i")
    snap = snapshot(ds, "n")
    for key in (
        "interface/i/equation/PotentialEquation",
        "interface/i/equation/ElectronContinuityEquation",
        "interface/i/equation/HoleContinuityEquation",
        "interface/i/model/continuousElectrons",
        "interface/i/model/continuousHoles",
    ):
        assert key in snap
    _same(ds)


def test_zero_generation_is_zero_and_has_srh_model_names(ds, sp):
    """(8) create_zero_generation: 생성항이 모두 0이고 도함수 모델이 있으며, 모델 이름은 CreateSRH가 만드는 것과 같다."""
    _setup_1d(ds)
    sp.CreateSRH("o", "r")
    continuity.create_zero_generation(ds, "n", "r")
    snap = snapshot(ds, "n")
    for name in ("USRH", "ElectronGeneration", "HoleGeneration"):
        assert not np.any(snap[f"region/r/node/{name}"])
        for variable in ("Electrons", "Holes"):
            assert not np.any(snap[f"region/r/node/{name}:{variable}"])
    node_names = lambda s: {k for k in s if k.startswith("region/r/node/")}  # noqa: E731
    assert node_names(snap) == node_names(snapshot(ds, "o"))
    # 값이 달라지는 것은 srh 쪽(USRH는 0이 아니다)뿐이라는 점도 확인해 시험이 자명하지 않음을 보인다.
    assert np.any(snapshot(ds, "o")["region/r/node/USRH"])


def test_assert_same_reports_electron_current_key_when_expression_differs(ds, sp):
    """식 하나가 다르면 assert_same이 그 키를 보고한다(이 시험들이 실패할 수 있음)."""
    _setup_1d(ds)
    _potential_only_both(sp)
    sp.CreateSiliconDriftDiffusion("o", "r")
    poisson.create_dd_charge(ds, "n", "r")
    continuity.create_bernoulli(ds, "n", "r")
    srh.create_srh(ds, "n", "r")
    continuity.create_electron_equation(ds, "n", "r", "mu_n")
    # 정공 전류를 mu_n(400)으로 만들어 O(mu_p = 200)와 다르게 한다.
    continuity.create_hole_equation(ds, "n", "r", "mu_n")
    with pytest.raises(AssertionError, match="HoleCurrent"):
        _same(ds)
