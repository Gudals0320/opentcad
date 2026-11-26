"""엔진 extended 정밀도와 물리 조립(opentcad.physics.assemble·contacts).

기준 소자는 examples/diode1d.yaml과 같은 1D pn 다이오드(1 um, 접합 0.5 um, 양쪽 1e17 cm^-3, tau 1e-7 s).
기준값은 docs/testing.md 1단계 기준값 표(extended 정밀도).
"""

from __future__ import annotations

import numpy as np
import pytest

from opentcad.engine import EXTENDED_PARAMETERS, engine_info, load_devsim, set_precision
from opentcad.physics import assemble, contacts
from opentcad.physics.assemble import ContactSpec, DeviceSpec, RegionSpec

UM = 1e-4  # cm
NM = 1e-7  # cm
DEVICE = "diode1d"
CONTACTS = ("anode", "cathode")
MODELS = ("poisson", "continuity", "srh", "mobility.constant")

# DEVSIM 이름 -> 값. simple_physics.py:34-44, 127-141의 기본값과 같고, tau만 기준 소자 값(1e-7)이다.
K_B = 1.3806503e-23
Q = 1.6e-19
T = 300.0
PARAMS = {
    "Permittivity": 11.1 * 8.85e-14,
    "ElectronCharge": Q,
    "n_i": 1.0e10,
    "T": T,
    "kT": K_B * T,
    "V_t": K_B * T / Q,
    "mu_n": 400.0,
    "mu_p": 200.0,
    "n1": 1.0e10,
    "p1": 1.0e10,
    "taun": 1e-7,
    "taup": 1e-7,
}

# 기준값(testing.md 1단계 기준값 표, extended).
PSI_END = 0.417252  # V, psi(1 um) = +PSI_END, psi(0) = -PSI_END
I_06V = 6.2211e-1  # A/cm^2, anode 전체 전류 0.6 V


@pytest.fixture
def ds():
    """시작과 끝에 reset. 끝에서는 정밀도 파라미터도 먼저 꺼 같은 프로세스의 뒤 시험이 double로 돈다."""
    devsim = load_devsim()
    devsim.reset_devsim()
    yield devsim
    set_precision(devsim, False)
    devsim.reset_devsim()


def _parameters(ds) -> dict[str, object]:
    """세 정밀도 파라미터의 현재 값. 설정된 적이 없거나 reset으로 지워졌으면 None(= 기본 double)."""
    out: dict[str, object] = {}
    for name in EXTENDED_PARAMETERS:
        try:
            out[name] = ds.get_parameter(name=name)
        except ds.error:
            out[name] = None
    return out


def _build_mesh(ds) -> None:
    mesh = f"{DEVICE}_mesh"
    ds.create_1d_mesh(mesh=mesh)
    ds.add_1d_mesh_line(mesh=mesh, pos=0.0, ps=10 * NM, tag="left")
    ds.add_1d_mesh_line(mesh=mesh, pos=0.5 * UM, ps=1 * NM, tag="junction")
    ds.add_1d_mesh_line(mesh=mesh, pos=1.0 * UM, ps=10 * NM, tag="right")
    ds.add_1d_contact(mesh=mesh, name="anode", tag="left", material="metal")
    ds.add_1d_contact(mesh=mesh, name="cathode", tag="right", material="metal")
    ds.add_1d_region(mesh=mesh, material="Si", region="si", tag1="left", tag2="right")
    ds.finalize_mesh(mesh=mesh)
    ds.create_device(mesh=mesh, device=DEVICE)


def _x(ds) -> np.ndarray:
    return np.asarray(ds.get_node_model_values(device=DEVICE, region="si", name="x"))


def _solve(ds, relative_error: float = 1e-12) -> dict:
    return ds.solve(
        type="dc", info=True, absolute_error=1e10, relative_error=relative_error, maximum_iterations=30
    )


def _spec(tau: float) -> DeviceSpec:
    """기준 소자의 조립 명세. tau는 ``physics.params``의 덮어쓰기로 들어간다."""
    return DeviceSpec(
        device=DEVICE,
        dimension=1,
        models=MODELS,
        regions=(RegionSpec("si", "Si"),),
        contacts=tuple(ContactSpec(name, "si", "ohmic") for name in CONTACTS),
        temperature=T,
        overrides={"Si": {"taun": tau, "taup": tau}},
    )


def _equilibrium(ds, spec: DeviceSpec) -> None:
    """물리 조립 함수만으로 기준 다이오드 열평형을 푼다(메쉬 만들기 이외의 DEVSIM 호출은 하지 않는다)."""
    _build_mesh(ds)
    x = _x(ds)
    # 반열린 구간: 접합 노드(0.5 um)는 donor만 받는다.
    assemble.set_doping(ds, DEVICE, "si", np.where(x >= 0.5 * UM, 1e17, 0.0), np.where(x < 0.5 * UM, 1e17, 0.0))
    assemble.set_parameters(ds, spec)
    assemble.potential_only(ds, spec)
    assert ds.solve(type="dc", info=True, absolute_error=1.0, relative_error=1e-12, maximum_iterations=30)["converged"]
    assemble.drift_diffusion(ds, spec)
    assert _solve(ds)["converged"]


def _forward_anode_current(ds, v_end: float, step: float = 0.05) -> float:
    for k in range(1, round(v_end / step) + 1):
        contacts.set_bias(ds, DEVICE, "anode", round(k * step, 12))
        assert _solve(ds)["converged"], k
    return sum(contacts.contact_current(ds, DEVICE, "anode"))


def test_set_precision_sets_all_three_parameters(ds):
    """(a) set_precision(True)가 세 전역 파라미터를 모두 참으로, False가 모두 거짓으로 둔다."""
    set_precision(ds, True)
    assert _parameters(ds) == {name: True for name in EXTENDED_PARAMETERS}
    set_precision(ds, False)
    assert _parameters(ds) == {name: False for name in EXTENDED_PARAMETERS}


def test_reset_devsim_clears_extended_parameters(ds):
    """(a') reset_devsim()은 extended 파라미터를 지운다(= 기본 double로 돌아간다).

    관찰: 설정 전·reset 뒤 get_parameter는 'Cannot find parameter' 오류. set_precision(False) 뒤에는 False.
    실행 루프는 그래도 finally에서 set_precision(False) 뒤 reset_devsim()을 부른다(reset 동작에 기대지 않는다).
    """
    assert _parameters(ds) == {name: None for name in EXTENDED_PARAMETERS}
    set_precision(ds, True)
    assert all(_parameters(ds).values())
    ds.reset_devsim()
    after = _parameters(ds)
    print("reset_devsim 뒤 extended 파라미터:", after)
    assert after == {name: None for name in EXTENDED_PARAMETERS}


def test_engine_info_is_json_ready(ds):
    info = engine_info(ds)
    assert info["version"] == "2.12.0"
    assert set(info) == {"version", "direct_solver", "math_libraries", "extended_precision"}
    assert isinstance(info["math_libraries"], list)
    assert all(isinstance(m, str) for m in info["math_libraries"])
    assert info["extended_precision"] is True  # 빌드 지원 여부


def test_equilibrium_and_forward_current_match_reference_values(ds):
    """(b) 물리 조립 함수로 푼 열평형 psi(양끝)와 0.6 V anode 전류가 testing.md 기준값과 맞는다."""
    set_precision(ds, True)
    _equilibrium(ds, _spec(1e-7))
    for name, value in PARAMS.items():
        assert ds.get_parameter(device=DEVICE, region="si", name=name) == pytest.approx(value, rel=1e-12), name
    x = _x(ds)
    psi = np.asarray(ds.get_node_model_values(device=DEVICE, region="si", name="Potential"))
    psi_0, psi_end = psi[np.argmin(x)], psi[np.argmax(x)]
    assert psi_0 == pytest.approx(-PSI_END, abs=1e-6)
    assert psi_end == pytest.approx(PSI_END, abs=1e-6)

    anode_eq = sum(contacts.contact_current(ds, DEVICE, "anode"))
    i_06 = _forward_anode_current(ds, 0.6)
    assert i_06 == pytest.approx(I_06V, rel=1e-4)
    # 바이어스 파라미터가 실제로 설정됐다.
    assert ds.get_parameter(device=DEVICE, name=contacts.bias_name("anode")) == pytest.approx(0.6)
    assert contacts.bias_name("cathode") == "cathode_bias"
    print(f"psi(0) = {psi_0:.6f} V, psi(1 um) = {psi_end:.6f} V")
    print(f"I_anode(0 V) = {anode_eq:.3e} A/cm^2, I_anode(0.6 V) = {i_06:.6e} A/cm^2")


def test_overriding_parameters_changes_the_solution(ds):
    """덮어쓰기 확인: tau를 덮지 않은 기본값(1e-5)이면 0.6 V 전류가 기준값에서 상대 1e-4보다 크게 벗어난다."""
    set_precision(ds, True)
    _equilibrium(ds, _spec(1e-5))
    i_06 = _forward_anode_current(ds, 0.6)
    print(f"tau = 1e-5: I_anode(0.6 V) = {i_06:.6e} A/cm^2 (기준 tau = 1e-7: {I_06V:.4e})")
    assert abs(i_06 / I_06V - 1.0) > 1e-4
