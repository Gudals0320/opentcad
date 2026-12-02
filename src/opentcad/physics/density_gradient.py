"""전자 density gradient: 양자 보정 전위 Λ_n(해 `Le`)의 방정식, 산화막 계면 경계, 두 단계 꼴, DG 평형 SRH 인자, S4-5·S6-3 어림.

출처: devsim_density_gradient 58bc1bb dg_common.py set_dg_parameters·setup_atox·setup_log_si_potential_only·setup_log_si·
setup_dg_edge·setup_dg_volume·setup_edge_volume·setup_dg_equation·setup_dg_contact, dg_physics.py CreateSiliconPotentialOnly
(IntrinsicElectrons 꼴), test_1d.py ActivateLe2, Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 드리프트-확산 단계 ln n 기울기의 부호를 전위 전용 꼴에 맞췄다(density_gradient.md 식 3). 전자만 옮기고 정공·산화막 Λ 식은 없다.
½|∇ln n|² 항은 dim × del_log_n2를 내장 EdgeNodeVolume(EC·EL/(2·dim))으로 적분해 모든 차원에서 0.5·EC·EL 적분이 된다
(원본 setup_edge_volume은 내장 이름을 다시 정의하고 그 2D 0.25는 이 항을 절반으로 센다, 식 2).
계수의 ħ·m_0는 숫자로, q는 `ElectronCharge`, Γ·질량비·장벽은 `dg_*` 파라미터다. 진성 농도의 지수 80 상한과 `V_t_edge`는 쓰지 않는다.
SRH는 DG 평형 꼴(식 8)로 다시 정의한다(effective_potential.py). 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다.
어림 함수는 devsim 없이 쓰는 순수 함수다.
유도 노트: density_gradient.md
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping, Sequence
from types import ModuleType
from typing import TYPE_CHECKING

import numpy as np

from opentcad.physics import models
from opentcad.physics.effective_potential import Shifts
from opentcad.physics.model_create import (
    BUILTIN_EDGE_VOLUME,
    create_contact_node_model,
    create_edge_model,
    create_node_model,
    create_node_model_derivative,
    create_solution,
)
from opentcad.physics.params import CONSTANTS, MATERIAL_CLASS, parse_overrides, resolve_material
from opentcad.structure.geometry import mosfet_geometry

if TYPE_CHECKING:
    from opentcad.structure import Structure

NAME = models.DENSITY_GRADIENT
VARIABLE = "Le"
EQUATION = "Lambda_e"
AT_OXIDE = "AtOx"
# 내장 EdgeNodeVolume이 EdgeCouple·EdgeLength/(2·dim)과 이 상대 차 안이어야 dim × del_log_n2 적분이 맞다(식 2 항등식 검사).
EDGE_VOLUME_TOLERANCE = 1e-12

# 열평형 연속 단계(식 5): (Γ_n, Γ_nox) = 인자 × 파라미터 값. 인자 0은 Λ_n = 0이 바로 해다.
GAMMA = ("dg_gamma_n", "dg_gamma_nox")
CONTINUATION = (0.0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0)
CONTINUATION_LABEL = "density_gradient"  # solver_log.csv의 contact 칸(bias 칸은 인자)

# 드리프트-확산 단계의 유효 전위 보정(식 6)과 SRH 인자(식 8). 노드 모델 이름은 영역마다 같다.
SHIFTS = Shifts(delta_n="DG_dn", delta_p="DG_dp", n_ie="n_i", depends_n=(VARIABLE,), gamma_n="DG_gn")

_HBAR = repr(CONSTANTS["hbar"].value)
_M0 = repr(CONSTANTS["m_0"].value)


def _create_coefficients(ds: ModuleType, device: str, region: str) -> None:
    """계수 노드 모델 b_n·b_nox·x_np(식 5)와 b_n의 edge 산술 평균 b_ne."""
    create_node_model(ds, device, region, "b_n", f"(1e4*dg_gamma_n*{_HBAR}^2)/(ElectronCharge*6*dg_m_n*{_M0})")  # (식 5)
    create_node_model(ds, device, region, "b_nox", f"1e4*dg_gamma_nox*{_HBAR}^2/(6*ElectronCharge*dg_m_nox*{_M0})")  # (식 5)
    create_node_model(  # (식 5)
        ds, device, region, "x_np", f"1e2*{_HBAR}/(2*dg_m_tunnel*{_M0}*ElectronCharge*dg_barrier_n)^0.5"
    )
    ds.edge_average_model(device=device, region=region, node_model="b_n", edge_model="b_ne", average_type="arithmetic")


def set_at_oxide(ds: ModuleType, device: str, region: str, interfaces: Iterable[str]) -> None:
    """노드 해 `AtOx`: ``interfaces``(반도체–절연체 계면) 가운데 이 영역에 닿는 계면의 노드에서 1, 나머지 0(식 4)."""
    create_solution(ds, device, region, AT_OXIDE)
    values = [0.0] * len(ds.get_node_model_values(device=device, region=region, name="node_index"))
    for interface in interfaces:
        sides = ds.get_region_list(device=device, interface=interface)
        if region not in sides:
            continue
        side = "r0" if sides[0] == region else "r1"
        ds.interface_model(device=device, interface=interface, name="dg_iindex", equation=f"node_index@{side}")
        for index in ds.get_interface_model_values(device=device, interface=interface, name="dg_iindex"):
            values[int(index)] = 1.0
    ds.set_node_values(device=device, region=region, name=AT_OXIDE, values=values)


def _create_edge_terms(ds: ModuleType, device: str, region: str, variables: tuple[str, ...]) -> None:
    """flux `del_log_n1`·edge 부피 `del_log_n2`와 ``variables``의 도함수(식 2, setup_dg_edge 식).

    내장 EdgeNodeVolume(EC·EL/(2·dim))으로 적분하므로 `del_log_n2`와 그 도함수는 원본 식의 dim배다(식 2).
    """
    dim = ds.get_dimension(device=device)
    flux = "0.5*b_ne*d_l_n"
    create_edge_model(ds, device, region, "del_log_n1", flux)  # (식 2)
    for variable in variables:
        for end in ("n0", "n1"):
            create_edge_model(ds, device, region, f"del_log_n1:{variable}@{end}", f"{flux}:{variable}@{end}")
    create_edge_model(ds, device, region, "del_log_n2", f"{dim}*(0.25*b_ne*1e8*(1e-4*d_l_n)^2)")  # (식 2) dim × 원본 식
    derivative = "0.50*b_ne*d_l_n*d_l_n"
    for variable in variables:
        for end in ("n0", "n1"):
            create_edge_model(ds, device, region, f"del_log_n2:{variable}@{end}", f"{dim}*({derivative}:{variable}@{end})")  # (식 2)


def create_density_gradient(ds: ModuleType, device: str, region: str, interfaces: Iterable[str]) -> None:
    """전위 전용 단계의 Λ_n 방정식 `Lambda_e`를 반도체 영역 하나에 만든다(식 1–6).

    해 `Le`, `AtOx`(식 4), 계수(식 5), edge 부피 파라미터(내장 EdgeNodeVolume), Λ_n을 넣은 진성 농도(식 6), 전위 꼴 ln n 기울기(식 3), flux·edge 부피·노드 항(식 2)을
    만들고 IntrinsicElectrons·IntrinsicHoles·IntrinsicCharge·PotentialIntrinsicCharge를 같은 이름으로 다시 정의한다. ``interfaces``는
    반도체–절연체 계면 이름이다. poisson.create_potential_only 뒤에 부른다. Γ는 영역 파라미터 `dg_gamma_n`·`dg_gamma_nox` 값이다.
    """
    create_solution(ds, device, region, VARIABLE)
    set_at_oxide(ds, device, region, interfaces)
    _create_coefficients(ds, device, region)
    for node in (0, 1):  # (식 2) 내장 이름을 명시한다(다시 정의하지 않는다)
        ds.set_parameter(device=device, region=region, name=f"edge_node{node}_volume_model", value=BUILTIN_EDGE_VOLUME)

    for name, expression in (  # (식 6)
        ("IntrinsicElectrons", "n_i*exp((Potential-Le)/V_t)"),
        ("IntrinsicHoles", "n_i*exp(-Potential/V_t)"),
        ("IntrinsicCharge", "kahan3(IntrinsicHoles, -IntrinsicElectrons, NetDoping)"),
        ("PotentialIntrinsicCharge", "-ElectronCharge * IntrinsicCharge"),
    ):
        create_node_model(ds, device, region, name, expression)
        create_node_model_derivative(ds, device, region, name, expression, "Potential", VARIABLE)

    for name, expression in (  # (식 3) 전위 전용 꼴
        ("d_l_n", "EdgeInverseLength*(((Potential@n1 - Potential@n0) + (Le@n0 - Le@n1))/V_t)"),
        ("d_l_n:Potential@n0", "-EdgeInverseLength/V_t"),
        ("d_l_n:Potential@n1", "EdgeInverseLength/V_t"),
        ("d_l_n:Le@n0", "EdgeInverseLength/V_t"),
        ("d_l_n:Le@n1", "-EdgeInverseLength/V_t"),
    ):
        create_edge_model(ds, device, region, name, expression)
    _create_edge_terms(ds, device, region, ("Potential", VARIABLE))
    create_node_model(ds, device, region, "Le_eqn", "Le - AtOx*b_nox*SurfaceArea/(NodeVolume*x_np)")  # (식 2, 식 4)
    create_node_model(ds, device, region, "Le_eqn:Le", "1")
    ds.equation(
        device=device, region=region, name=EQUATION, variable_name=VARIABLE,
        edge_model="del_log_n1", edge_volume_model="del_log_n2", node_model="Le_eqn", variable_update="default",
    )


def create_contact(ds: ModuleType, device: str, contact: str) -> None:
    """오믹 접촉에서 Λ_n = 0(식 4, setup_dg_contact): 접촉 노드 모델 `Lambda_e_<접촉>` = Le와 contact 방정식 `Lambda_e`."""
    model = f"{EQUATION}_{contact}"
    create_contact_node_model(ds, device, contact, model, VARIABLE)
    create_contact_node_model(ds, device, contact, f"{model}:{VARIABLE}", "1")
    ds.contact_equation(device=device, contact=contact, name=EQUATION, node_model=model)


def create_drift_diffusion(ds: ModuleType, device: str, region: str) -> Shifts:
    """드리프트-확산 단계: ln n 기울기를 전자 농도 꼴로 다시 정의하고(식 3) 유효 전위 보정·SRH 인자 노드 모델(식 6, 식 8)을 만든다.

    `Lambda_e` 방정식은 모델 이름으로 이 꼴을 쓴다. 돌려주는 보정은 effective_potential.create_currents·create_srh에 넘긴다.
    """
    for name, expression in (  # (식 3) 드리프트-확산 꼴(부호는 전위 전용 꼴과 같다)
        ("d_l_n", "log(Electrons@n1/Electrons@n0)*EdgeInverseLength"),
        ("d_l_n:Electrons@n0", "-(Electrons@n0^(-1))*EdgeInverseLength"),
        ("d_l_n:Electrons@n1", "(Electrons@n1^(-1))*EdgeInverseLength"),
        ("d_l_n:Potential@n0", "0"),  # 전위 전용 꼴의 도함수를 지운다
        ("d_l_n:Potential@n1", "0"),
        ("d_l_n:Le@n0", "0"),
        ("d_l_n:Le@n1", "0"),
    ):
        create_edge_model(ds, device, region, name, expression)
    _create_edge_terms(ds, device, region, ("Electrons",))
    create_node_model(ds, device, region, SHIFTS.delta_n, "-Le")  # (식 6) δ_n = −Λ_n
    create_node_model(ds, device, region, f"{SHIFTS.delta_n}:{VARIABLE}", "-1")
    create_node_model(ds, device, region, SHIFTS.delta_p, "0")  # 정공은 고전
    create_node_model(ds, device, region, SHIFTS.gamma_n, "exp(-Le/V_t)")  # (식 8)
    create_node_model(ds, device, region, f"{SHIFTS.gamma_n}:{VARIABLE}", f"-{SHIFTS.gamma_n}/V_t")
    return SHIFTS


# 순수 함수(devsim 없음): edge 부피 항등식, 계수, S4-5·S6-3 어림, 다이오드 어림 ------------------------------------


def edge_volume_deviation(
    edge_node_volume: Sequence[float], edge_couple: Sequence[float], edge_length: Sequence[float], dimension: int
) -> float:
    """내장 EdgeNodeVolume의 항등식 벗어남 max|ENV − EC·EL/(2·dim)| / max|ENV| (식 2). 빈 배열은 0이다."""
    volume = np.asarray(edge_node_volume, dtype=float)
    if volume.size == 0:
        return 0.0
    expected = np.asarray(edge_couple, dtype=float) * np.asarray(edge_length, dtype=float) / (2 * dimension)
    return float(np.max(np.abs(volume - expected)) / np.max(np.abs(volume)))


def coefficients(parameters: Mapping[str, float]) -> tuple[float, float, float]:
    """(b_n, b_nox, x_np) = (V·cm², V·cm², cm) (식 5). ``parameters``는 `dg_*` 값이다."""
    hbar, m_0, q = CONSTANTS["hbar"].value, CONSTANTS["m_0"].value, CONSTANTS["q"].value
    b_n = 1e4 * parameters["dg_gamma_n"] * hbar**2 / (6.0 * q * parameters["dg_m_n"] * m_0)
    b_nox = 1e4 * parameters["dg_gamma_nox"] * hbar**2 / (6.0 * q * parameters["dg_m_nox"] * m_0)
    x_np = 1e2 * hbar / math.sqrt(2.0 * parameters["dg_m_tunnel"] * m_0 * q * parameters["dg_barrier_n"])
    return b_n, b_nox, x_np


def _semiconductor_parameters(structure: Structure, extra: tuple[str, ...] = ()) -> dict[str, float]:
    material = next(r.material for r in structure.regions if MATERIAL_CLASS.get(r.material) == "semiconductor")
    overrides = parse_overrides(structure.physics.params or {})[0].get(material)
    return {n: r.value for n, r in resolve_material(material, overrides, models=(NAME, *extra)).items()}


def _material_eps(structure: Structure, region: str) -> float:
    material = next(r.material for r in structure.regions if r.name == region)
    overrides = parse_overrides(structure.physics.params or {})[0].get(material)
    return resolve_material(material, overrides)["eps_r"].value * CONSTANTS["eps_0"].value


# 식 7의 Si 부띠: (m_z, 겹침 g, 상태 밀도 질량 m_d), m_0 단위(Ando–Fowler–Stern 1982). 첫째가 바닥 부띠 E_0다.
SUBBANDS = ((0.916, 2, 0.19), (0.19, 4, 0.417))


def estimate_vth_shift(structure: Structure) -> float:
    """S4-5 어림: density gradient 켬의 문턱 전압 이동 ΔV_th = Δψ_s (1 + C_dep/C_ox), V (식 7).

    MOSFET 구조의 기판 acceptor 농도·t_ox·유전율에서 삼각 우물 바닥 부띠 둘(Δ2·Δ4)로 계산한다. N_c는 Fermi–Dirac 파라미터 표의 값이다.
    """
    geometry = mosfet_geometry(structure)
    p = _semiconductor_parameters(structure, (models.FERMI_DIRAC,))
    q, k = CONSTANTS["q"].value, CONSTANTS["k"].value
    hbar, m_0 = CONSTANTS["hbar"].value, CONSTANTS["m_0"].value
    kt = k * structure.temperature
    v_t = kt / q
    eps_si = _material_eps(structure, geometry.semiconductor_region)
    eps_ox = _material_eps(structure, geometry.gate_region)
    n_a = geometry.n_a
    phi_f = v_t * math.log(n_a / p["n_i"])
    q_dep = math.sqrt(2.0 * eps_si * q * n_a * 2.0 * phi_f)  # C/cm²
    e_s = q_dep / eps_si  # V/cm
    energies = [(hbar**2 / (2.0 * m_z * m_0)) ** (1.0 / 3.0) * (9.0 * math.pi * q * e_s * 1e2 / 8.0) ** (2.0 / 3.0) for m_z, _, _ in SUBBANDS]
    n_2d = [g * m_d * m_0 * kt / (math.pi * hbar**2) * 1e-4 for _, g, m_d in SUBBANDS]  # cm^-2
    classical = p["N_c"] * v_t / e_s  # cm^-2, N_c kT/(q E_s)
    total = sum(n * math.exp(-(e - energies[0]) / kt) for n, e in zip(n_2d, energies, strict=True))
    shift = energies[0] / q - v_t * math.log(total / classical)  # (식 7) Δψ_s
    w_dep = math.sqrt(2.0 * eps_si * 2.0 * phi_f / (q * n_a))
    return shift * (1.0 + (eps_si / w_dep) / (eps_ox / geometry.t_ox))  # (식 7)


def estimate_subband_shift(thickness: float, width: float) -> float:
    """S6-3 어림: 나노시트 바닥 부띠 E_1/q = ħ²π²/(2 m_l T²) + ħ²π²/(2 m_t W²), V (식 10).

    ``thickness``(T)·``width``(W)는 cm다. (100) Si Δ2 골짜기: 두께 방향 m_l은 SUBBANDS[0]의 m_z, 폭 방향 m_t는 같은 골짜기의
    상태 밀도 질량 m_d(= 횡 질량)다. 무한 우물 두 방향의 바닥 에너지 합이고 자릿수만 본다.
    """
    hbar, m_0, q = CONSTANTS["hbar"].value, CONSTANTS["m_0"].value, CONSTANTS["q"].value
    m_l, _, m_t = SUBBANDS[0]
    energy = sum(hbar**2 * math.pi**2 / (2.0 * mass * m_0 * (1e-2 * length) ** 2)  # (식 10), cm → m
                 for mass, length in ((m_l, thickness), (m_t, width)))
    return energy / q


def estimate_diode_low_bias(structure: Structure) -> float:
    """바뀌지 않을 곳의 진단 어림: 1D 다이오드 낮은 정방향(바이어스 0 극한) 전류의 켬/끔 상대 차 ΔI/I = b_n E_m²/(8 V_t³) (식 9).

    반도체 영역이 하나이고 donor·acceptor 구간이 하나씩인 1D 다이오드만 받는다.
    """
    semiconductors = [r for r in structure.regions if MATERIAL_CLASS.get(r.material) == "semiconductor"]
    if structure.dimension != 1 or len(semiconductors) != 1:
        raise ValueError("어림은 반도체 영역이 하나인 1D 다이오드만 받는다")
    region = semiconductors[0]
    donors = [d for d in structure.doping if d.region == region.name and d.species == "donor"]
    acceptors = [d for d in structure.doping if d.region == region.name and d.species == "acceptor"]
    if len(donors) != 1 or len(acceptors) != 1:
        raise ValueError("어림은 donor 구간과 acceptor 구간이 하나씩이어야 한다")
    p = _semiconductor_parameters(structure)
    q, k = CONSTANTS["q"].value, CONSTANTS["k"].value
    v_t = k * structure.temperature / q
    eps_si = p["eps_r"] * CONSTANTS["eps_0"].value
    n_a, n_d = acceptors[0].conc, donors[0].conc
    v_bi = v_t * math.log(n_a * n_d / p["n_i"] ** 2)
    e_m = math.sqrt(2.0 * q * v_bi * n_a * n_d / (eps_si * (n_a + n_d)))
    return coefficients(p)[0] * e_m**2 / (8.0 * v_t**3)  # (식 9)
