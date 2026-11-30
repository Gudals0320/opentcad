"""유효 전위 전류: 전자·정공이 느끼는 전위를 ψ + δ로 바꾼 Scharfetter-Gummel 전류, 오믹 접촉, SRH.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/simple_dd.py CreateElectronCurrent(36-55)·
CreateHoleCurrent(58-75), simple_physics.py CreateSiliconPotentialOnlyContact(189-253)·CreateSiliconDriftDiffusionAtContact(332-397)·
CreateSRH(256-266), Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식의 꼴은 그대로 두고 전자·정공 Bernoulli 인자(`vdiff_n`·`Bern01_n`, `vdiff_p`·`Bern01_p`)를 따로 만들며 접촉·SRH의 n_i를
n_ie로 바꾼다. 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
이 함수들은 켠 모델이 있는 실행에서만 부르고, 기존 continuity·srh·contacts가 만든 모델을 같은 이름으로 다시 정의한다.
유도 노트: effective_potential.md
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from types import ModuleType
from typing import TYPE_CHECKING

from opentcad.physics.contacts import bias_name, node_model_name
from opentcad.physics.model_create import (
    create_contact_node_model,
    create_edge_model,
    create_edge_model_derivatives,
    create_node_model,
    create_node_model_derivative,
    ensure_edge_from_node_model_exists,
)

if TYPE_CHECKING:
    from opentcad.physics.assemble import ModelNames


@dataclass(frozen=True)
class Shifts:
    """켠 모델이 정하는 유효 전위 보정의 노드 모델 이름(영역마다 같은 이름).

    ``delta_n``·``delta_p``는 ψ_eff = ψ + δ의 δ(V), ``n_ie``는 접촉·SRH가 n_i 대신 쓰는 유효 진성 농도(cm^-3)다.
    밴드갭 축소의 δ는 풀 변수에 기대지 않는다. Fermi-Dirac의 δ는 ``depends_n``·``depends_p``의 변수에 기대고,
    그 변수 v의 노드 모델 도함수 ``<δ>:<v>``가 있어야 한다(식 2). ``gamma_n``·``gamma_p``는 SRH가 곱하는 인자의
    노드 모델(없으면 1), ``fixed_*``는 δ에서 변수에 기대지 않는 부분의 노드 모델(없으면 "0"), ``ln_gamma_*``는
    접촉 농도 식 -> ln γ 식(접촉 노드에는 노드 모델이 없다)이다. ``ln_gamma_*``가 없으면 접촉은 ``delta_*``를 그대로 쓴다.
    """

    delta_n: str
    delta_p: str
    n_ie: str
    depends_n: tuple[str, ...] = ()
    depends_p: tuple[str, ...] = ()
    gamma_n: str | None = None
    gamma_p: str | None = None
    fixed_n: str = "0"
    fixed_p: str = "0"
    ln_gamma_n: Callable[[str], str] | None = None
    ln_gamma_p: Callable[[str], str] | None = None


def _create_bernoulli(
    ds: ModuleType, device: str, region: str, carrier: str, delta: str, depends: tuple[str, ...]
) -> None:
    """`vdiff_<c>`·`Bern01_<c>`와 손 도함수(식 2). δ가 기대는 변수 v마다 `…:v@n0/n1` 도함수 모델을 더한다."""
    vdiff, bern = f"vdiff_{carrier}", f"Bern01_{carrier}"
    create_edge_model(ds, device, region, vdiff, f"(Potential@n0 + {delta}@n0 - Potential@n1 - {delta}@n1)/V_t")
    create_edge_model(ds, device, region, f"{vdiff}:Potential@n0", "V_t^(-1)")
    create_edge_model(ds, device, region, f"{vdiff}:Potential@n1", f"-{vdiff}:Potential@n0")
    for variable in depends:
        ensure_edge_from_node_model_exists(ds, device, region, f"{delta}:{variable}")
        create_edge_model(ds, device, region, f"{vdiff}:{variable}@n0", f"{delta}:{variable}@n0/V_t")
        create_edge_model(ds, device, region, f"{vdiff}:{variable}@n1", f"-{delta}:{variable}@n1/V_t")
    create_edge_model(ds, device, region, bern, f"B({vdiff})")
    create_edge_model(ds, device, region, f"{bern}:Potential@n0", f"dBdx({vdiff}) * {vdiff}:Potential@n0")
    create_edge_model(ds, device, region, f"{bern}:Potential@n1", f"-{bern}:Potential@n0")
    for variable in depends:
        for end in ("n0", "n1"):
            create_edge_model(ds, device, region, f"{bern}:{variable}@{end}", f"dBdx({vdiff}) * {vdiff}:{variable}@{end}")


def create_currents(ds: ModuleType, device: str, region: str, shifts: Shifts, mobility: ModelNames) -> None:
    """유효 전위 Bernoulli 인자(식 2)와 `ElectronCurrent`·`HoleCurrent`(식 3)를 같은 이름으로 다시 정의한다."""
    for delta in (shifts.delta_n, shifts.delta_p):
        ensure_edge_from_node_model_exists(ds, device, region, delta)
    _create_bernoulli(ds, device, region, "n", shifts.delta_n, shifts.depends_n)
    _create_bernoulli(ds, device, region, "p", shifts.delta_p, shifts.depends_p)
    jn = (  # (식 3)
        f"ElectronCharge*{mobility.electron_edge_mobility}*EdgeInverseLength*V_t*"
        "kahan3(Electrons@n1*Bern01_n,  Electrons@n1*vdiff_n,  -Electrons@n0*Bern01_n)"
    )
    jp = (  # (식 3)
        f"-ElectronCharge*{mobility.hole_edge_mobility}*EdgeInverseLength*V_t*"
        "kahan3(Holes@n1*Bern01_p, -Holes@n0*Bern01_p, -Holes@n0*vdiff_p)"
    )
    create_edge_model(ds, device, region, "ElectronCurrent", jn)
    for variable in dict.fromkeys(("Electrons", "Potential", "Holes", *shifts.depends_n)):  # δ_n이 기대는 변수(예: density gradient의 Le)
        create_edge_model_derivatives(ds, device, region, "ElectronCurrent", jn, variable)
    create_edge_model(ds, device, region, "HoleCurrent", jp)
    for variable in dict.fromkeys(("Holes", "Potential", "Electrons", *shifts.depends_p)):
        create_edge_model_derivatives(ds, device, region, "HoleCurrent", jp, variable)


def create_contact_models(ds: ModuleType, device: str, contact: str, shifts: Shifts) -> None:
    """오믹 접촉 전위(식 4)와 접촉 캐리어(식 5)를 같은 이름으로 다시 정의한다. 도함수 모델(문자열 "1")은 그대로 둔다."""
    nie = shifts.n_ie
    celec = f"(1e-10 + 0.5*abs(NetDoping+(NetDoping^2 + 4 * {nie}^2)^(0.5)))"  # c_e
    chole = f"(1e-10 + 0.5*abs(-NetDoping+(NetDoping^2 + 4 * {nie}^2)^(0.5)))"  # c_h
    delta_n, delta_p, gamma_n, gamma_p = shifts.delta_n, shifts.delta_p, "", ""
    if shifts.ln_gamma_n is not None:  # Fermi-Dirac: 접촉 농도에서 ln γ를 계산한다(식 4, 식 5)
        delta_n = f"({shifts.fixed_n} + V_t*({shifts.ln_gamma_n(celec)}))"
        gamma_n = f"*exp({shifts.ln_gamma_n(celec)})"
    if shifts.ln_gamma_p is not None:
        delta_p = f"({shifts.fixed_p} - V_t*({shifts.ln_gamma_p(chole)}))"
        gamma_p = f"*exp({shifts.ln_gamma_p(chole)})"
    potential = (  # (식 4)
        f"Potential -{bias_name(contact)} + ifelse(NetDoping > 0, "
        f"    {delta_n} - V_t*log({celec}/n_i), "
        f"    {delta_p} + V_t*log({chole}/n_i))"
    )
    create_contact_node_model(ds, device, contact, node_model_name(contact), potential)
    electrons = f"Electrons - ifelse(NetDoping > 0, {celec}, {nie}^2{gamma_p}/{chole})"  # (식 5)
    holes = f"Holes - ifelse(NetDoping < 0, +{chole}, +{nie}^2{gamma_n}/{celec})"  # (식 5)
    create_contact_node_model(ds, device, contact, f"{contact}nodeelectrons", electrons)
    create_contact_node_model(ds, device, contact, f"{contact}nodeholes", holes)


def create_srh(ds: ModuleType, device: str, region: str, shifts: Shifts) -> None:
    """SRH 재결합률과 생성항을 n_ie,eff로 다시 정의한다(식 6). 모델 이름·도함수는 srh.create_srh와 같다."""
    nie = shifts.n_ie
    gamma_n = f"*{shifts.gamma_n}" if shifts.gamma_n else ""
    gamma_p = f"*{shifts.gamma_p}" if shifts.gamma_p else ""
    usrh = (  # (식 6)
        f"(Electrons*Holes - {nie}^2{gamma_n}{gamma_p})/"
        f"(taup*(Electrons + n1*{nie}/n_i{gamma_n}) + taun*(Holes + p1*{nie}/n_i{gamma_p}))"
    )
    gn = "-ElectronCharge * USRH"
    gp = "+ElectronCharge * USRH"
    create_node_model(ds, device, region, "USRH", usrh)
    create_node_model(ds, device, region, "ElectronGeneration", gn)
    create_node_model(ds, device, region, "HoleGeneration", gp)
    for variable in dict.fromkeys(("Electrons", "Holes", *shifts.depends_n, *shifts.depends_p)):  # γ가 기대는 변수(예: Le)
        create_node_model_derivative(ds, device, region, "USRH", usrh, variable)
        create_node_model_derivative(ds, device, region, "ElectronGeneration", gn, variable)
        create_node_model_derivative(ds, device, region, "HoleGeneration", gp, variable)
