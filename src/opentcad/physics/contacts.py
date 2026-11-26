"""접촉: 오믹 접촉(전위·캐리어 평형값), 산화막 접촉, 바이어스 설정과 접촉 전류.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/simple_physics.py celec_model·chole_model(31-32),
GetContactBiasName(47-48), GetContactNodeModelName(51-52), CreateOxideContact(77-106),
CreateSiliconPotentialOnlyContact(189-253), CreateSiliconDriftDiffusionAtContact(332-397),
Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식·이름은 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
is_circuit 경로(회로 노드)와 PrintCurrents는 옮기지 않았다. set_bias·contact_current는 원본에 없는 얇은 도우미다.
유도 노트: contacts.md
"""

from __future__ import annotations

from types import ModuleType

from opentcad.physics.continuity import ELECTRON_CONTINUITY, HOLE_CONTINUITY
from opentcad.physics.model_create import (
    create_contact_node_model,
    create_contact_node_model_derivative,
    create_edge_model,
    create_edge_model_derivatives,
    in_edge_model_list,
)

CELEC = "(1e-10 + 0.5*abs(NetDoping+(NetDoping^2 + 4 * n_i^2)^(0.5)))"  # (식 1)
CHOLE = "(1e-10 + 0.5*abs(-NetDoping+(NetDoping^2 + 4 * n_i^2)^(0.5)))"  # (식 1)

CONTACT_CHARGE_EDGE = "contactcharge_edge"


def bias_name(contact: str) -> str:
    """전극 바이어스를 담는 DEVSIM 전역 파라미터 이름(`<전극>_bias`, 식 5)."""
    return "{0}_bias".format(contact)


def node_model_name(contact: str) -> str:
    """접촉 노드 모델 이름(`<전극>nodemodel`)."""
    return "{0}nodemodel".format(contact)


def _create_contact_charge_edge(ds: ModuleType, device: str, region: str) -> None:
    """접촉 전하를 구하는 edge 모델 `contactcharge_edge`(= Permittivity*ElectricField)가 없으면 만든다."""
    if not in_edge_model_list(ds, device, region, CONTACT_CHARGE_EDGE):
        create_edge_model(ds, device, region, CONTACT_CHARGE_EDGE, "Permittivity*ElectricField")
        create_edge_model_derivatives(
            ds, device, region, CONTACT_CHARGE_EDGE, "Permittivity*ElectricField", "Potential"
        )


def create_ohmic_potential(ds: ModuleType, device: str, region: str, contact: str) -> None:
    """오믹 접촉의 전위 조건(식 2). 접촉 노드에서 ψ = V_bias + 평형 전위. 도함수는 문자열 "1"로 직접 지정한다."""
    _create_contact_charge_edge(ds, device, region)

    contact_model = "Potential -{0} + ifelse(NetDoping > 0, " "    -V_t*log({1}/n_i), " "    V_t*log({2}/n_i))".format(
        bias_name(contact), CELEC, CHOLE
    )

    contact_model_name = node_model_name(contact)
    create_contact_node_model(ds, device, contact, contact_model_name, contact_model)
    create_contact_node_model(ds, device, contact, "{0}:{1}".format(contact_model_name, "Potential"), "1")

    ds.contact_equation(
        device=device,
        contact=contact,
        name="PotentialEquation",
        node_model=contact_model_name,
        edge_model="",
        node_charge_model="",
        edge_charge_model=CONTACT_CHARGE_EDGE,
        node_current_model="",
        edge_current_model="",
    )


def create_ohmic_dd(ds: ModuleType, device: str, region: str, contact: str) -> None:
    """오믹 접촉의 캐리어 조건(식 3, 4). 접촉 노드의 n·p를 평형값에 묶고 접촉 전류(edge 전류)를 적분한다.

    도함수는 문자열 "1"로 직접 지정한다(ifelse를 simplify하면 오래 걸린다는 원본 주석).
    """
    contact_electrons_model = "Electrons - ifelse(NetDoping > 0, {0}, n_i^2/{1})".format(CELEC, CHOLE)
    contact_holes_model = "Holes - ifelse(NetDoping < 0, +{1}, +n_i^2/{0})".format(CELEC, CHOLE)
    contact_electrons_name = "{0}nodeelectrons".format(contact)
    contact_holes_name = "{0}nodeholes".format(contact)

    create_contact_node_model(ds, device, contact, contact_electrons_name, contact_electrons_model)
    create_contact_node_model(ds, device, contact, "{0}:{1}".format(contact_electrons_name, "Electrons"), "1")

    create_contact_node_model(ds, device, contact, contact_holes_name, contact_holes_model)
    create_contact_node_model(ds, device, contact, "{0}:{1}".format(contact_holes_name, "Holes"), "1")

    ds.contact_equation(
        device=device,
        contact=contact,
        name="ElectronContinuityEquation",
        node_model=contact_electrons_name,
        edge_current_model="ElectronCurrent",
    )

    ds.contact_equation(
        device=device,
        contact=contact,
        name="HoleContinuityEquation",
        node_model=contact_holes_name,
        edge_current_model="HoleCurrent",
    )


def create_oxide(ds: ModuleType, device: str, region: str, contact: str) -> None:
    """산화막 접촉(식 6). 접촉 노드에서 ψ = V_bias(일함수 없음). 도함수는 simplify(diff())로 만든다."""
    contact_bias_name = bias_name(contact)
    contact_model_name = node_model_name(contact)
    eq = "Potential - {0}".format(contact_bias_name)
    create_contact_node_model(ds, device, contact, contact_model_name, eq)
    create_contact_node_model_derivative(ds, device, contact, contact_model_name, eq, "Potential")

    _create_contact_charge_edge(ds, device, region)

    ds.contact_equation(
        device=device,
        contact=contact,
        name="PotentialEquation",
        node_model=contact_model_name,
        edge_charge_model=CONTACT_CHARGE_EDGE,
    )


def set_bias(ds: ModuleType, device: str, contact: str, value: float) -> None:
    """전극 바이어스(V)를 설정한다."""
    ds.set_parameter(device=device, name=bias_name(contact), value=float(value))


def contact_current(ds: ModuleType, device: str, contact: str) -> tuple[float, float]:
    """전극 전류 (전자, 정공). 전극에서 소자 안으로 흘러드는 방향이 +, 1D 단위는 A/cm^2(식 7)."""
    i_n = ds.get_contact_current(device=device, contact=contact, equation=ELECTRON_CONTINUITY)
    i_p = ds.get_contact_current(device=device, contact=contact, equation=HOLE_CONTINUITY)
    return i_n, i_p
