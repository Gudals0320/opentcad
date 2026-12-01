"""요소 기반 연속: 요소 전류 모델로 전자(와 켜 두면 정공) 연속 방정식과 접촉 방정식을 다시 정의한다(2D·3D).

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/mos_physics.py
CreateElementElectronCurrent2d(155-161), CreateElementElectronContinuityEquation(13-26),
CreateElementContactElectronContinuityEquation(30-41), Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식·이름·인자는 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
정공: 같은 파일 CreateElementHoleCurrent2d(164-170)의 식과 devsim_3dmos(커밋 405b05806c7f8843e21589eccb59024334367cab)
ieee/newmodels/mos_physics.py CreateElementHoleCurrent(162-166), CreateElementHoleContinuityEquation(26-32),
CreateElementContactHoleContinuityEquation(45-52), Copyright DEVSIM LLC, Apache-2.0.
정공 전류 식은 2.12.0의 vdiff 꼴(3dmos는 vdiff 대신 EdgeLength*전계/V_t를 받는다). 요소 도함수는 차원에 따라
`@en0..@en2`(2D)·`@en0..@en3`(3D)를 만든다(model_create.create_element_model_derivative).
유도 노트: element_continuity.md
"""

from __future__ import annotations

from types import ModuleType

from opentcad.physics.model_create import create_element_model, create_element_model_derivative

CURRENT = "ElementElectronCurrent"
HOLE_CURRENT = "ElementHoleCurrent"


def create_electron_current(ds: ModuleType, device: str, region: str, name: str, mobility: str) -> None:
    """요소 전자 전류 모델 `name`(식 1)과 Electrons·Holes·Potential 도함수를 만든다.

    `mobility`는 요소 이동도 모델 이름이다(속도 포화 `mu_vsat_e`, 상수 `mu_n` 등).
    Bernoulli edge 모델(`Bern01`, `vdiff`)과 `EdgeInverseLength`가 영역에 먼저 있어야 한다.
    """
    Jn = "ElectronCharge*{0}*EdgeInverseLength*V_t*kahan3(Electrons@en1*Bern01,  Electrons@en1*vdiff,  -Electrons@en0*Bern01)".format(
        mobility
    )
    create_element_model(ds, device, region, name, Jn)
    for i in ("Electrons", "Holes", "Potential"):
        create_element_model_derivative(ds, device, region, name, Jn, i)


def create_electron_equation(ds: ModuleType, device: str, region: str, current_model: str) -> None:
    """영역의 `ElectronContinuityEquation`을 요소 전류 `current_model`을 쓰는 꼴로 바꾼다(식 2).

    같은 이름의 edge 기반 방정식이 이미 있으면 이 호출이 그것을 대체한다.
    """
    ds.equation(
        device=device,
        region=region,
        name="ElectronContinuityEquation",
        variable_name="Electrons",
        time_node_model="NCharge",
        node_model="ElectronGeneration",
        element_model=current_model,
        variable_update="positive",
    )


def create_contact(ds: ModuleType, device: str, contact: str, current_model: str) -> None:
    """접촉의 `ElectronContinuityEquation`을 요소 전류 `current_model`을 쓰는 꼴로 바꾼다(식 3)."""
    contact_electrons_name = "{0}nodeelectrons".format(contact)
    ds.contact_equation(
        device=device,
        contact=contact,
        name="ElectronContinuityEquation",
        node_model=contact_electrons_name,
        element_current_model=current_model,
    )


def create_hole_current(ds: ModuleType, device: str, region: str, name: str, mobility: str) -> None:
    """요소 정공 전류 모델 `name`(식 4)과 Electrons·Holes·Potential 도함수를 만든다.

    `mobility`는 정공 이동도 모델 이름이다(Klaassen `mu_bulk_h`, 상수 `mu_p`). 전자 전류와 같은 edge 모델이 먼저 있어야 한다.
    """
    Jp = "-ElectronCharge*{0}*EdgeInverseLength*V_t*kahan3(Holes@en1*Bern01, -Holes@en0*Bern01, -Holes@en0*vdiff)".format(mobility)
    create_element_model(ds, device, region, name, Jp)
    for i in ("Electrons", "Holes", "Potential"):
        create_element_model_derivative(ds, device, region, name, Jp, i)


def create_hole_equation(ds: ModuleType, device: str, region: str, current_model: str) -> None:
    """영역의 `HoleContinuityEquation`을 요소 전류 `current_model`을 쓰는 꼴로 바꾼다(식 5)."""
    ds.equation(
        device=device,
        region=region,
        name="HoleContinuityEquation",
        variable_name="Holes",
        time_node_model="PCharge",
        node_model="HoleGeneration",
        element_model=current_model,
        variable_update="positive",
    )


def create_hole_contact(ds: ModuleType, device: str, contact: str, current_model: str) -> None:
    """접촉의 `HoleContinuityEquation`을 요소 전류 `current_model`을 쓰는 꼴로 바꾼다(식 6)."""
    contact_holes_name = "{0}nodeholes".format(contact)
    ds.contact_equation(
        device=device,
        contact=contact,
        name="HoleContinuityEquation",
        node_model=contact_holes_name,
        element_current_model=current_model,
    )
