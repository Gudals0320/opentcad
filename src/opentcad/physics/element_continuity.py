"""요소 기반 전자 연속: 요소 전류 모델로 전자 연속 방정식과 접촉 방정식을 다시 정의한다.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/mos_physics.py
CreateElementElectronCurrent2d(155-161), CreateElementElectronContinuityEquation(13-26),
CreateElementContactElectronContinuityEquation(30-41), Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식·이름·인자는 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
원본의 CreateElementHoleCurrent2d(164-170)는 옮기지 않았다(예제가 정공 요소 전류를 쓰지 않는다).
유도 노트: element_continuity.md
"""

from __future__ import annotations

from types import ModuleType

from opentcad.physics.model_create import create_element_model_2d, create_element_model_derivative_2d

CURRENT = "ElementElectronCurrent"


def create_electron_current(ds: ModuleType, device: str, region: str, name: str, mobility: str) -> None:
    """요소 전자 전류 모델 `name`(식 1)과 Electrons·Holes·Potential 도함수를 만든다.

    `mobility`는 요소 이동도 모델 이름이다(속도 포화 `mu_vsat_e`, 상수 `mu_n` 등).
    Bernoulli edge 모델(`Bern01`, `vdiff`)과 `EdgeInverseLength`가 영역에 먼저 있어야 한다.
    """
    Jn = "ElectronCharge*{0}*EdgeInverseLength*V_t*kahan3(Electrons@en1*Bern01,  Electrons@en1*vdiff,  -Electrons@en0*Bern01)".format(
        mobility
    )
    create_element_model_2d(ds, device, region, name, Jn)
    for i in ("Electrons", "Holes", "Potential"):
        create_element_model_derivative_2d(ds, device, region, name, Jn, i)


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
