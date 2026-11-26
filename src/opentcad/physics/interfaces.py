"""계면: 반도체-절연체 전위 연속, 반도체-반도체 전위·전자·정공 연속.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/simple_physics.py
CreateSiliconOxideInterface(426-437), CreateSiliconSiliconInterface(448-463), Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식·이름은 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
원본 CreateSiliconSiliconInterface는 한 함수에서 전위·전자·정공 연속을 모두 만들지만, 전위만 푸는 단계에는
Electrons·Holes 해가 없으므로 둘로 나눴다(전위 연속은 전위 단계, 캐리어 연속은 DD 단계, interfaces.md 식 3).
유도 노트: interfaces.md
"""

from __future__ import annotations

from types import ModuleType

from opentcad.physics.continuity import ELECTRON_CONTINUITY, HOLE_CONTINUITY
from opentcad.physics.model_create import create_continuous_interface_model


def create_potential_continuity(ds: ModuleType, device: str, interface: str) -> None:
    """계면 양쪽 전위가 같다는 조건(식 1, 2). 반도체-절연체와 반도체-반도체 계면이 같이 쓴다."""
    model_name = create_continuous_interface_model(ds, device, interface, "Potential")
    ds.interface_equation(
        device=device,
        interface=interface,
        name="PotentialEquation",
        interface_model=model_name,
        type="continuous",
    )


def create_carrier_continuity(ds: ModuleType, device: str, interface: str) -> None:
    """반도체-반도체 계면 양쪽 전자·정공 농도가 같다는 조건(식 3)."""
    ename = create_continuous_interface_model(ds, device, interface, "Electrons")
    ds.interface_equation(
        device=device,
        interface=interface,
        name=ELECTRON_CONTINUITY,
        interface_model=ename,
        type="continuous",
    )
    hname = create_continuous_interface_model(ds, device, interface, "Holes")
    ds.interface_equation(
        device=device,
        interface=interface,
        name=HOLE_CONTINUITY,
        interface_model=hname,
        type="continuous",
    )
