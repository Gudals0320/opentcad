"""Shockley-Read-Hall 재결합: 재결합률 USRH와 전자·정공 생성항.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/simple_physics.py CreateSRH(256-266),
Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식·이름은 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
유도 노트: srh.md
"""

from __future__ import annotations

from types import ModuleType

from opentcad.physics.model_create import create_node_model, create_node_model_derivative


def create_srh(ds: ModuleType, device: str, region: str) -> None:
    """재결합률 `USRH`(식 1)와 생성항 `ElectronGeneration`·`HoleGeneration`(식 2), Electrons·Holes 도함수(식 3)."""
    usrh = "(Electrons*Holes - n_i^2)/(taup*(Electrons + n1) + taun*(Holes + p1))"
    gn = "-ElectronCharge * USRH"
    gp = "+ElectronCharge * USRH"
    create_node_model(ds, device, region, "USRH", usrh)
    create_node_model(ds, device, region, "ElectronGeneration", gn)
    create_node_model(ds, device, region, "HoleGeneration", gp)
    for i in ("Electrons", "Holes"):
        create_node_model_derivative(ds, device, region, "USRH", usrh, i)
        create_node_model_derivative(ds, device, region, "ElectronGeneration", gn, i)
        create_node_model_derivative(ds, device, region, "HoleGeneration", gp, i)
