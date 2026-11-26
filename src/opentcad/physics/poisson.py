"""Poisson 방정식: 반도체 전위만 풀기, 드리프트-확산 전하, 절연체(산화막) 전위.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/simple_physics.py
CreateSiliconPotentialOnly(144-186), CreatePE(306-321), CreateOxidePotentialOnly(400-423),
Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식·이름은 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
CreateSiliconPotentialOnly의 "Creating Node Solution Potential" 출력과 CreateOxidePotentialOnly의 같은 출력은 뺐다
(해가 없으면 만드는 동작은 그대로).
유도 노트: poisson.md
"""

from __future__ import annotations

from types import ModuleType

from opentcad.physics.model_create import (
    create_edge_model,
    create_edge_model_derivatives,
    create_node_model,
    create_node_model_derivative,
    create_solution,
    in_node_model_list,
)


def create_potential_only(ds: ModuleType, device: str, region: str) -> None:
    """반도체 영역에서 전위만 푸는 Poisson 방정식을 만든다(식 3). 전하는 진성 농도로 계산한다.

    NetDoping 노드 모델이 먼저 있어야 한다.
    """
    if not in_node_model_list(ds, device, region, "Potential"):
        create_solution(ds, device, region, "Potential")
    elec_i = "n_i*exp(Potential/V_t)"
    hole_i = "n_i^2/IntrinsicElectrons"
    charge_i = "kahan3(IntrinsicHoles, -IntrinsicElectrons, NetDoping)"
    pcharge_i = "-ElectronCharge * IntrinsicCharge"

    # (식 3) 진성 농도로 계산한 노드 전하와 도함수
    for i in (
        ("IntrinsicElectrons", elec_i),
        ("IntrinsicHoles", hole_i),
        ("IntrinsicCharge", charge_i),
        ("PotentialIntrinsicCharge", pcharge_i),
    ):
        n = i[0]
        e = i[1]
        create_node_model(ds, device, region, n, e)
        create_node_model_derivative(ds, device, region, n, e, "Potential")

    # (식 2) edge flux ε·E
    for i in (
        ("ElectricField", "(Potential@n0-Potential@n1)*EdgeInverseLength"),
        ("PotentialEdgeFlux", "Permittivity * ElectricField"),
    ):
        n = i[0]
        e = i[1]
        create_edge_model(ds, device, region, n, e)
        create_edge_model_derivatives(ds, device, region, n, e, "Potential")

    ds.equation(
        device=device,
        region=region,
        name="PotentialEquation",
        variable_name="Potential",
        node_model="PotentialIntrinsicCharge",
        edge_model="PotentialEdgeFlux",
        variable_update="log_damp",
    )


def create_dd_charge(ds: ModuleType, device: str, region: str) -> None:
    """Poisson 방정식을 전자·정공 농도로 계산한 전하로 바꾼다(식 4).

    원본은 앞 단계(create_potential_only)가 정의한 PotentialEquation을 같은 이름으로 다시 정의해 교체한다.
    """
    pne = "-ElectronCharge*kahan3(Holes, -Electrons, NetDoping)"
    create_node_model(ds, device, region, "PotentialNodeCharge", pne)
    create_node_model_derivative(ds, device, region, "PotentialNodeCharge", pne, "Electrons")
    create_node_model_derivative(ds, device, region, "PotentialNodeCharge", pne, "Holes")

    ds.equation(
        device=device,
        region=region,
        name="PotentialEquation",
        variable_name="Potential",
        node_model="PotentialNodeCharge",
        edge_model="PotentialEdgeFlux",
        time_node_model="",
        variable_update="log_damp",
    )


def create_insulator(ds: ModuleType, device: str, region: str, variable_update: str = "default") -> None:
    """절연체(산화막) 영역의 전계와 Poisson 방정식을 만든다(식 5). 전위 해가 없으면 만든다."""
    if not in_node_model_list(ds, device, region, "Potential"):
        create_solution(ds, device, region, "Potential")

    efield = "(Potential@n0 - Potential@n1)*EdgeInverseLength"
    create_edge_model(ds, device, region, "ElectricField", efield)
    create_edge_model_derivatives(ds, device, region, "ElectricField", efield, "Potential")
    dfield = "Permittivity*ElectricField"
    create_edge_model(ds, device, region, "PotentialEdgeFlux", dfield)
    create_edge_model_derivatives(ds, device, region, "PotentialEdgeFlux", dfield, "Potential")
    ds.equation(
        device=device,
        region=region,
        name="PotentialEquation",
        variable_name="Potential",
        edge_model="PotentialEdgeFlux",
        variable_update=variable_update,
    )
