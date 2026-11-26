"""전자·정공 연속 방정식: Scharfetter-Gummel 전류, Bernoulli 함수, 전하 시간 항, 생성항 0.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/simple_dd.py
CreateBernoulli(13-28), CreateElectronCurrent(36-55), CreateHoleCurrent(58-75), 그리고 simple_physics.py
CreateECE(269-285), CreateHCE(288-303), Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식·이름은 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
create_zero_generation은 원본에 없는 새 함수다(srh를 끈 실행의 생성항 0, continuity.md 식 7).
유도 노트: continuity.md
"""

from __future__ import annotations

from types import ModuleType

from opentcad.physics.model_create import (
    create_edge_model,
    create_edge_model_derivatives,
    create_node_model,
    create_node_model_derivative,
    ensure_edge_from_node_model_exists,
    in_edge_model_list,
)

ELECTRON_CONTINUITY = "ElectronContinuityEquation"
HOLE_CONTINUITY = "HoleContinuityEquation"


def create_bernoulli(ds: ModuleType, device: str, region: str) -> None:
    """Scharfetter-Gummel용 Bernoulli 함수 edge 모델 `vdiff`, `Bern01`과 그 도함수를 만든다(식 3)."""
    ensure_edge_from_node_model_exists(ds, device, region, "Potential")
    vdiffstr = "(Potential@n0 - Potential@n1)/V_t"
    create_edge_model(ds, device, region, "vdiff", vdiffstr)
    create_edge_model(ds, device, region, "vdiff:Potential@n0", "V_t^(-1)")
    create_edge_model(ds, device, region, "vdiff:Potential@n1", "-vdiff:Potential@n0")
    create_edge_model(ds, device, region, "Bern01", "B(vdiff)")
    create_edge_model(ds, device, region, "Bern01:Potential@n0", "dBdx(vdiff) * vdiff:Potential@n0")
    create_edge_model(ds, device, region, "Bern01:Potential@n1", "-Bern01:Potential@n0")


def create_electron_current(ds: ModuleType, device: str, region: str, mu_n: str) -> None:
    """전자 전류 edge 모델 `ElectronCurrent`와 Electrons·Potential·Holes 도함수를 만든다(식 1).

    `mu_n`은 이동도 edge 모델(또는 파라미터) 이름이다.
    """
    ensure_edge_from_node_model_exists(ds, device, region, "Potential")
    ensure_edge_from_node_model_exists(ds, device, region, "Electrons")
    ensure_edge_from_node_model_exists(ds, device, region, "Holes")
    if not in_edge_model_list(ds, device, region, "Bern01"):
        create_bernoulli(ds, device, region)
    jn = "ElectronCharge*{0}*EdgeInverseLength*V_t*kahan3(Electrons@n1*Bern01,  Electrons@n1*vdiff,  -Electrons@n0*Bern01)".format(
        mu_n
    )

    create_edge_model(ds, device, region, "ElectronCurrent", jn)
    for i in ("Electrons", "Potential", "Holes"):
        create_edge_model_derivatives(ds, device, region, "ElectronCurrent", jn, i)


def create_hole_current(ds: ModuleType, device: str, region: str, mu_p: str) -> None:
    """정공 전류 edge 모델 `HoleCurrent`와 Holes·Potential·Electrons 도함수를 만든다(식 2)."""
    ensure_edge_from_node_model_exists(ds, device, region, "Potential")
    ensure_edge_from_node_model_exists(ds, device, region, "Holes")
    if not in_edge_model_list(ds, device, region, "Bern01"):
        create_bernoulli(ds, device, region)
    jp = "-ElectronCharge*{0}*EdgeInverseLength*V_t*kahan3(Holes@n1*Bern01, -Holes@n0*Bern01, -Holes@n0*vdiff)".format(
        mu_p
    )
    create_edge_model(ds, device, region, "HoleCurrent", jp)
    for i in ("Holes", "Potential", "Electrons"):
        create_edge_model_derivatives(ds, device, region, "HoleCurrent", jp, i)


def create_electron_equation(ds: ModuleType, device: str, region: str, mu_n: str) -> None:
    """전자 연속 방정식(식 4): 전류 edge 모델, 시간 항 `NCharge`, 생성항 `ElectronGeneration`."""
    create_electron_current(ds, device, region, mu_n)

    ncharge = "-ElectronCharge * Electrons"
    create_node_model(ds, device, region, "NCharge", ncharge)
    create_node_model_derivative(ds, device, region, "NCharge", ncharge, "Electrons")

    ds.equation(
        device=device,
        region=region,
        name="ElectronContinuityEquation",
        variable_name="Electrons",
        time_node_model="NCharge",
        edge_model="ElectronCurrent",
        variable_update="positive",
        node_model="ElectronGeneration",
    )


def create_hole_equation(ds: ModuleType, device: str, region: str, mu_p: str) -> None:
    """정공 연속 방정식(식 5): 전류 edge 모델, 시간 항 `PCharge`, 생성항 `HoleGeneration`."""
    create_hole_current(ds, device, region, mu_p)
    pcharge = "ElectronCharge * Holes"
    create_node_model(ds, device, region, "PCharge", pcharge)
    create_node_model_derivative(ds, device, region, "PCharge", pcharge, "Holes")

    ds.equation(
        device=device,
        region=region,
        name="HoleContinuityEquation",
        variable_name="Holes",
        time_node_model="PCharge",
        edge_model="HoleCurrent",
        variable_update="positive",
        node_model="HoleGeneration",
    )


def create_zero_generation(ds: ModuleType, device: str, region: str) -> None:
    """재결합을 끈 영역의 생성항: `USRH`, `ElectronGeneration`, `HoleGeneration`이 모두 0이다(식 7).

    연속 방정식이 `ElectronGeneration`·`HoleGeneration`을 부르고 결과 writer가 점마다 `USRH`를 읽기 때문에
    세 모델을 모두 만들고, Electrons·Holes 도함수도 srh를 켠 경우와 같은 이름으로 만든다.
    """
    for name in ("USRH", "ElectronGeneration", "HoleGeneration"):
        create_node_model(ds, device, region, name, "0")
        for variable in ("Electrons", "Holes"):
            create_node_model_derivative(ds, device, region, name, "0", variable)
