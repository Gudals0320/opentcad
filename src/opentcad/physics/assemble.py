"""물리 조립: 소자 명세(DeviceSpec)로 DEVSIM 모델·방정식을 정해진 순서로 만든다.

모델마다의 식은 모델 모듈(poisson, continuity, srh, klaassen, ...)에 있고, 이 모듈은 어떤 모듈을 어떤 순서로
부를지만 정한다. 순서는 DEVSIM 원본 예제의 물리 호출 순서와 같다: diode_common.py InitialSolution·
DriftDiffusionInitialSolution(157-200), gmsh_mos2d.py(38-78), gmsh_mos2d_kla.py(54-147).
메쉬 만들기, solve, 바이어스 스윕은 이 모듈의 일이 아니다(호출한 쪽이 한다).

단계는 둘이다. ``potential_only``는 전위만 푸는 방정식·접촉 전위 조건·계면 전위 연속을 만들어 열평형 전위를
풀 수 있게 하고, ``drift_diffusion``은 그 위에 전자·정공 연속 방정식(과 켜 둔 이동도·요소 모델)을 더한다.
density gradient를 켜면 그 사이에 ``quantum_potential_only``(Λ_n 방정식)와 ``continuation``의 열평형 연속 단계가 들어간다(B-10).
모든 함수는 첫 인자로 ``ds``(``opentcad.engine.load_devsim()`` 결과)를 받고, 이 모듈은 devsim을 import하지 않는다.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) examples/diode/diode_common.py InitialSolution·DriftDiffusionInitialSolution(157-200),
examples/mobility/gmsh_mos2d.py(38-78), examples/mobility/gmsh_mos2d_kla.py(54-147)의 물리 호출 순서,
Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 호출 순서는 그대로, 호출 대상은 이 저장소의 모델 모듈이다. 켜고 끈 모델(DeviceSpec.models)에 따라 호출을 고르고,
srh를 끈 실행은 생성항 0(continuity.create_zero_generation)을 부른다. 메쉬·solve·스윕은 호출한 쪽의 일이다.
유도 노트: 이 모듈은 식을 만들지 않는다. 식은 각 모델 모듈의 노트(poisson.md, continuity.md, ...)에 있다.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from types import ModuleType

from opentcad.physics import (
    bandgap_narrowing,
    contacts,
    continuity,
    current_direction,
    density_gradient,
    effective_potential,
    element_continuity,
    fermi_dirac,
    impact_ionization,
    interfaces,
    klaassen,
    mobility_constant,
    models,
    philips_surface,
    poisson,
    srh,
    velocity_saturation,
)
from opentcad.physics.model_create import BUILTIN_EDGE_VOLUME, create_node_model, create_solution
from opentcad.physics.params import MATERIAL_CLASS, MATERIALS, ResolvedParam, devsim_parameters, resolve_material

SEMICONDUCTOR = "semiconductor"
INSULATOR = "insulator"


@dataclass(frozen=True)
class RegionSpec:
    name: str
    material: str


@dataclass(frozen=True)
class ContactSpec:
    name: str
    region: str
    type: str  # models.CONTACT_TYPES의 키: "ohmic" | "oxide"


@dataclass(frozen=True)
class InterfaceSpec:
    name: str
    type: str  # models.INTERFACE_TYPES의 키


@dataclass(frozen=True)
class DeviceSpec:
    """조립할 소자. 물리를 받는 영역만 적는다(diode_2d의 공기 영역은 적지 않는다).

    ``overrides``는 재료 이름 → 파라미터 이름 → 내부 단위 값(``params.parse_overrides`` 결과)이다.
    """

    device: str
    dimension: int
    models: tuple[str, ...]
    regions: tuple[RegionSpec, ...]
    contacts: tuple[ContactSpec, ...]
    interfaces: tuple[InterfaceSpec, ...] = ()
    temperature: float = 300.0
    overrides: Mapping[str, Mapping[str, float]] = field(default_factory=dict)
    coordinates: str = "cartesian"  # 구조 파일 coordinates: "cartesian" | "cylindrical"(models.check R12)
    # 고정 부피 전하를 받는 절연체 영역(노드 해 FixedCharge를 미리 넣는다, fixed_charge.md 식 2)
    charged_regions: tuple[str, ...] = ()


class PhysicsError(ValueError):
    """소자 명세가 조립할 수 없는 꼴이다. ``issues``에 문제를 하나씩 적는다."""

    def __init__(self, issues: list[str]) -> None:
        super().__init__("; ".join(issues))
        self.issues = issues


def check(spec: DeviceSpec) -> None:
    """명세가 조립 가능한지 본다. 문제가 있으면 모두 모아 PhysicsError로 낸다."""
    issues = [
        f"models{'[' + suffix + ']' if suffix else ''}: {reason}" for suffix, reason in models.check(spec.models, spec.dimension, spec.coordinates)
    ]
    classes: dict[str, str | None] = {}
    for region in spec.regions:
        if region.material not in MATERIALS:
            issues.append(f"region '{region.name}': 모르는 재료 '{region.material}' (아는 재료: {', '.join(MATERIALS)})")
        classes[region.name] = MATERIAL_CLASS.get(region.material)
    if SEMICONDUCTOR not in classes.values():
        issues.append("반도체 영역이 하나도 없다")
    for contact in spec.contacts:
        if contact.type not in models.CONTACT_TYPES:
            issues.append(f"contact '{contact.name}': 모르는 접촉 종류 '{contact.type}' (아는 종류: {', '.join(models.CONTACT_TYPES)})")
        if contact.region not in classes:
            issues.append(f"contact '{contact.name}': 영역 '{contact.region}'이 명세에 없다")
            continue
        wanted = {"ohmic": SEMICONDUCTOR, "oxide": INSULATOR}.get(contact.type)
        if wanted is not None and classes[contact.region] != wanted:
            issues.append(
                f"contact '{contact.name}': {contact.type} 접촉은 {wanted} 영역에 붙인다 (영역 '{contact.region}'은 {classes[contact.region]})"
            )
    for region in spec.charged_regions:
        if classes.get(region) != INSULATOR:
            issues.append(f"charged_regions '{region}': 고정 전하는 명세의 절연체 영역에만 둔다 (영역 종류 {classes.get(region)})")
    for interface in spec.interfaces:
        if interface.type not in models.INTERFACE_TYPES:
            issues.append(
                f"interface '{interface.name}': 모르는 계면 종류 '{interface.type}' (아는 종류: {', '.join(models.INTERFACE_TYPES)})"
            )
    if issues:
        raise PhysicsError(issues)


@dataclass(frozen=True)
class ModelNames:
    """연속 방정식과 요소 모델에 넘기는 이동도 모델 이름."""

    electron_edge_mobility: str
    hole_edge_mobility: str
    electron_element_mobility: str
    vsat_input: str  # 속도 포화가 입력으로 받는 이동도


def names(spec: DeviceSpec) -> ModelNames:
    """켜진 모델에서 이동도 모델 이름을 정한다. 유효한 조합인지는 ``check``가 본다."""
    klaassen_on = "mobility.klaassen" in spec.models
    electron_edge = klaassen.ELECTRON if klaassen_on else mobility_constant.ELECTRON
    hole_edge = klaassen.HOLE if klaassen_on else mobility_constant.HOLE
    vsat_input = philips_surface.ELECTRON if "mobility.philips_surface" in spec.models else electron_edge
    if models.VELOCITY_SATURATION in spec.models or models.VS_FULLJAC in spec.models:
        electron_element = velocity_saturation.ELECTRON
    else:
        electron_element = vsat_input
    return ModelNames(electron_edge, hole_edge, electron_element, vsat_input)


def resolved_parameters(spec: DeviceSpec) -> dict[str, dict[str, ResolvedParam]]:
    """명세의 영역 재료마다 켜진 모델의 파라미터 값과 출처(덮어쓰기 적용)."""
    return {
        material: resolve_material(material, spec.overrides.get(material), models=models.parameter_models(spec.models))
        for material in dict.fromkeys(region.material for region in spec.regions)
    }


def set_parameters(ds: ModuleType, spec: DeviceSpec) -> None:
    """영역마다 재료의 DEVSIM 파라미터를 모두 설정한다."""
    resolved = resolved_parameters(spec)
    for region in spec.regions:
        values = devsim_parameters(region.material, resolved[region.material], spec.temperature)
        for name, value in values.items():
            ds.set_parameter(device=spec.device, region=region.name, name=name, value=float(value))


def set_doping(ds: ModuleType, device: str, region: str, donors: Iterable[float], acceptors: Iterable[float]) -> None:
    """노드별 Donors·Acceptors 해를 넣고 ``NetDoping = Donors - Acceptors`` 노드 모델을 만든다."""
    for name, values in (("Donors", donors), ("Acceptors", acceptors)):
        ds.node_solution(device=device, region=region, name=name)
        ds.set_node_values(device=device, region=region, name=name, values=[float(v) for v in values])
    create_node_model(ds, device, region, "NetDoping", "Donors - Acceptors")


def _region_classes(spec: DeviceSpec) -> dict[str, str | None]:
    return {region.name: MATERIAL_CLASS.get(region.material) for region in spec.regions}


def potential_only(ds: ModuleType, spec: DeviceSpec) -> None:
    """전위만 푸는 단계: Poisson 방정식, 접촉 전위 조건(바이어스 0 V), 계면 전위 연속."""
    check(spec)
    device = spec.device
    classes = _region_classes(spec)
    for region in spec.regions:
        create_solution(ds, device, region.name, "Potential")
    for region in spec.regions:
        if classes[region.name] == SEMICONDUCTOR:
            poisson.create_potential_only(ds, device, region.name)
        else:
            poisson.create_insulator(
                ds, device, region.name, variable_update="log_damp", fixed_charge=region.name in spec.charged_regions
            )
    for contact in spec.contacts:
        contacts.set_bias(ds, device, contact.name, 0.0)
        if contact.type == "ohmic":
            contacts.create_ohmic_potential(ds, device, contact.region, contact.name)
        else:
            contacts.create_oxide(ds, device, contact.region, contact.name)
    for interface in spec.interfaces:
        interfaces.create_potential_continuity(ds, device, interface.name)


def continuation(spec: DeviceSpec) -> list[dict]:
    """켠 모델이 요구하는 열평형 연속 단계(B-10). density gradient가 없으면 빈 목록이다.

    단계마다 ``{"label", "factor", "parameters": {반도체 영역: {파라미터: 값}}}``이고, 호출한 쪽이 ``quantum_potential_only`` 뒤에
    단계 순서대로 값을 넣고 푼다. 값은 인자 × (덮어쓴) Γ 파라미터다(density_gradient.md 식 5).
    """
    if models.DENSITY_GRADIENT not in spec.models:
        return []
    resolved = resolved_parameters(spec)
    gammas = {
        r.name: {name: resolved[r.material][name].value for name in density_gradient.GAMMA}
        for r in spec.regions
        if MATERIAL_CLASS.get(r.material) == SEMICONDUCTOR
    }
    return [
        {
            "label": density_gradient.CONTINUATION_LABEL,
            "factor": factor,
            "parameters": {region: {name: factor * value for name, value in values.items()} for region, values in gammas.items()},
        }
        for factor in density_gradient.CONTINUATION
    ]


def quantum_potential_only(ds: ModuleType, spec: DeviceSpec) -> None:
    """density gradient의 전위 전용 모델(반도체 영역의 Λ_n 방정식, 오믹 접촉 Λ_n = 0)을 더한다(B-9, density_gradient.md 식 1–6).

    ``potential_only``로 푼 고전 전위 뒤에 부르고, 그다음 ``continuation`` 단계를 푼다. 영역마다 조립 전에 내장 EdgeNodeVolume이
    EdgeCouple·EdgeLength/(2·dim)과 같은지 본다(식 2 항등식: DG 항은 dim × 그 부피로 적분한다). 다르면 PhysicsError다.
    """
    check(spec)
    device = spec.device
    classes = _region_classes(spec)
    oxide_interfaces = [i.name for i in spec.interfaces if i.type == "semiconductor_insulator"]
    dimension = ds.get_dimension(device=device)
    for region in spec.regions:
        if classes[region.name] == SEMICONDUCTOR:
            edge = {
                name: ds.get_edge_model_values(device=device, region=region.name, name=name)
                for name in (BUILTIN_EDGE_VOLUME, "EdgeCouple", "EdgeLength")
            }
            deviation = density_gradient.edge_volume_deviation(
                edge[BUILTIN_EDGE_VOLUME], edge["EdgeCouple"], edge["EdgeLength"], dimension
            )
            if deviation > density_gradient.EDGE_VOLUME_TOLERANCE:
                raise PhysicsError(
                    [
                        f"{models.DENSITY_GRADIENT}: 영역 {region.name}의 내장 EdgeNodeVolume이 EdgeCouple·EdgeLength/(2·dim)과 "
                        f"상대 {deviation:.3g}만큼 달라(원통 좌표 등) DG 항을 적분할 수 없다"
                    ]
                )
            density_gradient.create_density_gradient(ds, device, region.name, oxide_interfaces)
    for contact in spec.contacts:
        if contact.type == "ohmic":
            density_gradient.create_contact(ds, device, contact.name)


def drift_diffusion(ds: ModuleType, spec: DeviceSpec) -> None:
    """전자·정공 연속 방정식을 더하는 단계. ``potential_only`` 뒤에 부르고 그 사이에 전위를 풀어 둔다."""
    check(spec)
    device = spec.device
    on = set(spec.models)
    mobility = names(spec)
    semiconductors = [r.name for r in spec.regions if MATERIAL_CLASS[r.material] == SEMICONDUCTOR]
    ohmic = [c for c in spec.contacts if c.type == "ohmic"]

    for region in semiconductors:
        create_solution(ds, device, region, "Electrons")
        create_solution(ds, device, region, "Holes")
        ds.set_node_values(device=device, region=region, name="Electrons", init_from="IntrinsicElectrons")
        ds.set_node_values(device=device, region=region, name="Holes", init_from="IntrinsicHoles")
        if "mobility.klaassen" in on:
            klaassen.create_klaassen(ds, device, region)
        poisson.create_dd_charge(ds, device, region)
        continuity.create_bernoulli(ds, device, region)
        if "srh" in on:
            srh.create_srh(ds, device, region)
        else:
            continuity.create_zero_generation(ds, device, region)
        continuity.create_electron_equation(ds, device, region, mobility.electron_edge_mobility)
        continuity.create_hole_equation(ds, device, region, mobility.hole_edge_mobility)

    for contact in ohmic:
        contacts.create_ohmic_dd(ds, device, contact.region, contact.name)
    for interface in spec.interfaces:
        if interface.type == "semiconductor_semiconductor":
            interfaces.create_carrier_continuity(ds, device, interface.name)

    if models.BANDGAP_NARROWING in on or models.FERMI_DIRAC in on:  # 유효 전위 전류: 위 continuity·srh·접촉 호출 뒤 같은 영역에서 다시 정의한다(effective_potential.md)
        for region in semiconductors:
            shifts = None
            if models.BANDGAP_NARROWING in on:
                shifts = bandgap_narrowing.create_bandgap_narrowing(ds, device, region)
            if models.FERMI_DIRAC in on:  # 밴드갭 축소와 함께면 그 δ 위에 쌓는다(fermi_dirac.md 식 5)
                shifts = fermi_dirac.create_fermi_dirac(ds, device, region, shifts)
            effective_potential.create_currents(ds, device, region, shifts, mobility)
            if "srh" in on:
                effective_potential.create_srh(ds, device, region, shifts)
        for contact in ohmic:
            effective_potential.create_contact_models(ds, device, contact.name, shifts)

    if models.DENSITY_GRADIENT in on:  # Λ_n 방정식을 전자 농도 꼴로 바꾸고 전자 전류·SRH를 δ_n = −Λ_n으로 다시 정의한다(density_gradient.md 식 3, 6, 8). 접촉은 고전 그대로
        for region in semiconductors:
            shifts = density_gradient.create_drift_diffusion(ds, device, region)
            effective_potential.create_currents(ds, device, region, shifts, mobility)
            if "srh" in on:
                effective_potential.create_srh(ds, device, region, shifts)

    if models.IMPACT_IONIZATION in on:  # 생성항: 위에서 만든(또는 유효 전위로 다시 정의한) edge 전류를 이름으로 읽고 연속 방정식을 다시 정의한다(impact_ionization.md 식 4)
        for region in semiconductors:
            impact_ionization.create_impact_ionization(ds, device, region)

    if "continuity.electron_element" in on:
        current = element_continuity.CURRENT
        # 전류 방향 전계는 표면 이동도·속도 포화만 읽는다(요소 전류 식에는 들지 않는다). 세 모델과 current_direction은 2D 전용이다.
        field_on = bool(on & {"mobility.philips_surface", models.VELOCITY_SATURATION, models.VS_FULLJAC})
        for region in semiconductors:
            if field_on:
                current_direction.create_from_current_flow(ds, device, region, "ElectronCurrent")
            if "mobility.philips_surface" in on:
                current_direction.create_from_current_flow(ds, device, region, "HoleCurrent")
                philips_surface.create_philips_surface(ds, device, region, "Enormal_ElectronCurrent", "Enormal_HoleCurrent")
            if "velocity_saturation.philips" in on:
                velocity_saturation.create_philips_vsat(
                    ds, device, region, velocity_saturation.ELECTRON, mobility.vsat_input, "Eparallel_ElectronCurrent", "vsat_e"
                )
            if models.VS_FULLJAC in on:  # 같은 식에 빠진 Eparallel 도함수 6개를 채운다(velocity_saturation.md 7절)
                velocity_saturation.create_philips_vsat_fulljac(
                    ds, device, region, velocity_saturation.ELECTRON, mobility.vsat_input, "ElectronCurrent", "vsat_e"
                )
            element_continuity.create_electron_current(ds, device, region, current, mobility.electron_element_mobility)
            element_continuity.create_electron_equation(ds, device, region, current)
            if models.HOLE_ELEMENT_CURRENT in on:  # 정공 요소 전류·방정식(element_continuity.md 식 4·5), 이동도는 edge 정공 이동도
                element_continuity.create_hole_current(
                    ds, device, region, element_continuity.HOLE_CURRENT, mobility.hole_edge_mobility
                )
                element_continuity.create_hole_equation(ds, device, region, element_continuity.HOLE_CURRENT)
        for contact in ohmic:
            element_continuity.create_contact(ds, device, contact.name, current)
            if models.HOLE_ELEMENT_CURRENT in on:  # 식 6
                element_continuity.create_hole_contact(ds, device, contact.name, element_continuity.HOLE_CURRENT)
