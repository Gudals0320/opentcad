"""모델 카탈로그: 구조 YAML의 ``physics.models``에 쓸 수 있는 이름과 조합 규칙.

모델마다 이름, 설명, 유도 노트 파일, 대표 조립 함수(``entry``), 의존(``requires``), 배타 묶음
(``group``), 쓸 수 있는 차원을 갖는다. 켜고 끄는 단위가 이 표의 모델이고, 조합이 맞는지는
``check``가 본다(구조 검사 ``sim check``가 부른다). 이 모듈은 devsim을 import하지 않는다:
진입 함수는 이름만 갖고 있다가 ``entry``가 불려 올 때 풀며, 풀리는 physics 모듈도 devsim을
모듈 수준에서 import하지 않는다(devsim은 함수의 첫 인자 ``ds``로 받는다).
"""

from __future__ import annotations

import importlib
from collections.abc import Callable, Sequence
from dataclasses import dataclass

from opentcad.physics.params import MATERIALS


@dataclass(frozen=True)
class ModelSpec:
    """카탈로그 모델 하나."""

    name: str
    description: str
    note: str  # physics/ 안의 유도 노트 파일 이름
    entry: str | None  # "모듈:함수"(그 모델의 대표 조립 함수). 조립 함수가 없는 모델은 None
    requires: tuple[str, ...] = ()
    group: str | None = None  # 같은 group의 모델은 하나만 켤 수 있다
    dimensions: frozenset[int] = frozenset({1, 2})


_P = "opentcad.physics"

# 이름·순서 고정. 이 순서가 "아는 모델" 안내 순서이기도 하다.
MODELS: dict[str, ModelSpec] = {
    spec.name: spec
    for spec in (
        # 3D는 기본 모델 넷(poisson·continuity·srh·mobility.constant), 6a 물리(mobility.klaassen·요소 전자·정공 연속)와
        # density_gradient.electron(dim × del_log_n2를 내장 EdgeNodeVolume으로 적분, density_gradient.md 식 2)만 연다.
        # 나머지는 3D에서 검증하지 않았다(current_direction은 2D 전용).
        ModelSpec(
            "poisson", "Poisson 방정식(전위)", "poisson.md", f"{_P}.poisson:create_dd_charge", dimensions=frozenset({1, 2, 3})
        ),
        ModelSpec(
            "continuity",
            "전자·정공 연속 방정식(드리프트-확산, Scharfetter–Gummel)",
            "continuity.md",
            f"{_P}.continuity:create_electron_equation",
            requires=("poisson",),
            dimensions=frozenset({1, 2, 3}),
        ),
        ModelSpec(
            "srh",
            "Shockley–Read–Hall 재결합",
            "srh.md",
            f"{_P}.srh:create_srh",
            requires=("continuity",),
            dimensions=frozenset({1, 2, 3}),
        ),
        ModelSpec(
            "mobility.constant",
            "상수 이동도(mu_n, mu_p)",
            "mobility_constant.md",
            None,
            requires=("continuity",),
            group="mobility.bulk",
            dimensions=frozenset({1, 2, 3}),
        ),
        ModelSpec(
            "mobility.klaassen",
            "Klaassen bulk 이동도(불순물·캐리어 산란)",
            "klaassen.md",
            f"{_P}.klaassen:create_klaassen",
            requires=("continuity",),
            group="mobility.bulk",
            dimensions=frozenset({1, 2, 3}),
        ),
        ModelSpec(
            "continuity.electron_element",
            "요소 기반 전자 연속 방정식(전류 방향 전계에 쓰는 요소 전류)",
            "element_continuity.md",
            f"{_P}.element_continuity:create_electron_equation",
            requires=("continuity",),
            dimensions=frozenset({2, 3}),
        ),
        ModelSpec(
            "mobility.philips_surface",
            "Philips 표면 이동도(수직 전계에 따른 표면 산란)",
            "philips_surface.md",
            f"{_P}.philips_surface:create_philips_surface",
            requires=("mobility.klaassen", "continuity.electron_element"),
            dimensions=frozenset({2}),
        ),
        ModelSpec(
            "velocity_saturation.philips",
            "Philips 속도 포화(평행 전계에 따른 이동도 감소)",
            "velocity_saturation.md",
            f"{_P}.velocity_saturation:create_philips_vsat",
            requires=("continuity.electron_element",),
            dimensions=frozenset({2}),
        ),
        ModelSpec(
            "bandgap_narrowing.slotboom",
            "Slotboom–Klaassen 밴드갭 축소(도핑 의존, 띠 끝을 반씩)",
            "bandgap_narrowing.md",
            f"{_P}.bandgap_narrowing:create_bandgap_narrowing",
            requires=("continuity",),
        ),
        ModelSpec(
            "statistics.fermi_dirac",
            "Fermi–Dirac 통계(축퇴 보정, Joyce–Dixon 역함수)",
            "fermi_dirac.md",
            f"{_P}.fermi_dirac:create_fermi_dirac",
            requires=("continuity",),
        ),
        ModelSpec(
            "velocity_saturation.philips_fulljac",
            "Philips 속도 포화(전류 방향 E∥, 빠진 Eparallel Electrons·Holes 도함수를 채운 Jacobian)",
            "velocity_saturation.md",
            f"{_P}.velocity_saturation:create_philips_vsat_fulljac",
            requires=("continuity.electron_element",),
            dimensions=frozenset({2}),
        ),
        ModelSpec(
            "impact_ionization.vanoverstraeten",
            "충돌 이온화(van Overstraeten–de Man, 전류 방향 전계 E∥J 구동)",
            "impact_ionization.md",
            f"{_P}.impact_ionization:create_impact_ionization",
            requires=("continuity",),
        ),
        ModelSpec(
            "density_gradient.electron",
            "전자 density gradient 양자 보정(Λ_n, 산화막 경계 Garcia-Loureiro)",
            "density_gradient.md",
            f"{_P}.density_gradient:create_density_gradient",
            requires=("continuity",),
            dimensions=frozenset({1, 2, 3}),
        ),
        ModelSpec(
            "continuity.hole_element",
            "요소 기반 정공 연속 방정식",
            "element_continuity.md",
            f"{_P}.element_continuity:create_hole_equation",
            requires=("continuity.electron_element",),
            dimensions=frozenset({2, 3}),
        ),
    )
}

# 확장 모델(S4-4의 "모두 끔" = 이 이름이 하나도 켜지지 않음). 각 모델 할 일이 제 이름을 뒤에 더한다.
BANDGAP_NARROWING = "bandgap_narrowing.slotboom"  # R10은 구조 검사(validate.py)가 본다
FERMI_DIRAC = "statistics.fermi_dirac"
VELOCITY_SATURATION = "velocity_saturation.philips"
VS_FULLJAC = "velocity_saturation.philips_fulljac"  # 같은 식, 빠진 Eparallel 도함수를 채운 Jacobian(velocity_saturation.md 7절)
IMPACT_IONIZATION = "impact_ionization.vanoverstraeten"
DENSITY_GRADIENT = "density_gradient.electron"
EXTENDED: tuple[str, ...] = (
    VELOCITY_SATURATION, BANDGAP_NARROWING, FERMI_DIRAC, VS_FULLJAC, IMPACT_IONIZATION, DENSITY_GRADIENT,
)
# 파라미터 표(params.MATERIALS의 model 칸)를 다른 이름으로 가리키는 모델: 같은 모델의 다른 Jacobian이라 값·출처를 함께 쓴다.
PARAMETER_OWNER: dict[str, str] = {VS_FULLJAC: VELOCITY_SATURATION}

# 켜기 규칙의 이름 표. 각 모델 할 일이 제 이름을 더한다.
EDGE_ONLY: frozenset[str] = frozenset({BANDGAP_NARROWING, FERMI_DIRAC, IMPACT_IONIZATION, DENSITY_GRADIENT})  # R8: 요소 전류 모델(ELEMENT_CURRENTS)과 함께 쓸 수 없는 모델(edge 전류만 고친다)
BOLTZMANN_ONLY: frozenset[str] = frozenset({FERMI_DIRAC, BANDGAP_NARROWING})  # R9: density_gradient.electron과 함께 쓸 수 없는 모델
ELEMENT_CURRENT = "continuity.electron_element"
HOLE_ELEMENT_CURRENT = "continuity.hole_element"
ELEMENT_CURRENTS: dict[str, str] = {ELEMENT_CURRENT: "요소 전자 전류", HOLE_ELEMENT_CURRENT: "요소 정공 전류"}  # R8이 보는 이름과 문구
# R12: 원통 좌표(구조 coordinates: cylindrical)에서 검증한 모델(멀티셀 M1 기본 넷).
CYLINDRICAL_MODELS: frozenset[str] = frozenset({"poisson", "continuity", "srh", "mobility.constant"})

# 접촉·계면 종류(DeviceSpec이 고른다) → 조립 함수("모듈:함수").
CONTACT_TYPES: dict[str, str] = {
    "ohmic": f"{_P}.contacts:create_ohmic_dd",
    "oxide": f"{_P}.contacts:create_oxide",
}
INTERFACE_TYPES: dict[str, str] = {
    "semiconductor_insulator": f"{_P}.interfaces:create_potential_continuity",
    "semiconductor_semiconductor": f"{_P}.interfaces:create_carrier_continuity",
    "insulator_insulator": f"{_P}.interfaces:create_potential_continuity",
}


def parameters(name: str, material: str = "Si") -> tuple[str, ...]:
    """``name`` 모델이 쓰는 재료 파라미터 이름(params.MATERIALS에서 model 칸이 ``name``인 것)."""
    return tuple(p for p, spec in MATERIALS[material].items() if spec.model == name)


def parameter_models(names: Sequence[str]) -> tuple[str, ...]:
    """파라미터를 고를 때 켜진 것으로 치는 모델 이름: ``names``에 ``PARAMETER_OWNER``가 가리키는 원 모델을 더한다."""
    return tuple(dict.fromkeys((*names, *(PARAMETER_OWNER[name] for name in names if name in PARAMETER_OWNER))))


def entry(name: str) -> Callable | None:
    """``name`` 모델의 대표 조립 함수. 조립 함수가 없는 모델(``mobility.constant``)은 None."""
    target = MODELS[name].entry
    if target is None:
        return None
    module, function = target.split(":")
    return getattr(importlib.import_module(module), function)


def check(models: Sequence[str], dimension: int, coordinates: str = "cartesian") -> list[tuple[str, str]]:
    """모델 조합을 규칙 R1–R9와 R12로 검사한다(R10은 구조 검사가 본다). 돌려주는 값: [(위치 접미사, 까닭)].

    R12: ``coordinates``가 cylindrical이면 이 차원에서 쓸 수 있는(R7이 말하지 않은) 모델 가운데
    ``CYLINDRICAL_MODELS`` 밖의 것마다 거부한다(원통 좌표에서 검증하지 않았다).

    접미사는 ``physics.models`` 뒤에 붙는 목록 번호이고, 목록 전체의 문제는 빈 문자열이다.
    같은 문제를 두 번 말하지 않는다: 모르는 이름과 중복은 다른 규칙에서 빼고, 이 차원에서 쓸 수 없는
    모델은 차원 규칙(R7)만 말하고 그 모델의 의존(R4)은 따지지 않는다.
    """
    issues: list[tuple[str, str]] = []
    known: list[tuple[int, ModelSpec]] = []  # 모르는 이름과 중복을 뺀 목록
    seen: set[str] = set()
    for i, name in enumerate(models):
        if name not in MODELS:
            issues.append((f"{i}", f"모르는 모델 '{name}' (아는 모델: {', '.join(MODELS)})"))  # R1
        elif name in seen:
            issues.append((f"{i}", f"모델 '{name}'이 중복이다"))  # R2
        else:
            seen.add(name)
            known.append((i, MODELS[name]))

    if "poisson" not in seen:
        issues.append(("", "poisson은 뺄 수 없다(전위 방정식)"))  # R3
    for i, spec in known:  # R4: 이 차원에서 쓸 수 있는 모델의 의존만 따진다(poisson은 R3이 말한다)
        if dimension not in spec.dimensions:
            continue
        for required in spec.requires:
            if required not in seen and required != "poisson" and dimension in MODELS[required].dimensions:
                issues.append((f"{i}", f"'{spec.name}'는 '{required}'가 필요하다"))
    groups: dict[str, list[str]] = {}
    for _, spec in known:
        if spec.group is not None:
            groups.setdefault(spec.group, []).append(spec.name)
    for members in groups.values():  # R5
        if len(members) > 1:
            issues.append(("", f"이동도 bulk 모델은 하나만 켠다: {', '.join(members)}"))
    if "continuity" in seen and "mobility.bulk" not in groups:  # R6
        issues.append(("", "continuity는 이동도 bulk 모델 하나가 필요하다(mobility.constant 또는 mobility.klaassen)"))
    for i, spec in known:  # R7
        if dimension not in spec.dimensions:
            only = "·".join(f"{d}D" for d in sorted(spec.dimensions))
            issues.append((f"{i}", f"'{spec.name}'는 {only}에서만 쓴다"))
    if coordinates == "cylindrical":  # R12
        for i, spec in known:
            if dimension in spec.dimensions and spec.name not in CYLINDRICAL_MODELS:
                issues.append(
                    (
                        f"{i}",
                        f"'{spec.name}'는 원통 좌표에서 검증하지 않았다"
                        "(원통에서는 poisson·continuity·srh·mobility.constant만 쓴다)",
                    )
                )
    position = {spec.name: i for i, spec in known}
    usable = {name for name in position if dimension in MODELS[name].dimensions}  # 못 쓰는 모델은 R7이 이미 말했다
    for element, label in ELEMENT_CURRENTS.items():  # R8
        if element not in usable:
            continue
        for name in (n for n in MODELS if n in usable and n in EDGE_ONLY):  # 카탈로그 순서(집합 순회는 해시 시드에 기댄다)
            issues.append(
                (
                    f"{max(position[name], position[element])}",
                    f"'{name}'는 '{element}'({label})와 함께 쓸 수 없다(4b는 edge 전류만 고친다)",
                )
            )
    if DENSITY_GRADIENT in usable:  # R9
        for name in (n for n in MODELS if n in usable and n in BOLTZMANN_ONLY):  # 카탈로그 순서
            issues.append(
                (
                    f"{max(position[name], position[DENSITY_GRADIENT])}",
                    f"'{DENSITY_GRADIENT}'는 '{name}'과 함께 쓸 수 없다(Λ 식이 Boltzmann·n_i 기준이다)",
                )
            )
    if VELOCITY_SATURATION in usable and VS_FULLJAC in usable:  # 같은 모델의 두 Jacobian은 하나만 켠다
        issues.append(
            (
                f"{max(position[VELOCITY_SATURATION], position[VS_FULLJAC])}",
                f"'{VS_FULLJAC}'는 '{VELOCITY_SATURATION}'와 함께 쓸 수 없다(같은 모델의 두 Jacobian)",
            )
        )
    return issues
