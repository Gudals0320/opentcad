"""재료 파라미터 표, 물리 상수, YAML 덮어쓰기 해석.

기본값은 DEVSIM 2.12.0 ``devsim/python_packages/simple_physics.py``(Apache-2.0)의 모듈 상수와
``SetSiliconParameters``가 정하는 값과 같다. 값마다 출처를 ``source``에 적는다.
이 모듈은 devsim을 import하지 않는다(구조 검증에서도 쓴다).
"""

from __future__ import annotations

from dataclasses import dataclass

from opentcad.units import INTERNAL_UNIT, UnitError, parse_quantity

_SP = "DEVSIM 2.12.0 python_packages/simple_physics.py"


@dataclass(frozen=True)
class ParamSpec:
    """파라미터 하나의 정의."""

    name: str
    kind: str  # 단위 종류(units.UNITS의 키)
    default: float | None  # None이면 derived_from 값을 따른다
    source: str
    description: str
    derived_from: str | None = None


@dataclass(frozen=True)
class Constant:
    name: str
    value: float
    unit: str
    source: str
    description: str


# 물리 상수: YAML로 덮어쓰지 않는다.
CONSTANTS: dict[str, Constant] = {
    "q": Constant("q", 1.6e-19, "C", f"{_SP}: q = 1.6e-19", "기본 전하"),
    "k": Constant("k", 1.3806503e-23, "J/K", f"{_SP}: k = 1.3806503e-23", "Boltzmann 상수"),
    "eps_0": Constant(
        "eps_0",
        8.85e-14,
        "F/cm",
        f"{_SP}: eps_0 = 8.85e-14 (원본 주석의 F/cm^2는 F/cm의 오기)",
        "진공 유전율",
    ),
}

# 재료별 파라미터 표.
MATERIALS: dict[str, dict[str, ParamSpec]] = {
    "Si": {
        "eps_r": ParamSpec(
            "eps_r", "dimensionless", 11.1, f"{_SP}: eps_si = 11.1", "비유전율(Permittivity = eps_r*eps_0)"
        ),
        "n_i": ParamSpec("n_i", "concentration", 1.0e10, f"{_SP}: n_i = 1.0e10", "진성 캐리어 농도"),
        "mu_n": ParamSpec("mu_n", "mobility", 400.0, f"{_SP}: mu_n = 400", "전자 이동도(상수)"),
        "mu_p": ParamSpec("mu_p", "mobility", 200.0, f"{_SP}: mu_p = 200", "정공 이동도(상수)"),
        "taun": ParamSpec(
            "taun", "time", 1e-5, f"{_SP}: SetSiliconParameters taun = 1e-5", "SRH 전자 수명"
        ),
        "taup": ParamSpec(
            "taup", "time", 1e-5, f"{_SP}: SetSiliconParameters taup = 1e-5", "SRH 정공 수명"
        ),
        "n1": ParamSpec(
            "n1",
            "concentration",
            None,
            f"{_SP}: SetSiliconParameters n1 = n_i",
            "SRH 트랩 준위의 전자 농도(트랩이 진성 준위에 있음)",
            derived_from="n_i",
        ),
        "p1": ParamSpec(
            "p1",
            "concentration",
            None,
            f"{_SP}: SetSiliconParameters p1 = n_i",
            "SRH 트랩 준위의 정공 농도(트랩이 진성 준위에 있음)",
            derived_from="n_i",
        ),
    },
}


@dataclass(frozen=True)
class ResolvedParam:
    """실제로 쓰는 값과 그 출처."""

    value: float
    unit: str
    source: str

    def as_dict(self) -> dict[str, object]:
        return {"value": self.value, "unit": self.unit, "source": self.source}


def parse_overrides(raw: dict[str, object]) -> tuple[dict[str, dict[str, float]], list[tuple[str, str]]]:
    """YAML ``physics.params``를 읽는다.

    돌려주는 값: (재료 → 이름 → 내부 단위 값, [(위치, 오류 메시지)]).
    """
    out: dict[str, dict[str, float]] = {}
    issues: list[tuple[str, str]] = []
    if not isinstance(raw, dict):
        return out, [("physics.params", "재료 이름을 키로 하는 표여야 한다")]
    for mat, table in raw.items():
        loc = f"physics.params.{mat}"
        if mat not in MATERIALS:
            issues.append((loc, f"모르는 재료 '{mat}' (아는 재료: {', '.join(MATERIALS)})"))
            continue
        if not isinstance(table, dict):
            issues.append((loc, "파라미터 이름을 키로 하는 표여야 한다"))
            continue
        specs = MATERIALS[mat]
        vals: dict[str, float] = {}
        for name, value in table.items():
            ploc = f"{loc}.{name}"
            if name not in specs:
                issues.append((ploc, f"{mat}에 없는 파라미터 '{name}' (쓸 수 있는 것: {', '.join(specs)})"))
                continue
            try:
                v = parse_quantity(value, specs[name].kind)
            except UnitError as e:
                issues.append((ploc, str(e)))
                continue
            if v <= 0:
                issues.append((ploc, f"양수여야 한다: {value!r}"))
                continue
            vals[name] = v
        out[mat] = vals
    return out, issues


def resolve_material(
    material: str, overrides: dict[str, float] | None = None, override_source: str = "input:physics.params"
) -> dict[str, ResolvedParam]:
    """재료 표에 덮어쓰기를 적용한 값을 돌려준다(유도 값은 덮어쓴 뒤의 원본 값을 따른다)."""
    specs = MATERIALS[material]
    overrides = overrides or {}
    out: dict[str, ResolvedParam] = {}
    # 먼저 기본값이 있는 것, 다음에 유도 값.
    for name, spec in specs.items():
        if spec.default is None:
            continue
        if name in overrides:
            out[name] = ResolvedParam(overrides[name], INTERNAL_UNIT[spec.kind], override_source)
        else:
            out[name] = ResolvedParam(spec.default, INTERNAL_UNIT[spec.kind], spec.source)
    for name, spec in specs.items():
        if spec.default is not None:
            continue
        if name in overrides:
            out[name] = ResolvedParam(overrides[name], INTERNAL_UNIT[spec.kind], override_source)
        else:
            base = out[spec.derived_from]
            out[name] = ResolvedParam(base.value, INTERNAL_UNIT[spec.kind], f"{spec.source} (= {spec.derived_from})")
    return out


def devsim_parameters(resolved: dict[str, ResolvedParam], temperature: float) -> dict[str, float]:
    """simple_physics 식이 쓰는 DEVSIM 파라미터 이름과 값(SetSiliconParameters와 같은 이름)."""
    q = CONSTANTS["q"].value
    k = CONSTANTS["k"].value
    eps_0 = CONSTANTS["eps_0"].value
    return {
        "Permittivity": resolved["eps_r"].value * eps_0,
        "ElectronCharge": q,
        "n_i": resolved["n_i"].value,
        "T": temperature,
        "kT": k * temperature,
        "V_t": k * temperature / q,
        "mu_n": resolved["mu_n"].value,
        "mu_p": resolved["mu_p"].value,
        "n1": resolved["n1"].value,
        "p1": resolved["p1"].value,
        "taun": resolved["taun"].value,
        "taup": resolved["taup"].value,
    }
