"""재료 파라미터 표, 물리 상수, YAML 덮어쓰기 해석.

기본값은 DEVSIM 2.12.0 ``devsim/python_packages/simple_physics.py``(Apache-2.0)의 모듈 상수와
``SetSiliconParameters``가 정하는 값과 같다. 이동도·속도 포화 모델의 파라미터는 ``Klaassen.py``
``Set_Mobility_Parameters``의 값이다. 값마다 출처를 ``source``에 적는다.
이 모듈은 devsim을 import하지 않는다(구조 검증에서도 쓴다).
"""

from __future__ import annotations

from collections.abc import Iterable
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
    model: str | None = None  # 이 값을 쓰는 카탈로그 모델. None이면 재료 기본(항상 설정)
    positive: bool = True  # False이면 덮어쓰기에서 음수·0도 받는다
    unit: str | None = None  # 표시 단위. None이면 종류의 내부 단위

    @property
    def display_unit(self) -> str:
        return self.unit or INTERNAL_UNIT[self.kind]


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
    "hbar": Constant(
        "hbar", 1.054571596e-34, "J*s", "devsim_density_gradient 58bc1bb dg_common.py: set_dg_parameters hbar = 1.054571596e-34",
        "환산 Planck 상수(density gradient 계수, density_gradient.md 식 5)",
    ),
    "m_0": Constant(
        "m_0", 9.10938188e-31, "kg", "devsim_density_gradient 58bc1bb dg_common.py: set_dg_parameters mass_electron = 9.10938188e-31",
        "전자 정지 질량(density gradient 계수, density_gradient.md 식 5)",
    ),
}

_KL = "DEVSIM 2.12.0 python_packages/Klaassen.py"
_KLAASSEN_REF = "D.B.M. Klaassen, Solid-State Electron. 35(7), 953-959 and 961-967 (1992)"
_DARWISH_REF = "M.N. Darwish et al., IEEE Trans. Electron Devices 44(9), 1529-1538 (1997)"
_VSAT_REF = "원본 코드 값(문헌 대조 안 함)"
# 원본 값이 음수인 파라미터(F_Pe 식의 r5).
_SIGNED = frozenset({"r5"})


def _klaassen_table(model: str, reference: str, rows: list[tuple]) -> dict[str, ParamSpec]:
    """``Set_Mobility_Parameters`` 행(값은 원본 그대로)을 ParamSpec 표로 만든다.

    행은 (이름, 종류, 값, 원본 줄, 설명[, 표시 단위])다.
    """
    return {
        name: ParamSpec(
            name,
            kind,
            value,
            f"{_KL}:{line} Set_Mobility_Parameters; 모델: {reference}",
            description,
            model=model,
            positive=name not in _SIGNED,
            unit=unit[0] if unit else None,
        )
        for name, kind, value, line, description, *unit in rows
    }


_KLAASSEN = _klaassen_table(
    "mobility.klaassen",
    _KLAASSEN_REF,
    [
        ("mu_min_e", "mobility", 52.2, 20, "전자 최소 이동도(불순물 산란 한계)"),
        ("mu_max_e", "mobility", 1417, 21, "전자 최대 이동도(격자 산란)"),
        ("theta1_e", "dimensionless", 2.285, 22, "전자 격자 산란 온도 지수"),
        ("m_e", "dimensionless", 1.0, 23, "전자 유효 질량비"),
        ("f_BH", "dimensionless", 3.828, 24, "Brooks-Herring 항 계수"),
        ("f_CW", "dimensionless", 2.459, 25, "Conwell-Weisskopf 항 계수"),
        ("c_D", "dimensionless", 0.21, 26, "donor 클러스터링 계수"),
        ("Nref_D", "concentration", 4.0e20, 27, "donor 클러스터링 기준 농도"),
        ("Nref_1_e", "concentration", 9.68e16, 28, "전자 불순물 산란 기준 농도"),
        ("alpha_1_e", "dimensionless", 0.68, 29, "전자 불순물 산란 지수"),
        ("mu_min_h", "mobility", 44.9, 32, "정공 최소 이동도(불순물 산란 한계)"),
        ("mu_max_h", "mobility", 470.5, 33, "정공 최대 이동도(격자 산란)"),
        ("theta1_h", "dimensionless", 2.247, 34, "정공 격자 산란 온도 지수"),
        ("m_h", "dimensionless", 1.258, 35, "정공 유효 질량비"),
        ("c_A", "dimensionless", 0.50, 36, "acceptor 클러스터링 계수"),
        ("Nref_A", "concentration", 7.2e20, 37, "acceptor 클러스터링 기준 농도"),
        ("Nref_1_h", "concentration", 2.2e17, 38, "정공 불순물 산란 기준 농도"),
        ("alpha_1_h", "dimensionless", 0.719, 39, "정공 불순물 산란 지수"),
        ("r1", "dimensionless", 0.7643, 42, "F(P) 식 계수 r1"),
        ("r2", "dimensionless", 2.2999, 43, "F(P) 식 계수 r2"),
        ("r3", "dimensionless", 6.5502, 44, "F(P) 식 계수 r3"),
        ("r4", "dimensionless", 2.3670, 45, "F(P) 식 계수 r4"),
        ("r5", "dimensionless", -0.01552, 46, "F(P) 식 계수 r5(원본 값이 음수)"),
        ("r6", "dimensionless", 0.6478, 47, "F(P) 식 계수 r6"),
        ("s1", "dimensionless", 0.892333, 50, "G(P) 식 계수 s1"),
        ("s2", "dimensionless", 0.41372, 51, "G(P) 식 계수 s2"),
        ("s3", "dimensionless", 0.19778, 52, "G(P) 식 계수 s3"),
        ("s4", "dimensionless", 0.28227, 53, "G(P) 식 계수 s4"),
        ("s5", "dimensionless", 0.005978, 54, "G(P) 식 계수 s5"),
        ("s6", "dimensionless", 1.80618, 55, "G(P) 식 계수 s6"),
        ("s7", "dimensionless", 0.72169, 56, "G(P) 식 계수 s7"),
    ],
)

_VELOCITY_SATURATION = _klaassen_table(
    "velocity_saturation.philips",
    _VSAT_REF,
    [
        ("vsat_e", "velocity", 1.0e7, 59, "전자 포화 속도"),
        ("vsat_h", "velocity", 1.0e7, 60, "정공 포화 속도"),
    ],
)

_PHILIPS_SURFACE = _klaassen_table(
    "mobility.philips_surface",
    _DARWISH_REF,
    [
        ("alpha_e", "dimensionless", 6.85e-21, 63, "전자 표면 음향 포논 산란 계수", "cm^(3-3*eta_e)"),
        ("alpha_h", "dimensionless", 7.82e-21, 64, "정공 표면 음향 포논 산란 계수", "cm^(3-3*eta_h)"),
        ("A_e", "dimensionless", 2.58, 65, "전자 표면 음향 포논 산란 계수 A"),
        ("A_h", "dimensionless", 2.18, 66, "정공 표면 음향 포논 산란 계수 A"),
        ("B_e", "velocity", 3.61e7, 67, "전자 표면 음향 포논 산란 계수 B"),
        ("B_h", "velocity", 1.51e7, 68, "정공 표면 음향 포논 산란 계수 B"),
        (
            "C_e",
            "dimensionless",
            1.70e4,
            69,
            "전자 표면 음향 포논 산란 계수 C",
            "cm^2/(V*s)*(V/cm)^(1/3)*cm^(3*tau_e)",
        ),
        (
            "C_h",
            "dimensionless",
            4.18e3,
            70,
            "정공 표면 음향 포논 산란 계수 C",
            "cm^2/(V*s)*(V/cm)^(1/3)*cm^(3*tau_h)",
        ),
        ("kappa_e", "dimensionless", 1.7, 71, "전자 불순물 보정 지수 kappa"),
        ("kappa_h", "dimensionless", 0.9, 72, "정공 불순물 보정 지수 kappa"),
        ("tau_e", "dimensionless", 0.0233, 73, "전자 tau 지수"),
        ("tau_h", "dimensionless", 0.0119, 74, "정공 tau 지수"),
        ("eta_e", "dimensionless", 0.0767, 75, "전자 eta 지수"),
        ("eta_h", "dimensionless", 0.123, 76, "정공 eta 지수"),
        ("delta_e", "dimensionless", 3.58e18, 77, "전자 표면 거칠기 산란 계수", "cm^2/(V*s)*(V/cm)^gamma_e"),
        ("delta_h", "dimensionless", 4.10e15, 78, "정공 표면 거칠기 산란 계수", "cm^2/(V*s)*(V/cm)^gamma_h"),
    ],
)

_BGN_REF = "문헌: D.B.M. Klaassen, J.W. Slotboom, H.C. de Graaff, Solid-State Electron. 35(2), 125–129 (1992) 식 (6)"
_BANDGAP_NARROWING = {
    "bgn_V0": ParamSpec(
        "bgn_V0", "voltage", 6.92e-3, f"{_BGN_REF}, V_1 = 6.92 mV", "밴드갭 축소 계수 V_1(맞춤값)",
        model="bandgap_narrowing.slotboom",
    ),
    "bgn_N0": ParamSpec(
        "bgn_N0", "concentration", 1.3e17, f"{_BGN_REF}, N_2 = 1.3e17", "밴드갭 축소 기준 도핑 농도 N_2",
        model="bandgap_narrowing.slotboom",
    ),
    "bgn_C": ParamSpec(
        "bgn_C", "dimensionless", 0.5, f"{_BGN_REF}, C = 0.5", "밴드갭 축소 식의 상수 C",
        model="bandgap_narrowing.slotboom",
    ),
}

_SZE = "문헌: S.M. Sze, Physics of Semiconductor Devices 2판 (1981) 부록 G, Si 300 K"
_FERMI_DIRAC = {
    "N_c": ParamSpec(
        "N_c", "concentration", 2.8e19, f"{_SZE}, N_c = 2.8e19", "전도대 유효 상태 밀도",
        model="statistics.fermi_dirac",
    ),
    "N_v": ParamSpec(
        "N_v", "concentration", 1.04e19, f"{_SZE}, N_v = 1.04e19", "가전자대 유효 상태 밀도",
        model="statistics.fermi_dirac",
    ),
}

_VAN_OVERSTRAETEN = "문헌: R. van Overstraeten, H. de Man, Solid-State Electron. 13, 583–608 (1970)"
_II = "impact_ionization.vanoverstraeten"
_IMPACT_IONIZATION = {
    "ii_an": ParamSpec(
        "ii_an", "dimensionless", 7.03e5, f"{_VAN_OVERSTRAETEN} 전자 a(전 전계), ii_an = 7.03e5", "충돌 이온화 전자 계수 a",
        model=_II, unit="1/cm",
    ),
    "ii_bn": ParamSpec(
        "ii_bn", "dimensionless", 1.231e6, f"{_VAN_OVERSTRAETEN} 전자 b, ii_bn = 1.231e6", "충돌 이온화 전자 계수 b",
        model=_II, unit="V/cm",
    ),
    "ii_ap_lo": ParamSpec(
        "ii_ap_lo", "dimensionless", 1.582e6, f"{_VAN_OVERSTRAETEN} 정공 a(E < 4e5 V/cm), ii_ap_lo = 1.582e6",
        "충돌 이온화 정공 계수 a(낮은 전계 구간)", model=_II, unit="1/cm",
    ),
    "ii_bp_lo": ParamSpec(
        "ii_bp_lo", "dimensionless", 2.036e6, f"{_VAN_OVERSTRAETEN} 정공 b(E < 4e5 V/cm), ii_bp_lo = 2.036e6",
        "충돌 이온화 정공 계수 b(낮은 전계 구간)", model=_II, unit="V/cm",
    ),
    "ii_ap_hi": ParamSpec(
        "ii_ap_hi", "dimensionless", 6.71e5, f"{_VAN_OVERSTRAETEN} 정공 a(E ≥ 4e5 V/cm), ii_ap_hi = 6.71e5",
        "충돌 이온화 정공 계수 a(높은 전계 구간)", model=_II, unit="1/cm",
    ),
    "ii_bp_hi": ParamSpec(
        "ii_bp_hi", "dimensionless", 1.693e6, f"{_VAN_OVERSTRAETEN} 정공 b(E ≥ 4e5 V/cm), ii_bp_hi = 1.693e6",
        "충돌 이온화 정공 계수 b(높은 전계 구간)", model=_II, unit="V/cm",
    ),
    "ii_E0": ParamSpec(
        "ii_E0", "dimensionless", 4.0e5, f"{_VAN_OVERSTRAETEN} 정공 전계 구간 경계, ii_E0 = 4.0e5",
        "충돌 이온화 정공 계수의 전계 구간 경계 E_0", model=_II, unit="V/cm",
    ),
}

_DG_SRC = "devsim_density_gradient 58bc1bb"
_DG = "density_gradient.electron"
_DENSITY_GRADIENT = {
    "dg_gamma_n": ParamSpec(
        "dg_gamma_n", "dimensionless", 3.6,
        f"{_DG_SRC} test_1d.py: gamma_ramp_n Gamman stop=3.6; 문헌: A. Wettstein, O. Penzin, E. Lyumkis, VLSI Design 15(4), 751–759 (2002)",
        "density gradient 전자 보정 계수 Γ_n", model=_DG,
    ),
    "dg_gamma_nox": ParamSpec(
        "dg_gamma_nox", "dimensionless", 1.0, f"{_DG_SRC} test_1d.py: gamma_ramp_n Gammanox stop=1",
        "density gradient 산화막 계면 보정 계수 Γ_nox", model=_DG,
    ),
    "dg_m_n": ParamSpec(
        "dg_m_n", "dimensionless", 1.0903, f"{_DG_SRC} dg_common.py: set_dg_parameters meff_elec = 1.0903*mass_electron (Cogenda 기본값)",
        "density gradient 전자 유효 질량비 m_n/m_0", model=_DG, unit="m_0",
    ),
    "dg_m_nox": ParamSpec(
        "dg_m_nox", "dimensionless", 0.14,
        f"{_DG_SRC} dg_common.py: set_dg_parameters b_nox = 1e4*Gammanox*hbar^2/(6*q*0.14*mass_electron)",
        "산화막 전자 유효 질량비 m_nox/m_0", model=_DG, unit="m_0",
    ),
    "dg_m_tunnel": ParamSpec(
        "dg_m_tunnel", "dimensionless", 0.4, f"{_DG_SRC} dg_common.py: set_dg_parameters x_np = 1e2*hbar/(2*0.4*mass_electron*q*3.15)^0.5",
        "산화막 감쇠 길이의 터널 질량비 m_t/m_0", model=_DG, unit="m_0",
    ),
    "dg_barrier_n": ParamSpec(
        "dg_barrier_n", "dimensionless", 3.15,
        f"{_DG_SRC} dg_common.py: set_dg_parameters x_np = 1e2*hbar/(2*0.4*mass_electron*q*3.15)^0.5; "
        "문헌: A.J. Garcia-Loureiro et al., IEEE TCAD 30(6), 841–851 (2011)",
        "Si/SiO2 전도대 장벽 Φ_B", model=_DG, unit="eV",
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
        **_KLAASSEN,
        **_VELOCITY_SATURATION,
        **_PHILIPS_SURFACE,
        **_BANDGAP_NARROWING,
        **_FERMI_DIRAC,
        **_IMPACT_IONIZATION,
        **_DENSITY_GRADIENT,
    },
    "SiO2": {
        "eps_r": ParamSpec(
            "eps_r",
            "dimensionless",
            3.9,
            f"{_SP}:39 eps_ox = 3.9 (SetOxideParameters 112-119)",
            "비유전율(Permittivity = eps_r*eps_0)",
        ),
    },
    "Si3N4": {
        "eps_r": ParamSpec(
            "eps_r",
            "dimensionless",
            7.5,
            "문헌: S.M. Sze, K.K. Ng, Physics of Semiconductor Devices 3판(Wiley 2007) 부록 H 'Properties of SiO2 and Si3N4', 비유전율 7.5",
            "비유전율(Permittivity = eps_r*eps_0)",
        ),
    },
}

MATERIAL_CLASS: dict[str, str] = {"Si": "semiconductor", "SiO2": "insulator", "Si3N4": "insulator"}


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
            if specs[name].positive and v <= 0:
                issues.append((ploc, f"양수여야 한다: {value!r}"))
                continue
            vals[name] = v
        out[mat] = vals
    return out, issues


def resolve_material(
    material: str,
    overrides: dict[str, float] | None = None,
    override_source: str = "input:physics.params",
    models: Iterable[str] = (),
) -> dict[str, ResolvedParam]:
    """재료 표에 덮어쓰기를 적용한 값을 돌려준다(유도 값은 덮어쓴 뒤의 원본 값을 따른다).

    ``model``이 None이거나 ``models``에 든 모델의 파라미터만 돌려준다.
    """
    enabled = set(models)
    specs = {n: s for n, s in MATERIALS[material].items() if s.model is None or s.model in enabled}
    overrides = overrides or {}
    out: dict[str, ResolvedParam] = {}
    # 먼저 기본값이 있는 것, 다음에 유도 값.
    for name, spec in specs.items():
        if spec.default is None:
            continue
        if name in overrides:
            out[name] = ResolvedParam(overrides[name], spec.display_unit, override_source)
        else:
            out[name] = ResolvedParam(spec.default, spec.display_unit, spec.source)
    for name, spec in specs.items():
        if spec.default is not None:
            continue
        if name in overrides:
            out[name] = ResolvedParam(overrides[name], spec.display_unit, override_source)
        else:
            base = out[spec.derived_from]
            out[name] = ResolvedParam(base.value, spec.display_unit, f"{spec.source} (= {spec.derived_from})")
    return out


def devsim_parameters(material: str, resolved: dict[str, ResolvedParam], temperature: float) -> dict[str, float]:
    """재료의 DEVSIM 파라미터 이름과 값.

    Si는 SetSiliconParameters와 같은 이름 12개에 모델 파라미터(Klaassen 이름이 곧 DEVSIM 이름)를 더하고,
    절연체(SiO2, Si3N4)는 SetOxideParameters와 같은 두 이름이다(poisson.md 파라미터 표).
    """
    q = CONSTANTS["q"].value
    k = CONSTANTS["k"].value
    eps_0 = CONSTANTS["eps_0"].value
    if MATERIAL_CLASS.get(material) == "insulator":
        return {"Permittivity": resolved["eps_r"].value * eps_0, "ElectronCharge": q}
    if material != "Si":
        raise KeyError(f"모르는 재료: {material}")
    specs = MATERIALS[material]
    model_values = {name: p.value for name, p in resolved.items() if specs[name].model is not None}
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
        **model_values,
    }
