"""파라미터 표·출처·덮어쓰기 시험(devsim 없이)."""

from __future__ import annotations

import importlib.util
import re
from pathlib import Path

import pytest

from opentcad.physics.models import MODELS
from opentcad.physics.params import (
    CONSTANTS,
    MATERIAL_CLASS,
    MATERIALS,
    devsim_parameters,
    parse_overrides,
    resolve_material,
)

OVERRIDE = "input:physics.params"


def test_상수는_testing_0_1_표와_같다():
    assert CONSTANTS["q"].value == 1.6e-19
    assert CONSTANTS["k"].value == 1.3806503e-23
    assert CONSTANTS["eps_0"].value == 8.85e-14


def test_density_gradient_상수는_원본_dg_common_값과_출처다():
    assert (CONSTANTS["hbar"].value, CONSTANTS["hbar"].unit) == (1.054571596e-34, "J*s")
    assert (CONSTANTS["m_0"].value, CONSTANTS["m_0"].unit) == (9.10938188e-31, "kg")
    assert all("devsim_density_gradient 58bc1bb dg_common.py: set_dg_parameters" in CONSTANTS[n].source for n in ("hbar", "m_0"))


def test_Si_기본값은_testing_0_1_표와_같다():
    r = resolve_material("Si")
    assert r["eps_r"].value == 11.1
    assert r["n_i"].value == 1.0e10
    assert (r["mu_n"].value, r["mu_p"].value) == (400.0, 200.0)
    assert (r["taun"].value, r["taup"].value) == (1e-5, 1e-5)
    assert (r["n1"].value, r["p1"].value) == (1.0e10, 1.0e10)
    assert set(r) == {n for n, s in MATERIALS["Si"].items() if s.model is None}  # 모델 없이는 재료 기본 8개


def test_기본값은_출처를_갖는다():
    r = resolve_material("Si")
    assert all("simple_physics.py" in p.source for p in r.values())
    assert r["n1"].source.endswith("(= n_i)")
    assert r["taun"].unit == "s" and r["n_i"].unit == "cm^-3" and r["mu_n"].unit == "cm^2/(V*s)"


def test_YAML_덮어쓰기와_출처():
    overrides, issues = parse_overrides({"Si": {"taun": "1e-7 s", "taup": "1e-7 s"}})
    assert issues == []
    r = resolve_material("Si", overrides["Si"], OVERRIDE)
    assert (r["taun"].value, r["taup"].value) == (1e-7, 1e-7)
    assert r["taun"].source == r["taup"].source == OVERRIDE
    assert r["mu_n"].source.startswith("DEVSIM 2.12.0")  # 덮어쓰지 않은 값은 기본 출처


def test_덮어쓴_출처_기본_문자열():
    r = resolve_material("Si", {"taun": 1e-7})
    assert r["taun"].source == OVERRIDE


def test_n1_p1은_n_i에서_유도된다():
    r = resolve_material("Si", {"n_i": 2e10}, OVERRIDE)
    assert (r["n1"].value, r["p1"].value) == (2e10, 2e10)
    assert "(= n_i)" in r["n1"].source  # 덮어쓴 n_i를 따르지만 출처는 유도 표기
    r = resolve_material("Si", {"n1": 5e9}, OVERRIDE)
    assert r["n1"].value == 5e9 and r["n1"].source == OVERRIDE
    assert r["p1"].value == 1.0e10


def test_as_dict는_JSON으로_쓸_수_있다():
    assert resolve_material("Si")["taun"].as_dict() == {
        "value": 1e-5,
        "unit": "s",
        "source": MATERIALS["Si"]["taun"].source,
    }


def test_devsim_parameters_이름과_값():
    r = resolve_material("Si")
    p = devsim_parameters("Si", r, 300.0)
    assert set(p) == {
        "Permittivity", "ElectronCharge", "n_i", "T", "kT", "V_t",
        "mu_n", "mu_p", "n1", "p1", "taun", "taup",
    }  # fmt: skip
    assert p["Permittivity"] == 11.1 * 8.85e-14
    assert p["ElectronCharge"] == 1.6e-19
    assert p["T"] == 300.0


@pytest.mark.parametrize("temperature", [300.0, 350.0, 250.0])
def test_V_t는_항상_kT_q(temperature):
    p = devsim_parameters("Si", resolve_material("Si"), temperature)
    assert p["kT"] == 1.3806503e-23 * temperature
    assert p["V_t"] == 1.3806503e-23 * temperature / 1.6e-19


def test_V_t_300K는_0_0258872():
    assert devsim_parameters("Si", resolve_material("Si"), 300.0)["V_t"] == pytest.approx(0.0258872, abs=1e-7)


@pytest.mark.parametrize(
    "raw, loc, fragment",
    [
        ({"GaAs": {"taun": "1 s"}}, "physics.params.GaAs", "모르는 재료"),
        ({"Si": {"tau": "1 s"}}, "physics.params.Si.tau", "없는 파라미터"),
        ({"Si": {"taun": "1 V"}}, "physics.params.Si.taun", "쓸 수 없는 단위"),
        ({"Si": {"taun": "1e-7"}}, "physics.params.Si.taun", "단위가 없다"),
        ({"Si": {"taun": "0 s"}}, "physics.params.Si.taun", "양수"),
        ({"Si": {"taun": "-1 s"}}, "physics.params.Si.taun", "양수"),
        ({"Si": {"mu_max_e": -1}}, "physics.params.Si.mu_max_e", "양수여야 한다"),
        ({"Si": {"vsat_e": "1e7 m/s"}}, "physics.params.Si.vsat_e", "쓸 수 없는 단위"),
        ({"Si": 3}, "physics.params.Si", "표여야"),
        ([1], "physics.params", "표여야"),
    ],
)
def test_parse_overrides_오류(raw, loc, fragment):
    _, issues = parse_overrides(raw)
    assert any(l == loc and fragment in m for l, m in issues), issues


def test_모델_카탈로그_이름():
    assert list(MODELS) == [
        "poisson",
        "continuity",
        "srh",
        "mobility.constant",
        "mobility.klaassen",
        "continuity.electron_element",
        "mobility.philips_surface",
        "velocity_saturation.philips",
        "bandgap_narrowing.slotboom",
        "statistics.fermi_dirac",
        "velocity_saturation.philips_fulljac",
        "impact_ionization.vanoverstraeten",
        "density_gradient.electron",
        "continuity.hole_element",
    ]


# 확장된 표(Klaassen·속도 포화·Philips 표면·산화막) -------------------------------------

STAGE1_MODELS_LIST = ["poisson", "continuity", "srh", "mobility.constant"]
BASE_NAMES = {"eps_r", "n_i", "mu_n", "mu_p", "taun", "taup", "n1", "p1"}


def _original_klaassen() -> dict[str, tuple[float, int]]:
    """설치된 DEVSIM의 Klaassen.py에서 set_parameter 줄을 읽는다(이름 -> (값, 줄 번호)). 원본이 기준이다."""
    spec = importlib.util.find_spec("devsim")  # 최상위 패키지는 import하지 않고 위치만 찾는다
    source = Path(spec.origin).parent / "python_packages" / "Klaassen.py"
    pattern = re.compile(r'set_parameter\(device=device, region=region, name="(\w+)", value=([^)]+)\)')
    out = {}
    for number, line in enumerate(source.read_text(encoding="utf-8").splitlines(), start=1):
        m = pattern.search(line)
        if m:
            out[m.group(1)] = (float(m.group(2)), number)
    return out


KLAASSEN_FAMILY = ("mobility.klaassen", "velocity_saturation.philips", "mobility.philips_surface")


def _model_specs(model: str | None = None) -> dict:
    return {n: s for n, s in MATERIALS["Si"].items() if s.model is not None and model in (None, s.model)}


def test_새_파라미터_49개의_값과_줄이_원본_Klaassen_py와_같다():
    original = _original_klaassen()
    specs = {n: s for n, s in _model_specs().items() if s.model in KLAASSEN_FAMILY}  # Klaassen.py 값을 옮긴 세 모델
    assert len(original) == len(specs) == 49
    assert set(specs) == set(original)
    for name, spec in specs.items():
        value, line = original[name]
        assert spec.default == value, name
        assert f"Klaassen.py:{line} Set_Mobility_Parameters" in spec.source, name


def test_모델별_파라미터_개수와_출처_문헌():
    assert len(_model_specs("mobility.klaassen")) == 31
    assert len(_model_specs("velocity_saturation.philips")) == 2
    assert len(_model_specs("mobility.philips_surface")) == 16
    assert all("Klaassen, Solid-State" in s.source for s in _model_specs("mobility.klaassen").values())
    assert all("Darwish" in s.source for s in _model_specs("mobility.philips_surface").values())
    assert all("문헌 대조 안 함" in s.source for s in _model_specs("velocity_saturation.philips").values())


def test_BGN_파라미터_표는_문헌_값과_출처를_갖는다():
    specs = _model_specs("bandgap_narrowing.slotboom")
    assert {n: (s.default, s.display_unit) for n, s in specs.items()} == {
        "bgn_V0": (6.92e-3, "V"),
        "bgn_N0": (1.3e17, "cm^-3"),
        "bgn_C": (0.5, "1"),
    }
    assert all("Klaassen, J.W. Slotboom, H.C. de Graaff, Solid-State Electron. 35(2), 125" in s.source for s in specs.values())
    r = resolve_material("Si", {"bgn_N0": 2e17}, models=["bandgap_narrowing.slotboom"])
    assert len(r) == 8 + 3 and r["bgn_N0"].source == OVERRIDE
    assert devsim_parameters("Si", r, 300.0)["bgn_V0"] == 6.92e-3
    assert "bgn_V0" not in devsim_parameters("Si", resolve_material("Si"), 300.0)


def test_FD_파라미터_표는_문헌_값과_출처를_갖는다():
    specs = _model_specs("statistics.fermi_dirac")
    assert {n: (s.default, s.display_unit) for n, s in specs.items()} == {"N_c": (2.8e19, "cm^-3"), "N_v": (1.04e19, "cm^-3")}
    assert all("S.M. Sze, Physics of Semiconductor Devices 2판 (1981) 부록 G" in s.source for s in specs.values())
    r = resolve_material("Si", {"N_c": 3e19}, models=["statistics.fermi_dirac"])
    assert len(r) == 8 + 2 and r["N_c"].source == OVERRIDE
    assert devsim_parameters("Si", r, 300.0)["N_v"] == 1.04e19
    assert "N_c" not in devsim_parameters("Si", resolve_material("Si"), 300.0)


def test_II_파라미터_표는_문헌_값과_단위_출처를_갖는다():
    specs = _model_specs("impact_ionization.vanoverstraeten")
    assert {n: (s.default, s.display_unit) for n, s in specs.items()} == {
        "ii_an": (7.03e5, "1/cm"),
        "ii_bn": (1.231e6, "V/cm"),
        "ii_ap_lo": (1.582e6, "1/cm"),
        "ii_bp_lo": (2.036e6, "V/cm"),
        "ii_ap_hi": (6.71e5, "1/cm"),
        "ii_bp_hi": (1.693e6, "V/cm"),
        "ii_E0": (4.0e5, "V/cm"),
    }
    assert all("R. van Overstraeten, H. de Man, Solid-State Electron. 13, 583–608 (1970)" in s.source for s in specs.values())
    r = resolve_material("Si", {"ii_E0": 5e5}, models=["impact_ionization.vanoverstraeten"])
    assert len(r) == 8 + 7 and r["ii_E0"].source == OVERRIDE and r["ii_E0"].unit == "V/cm"
    assert devsim_parameters("Si", r, 300.0)["ii_an"] == 7.03e5
    assert "ii_an" not in devsim_parameters("Si", resolve_material("Si"), 300.0)
    overrides, issues = parse_overrides({"Si": {"ii_an": "8e5", "ii_bn": 1.3e6}})
    assert issues == [] and overrides["Si"] == {"ii_an": 8e5, "ii_bn": 1.3e6}


def test_DG_파라미터_표는_원본_값과_출처_단위를_갖는다():
    specs = _model_specs("density_gradient.electron")
    assert {n: (s.default, s.display_unit) for n, s in specs.items()} == {
        "dg_gamma_n": (3.6, "1"),
        "dg_gamma_nox": (1.0, "1"),
        "dg_m_n": (1.0903, "m_0"),
        "dg_m_nox": (0.14, "m_0"),
        "dg_m_tunnel": (0.4, "m_0"),
        "dg_barrier_n": (3.15, "eV"),
    }
    assert all(s.source.startswith("devsim_density_gradient 58bc1bb ") for s in specs.values())
    assert "test_1d.py: gamma_ramp_n Gamman stop=3.6" in specs["dg_gamma_n"].source and "Wettstein" in specs["dg_gamma_n"].source
    assert "meff_elec = 1.0903*mass_electron" in specs["dg_m_n"].source
    assert "Garcia-Loureiro" in specs["dg_barrier_n"].source
    r = resolve_material("Si", {"dg_gamma_n": 3.0}, models=["density_gradient.electron"])
    assert len(r) == 8 + 6 and r["dg_gamma_n"].source == OVERRIDE
    assert devsim_parameters("Si", r, 300.0)["dg_m_n"] == 1.0903
    assert "dg_gamma_n" not in devsim_parameters("Si", resolve_material("Si"), 300.0)


def test_기존_8개는_model이_없고_1단계_표가_그대로다():
    assert {n for n, s in MATERIALS["Si"].items() if s.model is None} == BASE_NAMES
    r = resolve_material("Si", models=STAGE1_MODELS_LIST)
    assert r == resolve_material("Si")
    assert set(r) == BASE_NAMES
    assert r["taun"].source == "DEVSIM 2.12.0 python_packages/simple_physics.py: SetSiliconParameters taun = 1e-5"


def test_Klaassen을_켜면_31개가_더해진다():
    r = resolve_material("Si", models=["mobility.klaassen"])
    assert len(r) == 8 + 31
    assert r["mu_max_e"].as_dict()["unit"] == "cm^2/(V*s)" and r["Nref_D"].unit == "cm^-3"
    assert r["r5"].value == -0.01552
    assert "vsat_e" not in r and "alpha_e" not in r
    everything = resolve_material(
        "Si", models=["mobility.klaassen", "mobility.philips_surface", "velocity_saturation.philips"]
    )
    assert len(everything) == 8 + 49


def test_속도와_합성_단위_표시():
    r = resolve_material("Si", models=["mobility.philips_surface", "velocity_saturation.philips"])
    assert r["vsat_e"].unit == "cm/s" and r["B_e"].unit == "cm/s"
    assert r["C_e"].unit == "cm^2/(V*s)*(V/cm)^(1/3)*cm^(3*tau_e)"
    assert r["alpha_h"].unit == "cm^(3-3*eta_h)"
    assert r["delta_e"].unit == "cm^2/(V*s)*(V/cm)^gamma_e"
    assert r["A_e"].unit == "1"


def test_r5는_음수와_0과_양수를_받는다():
    for value in (-0.02, 0, 0.5):
        overrides, issues = parse_overrides({"Si": {"r5": value}})
        assert issues == [] and overrides["Si"]["r5"] == value
    r = resolve_material("Si", {"r5": -0.02}, models=["mobility.klaassen"])
    assert r["r5"].value == -0.02 and r["r5"].source == OVERRIDE


def test_속도_덮어쓰기는_cm_s로_읽는다():
    overrides, issues = parse_overrides({"Si": {"vsat_e": "2e7 cm/s", "vsat_h": 1e7}})
    assert issues == [] and overrides["Si"] == {"vsat_e": 2e7, "vsat_h": 1e7}
    r = resolve_material("Si", overrides["Si"], models=["velocity_saturation.philips"])
    assert r["vsat_e"].value == 2e7 and r["vsat_e"].source == OVERRIDE


def test_Si_devsim_이름은_기존_12개에_모델_파라미터를_그대로_더한다():
    models = ["mobility.klaassen", "mobility.philips_surface", "velocity_saturation.philips"]
    p = devsim_parameters("Si", resolve_material("Si", models=models), 300.0)
    assert len(p) == 12 + 49
    original = _original_klaassen()
    assert {n: p[n] for n in original} == {n: v for n, (v, _) in original.items()}
    assert set(devsim_parameters("Si", resolve_material("Si", models=["mobility.klaassen"]), 300.0)) == (
        set(devsim_parameters("Si", resolve_material("Si"), 300.0)) | set(_model_specs("mobility.klaassen"))
    )


def test_SiO2는_비유전율만_갖고_DEVSIM_두_이름으로_사상된다():
    r = resolve_material("SiO2")
    assert set(r) == {"eps_r"} and r["eps_r"].value == 3.9
    assert devsim_parameters("SiO2", r, 300.0) == {"Permittivity": 3.9 * 8.85e-14, "ElectronCharge": 1.6e-19}
    assert (MATERIAL_CLASS["Si"], MATERIAL_CLASS["SiO2"]) == ("semiconductor", "insulator")
    overrides, issues = parse_overrides({"SiO2": {"eps_r": 4.2}})
    assert issues == [] and overrides == {"SiO2": {"eps_r": 4.2}}


def test_Si3N4는_절연체로_SiO2와_같은_두_DEVSIM_이름에_사상된다():
    r = resolve_material("Si3N4")
    assert set(r) == {"eps_r"} and r["eps_r"].value == 7.5 and "Sze" in r["eps_r"].source
    assert MATERIAL_CLASS["Si3N4"] == "insulator"
    eps_0, q = CONSTANTS["eps_0"].value, CONSTANTS["q"].value
    assert devsim_parameters("Si3N4", r, 300.0) == {"Permittivity": r["eps_r"].value * eps_0, "ElectronCharge": q}
    overrides, issues = parse_overrides({"Si3N4": {"eps_r": -1}})
    assert overrides == {"Si3N4": {}} and [loc for loc, _ in issues] == ["physics.params.Si3N4.eps_r"]


def test_모르는_재료는_devsim_parameters가_거부한다():
    with pytest.raises(KeyError, match="GaAs"):
        devsim_parameters("GaAs", {}, 300.0)
