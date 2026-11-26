"""조립 API(opentcad.physics.assemble) 시험.

(1) check 거부, (2) 이동도 이름 표, (3) 1D 단일 영역에서 원본 호출 순서(O)와 assemble(N)이 만든 소자 상태가 같다,
(4) 1D MOS 커패시터(산화막 접촉·반도체-절연체 계면)와 (5) 1D Si/Si(반도체-반도체 계면)에서 O·N으로 solve해 비교한다.
(4)(5)는 원본 예제가 쓰지 않는 접촉·계면 종류의 보조 검증이다(예제 4개의 O/N 비교는 tests/stage2).

보조 solve 비교는 한 프로세스에서 O를 돌린 뒤 reset_devsim()과 extended 다시 켜기 후 N을 돌린다.
판정은 docs/testing.md 2단계 방법이다: 전위 max|Δψ| ≤ 1e-6 V, 반도체 운반자 max|Δn|/n·max|Δp|/p ≤ 1e-6,
모든 점 수렴, 전극 전류는 §0.4(제외 문턱 1e6 × I_floor).
"""

from __future__ import annotations

import numpy as np
import pytest
from _equiv import assert_same, devices_1d, devices_1d_two_regions, devices_2d, snapshot

from opentcad.engine import load_devsim, set_precision
from opentcad.physics import assemble, continuity
from opentcad.physics.assemble import ContactSpec, DeviceSpec, InterfaceSpec, PhysicsError, RegionSpec

DEVICE = "dev"
NM = 1e-7  # cm
BASE_MODELS = ("poisson", "continuity", "srh", "mobility.constant")

TOLERANCE = 1e-6
FLOOR_FACTOR = 1e6


@pytest.fixture
def ds():
    """시작과 끝에 reset. 끝에서는 정밀도 파라미터도 먼저 꺼 같은 프로세스의 뒤 시험이 double로 돈다."""
    devsim = load_devsim()
    devsim.reset_devsim()
    yield devsim
    set_precision(devsim, False)
    devsim.reset_devsim()


@pytest.fixture
def sp(ds):
    """원본 simple_physics(O 쪽에만 쓴다). 원본은 모듈 수준에서 devsim 함수를 가져오므로 devsim을 불러온 뒤에 가져온다."""
    from devsim.python_packages import simple_physics

    return simple_physics


def _spec(**changes) -> DeviceSpec:
    base = dict(
        device=DEVICE,
        dimension=1,
        models=BASE_MODELS,
        regions=(RegionSpec("r", "Si"),),
        contacts=(ContactSpec("a", "r", "ohmic"), ContactSpec("b", "r", "ohmic")),
    )
    return DeviceSpec(**{**base, **changes})


# ---------------------------------------------------------------- (1) check


def test_check_accepts_valid_specs():
    assemble.check(_spec())
    assemble.check(_mos_spec())
    assemble.check(_sisi_spec())


@pytest.mark.parametrize(
    ("spec", "expected"),
    [
        (_spec(contacts=(ContactSpec("a", "nowhere", "ohmic"),)), "영역 'nowhere'이 명세에 없다"),
        (
            _spec(
                regions=(RegionSpec("r", "Si"), RegionSpec("ox", "SiO2")),
                contacts=(ContactSpec("a", "ox", "ohmic"),),
            ),
            "ohmic 접촉은 semiconductor 영역에 붙인다",
        ),
        (
            _spec(
                regions=(RegionSpec("r", "Si"), RegionSpec("ox", "SiO2")),
                contacts=(ContactSpec("g", "r", "oxide"),),
            ),
            "oxide 접촉은 insulator 영역에 붙인다",
        ),
        (
            _spec(regions=(RegionSpec("ox", "SiO2"),), contacts=(ContactSpec("g", "ox", "oxide"),)),
            "반도체 영역이 하나도 없다",
        ),
        (_spec(regions=(RegionSpec("r", "GaAs"),), contacts=()), "모르는 재료 'GaAs'"),
        (_spec(contacts=(ContactSpec("a", "r", "schottky"),)), "모르는 접촉 종류 'schottky'"),
        (_spec(interfaces=(InterfaceSpec("i", "heterojunction"),)), "모르는 계면 종류 'heterojunction'"),
        (_spec(models=("poisson", "continuity")), "이동도 bulk 모델 하나가 필요하다"),
    ],
    ids=[
        "접촉 영역 없음",
        "절연체의 ohmic",
        "반도체의 oxide",
        "반도체 없음",
        "모르는 재료",
        "모르는 접촉 종류",
        "모르는 계면 종류",
        "모델 규칙은 카탈로그가 말한다",
    ],
)
def test_check_rejects(spec, expected):
    with pytest.raises(PhysicsError) as raised:
        assemble.check(spec)
    assert any(expected in issue for issue in raised.value.issues), raised.value.issues


def test_check_reports_every_issue_and_each_stage_checks_first(ds):
    spec = _spec(regions=(RegionSpec("ox", "SiO2"),), contacts=(ContactSpec("a", "ox", "ohmic"),))
    with pytest.raises(PhysicsError) as raised:
        assemble.check(spec)
    assert len(raised.value.issues) == 2  # 반도체 없음 + 절연체의 ohmic
    for stage in (assemble.potential_only, assemble.drift_diffusion):
        with pytest.raises(PhysicsError):
            stage(ds, spec)
    assert isinstance(raised.value, ValueError)


# ---------------------------------------------------------------- (2) names


@pytest.mark.parametrize(
    ("models", "electron_edge", "hole_edge", "electron_element", "vsat_input"),
    [
        ((), "mu_n", "mu_p", "mu_n", "mu_n"),
        (("velocity_saturation.philips",), "mu_n", "mu_p", "mu_vsat_e", "mu_n"),
        (("mobility.philips_surface",), "mu_n", "mu_p", "mu_e_0", "mu_e_0"),
        (("mobility.philips_surface", "velocity_saturation.philips"), "mu_n", "mu_p", "mu_vsat_e", "mu_e_0"),
        (("mobility.klaassen",), "mu_bulk_e", "mu_bulk_h", "mu_bulk_e", "mu_bulk_e"),
        (("mobility.klaassen", "velocity_saturation.philips"), "mu_bulk_e", "mu_bulk_h", "mu_vsat_e", "mu_bulk_e"),
        (("mobility.klaassen", "mobility.philips_surface"), "mu_bulk_e", "mu_bulk_h", "mu_e_0", "mu_e_0"),
        (
            ("mobility.klaassen", "mobility.philips_surface", "velocity_saturation.philips"),
            "mu_bulk_e",
            "mu_bulk_h",
            "mu_vsat_e",
            "mu_e_0",
        ),
    ],
    ids=["상수", "상수+vsat", "상수+표면", "상수+표면+vsat", "klaassen", "klaassen+vsat", "klaassen+표면", "klaassen+표면+vsat"],
)
def test_names_table(models, electron_edge, hole_edge, electron_element, vsat_input):
    got = assemble.names(_spec(models=models))
    assert (got.electron_edge_mobility, got.hole_edge_mobility, got.electron_element_mobility, got.vsat_input) == (
        electron_edge,
        hole_edge,
        electron_element,
        vsat_input,
    )


def test_resolved_parameters_follow_models_and_overrides():
    plain = assemble.resolved_parameters(_spec())
    assert set(plain) == {"Si"}
    assert "mu_max_e" not in plain["Si"]
    kla = assemble.resolved_parameters(
        _spec(models=(*BASE_MODELS[:3], "mobility.klaassen"), overrides={"Si": {"r5": -0.02, "taun": 2e-7}})
    )["Si"]
    assert kla["mu_max_e"].value == 1417
    assert kla["r5"].value == -0.02
    assert kla["taun"].value == 2e-7


# ---------------------------------------------------------------- 공통 도우미


def _doping(ds, device: str, region: str, donors: float, acceptors: float) -> None:
    """영역 전체에 같은 도핑(cm^-3)을 넣는다."""
    x = np.asarray(ds.get_node_model_values(device=device, region=region, name="x"))
    assemble.set_doping(ds, device, region, np.full_like(x, donors), np.full_like(x, acceptors))


def _solve(ds, absolute_error: float, maximum_iterations: int = 100) -> bool:
    result = ds.solve(
        type="dc",
        info=True,
        absolute_error=absolute_error,
        relative_error=1e-12,
        maximum_iterations=maximum_iterations,
    )
    return bool(result["converged"])


def _currents(ds, contacts: tuple[str, ...]) -> dict[str, tuple[float, float]]:
    return {
        c: (
            ds.get_contact_current(device=DEVICE, contact=c, equation=continuity.ELECTRON_CONTINUITY),
            ds.get_contact_current(device=DEVICE, contact=c, equation=continuity.HOLE_CONTINUITY),
        )
        for c in contacts
    }


def _point(ds, regions: tuple[str, ...], semiconductors: tuple[str, ...], contacts: tuple[str, ...]) -> dict:
    def values(names, name):
        return np.concatenate([np.asarray(ds.get_node_model_values(device=DEVICE, region=r, name=name)) for r in names])

    return {
        "psi": values(regions, "Potential"),
        "n": values(semiconductors, "Electrons"),
        "p": values(semiconductors, "Holes"),
        "current": _currents(ds, contacts),
    }


def _sweep(ds, contact: str, values, regions, semiconductors, contacts) -> list[dict]:
    """바이어스 점마다 solve하고 상태를 모은다. 수렴하지 않으면 그 점의 값은 만들지 않고 AssertionError."""
    points = []
    for v in values:
        ds.set_parameter(device=DEVICE, name=f"{contact}_bias", value=float(v))
        assert _solve(ds, absolute_error=1e10), f"{contact} = {v} V에서 수렴하지 않았다"
        points.append(_point(ds, regions, semiconductors, contacts))
    return points


def _noise_floor(points: list[dict]) -> float:
    """§0.3: 첫 점(모든 전극 0 V)의 전극 전류 최대, 모든 점의 전극 전류 합 최대 중 큰 값(전자+정공)."""
    totals = [{c: sum(i) for c, i in p["current"].items()} for p in points]
    return max(max(abs(i) for i in totals[0].values()), max(abs(sum(t.values())) for t in totals))


def _compare(o: list[dict], n: list[dict], label: str) -> dict[str, float]:
    """S2-2·S2-3·S2-1 판정. 돌려주는 값은 진단용 최대차."""
    assert len(o) == len(n)
    d_psi = max(float(np.max(np.abs(a["psi"] - b["psi"]))) for a, b in zip(o, n, strict=True))
    d_n = max(float(np.max(np.abs(a["n"] - b["n"]) / a["n"])) for a, b in zip(o, n, strict=True))
    d_p = max(float(np.max(np.abs(a["p"] - b["p"]) / a["p"])) for a, b in zip(o, n, strict=True))
    threshold = FLOOR_FACTOR * max(_noise_floor(o), _noise_floor(n))
    errors, excluded = [], 0
    for a, b in zip(o, n, strict=True):
        for contact in a["current"]:
            for k in (0, 1):  # 0: 전자, 1: 정공
                ref, got = a["current"][contact][k], b["current"][contact][k]
                if abs(ref) < threshold:
                    excluded += 1
                else:
                    errors.append(abs(got - ref) / abs(ref))
    d_i = max(errors, default=0.0)
    bitwise = all(
        np.array_equal(a[key], b[key]) for a, b in zip(o, n, strict=True) for key in ("psi", "n", "p")
    ) and all(a["current"] == b["current"] for a, b in zip(o, n, strict=True))
    print(
        f"[{label}] 점 {len(o)}개: max|Δψ| = {d_psi:.3e} V, max|Δn|/n = {d_n:.3e}, max|Δp|/p = {d_p:.3e}, "
        f"전극 전류 max e = {d_i:.3e} (비교 {len(errors)}개, 잡음 바닥 아래 {excluded}개, 문턱 {threshold:.3e}), "
        f"비트 같음 = {bitwise}"
    )
    assert d_psi <= TOLERANCE, "S2-2 전위"
    assert d_n <= TOLERANCE and d_p <= TOLERANCE, "S2-3 운반자"
    assert d_i <= TOLERANCE, "S2-1 전극 전류"
    return {"psi": d_psi, "n": d_n, "p": d_p, "i": d_i, "bitwise": float(bitwise)}


# ---------------------------------------------------------------- (3) 1D 단일 영역 스냅샷


def _build_diode_doping(ds, devices: tuple[str, ...]) -> None:
    devices_1d(ds, names=devices)
    for device in devices:
        x = np.asarray(ds.get_node_model_values(device=device, region="r", name="x"))
        left = x < 0.5 * (x.min() + x.max())
        assemble.set_doping(ds, device, "r", np.where(left, 0.0, 1e17), np.where(left, 1e17, 0.0))


def test_assemble_matches_original_call_order_before_solve(ds, sp):
    """(3) diode_common.py:157-200 순서(O)와 set_parameters·potential_only·drift_diffusion(N)이 같은 상태를 만든다."""
    from devsim.python_packages.model_create import CreateSolution

    _build_diode_doping(ds, ("o", "n"))
    # O: SetParameters, InitialSolution, DriftDiffusionInitialSolution
    sp.SetSiliconParameters("o", "r", 300)
    CreateSolution("o", "r", "Potential")
    sp.CreateSiliconPotentialOnly("o", "r")
    for contact in ("a", "b"):
        ds.set_parameter(device="o", name=sp.GetContactBiasName(contact), value=0.0)
        sp.CreateSiliconPotentialOnlyContact("o", "r", contact)
    CreateSolution("o", "r", "Electrons")
    CreateSolution("o", "r", "Holes")
    ds.set_node_values(device="o", region="r", name="Electrons", init_from="IntrinsicElectrons")
    ds.set_node_values(device="o", region="r", name="Holes", init_from="IntrinsicHoles")
    sp.CreateSiliconDriftDiffusion("o", "r")
    for contact in ("a", "b"):
        sp.CreateSiliconDriftDiffusionAtContact("o", "r", contact)
    # N
    spec = _spec(device="n")
    assemble.set_parameters(ds, spec)
    assemble.potential_only(ds, spec)
    assemble.drift_diffusion(ds, spec)

    snap = snapshot(ds, "n")
    for key in (
        "region/r/equation/ElectronContinuityEquation",
        "region/r/node/USRH",
        "contact/a/equation/PotentialEquation",
        "contact/b/equation/HoleContinuityEquation",
        "region/r/param/V_t",
    ):
        assert key in snap
    assert not any(k.startswith("region/r/param/mu_max") for k in snap)  # Klaassen 파라미터는 모델을 켤 때만
    assert_same(snapshot(ds, "o"), snap)


def test_assemble_without_srh_makes_zero_generation(ds):
    """srh를 끄면 생성항이 0 모델이다(이름은 srh를 켠 경우와 같다)."""
    _build_diode_doping(ds, ("n",))
    spec = _spec(device="n", models=("poisson", "continuity", "mobility.constant"))
    assemble.set_parameters(ds, spec)
    assemble.potential_only(ds, spec)
    assemble.drift_diffusion(ds, spec)
    snap = snapshot(ds, "n")
    for name in ("USRH", "ElectronGeneration", "HoleGeneration"):
        assert not np.any(snap[f"region/r/node/{name}"])


# ---------------------------------------------------------------- (4) 1D MOS 커패시터


def _mos_spec() -> DeviceSpec:
    return DeviceSpec(
        device=DEVICE,
        dimension=1,
        models=BASE_MODELS,
        regions=(RegionSpec("r0", "Si"), RegionSpec("r1", "SiO2")),
        contacts=(ContactSpec("body", "r0", "ohmic"), ContactSpec("gate", "r1", "oxide")),
        interfaces=(InterfaceSpec("i", "semiconductor_insulator"),),
    )


def _mos_mesh(ds) -> None:
    """r0 Si [0, 0.5 um], r1 SiO2 [0.5, 0.51 um], 접촉 body(r0 끝)·gate(r1 끝), 계면 i."""
    mesh = "mos1d"
    ds.create_1d_mesh(mesh=mesh)
    ds.add_1d_mesh_line(mesh=mesh, pos=0, ps=5e-6, tag="l")
    ds.add_1d_mesh_line(mesh=mesh, pos=0.5e-4, ps=5 * NM, tag="m")
    ds.add_1d_mesh_line(mesh=mesh, pos=0.51e-4, ps=2.5 * NM, tag="r")
    ds.add_1d_contact(mesh=mesh, name="body", tag="l", material="metal")
    ds.add_1d_contact(mesh=mesh, name="gate", tag="r", material="metal")
    ds.add_1d_region(mesh=mesh, material="Si", region="r0", tag1="l", tag2="m")
    ds.add_1d_region(mesh=mesh, material="SiO2", region="r1", tag1="m", tag2="r")
    ds.add_1d_interface(mesh=mesh, name="i", tag="m")
    ds.finalize_mesh(mesh=mesh)
    ds.create_device(mesh=mesh, device=DEVICE)


def _mos_original(ds, sp) -> list[dict]:
    from devsim.python_packages.model_create import CreateSolution

    _mos_mesh(ds)
    _doping(ds, DEVICE, "r0", donors=0.0, acceptors=1e17)
    sp.SetSiliconParameters(DEVICE, "r0", 300)
    sp.SetOxideParameters(DEVICE, "r1", 300)
    for region in ("r0", "r1"):
        CreateSolution(DEVICE, region, "Potential")
    sp.CreateSiliconPotentialOnly(DEVICE, "r0")
    sp.CreateOxidePotentialOnly(DEVICE, "r1", "log_damp")
    ds.set_parameter(device=DEVICE, name=sp.GetContactBiasName("body"), value=0.0)
    sp.CreateSiliconPotentialOnlyContact(DEVICE, "r0", "body")
    ds.set_parameter(device=DEVICE, name=sp.GetContactBiasName("gate"), value=0.0)
    sp.CreateOxideContact(DEVICE, "r1", "gate")
    sp.CreateSiliconOxideInterface(DEVICE, "i")
    assert _solve(ds, absolute_error=1e-13, maximum_iterations=30), "전위만 푸는 열평형이 수렴하지 않았다"
    CreateSolution(DEVICE, "r0", "Electrons")
    CreateSolution(DEVICE, "r0", "Holes")
    ds.set_node_values(device=DEVICE, region="r0", name="Electrons", init_from="IntrinsicElectrons")
    ds.set_node_values(device=DEVICE, region="r0", name="Holes", init_from="IntrinsicHoles")
    sp.CreateSiliconDriftDiffusion(DEVICE, "r0")
    sp.CreateSiliconDriftDiffusionAtContact(DEVICE, "r0", "body")
    return _mos_run(ds)


def _mos_assembled(ds) -> list[dict]:
    _mos_mesh(ds)
    _doping(ds, DEVICE, "r0", donors=0.0, acceptors=1e17)
    spec = _mos_spec()
    assemble.set_parameters(ds, spec)
    assemble.potential_only(ds, spec)
    assert _solve(ds, absolute_error=1e-13, maximum_iterations=30), "전위만 푸는 열평형이 수렴하지 않았다"
    assemble.drift_diffusion(ds, spec)
    return _mos_run(ds)


GATE_VOLTAGES = (0.0, 0.25, 0.5, 0.75)  # 0.89 V 부근부터는 원본(O)도 수렴하지 않는다(강반전, 0.01 V 스텝·반복 400회에도)


def _mos_run(ds) -> list[dict]:
    return _sweep(ds, "gate", GATE_VOLTAGES, ("r0", "r1"), ("r0",), ("body",))  # gate(산화막 접촉)에는 전류 방정식이 없다


def test_mos_capacitor_original_vs_assemble(ds, sp):
    """(4) gate 0 → 0.75 V(0.25 V 스텝, 강반전 직전까지): SetSilicon·SetOxide·...·CreateSiliconOxideInterface(O) 대 assemble(N)."""
    set_precision(ds, True)
    original = _mos_original(ds, sp)
    ds.reset_devsim()
    set_precision(ds, True)
    assembled = _mos_assembled(ds)
    for point, v in zip(original, GATE_VOLTAGES, strict=True):
        i_body = point["current"]["body"]
        print(f"  gate {v:.2f} V: body 전류(전자, 정공) = ({i_body[0]:.3e}, {i_body[1]:.3e}) A/cm^2 (진단)")
    _compare(original, assembled, "MOS 커패시터")
    # 시험이 자명하지 않음: gate 전압이 실제로 전위를 바꿨다.
    assert np.max(np.abs(original[-1]["psi"] - original[0]["psi"])) > 0.1


# ---------------------------------------------------------------- (5) 1D Si/Si


def _sisi_spec() -> DeviceSpec:
    return DeviceSpec(
        device=DEVICE,
        dimension=1,
        models=BASE_MODELS,
        regions=(RegionSpec("r0", "Si"), RegionSpec("r1", "Si")),
        contacts=(ContactSpec("a", "r0", "ohmic"), ContactSpec("b", "r1", "ohmic")),
        interfaces=(InterfaceSpec("i", "semiconductor_semiconductor"),),
    )


def _sisi_dope(ds) -> None:
    devices_1d_two_regions(ds, names=(DEVICE,))
    _doping(ds, DEVICE, "r0", donors=0.0, acceptors=1e17)
    _doping(ds, DEVICE, "r1", donors=1e17, acceptors=0.0)


def _sisi_run(ds) -> list[dict]:
    return _sweep(ds, "a", (0.0, 0.1, 0.2, 0.3, 0.4, 0.5), ("r0", "r1"), ("r0", "r1"), ("a", "b"))


def _sisi_original(ds, sp) -> list[dict]:
    """원본 순서: 전위만 푸는 식과 접촉, 드리프트-확산, 마지막에 CreateSiliconSiliconInterface(전위·전자·정공 연속 한 번에).

    계면 식이 연속 방정식 영역 식을 요구하므로 전위만 푸는 solve는 하지 않고 바로 열평형 DD를 푼다.
    """
    from devsim.python_packages.model_create import CreateSolution

    _sisi_dope(ds)
    for region in ("r0", "r1"):
        sp.SetSiliconParameters(DEVICE, region, 300)
        CreateSolution(DEVICE, region, "Potential")
        sp.CreateSiliconPotentialOnly(DEVICE, region)
    for contact, region in (("a", "r0"), ("b", "r1")):
        ds.set_parameter(device=DEVICE, name=sp.GetContactBiasName(contact), value=0.0)
        sp.CreateSiliconPotentialOnlyContact(DEVICE, region, contact)
    for region in ("r0", "r1"):
        CreateSolution(DEVICE, region, "Electrons")
        CreateSolution(DEVICE, region, "Holes")
        ds.set_node_values(device=DEVICE, region=region, name="Electrons", init_from="IntrinsicElectrons")
        ds.set_node_values(device=DEVICE, region=region, name="Holes", init_from="IntrinsicHoles")
        sp.CreateSiliconDriftDiffusion(DEVICE, region)
    for contact, region in (("a", "r0"), ("b", "r1")):
        sp.CreateSiliconDriftDiffusionAtContact(DEVICE, region, contact)
    sp.CreateSiliconSiliconInterface(DEVICE, "i")
    return _sisi_run(ds)


def _sisi_assembled(ds) -> list[dict]:
    _sisi_dope(ds)
    spec = _sisi_spec()
    assemble.set_parameters(ds, spec)
    assemble.potential_only(ds, spec)
    assemble.drift_diffusion(ds, spec)
    return _sisi_run(ds)


def test_silicon_silicon_interface_original_vs_assemble(ds, sp):
    """(5) a 0 → 0.5 V(0.1 V 스텝): CreateSiliconSiliconInterface(O) 대 assemble(N)."""
    set_precision(ds, True)
    original = _sisi_original(ds, sp)
    ds.reset_devsim()
    set_precision(ds, True)
    assembled = _sisi_assembled(ds)
    _compare(original, assembled, "Si/Si")
    assert max(abs(sum(i)) for i in original[-1]["current"].values()) > 0  # 순방향 전류가 흐른다


# ---------------------------------------------------------------- 2D 모든 모델


def test_all_models_assemble_in_2d(ds):
    """카탈로그의 모델 8개를 모두 켠 2D 조립이 끝까지 돌고 요소 연속·표면·속도 포화 모델이 만들어진다."""
    devices_2d(ds, names=(DEVICE,))
    models = (
        "poisson",
        "continuity",
        "srh",
        "mobility.klaassen",
        "continuity.electron_element",
        "mobility.philips_surface",
        "velocity_saturation.philips",
    )
    spec = _spec(dimension=2, models=models)
    _doping(ds, DEVICE, "r", donors=1e17, acceptors=1e15)
    assemble.set_parameters(ds, spec)
    assemble.potential_only(ds, spec)
    assemble.drift_diffusion(ds, spec)
    snap = snapshot(ds, DEVICE)
    assert snap["region/r/param/mu_max_e"] == 1417
    for key in ("region/r/edge/mu_bulk_e", "region/r/element/mu_e_0", "region/r/element/mu_vsat_e"):
        assert key in snap, key
    assert snap["region/r/equation/ElectronContinuityEquation"]["element_model"] == "ElementElectronCurrent"
    for contact in ("a", "b"):
        command = snap[f"contact/{contact}/equation/ElectronContinuityEquation"]
        assert command["element_current_model"] == "ElementElectronCurrent"
