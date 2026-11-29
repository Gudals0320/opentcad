"""velocity_saturation.philips_fulljac 시험(velocity_saturation.md 7절): 빠진 Eparallel 도함수 6개가 Jacobian을 맞추고 해는 같다.

작은 2D 소자(tests/_equiv.devices_2d, 0.1 µm 막대, donor는 대각 기울기 1e17 → 3e17)를 `assemble`이 조립해 풀고, 그 해에서 전자 연속 방정식 잔차의
중앙 차분과 조립 Jacobian(`get_matrix_and_rhs`)을 비교한다. 막대에 걸린 전압의 전계가 크고 전류가 전계와 같은 방향이라
속도 포화가 실제로 걸린다(p–n 꼴은 전자 확산 전류가 전계와 반대라 걸리지 않는다). 어림 함수와 카탈로그 규칙 시험은 각각
test_cards_compare.py·test_physics_catalog.py에 있다.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from _equiv import devices_2d

from opentcad.engine import configure_threads, set_precision
from opentcad.physics import assemble, contacts, models
from opentcad.physics.assemble import ContactSpec, DeviceSpec, RegionSpec
from opentcad.structure import load_structure
from opentcad.verify.cards_compare import ESTIMATES, VS, VS_FULLJAC

DEVICE, REGION = "n", "r"
BASE = ("poisson", "continuity", "mobility.constant", models.ELEMENT_CURRENT)
PHILIPS = (models.VELOCITY_SATURATION,)
FULLJAC = (models.VS_FULLJAC,)
BIAS = (0.2, 0.4, 0.6)  # b 접촉 바이어스(V), a는 0 V. 막대 길이 0.1 µm라 평균 전계 6e4 V/cm(μE/v_sat ≈ 2.4)
PERTURBATION = 1e-7  # 중앙 차분의 상대 섭동(진단 3절)
JACOBIAN_LIMIT = 1e-6  # 채운 Jacobian의 행 상대 오차 한도(할 일 24)
EXAMPLES = Path(__file__).resolve().parent.parent / "examples" / "models"
ROWS = 1  # 비교할 안쪽 노드 행 수(막대 가운데 x에서 y가 안쪽인 노드들의 한가운데). 행마다 열 둘레를 모두 섭동하므로 시간이 행 수에 비례한다


def _spec(extra: tuple[str, ...]) -> DeviceSpec:
    return DeviceSpec(
        device=DEVICE,
        dimension=2,
        models=(*BASE, *extra),
        regions=(RegionSpec(REGION, "Si"),),
        contacts=(ContactSpec("a", REGION, "ohmic"), ContactSpec("b", REGION, "ohmic")),
    )


def _assemble(ds, extra: tuple[str, ...]) -> DeviceSpec:
    """소자를 새로 만들어 모델을 조립한다(extended 정밀도). 푸는 것은 호출한 쪽의 일이다."""
    ds.reset_devsim()
    configure_threads(ds, 1)
    set_precision(ds, True)
    devices_2d(ds, names=(DEVICE,))
    spec = _spec(extra)
    assemble.set_parameters(ds, spec)
    x = np.asarray(ds.get_node_model_values(device=DEVICE, region=REGION, name="x"))
    y = np.asarray(ds.get_node_model_values(device=DEVICE, region=REGION, name="y"))
    donors = 1e17 * (1.0 + 2.0 * (x + y) / (x.max() + y.max()))  # 대각 기울기(1e17 → 3e17): 전류에 y 성분이 생겨 방향이 바뀐다
    assemble.set_doping(ds, DEVICE, REGION, donors, np.zeros(x.size))
    assemble.potential_only(ds, spec)
    return spec


def _solve(ds, absolute_error: float) -> None:
    ds.solve(type="dc", absolute_error=absolute_error, relative_error=1e-12, maximum_iterations=100)


def _solved(ds, extra: tuple[str, ...]) -> DeviceSpec:
    """열평형을 푼 뒤 b 접촉을 BIAS로 올려 푼다."""
    spec = _assemble(ds, extra)
    _solve(ds, 1.0)
    assemble.drift_diffusion(ds, spec)
    _solve(ds, 1e10)
    for voltage in BIAS:
        contacts.set_bias(ds, DEVICE, "b", voltage)
        _solve(ds, 1e10)
    return spec


def _state(ds) -> dict[str, np.ndarray]:
    return {
        name: np.asarray(ds.get_node_model_values(device=DEVICE, region=REGION, name=name))
        for name in ("Potential", "Electrons", "Holes")
    }


def _set_state(ds, state: dict[str, np.ndarray]) -> None:
    for name, values in state.items():
        ds.set_node_values(device=DEVICE, region=REGION, name=name, values=[float(v) for v in values])


def _terminal_current(ds) -> float:
    return sum(
        ds.get_contact_current(device=DEVICE, contact="b", equation=equation)
        for equation in ("ElectronContinuityEquation", "HoleContinuityEquation")
    )


def _system(ds) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """조립한 계의 CSR (ap, ai, av)와 rhs. 행렬은 A = −∂rhs/∂x다."""
    static = ds.get_matrix_and_rhs(format="csr")["static"]
    return tuple(np.asarray(static[key]) for key in ("ap", "ai", "av", "rhs"))  # type: ignore[return-value]


def jacobian_row_errors(ds, state: dict[str, np.ndarray]) -> tuple[dict[str, np.ndarray], int]:
    """조립을 마친 소자의 `state`에서 전자 연속 방정식 안쪽 노드 `ROWS`개의 행·변수(Potential, Electrons)마다 max_c |A − FD| / max_c |FD|(열 c = 그 변수의 열).

    FD는 rhs의 중앙 차분(상대 섭동 `PERTURBATION`, extended)이다. 둘째 값은 속도 포화가 걸린 요소(μ·E∥/v_sat > 0.1)의 수다.
    """
    _set_state(ds, state)
    ds.solve(type="dc", absolute_error=1e300, relative_error=1e300, maximum_iterations=1)  # 방정식 번호를 정한다. 수렴 판정을 바로 통과한다
    _set_state(ds, state)
    numbers = {
        name: np.asarray(ds.get_equation_numbers(device=DEVICE, region=REGION, equation=f"{name}Equation"))
        for name in ("Potential", "ElectronContinuity")
    }
    columns_of = {"Potential": numbers["Potential"], "Electrons": numbers["ElectronContinuity"]}  # 변수 번호 = 같은 변수 방정식 번호
    x = np.asarray(ds.get_node_model_values(device=DEVICE, region=REGION, name="x"))
    y = np.asarray(ds.get_node_model_values(device=DEVICE, region=REGION, name="y"))
    middle = np.flatnonzero((np.abs(x - 0.5 * x.max()) < 1e-8) & (y > 1e-8) & (y < y.max() - 1e-8))
    nodes = middle[(np.arange(ROWS) + 1) * middle.size // (ROWS + 1)]
    rows = numbers["ElectronContinuity"][nodes]

    ap, ai, av, _ = _system(ds)
    assembled = {row: dict(zip(ai[ap[row] : ap[row + 1]], av[ap[row] : ap[row + 1]], strict=True)) for row in rows}
    perturbed = [
        (name, node, int(column))
        for name, numbered in columns_of.items()
        for node, column in enumerate(numbered)
        if any(column in entries for entries in assembled.values())
    ]
    fd = {row: {} for row in rows}
    for name, node, column in perturbed:
        base = state[name][node]
        step = PERTURBATION * abs(base) if base != 0.0 else PERTURBATION
        rhs = []
        for sign in (1.0, -1.0):
            moved = {key: value.copy() for key, value in state.items()}
            moved[name][node] = base + sign * step
            _set_state(ds, moved)
            rhs.append(_system(ds)[3])
        for row in rows:
            fd[row][column] = -(rhs[0][row] - rhs[1][row]) / (2.0 * step)
    _set_state(ds, state)

    errors = {}
    for variable in columns_of:
        errors[variable] = np.empty(rows.size)
        for k, row in enumerate(rows):  # 변수마다 크기가 12자릿수 달라 열 묶음별로 정규화한다
            columns = [column for name, _, column in perturbed if name == variable and column in assembled[row]]
            diff = max(abs(assembled[row][c] - fd[row][c]) for c in columns)
            errors[variable][k] = diff / max(abs(fd[row][c]) for c in columns)
    if "vsat_e" not in ds.get_parameter_list(device=DEVICE, region=REGION):
        return errors, 0
    mu = ds.get_parameter(device=DEVICE, region=REGION, name="mu_n")
    vsat = ds.get_parameter(device=DEVICE, region=REGION, name="vsat_e")
    eparallel = np.asarray(ds.get_element_model_values(device=DEVICE, region=REGION, name="Eparallel_ElectronCurrent"))
    return errors, int(np.count_nonzero(mu * eparallel / vsat > 0.1))


_SOLVED: dict[str, dict] = {}  # 프로세스마다 한 번 푼 해(numpy 값만, DEVSIM 상태는 담지 않는다)


def _reference(ds, key: str, extra: tuple[str, ...]) -> dict:
    """`extra` 모델로 푼 해: 노드 해, 단자 전류, μ_sat/μ의 최솟값(속도 포화가 걸린 정도)."""
    if key not in _SOLVED:
        _solved(ds, extra)
        ratio = np.asarray(ds.get_element_model_values(device=DEVICE, region=REGION, name="mu_vsat_e"))
        _SOLVED[key] = {
            "state": _state(ds),
            "current": _terminal_current(ds),
            "ratio": float(np.min(ratio / ds.get_parameter(device=DEVICE, region=REGION, name="mu_n"))),
        }
    return _SOLVED[key]


def _jacobian(ds, extra: tuple[str, ...]) -> tuple[dict[str, np.ndarray], int, list[str]]:
    """fulljac으로 푼 해에서 `extra` 모델 소자의 행 오차, 포화 요소 수, 요소 모델 이름."""
    state = _reference(ds, "fulljac", FULLJAC)["state"]
    assemble.drift_diffusion(ds, _assemble(ds, extra))
    errors, active = jacobian_row_errors(ds, state)
    return errors, active, list(ds.get_element_model_list(device=DEVICE, region=REGION))


def test_fulljac_채운_Jacobian이_중앙_차분과_맞다(ds):
    errors, active, names = _jacobian(ds, FULLJAC)
    assert active > 0  # 속도 포화가 실제로 걸린 해다
    assert errors["Electrons"].max() <= JACOBIAN_LIMIT and errors["Potential"].max() <= JACOBIAN_LIMIT, errors
    added = [f"Eparallel_ElectronCurrent:{v}@en{k}" for v in ("Electrons", "Holes") for k in range(3)]
    assert set(added) <= set(names) and not [n for n in names if n.startswith("Eparallel_HoleCurrent")]


def test_philips는_빠진_Eparallel_도함수로_Electrons_열이_틀리다(ds):
    errors, active, names = _jacobian(ds, PHILIPS)
    assert active > 0
    assert errors["Potential"].max() <= JACOBIAN_LIMIT  # Potential 열은 원본도 맞다
    assert errors["Electrons"].min() > 1e-4, errors  # 채운 값(≤ 1e-6)의 100배 넘게 틀린다
    assert not [n for n in names if n.startswith("Eparallel_ElectronCurrent:") and not n.endswith(("Potential@en0", "Potential@en1", "Potential@en2"))]


def test_같은_해에_수렴하고_속도_포화가_걸려_있다(ds):
    philips = _reference(ds, "philips", PHILIPS)
    fulljac = _reference(ds, "fulljac", FULLJAC)
    assert fulljac["ratio"] < 0.5  # 포화가 걸려 이동도가 절반 아래로 눌린 요소가 있다
    assert abs(fulljac["current"] - philips["current"]) <= 1e-9 * abs(philips["current"])
    for name in philips["state"]:
        assert np.allclose(fulljac["state"][name], philips["state"][name], rtol=1e-9, atol=0.0)


def test_조립은_새_이름이_켜졌을_때만_Eparallel_도함수를_더하고_파라미터는_philips_것이다(ds):
    spec = _spec(FULLJAC)
    assert assemble.names(spec).electron_element_mobility == "mu_vsat_e"
    vsat = assemble.resolved_parameters(spec)["Si"]["vsat_e"]
    assert vsat.value == 1.0e7 and "Klaassen.py:59" in vsat.source
    assert "vsat_e" not in assemble.resolved_parameters(_spec(()))["Si"]
    assert models.entry(models.VS_FULLJAC).__name__ == "create_philips_vsat_fulljac"


def test_S4_5_어림은_philips_행과_같고_fulljac만_켠_구조에서도_vsat_e를_찾는다():
    off = load_structure(EXAMPLES / "mos-L0p50-vsoff.yaml")
    on = load_structure(EXAMPLES / "mos-L0p50-vs.yaml")
    assert models.VS_FULLJAC in on.physics.models and models.VELOCITY_SATURATION not in on.physics.models
    assert ESTIMATES[VS_FULLJAC](off, on) == pytest.approx(-0.19000531356514305, rel=1e-12)  # velocity_saturation.md 식 2의 손 계산
    assert ESTIMATES[VS_FULLJAC] is ESTIMATES[VS]
