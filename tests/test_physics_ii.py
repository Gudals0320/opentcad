"""충돌 이온화 시험: 이온화 계수 출처 값, 매끄러운 구동력, 섭동 어림(합성 edge 필드 손 계산 표), Hu 진단, 손 도함수의 유한 차분 대조,
1D 조립 스모크.

기준 입력은 tests/data/stage4b/n20-small.yaml(노드 257개)이다. 끈·켠 짝은 같은 소자를 풀어 비교하고, 합성 필드·Hu 시험은 devsim을 쓰지 않는다.
손 계산 값은 src/opentcad/physics/impact_ionization.md 식 2·3·5·7의 표다.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.engine import set_precision
from opentcad.physics import assemble, contacts
from opentcad.physics.impact_ionization import (
    DRIVE_J0,
    DRIVE_W,
    body_current_from_edges,
    drive_field,
    hu_body_current_ratio,
    ii_parameters,
    ionization_coefficients,
)
from opentcad.results import load_run
from opentcad.run import run_structure
from opentcad.run.device import build_device, structure_spec
from opentcad.structure import load_structure, validate_structure
from opentcad.verify.cards import CARDS, card_s1_5

ROOT = Path(__file__).resolve().parent.parent
N20_SMALL = ROOT / "tests" / "data" / "stage4b" / "n20-small.yaml"
MOSFET_OFF = ROOT / "examples" / "models" / "mos-L0p50-off.yaml"
II = "impact_ionization.vanoverstraeten"
BASE = ["poisson", "continuity", "srh", "mobility.constant"]
PARAMETERS = {"ii_an": 7.03e5, "ii_bn": 1.231e6, "ii_ap_lo": 1.582e6, "ii_bp_lo": 2.036e6, "ii_ap_hi": 6.71e5, "ii_bp_hi": 1.693e6, "ii_E0": 4.0e5}


# (a) 이온화 계수·구동력·섭동 어림 ----------------------------------------------------------------


@pytest.mark.parametrize(
    ("field", "alpha_n", "alpha_p"),
    [  # 논문 식 값(노트 3절): 정공은 4e5에서 고전계 계수
        (2e5, 1492.3572126782815, 59.9913525284744),
        (4e5, 32390.231868772287, 9740.272911973285),
        (6e5, 90349.9284523838, 39928.98376368137),
    ],
)
def test_이온화_계수는_논문_식_값이다(field, alpha_n, alpha_p):
    n, p = ionization_coefficients(field, PARAMETERS)
    assert n == pytest.approx(7.03e5 * math.exp(-1.231e6 / field), rel=1e-12) == pytest.approx(alpha_n, rel=1e-12)
    expected_p = (1.582e6 * math.exp(-2.036e6 / field)) if field < 4e5 else 6.71e5 * math.exp(-1.693e6 / field)
    assert p == pytest.approx(expected_p, rel=1e-12) == pytest.approx(alpha_p, rel=1e-12)


def test_파라미터_표가_논문_값을_해석한다():
    assert ii_parameters(validate_structure(_data(), "n20-small.yaml")) == PARAMETERS


def test_구동력은_전류_방향_전계의_매끄러운_사영이다():
    """노트 식 3a–3c(j0 = 1e-3 A/cm², w = 100 V/cm)를 40자리 Decimal로 따로 계산한 값. |J| ≫ j0·|E| ≫ w이면 이전 식 |E|·[E J > 0] + 1과 같다."""
    assert (DRIVE_J0, DRIVE_W) == (1e-3, 100.0)
    field = drive_field(np.array([2e5, 2e5, -5e5, 2e5, 0.0]), np.array([1.0, -1.0, -2.0, 0.0, 1.0]))
    expected = [200000.91250008048, 1.0125000054687474, 500000.9425000123, 51.0, 51.0]
    assert field.tolist() == pytest.approx(expected, rel=1e-12)
    hard = [200001.0, 1.0, 500001.0]  # 이전 식 3
    assert field[:3].tolist() == pytest.approx(hard, abs=0.1)


def test_j0보다_작은_전류나_역방향_전계의_이온화는_0이다():
    """노트 식 3 끝 항목: |J| ≪ j0이면 F ≈ w/2 + 1이고 α는 정확히 0이다(1D 다이오드 −2 V의 |J| ≈ 1e-7 A/cm², E ≈ 2.13e5 V/cm)."""
    field = drive_field(np.array([2.13e5, 2e5, 0.0]), np.array([1e-7, -1.0, 1.0]))
    assert field[0] == pytest.approx(62.77164407979579, rel=1e-12)
    alpha_n, alpha_p = ionization_coefficients(field, PARAMETERS)
    assert alpha_n.tolist() == alpha_p.tolist() == [0.0, 0.0, 0.0]


def test_섭동_어림은_노트_손_계산_표와_같다():
    e_field = np.array([2.0e5, 2.0e5, -5.0e5])
    j_n = np.array([1.0, -1.0, -2.0])
    j_p = np.array([0.5, -0.5, -0.2])
    volume = 0.25 * np.array([4e-9, 4e-9, 8e-9])
    assert body_current_from_edges(e_field, j_n, j_p, volume, PARAMETERS) == pytest.approx(5.0073987e-4, rel=1e-6)
    assert body_current_from_edges(e_field[:1], j_n[:1], j_p[:1], volume[:1], PARAMETERS) == pytest.approx(3.0447915e-6, rel=1e-6)
    assert body_current_from_edges(e_field[1:2], j_n[1:2], j_p[1:2], volume[1:2], PARAMETERS) == 0.0  # E J < 0: F ≈ 1 V/cm, α = 0


def test_Hu_진단값은_노트_식_7의_값이다():
    """기대값을 노트 식 7과 노트의 입력(t_ox 10 nm, x_j 0.1 µm, ε_si 11.1, ε_ox 3.9, V_dsat = V_gt)에서 따로 계산한다.

    계획의 3.98e-4는 계획 단계 손 계산의 반올림 값이라 쓰지 않는다(노트 식 7).
    """
    v_th = 0.91356  # VTH_L0P50_LIN
    length = math.sqrt(11.1 * 10e-7 * 0.1e-4 / 3.9)  # cm, 식 7의 l = 53.349 nm
    v_over = v_th  # V_g = V_d: V_d - V_dsat = V_th
    expected = (PARAMETERS["ii_an"] / PARAMETERS["ii_bn"]) * v_over * math.exp(-PARAMETERS["ii_bn"] * length / v_over)
    assert hu_body_current_ratio(load_structure(MOSFET_OFF), v_th) == pytest.approx(expected, rel=1e-3)


# (b) 손 도함수(식 3d·4) 대 edge 모델 값의 중앙 차분 ------------------------------------------------------

FD_POTENTIAL_STEP = 1e-9  # V. α = a exp(−b/F)가 가파른 edge(F ≈ 1e4 V/cm)에서도 절단 오차가 1e-8 아래인 폭
FD_DENSITY_STEP = 1e-8  # Electrons·Holes의 상대 폭
FD_LIMIT = 1e-5  # 상대 차 한도(시제품 최대 4.5e-6, double로 읽은 값의 차분 반올림)
FD_ROUNDOFF = 1e-12  # 차분 반올림 허용: 이 값 × |모델 값| / 폭(double 엡실론의 약 1e4배)
FD_MODELS = ("II_F_n", "II_F_p", "II_G")
FD_NONZERO = {  # 상태가 보장해야 하는 0이 아닌 도함수(나머지 II_F_n:Holes, II_F_p:Electrons는 0)
    "Potential": FD_MODELS, "Electrons": ("II_F_n", "II_G"), "Holes": ("II_F_p", "II_G"),
}


def _edge(ds, device: str, region: str, name: str) -> np.ndarray:
    return np.asarray(ds.get_edge_model_values(device=device, region=region, name=name))


def derivative_mismatch(ds) -> tuple[dict[str, dict[str, float]], dict[str, float]]:
    """n20-small(II 켬)을 조립하고 만든 상태에서 `II_F_c`·`II_G`의 손 도함수 `<모델>:<변수>@<끝>`을 중앙 차분과 비교한다.

    상태는 풀지 않고 넣는다(도함수의 맞음은 해와 무관하다): ψ = (E0 L/π) sin(πx/L)로 E가 −E0 … +E0, n = 10^(2 + 16x/L), p = 10^(18 − 16x/L)로
|J|가 j0 아래에서 위까지, 확산이 이기는 곳에서 x_c < −w가 된다. 1D라 edge의 두 끝은 홀수·짝수 번호 노드 하나씩이므로 같은 홀짝
노드를 한꺼번에 움직여 모든 edge의 한 끝 도함수를 얻는다. 돌려주는 값: (도함수마다 {"ratio": max |손 − 차분|/허용(≤ 1이면 통과),
"max_rel": 반올림 허용이 크기의 1 % 아래인 edge의 최대 상대 차, "edges": 그 edge 수}, 상태가 덮은 범위).
    """
    structure = validate_structure(_data(), "n20-small.yaml")
    spec = structure_spec(structure)
    set_precision(ds, True)  # 제품 실행과 같은 extended
    info = build_device(ds, structure, spec)
    device, region = info.device, structure.regions[0].name
    assemble.potential_only(ds, spec)
    assemble.drift_diffusion(ds, spec)
    contacts.set_bias(ds, device, "anode", 1.0)  # II_on = 1(식 4)
    x = np.asarray(ds.get_node_model_values(device=device, region=region, name="x"))
    length, e0 = x.max(), 3e5
    state = {
        "Potential": e0 * length / np.pi * np.sin(np.pi * x / length),
        "Electrons": 10.0 ** (2 + 16 * x / length),
        "Holes": 10.0 ** (18 - 16 * x / length),
    }
    for name, values in state.items():
        ds.set_node_values(device=device, region=region, name=name, values=values.tolist())
    ds.edge_from_node_model(device=device, region=region, node_model="node_index")
    n0 = _edge(ds, device, region, "node_index@n0").astype(int)
    value = {m: _edge(ds, device, region, m) for m in FD_MODELS}
    j_n = np.abs(_edge(ds, device, region, "ElectronCurrent"))
    x_n = _edge(ds, device, region, "II_x_n")
    coverage = {"J_n_min": j_n.min(), "J_n_max": j_n.max(), "x_n_min": x_n.min(), "x_n_max": x_n.max(),
                "G_positive_edges": float(np.count_nonzero(value["II_G"] > 0))}

    mismatch = {}
    for variable, base in state.items():
        step = np.full(base.size, FD_POTENTIAL_STEP) if variable == "Potential" else FD_DENSITY_STEP * np.abs(base)
        fd = {(m, end): np.zeros(n0.size) for m in FD_MODELS for end in ("n0", "n1")}
        for parity in (0, 1):
            moved = (np.arange(base.size) % 2) == parity
            sides = []
            for sign in (1.0, -1.0):
                ds.set_node_values(device=device, region=region, name=variable, values=(base + sign * step * moved).tolist())
                sides.append({m: _edge(ds, device, region, m) for m in FD_MODELS})
            ds.set_node_values(device=device, region=region, name=variable, values=base.tolist())
            at_n0 = (n0 % 2) == parity
            node = np.where(at_n0, n0, n0 + 1)
            for m in FD_MODELS:
                derivative = (sides[0][m] - sides[1][m]) / (2.0 * step[node])
                fd[(m, "n0")][at_n0] = derivative[at_n0]
                fd[(m, "n1")][~at_n0] = derivative[~at_n0]
        for (m, end), numeric in fd.items():
            hand = _edge(ds, device, region, f"{m}:{variable}@{end}")
            node = n0 if end == "n0" else n0 + 1
            size = np.maximum(np.abs(hand), np.abs(numeric))
            roundoff = FD_ROUNDOFF * np.abs(value[m]) / step[node]
            error = np.abs(hand - numeric)
            resolved = size > 100 * roundoff
            key = f"{m}:{variable}@{end}"
            mismatch[key] = {
                "ratio": float(np.max(np.divide(error, FD_LIMIT * size + roundoff, out=np.zeros_like(error), where=error > 0))),
                "max_rel": float(np.max(error[resolved] / size[resolved])) if resolved.any() else 0.0,
                "edges": int(np.count_nonzero(resolved)),
            }
            if m in FD_NONZERO[variable]:
                assert mismatch[key]["edges"] > 20, (key, mismatch[key])
    return mismatch, coverage


def test_구동력과_생성항의_손_도함수가_유한_차분과_같다(ds):
    mismatch, coverage = derivative_mismatch(ds)
    assert coverage["J_n_min"] < 1e-3 * DRIVE_J0 and coverage["J_n_max"] > 1e3 * DRIVE_J0, coverage  # |J|가 j0를 가로지른다
    assert coverage["x_n_min"] < -10 * DRIVE_W and coverage["x_n_max"] > 10 * DRIVE_W, coverage  # x가 ±w를 넘는다
    assert coverage["G_positive_edges"] > 100, coverage
    assert len(mismatch) == 3 * 3 * 2
    worst = {key: value for key, value in mismatch.items() if value["ratio"] > 1.0}
    assert not worst, worst


# (c) 1D 조립 스모크 ----------------------------------------------------------------------------------


def _data(models: list[str] | None = None, donor: float | None = None, sweep: dict | None = None) -> dict:
    data = yaml.safe_load(N20_SMALL.read_text(encoding="utf-8"))
    data["physics"]["models"] = models or [*BASE, II]
    if donor is not None:
        data["doping"][1]["conc"] = donor
    if sweep is not None:
        data["solve"] = [{"name": sweep["name"], "sweep": {"contact": "anode", "from": "0 V", "to": sweep["to"], "step": sweep["step"]}}]
    return data


def _run(tmp_path_factory, name: str, **kwargs) -> Path:
    structure = validate_structure(_data(**kwargs), "n20-small.yaml")
    return run_structure(structure, tmp_path_factory.mktemp(name) / "run", source_text="", threads=1)


@pytest.fixture(scope="module")
def forward(tmp_path_factory):
    sweep = {"name": "forward", "to": "0.6 V", "step": "0.1 V"}
    return (_run(tmp_path_factory, "ii-fwd-off", models=BASE, donor=1e17, sweep=sweep),
            _run(tmp_path_factory, "ii-fwd-on", donor=1e17, sweep=sweep))


def _reverse(tmp_path_factory, name: str, models: list[str]) -> Path:
    """donor 1e17 다이오드 −2 V, SRH 수명 1e-11 s: 생성 전류 |J| ≈ 1e-3 A/cm² = j0라 매끄러운 구동력(식 3a–3c)이 걸린다.

    기본 수명 1e-7 s의 |J| ≈ 1e-7 A/cm²는 j0 아래라 생성이 지워지고(노트 식 3), 더 짧은 수명(1e-12 s 이하)은 생성된 쌍의 재결합으로
    1차 어림에서 멀어진다(시제품 비 0.94, 0.67).
    """
    data = _data(models, donor=1e17, sweep={"name": "reverse", "to": "-2 V", "step": "0.5 V"})
    data["physics"]["params"]["Si"] = {"taun": "1e-11 s", "taup": "1e-11 s"}
    structure = validate_structure(data, "n20-small.yaml")
    return run_structure(structure, tmp_path_factory.mktemp(name) / "run", source_text="", threads=1)


@pytest.fixture(scope="module")
def reverse(tmp_path_factory):
    return _reverse(tmp_path_factory, "ii-rev-off", BASE), _reverse(tmp_path_factory, "ii-rev-on", [*BASE, II])


def test_다이오드_켬_0에서_0p6V_전류가_끈_것과_1퍼센트_안이다(forward):
    off, on = (load_run(path).sweeps["forward"] for path in forward)
    assert off.status == on.status == "ok" and len(off.columns["point"]) == 7
    k = off.columns["V_anode"] > 0
    error = np.abs(on.columns["I_anode"][k] - off.columns["I_anode"][k]) / np.abs(off.columns["I_anode"][k])
    assert error.max() <= 0.01, error.max()


def test_다이오드_켬_열평형_전류가_0이다(forward):
    run = load_run(forward[1])
    assert run.meta["status"] == "ok"
    card = card_s1_5(run)  # S1-5 꼴: 열평형 전류 ≤ 1e-3 I_min
    assert card.passed is True and card.value <= CARDS["S1-5"][1], card.value


def test_역방향에서_켬은_전류_크기를_늘리고_증가량이_섭동_어림과_같다(reverse):
    off_run, on_run = (load_run(path) for path in reverse)
    off, on = off_run.sweeps["reverse"], on_run.sweeps["reverse"]
    assert off.status == on.status == "ok"
    assert abs(on.columns["I_anode"][-1]) > abs(off.columns["I_anode"][-1])  # 이온화는 전류 크기를 늘린다
    region = off_run.mesh.regions["si"]
    edge = off_run.fields("reverse", int(off.columns["point"][-1])).edge["si"]
    assert 0.3 * DRIVE_J0 < np.abs(edge["ElectronCurrent"]).max() < 3 * DRIVE_J0  # 매끄러운 구동력이 걸리는 전류
    estimate = body_current_from_edges(  # 1D EdgeNodeVolume = 0.5·EdgeCouple·EdgeLength
        edge["ElectricField"], edge["ElectronCurrent"], edge["HoleCurrent"], 0.5 * region.edge_couple * region.edge_length, ii_parameters(
            validate_structure(_data(), "n20-small.yaml")))
    delta = abs(on.columns["I_anode"][-1]) - abs(off.columns["I_anode"][-1])
    assert delta / estimate == pytest.approx(1.0, abs=0.1), (delta, estimate)


@pytest.mark.parametrize("extra", [["bandgap_narrowing.slotboom"], ["statistics.fermi_dirac"]], ids=["II+BGN", "II+FD"])
def test_BGN_FD와_함께_켠_열평형이_수렴하고_열평형_전류가_0이다(tmp_path_factory, extra):
    path = _run(tmp_path_factory, "ii-combo", models=[*BASE, *extra, II], sweep={"name": "forward", "to": "0.1 V", "step": "0.1 V"})
    run = load_run(path)
    assert run.meta["status"] == "ok" and run.sweeps["forward"].status == "ok"
    card = card_s1_5(run)
    assert card.passed is True and card.value <= CARDS["S1-5"][1], card.value
