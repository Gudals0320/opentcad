"""충돌 이온화 시험: 이온화 계수 출처 값, 섭동 어림(합성 edge 필드 손 계산 표), Hu 진단, 1D 다이오드 조립 스모크.

기준 입력은 tests/data/stage4b/n20-small.yaml(노드 257개)이다. 끈·켠 짝은 같은 소자를 풀어 비교하고, 합성 필드·Hu 시험은 devsim을 쓰지 않는다.
손 계산 값은 src/opentcad/physics/impact_ionization.md 식 2·5·7의 표다.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.physics.impact_ionization import (
    body_current_from_edges,
    drive_field,
    hu_body_current_ratio,
    ii_parameters,
    ionization_coefficients,
)
from opentcad.results import load_run
from opentcad.run import run_structure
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


def test_구동력은_전류_방향_전계만_센다():
    field = drive_field(np.array([2e5, 2e5, -5e5, 2e5, 0.0]), np.array([1.0, -1.0, -2.0, 0.0, 1.0]))
    assert field.tolist() == [200001.0, 1.0, 500001.0, 1.0, 1.0]


def test_섭동_어림은_노트_손_계산_표와_같다():
    e_field = np.array([2.0e5, 2.0e5, -5.0e5])
    j_n = np.array([1.0, -1.0, -2.0])
    j_p = np.array([0.5, -0.5, -0.2])
    volume = 0.25 * np.array([4e-9, 4e-9, 8e-9])
    assert body_current_from_edges(e_field, j_n, j_p, volume, PARAMETERS) == pytest.approx(5.0074078e-4, rel=1e-6)
    assert body_current_from_edges(e_field[:1], j_n[:1], j_p[:1], volume[:1], PARAMETERS) == pytest.approx(3.0448007e-6, rel=1e-6)
    assert body_current_from_edges(e_field[1:2], j_n[1:2], j_p[1:2], volume[1:2], PARAMETERS) == 0.0  # E J < 0: 구동 0


def test_Hu_진단값은_노트_식_7의_값이다():
    """기대값을 노트 식 7과 노트의 입력(t_ox 10 nm, x_j 0.1 µm, ε_si 11.1, ε_ox 3.9, V_dsat = V_gt)에서 따로 계산한다.

    계획의 3.98e-4는 계획 단계 손 계산의 반올림 값이라 쓰지 않는다(노트 식 7).
    """
    v_th = 0.91356  # VTH_L0P50_LIN
    length = math.sqrt(11.1 * 10e-7 * 0.1e-4 / 3.9)  # cm, 식 7의 l = 53.349 nm
    v_over = v_th  # V_g = V_d: V_d - V_dsat = V_th
    expected = (PARAMETERS["ii_an"] / PARAMETERS["ii_bn"]) * v_over * math.exp(-PARAMETERS["ii_bn"] * length / v_over)
    assert hu_body_current_ratio(load_structure(MOSFET_OFF), v_th) == pytest.approx(expected, rel=1e-3)


# (b) 1D 다이오드 조립 스모크 -----------------------------------------------------------------------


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


@pytest.fixture(scope="module")
def reverse(tmp_path_factory):
    sweep = {"name": "reverse", "to": "-2 V", "step": "0.5 V"}
    return (_run(tmp_path_factory, "ii-rev-off", models=BASE, donor=1e17, sweep=sweep),
            _run(tmp_path_factory, "ii-rev-on", donor=1e17, sweep=sweep))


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
