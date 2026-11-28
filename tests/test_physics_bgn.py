"""Slotboom-Klaassen 밴드갭 축소 시험: S4-5 어림 함수(노트 손 계산 표)와 1D n+ 1e20 작은 다이오드 조립 스모크.

기준 입력은 tests/data/stage4b/n20-small.yaml(노드 257개, 0.5 V까지)이다. 켬/끔 비교와 srh 끔 보존은 같은 소자를 풀어 본다.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.physics.bandgap_narrowing import delta_eg, estimate_forward_increase
from opentcad.results import load_run
from opentcad.run import run_structure
from opentcad.structure import validate_structure
from opentcad.verify.cards import CARDS, card_s1_5

N20_SMALL = Path(__file__).resolve().parent / "data" / "stage4b" / "n20-small.yaml"
BGN = "bandgap_narrowing.slotboom"
OFF_MODELS = ["poisson", "continuity", "srh", "mobility.constant"]
NO_SRH_MODELS = ["poisson", "continuity", "mobility.constant", BGN]


def _structure(models: list[str] | None = None, step: str | None = None):
    data = yaml.safe_load(N20_SMALL.read_text(encoding="utf-8"))
    if models is not None:
        data["physics"]["models"] = models
    if step is not None:
        data["solve"][0]["sweep"]["step"] = step
    return validate_structure(data, "n20-small.yaml")


def _run(tmp_path_factory, name: str, structure) -> Path:
    return run_structure(structure, tmp_path_factory.mktemp(name) / "run", source_text="", threads=1)


@pytest.fixture(scope="module")
def on_dir(tmp_path_factory):
    return _run(tmp_path_factory, "bgn-on", _structure())


@pytest.fixture(scope="module")
def off_dir(tmp_path_factory):
    return _run(tmp_path_factory, "bgn-off", _structure(OFF_MODELS))


def _current(path: Path, bias: float) -> float:
    forward = load_run(path).sweeps["forward"]
    k = int(np.argmin(np.abs(forward.columns["V_anode"] - bias)))
    assert forward.columns["V_anode"][k] == pytest.approx(bias)
    return float(forward.columns["I_anode"][k])


# (a) 어림 함수 ---------------------------------------------------------------


def test_delta_Eg는_노트_표의_값이다():
    assert delta_eg(1e17, 6.92e-3, 1.3e17, 0.5) == pytest.approx(3.40358e-3, rel=1e-5)
    assert delta_eg(1e20, 6.92e-3, 1.3e17, 0.5) == pytest.approx(9.22318e-2, rel=1e-5)


def test_S4_5_bgn_어림은_노트_손_계산_표와_같다():
    assert estimate_forward_increase(_structure(), 0.5) == pytest.approx(0.154862, rel=1e-6)  # 노트 식 4 표
    assert estimate_forward_increase(_structure(OFF_MODELS), 0.5) == pytest.approx(0.154862, rel=1e-6)  # 끈 구조도 같은 값


# (b) 켬 열평형 ---------------------------------------------------------------


def test_BGN_켬_열평형_수렴과_열평형_전류(on_dir):
    run = load_run(on_dir)
    assert run.meta["status"] == "ok" and run.sweeps["forward"].status == "ok"
    assert len(run.mesh.regions["si"].coords) <= 300
    card = card_s1_5(run)  # S1-5 꼴: 열평형 전류 ≤ 1e-3 I_min
    assert card.passed is True and card.value <= CARDS["S1-5"][1], card.value


# (c) 켬/끔 0.5 V 전류비 --------------------------------------------------------


def test_S4_5_bgn_작은_메쉬_스모크_0p5V_비가_어림의_0p3에서_3배(on_dir, off_dir):
    estimate = estimate_forward_increase(_structure(), 0.5)
    increase = _current(on_dir, 0.5) / _current(off_dir, 0.5) - 1.0
    assert 0.3 * estimate <= increase <= 3.0 * estimate, (increase, estimate)


# (d) srh 끔 보존 -------------------------------------------------------------


def test_BGN_srh_끔은_모든_점에서_USRH가_0이다(tmp_path_factory, on_dir):
    path = _run(tmp_path_factory, "bgn-no-srh", _structure(NO_SRH_MODELS, step="0.25 V"))
    run = load_run(path)
    assert run.sweeps["forward"].status == "ok"
    points = run.sweeps["forward"].columns["point"]
    assert len(points) == 3 and run.sweeps["forward"].columns["V_anode"][-1] == pytest.approx(0.5)
    for k in points:  # 열평형만으로는 srh를 켠 실행과 구별되지 않는다: 0.5 V 점까지 모두 본다
        assert np.all(run.fields("forward", int(k)).node["si"]["USRH"] == 0.0), k
    on = load_run(on_dir)  # 대조: srh를 켠 같은 소자는 0.5 V에서 USRH가 0이 아니다
    assert np.max(np.abs(on.fields("forward", int(on.sweeps["forward"].columns["point"][-1])).node["si"]["USRH"])) > 0.0
