"""전자 density gradient 시험: 계수·어림 함수(노트 손 계산 값), 1D 다이오드 조립 스모크, 열평형 연속 단계 기록, MOSCAP 재현 스모크.

다이오드 입력은 tests/data/stage4b/n20-small.yaml(노드 257개)의 donor를 1e17로 바꾼 1단계 다이오드꼴이다. 손 계산 값은
src/opentcad/physics/density_gradient.md 식 5·7·9다. MOSCAP 스모크(tox 3 nm, N_A 1e17, 5점)는 tests/stage4b/test_dg_moscap.py의 드라이버를 쓴다.
"""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.physics.density_gradient import (
    CONTINUATION,
    SUBBANDS,
    coefficients,
    estimate_diode_low_bias,
    estimate_subband_shift,
    estimate_vth_shift,
)
from opentcad.physics.params import CONSTANTS
from opentcad.results import load_run
from opentcad.run import run_structure
from opentcad.structure import load_structure, validate_structure
from opentcad.verify.cards import CARDS, card_s1_5

ROOT = Path(__file__).resolve().parent.parent
N20_SMALL = ROOT / "tests" / "data" / "stage4b" / "n20-small.yaml"
MOSFET_OFF = ROOT / "examples" / "models" / "mos-L2p00-off.yaml"
DIODE_OFF = ROOT / "examples" / "models" / "diode-off.yaml"
DG = "density_gradient.electron"
II = "impact_ionization.vanoverstraeten"
BASE = ["poisson", "continuity", "srh", "mobility.constant"]
DEFAULTS = {"dg_gamma_n": 3.6, "dg_gamma_nox": 1.0, "dg_m_n": 1.0903, "dg_m_nox": 0.14, "dg_m_tunnel": 0.4, "dg_barrier_n": 3.15}


def _with_dg(path: Path):
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    data["physics"]["models"] = [*data["physics"]["models"], DG]
    return validate_structure(data, path.name)


# (a) 계수·어림 함수 -------------------------------------------------------------------------------------


def test_계수는_노트_식_5의_값이다():
    b_n, b_nox, x_np = coefficients(DEFAULTS)
    assert b_n == pytest.approx(4.1990252525e-16, rel=1e-9)
    assert b_nox == pytest.approx(9.0837246683e-16, rel=1e-9)
    assert x_np == pytest.approx(1.7400885675e-8, rel=1e-9)


def test_문턱_전압_이동_어림은_노트_식_7의_손_계산_값이다():
    assert estimate_vth_shift(_with_dg(MOSFET_OFF)) == pytest.approx(44.487e-3, rel=1e-4)  # Δψ_s 34.724 mV × 1.28116
    assert estimate_vth_shift(load_structure(MOSFET_OFF)) == pytest.approx(44.487e-3, rel=1e-4)  # Γ는 쓰지 않는다


def test_다이오드_낮은_바이어스_어림은_노트_식_9의_손_계산_값이다():
    assert estimate_diode_low_bias(_with_dg(DIODE_OFF)) == pytest.approx(0.04112, rel=1e-3)  # Λ_m = −2.129 mV


def test_다이오드_어림은_Gamma_n에_비례한다():
    data = yaml.safe_load(DIODE_OFF.read_text(encoding="utf-8"))
    data["physics"]["models"].append(DG)
    data["physics"]["params"]["Si"]["dg_gamma_n"] = 1.8
    assert estimate_diode_low_bias(validate_structure(data, "d.yaml")) == pytest.approx(0.04112 / 2, rel=1e-3)


def test_나노시트_부띠_어림은_노트_식_10을_상수와_입력에서_다시_계산한_값이다():
    hbar, m_0, q = CONSTANTS["hbar"].value, CONSTANTS["m_0"].value, CONSTANTS["q"].value
    m_l, m_t = 0.916, 0.19  # (100) Si Δ2: 종·횡 질량(식 10)
    assert (SUBBANDS[0][0], SUBBANDS[0][2]) == (m_l, m_t)
    thickness, width = 5e-7, 20e-7  # T 5 nm, W 20 nm(cm)
    term_t = hbar**2 * math.pi**2 / (2 * m_l * m_0 * (thickness * 1e-2) ** 2) / q
    term_w = hbar**2 * math.pi**2 / (2 * m_t * m_0 * (width * 1e-2) ** 2) / q
    assert estimate_subband_shift(thickness, width) == pytest.approx(term_t + term_w, rel=1e-12)
    assert estimate_subband_shift(thickness, math.inf) == pytest.approx(term_t, rel=1e-12)  # 두께 항만
    assert round(term_t * 1e3, 1) == 16.4 and round(term_w * 1e3, 1) == 5.0  # 노트 손 계산 16.4 + 5.0 meV
    assert round(estimate_subband_shift(thickness, width) * 1e3) == 21  # ≈ 21 meV
    assert estimate_subband_shift(thickness / 2, math.inf) == pytest.approx(4 * term_t, rel=1e-12)  # 1/T²


# (b) 1D 다이오드 조립 스모크 ------------------------------------------------------------------------------


def _data(models: list[str], sweep_to: str = "0.6 V", step: str = "0.1 V") -> dict:
    data = yaml.safe_load(N20_SMALL.read_text(encoding="utf-8"))
    data["physics"]["models"] = models
    data["doping"][1]["conc"] = 1e17
    data["solve"] = [{"name": "forward", "sweep": {"contact": "anode", "from": "0 V", "to": sweep_to, "step": step}}]
    return data


def _run(tmp_path_factory, name: str, data: dict) -> Path:
    structure = validate_structure(data, "n20-small.yaml")
    return run_structure(structure, tmp_path_factory.mktemp(name) / "run", source_text="", threads=1)


@pytest.fixture(scope="module")
def forward(tmp_path_factory):
    return _run(tmp_path_factory, "dg-fwd-off", _data(BASE)), _run(tmp_path_factory, "dg-fwd-on", _data([*BASE, DG]))


def _equilibrium_attempts(path: Path) -> list[tuple[str, float, bool]]:
    log = load_run(path).solver_log()
    return [(str(log["contact"][i]), float(log["bias"][i]), bool(log["converged"][i]))
            for i in range(len(log["sweep"])) if log["sweep"][i] == "equilibrium" and log["region"][i] == ""]


def test_다이오드_켬_순방향_0p3에서_0p6V_전류가_끈_것과_1퍼센트_안이다(forward):
    off, on = (load_run(path).sweeps["forward"] for path in forward)
    assert off.status == on.status == "ok" and len(off.columns["point"]) == 7
    k = (off.columns["V_anode"] >= 0.3 - 1e-9) & (off.columns["V_anode"] <= 0.6 + 1e-9)
    error = np.abs(on.columns["I_anode"][k] - off.columns["I_anode"][k]) / np.abs(off.columns["I_anode"][k])
    assert k.sum() == 4 and error.max() <= 0.01, error
    low = (on.columns["I_anode"][1] - off.columns["I_anode"][1]) / off.columns["I_anode"][1]  # 0.1 V: 식 9 어림(4.1%)과 같은 자릿수
    assert 0.01 < low < 0.1, low


def test_다이오드_켬_열평형_전류가_0이고_계면이_없어_Lambda가_공핍층에서_음수다(forward):
    run = load_run(forward[1])
    card = card_s1_5(run)  # DG 평형 SRH(식 8)
    assert run.meta["status"] == "ok" and card.passed is True and card.value <= CARDS["S1-5"][1], card.value
    le = run.fields("forward", 0).node["si"]["Le"]
    assert le.min() == pytest.approx(-2.1e-3, rel=0.1) and le.max() < 1e-4  # 식 9: Λ_m ≈ −2.13 mV
    assert "Le" not in load_run(forward[0]).fields("forward", 0).node["si"]  # 끈 실행의 필드 키는 그대로


def test_연속_단계가_solver_log에_순서대로_남고_끈_실행은_열평형_두_시도다(forward):
    on = _equilibrium_attempts(forward[1])
    assert on[0] == ("", 0.0, True) and on[-1] == ("", 0.0, True)
    assert on[1:-1] == [("density_gradient", factor, True) for factor in CONTINUATION]
    assert _equilibrium_attempts(forward[0]) == [("", 0.0, True), ("", 0.0, True)]


def test_srh_끔은_DG에서도_모든_점에서_USRH가_0이다(tmp_path_factory):
    path = _run(tmp_path_factory, "dg-nosrh", _data(["poisson", "continuity", "mobility.constant", DG], "0.2 V"))
    run = load_run(path)
    assert run.meta["status"] == "ok"
    for k in run.sweeps["forward"].columns["point"]:
        assert np.all(run.fields("forward", int(k)).node["si"]["USRH"] == 0.0), k


def test_II와_함께_켠_열평형이_수렴하고_열평형_전류가_0이다(tmp_path_factory):
    run = load_run(_run(tmp_path_factory, "dg-ii", _data([*BASE, II, DG], "0.1 V")))
    assert run.meta["status"] == "ok" and run.sweeps["forward"].status == "ok"
    card = card_s1_5(run)
    assert card.passed is True and card.value <= CARDS["S1-5"][1], card.value


# (c) MOSCAP 재현 스모크 ---------------------------------------------------------------------------------


def test_MOSCAP_스모크_tox_3nm_1e17_5점이_원본과_같다(tmp_path):
    spec = importlib.util.spec_from_file_location("dg_moscap", ROOT / "tests" / "stage4b" / "test_dg_moscap.py")
    moscap = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(moscap)
    from _devsim_src import dg_src

    src = dg_src()
    assert src is not None, "devsim_density_gradient 58bc1bb 소스를 찾지 못했다(네트워크 또는 캐시 확인)"
    worst = moscap.compare(moscap.run_pair(tmp_path, src, 3.0, (-1e17,), -0.6))
    assert worst["points"] == 5, worst
    assert worst["psi"] <= moscap.TOL and worst["le"] <= moscap.TOL and worst["n_rel"] <= moscap.TOL, worst
