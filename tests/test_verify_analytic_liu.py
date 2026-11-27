"""Liu 참고값 함수(E-11): 기준 소자 값, V_d 의존, run.json 입력 변환."""

import math

import pytest

from opentcad.verify.analytic import liu_inputs, liu_reference

RUN_META = {
    "device": {
        "t_ox": 1e-06,
        "n_a": 1e17,
        "n_d": 1e20,
        "gate_region": "ox",
        "semiconductor_region": "si",
    },
    "temperature": 300.0,
    "mesh": {"regions": [{"name": "si", "material": "Si"}, {"name": "ox", "material": "SiO2"}]},
    "parameters": {
        "Si": {"eps_r": {"value": 11.1}, "n_i": {"value": 1e10}},
        "SiO2": {"eps_r": {"value": 3.9}},
    },
}
LENGTHS_UM = [2.0, 1.0, 0.5, 0.35, 0.25]


def _ref(length_um, v_d, meta=RUN_META):
    return liu_reference(length_um * 1e-4, v_d, **liu_inputs(meta))


def test_reference_device_constants():
    r = _ref(1.0, 0.05)
    assert r["l"] == pytest.approx(53.676e-7, abs=0.001e-7)
    assert r["v_bi"] == pytest.approx(1.01333, abs=1e-5)
    assert r["two_phi_f"] == pytest.approx(0.834505, abs=1e-6)


def test_dvth_and_dibl_table():
    dvth = [0.0, -0.037, -3.942, -16.845, -47.447]
    dibl = [0.0, 0.090, 9.670, 41.322, 116.393]
    for length, dv, di in zip(LENGTHS_UM, dvth, dibl, strict=True):
        r = _ref(length, 0.05)
        assert r["dvth"] * 1e3 == pytest.approx(dv, abs=0.002 if dv else 0.001)
        assert r["dibl"] == pytest.approx(di, abs=0.002 if di else 0.001)


def test_vd_dependence():
    low, high = _ref(0.35, 0.05), _ref(0.35, 1.5)
    s = low["dibl"] / 1000.0
    expected = -(2.0 * (low["v_bi"] - low["two_phi_f"]) + 1.5) * s
    assert high["dvth"] == pytest.approx(expected, rel=1e-12)
    assert high["dibl"] == low["dibl"]


@pytest.mark.parametrize("n_a", [0, 0.0, -1e17])
def test_non_positive_doping_returns_error(n_a):
    meta = {**RUN_META, "device": {**RUN_META["device"], "n_a": n_a}}
    out = liu_inputs(meta)
    assert set(out) == {"error"}


def test_missing_input_returns_error():
    assert "error" in liu_inputs({"device": {}})
    assert not math.isnan(_ref(1.0, 0.05)["dibl"])
