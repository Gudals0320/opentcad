"""파라미터 추출 순수 함수 시험(합성 곡선, devsim 없음).

정의는 docs/testing.md §0.8, 결정은 계획 D-11·D-15·D-16이다.
"""

from __future__ import annotations

import json
import shutil

import numpy as np
import pytest

from opentcad.results import load_run
from opentcad.run.sweep import grid
from opentcad.results.extraction import (
    ExtractionError,
    critical_current,
    dibl,
    extract_run,
    fixed_bias_rows,
    gm_mobility,
    leakage_current,
    linear_gate_sweep,
    load_extraction,
    mobility_point,
    nearest_index,
    noise_floor,
    nonpositive_count,
    on_off,
    subthreshold_swing,
    threshold_voltage,
    vth_max_gm,
    write_extraction,
)

S_MV = 80.0  # 합성 곡선의 SS [mV/dec]
LENGTH = 2.0e-4  # cm
I_CRIT = critical_current(LENGTH)
VTH = 0.6013  # 해석 교차점. 5 mV 격자의 어느 점과도 겹치지 않게 잡는다.


def exp_curve(vg: np.ndarray, vth: float = VTH, s_mv: float = S_MV) -> np.ndarray:
    """I = I_crit · 10^{(V − V_th)/S}."""
    return I_CRIT * 10.0 ** ((vg - vth) / (s_mv * 1e-3))


@pytest.fixture
def vg() -> np.ndarray:
    return np.linspace(0.0, 1.0, 201)  # 5 mV 간격


def test_critical_current():
    assert critical_current(2.0e-4) == pytest.approx(5.0e-4, rel=1e-15)
    assert critical_current(2.0e-4, 0.5e-4) == pytest.approx(1.0e-7 * 0.5e-4 / 2.0e-4, rel=1e-15)


def test_threshold_voltage_exact_crossing(vg):
    vth, pair = threshold_voltage(vg, exp_curve(vg), I_CRIT)
    assert vth == pytest.approx(VTH, abs=1e-12)
    assert pair == (120, 121)  # vg[121] = 0.605가 처음 I_crit 이상


def test_threshold_voltage_skips_nonpositive_before_crossing(vg):
    i = exp_curve(vg)
    i[:3] = [-2e-14, -1e-14, 0.0]
    vth, pair = threshold_voltage(vg, i, I_CRIT)
    assert vth == pytest.approx(VTH, abs=1e-12)
    assert pair == (120, 121)


def test_threshold_voltage_adjacent_floats_do_not_give_nan():
    # np.log10이 인접한 두 전류를 같은 값으로 반올림해도 보간이 0/0(NaN)이 되지 않는다.
    c = 5e-4
    v = np.array([0.0, 0.9, 0.905])
    vth, pair = threshold_voltage(v, np.array([c / 10, np.nextafter(c, 0.0), c]), c)
    assert vth == pytest.approx(0.905, abs=1e-12)
    assert pair == (1, 2)
    # I_crit이 로그가 같게 반올림되는 인접 두 전류 사이에 엄격히 있을 때: 전류 선형 보간이라 정확히 중점이다.
    grid = np.linspace(0.0, 2.5, 501)
    i = np.array([c / 10, np.nextafter(c, 0.0), np.nextafter(c, np.inf)])
    assert len(set(np.log10(i[1:]).tolist() + [np.log10(c)])) == 1
    vth, pair = threshold_voltage(v, i, c)
    assert vth == 0.9025000000000001
    assert pair == (1, 2)
    assert mobility_point(grid, v, i, c) == 380
    # 일반 교차에서는 기존 log10 보간과 같다.
    i = np.array([1e-5, 1e-3])
    vth, _ = threshold_voltage(np.array([0.0, 1.0]), i, 1e-4)
    assert vth == pytest.approx(0.5, abs=1e-12)


def test_threshold_voltage_tied_log_matches_log_space_value():
    # 검증자 repro: 로그가 같게 반올림되는 인접 float 교차에서 V_th는 로그 공간(100자리) 값과 같아 k*가 185다.
    from decimal import Decimal as D, getcontext

    getcontext().prec = 100
    c = 5e-4
    lo, hi = float(np.nextafter(c, 0.0)), float(np.nextafter(c, np.inf))
    segs = [(0.0, 0.498, 0.006), (0.498, 0.503, 0.005), (0.503, 1.493, 0.01), (1.493, 1.5, 0.007),
            (1.5, 1.501, 0.001), (1.501, 2.501, 0.01)]
    g = [0.0]
    for a, b, s in segs:
        g += [a + s * m for m in range(1, round((b - a) / s) + 1)]
    g = np.array(g)
    j = int(np.argmin(np.abs(g - 0.503)))
    v = g[: j + 1]
    i = np.array([c / 10] * (j - 1) + [lo, hi])
    exact = D(float(v[j - 1])) + (D(c).ln() - D(lo).ln()) / (D(hi).ln() - D(lo).ln()) * (D(float(v[j])) - D(float(v[j - 1])))
    expected = min(range(len(g)), key=lambda k: abs(D(float(g[k])) - (exact + 1)))
    assert expected == 185  # 기록: 100자리 기준으로는 185가 가장 가깝다(거리 차 약 1e-16 V)
    assert mobility_point(g, v, i, c) == 184  # 동률 창(1e-9 V) 안이라 작은 번호


def test_threshold_voltage_extreme_finite_currents_do_not_overflow():
    # 전류 비가 float 범위를 넘어도(상대 차 오버플로) 로그 공간 보간이라 NaN·틀린 값이 나오지 않는다.
    c = 5e-4
    v = np.array([0.9, 0.905])
    grid = np.linspace(0.0, 2.5, 501)
    with np.errstate(all="raise"):
        vth, pair = threshold_voltage(v, np.array([1e-312, c]), c)
        assert vth == 0.905
        assert pair == (0, 1)
        assert mobility_point(grid, v, np.array([1e-312, c]), c) == 381
        vth, pair = threshold_voltage(v, np.array([1e-312, 1e-3]), c)
        assert vth == pytest.approx(0.9049951289644714, abs=1e-15)
        assert pair == (0, 1)
        vth, pair = threshold_voltage(v, np.array([1e-307, 20.0]), c)
        assert vth == pytest.approx(0.9049253641807263, abs=1e-15)
        assert pair == (0, 1)
        assert mobility_point(grid, v, np.array([1e-307, 20.0]), c) == 381


def test_threshold_voltage_no_crossing(vg):
    v = vg[vg < 0.5]
    with pytest.raises(ExtractionError, match="교차"):
        threshold_voltage(v, exp_curve(v), I_CRIT)


def test_threshold_voltage_nonmonotonic_before_crossing(vg):
    i = exp_curve(vg)
    i[10] = i[9] * 0.5
    with pytest.raises(ExtractionError, match="단조"):
        threshold_voltage(vg, i, I_CRIT)


def test_threshold_voltage_first_point_already_above(vg):
    i = exp_curve(vg) * 1e9
    with pytest.raises(ExtractionError, match="앞 점"):
        threshold_voltage(vg, i, I_CRIT)


def test_subthreshold_swing_uses_all_window_points(vg):
    ss, used = subthreshold_swing(vg, exp_curve(vg), I_CRIT)
    assert ss == pytest.approx(S_MV, abs=1e-9)
    # 구간 [1e-3, 1e-1] I_crit는 V_g로 [V_th − 3 S, V_th − S]다(해석식, 함수 논리와 따로 셈).
    lo, hi = VTH - 3 * S_MV * 1e-3, VTH - 1 * S_MV * 1e-3
    expected = tuple(int(k) for k in np.flatnonzero((vg > lo) & (vg < hi)))
    assert len(expected) == 32
    assert used == expected


def test_subthreshold_swing_drops_nonpositive_points(vg):
    i = exp_curve(vg)
    i[:3] = [-2e-14, -1e-14, 0.0]
    ss, used = subthreshold_swing(vg, i, I_CRIT)
    assert ss == pytest.approx(S_MV, abs=1e-9)
    assert min(used) > 2


def test_subthreshold_swing_too_few_points(vg):
    v = vg[::10]  # 50 mV 간격: 구간 안 점 3개
    with pytest.raises(ExtractionError, match="촘촘히"):
        subthreshold_swing(v, exp_curve(v), I_CRIT)


def test_subthreshold_swing_floor_too_high(vg):
    # 1e-3 I_crit = 5e-7 < 1000 × 1e-9
    with pytest.raises(ExtractionError, match="I_floor"):
        subthreshold_swing(vg, exp_curve(vg), I_CRIT, i_floor=1e-9)
    ss, _ = subthreshold_swing(vg, exp_curve(vg), I_CRIT, i_floor=1e-12)
    assert ss == pytest.approx(S_MV, abs=1e-9)


def test_subthreshold_swing_leakage_too_high(vg):
    leak = 1e-9
    i = exp_curve(vg) + leak
    i_leak = leakage_current(np.full(vg.size, leak))
    assert i_leak == pytest.approx(leak, rel=1e-15)
    with pytest.raises(ExtractionError, match="I_leak"):
        subthreshold_swing(vg, i, I_CRIT, i_floor=0.0, i_leak=i_leak)


def test_subthreshold_swing_constant_current_is_error():
    v = np.linspace(0.0, 0.04, 5)
    with pytest.raises(ExtractionError, match="기울기"):
        subthreshold_swing(v, np.full(5, 1e-4), 1e-2)
    v = np.linspace(0.0, 1.0, 201)
    with pytest.raises(ExtractionError, match="기울기"):
        subthreshold_swing(v, np.full(201, 1e-4), 1e-2)


def test_nonpositive_count(vg):
    i = exp_curve(vg)
    assert nonpositive_count(i) == 0
    i[:3] = [-2e-14, -1e-14, 0.0]
    assert nonpositive_count(i) == 3


def test_leakage_current_is_min_abs():
    assert leakage_current(np.array([3e-9, -1e-14, 5e-3])) == pytest.approx(1e-14, rel=1e-15)


def test_nearest_index_tie_picks_smaller():
    v = np.array([0.0, 1.0, 2.0])
    assert nearest_index(v, 0.5) == 0
    assert nearest_index(v, 1.5) == 1
    assert nearest_index(v, 1.9) == 2


def test_nearest_index_tie_window_on_stage3_grid():
    g = np.array(grid(0.0, [(0.6, 0.01), (0.9, 0.005), (2.5, 0.01)]))
    target = float(np.nextafter((g[184] + g[185]) / 2, g[185]))  # 옛 argmin은 185
    assert nearest_index(g, target) == 184
    # 격자를 17자리 문자열로 왕복해도 같다(반올림 잡음)
    assert nearest_index(np.array([float(format(x, ".17g")) for x in g]), target) == 184
    assert nearest_index(g, target + 4e-10) == 184  # 거리 차 8e-10, 창 안
    assert nearest_index(g, target + 2e-9) == 185  # 거리 차 4e-9, 창 밖
    assert nearest_index(g, target - 2e-9) == 184


@pytest.mark.parametrize("content", ["{", "", "[]", '{"kind": "x"}'])
def test_load_extraction_corrupt_file_is_extraction_error(tmp_path, content):
    (tmp_path / "extract.json").write_text(content, encoding="utf-8")
    with pytest.raises(ExtractionError) as err:
        load_extraction(tmp_path)
    assert str(tmp_path) in str(err.value) and "extract.json" in str(err.value)


def test_gm_mobility_linear_curve():
    mu, c_ox, v_d, width, length = 400.0, 3.4515e-7, 0.05, 1.0, 2.0e-4
    vt = 0.95
    v = np.round(np.arange(0.0, 2.5 + 1e-9, 0.01), 10)
    i = mu * c_ox * np.clip(v - vt, 0.0, None) * v_d * width / length
    out = gm_mobility(v, i, vt, length=length, width=width, c_ox=c_ox, v_d=v_d)
    assert out["mu_ext"] == pytest.approx(mu, rel=1e-9)
    k = int(np.argmin(np.abs(v - (vt + 1.0))))
    assert out["point"] == k
    assert out["points"] == (k - 1, k + 1)
    assert out["vg"] == pytest.approx(v[k], abs=1e-12)
    assert out["gm"] == pytest.approx(mu * c_ox * v_d * width / length, rel=1e-9)


def test_gm_mobility_endpoint_is_error():
    v = np.round(np.arange(0.0, 2.0 + 1e-9, 0.01), 10)  # 끝점이 V_th + 1.0 = 2.0
    i = np.clip(v - 1.0, 0.0, None) * 1e-5
    with pytest.raises(ExtractionError, match="끝 점"):
        gm_mobility(v, i, 1.0, length=2e-4, width=1.0, c_ox=3.4515e-7, v_d=0.05)
    v0 = np.round(np.arange(0.0, 2.5 + 1e-9, 0.01), 10)
    i0 = np.clip(v0 - 1.0, 0.0, None) * 1e-5
    with pytest.raises(ExtractionError, match="처음"):
        gm_mobility(v0, i0, -1.0, length=2e-4, width=1.0, c_ox=3.4515e-7, v_d=0.05)


def test_vth_max_gm_linear_curve_is_independent_of_m():
    v = np.linspace(0.0, 2.0, 21)
    vt, v_d = 0.7, 0.05
    i = 1e-4 * (v - vt)
    out, rows = vth_max_gm(v, i, v_d)
    assert out == pytest.approx(vt - v_d / 2, abs=1e-9)
    assert rows[1] - rows[0] == 1 and rows[2] - rows[1] == 1


def test_vth_max_gm_peak_row_and_value():
    v = np.linspace(0.0, 1.0, 11)
    v_d = 0.05
    i = -((v - 2.0) ** 2)  # g_m = 4 − 2V: 안쪽 점 가운데 첫 안쪽 행이 최대
    out, rows = vth_max_gm(v, i, v_d)
    assert rows == (0, 1, 2)
    assert out == pytest.approx(v[1] / 2 + 1.0 - v_d / 2, abs=1e-12)


def test_vth_max_gm_rising_gm_peaks_at_second_to_last_row():
    v = np.linspace(0.0, 1.0, 11)
    i = (v - 0.2) ** 2
    _, rows = vth_max_gm(v, i, 0.05)
    assert rows == (8, 9, 10)  # 안쪽 점은 1..9, g_m = 2(V − 0.2) 최대는 9


def test_vth_max_gm_needs_inner_point_and_positive_gm():
    with pytest.raises(ExtractionError, match="안쪽"):
        vth_max_gm(np.array([0.0, 1.0]), np.array([0.0, 1.0]), 0.05)
    v = np.linspace(0.0, 1.0, 5)
    with pytest.raises(ExtractionError, match="g_m"):
        vth_max_gm(v, -v, 0.05)


def test_dibl_value():
    assert dibl(0.95, 0.90, 1.5, 0.05) == pytest.approx(34.48, abs=5e-3)
    assert dibl(0.95, 0.90, 1.5, 0.05) == pytest.approx(0.05 / 1.45 * 1000.0, rel=1e-12)


def test_on_off_regular():
    out = on_off(1e-4, 1e-9, 1e-14)
    assert out == {
        "ion": 1e-4,
        "ioff": 1e-9,
        "ioff_below_floor": False,
        "ratio": pytest.approx(1e5, rel=1e-12),
        "ratio_is_lower_bound": False,
    }


def test_on_off_below_floor_is_lower_bound():
    out = on_off(1e-4, 3e-14, 1e-13)  # 3e-14 < 1000 × 1e-13
    assert out["ioff"] == pytest.approx(1e-10, rel=1e-12)
    assert out["ioff_below_floor"] is True
    assert out["ratio"] == pytest.approx(1e-4 / 1e-10, rel=1e-12)
    assert out["ratio_is_lower_bound"] is True


def test_on_off_zero_ioff_without_floor_is_error():
    with pytest.raises(ExtractionError, match="Ioff"):
        on_off(1e-4, 0.0, 0.0)
    with pytest.raises(ExtractionError, match="Ioff"):
        on_off(1e-4, -1e-9, 0.0)


def test_on_off_negative_ioff_is_below_floor():
    # 부호 있는 Ioff -1e-9는 1000 I_floor = 1e-10 아래다(절댓값 1e-9는 위).
    out = on_off(1e-4, -1e-9, 1e-13)
    assert out["ioff"] == pytest.approx(1e-10, rel=1e-12)
    assert out["ioff_below_floor"] is True
    assert out["ratio_is_lower_bound"] is True


def test_fixed_bias_rows():
    cols = {
        "point": np.arange(5),
        "V_gate": np.array([0.0, 0.0, 0.5, 1.0, 1.5]),
        "V_drain": np.array([0.0, 0.05, 0.05, 0.05 + 5e-10, 0.06]),
        "V_source": np.zeros(5),
        "V_body": np.zeros(5),
    }
    assert fixed_bias_rows(cols, {}).tolist() == [True] * 5
    assert fixed_bias_rows(cols, {"drain": 0.05}).tolist() == [False, True, True, True, False]
    assert fixed_bias_rows(cols, {"drain": 0.05, "body": 0.0}).tolist() == [False, True, True, True, False]
    assert fixed_bias_rows(cols, {"drain": 0.05, "body": -0.1}).tolist() == [False] * 5
    assert fixed_bias_rows(cols, {"drain": 0.05, "gate": 0.5}).tolist() == [False, False, True, False, False]


def test_mobility_point_before_crossing_is_none(vg):
    grid = list(vg)
    part = vg < 0.5
    assert mobility_point(grid, vg[part], exp_curve(vg)[part], I_CRIT) is None


def test_mobility_point_after_crossing(vg):
    grid = list(vg)
    part = vg <= 0.62  # 교차(0.605) 뒤
    k = mobility_point(grid, vg[part], exp_curve(vg)[part], I_CRIT)
    # V_th + 1.0 = 1.6013은 격자(≤ 1.0) 밖이라 가장 가까운 점은 마지막 점이다.
    assert k == 200
    wide = np.linspace(0.0, 3.0, 601)  # 5 mV
    part = wide <= 0.62
    k = mobility_point(list(wide), wide[part], exp_curve(wide)[part], I_CRIT)
    assert k == int(np.argmin(np.abs(wide - (VTH + 1.0))))
    assert wide[k] == pytest.approx(1.600, abs=1e-12)


def test_mobility_point_nonmonotonic_before_crossing_is_none(vg):
    i = exp_curve(vg)
    i[10] = i[9] * 0.5
    part = vg <= 0.62
    assert mobility_point(list(vg), vg[part], i[part], I_CRIT) is None


def test_mobility_point_empty_is_none(vg):
    assert mobility_point(list(vg), np.array([]), np.array([]), I_CRIT) is None


# ---- linear_gate_sweep(D-15): run.json meta의 device·sweeps만 본다 ----


def _device(kind: str = "mosfet") -> dict:
    return {"kind": kind, "roles": {"gate": "gate", "source": "source", "drain": "drain", "body": "body"}}


def _sw(name: str, contact: str = "gate", frm: float = 0.0, to: float = 2.5, bias=None) -> dict:
    return {"name": name, "contact": contact, "from": frm, "to": to, "step": 0.01, "bias": bias}


def test_linear_gate_sweep_reference_meta():
    meta = {"device": _device(), "sweeps": [_sw("idvg", bias={"drain": 0.05})]}
    assert linear_gate_sweep(meta) == "idvg"


def test_linear_gate_sweep_without_device_is_none():
    assert linear_gate_sweep({"sweeps": [_sw("idvg", bias={"drain": 0.05})]}) is None
    assert linear_gate_sweep({"device": _device("diode"), "sweeps": [_sw("idvg", bias={"drain": 0.05})]}) is None
    assert linear_gate_sweep({"device": _device()}) is None


def test_linear_gate_sweep_rejects_wrong_drain_voltage():
    meta = {"device": _device(), "sweeps": [_sw("idvg", bias={"drain": 0.5})]}
    assert linear_gate_sweep(meta) is None
    assert linear_gate_sweep({"device": _device(), "sweeps": [_sw("idvg", bias=None)]}) is None


def test_linear_gate_sweep_rejects_non_gate_sweep():
    meta = {"device": _device(), "sweeps": [_sw("idvd", contact="drain", bias={"gate": 1.0})]}
    assert linear_gate_sweep(meta) is None


def test_linear_gate_sweep_source_and_body_must_be_zero():
    only = lambda bias: {"device": _device(), "sweeps": [_sw("idvg", bias=bias)]}  # noqa: E731
    assert linear_gate_sweep(only({"drain": 0.05, "source": 0.05})) is None
    assert linear_gate_sweep(only({"drain": 0.05, "body": -0.1})) is None
    assert linear_gate_sweep(only({"drain": 0.05, "body": 0.0})) == "idvg"
    # source·body는 정확히 0 V다. 1e-9 V 허용치는 drain에만 쓴다.
    assert linear_gate_sweep(only({"drain": 0.05, "source": 5e-10})) is None
    assert linear_gate_sweep(only({"drain": 0.05, "body": -5e-10})) is None
    assert linear_gate_sweep(only({"drain": 0.05 + 5e-10})) == "idvg"
    assert linear_gate_sweep(only({"drain": 0.05 + 2e-9})) is None


def test_linear_gate_sweep_skips_other_drain_sweeps():
    meta = {
        "device": _device(),
        "sweeps": [_sw("idvg_hi", bias={"drain": 0.1}), _sw("idvg_lin", bias={"drain": 0.05})],
    }
    assert linear_gate_sweep(meta) == "idvg_lin"
    assert linear_gate_sweep({"device": _device(), "sweeps": meta["sweeps"][:1]}) is None


def test_linear_gate_sweep_skips_reverse_sweep():
    bias = {"drain": 0.05}
    meta = {
        "device": _device(),
        "sweeps": [_sw("rev", frm=0.0, to=-1.0, bias=bias), _sw("idvg", frm=0.0, to=2.5, bias=bias)],
    }
    assert linear_gate_sweep(meta) == "idvg"
    assert linear_gate_sweep({"device": _device(), "sweeps": meta["sweeps"][:1]}) is None


# ---- 잡음 바닥이 results에 있다(verify.compare는 같은 이름으로 다시 가져온다) ----


def test_noise_floor_is_shared_with_verify_compare():
    from opentcad.verify import compare

    assert compare.noise_floor is noise_floor


# ---- extract_run·write_extraction·load_extraction: 3단계 스모크 실행(stage3_smoke_run) ----


def test_extract_run_on_smoke_run(stage3_smoke_run):
    run = load_run(stage3_smoke_run)
    doc = extract_run(run)
    json.dumps(doc, allow_nan=False)  # NaN·Infinity 없음
    assert doc["schema_version"] == 1 and doc["kind"] == "opentcad.extraction"
    assert doc["device"] == {k: run.device[k] for k in ("kind", "channel", "L", "t_ox", "W", "C_ox")}
    assert doc["i_crit"] == pytest.approx(critical_current(run.device["L"]), rel=1e-15)
    assert doc["i_floor"] == noise_floor(run)
    assert doc["linear_sweep"] == "idvg"
    sweep = doc["sweeps"]["idvg"]
    assert sweep["v_d"] == 0.05 and sweep["points"] == list(range(1, 15))
    assert sweep["ss"]["n_points"] == 6 and len(sweep["ss"]["points"]) == 6
    assert sweep["vth"]["points"] == [sweep["vth"]["points"][0], sweep["vth"]["points"][0] + 1]
    field_points = next(s for s in run.meta["sweeps"] if s["name"] == "idvg")["field_points"]
    assert sweep["mu_ext"]["point"] == field_points[1]
    assert sweep["mu_ext"]["points"] == [field_points[1] - 1, field_points[1] + 1]
    assert "error" not in sweep["vth_max_gm"] and len(sweep["vth_max_gm"]["points"]) == 3
    assert doc["i_leak"] == pytest.approx(
        float(np.min(np.abs(run.sweeps["idvg"].columns["I_drain"][run.sweeps["idvg"].columns["point"] >= 1]))), rel=1e-15)
    # I_d <= 0인 점을 log10 전에 뺀 수(D-16)를 SS·V_th 값과 함께 적는다.
    assert sweep["ss"]["nonpositive_count"] == 0 and sweep["vth"]["nonpositive_count"] == 0


def test_extract_run_keeps_only_positive_gate_sweeps(tmp_path, stage3_smoke_run):
    path = tmp_path / "run"
    shutil.copytree(stage3_smoke_run, path)
    meta = json.loads((path / "run.json").read_text(encoding="utf-8"))
    reverse = {**meta["sweeps"][0], "name": "rev", "from": 2.55, "to": 0.0}
    drain = {**meta["sweeps"][0], "name": "idvd", "contact": "drain"}
    for sweep in (reverse, drain):
        sweep["iv"] = f"{sweep['name']}.iv.csv"
        shutil.copy(path / "idvg.iv.csv", path / sweep["iv"])
    meta["sweeps"] += [reverse, drain]
    (path / "run.json").write_text(json.dumps(meta, ensure_ascii=False), encoding="utf-8")
    assert list(extract_run(load_run(path))["sweeps"]) == ["idvg"]


def test_extract_run_records_errors_per_value_without_raising(tmp_path, stage3_smoke_run):
    path = tmp_path / "run"
    shutil.copytree(stage3_smoke_run, path)
    meta = json.loads((path / "run.json").read_text(encoding="utf-8"))
    meta["device"]["L"] = 1e-6  # I_crit = 0.1 A/cm: 스윕 최대 전류(0.05 A/cm)가 닿지 않는다
    (path / "run.json").write_text(json.dumps(meta, ensure_ascii=False), encoding="utf-8")
    sweep = extract_run(load_run(path))["sweeps"]["idvg"]
    for name in ("vth", "ss", "mu_ext"):
        assert set(sweep[name]) == {"error"} and sweep[name]["error"], name
    json.dumps(sweep, allow_nan=False)


def test_extract_run_rejects_non_mosfet_run(tmp_path, stage3_smoke_run):
    path = tmp_path / "run"
    shutil.copytree(stage3_smoke_run, path)
    meta = json.loads((path / "run.json").read_text(encoding="utf-8"))
    meta["device"] = {"kind": "diode"}
    (path / "run.json").write_text(json.dumps(meta, ensure_ascii=False), encoding="utf-8")
    with pytest.raises(ExtractionError, match="MOSFET"):
        extract_run(load_run(path))


def test_write_and_load_extraction_roundtrip(tmp_path, stage3_smoke_run):
    path = tmp_path / "run"
    shutil.copytree(stage3_smoke_run, path)
    computed = load_extraction(path)  # 파일이 없으면 extract_run
    assert not (path / "extract.json").exists()
    out = write_extraction(path)
    assert out == path / "extract.json"
    assert json.loads(out.read_text(encoding="utf-8")) == computed
    assert load_extraction(path) == computed
    # 파일이 있으면 그 내용을 읽는다(다시 계산하지 않는다)
    marker = {"schema_version": 1, "kind": "opentcad.extraction", "marker": True}
    out.write_text(json.dumps(marker), encoding="utf-8")
    assert load_extraction(path) == marker


def test_extract_run_extract_vth_ss_false_leaves_vth_ss_cells_as_errors(tmp_path, stage3_smoke_run):
    """run.json 스윕 선언에 extract_vth_ss false가 있으면 V_th·SS와 그것에 기대는 칸은 {"error"}이고 나머지는 그대로다(B-12)."""
    path = tmp_path / "run"
    shutil.copytree(stage3_smoke_run, path)
    default = extract_run(load_run(path))
    meta = json.loads((path / "run.json").read_text(encoding="utf-8"))
    meta["sweeps"][0]["extract_vth_ss"] = False
    (path / "run.json").write_text(json.dumps(meta, ensure_ascii=False), encoding="utf-8")
    doc = extract_run(load_run(path))
    sweep = doc["sweeps"]["idvg"]
    for name in ("vth", "ss", "mu_ext", "vth_max_gm"):
        assert set(sweep[name]) == {"error"} and "extract_vth_ss" in sweep[name]["error"], name
    json.dumps(doc, allow_nan=False)
    for key in ("v_d", "points"):
        assert sweep[key] == default["sweeps"]["idvg"][key]
    assert {k: v for k, v in doc.items() if k != "sweeps"} == {k: v for k, v in default.items() if k != "sweeps"}
