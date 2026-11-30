"""비교 규칙(docs/testing.md §0.3, §0.4, S1-8) 시험: 합성 배열로 만든 Run으로 경계를 잰다. devsim 불필요."""

from pathlib import Path

import numpy as np
import pytest

from opentcad.results import Mesh, Run, Sweep
from opentcad.verify.compare import compare_currents, noise_floor, zero_bias_points


def _sweep(points, v_anode, i_anode, i_cathode=None, *, name="forward", v_cathode=0.0):
    """anode를 스윕하는 2전극 합성 스윕. i_cathode 기본은 -i_anode(키르히호프 합 0)."""
    points = np.asarray(points, dtype=np.int64)
    i_anode = np.asarray(i_anode, dtype=float)
    i_cathode = -i_anode if i_cathode is None else np.asarray(i_cathode, dtype=float)
    columns = {
        "point": points,
        "V_anode": np.asarray(v_anode, dtype=float),
        "V_cathode": np.full(points.shape, v_cathode),
        "I_anode": i_anode,
        "I_cathode": i_cathode,
    }
    return Sweep(name=name, contact="anode", status="ok", failure=None, columns=columns)


def _run(sweep: Sweep, n_requested: int) -> Run:
    decl = {"name": sweep.name, "contact": sweep.contact, "from": 0.0, "to": 1.0, "step": 0.1,
            "n_requested": n_requested}
    return Run(path=Path("."), meta={"sweeps": [decl]}, mesh=Mesh(regions={}, contacts={}),
               sweeps={sweep.name: sweep})


def _grid(n):
    """점 0이 열평형(0 V)인 n점 스윕의 (point, V)."""
    return np.arange(n), np.round(np.arange(n) * 0.1, 12)


def _pair(i_a, i_b, *, skip_b=()):
    """같은 바이어스 격자에서 A·B 합성 실행. 점 0은 열평형(전류 0)."""
    n = len(i_a)
    points, volts = _grid(n)
    keep = np.array([k not in skip_b for k in range(n)])
    a = _run(_sweep(points, volts, i_a), n)
    b = _run(_sweep(points[keep], volts[keep], np.asarray(i_b, dtype=float)[keep]), n)
    return a, b


def test_zero_bias_points_need_every_voltage_column_zero():
    s = _sweep([0, 1, 2, 3], [0.0, 0.1, 0.0, -0.0], [0.0, 1e-3, 0.0, 0.0])
    assert zero_bias_points(s) == {0, 2, 3}
    s.columns["V_cathode"][2] = 0.1  # 다른 전극이 0이 아니면 열평형 점이 아니다
    assert zero_bias_points(s) == {0, 3}


def test_noise_floor_is_larger_of_zero_bias_current_and_kcl_sum():
    # 열평형 점 최대 전류 4e-12, KCL 합 최대 7e-12 -> 7e-12
    points, volts = _grid(3)
    s = _sweep(points, volts, [3e-12, 1e-3, 2e-3], [-4e-12, -1e-3 + 7e-12, -2e-3 - 5e-12])
    kcl = max(abs(3e-12 - 4e-12), 7e-12, 5e-12)
    assert noise_floor(_run(s, 3)) == pytest.approx(max(4e-12, kcl), rel=1e-12)
    # 열평형 최대 전류가 더 크면 그 값
    s = _sweep(points, volts, [9e-12, 1e-3, 2e-3], [-8e-12, -1e-3, -2e-3 - 1e-15])
    assert noise_floor(_run(s, 3)) == pytest.approx(9e-12, rel=1e-12)


def test_noise_floor_without_zero_bias_point_uses_kcl_only():
    s = _sweep([1, 2], [0.1, 0.2], [1e-3, 2e-3], [-1e-3 + 2e-9, -2e-3])
    assert noise_floor(_run(s, 3)) == pytest.approx(2e-9, rel=1e-6)


def test_threshold_boundary_is_compared_and_just_below_is_excluded():
    floor = 1e-12
    thr = 1000.0 * floor
    # B 실행의 열평형 점 전류가 floor를 정한다(KCL 합도 같은 값). A는 0.
    points, volts = _grid(3)
    b_i = [floor, thr, np.nextafter(thr, 0.0)]
    a = _run(_sweep(points, volts, [0.0, thr, thr]), 3)
    b = _run(_sweep(points, volts, b_i, [0.0, -thr, -np.nextafter(thr, 0.0)]), 3)
    assert noise_floor(b) == floor
    cmp = compare_currents(a, b)
    entry = cmp.per_sweep["forward"]
    assert entry["compared"] == [1]
    assert [p for p, _ in entry["excluded"]] == [2]
    assert entry["excluded"][0][1] == "잡음 바닥 아래"


def _coverage_case(n_requested, n_compared):
    """점 0 열평형 + 큰 전류 n_compared점 + 잡음 아래 점 나머지. 격자 분모 = n_requested - 1."""
    n = n_requested
    i_b = np.full(n, 1e-6)
    i_b[0] = 0.0
    i_b[1 + n_compared:] = 1e-30  # 문턱(= 1000 * max(floor)) 아래
    # 바닥을 0보다 크게 만들어 1e-30이 확실히 제외되게 한다: 열평형 점 전류 1e-20
    i_b[0] = 1e-20
    a_i = i_b * 1.001
    return _pair(a_i, i_b)


def test_coverage_80_percent_passes_79_percent_is_noise_failure():
    ok = compare_currents(*_coverage_case(101, 80))
    assert ok.per_sweep["forward"]["coverage"] == pytest.approx(0.8, abs=0)
    assert ok.status == "ok"
    bad = compare_currents(*_coverage_case(101, 79))
    assert bad.per_sweep["forward"]["coverage"] == pytest.approx(0.79)
    assert bad.status == "비교 불가(잡음)"


def test_zero_bias_point_is_not_in_the_coverage_denominator():
    cmp = compare_currents(*_coverage_case(11, 10))
    entry = cmp.per_sweep["forward"]
    assert entry["compared"] == list(range(1, 11))
    assert entry["coverage"] == 1.0
    assert cmp.status == "ok"


def test_empty_comparison_is_noise_failure():
    cmp = compare_currents(*_coverage_case(11, 0))
    assert cmp.per_sweep["forward"]["compared"] == []
    assert cmp.e_max is None
    assert cmp.status == "비교 불가(잡음)"


def test_e_max_is_maximum_over_compared_points_only():
    i_b = np.array([1e-20, 1e-6, 2e-6, 4e-6, 1e-30])
    i_a = np.array([0.0, 1e-6 * 1.01, 2e-6 * 1.03, 4e-6 * 0.98, 5.0])  # 마지막은 제외 점이라 무시
    cmp = compare_currents(*_pair(i_a, i_b))
    entry = cmp.per_sweep["forward"]
    assert entry["compared"] == [1, 2, 3]
    assert entry["e"][1] == pytest.approx(0.01)
    assert entry["e"][2] == pytest.approx(0.03)
    assert cmp.e_max == pytest.approx(0.03)
    assert 4 not in entry["e"]


def test_point_stored_on_one_side_only_is_missing_and_fails():
    i_b = np.array([1e-20, 1e-6, 2e-6, 3e-6, 4e-6])
    cmp = compare_currents(*_pair(i_b, i_b, skip_b={3}))
    entry = cmp.per_sweep["forward"]
    assert entry["missing"] == [3]
    assert 3 not in entry["compared"]
    assert entry["coverage"] == 3 / 4
    assert cmp.status == "점 누락"


def test_point_planned_but_stored_nowhere_is_missing():
    points, volts = _grid(5)
    keep = np.array([True, True, True, False, True])
    i = np.array([1e-20, 1e-6, 2e-6, 3e-6, 4e-6])
    a = _run(_sweep(points[keep], volts[keep], i[keep]), 5)
    b = _run(_sweep(points[keep], volts[keep], i[keep]), 5)
    cmp = compare_currents(a, b)
    assert cmp.per_sweep["forward"]["missing"] == [3]
    assert cmp.status == "점 누락"


def test_bias_mismatch_between_runs_is_an_error():
    points, volts = _grid(3)
    i = [1e-20, 1e-6, 2e-6]
    a = _run(_sweep(points, volts, i), 3)
    b = _run(_sweep(points, volts + np.array([0.0, 2e-9, 0.0]), i), 3)
    with pytest.raises(ValueError, match="바이어스"):
        compare_currents(a, b)
    ok = _run(_sweep(points, volts + np.array([0.0, 5e-10, 0.0]), i), 3)
    compare_currents(a, ok)  # 1e-9 V 안은 같은 점


def test_pointwise_floor_uses_per_point_kcl_instead_of_global_floor():
    # B: 점 2의 KCL 합만 크다(1e-9). 전역 I_floor 규칙이면 문턱 1e-6 -> 점 1(5e-7)이 제외된다.
    # 점별 바닥은 점 1의 합(0)을 쓰므로 1e7 * 1e-20 = 1e-13 아래만 제외한다.
    points, volts = _grid(4)
    i_b = np.array([1e-20, 5e-7, 1e-3, 1e-3])
    i_c = -i_b + np.array([0.0, 0.0, 1e-9, 0.0])
    b = _run(_sweep(points, volts, i_b, i_c), 4)
    a = _run(_sweep(points, volts, i_b * (1 + 1e-9)), 4)
    global_rule = compare_currents(a, b)
    assert 1 not in global_rule.per_sweep["forward"]["compared"]
    pointwise = compare_currents(a, b, pointwise=True)
    entry = pointwise.per_sweep["forward"]
    assert entry["compared"] == [1, 3] and [p for p, _ in entry["excluded"]] == [2]
    assert pointwise.e_max == pytest.approx(1e-9, rel=1e-3)
    assert entry["coverage"] == 2 / 3  # 점 2 제외로 덮개 2/3 < 80%
    assert pointwise.status == "비교 불가(잡음)"


def _mos_run(i_d: np.ndarray, floor: float, n_requested: int) -> Run:
    """gate를 스윙하는 MOSFET 꼴 합성 실행. 점 0은 열평형(drain·source 전류 ±floor), 나머지는 V_d = 0.05 V.

    gate(산화막 전극) 전류는 0, drain = i_d, source = −i_d(키르히호프 합 0)."""
    n = len(i_d)
    points = np.arange(n)
    v_gate = np.concatenate([[0.0], np.round(np.arange(n - 1) * 0.1, 12)])
    v_drain = np.where(points == 0, 0.0, 0.05)
    i_drain = np.where(points == 0, floor, i_d)
    columns = {"point": points, "V_gate": v_gate, "V_drain": v_drain, "V_source": np.zeros(n),
               "I_gate": np.zeros(n), "I_drain": i_drain, "I_source": -i_drain}
    sweep = Sweep(name="idvg", contact="gate", status="ok", failure=None, columns=columns)
    decl = {"name": "idvg", "contact": "gate", "n_requested": n_requested}
    return Run(path=Path("."), meta={"sweeps": [decl]}, mesh=Mesh(regions={}, contacts={}), sweeps={"idvg": sweep})


def test_current_and_scale_b_compare_drain_against_width_times_reference():
    width = 0.5e-4
    floor = 1e-18
    i_2d = np.concatenate([[0.0], 1e-12 * 10.0 ** np.arange(6)])  # 점 0은 열평형(값은 floor로 바뀜)
    a = _mos_run(width * i_2d * 1.01, width * floor, 7)
    b = _mos_run(i_2d, floor, 7)
    # 스윙 전극(gate) 전류는 0이라 기본 호출은 비교할 점이 없다
    assert compare_currents(a, b).status == "비교 불가(잡음)"
    cmp = compare_currents(a, b, current="drain", scale_b=width)
    entry = cmp.per_sweep["idvg"]
    assert cmp.floor_b == pytest.approx(width * floor, rel=1e-12)
    assert cmp.floor_a == pytest.approx(width * floor, rel=1e-12)
    assert entry["compared"] == list(range(1, 7)) and entry["thresholds"][1] == pytest.approx(1000.0 * width * floor)
    assert cmp.e_max == pytest.approx(0.01, rel=1e-9)
    assert entry["min_abs_ref"] == pytest.approx(width * 1e-12, rel=1e-12)
    assert entry["bias"][3] == pytest.approx(0.2 - 0.05)  # 바이어스는 스윙 전극(gate) 기준
    assert cmp.status == "ok"
    # scale_b가 없으면 B는 2D 값 그대로라 상대차가 |W·1.01 − 1|이다
    assert compare_currents(a, b, current="drain").e_max == pytest.approx(abs(width * 1.01 - 1.0), rel=1e-9)


def test_scale_b_scales_the_reference_floor_in_the_exclusion_threshold():
    width = 0.5e-4
    floor = 2e-9  # B 바닥 2e-9 A/cm -> 문턱 1000 × W × 2e-9(어느 점과도 같지 않다)
    i_2d = np.concatenate([[0.0], 1e-7 * 10.0 ** np.arange(6)])
    a = _mos_run(width * i_2d, 0.0, 7)
    b = _mos_run(i_2d, floor, 7)
    entry = compare_currents(a, b, current="drain", scale_b=width).per_sweep["idvg"]
    threshold = 1000.0 * width * floor
    assert entry["thresholds"][1] == pytest.approx(threshold)
    assert entry["compared"] == [k for k in range(1, 7) if width * i_2d[k] >= threshold]
    assert [p for p, _ in entry["excluded"]] == [k for k in range(1, 7) if width * i_2d[k] < threshold]


def test_pointwise_floor_takes_larger_of_the_two_runs():
    points, volts = _grid(3)
    i = np.array([1e-20, 1e-6, 1e-3])
    a = _run(_sweep(points, volts, i, -i + np.array([0.0, 2e-14, 0.0])), 3)  # A의 점 1 KCL 합 2e-14 -> 문턱 2e-7
    b = _run(_sweep(points, volts, i), 3)
    entry = compare_currents(a, b, pointwise=True).per_sweep["forward"]
    assert entry["compared"] == [1, 2]
    a2 = _run(_sweep(points, volts, i, -i + np.array([0.0, 2e-12, 0.0])), 3)  # 문턱 2e-5 > 1e-6
    entry = compare_currents(a2, b, pointwise=True).per_sweep["forward"]
    assert entry["compared"] == [2] and [p for p, _ in entry["excluded"]] == [1]
