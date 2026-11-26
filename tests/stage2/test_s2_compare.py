"""S2 비교 함수(s2_compare)의 시험: 합성 Side로 정의대로 계산하는지, 어긋남을 잡아내는지 본다.

DEVSIM도 하위 프로세스도 쓰지 않는다. 값은 손으로 계산할 수 있게 작게 잡았다.
"""

from __future__ import annotations

import numpy as np
import pytest

import s2_compare
from s2_harness import read_side, write_side


def _point(phase, biases, *, potential=None, electrons=None, holes=None, currents=None):
    return {
        "phase": phase,
        "biases": biases,
        "potential": potential or {},
        "electrons": electrons or {},
        "holes": holes or {},
        "currents": currents,
    }


def _side(points, *, groups=(("top", "bot"),), models=None, attempts=None):
    if attempts is None:
        attempts = [
            {"label": label, "phase": p["phase"], "biases": p["biases"], "converged": True, "iterations": 3}
            for label, p in points.items()
        ]
    return {"attempts": attempts, "points": points, "groups": [list(g) for g in groups], "models": models or {}}


def _two_terminal(top):
    """top = [In, Ip]이고 bot은 -top이다(KCL이 맞는 점)."""
    return {"top": list(top), "bot": [-top[0], -top[1]]}


def _diode(scale_in=1.0, *, drop=()):
    """eq(0 V, 잡음 1e-20) 하나와 top 단계 점 다섯 개. scale_in은 0.1 V 점의 In(top과 bot 모두, KCL 유지)에 곱한다."""
    points = {
        "eq": _point("eq", {"top": 0.0, "bot": 0.0}, currents=_two_terminal([1e-20, 0.0])),
    }
    for k in range(1, 6):
        label = f"top/top={0.1 * k!r}"
        i_n = 1e-6 * k * (scale_in if k == 1 else 1.0)
        points[label] = _point("top", {"top": 0.1 * k, "bot": 0.0}, currents=_two_terminal([i_n, 2e-6 * k]))
    for label in drop:
        del points[label]
    return _side(points)


def test_noise_floor_takes_larger_of_zero_bias_level_and_kcl_sum():
    side = _side(
        {
            "zero": _point("eq", {"top": 0.0, "bot": 0.0}, currents={"top": [2e-20, 1e-20], "bot": [-1e-20, 0.0]}),
            "bias": _point("top", {"top": 0.1, "bot": 0.0}, currents={"top": [1.0, 0.0], "bot": [-1.0, 0.0]}),
        }
    )
    assert s2_compare.noise_floor(side) == pytest.approx(3e-20, rel=1e-9)  # 0 V 점의 max_c |In+Ip|
    side["points"]["bias"]["currents"]["bot"] = [-1.0 + 4e-19, 0.0]
    assert s2_compare.noise_floor(side) == pytest.approx(4e-19, rel=1e-6)  # KCL 합이 더 크다


def test_noise_floor_ignores_points_without_currents():
    side = _side({"po#1": _point("po", {"top": 0.0, "bot": 0.0}, potential={"r": np.zeros(2)})})
    assert s2_compare.noise_floor(side) == 0.0


def test_s2_4_reports_labels_n_did_not_converge():
    o, n = _diode(), _diode(drop=("top/top=0.30000000000000004",))
    n["attempts"] = [a for a in n["attempts"] if a["label"] != "top/top=0.30000000000000004"]
    result = s2_compare.s2_4(o, n)
    assert result["passed"] is False
    assert result["missing"] == ["top/top=0.30000000000000004"]
    assert result["extra_n"] == []


def test_s2_4_allows_n_to_converge_where_o_did_not():
    o, n = _diode(), _diode()
    o["attempts"].append({"label": "ext/top=10.0", "phase": "ext", "biases": {"top": 10.0}, "converged": False, "iterations": 30})
    n["attempts"].append({"label": "ext/top=10.0", "phase": "ext", "biases": {"top": 10.0}, "converged": True, "iterations": 9})
    result = s2_compare.s2_4(o, n)
    assert result == {"passed": True, "missing": [], "extra_n": ["ext/top=10.0"]}


def test_s2_2_returns_maximum_potential_difference_and_its_place():
    arr = np.array([0.0, 0.1, 0.2, 0.3])
    o = _side({"a": _point("eq", {"top": 0.0}, potential={"r": arr, "ox": arr}), "b": _point("top", {"top": 0.1}, potential={"r": arr})})
    n = _side(
        {
            "a": _point("eq", {"top": 0.0}, potential={"r": arr + np.array([0, 0, 1e-9, 0]), "ox": arr}),
            "b": _point("top", {"top": 0.1}, potential={"r": arr + np.array([0, 0, 0, -3e-9])}),
        }
    )
    result = s2_compare.s2_2(o, n)
    assert result["value"] == pytest.approx(3e-9, rel=1e-3)
    assert result["where"] == {"label": "b", "region": "r", "index": 3}
    assert result["n_compared"] == 3
    assert result["mismatch"] == []


def test_s2_2_reports_region_present_on_one_side_only():
    arr = np.zeros(2)
    o = _side({"a": _point("eq", {"top": 0.0}, potential={"r": arr, "ox": arr})})
    n = _side({"a": _point("eq", {"top": 0.0}, potential={"r": arr})})
    assert s2_compare.s2_2(o, n)["mismatch"] == ["a/ox"]


def test_s2_3_is_relative_to_o_and_picks_the_worse_carrier():
    el = np.array([1e10, 1e12, 1e16])
    ho = np.array([1e16, 1e12, 1e10])
    o = _side({"a": _point("eq", {"top": 0.0}, electrons={"r": el}, holes={"r": ho})})
    n = _side({"a": _point("eq", {"top": 0.0}, electrons={"r": el * np.array([1, 1, 1 + 2e-9])}, holes={"r": ho * np.array([1, 1 - 5e-9, 1])})})
    result = s2_compare.s2_3(o, n)
    assert result["value"] == pytest.approx(5e-9, rel=1e-3)
    assert result["where"] == {"label": "a", "region": "r", "carrier": "holes", "index": 1}
    assert result["n_compared"] == 2


def test_s2_1_error_is_relative_and_values_under_threshold_are_skipped():
    o = _diode()
    n = _diode(1 + 3e-7)
    # 0.2 V 점의 top In을 문턱(1e6 * 1e-20 = 1e-14) 아래로 낮추고 N에서는 크게 다르게 한다: 비교에서 빠져야 한다.
    o["points"]["top/top=0.2"]["currents"]["top"][0] = 1e-16
    o["points"]["top/top=0.2"]["currents"]["bot"][0] = -1e-16
    n["points"]["top/top=0.2"]["currents"]["top"][0] = 5e-16
    n["points"]["top/top=0.2"]["currents"]["bot"][0] = -5e-16
    result = s2_compare.s2_1(o, n)
    assert result["threshold"] == pytest.approx(1e-14, rel=1e-9)
    assert result["e_max"] == pytest.approx(3e-7, rel=1e-3)
    assert result["where"] == {"label": "top/top=0.1", "contact": "top", "carrier": "In"}
    assert result["passed"] is True
    assert result["coverage"] == {"top": 1.0}
    assert result["excluded"] == ["eq"]


def test_s2_1_fails_above_the_tolerance():
    result = s2_compare.s2_1(_diode(), _diode(1 + 1e-5))
    assert result["e_max"] == pytest.approx(1e-5, rel=1e-3)
    assert result["passed"] is False


def test_s2_1_coverage_below_point_eight_fails_even_with_zero_error():
    o = _diode()
    four_of_five = _diode(drop=("top/top=0.5",))
    assert s2_compare.s2_1(o, four_of_five)["coverage"] == {"top": 0.8}
    assert s2_compare.s2_1(o, four_of_five)["passed"] is True  # 0.8은 경계: 통과
    three_of_five = _diode(drop=("top/top=0.5", "top/top=0.4"))
    result = s2_compare.s2_1(o, three_of_five)
    assert result["coverage"] == {"top": pytest.approx(0.6)}
    assert result["e_max"] == 0.0
    assert result["passed"] is False


def test_s2_1_nothing_compared_does_not_pass():
    only_eq = _side({"eq": _diode()["points"]["eq"]})
    result = s2_compare.s2_1(only_eq, only_eq)
    assert result["e_max"] is None
    assert result["passed"] is False


def test_s2_1_coverage_leaves_out_points_where_every_terminal_group_is_at_one_voltage():
    """MOS 묶음 [[drain, source, body], [gate]]: gate만 0.5 V인 점은 덮개 분모에서 빠지고, drain 0.1 V인 점은 들어간다."""
    zero = {"drain": 0.0, "source": 0.0, "body": 0.0}
    cur = {"drain": [1e-20, 0.0], "source": [-1e-20, 0.0]}

    def mos(*, with_drain_point):
        points = {
            "eq": _point("eq", {**zero, "gate": 0.0}, currents=cur),
            "gate/gate=0.5": _point("gate", {**zero, "gate": 0.5}, currents={"drain": [1e-9, 0.0], "source": [-1e-9, 0.0]}),
        }
        if with_drain_point:
            points["drain/drain=0.1"] = _point(
                "drain", {**zero, "drain": 0.1, "gate": 0.5}, currents={"drain": [1e-6, 0.0], "source": [-1e-6, 0.0]}
            )
        return _side(points, groups=(("drain", "source", "body"), ("gate",)))

    o = mos(with_drain_point=True)
    n = mos(with_drain_point=False)
    result = s2_compare.s2_1(o, n)
    assert result["excluded"] == ["eq", "gate/gate=0.5"]
    assert result["coverage"] == {"drain": 0.0}
    assert result["passed"] is False
    # N에도 drain 점이 있으면 gate 단계는 덮개 대상이 아니라서 통과한다.
    full = s2_compare.s2_1(o, mos(with_drain_point=True))
    assert full["coverage"] == {"drain": 1.0}
    assert full["passed"] is True


def test_bitwise_report_counts_equal_arrays_and_currents_and_names_the_first_difference():
    ones = np.ones(3)
    o = _side(
        {"a": _point("eq", {"top": 0.0}, potential={"r": ones}, electrons={"r": ones}, holes={"r": ones}, currents={"top": [1.0, 2.0]})},
        models={"r/node/A": ones, "r/node/B": ones, "r/node/C": ones, "r/node/D": ones},
    )
    n = _side(
        {
            "a": _point(
                "eq",
                {"top": 0.0},
                potential={"r": ones.copy()},
                electrons={"r": ones + np.array([0.0, 1e-12, 0.0])},
                holes={"r": ones.copy()},
                currents={"top": [1.0, 2.0 * (1 + 1e-9)]},
            )
        },
        models={"r/node/A": ones.copy(), "r/node/B": ones * (1 + 1e-3), "r/node/C": ones * 1.1, "r/node/E": ones},
    )
    report = s2_compare.bitwise_report(o, n)
    assert (report["n_equal"], report["n_total"]) == (3, 5)
    assert report["first_different"] == {"label": "a", "kind": "electrons", "name": "r"}
    assert [m["name"] for m in report["models_different"]] == ["r/node/C", "r/node/B"]
    assert report["models_different"][0]["max_rel"] == pytest.approx(0.1, rel=1e-9)
    assert report["models_only_o"] == ["r/node/D"]
    assert report["models_only_n"] == ["r/node/E"]
    by_name = {(a["kind"], a["name"]): a for a in report["arrays"]}
    assert by_name[("electrons", "r")]["bitwise"] is False
    assert by_name[("electrons", "r")]["max_abs"] == pytest.approx(1e-12, rel=1e-3)
    assert by_name[("electrons", "r")]["where"] == 1
    assert by_name[("potential", "r")]["bitwise"] is True
    assert set(by_name[("potential", "r")]) == {"label", "kind", "name", "bitwise", "max_abs", "max_rel", "where"}


def test_bitwise_report_of_identical_sides_has_no_difference():
    report = s2_compare.bitwise_report(_diode(), _diode())
    assert report["n_equal"] == report["n_total"] > 0
    assert report["first_different"] is None
    assert report["models_different"] == []


def test_side_file_round_trip_keeps_floats_and_arrays_exact(tmp_path):
    side = _diode()
    side["points"]["eq"]["potential"] = {"r": np.array([0.1, 1 / 3, -2.5e-17])}
    side["models"] = {"r/node/x": np.array([1e-7, 2e-7])}
    write_side(tmp_path / "side", side)
    back = read_side(tmp_path / "side")
    assert list(back["points"]) == list(side["points"])
    assert np.array_equal(back["points"]["eq"]["potential"]["r"], side["points"]["eq"]["potential"]["r"])
    assert back["points"]["top/top=0.1"]["currents"] == side["points"]["top/top=0.1"]["currents"]
    assert np.array_equal(back["models"]["r/node/x"], side["models"]["r/node/x"])
    assert back["groups"] == side["groups"]
    assert back["attempts"] == side["attempts"]
