"""갇힌 전하 ΔV_th 해석식(fixed_charge.md 식 4–6)과 run.json 입력 변환·적용 조건. devsim 없음."""

import copy
import math

import pytest

from opentcad.verify.analytic import dvth_cylindrical, dvth_planar, premises, trap_inputs

Q, EPS0 = 1.6e-19, 8.85e-14
EPS_N, EPS_OX = 7.5 * EPS0, 3.9 * EPS0
NM = 1e-7
R_A, R_B, R_G = 30 * NM, 36 * NM, 44 * NM
CONC = -1e19


def _layers(r_a, r_b, r_g):
    return [(r_a, r_b, EPS_N), (r_b, r_g, EPS_OX)]


def _midpoint_cylindrical(conc, r_a, r_b, layers, r_g, steps=20000):
    """독립 중점 적분: -∫ Q_enc(r)/(2π ε(r) r) dr, Q_enc = ρ π (min(r, r_b)² - r_a²)."""
    edges = sorted({r_a, r_g, r_b} | {e for lo, hi, _ in layers for e in (lo, hi) if r_a < e < r_g})
    total = 0.0
    for lo, hi in zip(edges, edges[1:]):  # 층 경계와 r_b에서 구간을 나눠 불연속을 피한다
        eps = next(e for l_lo, l_hi, e in layers if l_lo <= 0.5 * (lo + hi) < l_hi)
        h = (hi - lo) / steps
        for k in range(steps):
            r = lo + (k + 0.5) * h
            total += Q * conc * math.pi * (min(r, r_b) ** 2 - r_a**2) / (2 * math.pi * eps * r) * h
    return -total


def test_closed_form_matches_midpoint_integral():
    layers = _layers(R_A, R_B, R_G)
    assert dvth_cylindrical(CONC, R_A, R_B, layers, R_G) == pytest.approx(
        _midpoint_cylindrical(CONC, R_A, R_B, layers, R_G), rel=1e-6
    )


def test_closed_form_matches_midpoint_with_box_across_layers():
    layers = [(R_A, R_B, EPS_N), (R_B, 40 * NM, EPS_OX), (40 * NM, R_G, EPS_N)]
    r_b = 38 * NM  # 전하 상자가 층 경계를 넘는다
    assert dvth_cylindrical(CONC, R_A, r_b, layers, R_G) == pytest.approx(
        _midpoint_cylindrical(CONC, R_A, r_b, layers, R_G), rel=1e-6
    )


def test_single_nitride_layer_matches_hand_formula():
    rho = Q * CONC
    expected = -rho / (2 * EPS_N) * ((R_B**2 - R_A**2) / 2 - R_A**2 * math.log(R_B / R_A))
    assert dvth_cylindrical(CONC, R_A, R_B, [(R_A, R_B, EPS_N)], R_B) == pytest.approx(expected, rel=1e-12)
    assert dvth_planar(CONC, 0.0, 6 * NM, [(0.0, 6 * NM, EPS_N)], 6 * NM) == pytest.approx(
        -rho * (6 * NM) ** 2 / (2 * EPS_N), rel=1e-12
    )


def test_two_layer_cylindrical_and_planar_match_eq5_eq6():
    rho = Q * CONC
    t_n, t_b = R_B - R_A, R_G - R_B
    eq5 = -rho / (2 * EPS_N) * ((R_B**2 - R_A**2) / 2 - R_A**2 * math.log(R_B / R_A)) - rho * (R_B**2 - R_A**2) / (
        2 * EPS_OX
    ) * math.log(R_G / R_B)
    eq6 = -rho * (t_n**2 / (2 * EPS_N) + t_n * t_b / EPS_OX)
    assert dvth_cylindrical(CONC, R_A, R_B, _layers(R_A, R_B, R_G), R_G) == pytest.approx(eq5, rel=1e-12)
    assert dvth_planar(CONC, 0.0, t_n, _layers(0.0, t_n, t_n + t_b), t_n + t_b) == pytest.approx(eq6, rel=1e-12)


def test_cylindrical_approaches_planar_as_core_radius_grows():
    t_n, t_b = R_B - R_A, R_G - R_B
    planar = dvth_planar(CONC, 0.0, t_n, _layers(0.0, t_n, t_n + t_b), t_n + t_b)
    diffs = []
    for r0 in (1e-4, 1e-3, 1e-2):
        a, b, g = r0, r0 + t_n, r0 + t_n + t_b
        diffs.append(abs(dvth_cylindrical(CONC, a, b, _layers(a, b, g), g) - planar) / abs(planar))
    assert diffs[0] > diffs[1] > diffs[2]
    assert diffs[2] < 1e-4


def _run_meta():
    """tiny-cyl 모양 run.json 발췌(길이 cm). 게이트가 짧아 Q1은 위반이다."""
    regions = [
        ("core", "SiO2", 0, 15),
        ("ch", "Si", 15, 25),
        ("tox", "SiO2", 25, 30),
        ("nit", "Si3N4", 30, 36),
        ("box", "SiO2", 36, 44),
    ]
    return {
        "device": {"semiconductor_region": "ch", "gate_region": "box"},
        "parameters": {m: {"eps_r": {"value": v}} for m, v in (("Si", 11.1), ("SiO2", 3.9), ("Si3N4", 7.5))},
        "structure": {
            "dimension": 2,
            "device": {"gate": "gate"},
            "regions": [{"name": n, "material": m, "x": [a * NM, b * NM], "y": [0.0, 200 * NM]} for n, m, a, b in regions],
            "charges": [{"region": "nit", "x": [30 * NM, 36 * NM], "y": [50 * NM, 150 * NM], "conc": CONC}],
            "contacts": [{"name": "gate", "type": "oxide", "x": 44 * NM, "y": [50 * NM, 150 * NM]}],
        },
    }


def test_trap_inputs_feed_the_closed_form():
    inputs = trap_inputs(_run_meta())
    assert "error" not in inputs
    args = (inputs["conc"], inputs["r_a"], inputs["r_b"], inputs["layers"], inputs["r_g"])
    expected_layers = [(25 * NM, 30 * NM, EPS_OX), (30 * NM, 36 * NM, EPS_N), (36 * NM, 44 * NM, EPS_OX)]
    assert [x for layer in inputs["layers"] for x in layer] == pytest.approx(
        [x for layer in expected_layers for x in layer], rel=1e-12
    )
    assert dvth_cylindrical(*args) == pytest.approx(dvth_cylindrical(CONC, R_A, R_B, _layers(R_A, R_B, R_G), R_G), rel=1e-12)


def _two_boxes(m):
    m["structure"]["charges"].append(dict(m["structure"]["charges"][0]))


def _short_box(m):
    m["structure"]["charges"][0]["y"] = [60 * NM, 150 * NM]


def _box_outside_stack(m):
    m["structure"]["charges"][0]["x"] = [20 * NM, 36 * NM]


def _horizontal_gate(m):
    m["structure"]["contacts"][0].update(x=[15 * NM, 25 * NM], y=0.0)


def _no_charge(m):
    m["structure"]["charges"][0]["conc"] = 0.0


@pytest.mark.parametrize(
    "break_it", [_two_boxes, _short_box, _box_outside_stack, _horizontal_gate, _no_charge]
)
def test_trap_inputs_reports_violated_premise(break_it):
    meta = copy.deepcopy(_run_meta())
    break_it(meta)
    assert set(trap_inputs(meta)) == {"error"}


def test_premises_lists_each_violation():
    inputs = trap_inputs(_run_meta())
    assert [p[:2] for p in premises(inputs, i_crit=(1e-7, 2e-7))] == ["Q1", "Q2"]
    long_gate = {**inputs, "gate_y": (0.0, 1e3 * (inputs["r_g"] - inputs["semi_top"]))}
    assert premises(long_gate, i_crit=(1e-7, 1e-7)) == []
    wide_charge = {**long_gate, "charge_y": (-1e-6, 1e-6)}
    assert [p[:2] for p in premises(wide_charge)] == ["Q3"]
