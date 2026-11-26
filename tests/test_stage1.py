"""1단계 통합 시험 S1-1…S1-8: 기준 소자 examples/diode1d.yaml을 ``sim run``으로 풀고(세션 fixture ``stage1_run``)
결과 파일을 읽어 카드 함수를 다시 불러 판정한다. 정의와 허용치의 정본은 docs/testing.md 1단계 판정 표다.

시험마다 (1) 카드를 다시 계산해 passed True와 value <= limit, (2) verify.json에 쓰인 같은 카드 값과 상대 1e-12 일치,
(3) 그 판정만의 추가 단언을 본다.
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from opentcad.results import load_run
from opentcad.verify import cards, compare_currents, zero_bias_points

REGION = "si"
UM = 1e-4


@pytest.fixture(scope="module")
def d(stage1_run):
    return load_run(stage1_run.path)


@pytest.fixture(scope="module")
def r(d):
    return d.child("ref")


@pytest.fixture(scope="module")
def f(d):
    return d.child("ref-fine")


@pytest.fixture(scope="module")
def saved(stage1_run):
    doc = json.loads((stage1_run.path / "verify.json").read_text(encoding="utf-8"))
    return {c["id"]: c for c in doc["cards"]}


def assert_card(card, saved, card_id):
    """다시 계산한 카드가 통과하고 허용 안이며 verify.json의 카드와 같다."""
    assert card.id == card_id
    assert card.passed is True, card.details
    assert card.value is not None and card.value <= card.limit
    on_disk = saved[card_id]
    assert on_disk["passed"] is True
    assert card.value == pytest.approx(on_disk["value"], rel=1e-12)
    assert card.limit == on_disk["limit"]


def test_S1_1_equilibrium_potential(d, r, saved):
    card = cards.card_s1_1(d, r)
    assert_card(card, saved, "S1-1")
    psi = d.fields("forward", 0).node[REGION]["Potential"]
    assert psi[0] == pytest.approx(-0.417252, abs=2e-6)
    assert psi[-1] == pytest.approx(0.417252, abs=2e-6)
    assert d.mesh.regions[REGION].coords[-1, 0] == pytest.approx(1 * UM, rel=1e-12)


def test_S1_2_contact_potential(d, r, saved):
    card = cards.card_s1_2(d, r)
    assert_card(card, saved, "S1-2")
    assert card.limit == 1e-6
    assert card.details["ref_value"] == pytest.approx(saved["S1-2"]["details"]["ref_value"], rel=1e-12)


def test_S1_3_iv_vs_reference(d, r, saved):
    card = cards.card_s1_3(d, r)
    assert_card(card, saved, "S1-3")
    cmp = compare_currents(r, d)
    for decl, planned in zip(d.meta["sweeps"], (17, 21), strict=True):
        entry = cmp.per_sweep[decl["name"]]
        assert decl["n_requested"] == planned
        # 덮개 100%: 열평형 점을 뺀 격자(16, 20)를 모두 비교했다.
        assert len(entry["compared"]) == planned - 1
        assert entry["missing"] == []
        zeros = zero_bias_points(d.sweeps[decl["name"]])
        assert all(k in zeros for k, _ in entry["excluded"])


# testing.md 1단계 기준값 표(V_anode V -> I_anode A/cm^2, DEVSIM extended).
REFERENCE_VALUES = {
    "forward": {0.05: 1.1778e-8, 0.2: 4.6143e-7, 0.4: 3.0365e-4, 0.6: 6.2211e-1, 0.8: 9.4038e2},
    "reverse": {-0.1: -9.5888e-9, -1.0: -5.9334e-8, -2.0: -1.0108e-7},
}


def test_S1_3_reference_values(d):
    """카드 S1-3은 testing.md 정의 그대로 두고, 기준값 표와의 비교는 여기서만 한다(상수를 같게 틀려도 걸리게)."""
    for name, table in REFERENCE_VALUES.items():
        sweep = d.sweeps[name]
        for bias, expected in table.items():
            rows = np.flatnonzero(np.abs(sweep.columns["V_anode"] - bias) <= 1e-9)
            assert len(rows) == 1, (name, bias)
            assert sweep.columns["I_anode"][rows[0]] == pytest.approx(expected, rel=1e-4), (name, bias)


def test_S1_4_kirchhoff(d, r, saved):
    card = cards.card_s1_4(d, r)
    assert_card(card, saved, "S1-4")
    assert d.meta["current_method"] == "contact_current"
    assert card.details["n_points"] == 16 + 20


def test_S1_5_equilibrium_current(d, r, saved):
    card = cards.card_s1_5(d, r)
    assert_card(card, saved, "S1-5")
    assert card.limit == 9.6e-12
    assert card.details["i_min"] == 9.6e-9


def test_S1_6_mesh_refinement(d, f, saved):
    card = cards.card_s1_6(d, f)
    assert_card(card, saved, "S1-6")
    x_d = d.mesh.regions[REGION].coords[:, 0]
    x_f = f.mesh.regions[REGION].coords[:, 0]
    assert len(x_f) == 1025
    assert np.array_equal(x_f[::4], x_d)


def test_S1_7_short_diode(d, saved):
    card = cards.card_s1_7(d)
    assert_card(card, saved, "S1-7")
    ratios = card.details["ratio"]
    assert len(ratios) == 5
    # testing-basis.md 잔 값. 항목은 스윕 순서(순방향, 바이어스 오름차순)로 들어 있다.
    expected = {"+0.45": 1.024, "+0.5": 1.006, "+0.55": 0.998, "+0.6": 0.994, "+0.65": 0.990}
    for (key, ratio), (bias, value) in zip(ratios.items(), expected.items(), strict=True):
        assert f"({bias} V)" in key
        assert ratio == pytest.approx(value, abs=0.003), key


def test_S1_8_same_nodes(d, r, saved):
    card = cards.card_s1_8(d, r)
    assert_card(card, saved, "S1-8")
    assert card.details["dpsi_max"] <= card.details["dpsi_limit"] == 1e-6
    ref_region, region = r.mesh.regions[REGION], d.mesh.regions[REGION]
    assert np.array_equal(ref_region.coords[:, 0], region.coords[:, 0])
    assert np.array_equal(ref_region.static["NetDoping"], region.static["NetDoping"])


def test_stage1_files(stage1_run, d, f):
    assert stage1_run.exit_code == 0
    assert d.meta["status"] == "ok"
    assert {c["label"] for c in d.meta["children"]} == {"ref", "ref-fine"}
    assert len(d.sweeps["forward"].columns["point"]) == 17
    assert len(d.sweeps["reverse"].columns["point"]) == 21
    assert len(f.mesh.regions[REGION].coords) == 1025
    for name in ("report.html", "verify.json", "engine.log", "run.json"):
        assert (stage1_run.path / name).is_file(), name
