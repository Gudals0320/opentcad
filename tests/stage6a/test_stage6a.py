"""6단계 a 시험(모두 slow): devsim_3dmos ieee 3D MOSFET(cubit01, --model bulk --no-hfs)을 O(devsim_3dmos newmodels)와
N(opentcad.physics)로 같은 드라이버(`s6a_drivers`)에서 돌려 S2-1…S2-4(docs/testing.md 2단계 표)를 보고, O 드라이버가 원본
스크립트 흐름과 같은지 충실도 고정본(`tests/data/stage6a_baseline/`, D-8)으로 확인한다.

- S2: full 경로(vd 0.1·0.2 V, vg −0.1 → 1.0 V), 세션에서 O·N을 한 번 차례로 돈다(`conftest.stage6a_pair`, 약 3시간).
  비교 전에 O·N의 방정식 대응(영역·접촉·계면별 방정식 이름)과 label마다 논리 바이어스가 같은지 단언한다.
  `-m slow -n 0 -k S2`로 돈다(할 일 7이 판정한다).
- 충실도: O short 경로(vd 0.1, vg −0.1 → 0.1 V) 대 고정본. 도핑 배열 상대차 ≤ 1e-15, 전류는 S2-1 방법 ≤ 1e-6,
  수렴한 label과 바이어스가 같다. `-m slow -n 0 -k fidelity`로 돈다(약 16분).
원본 소스가 없으면 건너뛰지 않고 실패한다(`conftest.dmos`).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
import s2_compare

pytestmark = pytest.mark.slow

BASELINE = Path(__file__).resolve().parents[1] / "data" / "stage6a_baseline"
TOL_DOPING = 1e-15  # 도핑 배열 상대차(pandas 대 numpy.loadtxt 읽기의 마지막 자리 차이만 허용)

# 원본 mos90의 방정식 배치: bulk 3방정식, 절연체 3영역 전위, gate 영역 없음, 접촉·계면은 아래(gate 영역은 방정식이 없다).
EXPECTED_STRUCTURE = {
    **{f"contact/{c}": ["ElectronContinuityEquation", "HoleContinuityEquation", "PotentialEquation"] for c in ("body", "drain", "source")},
    **{f"contact/{c}": ["PotentialEquation"] for c in ("drain_ox", "gate", "source_ox")},
    **{f"interface/{i}": ["PotentialEquation"] for i in ("bulk_oxide", "nitride0_oxide", "nitride1_oxide")},
    "region/bulk": ["ElectronContinuityEquation", "HoleContinuityEquation", "PotentialEquation"],
    **{f"region/{r}": ["PotentialEquation"] for r in ("nitride0", "nitride1", "oxide")},
}


def assert_same_biases(a: dict, b: dict) -> None:
    """두 기록에 함께 있는 label마다 논리 바이어스(모든 접촉)가 같다(N의 gate도 V_g + 0.6 전의 값)."""
    biases_b = {attempt["label"]: attempt["biases"] for attempt in b["attempts"]}
    common = [attempt for attempt in a["attempts"] if attempt["label"] in biases_b]
    assert common, "함께 있는 label이 없다"
    for attempt in common:
        assert attempt["biases"] == biases_b[attempt["label"]], attempt["label"]


@pytest.fixture(scope="module")
def pair(stage6a_pair) -> tuple[dict, dict]:
    o, n = stage6a_pair["O"], stage6a_pair["N"]
    assert o["structure"] == n["structure"] == EXPECTED_STRUCTURE
    assert_same_biases(o, n)
    return o, n


def test_S2_1_terminal_currents(pair):
    result = s2_compare.s2_1(*pair)
    print(f"\nS2-1 e_max={result['e_max']} at {result['where']} 비교한 값 {result['n_compared']}개, 문턱 {result['threshold']:.3e} A")
    print(f"S2-1 덮개 {result['coverage']} 제외한 열평형 같은 점 {result['excluded']}")
    assert result["e_max"] is not None, "비교된 전류 값이 하나도 없다"
    assert result["e_max"] <= s2_compare.TOL_S2_1, result["where"]
    assert result["passed"], result["coverage"]


def test_S2_2_potential(pair):
    result = s2_compare.s2_2(*pair)
    print(f"\nS2-2 max|Δψ|={result['value']:.3e} V at {result['where']} ({result['n_compared']}개 배열)")
    assert result["mismatch"] == []
    assert result["n_compared"] > 0
    assert result["value"] <= s2_compare.TOL_S2_2, result["where"]


def test_S2_3_carriers(pair):
    result = s2_compare.s2_3(*pair)
    print(f"\nS2-3 max|Δn|/n={result['value']:.3e} at {result['where']} ({result['n_compared']}개 배열)")
    assert result["mismatch"] == []
    assert result["n_compared"] > 0
    assert result["value"] <= s2_compare.TOL_S2_3, result["where"]


def test_S2_4_convergence(pair):
    result = s2_compare.s2_4(*pair)
    print(f"\nS2-4 O만 수렴 {result['missing']}, N만 수렴 {result['extra_n']}")
    assert result["passed"], result["missing"]


# 충실도(O 드라이버 대 원본 스크립트 고정본) --------------------------------------------------------------------


@pytest.fixture(scope="module")
def baseline() -> dict:
    return json.loads((BASELINE / "baseline.json").read_text(encoding="utf-8"))


def test_fidelity_doping_matches_original_tables(stage6a_o_short):
    """드라이버의 numpy 도핑이 원본 mos_create(pandas)의 Donors·Acceptors와 노드마다 상대 1e-15 안에서 같다(0은 정확히 0)."""
    with np.load(BASELINE / "doping.npz", allow_pickle=False) as npz:
        for name in ("Donors", "Acceptors"):
            original, ours = npz[name], stage6a_o_short["doping"][name]
            assert original.shape == ours.shape, name
            difference = np.abs(ours - original)
            assert np.all(difference <= TOL_DOPING * np.abs(original)), (name, float(difference.max()))


def test_fidelity_currents_match_original_flow(stage6a_o_short, baseline):
    """O short 경로의 시도 순서·label·바이어스가 원본 흐름과 같고, 점별 전류가 S2-1 방법으로 1e-6 안이다."""
    o = stage6a_o_short
    assert [a["label"] for a in o["attempts"]] == [a["label"] for a in baseline["attempts"]]
    assert_same_biases(baseline, o)
    assert all(a["converged"] for a in baseline["attempts"])
    assert s2_compare.s2_4(baseline, o)["passed"]
    result = s2_compare.s2_1(baseline, o)
    print(f"\n충실도 전류 e_max={result['e_max']} at {result['where']} 비교한 값 {result['n_compared']}개, 덮개 {result['coverage']}")
    assert result["e_max"] is not None and result["e_max"] <= s2_compare.TOL_S2_1, result["where"]
    assert result["passed"], result["coverage"]
