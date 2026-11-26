"""2단계 시험(docs/testing.md 2단계 표): DEVSIM 원본 예제를 O(원본 python_packages)와 N(opentcad.physics)로
같은 드라이버에서 돌려 S2-1…S2-4를 확인한다. 예제마다 O·N은 세션에서 한 번만 돈다(`conftest.stage2_pair`).

S2-1 단자 전류 상대차 ≤ 1e-6(덮개 ≥ 0.8), S2-2 전위 절대차 ≤ 1e-6 V, S2-3 운반자 농도 상대차 ≤ 1e-6,
S2-4 O가 수렴한 모든 점에서 N도 수렴. 각 시험은 값과 위치를 출력한다(`-s`로 본다).
네 예제 중 MOS 둘(gmsh_mos2d 한쪽 약 13 s, gmsh_mos2d_kla 한쪽 약 547 s)은 slow로 표시했다:
`-m slow -k "gmsh_mos2d and not kla"` 또는 `-m slow -k gmsh_mos2d_kla`로 나눠 돌린다.
환경 변수 OPENTCAD_S2_REPORT_DIR이 있으면 S2-2 시험이 `<dir>/<예제>-bitwise.json`(비트 같음 보고)을 쓴다.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest
import s2_compare
from _equiv import assert_same

EXAMPLES = [
    "diode_1d",
    "diode_2d",
    pytest.param("gmsh_mos2d", marks=pytest.mark.slow),
    pytest.param("gmsh_mos2d_kla", marks=pytest.mark.slow),
]

on_each_example = pytest.mark.parametrize("stage2_pair", EXAMPLES, indirect=True)

BITWISE_KEYS = {"n_equal", "n_total", "first_different", "arrays", "models_different", "models_only_o", "models_only_n"}


Q1_KEY = "contact/gate/equation/ElectronContinuityEquation"


@on_each_example
def test_assembly_matches_original(stage2_pair, request):
    """풀기 전에 만들어진 소자(모델 이름·값, 방정식 명령, 파라미터)가 O와 N에서 비트 단위로 같다.

    예외 하나(사람 결정 Q1): gmsh_mos2d_kla에서 gate 접촉의 전자 연속 방정식이다. 원본은 gate를 빼고
    body·drain·source에만 요소 접촉을 건다. N는 모든 ohmic 접촉에 건다. 어느 식인지 따로 단언하고 그 키만 뺄 나머지를
    비교한다(이 방정식의 다른 차이는 다른 키가 아니라 그 키 안에 있으므로 아래 단언이 정확히 잡는다).
    """
    o, n = dict(stage2_pair.assembly_o), dict(stage2_pair.assembly_n)
    if request.node.callspec.params["stage2_pair"] == "gmsh_mos2d_kla":
        assert (o[Q1_KEY]["edge_current_model"], o[Q1_KEY]["element_current_model"]) == ("ElectronCurrent", "")
        assert (n[Q1_KEY]["edge_current_model"], n[Q1_KEY]["element_current_model"]) == ("", "ElementElectronCurrent")
        for key in ("contact", "name", "node_model"):
            assert o[Q1_KEY][key] == n[Q1_KEY][key], key
        del o[Q1_KEY], n[Q1_KEY]
    assert_same(o, n)


@on_each_example
def test_S2_1_terminal_currents(stage2_pair):
    result = s2_compare.s2_1(stage2_pair.o, stage2_pair.n)
    print(f"\nS2-1 e_max={result['e_max']} at {result['where']} 비교한 값 {result['n_compared']}개, 문턱 {result['threshold']:.3e} A")
    print(f"S2-1 덮개 {result['coverage']} 제외한 열평형 같은 점 {result['excluded']}")
    assert result["e_max"] is not None, "비교된 전류 값이 하나도 없다"
    assert result["e_max"] <= s2_compare.TOL_S2_1, result["where"]
    assert all(c >= s2_compare.COVERAGE_MIN for c in result["coverage"].values()), result["coverage"]
    assert result["passed"]


@pytest.mark.slow
@pytest.mark.parametrize("stage2_pair", ["gmsh_mos2d_kla"], indirect=True)
def test_S2_1_kla_gate_electron_current_excluded(stage2_pair):
    """Q1 예외(gate 요소 접촉): N는 사람 결정 Q1로 gate 접촉에도 요소 전자 연속을 걸고, 원본 kla는 gate에 edge 전자 접촉식을 건다. 두 식의 gate 전자 전류는 모든 점에서 S2-1 문턱(1e6 x I_floor) 아래라
    비교에서 제외된다. 이 시험이 제외가 정당한지(문턱 위로 올라오면 다른 값처럼 판정된다) 확인한다."""
    o, n = stage2_pair.o, stage2_pair.n
    threshold = s2_compare.s2_1(o, n)["threshold"]
    largest = {"O": 0.0, "N": 0.0}
    for side, name in ((o, "O"), (n, "N")):
        for point in side["points"].values():
            if point["currents"] and "gate" in point["currents"]:
                largest[name] = max(largest[name], abs(point["currents"]["gate"][0]))
    print(f"\nQ1 예외(gate 요소 접촉) max|I_gate,n| O={largest['O']:.3e} A N={largest['N']:.3e} A, S2-1 문턱 {threshold:.3e} A")
    assert max(largest.values()) < threshold, "Q1 예외(gate 요소 접촉): gate 전자 전류가 문턱 위로 올라왔다"


@on_each_example
def test_S2_2_potential(stage2_pair, request):
    o, n = stage2_pair.o, stage2_pair.n
    result = s2_compare.s2_2(o, n)
    report = s2_compare.bitwise_report(o, n)
    print(f"\nS2-2 max|dpsi|={result['value']:.3e} V at {result['where']} 비교한 배열 {result['n_compared']}개")
    print(
        f"비트 같음: {report['n_equal']}/{report['n_total']}, 처음 다른 곳 {report['first_different']}, "
        f"값이 다른 모델 {len(report['models_different'])}개, O에만 {report['models_only_o']}, N에만 {report['models_only_n']}"
    )
    for model in report["models_different"][:5]:
        print(f"  다른 모델 {model}")
    report_dir = os.environ.get("OPENTCAD_S2_REPORT_DIR")
    if report_dir:
        path = Path(report_dir) / f"{request.node.callspec.params['stage2_pair']}-bitwise.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(report, indent=1), encoding="utf-8")
        assert set(json.loads(path.read_text(encoding="utf-8"))) == BITWISE_KEYS
    assert result["n_compared"] > 0
    assert not result["mismatch"], result["mismatch"]
    assert result["value"] <= s2_compare.TOL_S2_2, result["where"]


@on_each_example
def test_S2_3_carriers(stage2_pair):
    result = s2_compare.s2_3(stage2_pair.o, stage2_pair.n)
    print(f"\nS2-3 max rel={result['value']:.3e} at {result['where']} 비교한 배열 {result['n_compared']}개")
    assert result["n_compared"] > 0
    assert not result["mismatch"], result["mismatch"]
    assert result["value"] <= s2_compare.TOL_S2_3, result["where"]


@on_each_example
def test_S2_4_convergence(stage2_pair):
    result = s2_compare.s2_4(stage2_pair.o, stage2_pair.n)
    converged_o = sum(a["converged"] for a in stage2_pair.o["attempts"])
    print(f"\nS2-4 O 수렴 {converged_o}/{len(stage2_pair.o['attempts'])}, 빠진 점 {result['missing']}, N만 수렴 {result['extra_n']}")
    assert converged_o > 0
    assert result["passed"], result["missing"]
