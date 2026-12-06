"""셀 패턴(pattern)·읽기 대조(read_check) 배치: 목록 검사와 batch-extract 값(계획 mc-m3 할 일 6). devsim을 부르지 않는다.

목록 시험은 생성기(`multicell.patterns`)가 쓴 읽기·스윕 자식을 쓴다. 추출 기대값은 합성 V_th 입력(`_pattern_synth`)에서
multicell/string.md 식 S10a·S10b와 `statistics`·`numpy.percentile`로 따로 계산한다.
"""

from __future__ import annotations

import dataclasses
import json
import math
import os
import re
import statistics
from pathlib import Path

import numpy as np
import pytest
import yaml
from _pattern_synth import AT_FAILED, FAILED, STATES, label, make_batch, read_structure, sweep_structure

from opentcad import batch, cli
from opentcad.multicell.patterns import codes, pattern_rule, write_pattern_batch
from opentcad.multicell.string import MACARONI, StringRule, string_yaml
from opentcad.results.batch_pattern import (
    PATTERN_KIND,
    extract_pattern,
    summary_stats,
    write_pattern_extraction,
)
from opentcad.results.batch_read_check import READ_CHECK_KIND, extract_read_check
from opentcad.results.extraction import critical_current
from opentcad.structure import PatternEntry, ReadCheckEntry, StructureError, load_batch
from opentcad.structure.batch import PATTERN_CONFLICT, READ_CHECK_CONFLICT, READ_CHILD_REJECT
from opentcad.structure.geometry import cell_geometry

CODES = codes(3, 2)
P = {code: f"string3-s30-read-{code}" for code in CODES}  # 읽기 자식 구조 이름(레이블은 `.read`)
NOT_READ = "읽기(read) solve 자식이 아니다"

# --- 목록 검사 -------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def pool(tmp_path_factory) -> Path:
    """생성기 자식 YAML 모음: 패턴 8개와 목록 거부용 변형(이름은 파일 줄기)."""
    out = tmp_path_factory.mktemp("pool")
    write_pattern_batch(out, MACARONI, CODES, STATES, name="pattern")
    extra = {
        "part": (MACARONI, pattern_rule(MACARONI, "000", STATES, order=(0, 1), name="part")),
        "other-state": (MACARONI, pattern_rule(MACARONI, "010", (0.0, -5e18), name="other-state")),
        "s60": (dataclasses.replace(MACARONI, spacing=60.0), pattern_rule(MACARONI, "000", STATES, name="s60")),
        "dup": (MACARONI, pattern_rule(MACARONI, "001", STATES, name="dup")),
        "rev": (MACARONI, pattern_rule(MACARONI, "000", STATES, order=(2, 0, 1), name="rev")),
        "sw0": (MACARONI, StringRule(3, (0.0, 0.0, 0.0), 0, name="sw0")),
        "sw2": (MACARONI, StringRule(3, (0.0, 0.0, 0.0), 2, name="sw2")),
        "sw0-p": (MACARONI, StringRule(3, (0.0, 0.0, STATES[1]), 0, name="sw0-p")),
        "vread-000": (MACARONI, pattern_rule(MACARONI, "000", STATES, name="vread-000", at=(0.59, 0.69))),
        "vread-001": (MACARONI, pattern_rule(MACARONI, "001", STATES, name="vread-001", at=(0.59, 0.69))),
        "vread-001-other": (MACARONI, pattern_rule(MACARONI, "001", STATES, name="vread-001-other", at=(0.59, 0.79))),
    }
    for name, (t, r) in extra.items():
        (out / f"{name}.yaml").write_text(string_yaml(t, r), encoding="utf-8")
    return out


def _list(tmp_path: Path, pool: Path, names: list[str], keys: dict) -> Path:
    children = [os.path.relpath(pool / f"{n}.yaml", tmp_path).replace("\\", "/") for n in names]
    path = tmp_path / "list.yaml"
    path.write_text(yaml.safe_dump({"batch_version": 1, "name": "t", "children": children, **keys}, sort_keys=False),
                    encoding="utf-8")
    return path


PATTERN = {"pattern": {"states": list(STATES)}}
AT_DIFFERS = "읽기 at이 첫 자식과 다르다"
ALL = [P[c] for c in CODES]
R000, SW0 = f"{P['000']}.read", "sw0.idvg"


def _rc(sweep=(), order=()) -> dict:
    return {"read_check": {"sweep": [{"read": a, "sweep": b} for a, b in sweep], "order": [list(p) for p in order]}}


REJECTIONS = [
    ([P["000"]], {**PATTERN, "interference": {"pairs": [{"reference": R000, "charged": R000}]}}, "pattern", PATTERN_CONFLICT),
    ([P["000"], "sw0"], {**_rc([(R000, SW0)]), "trap": {"pairs": [{"reference": SW0, "charged": SW0}]}}, "read_check",
     READ_CHECK_CONFLICT),
    ([P["000"]], {"pattern": {"states": [0.0, 0.0]}}, "pattern.states", "서로 다른 conc 둘 이상"),
    ([P["000"], "sw0"], PATTERN, "pattern.children.1", NOT_READ),
    ([P["000"], "part"], PATTERN, "pattern.children.1", "WL 3개, 읽기 2개"),
    ([P["000"], "other-state"], PATTERN, "pattern.children.1", "WL 'wl1' conc -5e+18가 states에 없다"),
    ([P["000"], "s60"], PATTERN, "pattern.children.1", "첫 자식과 charges conc·name·solve·device.gate 밖에서 다르다: mesh"),
    ([P["001"], "dup"], PATTERN, "pattern.children.1", f"패턴 '001'이 '{P['001']}.read'과 겹친다"),
    ([P["000"]], {"read_check": {}}, "read_check", "sweep이나 order가 하나 이상 필요하다"),
    ([P["000"], "sw0"], _rc([("nothere", SW0)]), "read_check.sweep.0.read", "없는 자식 레이블이다: 'nothere'"),
    ([P["000"], "sw0"], _rc([(SW0, SW0)]), "read_check.sweep.0.read", NOT_READ),
    ([P["000"], "sw0"], _rc([(R000, R000)]), "read_check.sweep.0.sweep", "MOSFET gate 스윕 하나여야 한다"),
    (["part", "sw2"], _rc([("part.read", "sw2.idvg")]), "read_check.sweep.0", "스윕 gate 'wl2'이 읽기 cells에 없다"),
    ([P["000"], "sw0-p"], _rc([(R000, "sw0-p.idvg")]), "read_check.sweep.0", "두 자식 구조가 다르다: charges.2.conc"),
    ([P["000"], "sw0"], _rc(order=[(R000, SW0)]), "read_check.order.0", NOT_READ),
    ([P["000"], "part"], _rc(order=[(R000, "part.read")]), "read_check.order.0", "읽기 cells 집합이 다르다"),
    ([P["000"], P["001"]], _rc(order=[(R000, f"{P['001']}.read")]), "read_check.order.0", "두 자식 구조가 다르다: charges.2.conc"),
    ([P["000"]], {"pattern": {"states": list(STATES), "extra": 1}}, "pattern", "모르는 키"),
    (["vread-000", "vread-001-other"], PATTERN, "pattern.children.1", AT_DIFFERS),
    (["vread-000", P["001"]], PATTERN, "pattern.children.1", AT_DIFFERS),
    ([P["000"], "vread-001"], PATTERN, "pattern.children.1", AT_DIFFERS),
]


@pytest.mark.parametrize(("names", "keys", "loc", "word"), REJECTIONS)
def test_pattern_read_check_list_rejected(tmp_path, pool, names, keys, loc, word):
    with pytest.raises(StructureError) as e:
        load_batch(_list(tmp_path, pool, names, keys))
    issues = [(i.loc, i.message) for i in e.value.issues]
    assert any(l == loc and word in m for l, m in issues), issues


def test_pattern_list_accepted_and_summarized(tmp_path, pool, capsys):
    path = _list(tmp_path, pool, ALL, {"pattern": {"states": list(STATES), "judge": True}})
    spec = load_batch(path)
    assert spec.pattern == PatternEntry(STATES, True) and spec.read_check is None
    assert cli.main(["check", str(path)]) == 0
    assert "  pattern: 상태 2(0, -1e+19), 읽기 자식 8, judge" in capsys.readouterr().out.splitlines()


def test_pattern_list_with_same_at_accepted(tmp_path, pool):
    assert load_batch(_list(tmp_path, pool, ["vread-000", "vread-001"], PATTERN)).pattern == PatternEntry(STATES)


def test_read_check_list_accepted_and_summarized(tmp_path, pool, capsys):
    keys = _rc([(R000, SW0)], [(R000, "rev.read")])
    path = _list(tmp_path, pool, [P["000"], "sw0", "rev"], keys)
    assert load_batch(path).read_check == ReadCheckEntry(((R000, SW0),), ((R000, "rev.read"),))
    assert cli.main(["check", str(path)]) == 0
    assert "  read_check: 스윕 대조 1, 차례 대조 1" in capsys.readouterr().out.splitlines()


def test_pattern_with_interference_rejected_by_sim_check(tmp_path, pool, capsys):
    path = _list(tmp_path, pool, [P["000"]], REJECTIONS[0][1])
    assert cli.main(["check", str(path)]) == 1
    assert f"{path}: pattern: {PATTERN_CONFLICT}" in capsys.readouterr().err


def test_run_batch_rejects_read_children_without_keys(tmp_path, pool):
    spec = load_batch(_list(tmp_path, pool, [P["000"]], _rc(order=[(R000, R000)])))
    with pytest.raises(ValueError, match=re.escape(READ_CHILD_REJECT)):
        batch.run_batch(spec.children, tmp_path / "out", name="t")
    with pytest.raises(ValueError, match=re.escape(PATTERN_CONFLICT)):
        batch.run_batch(spec.children, tmp_path / "out", name="t", pattern=PatternEntry(STATES), read_check=spec.read_check)
    assert not (tmp_path / "out").exists()


# --- batch-extract: pattern ------------------------------------------------------------------


def _vth(code: str, k: int) -> float:
    """합성 셀 V_th: 상태 수준 + 끝 셀 프린지 + 이웃 간섭(source 쪽이 조금 크다) + 이웃 둘의 비선형 몫(중첩 잔차)."""
    d = [int(c) for c in code]
    near = [j for j in (k - 1, k + 1) if 0 <= j < len(d)]
    return ((-0.49, 1.643)[d[k]] + (0.1 if len(near) == 1 else 0.0) + 1e-3 * k
            + sum(d[j] * (0.0154 if j < k else 0.0149) for j in near) + 4e-5 * sum(d[j] for j in range(len(d)) if j != k) ** 2)


VTH = {code: [_vth(code, k) for k in range(3)] for code in CODES}
BLOCK = {"pattern": {"states": list(STATES), "judge": False}}


def _children(vth: dict[str, list[float | None]]) -> list:
    return [(read_structure(code), {f"wl{k}": v for k, v in enumerate(values)}) for code, values in vth.items()]


@pytest.fixture(scope="module")
def doc(tmp_path_factory):
    return extract_pattern(make_batch(tmp_path_factory.mktemp("pattern"), _children(VTH), BLOCK))


def _ref(code: str, k: int) -> str:
    return "".join(c if j == k else "0" for j, c in enumerate(code))


def _dvth(vth: dict, code: str, k: int) -> float:
    return vth[code][k] - vth[_ref(code, k)][k]


def _expected_stats(values: list[float]) -> dict:
    ordered = sorted(values)
    pct = {f"p{p:02d}": pytest.approx(float(np.percentile(ordered, p, method="linear")), rel=1e-12, abs=1e-15)
           for p in (5, 25, 50, 75, 95)}
    return {"count": len(values), "n_missing": 0, "min": min(values), "max": max(values),
            "mean": pytest.approx(statistics.fmean(values), rel=1e-12, abs=1e-15),
            "std": pytest.approx(statistics.stdev(values), rel=1e-9, abs=1e-15) if len(values) > 1 else None, **pct}


def test_extract_pattern_children(doc):
    assert (doc["kind"], doc["states"], doc["cells"]) == (PATTERN_KIND, list(STATES), ["wl0", "wl1", "wl2"])
    assert [(row["label"], row["code"]) for row in doc["children"]] == [(f"{P[c]}.read", c) for c in CODES]
    for row in doc["children"]:
        code = row["code"]
        assert row["vth"] == VTH[code] and row["n_points"] == [4, 4, 4] and row["errors"] == []
        assert row["dvth"] == pytest.approx([_dvth(VTH, code, k) for k in range(3)], abs=1e-12)
    assert doc["errors"] == []


def test_extract_pattern_positions_and_states(doc):
    for k, position in enumerate(doc["positions"]):
        assert position["cell"] == f"wl{k}"
        for s in ("0", "1"):
            same = [c for c in CODES if c[k] == s]
            assert position["vth"][s] == _expected_stats([VTH[c][k] for c in same])
            assert position["dvth"][s] == _expected_stats([_dvth(VTH, c, k) for c in same])
    for s in ("0", "1"):
        assert doc["states_summary"]["vth"][s] == _expected_stats([VTH[c][k] for c in CODES for k in range(3) if c[k] == s])


def test_extract_pattern_margin(doc):
    def margin(low: list[float], high: list[float]) -> dict:
        return {"low": 0, "high": 1, "max_low": max(low), "min_high": min(high), "margin": pytest.approx(min(high) - max(low)),
                "v_read": pytest.approx((min(high) + max(low)) / 2), "complete": True}

    for k, row in enumerate(doc["margin"]["positions"]):
        assert row["cell"] == f"wl{k}"
        assert row["pairs"] == [margin([VTH[c][k] for c in CODES if c[k] == "0"], [VTH[c][k] for c in CODES if c[k] == "1"])]
    every = [(c, k) for c in CODES for k in range(3)]
    assert doc["margin"]["all"] == [margin([VTH[c][k] for c, k in every if c[k] == "0"], [VTH[c][k] for c, k in every if c[k] == "1"])]


def test_extract_pattern_mirror_and_superposition(doc):
    diffs = [VTH[c][k] - VTH[c[::-1]][2 - k] for c in ("001", "011") for k in range(3)]
    assert doc["mirror"] == {"pairs": 2, "diff": _expected_stats(diffs)}
    # 셀 k 말고 지움이 아닌 셀이 둘 이상: (011, 0), (101, 1), (110, 2), (111, 0..2)
    cases = [("011", 0), ("101", 1), ("110", 2), ("111", 0), ("111", 1), ("111", 2)]
    residuals = []
    for code, k in cases:
        singles = ["".join(d if i in (j, k) else "0" for i, d in enumerate(code)) for j in range(3) if j != k and code[j] != "0"]
        residuals.append(_dvth(VTH, code, k) - sum(_dvth(VTH, q, k) for q in singles))
    assert doc["superposition"] == {"count": len(cases), "residual": _expected_stats(residuals)}


def test_extract_pattern_missing_reference_and_failed_cell(tmp_path):
    vth = {code: list(values) for code, values in VTH.items() if code != "010"}
    vth["011"][1] = None
    out = extract_pattern(make_batch(tmp_path, _children(vth), BLOCK))
    rows = {row["code"]: row for row in out["children"]}
    assert rows["011"]["vth"][1] is None and rows["011"]["i_crit"][1] is None and rows["011"]["n_points"][1] is None
    assert f"{P['011']}.read wl1: {FAILED}: {FAILED}" in rows["011"]["errors"]
    assert rows["111"]["dvth"][1] is None
    assert f"{P['111']}.read wl1: 기준 패턴 010 없음" in rows["111"]["errors"]
    assert out["positions"][1]["vth"]["1"]["n_missing"] == 1
    assert out["margin"]["positions"][1]["pairs"][0]["complete"] is False
    assert out["margin"]["positions"][0]["pairs"][0]["complete"] is True


def test_extract_pattern_independent_of_child_order(tmp_path, doc):
    reordered = extract_pattern(make_batch(tmp_path, _children(dict(reversed(VTH.items()))), BLOCK))
    assert [row["code"] for row in reordered["children"]] == CODES[::-1]
    for key in ("positions", "states_summary", "margin", "mirror", "superposition"):
        assert json.dumps(reordered[key]).encode() == json.dumps(doc[key]).encode()


def test_summary_stats_permutation_and_empty():
    values = [0.3, -1.2, None, 2.5, 0.3, 1e-3]
    assert summary_stats(values) == summary_stats(values[::-1]) == summary_stats(values[2:] + values[:2])
    assert summary_stats(values)["n_missing"] == 1
    empty = summary_stats([None])
    assert (empty["count"], empty["n_missing"], empty["mean"], empty["std"], empty["p50"]) == (0, 1, None, None, None)
    assert summary_stats([1.0])["std"] is None


def test_write_pattern_extraction(tmp_path):
    batch_dir = make_batch(tmp_path, _children({"000": VTH["000"], "100": VTH["100"]}), BLOCK)
    path = write_pattern_extraction(batch_dir)
    assert json.loads(path.read_text(encoding="utf-8")) == extract_pattern(batch_dir)


# --- batch-extract: pattern vread(V_read 전류, 식 S11) -------------------------------------------

AT = (0.69, 1.7)  # 1.7 V는 P 셀 일부의 V_th보다 높아 꺼짐 판별 수가 n_high보다 작다
SWING = 0.1  # 합성 전류의 지수 기울기(V): I = I_crit·exp((V − V_th)/SWING)라 I ≥ I_crit ⇔ V_th ≤ V(식 S11b)


def _i_crit(code: str) -> list[float]:
    """셀 I_crit(정전류법 문턱, 셀 L·W에서)."""
    s = read_structure(code)
    return [critical_current(g.L, g.W) for g in (cell_geometry(s, f"wl{k}") for k in range(3))]


def _currents(vth: dict[str, list[float]]) -> dict[str, list[list[float]]]:
    return {code: [[ic * math.exp((v - vth[code][k]) / SWING) for v in AT] for k, ic in enumerate(_i_crit(code))]
            for code in vth}


def _vread_children(vth: dict, currents: dict, at=AT) -> list:
    return [(read_structure(code, at=at), {f"wl{k}": v for k, v in enumerate(vth[code])},
             {f"wl{k}": currents[code][k] for k in range(3)}) for code in vth]


@pytest.fixture(scope="module")
def vread_case(tmp_path_factory):
    currents = _currents(VTH)
    return currents, extract_pattern(make_batch(tmp_path_factory.mktemp("vread"), _vread_children(VTH, currents), BLOCK))


def _state_currents(currents: dict, j: int, s: str, positions) -> list[float]:
    return [currents[c][k][j] for c in CODES for k in positions if c[k] == s]


def test_extract_pattern_vread(vread_case):
    currents, out = vread_case
    vread = out["vread"]
    assert (vread["at"], vread["unit"], out["errors"]) == (list(AT), "A", [])
    assert [row["i_read"] for row in out["children"]] == [currents[c] for c in CODES]
    for k, position in enumerate(vread["positions"]):
        assert position["cell"] == f"wl{k}"
        for s in ("0", "1"):
            assert position["i"][s] == [_expected_stats(_state_currents(currents, j, s, [k])) for j in range(len(AT))]
    for s in ("0", "1"):
        assert vread["states_summary"][s] == [_expected_stats(_state_currents(currents, j, s, range(3))) for j in range(len(AT))]
    expected = []
    for j, v in enumerate(AT):
        low, high = _state_currents(currents, j, "0", range(3)), _state_currents(currents, j, "1", range(3))
        on = sum(1 for c in CODES for k in range(3) if c[k] == "0" and VTH[c][k] <= v)  # 식 S11b: V_th ≤ V_read
        off = sum(1 for c in CODES for k in range(3) if c[k] == "1" and not VTH[c][k] <= v)
        expected.append({"at": v, "low": 0, "high": 1, "min_low": min(low), "max_high": max(high), "ratio": min(low) / max(high),
                         "n_low": len(low), "n_low_on": on, "n_high": len(high), "n_high_off": off})
    assert vread["pairs"] == expected
    assert [p["n_high_off"] < p["n_high"] for p in vread["pairs"]] == [False, True]  # 1.7 V에서 켜진 P 셀이 있다


def test_extract_pattern_vread_independent_of_child_order(tmp_path, vread_case):
    currents, out = vread_case
    reordered = extract_pattern(make_batch(tmp_path, _vread_children(dict(reversed(VTH.items())), currents), BLOCK))
    assert json.dumps(reordered["vread"]).encode() == json.dumps(out["vread"]).encode()


def test_extract_pattern_without_at_has_no_vread_keys(doc):
    assert "vread" not in doc and all("i_read" not in row for row in doc["children"])


def test_extract_pattern_vread_nonpositive_and_missing_currents(tmp_path, vread_case):
    currents = {code: [list(values) for values in rows] for code, rows in vread_case[0].items()}
    for code in CODES:
        for k in range(3):
            if code[k] == "1":
                currents[code][k][0] = 0.0  # 0.69 V: P 셀 전류 0 → max_high 0
                currents[code][k][1] = -abs(currents[code][k][1])  # 1.7 V: 음수 → max_high < 0
    currents["000"][1][0] = None  # 닿지 못한 V_read
    batch_dir = make_batch(tmp_path, _vread_children(VTH, currents), BLOCK)
    out = extract_pattern(batch_dir)
    assert [(p["max_high"] is not None, p["ratio"]) for p in out["vread"]["pairs"]] == [(True, None), (True, None)]
    rows = {row["code"]: row for row in out["children"]}
    assert rows["000"]["i_read"][1][0] is None
    assert f"{rows['000']['label']} wl1 V_read {AT[0]:g} V: {AT_FAILED}" in rows["000"]["errors"]
    assert out["vread"]["positions"][1]["i"]["0"][0]["n_missing"] == 1
    json.loads(write_pattern_extraction(batch_dir).read_text(encoding="utf-8"))  # allow_nan=False로 써진다
    assert "NaN" not in json.dumps(out, allow_nan=False) and "Infinity" not in json.dumps(out, allow_nan=False)


def test_extract_pattern_vread_failed_cell_is_null(tmp_path, vread_case):
    vth = {code: list(values) for code, values in VTH.items()}
    vth["011"][1] = None
    out = extract_pattern(make_batch(tmp_path, _vread_children(vth, vread_case[0]), BLOCK))
    row = next(row for row in out["children"] if row["code"] == "011")
    assert row["i_read"][1] == [None, None] and row["i_read"][0] == vread_case[0]["011"][0]
    assert row["label"] == "string3-s30-vread-011.read"  # at이 있으면 생성기 이름이 vread다(multicell/string.md 식 S11)
    assert f"{row['label']} wl1 V_read {AT[1]:g} V: skipped" in row["errors"]


def test_extract_pattern_child_with_other_at_has_null_i_read(tmp_path, vread_case):
    currents = vread_case[0]
    children = _vread_children(VTH, currents)
    other = (0.5, 1.5)
    children[3] = (read_structure(CODES[3], at=other), children[3][1], children[3][2])
    children[5] = (read_structure(CODES[5]), children[5][1])  # at 없는 자식
    out = extract_pattern(make_batch(tmp_path, children, BLOCK))
    assert out["vread"]["at"] == list(AT)
    rows = out["children"]
    assert rows[3]["i_read"] is None and rows[5]["i_read"] is None
    assert [len([e for e in r["errors"] if e.startswith(f"{r['label']}: 읽기 at이 ")]) for r in rows] == [
        1 if i in (3, 5) else 0 for i in range(len(rows))]
    assert out["vread"]["pairs"][0]["n_low"] + out["vread"]["pairs"][0]["n_high"] == 3 * (len(CODES) - 2)


# --- batch-extract: read_check, 배치 자식 줄 ---------------------------------------------------


def test_extract_read_check(tmp_path):
    read, rev = read_structure("000"), read_structure("000", order=(2, 0, 1), name="rev")
    v_read, v_rev = {"wl0": 0.11, "wl1": 0.02, "wl2": 0.13}, {"wl0": 0.1102, "wl1": 0.0197, "wl2": 0.1305}
    sweep = sweep_structure("000", 1)
    block = {"read_check": {"sweep": [{"read": label(read), "sweep": label(sweep)}], "order": [[label(read), label(rev)]]}}
    out = extract_read_check(make_batch(tmp_path, [(read, v_read), (rev, v_rev), (sweep, 0.021)], block))
    assert out["kind"] == READ_CHECK_KIND and out["errors"] == []
    (row,) = out["sweep"]
    assert (row["cell"], row["vth_read"], row["vth_sweep"]) == ("wl1", 0.02, 0.021)
    assert row["diff"] == pytest.approx(0.02 - 0.021, abs=1e-15)
    (order,) = out["order"]
    assert order["cells"] == ["wl0", "wl1", "wl2"]
    assert (order["vth_a"], order["vth_b"]) == ([0.11, 0.02, 0.13], [0.1102, 0.0197, 0.1305])
    assert order["max_abs_diff"] == pytest.approx(max(abs(v_read[c] - v_rev[c]) for c in v_read), abs=1e-15)


def test_batch_child_line_for_read_child(tmp_path):
    batch_dir = make_batch(tmp_path, _children({"000": VTH["000"], "100": [VTH["100"][0], None, VTH["100"][2]]}), BLOCK)
    meta = json.loads((batch_dir / "batch.json").read_text(encoding="utf-8"))
    lines = [cli._batch_child_line(batch_dir, child) for child in meta["children"]]
    assert lines == [f"  {P['000']}.read: ok, 읽기 3/3셀, 13점", f"  {P['100']}.read: ok, 읽기 2/3셀, 9점"]
