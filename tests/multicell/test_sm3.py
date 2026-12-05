"""멀티셀 M3 판정: 읽기 대조 배치(string-read-check, ``-k check``)의 SM3-1a·SM3-1b, 패턴 판정 배치(string-patterns, ``-k patterns``)의
SM3-2, 부분 목록 배치(string-patterns-seq, ``-k sequential``)의 SM3-3(병렬 = 순차)을 본다.

- SM3-1a: 읽기 셀 V_th와 같은 셀 gate 스윕 V_th의 차(batch-extract.json read_check sweep 행)의 max |diff|.
- SM3-1b: 읽는 차례만 다른 두 읽기(eepee·eepee-rev)의 셀 V_th 차(order 행)의 max.
- 모든 자식: 실행 카드 S3-3·S3-4·SM1-2 통과.
- SM3-2: 패턴 64개, 누락 0, 위치×상태 V_th·ΔV_th(식 S10a) 분포와 인접 상태 마진(식 S10b, multicell/string.md)을 자식 extract.json에서
  다시 계산해 batch-extract.json과 견준다. count·n_missing·min·max·mean(``math.fsum``)·마진은 ``==``, std·백분위는 계산 순서가
  다른 numpy라 rel 1e-12다.
- SM3-3: 판정 배치(jobs 2)의 부분 목록 16 자식으로 만든 재계산 폴더와 부분 목록 배치(jobs 1)의 바이트 대상 파일이 같다
  (results/format.md "바이트 불변과 ``parallel``": run.json은 시각·병렬 설정을 뺀 내용만).
pytest 9.2와 pytest-xdist 3.8에서 ``--dist loadgroup``은 ``xdist_group``을 적용하지 않으므로 배치를 도는 두 시험을 맨 앞에 두고
워커가 정의 순서대로 가져가게 한다.
값은 자식 파일에서 다시 계산한다. 읽기 셀 V_th는 run.json 셀 결과의 평가점 구간 iv.csv 행을 셀 전압 오름차순으로 정렬한
``threshold_voltage``(results/format.md "셀 읽기(read)"), 스윕 V_th는 스윕 자식 extract.json 값이다. 허용치는 ``CARDS_SM3``에서 읽는다.
"""

from __future__ import annotations

import csv
import json
import math
import re
import shutil
from pathlib import Path

import numpy as np
import pytest

from opentcad.pipeline import EXIT_OK
from opentcad.results.batch_pattern import write_pattern_extraction
from opentcad.results.extraction import threshold_voltage
from opentcad.verify.cards_pattern import CARDS_SM3, run_cards_pattern, write_verify_pattern

pytestmark = pytest.mark.slow

CHILD_CARDS = ("S3-3", "S3-4", "SM1-2")
N_READ_CHECK_CHILDREN = 13
N_PATTERN_CHILDREN = 64  # 판정 패턴 집합: WL 3 × 상태 4
# 부분 목록(모든 위치에 모든 상태, 모두 E·모두 P3, 기준 패턴 p_k에 닫힘). examples/multicell/string-patterns-seq.yaml 순서.
SEQ = ("000", "100", "200", "300", "010", "020", "030", "001", "002", "003", "111", "222", "333", "123", "321", "213")
CODE = re.compile(r"-read-(\d+)\.read$")  # 자식 레이블 <구조 name>.read의 패턴 코드
PERCENTILES = (5, 25, 50, 75, 95)
# 바이트 대상이 아닌 run.json 키(시각·경과 시간·병렬 설정). 나머지 내용은 같아야 한다.
RUN_VOLATILE = (("provenance", "created"), ("provenance", "wall_time_s"), ("parallel",))
CHILD_BYTE_FILES = ("extract.json", "verify.json", "mesh.npz", "solver_log.csv")


def _json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _cards(path: Path) -> dict[str, dict]:
    return {card["id"]: card for card in _json(path / "verify.json")["cards"]}


def _children(batch_dir: Path) -> dict[str, dict]:
    return {child["label"]: child for child in _json(batch_dir / "batch.json")["children"]}


def _read_check(batch_dir: Path) -> tuple[dict, dict]:
    """(batch.json read_check 블록, batch-extract.json)."""
    return _json(batch_dir / "batch.json")["read_check"], _json(batch_dir / "batch-extract.json")


def _read_vth(batch_dir: Path, label: str, cell: str) -> float:
    """읽기 자식 하나의 셀 V_th: 그 셀 평가점 iv.csv 행을 셀 전압 오름차순으로 정렬한 threshold_voltage."""
    child = _children(batch_dir)[label]
    run_dir = batch_dir / child["path"]
    run = _json(run_dir / "run.json")
    (entry,) = [s for s in run["sweeps"] if s["name"] == child["solve"]]
    (result,) = [r for r in entry["read"]["results"] if r["cell"] == cell]
    assert result["status"] == "ok", (label, result)
    first, last = result["points"]
    with (run_dir / entry["iv"]).open(encoding="utf-8", newline="") as f:
        rows = sorted((r for r in csv.DictReader(f) if first <= int(r["point"]) <= last), key=lambda r: float(r[f"V_{cell}"]))
    drain = run["device"]["roles"]["drain"]
    vth, _ = threshold_voltage(np.array([float(r[f"V_{cell}"]) for r in rows]),
                               np.array([float(r[f"I_{drain}"]) for r in rows]), result["i_crit"])
    return vth


def _sweep_vth(batch_dir: Path, label: str) -> tuple[str, float]:
    """스윕 자식의 (gate 셀, extract.json V_th)."""
    child = _children(batch_dir)[label]
    run_dir = batch_dir / child["path"]
    cell = str(_json(run_dir / "run.json")["structure"]["device"]["gate"])
    return cell, _json(run_dir / "extract.json")["sweeps"][child["solve"]]["vth"]["value"]


def _passed_with_limit(card: dict, card_id: str) -> None:
    assert card["passed"] is True and card["limit"] == CARDS_SM3[card_id][1], card


def _assert_batch_ok(fixture: tuple[Path, dict], n_children: int) -> dict:
    batch_dir, proc = fixture
    output = proc["stdout"] + proc["stderr"]
    meta = _json(batch_dir / "batch.json")
    assert meta["status"] == "ok" and "diagnostics" not in meta, output
    assert len(meta["children"]) == n_children
    for child in meta["children"]:
        assert child["status"] == "ok" and child["exit_code"] == EXIT_OK, child
    assert proc["returncode"] == EXIT_OK, output
    return meta


def _assert_child_cards(batch_dir: Path) -> None:
    for label, child in _children(batch_dir).items():
        cards = _cards(batch_dir / child["path"])
        for card_id in CHILD_CARDS:
            assert cards[card_id]["passed"] is True, (label, cards.get(card_id))


def test_sm3_1_check_batch(string_read_check):
    _assert_batch_ok(string_read_check, N_READ_CHECK_CHILDREN)


def test_sm3_1a_check(string_read_check):
    """sweep 행마다 읽기·스윕 V_th와 diff를 자식 파일에서 다시 계산하고, 카드 값 = max |diff|."""
    batch_dir, _ = string_read_check
    block, doc = _read_check(batch_dir)
    rows = doc["sweep"]
    assert [(row["read"], row["sweep"]) for row in rows] == [(p["read"], p["sweep"]) for p in block["sweep"]], rows
    diffs = []
    for row in rows:
        cell, vth_sweep = _sweep_vth(batch_dir, row["sweep"])
        vth_read = _read_vth(batch_dir, row["read"], cell)
        assert row["cell"] == cell and row["errors"] == [], row
        assert row["vth_read"] == pytest.approx(vth_read, rel=1e-12) and row["vth_sweep"] == vth_sweep, row
        assert row["diff"] == pytest.approx(vth_read - vth_sweep, abs=1e-15), row
        diffs.append(abs(vth_read - vth_sweep))
    card = _cards(batch_dir)["SM3-1a"]
    _passed_with_limit(card, "SM3-1a")
    assert card["value"] == pytest.approx(max(diffs), rel=1e-12, abs=1e-15), (card, diffs)
    assert max(diffs) <= CARDS_SM3["SM3-1a"][1], diffs


def test_sm3_1b_check(string_read_check):
    """order 행마다 두 읽기의 셀 V_th를 다시 계산하고, 카드 값 = max(max |V_th,a − V_th,b|)."""
    batch_dir, _ = string_read_check
    block, doc = _read_check(batch_dir)
    rows = doc["order"]
    assert [[row["a"], row["b"]] for row in rows] == block["order"], rows
    maxima = []
    for row in rows:
        assert row["errors"] == [] and row["cells"], row
        vth_a = [_read_vth(batch_dir, row["a"], cell) for cell in row["cells"]]
        vth_b = [_read_vth(batch_dir, row["b"], cell) for cell in row["cells"]]
        assert row["vth_a"] == pytest.approx(vth_a, rel=1e-12) and row["vth_b"] == pytest.approx(vth_b, rel=1e-12), row
        maxima.append(max(abs(x - y) for x, y in zip(vth_a, vth_b, strict=True)))
        assert row["max_abs_diff"] == pytest.approx(maxima[-1], abs=1e-15), row
    card = _cards(batch_dir)["SM3-1b"]
    _passed_with_limit(card, "SM3-1b")
    assert card["value"] == pytest.approx(max(maxima), abs=1e-15), (card, maxima)
    assert max(maxima) <= CARDS_SM3["SM3-1b"][1], maxima


def test_sm3_check_child_cards(string_read_check):
    _assert_child_cards(string_read_check[0])


# SM3-2 ---------------------------------------------------------------------------------------


def _pattern_vth(batch_dir: Path) -> tuple[list[str], dict[str, list[float]]]:
    """(셀 목록, {코드: 셀마다 V_th}). 코드는 자식 레이블에서, V_th는 자식 extract.json reads에서 읽는다."""
    cells, out = None, {}
    for label, child in _children(batch_dir).items():
        (entry,) = _json(batch_dir / child["path"] / "extract.json")["reads"].values()
        names = [c["cell"] for c in entry["cells"]]
        assert cells in (None, names), (label, names)
        cells = names
        out[CODE.search(label).group(1)] = [c["vth"]["value"] for c in entry["cells"]]
    return cells, out


def _assert_stats(got: dict, values: list[float], where: str) -> None:
    exact = {"count": len(values), "n_missing": 0, "min": min(values), "max": max(values),
             "mean": math.fsum(values) / len(values)}
    assert {k: got[k] for k in exact} == exact, (where, got)
    arr = np.array(values)
    spread = {"std": float(np.std(arr, ddof=1)), **{f"p{p:02d}": float(np.percentile(arr, p)) for p in PERCENTILES}}
    assert {k: got[k] for k in spread} == pytest.approx(spread, rel=1e-12, abs=1e-15), (where, got)


def _margins(by_state: list[list[float]]) -> list[dict]:
    """인접 상태 (i, i+1) 마진과 읽기 전압(식 S10b)."""
    out = []
    for i in range(len(by_state) - 1):
        max_low, min_high = max(by_state[i]), min(by_state[i + 1])
        out.append({"low": i, "high": i + 1, "max_low": max_low, "min_high": min_high, "margin": min_high - max_low,
                    "v_read": (min_high + max_low) / 2, "complete": True})
    return out


# 두 배치 시험을 판정 시험보다 먼저 둔다. pytest 9.2에서는 xdist 3.8 loadgroup이 노드 id에 그룹을 붙이지 못해(``item._nodeid``)
# 시험마다 따로, 수집 순서대로 워커에 나눠지므로, 이 순서여야 `-n 2`의 두 워커가 두 배치를 처음부터 함께 돈다.
@pytest.mark.xdist_group("sm3-judge")
def test_sm3_2_patterns_batch(string_patterns):
    _assert_batch_ok(string_patterns, N_PATTERN_CHILDREN)


@pytest.mark.xdist_group("sm3-seq")
def test_sm3_3_sequential_batch(string_patterns_seq):
    meta = _assert_batch_ok(string_patterns_seq, len(SEQ))
    assert [CODE.search(child["label"]).group(1) for child in meta["children"]] == list(SEQ)
    assert meta["parallel"]["jobs"] == 1, meta["parallel"]


@pytest.mark.xdist_group("sm3-judge")
def test_sm3_2_patterns(string_patterns):
    """V_th·ΔV_th(식 S10a) 위치×상태·전체 분포와 마진(식 S10b)을 자식 extract.json에서 다시 계산해 batch-extract.json과 견준다."""
    batch_dir, _ = string_patterns
    doc = _json(batch_dir / "batch-extract.json")
    cells, vth = _pattern_vth(batch_dir)
    n_states = len(doc["states"])
    assert sorted(vth) == ["".join(map(str, idx)) for idx in np.ndindex(*(n_states,) * len(cells))]
    dvth = {c: [v[k] - vth["".join(d if j == k else "0" for j, d in enumerate(c))][k] for k in range(len(cells))]
            for c, v in vth.items()}
    assert doc["cells"] == cells and doc["errors"] == []
    assert {r["code"]: (r["vth"], r["dvth"]) for r in doc["children"]} == {c: (vth[c], dvth[c]) for c in vth}
    group = {name: [[[v[c][k] for c in v if c[k] == str(s)] for s in range(n_states)] for k in range(len(cells))]
             for name, v in (("vth", vth), ("dvth", dvth))}
    for name, per_pos in group.items():
        for k, pos in enumerate(doc["positions"]):
            for s in range(n_states):
                _assert_stats(pos[name][str(s)], per_pos[k][s], f"{pos['cell']} {name} {s}")
        for s in range(n_states):
            _assert_stats(doc["states_summary"][name][str(s)], [x for pos in per_pos for x in pos[s]], f"all {name} {s}")
    assert [m["pairs"] for m in doc["margin"]["positions"]] == [_margins(pos) for pos in group["vth"]]
    pooled = [[x for pos in group["vth"] for x in pos[s]] for s in range(n_states)]
    assert doc["margin"]["all"] == _margins(pooled)
    (card,) = _json(batch_dir / "verify.json")["cards"]
    _passed_with_limit(card, "SM3-2")
    assert card["value"] == len(vth) == N_PATTERN_CHILDREN, card
    assert card["details"]["n_missing_vth"] == card["details"]["n_missing_dvth"] == 0, card


# SM3-3 ---------------------------------------------------------------------------------------


def _recompute(judge_dir: Path, seq_dir: Path, out: Path) -> Path:
    """판정 배치(jobs 2)의 부분 목록 자식으로 재계산 폴더를 만들고 batch-extract.json·verify.json을 다시 쓴다.

    batch.json = 판정 batch.json에서 children을 부분 목록 순서로 고르고 name·pattern을 부분 목록 값으로 바꾼 것.
    """
    seq, judge = _json(seq_dir / "batch.json"), _json(judge_dir / "batch.json")
    by_label = {child["label"]: child for child in judge["children"]}
    children = [by_label[child["label"]] for child in seq["children"]]
    out.mkdir()
    for child in children:
        shutil.copytree(judge_dir / child["path"], out / child["path"])
    meta = {**judge, "name": seq["name"], "pattern": seq["pattern"], "children": children}
    (out / "batch.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
    write_pattern_extraction(out)
    write_verify_pattern(out, run_cards_pattern(out))
    return out


def _run_content(path: Path) -> dict:
    doc = _json(path)
    for *parents, leaf in RUN_VOLATILE:
        node = doc
        for key in parents:
            node = node[key]
        node.pop(leaf)
    return doc


def _child_byte_files(run_dir: Path) -> list[str]:
    return sorted(rel for p in run_dir.rglob("*") if p.is_file() and (
        (rel := p.relative_to(run_dir).as_posix()) in CHILD_BYTE_FILES or rel.endswith(".iv.csv") or rel.startswith("fields/")))


def output_differences(base: Path, new: Path) -> list[str]:
    """두 패턴 배치 폴더(base 자식 기준)의 바이트 대상 파일과 run.json 내용 차이. 같으면 빈 목록이다."""
    out = [f"differ {name}" for name in ("batch-extract.json", "verify.json")
           if (base / name).read_bytes() != (new / name).read_bytes()]
    for child in _json(base / "batch.json")["children"]:
        a, b = base / child["path"], new / child["path"]
        files = _child_byte_files(a)
        if files != _child_byte_files(b) or not any(f.startswith("fields/") for f in files):
            out.append(f"files {child['path']}: {files} != {_child_byte_files(b)}")
            continue
        out += [f"differ {child['path']}/{rel}" for rel in files if (a / rel).read_bytes() != (b / rel).read_bytes()]
        if _run_content(a / "run.json") != _run_content(b / "run.json"):
            out.append(f"differ {child['path']}/run.json")
    return out


@pytest.mark.xdist_group("sm3-seq")
def test_sm3_3_sequential(string_patterns_seq, string_patterns, tmp_path):
    """부분 목록 배치(jobs 1) = 판정 배치(jobs 2) 자식으로 다시 계산한 폴더(바이트 대상 파일, run.json 내용)."""
    seq_dir, judge_dir = string_patterns_seq[0], string_patterns[0]
    assert _json(judge_dir / "batch.json")["parallel"]["jobs"] == 2
    recomputed = _recompute(judge_dir, seq_dir, tmp_path / "recompute")
    assert output_differences(seq_dir, recomputed) == []


@pytest.mark.xdist_group("sm3-judge")
def test_sm3_2_patterns_child_cards(string_patterns):
    _assert_child_cards(string_patterns[0])
