"""gate 스윕의 음의 시작(head 결정 H-10): 3D gate 스윕만 from < 0 V를 받고, runner는 열평형에서 시작점까지 ramp한다.

- sim check: tiny-box-gaa 사본의 gate 스윕 from −0.1 V는 통과(종료 0). 같은 사본에서 drain 스윕 from −0.1 V,
  gate 스윕 from +0.1 V, 2D MOSFET의 gate 스윕 from −0.1 V는 지금 문구 그대로 거부(종료 1).
- sim run(하위 프로세스, 고정 바이어스 있음·없음): 종료 0(점 0은 모든 전극 0 V 열평형이라 S3-3이 그 점을 본다),
  스윕 첫 행(점 1)이 V_gate = from, iv.csv의 V_gate는 0 V(점 0)와 요청 격자 값뿐이다(0 V → from ramp 점은 쓰지 않는다).
  n_requested = 격자 점 수 + 1, solver_log에서 점 0과 점 1 사이 시도는 point 빈 칸이다.
"""

from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from opentcad import cli
from opentcad.run.sweep import targets
from opentcad.structure import load_structure
from opentcad.units import parse_quantity

ROOT = Path(__file__).resolve().parents[1]
GAA = ROOT / "tests" / "data" / "stage6" / "tiny-box-gaa.yaml"
MOSFET_2D = ROOT / "tests" / "data" / "stage3" / "mosfet2d_tiny.yaml"
NEG_FROM = "-0.1 V"
NEG_SWEEP = {"contact": "gate", "from": NEG_FROM, "to": "0.1 V", "step": "0.1 V"}


def _copy(source: Path, directory: Path, sweep: dict, bias: dict | None = "keep") -> Path:
    data = yaml.safe_load(source.read_text(encoding="utf-8"))
    entry = data["solve"][0]
    entry["sweep"] = sweep
    if bias != "keep":
        if bias is None:
            entry.pop("bias", None)
        else:
            entry["bias"] = bias
    data["solve"] = [entry]
    path = directory / source.name
    path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return path


def _rejected_message(value: str) -> str:
    # validate.py _limits의 지금 문구(값은 구조 파일에 쓴 문자열의 repr)
    return f"스윕은 from 0 V만(열평형에서 시작) 받는다: {value!r}"


def test_check_accepts_negative_gate_start_3d(tmp_path, capsys):
    path = _copy(GAA, tmp_path, NEG_SWEEP)
    assert cli.main(["check", str(path)]) == 0, capsys.readouterr()


@pytest.mark.parametrize(
    ("source", "sweep", "bias"),
    [
        (GAA, {"contact": "drain", "from": NEG_FROM, "to": "0.1 V", "step": "0.1 V"}, None),
        (GAA, {"contact": "gate", "from": "0.1 V", "to": "0.3 V", "step": "0.1 V"}, "keep"),
        (MOSFET_2D, {"contact": "gate", "from": NEG_FROM, "to": "0.1 V", "step": "0.1 V"}, "keep"),
    ],
    ids=["3d-drain-neg", "3d-gate-pos", "2d-gate-neg"],
)
def test_check_rejects_other_nonzero_starts(tmp_path, capsys, source, sweep, bias):
    path = _copy(source, tmp_path, sweep, bias)
    assert cli.main(["check", str(path)]) == 1
    captured = capsys.readouterr()
    assert _rejected_message(sweep["from"]) in captured.out + captured.err


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


@pytest.mark.slow
@pytest.mark.parametrize("bias", ["keep", None], ids=["fixed-bias", "no-bias"])
def test_run_negative_gate_start_ramps_unrecorded(tmp_path, bias):
    path = _copy(GAA, tmp_path, NEG_SWEEP, bias)
    structure = load_structure(path)
    entry = structure.solve[0]
    env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
    result = subprocess.run(
        [sys.executable, "-m", "opentcad.cli", "run", str(path), "--out", str(tmp_path / "runs")],
        cwd=ROOT, env=env, capture_output=True, encoding="utf-8", stdin=subprocess.DEVNULL, timeout=300,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    out = tmp_path / "runs" / structure.name

    start = parse_quantity(NEG_FROM, "voltage")
    (stop, step), = entry.sweep.segment_list()
    grid = targets(start, stop, step)
    fixed = dict(entry.bias or {})
    contacts = [c.name for c in structure.contacts]
    gate = entry.sweep.contact
    # 점 0: 모든 전극 0 V 열평형, 점 1: (고정 바이어스 +) gate = from, 그 뒤 격자 둘째 점부터(D-9, H-10)
    expected = [{c: 0.0 for c in contacts}]
    expected += [{c: (v if c == gate else fixed.get(c, 0.0)) for c in contacts} for v in grid]

    meta = json.loads((out / "run.json").read_text(encoding="utf-8"))
    assert meta["sweeps"][0]["n_requested"] == len(grid) + 1
    rows = _rows(out / f"{entry.name}.iv.csv")
    assert [int(r["point"]) for r in rows] == list(range(len(expected)))
    assert [{c: float(r[f"V_{c}"]) for c in contacts} for r in rows] == expected
    assert float(rows[1][f"V_{gate}"]) == start  # 스윕의 첫 행
    assert {float(r[f"V_{gate}"]) for r in rows} <= {0.0, *grid}  # 0 V와 from 사이의 ramp 점은 iv.csv에 없다

    attempts = [r for r in _rows(out / "solver_log.csv") if r["sweep"] == entry.name and r["region"] == ""]
    labels = [r["point"] for r in attempts]
    zero, one = labels.index("0"), labels.index("1")
    between = attempts[zero + 1 : one]
    assert all(r["point"] == "" for r in between)
    assert len(between) >= len(fixed)  # 고정 바이어스 ramp가 점 1을 차지하지 않는다
    assert all(start < float(r["bias"]) < 0.0 for r in between if r["contact"] == gate)
    assert attempts[one]["contact"] == gate and float(attempts[one]["bias"]) == start
    assert labels.count("1") == 1
