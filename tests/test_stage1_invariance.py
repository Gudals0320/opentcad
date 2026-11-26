"""1단계 불변 시험: 재구성 전(89a3398과 같은 코드, 기준 커밋 66286e0) diode1d I-V 고정본과 점별 비교한다.

고정본(tests/data/stage1_baseline/)은 2단계 물리 재구성 전 코드로 만든 forward·reverse iv.csv이고, 다시 만들지 않는다.
규칙(docs/testing.md §0.3·§0.4): 머리줄·point·V_* 열은 같아야 하고, 모든 행·전극의 In_·Ip_·I_ 값은
e = |new - base| / |base| <= 1e-12여야 한다. |base| < 1000 * I_floor인 값은 잡음으로 보고 제외하며 개수를 돌려준다.
I_floor = max(base의 모든 V_=0 행의 max_c |I_c|, 모든 행의 max |sum_c I_c|)  (verify/compare.py noise_floor와 같은 정의).
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

BASELINE = Path(__file__).resolve().parent / "data" / "stage1_baseline"
SWEEPS = ("forward", "reverse")
TOLERANCE = 1e-12
FLOOR_FACTOR = 1000.0


def _read(path: Path) -> tuple[list[str], list[list[str]]]:
    with path.open(newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]


def compare_to_baseline(run_dir: Path, baseline_dir: Path) -> dict:
    """run_dir의 forward·reverse iv.csv를 baseline_dir의 것과 비교한다. 구조(머리줄·point·V_*)가 다르면 AssertionError."""
    n_values = n_compared = n_excluded = n_bitwise = 0
    max_e = 0.0
    for sweep in SWEEPS:
        head_b, rows_b = _read(baseline_dir / f"{sweep}.iv.csv")
        head_n, rows_n = _read(run_dir / f"{sweep}.iv.csv")
        assert head_n == head_b, f"{sweep}: 머리줄이 다르다 {head_n} 대 {head_b}"
        assert len(rows_n) == len(rows_b), f"{sweep}: 행 수가 다르다 {len(rows_n)} 대 {len(rows_b)}"
        col = {name: k for k, name in enumerate(head_b)}
        structural = [col["point"], *(k for name, k in col.items() if name.startswith("V_"))]
        for r, (b, n) in enumerate(zip(rows_b, rows_n)):
            for k in structural:
                assert n[k] == b[k], f"{sweep} 행 {r}: {head_b[k]} {n[k]} 대 {b[k]}"
        currents = [k for name, k in col.items() if name.split("_")[0] in ("In", "Ip", "I")]
        total = [k for name, k in col.items() if name.startswith("I_")]
        volts = [k for name, k in col.items() if name.startswith("V_")]
        zero = max(
            (max(abs(float(b[k])) for k in total) for b in rows_b if all(float(b[v]) == 0.0 for v in volts)),
            default=0.0,
        )
        kcl = max((abs(sum(float(b[k]) for k in total)) for b in rows_b), default=0.0)
        floor = max(zero, kcl)
        for b, n in zip(rows_b, rows_n):
            for k in currents:
                n_values += 1
                n_bitwise += n[k] == b[k]
                base = float(b[k])
                if abs(base) < FLOOR_FACTOR * floor:
                    n_excluded += 1
                    continue
                n_compared += 1
                max_e = max(max_e, abs(float(n[k]) - base) / abs(base))
    return {"max_e": max_e, "n_values": n_values, "n_compared": n_compared, "n_excluded": n_excluded, "n_bitwise": n_bitwise}


def test_stage1_iv_matches_baseline(stage1_run) -> None:
    assert stage1_run.exit_code == 0
    result = compare_to_baseline(stage1_run.path, BASELINE)
    print(f"n_bitwise/n_values = {result['n_bitwise']}/{result['n_values']}  {result}")
    assert result["n_compared"] > 0
    assert result["max_e"] <= TOLERANCE, result


def test_stage1_parameters_match_baseline(stage1_run) -> None:
    run = json.loads((stage1_run.path / "run.json").read_text(encoding="utf-8"))
    baseline = json.loads((BASELINE / "parameters.json").read_text(encoding="utf-8"))
    assert run["parameters"] == baseline
