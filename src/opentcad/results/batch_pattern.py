"""셀 패턴(pattern)·읽기 대조(read_check) batch-extract.json(format.md "패턴(pattern)"·"읽기 대조(read_check)").

값은 batch.json과 자식 run.json(structure·device)·extract.json(읽기 자식 ``reads``, 스윕 자식 ``sweeps``)에서만 읽는다.
ΔV_th와 마진은 multicell/string.md 식 S10a·S10b다. devsim을 쓰지 않고, 시각·호스트·절대 경로를 넣지 않는다(E-4).
분포 통계는 값을 정렬한 뒤 계산하므로 batch.json 자식 순서와 무관하다.
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from pathlib import Path

from opentcad.multicell.patterns import reference_code
from opentcad.results.batch import (
    _child_run,
    _declared_run,
    _number,
    _vth_errors,
    _width_side,
    _write_json,
    load_batch_meta,
)
from opentcad.results.extraction import ExtractionError, load_extraction
from opentcad.results.reader import ResultsError
from opentcad.structure.batch import state_index, wl_concs

PATTERN_KIND = "pattern"
READ_CHECK_KIND = "read_check"
_PERCENTILES = (5, 25, 50, 75, 95)


def _percentile(ordered: list[float], p: float) -> float:
    """오름차순 값의 선형 보간 백분위(numpy ``method="linear"``와 같다)."""
    h = (len(ordered) - 1) * p / 100
    k = math.floor(h)
    return ordered[k] + (h - k) * (ordered[min(k + 1, len(ordered) - 1)] - ordered[k])


def summary_stats(values: Iterable[float | None]) -> dict:
    """null을 뺀 값의 분포 통계(format.md "패턴(pattern)" stats). 값이 없으면 count 0이고 나머지 값은 null이다."""
    values = list(values)
    ordered = sorted(v for v in values if v is not None)
    n = len(ordered)
    out: dict = {"count": n, "n_missing": len(values) - n, "min": None, "max": None, "mean": None, "std": None,
                 **{f"p{p:02d}": None for p in _PERCENTILES}}
    if n == 0:
        return out
    mean = math.fsum(ordered) / n
    out.update(min=ordered[0], max=ordered[-1], mean=mean,
               std=math.sqrt(math.fsum((x - mean) ** 2 for x in ordered) / (n - 1)) if n >= 2 else None,
               **{f"p{p:02d}": _percentile(ordered, p) for p in _PERCENTILES})
    return out


def _child_reads(batch_dir: Path, child: dict | None) -> tuple[dict[str, dict], str | None]:
    """자식 extract.json ``reads``의 유일한 항목을 {셀: 셀 값}으로. 못 읽으면 ({}, 까닭). 자식 status와 무관하게 읽는다(실패 셀만 error)."""
    if child is None:
        return {}, "batch.json에 자식이 없다"
    run_dir = batch_dir / child["path"]
    path = run_dir / "extract.json"
    if not path.is_file():
        return {}, "extract.json이 없다"
    try:
        reads = load_extraction(run_dir).get("reads")
        if not isinstance(reads, dict) or len(reads) != 1:
            return {}, f"extract.json reads 항목이 {len(reads) if isinstance(reads, dict) else 0}개다(1개여야 한다)"
        (entry,) = reads.values()
        return {str(cell["cell"]): cell for cell in entry["cells"]}, None
    except ExtractionError as exc:
        return {}, str(exc).removeprefix(f"{path}: ")
    except (KeyError, TypeError, AttributeError) as exc:
        return {}, f"extract.json 형식 오류: {type(exc).__name__}: {exc}"


def _cell_value(cells: dict[str, dict], cell: str) -> tuple[float | None, float | None, int | None, str | None]:
    """셀 하나의 (V_th, I_crit, 평가 수, 까닭). V_th가 없으면 셋 다 null이다."""
    value = cells.get(cell)
    if value is None:
        return None, None, None, "reads에 셀이 없다"
    vth = value.get("vth") if isinstance(value.get("vth"), dict) else {}
    if (v := _number(vth.get("value"))) is None:
        return None, None, None, str(vth.get("error") or "V_th가 없다")
    return v, _number(value.get("i_crit")), len(value.get("points") or []), None


# 패턴(pattern) -----------------------------------------------------------------------------


def _pattern_block(meta: dict) -> dict:
    block = meta.get("pattern")
    states = block.get("states") if isinstance(block, dict) else None
    if (not isinstance(states, list) or len(states) < 2 or any(_number(s) is None for s in states)
            or not isinstance(block.get("judge"), bool)):
        raise ResultsError("batch.json", 'pattern이 {"states": [float](둘 이상), "judge": bool} 형식이 아니다')
    return block


def _pattern_child(batch_dir: Path, child: dict, states: list[float]) -> dict:
    """자식 하나: run.json에서 WL 순서와 코드, extract.json reads에서 셀 값({셀: (V_th, I_crit, 평가 수)})."""
    label = child["label"]
    out: dict = {"label": label, "code": None, "cells": None, "values": {}, "errors": []}
    run = _declared_run(batch_dir / child["path"])
    try:
        cells = [str(c) for c in run["device"]["cells"]]
        concs = wl_concs(run["structure"], cells)
    except (KeyError, TypeError, ValueError) as exc:
        out["errors"].append(f"{label}: run.json에서 WL conc를 읽을 수 없다: {type(exc).__name__}: {exc}")
        return out
    digits = [state_index(states, conc) for conc in concs]
    out["errors"] += [f"{label}: WL '{wl}' conc {conc:g}가 states에 없다"
                      for wl, conc, d in zip(cells, concs, digits, strict=True) if d is None]
    out.update(cells=cells, code=None if None in digits else "".join(str(d) for d in digits))
    reads, why = _child_reads(batch_dir, child)
    for cell in cells:
        *value, reason = (None, None, None, why) if why is not None else _cell_value(reads, cell)
        out["values"][cell] = value
        if reason is not None:
            out["errors"].append(f"{label} {cell}: {reason}")
    return out


def _by_state(rows: list[dict], key: str, n_states: int, positions: Iterable[int]) -> dict[str, dict]:
    positions = list(positions)
    return {str(s): summary_stats(row[key][k] for row in rows if row["code"] is not None for k in positions
                                  if row["code"][k] == str(s)) for s in range(n_states)}


def _margins(vth: dict[str, dict], n_states: int) -> list[dict]:
    """인접 상태 (i, i+1) 마진과 읽기 전압(식 S10b). 한쪽이 비면 null이고, 비거나 누락이 있으면 complete false다."""
    out = []
    for i in range(n_states - 1):
        low, high = vth[str(i)], vth[str(i + 1)]
        max_low, min_high = low["max"], high["min"]
        both = max_low is not None and min_high is not None
        out.append({"low": i, "high": i + 1, "max_low": max_low, "min_high": min_high,
                    "margin": min_high - max_low if both else None, "v_read": (min_high + max_low) / 2 if both else None,
                    "complete": both and low["n_missing"] == 0 and high["n_missing"] == 0})
    return out


def _mirror(by_code: dict[str, dict], n: int) -> dict | None:
    """코드 c와 뒤집은 코드(c < 뒤집은 c, 회문 제외)의 셀 k와 n−1−k V_th 차(진단)."""
    pairs = sorted(c for c in by_code if c < c[::-1] and c[::-1] in by_code)
    diffs = [None if (a := by_code[c]["vth"][k]) is None or (b := by_code[c[::-1]]["vth"][n - 1 - k]) is None else a - b
             for c in pairs for k in range(n)]
    return {"pairs": len(pairs), "diff": summary_stats(diffs)} if pairs else None


def _superposition(by_code: dict[str, dict], n: int) -> dict | None:
    """셀 k 말고 지움이 아닌 셀이 둘 이상인 (c, k)의 잔차 ΔV_th(c, k) − Σ_j ΔV_th(q_kj, k)(진단). 항이 하나라도 없으면 뺀다."""
    residuals = []
    for code in sorted(by_code):
        for k in range(n):
            others = [j for j in range(n) if j != k and code[j] != "0"]
            if len(others) < 2:
                continue
            singles = ["".join(d if i in (j, k) else "0" for i, d in enumerate(code)) for j in others]
            terms = [by_code[code]["dvth"][k]] + [by_code[q]["dvth"][k] if q in by_code else None for q in singles]
            if None not in terms:
                residuals.append(terms[0] - math.fsum(terms[1:]))
    return {"count": len(residuals), "residual": summary_stats(residuals)} if residuals else None


def extract_pattern(batch_dir: str | Path) -> dict:
    """batch.json `pattern` 배치의 셀 V_th·ΔV_th(식 S10a)·분포·마진(식 S10b)·진단(format.md "패턴(pattern)").

    자식을 못 읽어도 예외 없이 null과 까닭이다. batch.json이 없거나 `pattern`이 형식에 맞지 않으면 `ResultsError`다.
    """
    batch_dir = Path(batch_dir)
    meta = load_batch_meta(batch_dir)
    try:
        states = [float(s) for s in _pattern_block(meta)["states"]]
    except ResultsError as exc:
        raise ResultsError(batch_dir / "batch.json", exc.reason) from None
    parsed = [_pattern_child(batch_dir, child, states) for child in meta["children"]]
    cells = next((p["cells"] for p in parsed if p["cells"] is not None), [])
    errors: list[str] = [] if cells else ["WL 목록을 읽은 자식이 없다"]
    rows = []
    for p in parsed:
        values = [p["values"].get(cell, (None, None, None)) for cell in cells]
        code = p["code"] if p["cells"] is not None and len(p["cells"]) == len(cells) else None
        rows.append({"label": p["label"], "code": code, "vth": [v[0] for v in values], "dvth": [None] * len(cells),
                     "i_crit": [v[1] for v in values], "n_points": [v[2] for v in values], "errors": p["errors"]})
    by_code: dict[str, dict] = {}
    for row in rows:
        if row["code"] is None:
            continue
        if row["code"] in by_code:
            errors.append(f"패턴 '{row['code']}'이 '{by_code[row['code']]['label']}'과 '{row['label']}'에 겹친다(앞 자식을 쓴다)")
        else:
            by_code[row["code"]] = row
    for row in rows:
        for k, cell in enumerate(cells if row["code"] is not None else ()):
            ref = by_code.get(reference_code(row["code"], k))
            if ref is None:
                row["errors"].append(f"{row['label']} {cell}: 기준 패턴 {reference_code(row['code'], k)} 없음")
            elif row["vth"][k] is not None and ref["vth"][k] is not None:
                row["dvth"][k] = row["vth"][k] - ref["vth"][k]  # 식 S10a
    n, m = len(cells), len(states)
    positions = [{"cell": cell, "vth": _by_state(rows, "vth", m, [k]), "dvth": _by_state(rows, "dvth", m, [k])}
                 for k, cell in enumerate(cells)]
    summary = {"vth": _by_state(rows, "vth", m, range(n)), "dvth": _by_state(rows, "dvth", m, range(n))}
    return {
        "schema_version": 1, "kind": PATTERN_KIND, "states": states, "cells": cells, "children": rows,
        "positions": positions, "states_summary": summary,
        "margin": {"positions": [{"cell": p["cell"], "pairs": _margins(p["vth"], m)} for p in positions],
                   "all": _margins(summary["vth"], m)},
        "mirror": _mirror(by_code, n), "superposition": _superposition(by_code, n),
        "errors": [why for row in rows for why in row["errors"]] + errors,
    }


def write_pattern_extraction(batch_dir: str | Path) -> Path:
    """패턴 batch-extract.json을 원자적으로 쓴다(UTF-8, NaN 없음, 임시 파일 뒤 `os.replace`)."""
    return _write_json(Path(batch_dir) / "batch-extract.json", extract_pattern(batch_dir))


# 읽기 대조(read_check) ---------------------------------------------------------------------


def _read_check_block(meta: dict) -> dict:
    block = meta.get("read_check")
    valid = (
        isinstance(block, dict) and isinstance(block.get("sweep"), list) and isinstance(block.get("order"), list)
        and all(isinstance(p, dict) and all(isinstance(p.get(k), str) for k in ("read", "sweep")) for p in block["sweep"])
        and all(isinstance(p, list) and len(p) == 2 and all(isinstance(x, str) for x in p) for p in block["order"])
    )
    if not valid:
        raise ResultsError("batch.json", 'read_check이 {"sweep": [{"read", "sweep"}], "order": [[a, b]]} 형식이 아니다')
    return block


def _sweep_row(batch_dir: Path, children: dict, pair: dict) -> dict:
    """읽기 셀 V_th 대 같은 셀 gate 스윕 V_th. cell은 스윕 자식 run.json structure의 device.gate다."""
    row = {"read": pair["read"], "sweep": pair["sweep"], "cell": None, "vth_read": None, "vth_sweep": None, "diff": None,
           "errors": []}
    side = _width_side(batch_dir, children, pair["sweep"])
    row["vth_sweep"] = side["vth"]
    row["errors"] += [f"sweep {pair['sweep']}: {why}" for why in _vth_errors(side)]
    try:
        row["cell"] = str(_child_run(batch_dir, children, pair["sweep"])["structure"]["device"]["gate"])
    except (KeyError, TypeError) as exc:
        row["errors"].append(f"sweep {pair['sweep']}: run.json에서 device.gate를 읽을 수 없다: {type(exc).__name__}: {exc}")
        return row
    reads, why = _child_reads(batch_dir, children.get(pair["read"]))
    vth, _, _, reason = (None, None, None, why) if why is not None else _cell_value(reads, row["cell"])
    row["vth_read"] = vth
    if reason is not None:
        row["errors"].append(f"read {pair['read']} {row['cell']}: {reason}")
    if vth is not None and row["vth_sweep"] is not None:
        row["diff"] = vth - row["vth_sweep"]
    return row


def _order_row(batch_dir: Path, children: dict, a: str, b: str) -> dict:
    """두 읽기 자식의 셀 V_th(cells는 a의 읽기 차례)와 최대 |차|."""
    row: dict = {"a": a, "b": b, "cells": [], "vth_a": [], "vth_b": [], "max_abs_diff": None, "errors": []}
    sides = [_child_reads(batch_dir, children.get(label)) for label in (a, b)]
    for (_, why), label in zip(sides, (a, b), strict=True):
        if why is not None:
            row["errors"].append(f"{label}: {why}")
    row["cells"] = list(sides[0][0])
    for (reads, why), label, key in zip(sides, (a, b), ("vth_a", "vth_b"), strict=True):
        for cell in row["cells"]:
            vth, _, _, reason = (None, None, None, None) if why is not None else _cell_value(reads, cell)
            row[key].append(vth)
            if reason is not None:
                row["errors"].append(f"{label} {cell}: {reason}")
    diffs = [abs(x - y) for x, y in zip(row["vth_a"], row["vth_b"], strict=True) if x is not None and y is not None]
    row["max_abs_diff"] = max(diffs) if diffs else None
    return row


def extract_read_check(batch_dir: str | Path) -> dict:
    """batch.json `read_check`의 읽기 대 스윕·읽기 차례 대조(format.md "읽기 대조(read_check)")."""
    batch_dir = Path(batch_dir)
    meta = load_batch_meta(batch_dir)
    try:
        block = _read_check_block(meta)
    except ResultsError as exc:
        raise ResultsError(batch_dir / "batch.json", exc.reason) from None
    children = {c["label"]: c for c in meta["children"] if isinstance(c, dict) and isinstance(c.get("label"), str)}
    sweep = [_sweep_row(batch_dir, children, pair) for pair in block["sweep"]]
    order = [_order_row(batch_dir, children, a, b) for a, b in block["order"]]
    return {"schema_version": 1, "kind": READ_CHECK_KIND, "sweep": sweep, "order": order,
            "errors": [why for row in sweep + order for why in row["errors"]]}


def write_read_check_extraction(batch_dir: str | Path) -> Path:
    """읽기 대조 batch-extract.json을 원자적으로 쓴다(UTF-8, NaN 없음, 임시 파일 뒤 `os.replace`)."""
    return _write_json(Path(batch_dir) / "batch-extract.json", extract_read_check(batch_dir))
