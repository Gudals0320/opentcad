"""읽기 대조(read_check) batch-extract.json(format.md "읽기 대조(read_check)").

값은 batch.json과 자식 run.json(structure)·extract.json(읽기 자식 ``reads``, 스윕 자식 ``sweeps``)에서만 읽는다.
읽기 자식 셀 값은 ``results.batch_pattern``의 읽기와 같다. devsim을 쓰지 않고, 시각·호스트·절대 경로를 넣지 않는다(E-4).
"""

from __future__ import annotations

from pathlib import Path

from opentcad.results.batch import _child_run, _vth_errors, _width_side, _write_json, load_batch_meta
from opentcad.results.batch_pattern import _cell_value, _child_reads
from opentcad.results.reader import ResultsError

READ_CHECK_KIND = "read_check"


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
