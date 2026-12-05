"""셀 패턴(pattern) batch-extract.json(format.md "패턴(pattern)")과 읽기 자식 셀 값 읽기(읽기 대조 ``results.batch_read_check``도 쓴다).

값은 batch.json과 자식 run.json(structure·device)·extract.json(읽기 자식 ``reads``)에서만 읽는다.
ΔV_th와 마진은 multicell/string.md 식 S10a·S10b, V_read 전류 비와 I_crit 판별 수(`vread`)는 식 S11a·S11b다. devsim을 쓰지 않고, 시각·호스트·절대 경로를 넣지 않는다(E-4).
분포 통계는 값을 정렬한 뒤 계산하므로 batch.json 자식 순서와 무관하다.
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from pathlib import Path

from opentcad.multicell.patterns import reference_code
from opentcad.results.batch import _declared_run, _number, _write_json, load_batch_meta
from opentcad.results.extraction import ExtractionError, load_extraction
from opentcad.results.reader import ResultsError
from opentcad.structure.batch import state_index, wl_concs

PATTERN_KIND = "pattern"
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


def _cell_currents(cells: dict[str, dict], cell: str, at: list[float]) -> tuple[list[float | None], list[str | None]]:
    """셀 하나의 V_read 전류(at 차례, extract.json 셀 `at`의 `i_drain`)와 V_read마다 못 구한 까닭(구했으면 None).

    셀이 reads에 없으면 전류는 모두 null이고 까닭은 V_th 쪽(`_cell_value`)이 이미 낸다.
    """
    value = cells.get(cell)
    if value is None:
        return [None] * len(at), [None] * len(at)
    entries = value.get("at")
    if not isinstance(entries, list) or len(entries) != len(at):
        return [None] * len(at), ["extract.json 셀 at이 V_read 목록과 맞지 않다"] * len(at)
    currents: list[float | None] = []
    reasons: list[str | None] = []
    for v, entry in zip(at, entries, strict=True):
        current = _number(entry.get("i_drain")) if isinstance(entry, dict) else None
        if not isinstance(entry, dict) or _number(entry.get("bias")) != v:
            reason = "extract.json 셀 at 전압이 V_read 목록과 다르다"
        elif "error" in entry:
            reason = str(entry["error"])
        else:
            reason = None if current is not None else "i_drain이 없다"
        currents.append(None if reason is not None else current)
        reasons.append(reason)
    return currents, reasons


def _declared_at(run: dict) -> list[float] | None:
    """자식 run.json 읽기 선언의 `read.at`(V_read 목록). 없거나 형식이 틀리면 None이다."""
    try:
        at = next(d["read"].get("at") for d in run["sweeps"] if isinstance(d.get("read"), dict))
    except (KeyError, TypeError, AttributeError, StopIteration):
        return None
    values = [_number(v) for v in at] if isinstance(at, list) else [None]
    return None if not values or None in values else values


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
    run = _declared_run(batch_dir / child["path"])
    units = run.get("units")
    out: dict = {"label": label, "code": None, "cells": None, "values": {}, "errors": [], "at": _declared_at(run),
                 "unit": units.get("terminal_current") if isinstance(units, dict) else None, "reads": ({}, None)}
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
    reads, why = out["reads"] = _child_reads(batch_dir, child)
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


def _vread(rows: list[dict], cells: list[str], at: list[float], unit: object, n_states: int) -> dict:
    """V_read 전류 분포와 인접 상태 쌍의 전류 비(식 S11a)·I_crit 판별 수(식 S11b). i_read가 있는 자식만 센다."""
    usable = [row for row in rows if row["code"] is not None and row["i_read"] is not None]

    def pairs_of(j: int, state: int, positions: Iterable[int]) -> list[tuple[float | None, float | None]]:
        """V_read j에서 상태 state인 셀의 (전류, I_crit)."""
        positions = list(positions)
        return [(row["i_read"][k][j], row["i_crit"][k]) for row in usable for k in positions if row["code"][k] == str(state)]

    def stats(state: int, positions: Iterable[int]) -> list[dict]:
        positions = list(positions)
        return [summary_stats(i for i, _ in pairs_of(j, state, positions)) for j in range(len(at))]

    n = len(cells)
    pairs = []
    for j, v in enumerate(at):
        for s in range(n_states - 1):
            low = [(i, c) for i, c in pairs_of(j, s, range(n)) if i is not None]
            high = [(i, c) for i, c in pairs_of(j, s + 1, range(n)) if i is not None]
            min_low = min(i for i, _ in low) if low else None
            max_high = max(i for i, _ in high) if high else None
            ratio = min_low / max_high if min_low is not None and max_high is not None and max_high > 0 else None  # 식 S11a
            pairs.append({"at": v, "low": s, "high": s + 1, "min_low": min_low, "max_high": max_high,
                          "ratio": ratio if ratio is not None and math.isfinite(ratio) else None,
                          "n_low": len(low), "n_low_on": sum(1 for i, c in low if c is not None and i >= c),  # 식 S11b
                          "n_high": len(high), "n_high_off": sum(1 for i, c in high if c is not None and i < c)})
    return {"at": at, "unit": unit,
            "positions": [{"cell": cell, "i": {str(s): stats(s, [k]) for s in range(n_states)}} for k, cell in enumerate(cells)],
            "states_summary": {str(s): stats(s, range(n)) for s in range(n_states)}, "pairs": pairs}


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


def _child_currents(p: dict, cells: list[str], at: list[float]) -> list[list[float | None]] | None:
    """자식 행의 i_read(셀 × at). 자식 at이 vread.at과 다르거나 없으면 null이다. 까닭은 p["errors"]에 더한다."""
    if p["at"] != at:
        given = "없다" if p["at"] is None else f"vread.at과 다르다({', '.join(f'{v:g}' for v in p['at'])} V)"
        p["errors"].append(f"{p['label']}: 읽기 at이 {given}")
        return None
    reads, why = p["reads"]
    out = []
    for cell in cells:
        currents, reasons = _cell_currents(reads, cell, at) if why is None else ([None] * len(at), [None] * len(at))
        out.append(currents)
        p["errors"] += [f"{p['label']} {cell} V_read {v:g} V: {reason}" for v, reason in zip(at, reasons, strict=True)
                        if reason is not None]
    return out


def extract_pattern(batch_dir: str | Path) -> dict:
    """batch.json `pattern` 배치의 셀 V_th·ΔV_th(식 S10a)·분포·마진(식 S10b)·진단과, 자식 읽기에 at이 있으면 V_read 전류(`vread`,
    식 S11a·S11b)(format.md "패턴(pattern)").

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
    first_at = next((p for p in parsed if p["at"] is not None), None)  # vread.at·unit은 at이 있는 첫 자식에서
    rows = []
    for p in parsed:
        values = [p["values"].get(cell, (None, None, None)) for cell in cells]
        code = p["code"] if p["cells"] is not None and len(p["cells"]) == len(cells) else None
        row = {"label": p["label"], "code": code, "vth": [v[0] for v in values], "dvth": [None] * len(cells),
               "i_crit": [v[1] for v in values], "n_points": [v[2] for v in values]}
        if first_at is not None:
            row["i_read"] = _child_currents(p, cells, first_at["at"])
        rows.append({**row, "errors": p["errors"]})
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
        **({"vread": _vread(rows, cells, first_at["at"], first_at["unit"], m)} if first_at is not None else {}),
        "errors": [why for row in rows for why in row["errors"]] + errors,
    }


def write_pattern_extraction(batch_dir: str | Path) -> Path:
    """패턴 batch-extract.json을 원자적으로 쓴다(UTF-8, NaN 없음, 임시 파일 뒤 `os.replace`)."""
    return _write_json(Path(batch_dir) / "batch-extract.json", extract_pattern(batch_dir))
