"""도구 평가 경로(노트 tools.md 6절·식 TL-2·TL-3): 입력 검사 → 자식 만들기 → 캐시 키 → 잠금 → 배치 → 결과 조립 → result.json.

자식은 생성기(``pattern_rule`` → ``string_raw`` → ``split_by_solve``)가 만든 셀 읽기 자식이고 배치는 ``batch.run_batch``(pattern 블록,
판정 없음)다. 이 모듈은 devsim을 import하지 않는다(DEVSIM은 배치의 자식 프로세스만 부른다).
"""

from __future__ import annotations

import contextlib
import json
import sys
import traceback
from dataclasses import replace
from pathlib import Path, PurePosixPath

from opentcad.batch import BatchResult, _semiconductor_nodes, run_batch
from opentcad.multicell.patterns import STATES, pattern_rule, reference_code, write_pattern_batch
from opentcad.multicell.string import MACARONI, string_raw, string_structure, string_yaml
from opentcad.pipeline import EXIT_INPUT, EXIT_INTERNAL, EXIT_SWEEP
from opentcad.results.batch_pattern import _cell_currents, _cell_value, _child_reads
from opentcad.structure.batch import BatchChild, PatternEntry, split_by_solve
from opentcad.tools import cache
from opentcad.tools.errors import validate_input

SCHEMA_VERSION = 1
MEMORY_LIMIT_GIB = 4.0  # 이 값을 넘는 자식 메모리 어림은 경고만 한다(tools.md "입력 범위")
MEM_A_GIB, MEM_B_GIB = 1.5845, 1.2870e-5  # GiB, GiB/노드, tools.md 식 TL-4

UNITS = {
    "describe": {"r_in_nm": "nm", "r_out_nm": "nm", "wl_length_nm": "nm", "end_length_nm": "nm", "pass_bias_v": "V",
                 "drain_bias_v": "V", "spacing_nm": "nm", "conc_cm3": "cm^-3", "memory_gib": "GiB",
                 "memory_limit_gib": "GiB", "evaluate_interference_s": "s", "evaluate_pattern_s": "s"},
    "evaluate_interference": {"spacing_nm": "nm", "vth": "V", "vth_ref": "V", "dvth": "V", "i_crit": "A"},
    "evaluate_pattern": {"spacing_nm": "nm", "vth": "V", "i_crit": "A", "v_read": "V", "i_read": "A"},
}
_EXIT = {"failed": EXIT_SWEEP, "invalid_input": EXIT_INPUT, "error": EXIT_INTERNAL}

Child = tuple[str, BatchChild, dict]  # (역할 pattern·reference, 자식, {pattern, cells, name, yaml})


def memory_gib(nodes: int) -> float:
    """자식 메모리 어림(GiB), tools.md 식 TL-4."""
    return MEM_A_GIB + MEM_B_GIB * nodes


def envelope(tool: str, status: str, input: dict | None = None, *, exit_code: int | None = None, result: dict | None = None,
             artifacts: dict | None = None, warnings: list | None = None, errors: list | None = None,
             failure: dict | None = None) -> dict:
    """출력 봉투(키 차례 고정, tools.md 4절). exit_code를 주지 않으면 status의 종료 코드다."""
    return {"schema_version": SCHEMA_VERSION, "tool": tool, "status": status,
            "exit_code": _EXIT[status] if exit_code is None else exit_code, "input": input, "result": result,
            "units": UNITS[tool], "artifacts": artifacts, "warnings": warnings or [], "errors": errors or [],
            "failure": failure}


def dumps(env: dict) -> bytes:
    """봉투 한 줄 JSON + ``\\n``(UTF-8). result.json과 CLI stdout이 같은 바이트다."""
    return (json.dumps(env, ensure_ascii=False, allow_nan=False, separators=(",", ":")) + "\n").encode("utf-8")


def children_for(tool: str, input: dict) -> list[Child]:
    """정규화 입력의 셀 읽기 자식(DEVSIM 없음). interference = [pattern, reference](pattern = 기준이면 하나), pattern = 자식 하나.

    레이블은 ``split_by_solve`` 꼴 ``<구조 이름>.read``다. 생성기·구조 검사가 거부하면 ValueError(StructureError 포함)다.
    """
    t = replace(MACARONI, spacing=input["spacing_nm"])
    code = input["pattern"]
    if tool == "evaluate_interference":
        k = input["cell"]
        ref = reference_code(code, k)
        codes = [("pattern", code)] + ([("reference", ref)] if ref != code else [])
        order, at = (k,), None
    else:
        codes, order, at = [("pattern", code)], None, input["v_read"] or None
    out = []
    for role, c in codes:
        rule = pattern_rule(t, c, STATES, order=order, at=at)
        raw = string_raw(t, rule)
        (child,) = split_by_solve(string_structure(t, rule), raw, raw["name"])
        info = {"pattern": c, "cells": [f"wl{j}" for j in rule.read], "name": raw["name"], "yaml": string_yaml(t, rule)}
        out.append((role, child, info))
    return out


def memory_warnings(children: list[Child]) -> list[dict]:
    """자식 메모리 어림(식 TL-4)이 MEMORY_LIMIT_GIB를 넘는 자식마다 경고 하나(같은 문장은 하나로). 입력만의 함수다."""
    warnings: list[dict] = []
    for _, child, _ in children:
        nodes = _semiconductor_nodes(child.structure, "base")
        gib = memory_gib(nodes)
        item = {"code": "memory_estimate",
                "message": f"자식 메모리 어림 {gib:.2f} GiB가 {MEMORY_LIMIT_GIB:g} GiB를 넘는다(노드 {nodes})"}
        if gib > MEMORY_LIMIT_GIB and item not in warnings:
            warnings.append(item)
    return warnings


def _one_line(text: str, out: Path) -> str:
    """한 줄로 줄이고 ``<out>`` 절대 경로를 ``<out>``으로 바꾼다(결과에 절대 경로를 넣지 않는다)."""
    line = " ".join(str(text).split())
    root = str(out.resolve())
    return line.replace(root, "<out>").replace(root.replace("\\", "/"), "<out>")


def _read_results(run_dir: Path) -> dict[str, dict]:
    """자식 run.json 읽기 선언의 ``read.results``를 {셀: 결과}로. 못 읽으면 {}."""
    try:
        run = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
        decl = next(d for d in run["sweeps"] if isinstance(d.get("read"), dict))
        return {str(r["cell"]): r for r in decl["read"]["results"]}
    except (OSError, ValueError, KeyError, TypeError, AttributeError, StopIteration):
        return {}


def _assemble(tool: str, data: dict, children: list[Child], res: BatchResult, rel: PurePosixPath, warnings: list[dict],
              out: Path) -> dict:
    """배치 출력 → 봉투(식 TL-3). 값은 자식 extract.json ``reads``, 실패는 batch.json 자식 status와 run.json ``read.results``."""
    if res.exit_code == EXIT_INTERNAL:  # 추출·카드·리포트 예외(batch.json diagnostics): 캐시하지 않는다
        lines = res.meta.get("diagnostics") or [f"배치 종료 코드 {res.exit_code}"]
        return envelope(tool, "error", data, warnings=warnings,
                        errors=[{"field": None, "code": "internal", "reason": _one_line(lines[0], out)}])
    meta = json.loads((res.dir / "batch.json").read_text(encoding="utf-8"))
    entries = {e["label"]: e for e in meta["children"]}
    at = data.get("v_read") or []
    values: dict[str, dict[str, tuple]] = {}
    runs = []
    for role, child, info in children:
        entry = entries[child.label]
        reads, _ = _child_reads(res.dir, entry)
        results = _read_results(res.dir / entry["path"])
        bad = []
        for cell in info["cells"]:
            vth, i_crit, _, _ = _cell_value(reads, cell)
            values.setdefault(role, {})[cell] = (vth, i_crit, _cell_currents(reads, cell, at)[0] if at else [])
            r = results.get(cell, {})
            status = r.get("status", entry["status"])
            if status != "ok" or vth is None:
                bad.append({"role": role, "pattern": info["pattern"], "cell": cell,
                            "status": status if status != "ok" else entry["status"],
                            "failure": r.get("failure") or {"reason": entry.get("reason")}})
        if entry["status"] != "ok" and not bad:  # 셀 결과 없이 자식이 실패했다
            bad = [{"role": role, "pattern": info["pattern"], "cell": cell, "status": entry["status"],
                    "failure": {"reason": entry.get("reason")}} for cell in info["cells"]]
        runs += bad
    if tool == "evaluate_interference":
        cell = f"wl{data['cell']}"
        vth, i_crit, _ = values["pattern"][cell]
        vth_ref = values.get("reference", values["pattern"])[cell][0]
        result = {"cell": cell, "pattern": data["pattern"], "reference_pattern": reference_code(data["pattern"], data["cell"]),
                  "vth": vth, "vth_ref": vth_ref, "dvth": None if None in (vth, vth_ref) else vth - vth_ref, "i_crit": i_crit}
    else:
        cells = children[0][2]["cells"]
        row = values["pattern"]
        result = {"pattern": data["pattern"], "cells": cells, "vth": [row[c][0] for c in cells],
                  "i_crit": [row[c][1] for c in cells], "v_read": at, "i_read": [row[c][2] for c in cells] if at else []}
    artifacts = {"run_dir": str(rel / "batch" / "eval"), "structures": [str(rel / f"{i['name']}.yaml") for _, _, i in children],
                 "list": str(rel / "list.yaml") if tool == "evaluate_pattern" else None}
    status = "failed" if runs else "ok"
    return envelope(tool, status, data, exit_code=res.exit_code if status == "ok" else None, result=result,
                    artifacts=artifacts, warnings=warnings, failure={"reason": "read", "runs": runs} if runs else None)


def _write_inputs(tool: str, key_dir: Path, data: dict, children: list[Child]) -> None:
    """키 폴더에 input.json·자식 구조 YAML·(pattern만) 목록 list.yaml을 쓴다."""
    (key_dir / "input.json").write_bytes(cache.canonical(data) + b"\n")
    if tool == "evaluate_pattern":
        t = replace(MACARONI, spacing=data["spacing_nm"])
        write_pattern_batch(key_dir, t, [data["pattern"]], STATES, name="list", at=data["v_read"] or None)
        return
    for _, _, info in children:
        (key_dir / f"{info['name']}.yaml").write_text(info["yaml"], encoding="utf-8")


def _cached(key_dir: Path) -> dict | None:
    data = cache.read_result(key_dir)
    if data is None:
        return None
    print(f"sim tool: cache hit {key_dir.name}", file=sys.stderr)
    return json.loads(data)


def run_tool(tool: str, payload: object, *, out: str | Path = "runs", jobs: int | None = None) -> dict:
    """평가 도구 하나를 돌려 봉투를 돌려준다(tools.md 6절). 입력 오류는 폴더를 만들지 않는다. jobs 기본 = 자식 수(키에 들지 않는다)."""
    model, errors = validate_input(tool, payload)
    if errors:
        return envelope(tool, "invalid_input", errors=errors)
    data = cache.normalized(model)
    try:
        children = children_for(tool, data)
    except ValueError as exc:  # 생성기 ValueError와 구조 검사 StructureError(ValueError의 하위)
        return envelope(tool, "invalid_input", errors=[{"field": None, "code": "not_constructible",
                                                        "reason": " ".join(str(exc).split())}])
    out = Path(out)
    warnings = memory_warnings(children)
    rel = PurePosixPath("_tools", tool, cache.cache_key(tool, data, [c.source_text for _, c, _ in children])[:16])
    key_dir = out / rel
    try:
        if (hit := _cached(key_dir)) is not None:
            return hit
        with cache.key_lock(key_dir):
            if (hit := _cached(key_dir)) is not None:  # 잠금을 기다린 사이 다른 프로세스가 끝냈다
                return hit
            cache.clear_partial(key_dir)
            _write_inputs(tool, key_dir, data, children)
            # run_batch는 jobs를 주면 메모리 경고를 stdout에 쓴다(batch.py run_batch). 도구 stdout은 봉투 한 줄뿐이다
            with contextlib.redirect_stdout(sys.stderr):
                res = run_batch([c for _, c, _ in children], key_dir / "batch", name="eval",
                                jobs=len(children) if jobs is None else jobs, pattern=PatternEntry(STATES, False))
            env = _assemble(tool, data, children, res, rel, warnings, out)
            if env["status"] in ("ok", "failed"):
                data_bytes = dumps(env)
                cache.write_result(key_dir, data_bytes)
                return json.loads(data_bytes)
            return env
    except cache.Busy:
        return envelope(tool, "error", data, warnings=warnings, errors=[
            {"field": None, "code": "busy", "reason": f"다른 프로세스가 {rel / cache.LOCK}을 잡고 있다"}])
    except Exception as exc:
        traceback.print_exc(file=sys.stderr)
        return envelope(tool, "error", data, warnings=warnings, errors=[
            {"field": None, "code": "internal", "reason": f"{type(exc).__name__}: {_one_line(str(exc), out)}"}])
