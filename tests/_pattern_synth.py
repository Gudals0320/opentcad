"""합성 셀 패턴(pattern)·읽기 대조(read_check) 배치 폴더 도우미(devsim 없음, `_interference_synth.py` 꼴). 계획 mc-m3 할 일 6의 시험이 쓴다.

자식 구조는 생성기(`multicell.patterns.pattern_rule`, `multicell.string.string_structure`)의 검증된 dump이다. 읽기 자식은 run.json
(device.cells·structure·읽기 항목 선언)과 extract.json `reads`(format.md "extract.json")를, 스윕 자식은 run.json과 extract.json `sweeps`를
쓴다. 셀 V_th는 시험이 준 값 그대로이고, 시험의 기대값은 그 입력에서 다시 계산한다.
"""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from pathlib import Path

from opentcad.multicell.patterns import pattern_rule
from opentcad.multicell.string import MACARONI, StringRule, string_structure
from opentcad.results import write_batch_meta
from opentcad.results.extraction import critical_current
from opentcad.structure import Structure, mosfet_geometry
from opentcad.structure.geometry import cell_geometry

STATES = (0.0, -1e19)
FAILED = "equilibrium-at-gate"


def read_structure(code: str, order: Sequence[int] | None = None, name: str | None = None) -> Structure:
    return string_structure(MACARONI, pattern_rule(MACARONI, code, STATES, order=order, name=name))


def sweep_structure(code: str, selected: int) -> Structure:
    rule = StringRule(n_wl=len(code), charges=tuple(STATES[int(d)] for d in code), selected=selected)
    return string_structure(MACARONI, rule)


def _write(path: Path, doc: dict) -> None:
    path.mkdir(parents=True, exist_ok=True)
    (path / "run.json").write_text(json.dumps(doc["run"], ensure_ascii=False), encoding="utf-8")
    (path / "extract.json").write_text(json.dumps(doc["extract"], ensure_ascii=False), encoding="utf-8")


def _device(s: Structure) -> dict:
    contacts = {c.name: c for c in s.contacts}
    cells = sorted((c.name for c in s.contacts if c.type == "oxide"), key=lambda n: contacts[n].y[0])
    return {"kind": "mosfet", "cell": s.device.gate, "cells": cells}


def write_read_child(path: Path, s: Structure, vth: Mapping[str, float | None]) -> None:
    """읽기 자식 하나. vth는 {셀: V_th}이고 None인 셀은 재시작 실패(평가점 없음)다. 셀마다 평가점 4개."""
    entry = s.solve[0]
    results, cells, point = [], [], 1
    for cell in entry.read.cells:
        g = cell_geometry(s, cell)
        i_crit = critical_current(g.L, g.W)
        if vth[cell] is None:
            results.append({"cell": cell, "status": FAILED, "i_crit": i_crit, "points": None, "n_points": 0,
                            "failure": {"reason": FAILED, "details": {}}})
            cells.append({"cell": cell, "i_crit": i_crit, "points": [], "vth": {"error": f"{FAILED}: {FAILED}"}})
            continue
        points = list(range(point, point + 4))
        results.append({"cell": cell, "status": "ok", "i_crit": i_crit, "points": [points[0], points[-1]], "n_points": 4,
                        "failure": None})
        cells.append({"cell": cell, "i_crit": i_crit, "points": points, "vth": {"value": vth[cell], "points": points[1:3]}})
        point += 4
    decl = {"name": entry.name, "contact": None, "from": None, "to": None, "step": None, "n_requested": None,
            "n_converged": point, "bias": entry.bias, "segments": None,
            "read": {"cells": list(entry.read.cells), "start": list(entry.read.start), "results": results}}
    _write(path, {"run": {"device": _device(s), "structure": s.model_dump(mode="json"), "sweeps": [decl]},
                  "extract": {"schema_version": 1, "kind": "opentcad.extraction", "device": {"kind": "mosfet"}, "sweeps": {}, "reads": {entry.name: {"v_d": 0.05, "cells": cells}}}})


def write_sweep_child(path: Path, s: Structure, vth: float) -> None:
    """선택 WL gate 스윕 자식 하나: extract.json의 유일한 게이트 스윕 V_th가 vth다."""
    g = mosfet_geometry(s)
    sweep = {"v_d": 0.05, "points": [1, 2, 3], "vth": {"value": vth, "points": [1, 2]}, "ss": {"error": "합성"}}
    _write(path, {"run": {"device": _device(s), "structure": s.model_dump(mode="json"), "sweeps": []},
                  "extract": {"schema_version": 1, "kind": "opentcad.extraction", "device": {"kind": "mosfet", "L": g.L, "W": g.W}, "i_crit": critical_current(g.L, g.W),
                              "i_floor": 1e-20, "sweeps": {"idvg": sweep}}})


def label(s: Structure) -> str:
    return f"{s.name}.{s.solve[0].name}"


def make_batch(tmp: Path, children: Sequence[tuple[Structure, object]], keys: dict, name: str = "pattern-batch") -> Path:
    """합성 배치 폴더. children은 (구조, 값)이고 값은 읽기 자식이면 {셀: V_th}, 스윕 자식이면 V_th다. keys는 batch.json에 더할 키."""
    batch_dir = Path(tmp) / name
    entries = []
    for s, value in children:
        write = write_read_child if s.solve[0].read is not None else write_sweep_child
        write(batch_dir / label(s), s, value)
        entries.append({"label": label(s), "path": label(s), "structure": s.name, "solve": s.solve[0].name, "status": "ok",
                        "reason": None, "mesh_half": None})
    write_batch_meta(batch_dir, {"schema_version": 1, "kind": "opentcad.batch", "name": name, "status": "ok",
                                 "children": entries, **keys})
    return batch_dir
