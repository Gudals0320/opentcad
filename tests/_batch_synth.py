"""합성 배치 폴더 도우미(devsim 없음). 계획 E-7의 배치 출력 폴더를 지수 I-V 곡선으로 만든다.

시험 `test_results_batch.py`(할 일 10)와 배치 카드·리포트 시험(할 일 12·13)이 같이 쓴다.
자식 run 폴더는 `RunWriter`로 쓰고(run.json·iv.csv·mesh.npz·solver_log.csv) `write_extraction`으로 extract.json을 만든다.
전류는 I_d = I_crit(L) · 10^((V_g − V_th)/S)이라 정전류법 V_th가 쓴 값과 같다.

자식 한 행(rows의 원소)의 키:
    L, v_d, vth   필수(cm, V, V)
    label         자식 레이블. 기본 `default_label(L, v_d)`
    ss_mv, floor  곡선의 SS(mV/dec, 기본 80), 열평형 점의 전극 전류 크기 = I_floor(기본 0)
    device, structure, sweep, meta
                  run.json의 device·structure·게이트 스윕 선언·최상위(temperature, parameters)에 덮어쓸 키(얕은 갱신).
                  sweep에 segments를 주면 그 구간 목록으로 격자를 만든다
    no_extract    True면 extract.json을 쓰지 않는다
`failed`·`mesh_half`는 행 번호 또는 레이블로 고른다.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Iterable, Mapping
from pathlib import Path

import numpy as np

from opentcad.results import RunWriter, register_child, write_batch_meta
from opentcad.results.extraction import critical_current, write_extraction

V_LIN = 0.05
V_DD = 1.5
BATCH_NAME = "synth-batch"
CONTACTS = ("gate", "source", "drain", "body")
ROLES = {"gate": "gate", "source": "source", "drain": "drain", "body": "body"}
SD_LENGTH = 0.5e-4  # source·drain n+ 상자 길이
OVERLAP = 0.1e-4  # 게이트 겹침
SI_DEPTH = 1.0e-4
C_OX_PER_TOX = 3.4515e-13  # C_ox = 이 값 / t_ox [F/cm²]


def default_label(length: float, v_d: float) -> str:
    return f"L{length * 1e4:g}um.vd{v_d:g}"


def _device(length: float, over: Mapping) -> dict:
    t_ox = over.get("t_ox", 1.0e-6)
    return {
        "kind": "mosfet", "channel": "n", "roles": dict(ROLES), "L": length, "t_ox": t_ox, "W": 1.0,
        "C_ox": C_OX_PER_TOX / t_ox, "x_j": 1.0e-5, "n_a": 1.0e17, "n_d": 1.0e20,
        "gate_region": "ox", "semiconductor_region": "si", **over,
    }


def _structure(label: str, device: Mapping, over: Mapping) -> dict:
    length, t_ox = device["L"], device["t_ox"]
    width = length + 2.0 * SD_LENGTH
    x_drain = SD_LENGTH + length
    gate = [SD_LENGTH - OVERLAP, x_drain + OVERLAP]
    doping = [
        {"region": "si", "species": "acceptor", "profile": "uniform", "conc": device["n_a"],
         "x": [0.0, width], "y": [0.0, SI_DEPTH], "z": None},
        {"region": "si", "species": "donor", "profile": "uniform", "conc": device["n_d"],
         "x": [0.0, SD_LENGTH], "y": [0.0, device["x_j"]], "z": None},
        {"region": "si", "species": "donor", "profile": "uniform", "conc": device["n_d"],
         "x": [x_drain, width], "y": [0.0, device["x_j"]], "z": None},
    ]
    contacts = [
        {"name": "gate", "type": "oxide", "x": list(gate), "y": -t_ox, "z": None},
        {"name": "source", "type": "ohmic", "x": [0.0, gate[0]], "y": 0.0, "z": None},
        {"name": "drain", "type": "ohmic", "x": [gate[1], width], "y": 0.0, "z": None},
        {"name": "body", "type": "ohmic", "x": [0.0, width], "y": SI_DEPTH, "z": None},
    ]
    return {
        "name": label, "dimension": 2, "temperature": 300.0,
        "device": {"kind": "mosfet", "channel": "n", **ROLES},
        "mesh": {"x": [{"at": 0.0, "spacing": 1e-6}, {"at": width, "spacing": 1e-6}],
                 "y": [{"at": -t_ox, "spacing": 1e-7}, {"at": SI_DEPTH, "spacing": 1e-6}]},
        "regions": [{"name": "si", "material": "Si", "x": [0.0, width], "y": [0.0, SI_DEPTH], "z": None},
                    {"name": "ox", "material": "SiO2", "x": list(gate), "y": [-t_ox, 0.0], "z": None}],
        "doping": doping, "contacts": contacts,
        "physics": {"models": ["poisson", "continuity", "srh", "mobility.constant"], "params": None},
        **over,
    }


def _parameters() -> dict:
    def value(v: float, unit: str) -> dict:
        return {"value": v, "unit": unit, "source": "합성 시험 값"}

    return {"Si": {"eps_r": value(11.7, "1"), "n_i": value(1.0e10, "cm^-3")},
            "SiO2": {"eps_r": value(3.9, "1")}}


def gate_grid(decl: Mapping) -> np.ndarray:
    """스윕 선언의 게이트 격자. segments가 있으면 구간 목록, 없으면 (from, to, step) 하나."""
    pieces = decl["segments"] or [{"from": decl["from"], "to": decl["to"], "step": decl["step"]}]
    grid = [pieces[0]["from"]]
    for piece in pieces:
        n = round((piece["to"] - piece["from"]) / piece["step"])
        grid += [round(piece["from"] + k * piece["step"], 12) for k in range(1, n + 1)]
    return np.array(grid)


def _gate_decl(v_d: float, over: Mapping) -> dict:
    decl = {"name": "idvg", "contact": "gate", "from": 0.0, "to": 2.5, "step": 0.05, "bias": {"drain": v_d},
            "segments": None, **over}
    if decl["segments"]:
        decl["to"], decl["step"] = decl["segments"][-1]["to"], None
    decl["n_requested"] = len(gate_grid(decl)) + (1 if decl["bias"] else 0)
    return decl


def _write_mesh(writer: RunWriter) -> None:
    def region() -> dict:
        return {"coords": np.array([[0.0, 0.0], [1e-6, 0.0], [0.0, 1e-6]]), "edges": np.array([[0, 1], [1, 2], [0, 2]]),
                "elements": np.array([[0, 1, 2]]), "NodeVolume": np.ones(3), "EdgeCouple": np.ones(3),
                "EdgeLength": np.ones(3), "NetDoping": np.zeros(3), "Donors": np.zeros(3), "Acceptors": np.zeros(3)}

    writer.write_mesh(
        {"si": region(), "ox": region()},
        {"gate": {"ox": np.array([0])}, "source": {"si": np.array([0])}, "drain": {"si": np.array([1])},
         "body": {"si": np.array([2])}},
        region_materials={"si": "Si", "ox": "SiO2"},
        contact_types={"gate": "oxide", "source": "ohmic", "drain": "ohmic", "body": "ohmic"},
    )


def _currents(drain: float) -> dict[str, tuple[float, float, float]]:
    return {"gate": (0.0, 0.0, 0.0), "source": (-drain, 0.0, -drain), "drain": (drain, 0.0, drain),
            "body": (0.0, 0.0, 0.0)}


def write_child_run(path: Path, name: str, role: str, row: Mapping, *, vth: float | None = None, failed: bool = False) -> Path:
    """합성 자식 run 폴더 하나(run.json·mesh.npz·iv.csv·solver_log.csv). extract.json은 쓰지 않는다."""
    length, v_d = row["L"], row["v_d"]
    device = _device(length, row.get("device", {}))
    decl = _gate_decl(v_d, row.get("sweep", {}))
    meta = {
        "name": name, "solver": "devsim", "role": role, "dimension": 2, "device": device,
        "units": {"length": "cm", "potential": "V", "concentration": "cm^-3", "edge_current_density": "A/cm^2",
                  "terminal_current": "A/cm"},
        "current_method": "contact_current", "temperature": 300.0, "parameters": _parameters(),
        "structure": _structure(name, device, row.get("structure", {})),
        "sweeps": [decl], **row.get("meta", {}),
    }
    writer = RunWriter(path, meta)
    writer.write_input("# 합성 자식 입력\n")
    _write_mesh(writer)
    zero = {c: 0.0 for c in CONTACTS}
    writer.add_point("idvg", 0, zero, _currents(row.get("floor", 0.0)), {})
    if failed:
        writer.finish_sweep("idvg", "failed", {"target_bias": 2.5, "last_converged_bias": 0.0, "last_step": 0.0,
                                               "attempts": 1, "reason": "min_step"})
        writer.close("failed")
        return Path(path)
    i_crit = critical_current(length)
    slope = row.get("ss_mv", 80.0) * 1e-3
    vth = row["vth"] if vth is None else vth
    for k, vg in enumerate(gate_grid(decl), start=1):
        bias = {**zero, **decl["bias"], "gate": float(vg)}
        writer.add_point("idvg", k, bias, _currents(float(i_crit * 10.0 ** ((vg - vth) / slope))), {})
    writer.finish_sweep("idvg", "ok")
    writer.close("ok")
    return Path(path)


def _pick(mapping: Mapping | Iterable, index: int, label: str):
    """행 번호 또는 레이블로 고른 값. mapping이면 값(없으면 None), 아니면 포함 여부(bool)."""
    if isinstance(mapping, Mapping):
        return mapping.get(label, mapping.get(index))
    return index in mapping or label in mapping


def make_batch(tmp: str | Path, rows: list[Mapping], *, failed: Iterable = (), mesh_half: Mapping | None = None,
               child_reports: bool = True) -> Path:
    """tmp/synth-batch/ 배치 폴더를 만들어 돌려준다(batch.json, 자식 폴더, batch-extract.json은 아직 없다).

    failed: 실패 자식(행 번호 또는 레이블). run.json은 status failed이고 extract.json이 없으며 `<label>.error.txt`가 있다.
    mesh_half: {행 번호 또는 레이블: {"vth": 반분 V_th(기본 기준과 같음), "failed": True}}. 있으면 mesh_check true이고
    그 자식 아래 mesh-half/ 실행(role mesh-half, extract.json 포함)을 쓴다. failed면 `<label>/mesh-half.error.txt`만 쓴다.
    child_reports: True면 모든 자식 폴더에 빈 report.html을 만든다(배치 리포트의 자식 링크가 걸리는 조건).
    """
    batch_dir = Path(tmp) / BATCH_NAME
    batch_dir.mkdir(parents=True)
    (batch_dir / "input.yaml").write_text(f"batch_version: 1\nname: {BATCH_NAME}\nchildren: []\n", encoding="utf-8")
    children = []
    for index, row in enumerate(rows):
        label = row.get("label") or default_label(row["L"], row["v_d"])
        is_failed = bool(_pick(list(failed), index, label))
        run_dir = write_child_run(batch_dir / label, label, "primary", row, failed=is_failed)
        if child_reports:
            (run_dir / "report.html").write_text("", encoding="utf-8")
        entry = {"label": label, "path": label, "structure": f"{label}.yaml", "solve": "idvg",
                 "status": "failed" if is_failed else "ok", "exit_code": 1 if is_failed else 0,
                 "reason": "수렴 실패(합성)" if is_failed else None, "mesh_half": None}
        if is_failed:
            (batch_dir / f"{label}.error.txt").write_text("수렴 실패(합성)\n", encoding="utf-8")
        elif not row.get("no_extract"):
            write_extraction(run_dir)
        half = None if mesh_half is None else _pick(mesh_half, index, label)
        if half is not None and not is_failed:
            if half.get("failed"):
                (run_dir / "mesh-half.error.txt").write_text("반분 메쉬 수렴 실패(합성)\n", encoding="utf-8")
                entry["mesh_half"] = {"path": f"{label}/mesh-half", "status": "failed", "reason": "수렴 실패(합성)"}
            else:
                half_dir = write_child_run(run_dir / "mesh-half", "mesh-half", "mesh-half", row, vth=half.get("vth"))
                write_extraction(half_dir)
                register_child(run_dir, "mesh-half", "mesh-half", "mesh-half")
                entry["mesh_half"] = {"path": f"{label}/mesh-half", "status": "ok", "reason": None}
        children.append(entry)
    ok = all(c["status"] == "ok" and (c["mesh_half"] is None or c["mesh_half"]["status"] == "ok") for c in children)
    write_batch_meta(batch_dir, {
        "schema_version": 1, "kind": "opentcad.batch", "batch_version": 1, "name": BATCH_NAME,
        "status": "ok" if ok else "failed", "mesh_check": mesh_half is not None,
        "parallel": {"jobs": 1, "threads": 1, "core_budget": 1}, "children": children,
        "provenance": {"created": "2026-01-01T00:00:00+00:00", "wall_time_s": 0.0, "host": "synth", "versions": {}},
    })
    return batch_dir


def edit_run_json(run_dir: str | Path, mutate: Callable[[dict], None]) -> None:
    """자식 run.json 한 줄을 시험용으로 바꾼다(mutate가 읽은 dict를 제자리에서 고친다)."""
    path = Path(run_dir) / "run.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    mutate(doc)
    path.write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8")


def write_batch_verify(batch_dir: str | Path, cards: list[dict] | None = None) -> Path:
    """batch_dir/verify.json(schema_version 1, E-12 꼴)을 쓴다. cards는 `Card` 필드를 가진 dict 목록이다(기본 S4-1…S4-3 통과)."""
    if cards is None:
        cards = [{"id": card_id, "title": f"합성 {card_id}", "passed": True, "value": 1.0, "limit": 1.0, "unit": "",
                  "details": {}, "severity": "error"} for card_id in ("S4-1", "S4-2", "S4-3")]
    doc = {"schema_version": 1, "cards": cards,
           "diagnostics": {"premises": {}, "extraction": "batch-extract.json"}}
    path = Path(batch_dir) / "verify.json"
    path.write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8")
    return path


def _compare_mesh(writer: RunWriter, diode: bool) -> None:
    def region(coords, *, donor=0, acceptor=0):
        n = len(coords)
        edges = np.column_stack((np.arange(n - 1), np.arange(1, n)))
        donors, acceptors = np.broadcast_to(donor, n), np.broadcast_to(acceptor, n)
        return {"coords": np.array(coords), "edges": edges, "elements": edges, "NodeVolume": np.ones(n),
                "EdgeCouple": np.ones(n - 1), "EdgeLength": np.ones(n - 1), "NetDoping": donors - acceptors,
                "Donors": donors, "Acceptors": acceptors}

    if diode:
        si = region([[0.0], [2e-5], [3.5e-5], [5e-5], [1e-4]], donor=[0, 0, 0, 1e20, 1e20],
                    acceptor=[1e17, 1e17, 1e17, 1e17, 0])
        writer.write_mesh({"si": si}, {"anode": {"si": [0]}, "cathode": {"si": [4]}},
                          region_materials={"si": "Si"}, contact_types={c: "ohmic" for c in ("anode", "cathode")})
    else:
        # x 동률인 계면 두 노드와 x는 더 가깝지만 y 허용치 밖인 노드.
        dx = 2.0**-20
        si = region([[2 * dx, 5e-13], [6 * dx, 0.0], [4 * dx, 4e-12]])
        ox = region([[0.0, 0.0], [8 * dx, 0.0]])
        writer.write_mesh({"si": si, "ox": ox},
                          {"gate": {"ox": [0]}, "source": {"si": [0]}, "drain": {"si": [1]}, "body": {"si": [2]}},
                          region_materials={"si": "Si", "ox": "SiO2"},
                          contact_types={c: "oxide" if c == "gate" else "ohmic" for c in CONTACTS})


def _write_compare_run(path: Path, case: str, on: bool, failed: bool) -> str:
    diode = case in {"bgn", "fd", "ii-diode", "dg-diode"}
    sweep, contact = ("forward", "anode") if diode else ("idvg", "gate")
    end, step = (0.8, 0.1) if diode else (2.5, 0.01) if case == "dg" else (1.5, 1.5)
    vd = 0.05 if case in {"vs-lin", "dg"} else V_DD
    nd = 1e20 if case in {"bgn", "fd"} else 1e17
    structure = {"doping": [
        {"region": "si", "species": "acceptor", "conc": 1e17, "x": [0.0, 5e-5]},
        {"region": "si", "species": "donor", "conc": nd, "x": [5e-5, 1e-4]},
    ]} if diode else _structure(path.name, _device(2e-4 if case == "dg" else 0.5e-4, {}), {})
    writer = RunWriter(path, {
        "name": path.name, "solver": "devsim", "role": "primary", "dimension": 1 if diode else 2,
        "device": {"kind": "diode"} if diode else _device(2e-4 if case == "dg" else 0.5e-4, {}),
        "units": {"terminal_current": "A/cm^2" if diode else "A/cm"},
        "current_method": "contact_current", "temperature": 300.0, "parameters": _parameters(), "structure": structure,
        "sweeps": [{"name": sweep, "contact": contact, "from": 0.0, "to": end, "step": step,
                    "n_requested": round(end / step) + 1 + (not diode), "bias": None if diode else {"drain": vd}}],
    })
    _compare_mesh(writer, diode)
    zero = dict.fromkeys(("anode", "cathode") if diode else CONTACTS, 0.0)

    def point(k, bias, current, body=0.0, fields=None):
        totals = ({"anode": current, "cathode": -current} if diode
                  else {"gate": 0.0, "body": body, "drain": current, "source": -current - body})
        writer.add_point(sweep, k, {**zero, **bias}, {c: (i, 0.0, i) for c, i in totals.items()}, fields or {})

    psi = [0.0625, 0.25, 0.75, 0.75, 1.25] if on else [0.0, 0.125, 0.25, 0.5, 1.0]
    point(0, {}, 1e-4 if case == "ii-diode" else 0.0,
          fields={"si": {"Potential": np.array(psi)}} if case == "fd" else None)
    if not failed:
        if diode:
            for k in range(1, 9):
                off = 0.0625 if k == 1 and case == "ii-diode" else float(2 ** k)
                factor = {"bgn": {5: 1.5}, "ii-diode": {1: 4, 2: 1.25, 7: 4},
                          "dg-diode": {2: 4, 5: 0.875, 7: 4}}.get(case, {}).get(k, 1.0)
                point(k, {"anode": round(k * step, 12)}, off * factor if on else off)
        elif case == "dg":
            for k in range(251):
                vg = round(k * step, 12)
                vth = 0.875 if on else 0.75
                current = critical_current(2e-4) * 2.0 ** (8 * (vg - vth))
                fields = {"si": {"Electrons": np.array([4.0, 32.0, 128.0] if on else [8.0, 8.0, 8.0])}}
                point(k + 1, {"gate": vg, "drain": vd}, current, fields=fields if k == 250 else None)
        else:
            if case == "vs":
                # 먼저 쓴 정확한 V_g 행보다 작은 번호를 고르되 V_d도 맞아야 한다.
                point(5, {"gate": 1.5, "drain": vd}, 64.0)
                point(1, {"gate": 1.5, "drain": 0.05}, 128.0)
                point(6, {"gate": 1.5 + 2e-9, "drain": vd}, 256.0)
            else:
                point(1, {"gate": 0.0, "drain": vd}, 1.0)
            current = ({"vs": 6.0, "vs-lin": 9.0, "ii": 10.0}[case] if on else 8.0)
            point(2, {"gate": 1.5 + (5e-10 if case == "vs" else 0.0), "drain": vd}, current,
                  body=(-2.0 if on else 1.0) if case == "ii" else 0.0)
    writer.finish_sweep(sweep, "failed" if failed else "ok")
    writer.close("failed" if failed else "ok")
    return sweep


COMPARISON_CASES = {
    "vs": ("velocity_saturation.philips", False), "vs-lin": ("velocity_saturation.philips", True),
    "bgn": ("bandgap_narrowing.slotboom", False), "fd": ("statistics.fermi_dirac", False),
    "ii": ("impact_ionization.vanoverstraeten", False), "ii-diode": ("impact_ionization.vanoverstraeten", True),
    "dg": ("density_gradient.electron", False), "dg-diode": ("density_gradient.electron", True),
}


def make_comparison_batch(tmp: str | Path, cases: Iterable[str] = COMPARISON_CASES, *, failed: Iterable[str] = ()) -> Path:
    """B-12 양마다 손으로 대조할 수 있는 비교 배치. failed에는 `<case>-off`/`<case>-on` 레이블을 쓴다."""
    batch = Path(tmp) / "synth-compare"
    batch.mkdir(parents=True)
    compare, children = [], []
    failed = set(failed)
    for case in cases:
        model, invariant = COMPARISON_CASES[case]
        pair = {mode: f"{case}-{mode}" for mode in ("off", "on")}
        compare.append({"model": model, **pair, "invariant": invariant})
        for mode, label in pair.items():
            is_failed = label in failed
            solve = _write_compare_run(batch / label, case, mode == "on", is_failed)
            children.append({"label": label, "path": label, "solve": solve, "status": "failed" if is_failed else "ok",
                             "reason": f"수렴 실패(합성): {batch / label}" if is_failed else None})
    write_batch_meta(batch, {"schema_version": 1, "kind": "opentcad.batch", "batch_version": 1,
                             "name": batch.name, "status": "failed" if failed else "ok",
                             "compare": compare, "children": children})
    return batch
