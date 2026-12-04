"""합성 스트링 간섭(interference) 배치 폴더 도우미(devsim 없음, `_trap_synth.py` 꼴). 계획 mc-m2 할 일 7의 목록·추출 시험이 쓴다.

자식 구조는 `examples/multicell/<이름>.yaml`(생성기 출력)을 검증한 dump이고 run.json device는 `mosfet_geometry`·`word_lines`
(y 아래끝 오름차순)에서 만든다. C_ox·μ_n은 합성 값이고 eps_r는 `physics.params.MATERIALS` 기본값이다.
곡선은 I_d = I_crit·10^((V_g − V_th)/SS)라 정전류법 V_th가 입력과 같고 I_crit를 낀 두 점의 기울기가 SS다.
점 0(모든 전극 0 V) 필드는 영역마다 (r, z) 격자 노드의 Potential = ψ_sym(r, z) + asym·(2z/Z − 1)이고 ψ_sym은 z 거울 대칭이다.
시험의 기대값은 이 입력과 노트의 식에서 다시 계산한다.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import yaml

from opentcad.physics.params import MATERIALS
from opentcad.results import RunWriter, write_batch_meta
from opentcad.results.extraction import critical_current, write_extraction
from opentcad.structure import Structure, mosfet_geometry, validate_structure
from opentcad.structure.geometry import word_lines
from _batch_synth import gate_grid

EXAMPLES = Path(__file__).resolve().parent.parent / "examples" / "multicell"
SS = 0.1  # V/dec
C_OX = 2.0e-6  # F/cm²
MU_N = 1000.0  # cm²/Vs
FLOOR = 1e-20
Z_FRACTIONS = (0.0, 0.25, 0.5, 0.75, 1.0)  # 점 0 필드 격자의 z/Z


def structure(name: str) -> Structure:
    path = EXAMPLES / f"{name}.yaml"
    return validate_structure(yaml.safe_load(path.read_text(encoding="utf-8")), str(path))


def device(s: Structure) -> dict:
    g = mosfet_geometry(s)
    contacts = {c.name: c for c in s.contacts}
    return {"kind": "mosfet", "channel": "n", "roles": {"gate": s.device.gate, "source": "source", "drain": "drain", "body": None},
            "L": g.L, "t_ox": g.t_ox, "W": g.W, "C_ox": C_OX, "x_j": None, "n_a": g.n_a, "n_d": g.n_d,
            "gate_region": g.gate_region, "semiconductor_region": g.semiconductor_region, "coordinates": "cylindrical",
            "cell": g.cell, "cells": sorted(word_lines(s), key=lambda n: contacts[n].y[0])}


def _parameters() -> dict:
    out = {m: {"eps_r": {"value": MATERIALS[m]["eps_r"].default, "unit": "1", "source": "MATERIALS 기본값"}}
           for m in ("Si", "SiO2", "Si3N4")}
    out["Si"]["mu_n"] = {"value": MU_N, "unit": "cm^2/Vs", "source": "합성 시험 값"}
    return out


def potential(x: np.ndarray, z: np.ndarray, length: float, asym: float) -> np.ndarray:
    """점 0 전위: z 거울 대칭 몫 + asym·(2z/Z − 1)."""
    return 0.3 + 1e5 * x + 0.2 * np.cos(2.0 * math.pi * z / length) + asym * (2.0 * z / length - 1.0)


def _mesh(writer: RunWriter, dump: dict, length: float, drop: bool) -> dict[str, np.ndarray]:
    """영역마다 (x 두 끝) × Z_FRACTIONS 노드. drop이면 ch 영역의 마지막 노드(z = Z)를 뺀다. 영역별 coords를 돌려준다."""
    regions, coords = {}, {}
    for region in dump["regions"]:
        c = np.array([[x, f * length] for x in region["x"] for f in Z_FRACTIONS])
        if drop and region["name"] == "ch":
            c = c[:-1]
        n = len(c)
        edges = np.column_stack((np.arange(n - 1), np.arange(1, n)))
        regions[region["name"]] = {"coords": c, "edges": edges, "elements": np.array([[0, 1, 2]]), "NodeVolume": np.ones(n),
                                   "EdgeCouple": np.ones(n - 1), "EdgeLength": np.ones(n - 1), "NetDoping": np.zeros(n),
                                   "Donors": np.zeros(n), "Acceptors": np.zeros(n)}
        coords[region["name"]] = c
    contacts = {c["name"]: {"ch" if c["type"] == "ohmic" else "box": np.array([0])} for c in dump["contacts"]}
    writer.write_mesh(regions, contacts, region_materials={r["name"]: r["material"] for r in dump["regions"]},
                      contact_types={c["name"]: c["type"] for c in dump["contacts"]})
    return coords


def write_string_child(path: Path, name: str, vth: float, *, asym: float = 0.0, drop: bool = False) -> Path:
    """예제 구조 하나의 합성 자식 run 폴더(run.json·mesh.npz·iv.csv·점 0 필드)와 extract.json. 정전류법 V_th는 `vth`다."""
    s = structure(name)
    dump = s.model_dump(mode="json", by_alias=True)
    dev = device(s)
    solve = dump["solve"][0]
    decl = {"name": solve["name"], **{k: solve["sweep"][k] for k in ("contact", "from", "to", "step", "segments")},
            "bias": solve["bias"]}
    decl["n_requested"] = len(gate_grid(decl)) + 1
    writer = RunWriter(path, {
        "name": path.name, "solver": "devsim", "role": "primary", "dimension": 2, "device": dev,
        "units": {"length": "cm", "potential": "V", "terminal_current": "A"}, "current_method": "contact_current",
        "temperature": 300.0, "parameters": _parameters(), "structure": dump, "sweeps": [decl],
    })
    writer.write_input("# 합성 자식 입력\n")
    length = max(r["y"][1] for r in dump["regions"])
    coords = _mesh(writer, dump, length, drop)
    names = [c["name"] for c in dump["contacts"]]
    zero = dict.fromkeys(names, 0.0)

    def currents(i: float) -> dict:
        return {n: (i, 0.0, i) if n == "drain" else (-i, 0.0, -i) if n == "source" else (0.0, 0.0, 0.0) for n in names}

    fields = {r: {"Potential": potential(c[:, 0], c[:, 1], length, asym)} for r, c in coords.items()}
    writer.add_point(decl["name"], 0, zero, currents(FLOOR), fields)
    i_crit = critical_current(dev["L"], dev["W"])
    for k, vg in enumerate(gate_grid(decl), start=1):
        bias = {**zero, **decl["bias"], decl["contact"]: float(vg)}
        writer.add_point(decl["name"], k, bias, currents(float(i_crit * 10.0 ** ((vg - vth) / SS))), {})
    writer.finish_sweep(decl["name"], "ok")
    writer.close("ok")
    write_extraction(path)
    return path


def make_interference_batch(tmp: Path, vth: dict[str, float], block: dict, *, asym: dict[str, float] | None = None,
                            drop: tuple[str, ...] = (), failed: tuple[str, ...] = ()) -> Path:
    """합성 간섭 배치 폴더. vth는 {예제 이름: V_th}, 레이블은 `<이름>.idvg`, block은 batch.json `interference` 그대로다.

    asym은 {이름: 점 0 전위 비대칭 크기}, drop의 자식은 ch 영역 노드 하나를 빼고, failed의 자식은 폴더 없이 status failed다.
    """
    batch_dir = Path(tmp) / "interference-batch"
    batch_dir.mkdir(parents=True)
    children = []
    for name, value in vth.items():
        label = f"{name}.idvg"
        if name not in failed:
            write_string_child(batch_dir / label, name, value, asym=(asym or {}).get(name, 0.0), drop=name in drop)
        children.append({"label": label, "path": label, "structure": name, "solve": "idvg",
                         "status": "failed" if name in failed else "ok"})
    write_batch_meta(batch_dir, {"schema_version": 1, "kind": "opentcad.batch", "name": "interference-batch", "status": "ok",
                                 "children": children, "interference": block})
    return batch_dir
