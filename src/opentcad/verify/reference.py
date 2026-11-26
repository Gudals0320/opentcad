"""참조 솔버 하네스: primary 실행에서 같은 노드 실행(ref/)과 세분 실행(ref-fine/)을 만든다.

- ref/(role reference-same-nodes): primary mesh.npz의 노드 좌표와 NetDoping을 그대로 받는다. 파라미터는
  refsolver ``Parameters`` 기본값에 primary run.json의 ``input:`` 출처 값과 온도만 덮어쓴다(opentcad 파라미터 표를
  참조 솔버에 통째로 넘기지 않는다). 스윕마다 primary iv.csv의 point·바이어스를 그대로 목표로 푼다.
- ref-fine/(role reference-fine): 같은 노드를 두 번 반분(``refine_nodes(x, 2)``)하고 도핑은 primary input.yaml에서
  ``net_doping``으로 다시 평가한다.
둘 다 primary와 같은 결과 형식으로 쓰고 primary run.json children에 올린다. devsim을 import하지 않는다.

참조 솔버는 상수 이동도·SRH 물리(``refsolver/params.py``)만 푼다. primary의 ``physics.models``가 그 조합과 다르면
(srh를 끄거나 Klaassen을 켠 실행) ``run_reference``는 ref/를 만들지 않는다. 카드 쪽 처리는 ``cards.run_cards``다.
"""

from __future__ import annotations

import dataclasses
import json
import os
import shutil
from pathlib import Path

import numpy as np

from opentcad.physics.params import MATERIALS
from opentcad.refsolver import (
    Device1D,
    Parameters,
    RefSolverError,
    edge_currents,
    edge_spread,
    recombination,
    refine_nodes,
    solve_equilibrium,
    solve_sweep,
)
from opentcad.results import Run, RunWriter, load_run
from opentcad.structure import load_structure, net_doping

TOL = 1e-10
MAX_ITERATIONS = 50
MIN_STEP = 1e-4
MAX_RETRIES = 8
REFINE_LEVELS = 2  # 257 -> 1025 노드(S1-6)

SAME_NODES = ("ref", "reference-same-nodes")
FINE = ("ref-fine", "reference-fine")

# 참조 솔버가 푸는 물리: Poisson·연속, 상수 이동도, SRH(refsolver/params.py의 mu_n·mu_p, taun·taup).
REFERENCE_MODELS = frozenset({"poisson", "continuity", "srh", "mobility.constant"})


def reference_applicable(primary: Run) -> tuple[bool, str]:
    """(참조 솔버·해석식을 쓸 수 있는가, 쓸 수 없을 때의 까닭). primary input.yaml의 ``physics.models`` 집합이 REFERENCE_MODELS와 같을 때만 참이다."""
    models = set(load_structure(primary.path / "input.yaml").physics.models)
    if models == REFERENCE_MODELS:
        return True, ""
    return False, f"참조 솔버·해석식은 {sorted(REFERENCE_MODELS)} 조합만 푼다(이 실행: {sorted(models)})"


def single_region(primary: Run) -> str:
    if len(primary.mesh.regions) != 1:
        raise ValueError(f"참조 솔버는 영역 하나인 1D 실행만 받는다: 영역 {list(primary.mesh.regions)}")
    region = next(iter(primary.mesh.regions.values()))
    if region.coords.shape[1] != 1:
        raise ValueError(f"참조 솔버는 1D 실행만 받는다: 좌표 차원 {region.coords.shape[1]}")
    return region.name


def end_contacts(primary: Run, region: str, n_nodes: int) -> tuple[str, str]:
    """(x[0] 쪽 전극 이름, x[-1] 쪽 전극 이름). Device1D.contacts 순서다."""
    found: dict[int, str] = {}
    for name, per_region in primary.mesh.contacts.items():
        for node in per_region.get(region, ()):
            found[int(node)] = name
    if set(found) != {0, n_nodes - 1}:
        raise ValueError(f"전극이 양끝 노드에 하나씩 있어야 한다: 전극 노드 {sorted(found)}")
    return found[0], found[n_nodes - 1]


def _parameters(primary: Run, material: str) -> tuple[Parameters, set[str]]:
    """Parameters 기본값 + primary의 ``input:`` 출처 값 + 온도. (파라미터, 덮어쓴 이름)."""
    temperature = primary.meta.get("temperature")
    if temperature is None:
        raise ValueError("primary run.json에 temperature가 없다")
    table = (primary.meta.get("parameters") or {}).get(material, {})
    fields = {f.name for f in dataclasses.fields(Parameters)}
    overrides = {
        name: entry["value"]
        for name, entry in table.items()
        if name in fields and str(entry["source"]).startswith("input:")
    }
    return Parameters(T=float(temperature), **overrides), set(overrides)


def _parameter_record(params: Parameters, material: str, overridden: set[str]) -> dict:
    fields = {f.name for f in dataclasses.fields(Parameters)}
    record = {}
    for name, spec in MATERIALS[material].items():
        if name not in fields:  # 참조 솔버가 모르는 모델 파라미터(Klaassen 등)
            continue
        source = "primary run.json(input:)" if name in overridden else "opentcad.refsolver.Parameters 기본값"
        record[name] = {"value": getattr(params, name), "unit": spec.display_unit, "source": source}
    return {material: record}


def _write_run(
    out: Path,
    *,
    name: str,
    role: str,
    primary: Run,
    region: str,
    material: str,
    device: Device1D,
    donors: np.ndarray,
    acceptors: np.ndarray,
    params: Parameters,
    overridden: set[str],
) -> None:
    """device를 primary의 모든 스윕(point·바이어스 그대로)으로 풀어 out에 쓴다."""
    contact_meta = primary.meta["mesh"]["contacts"]
    meta = {
        "name": name,
        "solver": "refsolver",
        "role": role,
        "dimension": 1,
        "units": primary.meta["units"],
        "current_method": "recombination_integral",
        "temperature": params.T,
        "parameters": _parameter_record(params, material, overridden),
        "solver_settings": {"tol": TOL, "max_iterations": MAX_ITERATIONS, "min_step": MIN_STEP,
                            "max_retries": MAX_RETRIES},
        "sweeps": [{k: decl[k] for k in ("name", "contact", "from", "to", "step", "n_requested")}
                   for decl in primary.meta["sweeps"]],
    }
    writer = RunWriter(out, meta)
    writer.write_input((primary.path / "input.yaml").read_text(encoding="utf-8"))
    n_nodes = device.n_nodes
    h = device.edge_length
    edges = np.stack([np.arange(n_nodes - 1), np.arange(1, n_nodes)], axis=1)
    left, right = device.contacts
    writer.write_mesh(
        {region: {
            "coords": device.x[:, None], "edges": edges, "elements": edges.copy(),
            "NodeVolume": device.node_volume, "EdgeCouple": 1.0 / h, "EdgeLength": h,
            "NetDoping": device.net_doping, "Donors": donors, "Acceptors": acceptors}},
        {c["name"]: {region: np.array([0 if c["name"] == left else n_nodes - 1])} for c in contact_meta},
        region_materials={region: material},
        contact_types={c["name"]: c["type"] for c in contact_meta},
    )

    equilibrium = solve_equilibrium(device, max_iterations=MAX_ITERATIONS, tol=TOL)
    writer.log_attempt(sweep="equilibrium", attempt=0, converged=True, iterations=equilibrium.iterations)
    spread: dict[str, list[float]] = {}
    status = "ok"
    for decl in primary.meta["sweeps"]:
        sweep, contact = decl["name"], decl["contact"]
        source = primary.sweeps[sweep].columns
        last, failure, spread[sweep] = equilibrium, None, []
        for attempt, (point, target) in enumerate(zip(source["point"], source[f"V_{contact}"]), start=1):
            try:
                last = solve_sweep(device, contact, [float(target)], last, min_step=MIN_STEP,
                                   max_retries=MAX_RETRIES, max_iterations=MAX_ITERATIONS, tol=TOL)[0]
            except RefSolverError as exc:
                failure = {"target_bias": float(target), "last_converged_bias": last.bias[contact],
                           "last_step": None, "attempts": None, "reason": f"exception: {exc}"}
                break
            jn, jp = edge_currents(device, last.psi, last.n, last.p)
            writer.add_point(
                sweep, int(point), last.bias,
                {left: last.currents.anode, right: last.currents.cathode},
                {region: {"Potential": last.psi, "Electrons": last.n, "Holes": last.p,
                          "USRH": recombination(device, last.n, last.p),
                          "ElectronCurrent": jn, "HoleCurrent": jp}},
            )
            writer.log_attempt(sweep=sweep, attempt=attempt, point=int(point), contact=contact,
                               bias=last.bias[contact], converged=last.converged, iterations=last.iterations)
            spread[sweep].append(edge_spread(device, last.psi, last.n, last.p))
        writer.finish_sweep(sweep, "failed" if failure else "ok", failure)
        if failure:
            status = "failed"
    writer.close(status, diagnostics={"edge_spread": spread})


def _add_children(primary_dir: Path, children: list[dict]) -> None:
    """primary run.json의 children에 같은 label을 바꿔 넣는다. 임시 파일에 쓴 뒤 os.replace(원자적)."""
    path = primary_dir / "run.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    labels = {c["label"] for c in children}
    doc["children"] = [c for c in doc["children"] if c["label"] not in labels] + children
    tmp = primary_dir / "run.json.tmp"
    with tmp.open("w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, allow_nan=False, indent=2)
        fh.write("\n")
    os.replace(tmp, path)


def run_reference(primary_dir: Path) -> None:
    """primary_dir에 ref/(같은 노드)와 ref-fine/(두 번 반분)을 만들고 run.json children에 올린다.

    참조 솔버가 풀 수 없는 모델 조합(``reference_applicable``이 거짓)이면 아무것도 만들지 않고 돌아간다.
    """
    primary_dir = Path(primary_dir)
    primary = load_run(primary_dir)
    if not reference_applicable(primary)[0]:
        return
    region = single_region(primary)
    material = primary.mesh.regions[region].material
    x = primary.mesh.regions[region].coords[:, 0]
    contacts = end_contacts(primary, region, len(x))
    params, overridden = _parameters(primary, material)

    structure = load_structure(primary_dir / "input.yaml")
    if region not in {r.name for r in structure.regions}:
        raise ValueError(f"input.yaml에 영역 {region}이 없다")
    x_fine = refine_nodes(x, REFINE_LEVELS)
    donors_fine, acceptors_fine = net_doping(structure, region, x_fine)

    static = primary.mesh.regions[region].static
    cases = (
        (SAME_NODES, Device1D(x, static["NetDoping"], params, contacts), static["Donors"], static["Acceptors"]),
        (FINE, Device1D(x_fine, donors_fine - acceptors_fine, params, contacts), donors_fine, acceptors_fine),
    )
    children = []
    for (label, role), device, donors, acceptors in cases:
        out = primary_dir / label
        if out.exists():
            shutil.rmtree(out)
        _write_run(out, name=f"{primary.meta['name']}-{label}", role=role, primary=primary, region=region,
                   material=material, device=device, donors=donors, acceptors=acceptors,
                   params=params, overridden=overridden)
        children.append({"label": label, "path": label, "role": role})
    _add_children(primary_dir, children)
