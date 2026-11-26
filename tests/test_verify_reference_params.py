"""참조 솔버 하네스의 파라미터 필터 시험(devsim 없이).

primary run.json의 parameters에 참조 솔버가 모르는 이름(Klaassen 등)이 있어도 ``run_reference``가 예외 없이 ref/를 만들고,
ref run.json parameters에는 참조 솔버 ``Parameters`` 필드 이름만 남는다.
"""

import dataclasses
import json
import shutil
from pathlib import Path

import numpy as np

from opentcad.physics.params import parse_overrides, resolve_material
from opentcad.refsolver import Device1D, Parameters, solve_equilibrium, solve_sweep
from opentcad.results import RunWriter, load_run
from opentcad.structure import load_structure, net_doping
from opentcad.verify import run_reference

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "diode1d.yaml"
UNITS = {"length": "cm", "potential": "V", "concentration": "cm^-3",
         "edge_current_density": "A/cm^2", "terminal_current": "A/cm^2"}
MODELS = ["poisson", "continuity", "srh", "mobility.klaassen"]
BIASES = [0.0, 0.1, 0.2]


def _make_primary(path: Path, structure, resolved: dict) -> None:
    """균일 65노드 격자의 가짜 primary(순방향 0-0.2 V). parameters는 resolved 전체를 run.json에 적는다."""
    x = np.linspace(0.0, 1e-4, 65)
    donors, acceptors = net_doping(structure, "si", x)
    params = Parameters(taun=1e-7, taup=1e-7)
    device = Device1D(x, donors - acceptors, params, ("anode", "cathode"))
    meta = {
        "name": structure.name, "solver": "devsim", "role": "primary", "dimension": 1, "units": UNITS,
        "current_method": "contact_current", "temperature": structure.temperature,
        "parameters": {"Si": {name: p.as_dict() for name, p in resolved.items()}},
        "sweeps": [{"name": "forward", "contact": "anode", "from": 0.0, "to": 0.2, "step": 0.1, "n_requested": 3}],
    }
    writer = RunWriter(path, meta)
    writer.write_input(EXAMPLE.read_text(encoding="utf-8"))
    h = np.diff(x)
    edges = np.stack([np.arange(len(x) - 1), np.arange(1, len(x))], axis=1)
    writer.write_mesh(
        {"si": {"coords": x[:, None], "edges": edges, "elements": edges.copy(), "NodeVolume": device.node_volume,
                "EdgeCouple": 1.0 / h, "EdgeLength": h, "NetDoping": device.net_doping,
                "Donors": donors, "Acceptors": acceptors}},
        {"anode": {"si": np.array([0])}, "cathode": {"si": np.array([len(x) - 1])}},
        region_materials={"si": "Si"}, contact_types={"anode": "ohmic", "cathode": "ohmic"})
    equilibrium = solve_equilibrium(device)
    for k, sol in enumerate(solve_sweep(device, "anode", BIASES, equilibrium)):
        writer.add_point("forward", k, sol.bias, {"anode": sol.currents.anode, "cathode": sol.currents.cathode},
                         {"si": {"Potential": sol.psi, "Electrons": sol.n, "Holes": sol.p}})
    writer.finish_sweep("forward", "ok")
    writer.close("ok")


def test_run_reference_ignores_parameters_the_reference_solver_does_not_know(tmp_path):
    structure = load_structure(EXAMPLE)
    overrides = parse_overrides(structure.physics.params)[0]["Si"] | {"r5": -0.02}  # r5: 참조 솔버에 없는 이름
    resolved = resolve_material("Si", overrides, models=MODELS)
    assert "r5" in resolved and resolved["r5"].source == "input:physics.params" and "mu_max_e" in resolved
    primary = tmp_path / "run"
    _make_primary(primary, structure, resolved)

    run_reference(primary)

    fields = {f.name for f in dataclasses.fields(Parameters)}
    for label in ("ref", "ref-fine"):
        run = load_run(primary / label)
        recorded = run.meta["parameters"]["Si"]
        assert recorded and set(recorded) <= fields, set(recorded) - fields
        assert recorded["taun"] == {"value": 1e-7, "unit": "s", "source": "primary run.json(input:)"}
        assert recorded["mu_n"]["source"] == "opentcad.refsolver.Parameters 기본값"
        assert "r5" not in recorded and "mu_max_e" not in recorded
    children = json.loads((primary / "run.json").read_text(encoding="utf-8"))["children"]
    assert {c["label"] for c in children} == {"ref", "ref-fine"}
    shutil.rmtree(primary)
