"""절연체-절연체 계면(interfaces.md 식 4): 직교 2D 스택 Si/SiO2/Si3N4/SiO2(수직 gate)를 DEVSIM으로 푼다.

y 방향으로 균일한(전극이 y 전체를 덮는) 스택이라 해는 x만의 함수이고, 전하 없는 절연체에서 D = ε·E가 층마다 같다
(직렬 평판: D = (ψ_s − V_g)/Σ t_i/ε_i, ψ_s는 Si 표면 전위). 2D 비 mosfet 구조라 구조 검사를 거치지 않고 schema로만 읽는다.
"""

from __future__ import annotations

import numpy as np
import pytest

from opentcad.physics import assemble
from opentcad.physics.contacts import set_bias
from opentcad.run.device import DEVICE, build_device, structure_spec
from opentcad.run.extract import dc_solve
from opentcad.structure.schema import Structure

pytestmark = pytest.mark.slow  # 예산(head 결정 C, 2026-12-04)

STACK = {
    "name": "insulator-stack",
    "dimension": 2,
    "temperature": "300 K",
    "mesh": {
        "x": [
            {"at": "0 nm", "spacing": "1 nm"},
            {"at": "10 nm", "spacing": "0.5 nm"},
            {"at": "13 nm", "spacing": "0.5 nm"},
            {"at": "19 nm", "spacing": "0.5 nm"},
            {"at": "25 nm", "spacing": "0.5 nm"},
        ],
        "y": [{"at": "0 nm", "spacing": "10 nm"}, {"at": "50 nm", "spacing": "10 nm"}],
    },
    "regions": [
        {"name": "si", "material": "Si", "x": ["0 nm", "10 nm"], "y": ["0 nm", "50 nm"]},
        {"name": "tun", "material": "SiO2", "x": ["10 nm", "13 nm"], "y": ["0 nm", "50 nm"]},
        {"name": "nit", "material": "Si3N4", "x": ["13 nm", "19 nm"], "y": ["0 nm", "50 nm"]},
        {"name": "blk", "material": "SiO2", "x": ["19 nm", "25 nm"], "y": ["0 nm", "50 nm"]},
    ],
    "doping": [
        {"region": "si", "species": "acceptor", "profile": "uniform", "conc": 1e17, "x": ["0 nm", "10 nm"], "y": ["0 nm", "50 nm"]}
    ],
    "contacts": [
        {"name": "body", "type": "ohmic", "x": "0 nm", "y": ["0 nm", "50 nm"]},
        {"name": "gate", "type": "oxide", "x": "25 nm", "y": ["0 nm", "50 nm"]},
    ],
    "physics": {"models": ["poisson", "continuity", "srh", "mobility.constant"]},
    "solve": [{"name": "cv", "sweep": {"contact": "gate", "from": "0 V", "to": "1 V", "step": "0.25 V"}}],
}
INSULATORS = ("tun", "nit", "blk")
GATE_STEPS = (0.25, 0.5, 0.75, 1.0)  # V, 터널 산화막 쪽에서 본 gate 전압 램프


def node(ds, region: str, name: str) -> np.ndarray:
    return np.asarray(ds.get_node_model_values(device=DEVICE, region=region, name=name))


def interface_potential(ds, interface: str, region: str) -> np.ndarray:
    """계면 노드의 전위, y 순서."""
    found = sorted({n for e in ds.get_element_node_list(device=DEVICE, region=region, interface=interface) for n in e})
    y = node(ds, region, "y")[found]
    return node(ds, region, "Potential")[found][np.argsort(y)]


def test_절연체_스택_계면_전위_연속과_D_연속(ds):
    structure = Structure.model_validate(STACK)
    spec = structure_spec(structure)
    build_device(ds, structure, spec)
    pairs = {"si_tun": ("si", "tun"), "tun_nit": ("tun", "nit"), "nit_blk": ("nit", "blk")}
    assert set(ds.get_interface_list(device=DEVICE)) == set(pairs)
    assert {i.name: i.type for i in spec.interfaces} == {
        "si_tun": "semiconductor_insulator",
        "tun_nit": "insulator_insulator",
        "nit_blk": "insulator_insulator",
    }

    def solve() -> None:
        assert dc_solve(ds, absolute_error=1e10, relative_error=1e-12, maximum_iterations=50).converged

    assemble.potential_only(ds, spec)
    solve()
    assemble.drift_diffusion(ds, spec)
    solve()
    for step in GATE_STEPS:
        set_bias(ds, DEVICE, "gate", step)
        solve()
    v_gate = GATE_STEPS[-1]

    for name, (region0, region1) in pairs.items():
        psi0, psi1 = interface_potential(ds, name, region0), interface_potential(ds, name, region1)
        assert np.max(np.abs(psi0 - psi1)) <= 1e-12 * np.max(np.abs(psi0))

    def edge_potential(region: str, side) -> float:
        x = node(ds, region, "x")
        return float(np.mean(node(ds, region, "Potential")[x == side(x)]))

    regions = {r.name: r for r in structure.regions}
    thickness = {name: regions[name].x[1] - regions[name].x[0] for name in INSULATORS}
    eps = {name: ds.get_parameter(device=DEVICE, region=name, name="Permittivity") for name in INSULATORS}
    psi_s = edge_potential("si", np.max)
    d_series = (psi_s - v_gate) / sum(thickness[n] / eps[n] for n in INSULATORS)
    for name in INSULATORS:
        field = (edge_potential(name, np.min) - edge_potential(name, np.max)) / thickness[name]
        assert abs(eps[name] * field / d_series - 1) <= 1e-6
