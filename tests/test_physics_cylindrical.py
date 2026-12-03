"""원통(축대칭 2D) 조립 시험(cylindrical.md 식 1–4).

(a) Pappus 노드 부피(순수 numpy), (b) tiny-cyl 소자의 기하 검사, (c) DEVSIM 내장 CylindricalNodeVolume 결함 고정(F3),
(d) 원통 고리 저항의 단자 전류가 A 단위(2π 규약)임을 본다. 기대값은 노트의 식과 구조 값·params 상수에서 다시 계산한다.
고리 저항은 2D 비 mosfet 구조라 구조 검사(validate)를 거치지 않고 schema로만 읽는다(조립만 본다).
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from opentcad.engine import set_precision
from opentcad.physics import assemble, cylindrical
from opentcad.physics.contacts import contact_current, set_bias
from opentcad.physics.params import CONSTANTS
from opentcad.run.device import DEVICE, build_device, structure_spec
from opentcad.run.extract import dc_solve
from opentcad.structure import load_structure
from opentcad.structure.schema import Structure

TINY_CYL = Path(__file__).resolve().parent / "data" / "multicell" / "tiny-cyl.yaml"
NM = 1e-7


def tensor_mesh(r_nodes: np.ndarray, z_nodes: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """사각형마다 대각선 하나로 나눈 직각 삼각형 텐서 메쉬: (r, z, 삼각형)."""
    rr, zz = np.meshgrid(r_nodes, z_nodes, indexing="ij")
    index = np.arange(rr.size).reshape(rr.shape)
    a, b = index[:-1, :-1].ravel(), index[1:, :-1].ravel()
    c, d = index[1:, 1:].ravel(), index[:-1, 1:].ravel()
    triangles = np.concatenate([np.column_stack([a, b, c]), np.column_stack([a, c, d])])
    return rr.ravel(), zz.ravel(), triangles


@pytest.mark.parametrize("offset", [0.0, 100 * NM], ids=["축-닿음", "축-떨어짐"])
def test_pappus_노드_부피_합과_노드별_중점_사각형(offset):
    r_nodes = offset + np.array([0.0, 1.0, 2.5, 3.0, 5.0, 8.0]) * NM
    z_nodes = np.array([0.0, 2.0, 3.0, 7.0]) * NM
    r, z, triangles = tensor_mesh(r_nodes, z_nodes)
    volume = cylindrical.node_volume(r, z, triangles)

    r1, r2, h = r_nodes[0], r_nodes[-1], z_nodes[-1] - z_nodes[0]
    assert abs(volume.sum() / (math.pi * (r2 - r1) * (r2 + r1) * h) - 1) <= 1e-13

    def mids(nodes: np.ndarray, value: float) -> tuple[float, float]:
        k = int(np.searchsorted(nodes, value))
        return 0.5 * (nodes[max(k - 1, 0)] + nodes[k]), 0.5 * (nodes[k] + nodes[min(k + 1, len(nodes) - 1)])

    for i in range(len(r)):
        (a, b), (lo, hi) = mids(r_nodes, r[i]), mids(z_nodes, z[i])
        assert abs(volume[i] / (math.pi * (b - a) * (b + a) * (hi - lo)) - 1) <= 1e-10


def test_tiny_cyl_기하_검사(ds):
    structure = load_structure(TINY_CYL)
    info = build_device(ds, structure, structure_spec(structure))
    assert info.coordinates == "cylindrical"
    check = info.geometry_check
    assert set(check["region_volume"]) == {r.name for r in structure.regions}
    assert set(check["contact_area"]) == {c.name for c in structure.contacts}
    assert check["max_rel"] <= 1e-12
    for region in info.regions:
        assert ds.get_parameter(device=DEVICE, region=region, name="node_volume_model") == cylindrical.NODE_VOLUME


@pytest.mark.slow  # 예산(head 결정 C, 2026-12-04)
def test_devsim_내장_원통_노드_부피_결함이_남아_있다(ds):
    """F3 고정: DEVSIM CylindricalNodeVolume 합이 회전체 부피와 1e-6보다 크게 다르다. 실패하면 업스트림이 고친 것이다(우회 재검토)."""
    structure = load_structure(TINY_CYL)
    build_device(ds, structure, structure_spec(structure))
    worst = 0.0
    for r in structure.regions:
        ds.cylindrical_node_volume(device=DEVICE, region=r.name)
        total = float(np.sum(ds.get_node_model_values(device=DEVICE, region=r.name, name="CylindricalNodeVolume")))
        (x1, x2), (y1, y2) = r.x, r.y
        worst = max(worst, abs(total / (math.pi * (x2 - x1) * (x2 + x1) * (y2 - y1)) - 1))
    assert worst > 1e-6


RING = {
    "name": "ring-resistor",
    "dimension": 2,
    "coordinates": "cylindrical",
    "temperature": "300 K",
    "mesh": {
        "x": [{"at": "15 nm", "spacing": "0.5 nm"}, {"at": "25 nm", "spacing": "0.5 nm"}],
        "y": [{"at": "0 nm", "spacing": "10 nm"}, {"at": "1 um", "spacing": "10 nm"}],
    },
    "regions": [{"name": "ch", "material": "Si", "x": ["15 nm", "25 nm"], "y": ["0 nm", "1 um"]}],
    "doping": [
        {"region": "ch", "species": "donor", "profile": "uniform", "conc": 1e17, "x": ["15 nm", "25 nm"], "y": ["0 nm", "1 um"]}
    ],
    "contacts": [
        {"name": "a", "type": "ohmic", "x": ["15 nm", "25 nm"], "y": "0 nm"},
        {"name": "b", "type": "ohmic", "x": ["15 nm", "25 nm"], "y": "1 um"},
    ],
    "physics": {"models": ["poisson", "continuity", "srh", "mobility.constant"]},
    "solve": [{"name": "iv", "sweep": {"contact": "b", "from": "0 V", "to": "1 mV", "step": "1 mV"}}],
}


@pytest.mark.slow  # 예산(head 결정 C, 2026-12-04)
def test_원통_고리_저항_전류는_한_바퀴_A(ds):
    """식 1: |I| = q·μ_n·n·π(r₂ − r₁)(r₂ + r₁)·V/L(라디안당이면 2π배 작다)."""
    set_precision(ds, True)
    structure = Structure.model_validate(RING)
    spec = structure_spec(structure)
    build_device(ds, structure, spec)

    def solve() -> None:
        assert dc_solve(ds, absolute_error=1e10, relative_error=1e-12, maximum_iterations=50).converged

    assemble.potential_only(ds, spec)
    solve()
    assemble.drift_diffusion(ds, spec)
    solve()
    bias = 1e-3
    set_bias(ds, DEVICE, "b", bias)
    solve()
    current = sum(contact_current(ds, DEVICE, "b"))

    region, doping = structure.regions[0], structure.doping[0]
    (r1, r2), (z1, z2) = region.x, region.y
    mu_n = assemble.resolved_parameters(spec)["Si"]["mu_n"].value
    expected = CONSTANTS["q"].value * mu_n * doping.conc * math.pi * (r2 - r1) * (r2 + r1) * bias / (z2 - z1)
    assert abs(abs(current) / expected - 1) <= 1e-10
