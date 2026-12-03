"""절연체 고정 부피 전하 조립 시험(physics/fixed_charge.md 식 1–3, poisson.md 식 5b).

시험 소자는 작은 직교 절연체 스택 tox | nit | box를 두 oxide 전극(안쪽 back x = 0, 바깥 gate x = 14 nm, 수직 gate) 사이에 둔다.
조립 검사(반도체 영역 하나)를 위해 Si 영역이 따로 있지만 스택에 닿지 않는다. 그래서 스택 전위는 캐리어와 떨어진 선형
정전기이고, 전하 N과 2N의 질화막 가운데 전위 변화(전하 없음 대비) 비가 정확히 2다. 스택이 채널에 닿으면 캐리어 응답이
비선형이라 이 비가 2에서 벗어난다(tiny-cyl 계열 측정 7e-4 … 0.28). 구조 검사(validate)는 거치지 않고 schema로만 읽는다.
"""

from __future__ import annotations

import numpy as np
import pytest

from opentcad.engine import set_precision
from opentcad.physics import assemble
from opentcad.physics.assemble import DeviceSpec, PhysicsError, RegionSpec
from opentcad.physics.contacts import set_bias
from opentcad.run.device import DEVICE, build_device, structure_spec
from opentcad.run.extract import dc_solve
from opentcad.structure.schema import Structure

NM = 1e-7
GATE = 0.3  # V, 모든 실행에 같은 gate 바이어스


def stack(conc: float | None) -> Structure:
    raw = {
        "name": "fixed-charge-stack",
        "dimension": 2,
        "temperature": "300 K",
        "mesh": {
            "x": [{"at": f"{v} nm", "spacing": "1 nm"} for v in (0, 3, 9, 10, 14)],
            "y": [{"at": f"{v} nm", "spacing": "2 nm"} for v in (0, 10, 20, 40)],
        },
        "regions": [
            {"name": "si", "material": "Si", "x": ["0 nm", "10 nm"], "y": ["0 nm", "10 nm"]},
            {"name": "tox", "material": "SiO2", "x": ["0 nm", "3 nm"], "y": ["20 nm", "40 nm"]},
            {"name": "nit", "material": "Si3N4", "x": ["3 nm", "9 nm"], "y": ["20 nm", "40 nm"]},
            {"name": "box", "material": "SiO2", "x": ["9 nm", "14 nm"], "y": ["20 nm", "40 nm"]},
        ],
        "doping": [
            {"region": "si", "species": "donor", "profile": "uniform", "conc": 1e17, "x": ["0 nm", "10 nm"], "y": ["0 nm", "10 nm"]}
        ],
        "contacts": [
            {"name": "a", "type": "ohmic", "x": ["0 nm", "10 nm"], "y": "0 nm"},
            {"name": "b", "type": "ohmic", "x": ["0 nm", "10 nm"], "y": "10 nm"},
            {"name": "back", "type": "oxide", "x": "0 nm", "y": ["20 nm", "40 nm"]},
            {"name": "gate", "type": "oxide", "x": "14 nm", "y": ["20 nm", "40 nm"]},
        ],
        "physics": {"models": ["poisson", "continuity", "srh", "mobility.constant"]},
        "solve": [{"name": "vg", "sweep": {"contact": "gate", "from": "0 V", "to": "0.3 V", "step": "0.1 V"}}],
    }
    if conc is not None:
        raw["charges"] = [{"region": "nit", "x": ["3 nm", "9 nm"], "y": ["20 nm", "40 nm"], "conc": conc}]
    return Structure.model_validate(raw)


def nitride_center(ds, conc: float | None):
    """열평형(전위만 → 드리프트-확산) 뒤 gate = GATE에서 질화막 가운데 노드 전위와 DeviceInfo."""
    ds.reset_devsim()
    set_precision(ds, True)
    structure = stack(conc)
    spec = structure_spec(structure)
    info = build_device(ds, structure, spec)

    def solve() -> None:
        assert dc_solve(ds, absolute_error=1e10, relative_error=1e-12, maximum_iterations=50).converged

    assemble.potential_only(ds, spec)
    solve()
    assemble.drift_diffusion(ds, spec)
    solve()
    set_bias(ds, DEVICE, "gate", GATE)
    solve()
    x, y, psi = (np.asarray(ds.get_node_model_values(device=DEVICE, region="nit", name=n)) for n in ("x", "y", "Potential"))
    k = int(np.argmin((x - 6 * NM) ** 2 + (y - 30 * NM) ** 2))
    return float(psi[k]), info


@pytest.mark.slow  # 예산(head 결정 C, 2026-12-04)
def test_전하_N과_2N의_전위_변화_비가_2(ds):
    n = 1e18
    base, plain = nitride_center(ds, None)
    zero, zero_info = nitride_center(ds, 0.0)
    one, one_info = nitride_center(ds, n)
    two, two_info = nitride_center(ds, 2 * n)

    assert plain.geometry_check is None
    assert zero == base  # conc 0: 모델은 만들고 값은 0
    assert zero_info.fixed_charge_regions == () and one_info.fixed_charge_regions == ("nit",)
    assert one - base > 0  # 양전하는 Dirichlet 두 끝 사이 전위를 올린다(식 1)
    assert abs((two - base) / (one - base) / 2 - 1) <= 1e-9
    for info in (zero_info, one_info, two_info):
        assert set(info.geometry_check) == {"charge_total"}
        assert max(abs(v) for v in info.geometry_check["charge_total"].values()) <= 1e-12


def test_전하_영역이_절연체가_아니면_PhysicsError():
    spec = DeviceSpec(
        device=DEVICE,
        dimension=2,
        models=("poisson", "continuity", "srh", "mobility.constant"),
        regions=(RegionSpec("ch", "Si"), RegionSpec("nit", "Si3N4")),
        contacts=(),
        charged_regions=("ch", "nope"),
    )
    with pytest.raises(PhysicsError) as raised:
        assemble.check(spec)
    charged = [i for i in raised.value.issues if i.startswith("charged_regions")]
    assert len(charged) == 2 and "'ch'" in charged[0] and "'nope'" in charged[1]
