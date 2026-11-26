"""검증된 1D 구조를 DEVSIM 소자로 조립한다(메쉬, 도핑, 재료 파라미터).

방정식·노드 모델은 만들지 않는다. 식은 ``opentcad.physics.devsim_simple``이 만든다(ARCH 경계).
메쉬 선 값과 전극 위치는 구조 파일의 내부 단위(cm)를 그대로 DEVSIM에 넣는다.
"""

from __future__ import annotations

import math
import types
from dataclasses import dataclass

import numpy as np

from opentcad.physics import devsim_simple
from opentcad.structure import Structure, net_doping

MESH = "mesh"
DEVICE = "device"
_LEFT = "left"
_RIGHT = "right"


@dataclass(frozen=True)
class DeviceInfo:
    """조립한 소자의 DEVSIM 이름. ``contacts``는 구조 파일 순서(I-V 열 순서)다."""

    device: str
    region: str
    contacts: list[str]


def build_device(ds: types.ModuleType, structure: Structure, params: dict[str, float]) -> DeviceInfo:
    """1D 구조(영역 하나, 양끝 전극 둘)로 DEVSIM 소자를 만들고 도핑과 파라미터를 넣는다.

    ``params``는 ``opentcad.physics.params.devsim_parameters``가 만든 DEVSIM 이름 → 값 dict다.
    """
    lines = structure.mesh.x
    region = structure.regions[0]
    ds.create_1d_mesh(mesh=MESH)
    for i, line in enumerate(lines):
        tag = _LEFT if i == 0 else _RIGHT if i == len(lines) - 1 else ""
        ds.add_1d_mesh_line(mesh=MESH, pos=line.at, ps=line.spacing, tag=tag)
    for contact in structure.contacts:
        at_left = math.isclose(contact.x, lines[0].at, rel_tol=1e-9, abs_tol=1e-12)
        ds.add_1d_contact(mesh=MESH, name=contact.name, tag=_LEFT if at_left else _RIGHT, material="metal")
    ds.add_1d_region(mesh=MESH, material=region.material, region=region.name, tag1=_LEFT, tag2=_RIGHT)
    ds.finalize_mesh(mesh=MESH)
    ds.create_device(mesh=MESH, device=DEVICE)

    x = np.asarray(ds.get_node_model_values(device=DEVICE, region=region.name, name="x"))
    donors, acceptors = net_doping(structure, region.name, x)
    devsim_simple.set_doping(ds, DEVICE, region.name, donors, acceptors)
    devsim_simple.set_silicon_parameters(ds, DEVICE, region.name, params, structure.temperature)
    return DeviceInfo(DEVICE, region.name, [c.name for c in structure.contacts])
