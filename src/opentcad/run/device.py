"""검증된 1D 구조를 DEVSIM 소자로 조립한다(메쉬, 도핑, 재료 파라미터).

구조 파일을 물리 조립의 입력(``DeviceSpec``)으로 바꾸는 일도 여기서 한다. 방정식·노드 모델은 만들지 않는다.
식은 ``opentcad.physics.assemble``이 모델 카탈로그의 순서로 만든다(ARCH 경계).
메쉬 선 값과 전극 위치는 구조 파일의 내부 단위(cm)를 그대로 DEVSIM에 넣는다.
"""

from __future__ import annotations

import math
import types
from dataclasses import dataclass

import numpy as np

from opentcad.physics import assemble
from opentcad.physics.assemble import ContactSpec, DeviceSpec, RegionSpec
from opentcad.physics.params import parse_overrides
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


def structure_spec(structure: Structure) -> DeviceSpec:
    """1D 구조(영역 하나)의 물리 조립 명세. 켠 모델과 파라미터 덮어쓰기는 구조 파일의 ``physics``에서 온다."""
    region = structure.regions[0]
    return DeviceSpec(
        device=DEVICE,
        dimension=1,
        models=tuple(structure.physics.models),
        regions=(RegionSpec(region.name, region.material),),
        contacts=tuple(ContactSpec(c.name, region.name, c.type) for c in structure.contacts),
        temperature=structure.temperature,
        overrides=parse_overrides(structure.physics.params or {})[0],
    )


def build_device(ds: types.ModuleType, structure: Structure, spec: DeviceSpec) -> DeviceInfo:
    """1D 구조(영역 하나, 양끝 전극 둘)로 DEVSIM 소자를 만들고 도핑과 재료 파라미터를 넣는다."""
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
    assemble.set_doping(ds, DEVICE, region.name, donors, acceptors)
    assemble.set_parameters(ds, spec)
    return DeviceInfo(DEVICE, region.name, [c.name for c in structure.contacts])
