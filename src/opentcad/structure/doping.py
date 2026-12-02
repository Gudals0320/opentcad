"""도핑 프로파일 평가.

도핑 구간은 반열린 [시작, 끝)이고, 끝이 소자의 마지막 끝점이면 닫힌 [시작, 끝]이다. 그래서 pn
접합 노드(0.5 um)는 뒤쪽 구간(donor)에 속하고 마지막 노드(1 um)도 빠지지 않는다. 같은 종류가 겹치면
더한다. 1D는 x 구간만, 2D는 상자의 x·y 구간을 축마다 같은 규칙으로 본다(그 축의 소자 끝이 닫힌 끝).
노드 좌표는 구조 파일과 같은 단위(cm)다.

2D·늘이기·상자는 길이 허용치 비교, 1D는 정확 비교다(1D 노드는 DEVSIM 1D 메셔 좌표 그대로라 구조 파일 값과 어긋나지 않는다).

2D 상자의 끝점은 그 축의 복제 노드 좌표로 맞춘 값(``mesh.snap``, D-5)을 쓴다. 노드 float와 YAML 값이 한
ulp만 달라도 반열린 비교가 노드 한 줄을 상자 안팎으로 옮기기 때문이다. 3D 늘이기 모드는 2D 규칙 그대로다(z 무관). 2D·늘이기의 비교는 아래 상자 모드와 같은 길이 허용치다(Gmsh msh의
µm × ScalingFactor 왕복이 끝 열 좌표를 ulp만큼 옮기므로, 정확 비교는 끝 열의 도핑을 빠뜨린다).

3D 상자 모드(``Structure.box3d``)는 x·y·z 세 축을 보고, 닫힌 끝은 소자 끝이 아니라 "그 영역 상자의 끝"이다
(그 축에서 도핑 끝이 그 영역 상자 가운데 하나의 끝과 같으면 닫는다). 상자 모드의 반도체는 절연체에 둘러싸여
소자 끝에 닿지 않는 면이 많기 때문이다(GAA Si y ∈ [1, 6] nm의 y = 6 nm 표면 노드가 소자 끝 규칙에서는 빠진다).
노드 좌표는 msh에서 읽은 값(µm × ScalingFactor)이라 축 노드와 ulp만큼 다를 수 있어 비교는 길이 허용치
(``LENGTH_REL_TOL`` × 소자 크기)를 둔다: 시작 coord ≥ start − tol, 닫힌 끝 coord ≤ end + tol, 열린 끝 coord < end − tol.
"""

from __future__ import annotations

import math

import numpy as np

from opentcad.structure.geometry import LENGTH_REL_TOL, axis_nodes, region_boxes
from opentcad.structure.mesh import snap
from opentcad.structure.schema import Structure


def _inside(coord: np.ndarray, start: float, end: float, device_end: float) -> np.ndarray:
    below_end = coord <= end if math.isclose(end, device_end, rel_tol=1e-12) else coord < end
    return (coord >= start) & below_end


def net_doping(
    structure: Structure, region: str, x: np.ndarray, y: np.ndarray | None = None, z: np.ndarray | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """노드 좌표(cm)에서 영역 ``region``의 (Donors, Acceptors)를 cm^-3로 돌려준다.

    ``y``가 없으면 1D(``x``만), 있으면 2D(``x``와 ``y``는 같은 모양의 노드 좌표 쌍)다. ``z``는 3D 상자 모드에서만
    쓰고(필수), 늘이기 모드는 받아도 보지 않는다(z 방향으로 균일).
    """
    donors = np.zeros(x.shape)
    acceptors = np.zeros(x.shape)
    if structure.box3d:
        return _net_doping_box(structure, region, (x, y, z), donors, acceptors)
    if y is None:
        device_end = max(r.x[1] for r in structure.regions)
        for d in structure.doping:
            if d.region != region:
                continue
            (donors if d.species == "donor" else acceptors)[_inside(x, *d.x, device_end)] += d.conc
        return donors, acceptors

    nodes = axis_nodes(structure)
    # 소자 끝은 그 축의 마지막 복제 노드다: 끝 메쉬 선이 허용 오차 안에서 어긋나도 끝 노드를 닫힌 끝으로 본다.
    device_end = {axis: nodes[axis][-1] for axis in ("x", "y")}
    tol = LENGTH_REL_TOL * max(
        device_end[axis] - min(getattr(r, axis)[0] for r in structure.regions) for axis in ("x", "y")
    )
    for d in structure.doping:
        if d.region != region:
            continue
        member = np.ones(x.shape, dtype=bool)
        for axis, coord in (("x", x), ("y", y)):
            start, end = (snap(v, nodes[axis], tol) for v in getattr(d, axis))
            closed = abs(end - device_end[axis]) <= tol
            member &= (coord >= start - tol) & ((coord <= end + tol) if closed else (coord < end - tol))
        (donors if d.species == "donor" else acceptors)[member] += d.conc
    return donors, acceptors


def _net_doping_box(
    structure: Structure, region: str, coords: tuple[np.ndarray, ...], donors: np.ndarray, acceptors: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """3D 상자 모드: 축마다 [시작, 끝), 끝이 그 영역 상자의 끝이면 [시작, 끝](모듈 설명)."""
    nodes = axis_nodes(structure)
    owned = region_boxes(structure)
    tol = LENGTH_REL_TOL * max(
        max(box[a][1] for _, box in owned) - min(box[a][0] for _, box in owned) for a in range(3)
    )
    mine = [box for k, box in owned if structure.regions[k].name == region]
    for d in structure.doping:
        if d.region != region:
            continue
        member = np.ones(donors.shape, dtype=bool)
        for a, (axis, coord) in enumerate(zip(("x", "y", "z"), coords)):
            start, end = (snap(v, nodes[axis], tol) for v in getattr(d, axis))
            closed = any(abs(end - snap(box[a][1], nodes[axis], tol)) <= tol for box in mine)
            member &= (coord >= start - tol) & ((coord <= end + tol) if closed else (coord < end - tol))
        (donors if d.species == "donor" else acceptors)[member] += d.conc
    return donors, acceptors
