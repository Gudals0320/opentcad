"""축대칭 2D(원통 좌표, r = x, z = y) box 방법 기하: Pappus 노드 부피와 DEVSIM 원통 EdgeCouple·SurfaceArea 연결.

출처: 노드 부피 분할은 DEVSIM 2.12.0(GitHub v2.12.0rc2) src/GeomModels/TriangleCylindricalNodeVolume.cc
``calcTriangleCylindricalNodeVolume``의 분할(삼각형 변마다 (노드, 변 중점, 외심) 삼각형)에서 파생,
Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 조각 삼각형의 회전체 부피를 Pappus 정리 2π·A·r_중심으로 계산한다(원본 ``calcCylindricalTriangleVolumeFlat``의
abs 결함 회피, cylindrical.md 식 2). 외심·넓이는 삼각형 첫 꼭짓점 기준 상대 좌표로 계산하고, 조각 넓이는 삼각형 방향으로
부호를 맞춘 부호 있는 넓이다(둔각 삼각형에서도 Σ = 회전체 부피, 식 2). EdgeCouple·SurfaceArea는 DEVSIM 원통 모델을 그대로 쓴다(식 3·4).
유도 노트: cylindrical.md. 이 모듈은 devsim을 import하지 않는다(``ds``를 인자로 받는다).
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from types import ModuleType

import numpy as np

NODE_VOLUME = "PappusNodeVolume"
EDGE_COUPLE = "CylindricalEdgeCouple"
SURFACE_AREA = "CylindricalSurfaceArea"
# 영역 파라미터(DEVSIM src/Data/GlobalData.cc:424-431) → 이 모듈의 모델. edge·element 부피 파라미터는 두지 않는다(cylindrical.md "쓰지 않는 것").
REGION_PARAMETERS = {
    "node_volume_model": NODE_VOLUME,
    "edge_couple_model": EDGE_COUPLE,
    "surface_area_model": SURFACE_AREA,
}
_EDGES = ((0, 1), (1, 2), (2, 0))
Bounds = tuple[np.ndarray, np.ndarray]


def node_volume(r: np.ndarray, z: np.ndarray, triangles: np.ndarray) -> np.ndarray:
    """노드별 회전체 box 부피(cm^3, 한 바퀴 2π): 변마다 (노드, 변 중점, 외심) 조각의 2π·A·r_중심 합(식 2)."""
    tri = np.asarray(triangles, dtype=np.int64)
    r0, z0 = r[tri[:, 0]], z[tri[:, 0]]
    pr = np.column_stack([np.zeros(len(tri)), r[tri[:, 1]] - r0, r[tri[:, 2]] - r0])
    pz = np.column_stack([np.zeros(len(tri)), z[tri[:, 1]] - z0, z[tri[:, 2]] - z0])
    br, bz, cr, cz = pr[:, 1], pz[:, 1], pr[:, 2], pz[:, 2]
    d = 2.0 * (br * cz - bz * cr)
    b2, c2 = br * br + bz * bz, cr * cr + cz * cz
    center_r, center_z = (cz * b2 - bz * c2) / d, (br * c2 - cr * b2) / d
    orientation = np.sign(d)
    volume = np.zeros(len(r))
    for i, j in _EDGES:
        er, ez = pr[:, j] - pr[:, i], pz[:, j] - pz[:, i]
        mr, mz = 0.5 * (pr[:, i] + pr[:, j]), 0.5 * (pz[:, i] + pz[:, j])
        # 변 중점에서 둘로 나눈 (P_i, P_j, 외심) 삼각형의 반쪽 넓이, 두 조각이 같다(식 2).
        half = 0.25 * orientation * (er * (center_z - mz) - ez * (center_r - mr))
        for k in (i, j):
            centroid_r = r0 + (pr[:, k] + mr + center_r) / 3.0
            volume += np.bincount(tri[:, k], weights=2.0 * math.pi * half * centroid_r, minlength=len(r))
    return volume


def revolved_volume(r: tuple[float, float], z: tuple[float, float]) -> float:
    """r 구간·z 구간 사각형의 회전체 부피 π(r₂ − r₁)(r₂ + r₁)(z₂ − z₁)(상쇄 없는 꼴, 식 1)."""
    return math.pi * (r[1] - r[0]) * (r[1] + r[0]) * (z[1] - z[0])


def annulus_area(r: tuple[float, float]) -> float:
    """수평(z 고정) 경계의 회전면 넓이 π(r₂ − r₁)(r₂ + r₁)(식 4)."""
    return math.pi * (r[1] - r[0]) * (r[1] + r[0])


def cylinder_area(r: float, z: tuple[float, float]) -> float:
    """수직(r 고정) 경계의 회전면 넓이 2π·r·(z₂ − z₁)(식 4)."""
    return 2.0 * math.pi * r * (z[1] - z[0])


def midpoint_boxes(x: np.ndarray, y: np.ndarray) -> tuple[Bounds, Bounds]:
    """직각 삼각형 텐서 메쉬 영역의 노드마다 (x 구간, y 구간): 영역 노드 축 좌표의 중점, 영역 끝에서 자름(Voronoi 칸, 식 2)."""
    bounds = []
    for coord in (x, y):
        nodes = np.unique(coord)
        mids = np.concatenate([[nodes[0]], 0.5 * (nodes[1:] + nodes[:-1]), [nodes[-1]]])
        k = np.searchsorted(nodes, coord)
        bounds.append((mids[k], mids[k + 1]))
    return bounds[0], bounds[1]


def midpoint_box_volume(r: np.ndarray, z: np.ndarray) -> np.ndarray:
    """직각 삼각형 텐서 메쉬 영역의 노드별 중점 사각형(영역 끝에서 자름) 회전체 부피. Pappus 노드 부피의 검사 기준(식 2)."""
    return revolved_volume(*midpoint_boxes(r, z))


def apply(ds: ModuleType, device: str, regions: Iterable[str]) -> dict[str, np.ndarray]:
    """소자를 축대칭으로 적분하게 한다: 전역 raxis(r = x, 축 x = 0), 영역마다 DEVSIM 원통 EdgeCouple·SurfaceArea,
    Pappus 노드 부피 노드 해, 영역 파라미터 셋(식 1–4). DEVSIM ``cylindrical_node_volume``은 부르지 않는다(F3).

    돌려주는 값: 영역 → Pappus 노드 부피.
    """
    ds.set_parameter(name="raxis_variable", value="x")
    ds.set_parameter(name="raxis_zero", value=0.0)
    volumes = {}
    for region in regions:
        ds.cylindrical_edge_couple(device=device, region=region)
        ds.cylindrical_surface_area(device=device, region=region)
        r = np.asarray(ds.get_node_model_values(device=device, region=region, name="x"))
        z = np.asarray(ds.get_node_model_values(device=device, region=region, name="y"))
        triangles = np.asarray(ds.get_element_node_list(device=device, region=region), dtype=np.int64)
        volume = node_volume(r, z, triangles)
        ds.node_solution(device=device, region=region, name=NODE_VOLUME)
        ds.set_node_values(device=device, region=region, name=NODE_VOLUME, values=[float(v) for v in volume])
        for name, value in REGION_PARAMETERS.items():
            ds.set_parameter(device=device, region=region, name=name, value=value)
        volumes[region] = volume
    return volumes
