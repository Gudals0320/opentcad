"""3D 상자 모드 메쉬: 텐서 격자 칸을 영역으로 분류하고 칸마다 Kuhn 6분할 사면체를 만든다(numpy만 쓴다).

유도 노트: gmsh_mesh.md 식 (4) 벽돌 Kuhn 6분할과 면 대각선 규칙, 식 (5) 비볼록 영역의 box 항등식.
시제품: 계획 기록 ``.omo/records/m6-plan/box3d.py``의 ``kuhn_tets``·``quad_triangles``·``faces``(커밋하지 않은 기록)와
같은 일을 이 모듈의 계약으로 다시 썼다.

표기: 축 노드 ``x[i]``·``y[j]``·``z[k]``(cm, 증가), 칸 ``(i, j, k)`` = ``[x_i, x_{i+1}] × [y_j, y_{j+1}] × [z_k, z_{k+1}]``,
격자 점 번호 ``(i, j, k)``. 영역 번호는 정수(0 이상)이고 빈 칸은 ``EMPTY`` = −1이다. 영역 수에 제한이 없다.
노드 번호는 0부터이고 쓰인 격자 점의 ``(k, j, i)`` 사전순이다(gmsh_mesh.py ``_write_elements``와 같은 규칙,
msh에 쓸 때 1을 더한다). devsim·gmsh를 import하지 않는다.
"""

from __future__ import annotations

import itertools
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

EMPTY = -1
_REL_TOL = 1e-9  # geometry.LENGTH_REL_TOL과 같은 값(geometry가 이 모듈을 쓸 수 있어 import하지 않는다)

Interval = tuple[float, float]
Box = tuple[int, Interval, Interval, Interval]  # (영역 번호, [x0, x1], [y0, y1], [z0, z1])
Rect = tuple[Interval, Interval, Interval]  # 축 하나가 길이 0인 면 사각형 ([x0, x1], [y0, y1], [z0, z1])

# 식 (4): 축 순열 σ마다 (0,0,0)에서 σ 순서로 한 축씩 1 걷는 경로의 꼭짓점 4개. 모두 (0,0,0)–(1,1,1) 주 대각선을 공유한다.
KUHN_OFFSETS = np.array(
    [np.cumsum([np.zeros(3, dtype=np.int64)] + [np.eye(3, dtype=np.int64)[a] for a in perm], axis=0)
     for perm in itertools.permutations(range(3))],
    dtype=np.int64,
)  # 모양 (6, 4, 3)


def classify_cells(x: np.ndarray, y: np.ndarray, z: np.ndarray, boxes: Sequence[Box]) -> np.ndarray:
    """칸마다 칸 가운데가 든 상자의 영역 번호, 없으면 EMPTY. 상자가 겹치면 목록에서 앞선 상자가 이긴다."""
    centers = [0.5 * (a[1:] + a[:-1]) for a in (x, y, z)]
    cells = np.full(tuple(len(c) for c in centers), EMPTY, dtype=np.int64)
    for region, *bounds in reversed(list(boxes)):
        inside = [(c > lo) & (c < hi) for c, (lo, hi) in zip(centers, bounds)]
        cells[np.ix_(*inside)] = region
    return cells


def _quad_triangles(corner: np.ndarray, axis: int) -> np.ndarray:
    """면 최소 꼭짓점 (i, j, k)(모양 (n, 3))의 칸 면을 삼각형 둘로: (b, c) 최소–최대 대각선(식 (4)). 결과 (2n, 3, 3) 격자 점."""
    b, c = (a for a in range(3) if a != axis)
    eb, ec = np.eye(3, dtype=np.int64)[b], np.eye(3, dtype=np.int64)[c]
    c00, c10, c01, c11 = corner, corner + eb, corner + ec, corner + eb + ec
    pair = np.stack([np.stack([c00, c10, c11], 1), np.stack([c00, c01, c11], 1)], 1)  # (n, 2, 3, 3)
    return pair.reshape(-1, 3, 3)


@dataclass(frozen=True)
class BoxMesh:
    """칸 분류와 Kuhn 사면체. 배열은 같은 입력이면 바이트까지 같다."""

    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    cells: np.ndarray  # (nx-1, ny-1, nz-1) 영역 번호 또는 EMPTY
    lattice: np.ndarray  # (n_nodes, 3) 노드의 격자 점 (i, j, k), (k, j, i) 사전순
    tets: dict[int, np.ndarray]  # 영역 번호 → (m, 4) 노드 번호, 칸마다 KUHN_OFFSETS 순서
    region_nodes: dict[int, int]  # 영역 번호 → 그 영역 사면체가 쓰는 노드 수
    region_volume: dict[int, float]  # 영역 번호 → 칸 부피 합(cm³) = 사면체 부피 합(식 (4))

    @property
    def coords(self) -> np.ndarray:
        """노드 좌표 (n_nodes, 3), cm."""
        i, j, k = self.lattice.T
        return np.stack([self.x[i], self.y[j], self.z[k]], 1)

    def _node_id(self, points: np.ndarray) -> np.ndarray:
        nx, ny = len(self.x), len(self.y)
        key = (points[..., 2] * ny + points[..., 1]) * nx + points[..., 0]
        lkey = (self.lattice[:, 2] * ny + self.lattice[:, 1]) * nx + self.lattice[:, 0]
        ids = np.searchsorted(lkey, key)
        if np.any(ids >= len(lkey)) or np.any(lkey[np.minimum(ids, len(lkey) - 1)] != key):
            raise ValueError("면 삼각형 꼭짓점이 사면체가 쓰지 않는 격자 점이다")
        return ids

    def _faces(self, axis: int, select) -> tuple[np.ndarray, float]:
        """axis에 수직인 칸 면 가운데 select(앞 칸, 뒤 칸)이 참인 것의 삼각형(노드 번호)과 넓이 합."""
        pad = [(0, 0)] * 3
        pad[axis] = (1, 1)
        padded = np.pad(self.cells, pad, constant_values=EMPTY)
        n = padded.shape[axis]
        lo = np.take(padded, range(0, n - 1), axis=axis)  # 면 격자 점 번호 p의 앞 칸(p-1)
        hi = np.take(padded, range(1, n), axis=axis)  # 뒤 칸(p)
        corner = np.argwhere(select(lo, hi))  # (i, j, k) 순서, 면 최소 꼭짓점
        b, c = (a for a in range(3) if a != axis)
        axes = (self.x, self.y, self.z)
        area = float(np.sum(np.diff(axes[b])[corner[:, b]] * np.diff(axes[c])[corner[:, c]]))
        return self._node_id(_quad_triangles(corner, axis)), area

    def interface(self, a: int, b: int) -> tuple[np.ndarray, float]:
        """영역 a와 b 칸이 마주한 면의 삼각형 (m, 3)과 넓이(cm²). 삼각형마다 양쪽 영역의 사면체 면이다."""
        parts = [self._faces(axis, lambda lo, hi: ((lo == a) & (hi == b)) | ((lo == b) & (hi == a))) for axis in range(3)]
        return np.concatenate([p[0] for p in parts]), sum(p[1] for p in parts)

    def contact(self, rect: Rect, region: int) -> tuple[np.ndarray, float]:
        """면 사각형 rect 위, 영역 region의 경계인 칸 면(한쪽만 region)의 삼각형 (m, 3)과 넓이(cm²)."""
        axes = (self.x, self.y, self.z)
        flat = [a for a in range(3) if rect[a][0] == rect[a][1]]
        if len(flat) != 1:
            raise ValueError(f"면 사각형은 축 하나만 길이 0이어야 한다({rect})")
        axis = flat[0]
        nodes = axes[axis]
        p = int(np.argmin(np.abs(nodes - rect[axis][0])))
        if abs(nodes[p] - rect[axis][0]) > _REL_TOL * (nodes[-1] - nodes[0]):
            raise ValueError(f"면 사각형의 {'xyz'[axis]} = {rect[axis][0]}이 축 노드에 없다")
        # 면 칸 가운데가 사각형 안이고 면 격자 점 번호가 p인 칸 면만 고른다(모양은 lo·hi에 브로드캐스트)
        within = np.zeros([len(nodes) if q == axis else 1 for q in range(3)], dtype=bool)
        within[(slice(None),) * axis + (p,)] = True
        for a in (q for q in range(3) if q != axis):
            centers = 0.5 * (axes[a][1:] + axes[a][:-1])
            hit = (centers > rect[a][0]) & (centers < rect[a][1])
            within = within & hit.reshape([len(centers) if q == a else 1 for q in range(3)])
        return self._faces(axis, lambda lo, hi: ((lo == region) != (hi == region)) & within)


def build(x: np.ndarray, y: np.ndarray, z: np.ndarray, boxes: Sequence[Box]) -> BoxMesh:
    """축 노드와 영역 상자로 칸을 분류하고(식 (4)) 칸마다 Kuhn 6분할한다. 노드는 쓰인 격자 점만, (k, j, i) 사전순."""
    x, y, z = (np.asarray(a, dtype=float) for a in (x, y, z))
    cells = classify_cells(x, y, z, boxes)
    nx, ny = len(x), len(y)
    regions = sorted({int(r) for r in np.unique(cells)} - {EMPTY})
    lattice_tets = {}
    for r in regions:
        corner = np.argwhere(cells == r)  # (n, 3), 칸 (i, j, k) 사전순
        lattice_tets[r] = (corner[:, None, None, :] + KUHN_OFFSETS[None]).reshape(-1, 4, 3)  # 식 (4)
    keys = {r: (t[..., 2] * ny + t[..., 1]) * nx + t[..., 0] for r, t in lattice_tets.items()}
    used = np.unique(np.concatenate([k.ravel() for k in keys.values()])) if keys else np.zeros(0, dtype=np.int64)
    k_, rem = np.divmod(used, nx * ny)
    j_, i_ = np.divmod(rem, nx)
    lattice = np.stack([i_, j_, k_], 1).astype(np.int64)
    tets = {r: np.searchsorted(used, keys[r]).astype(np.int64) for r in regions}
    dv = np.diff(x)[:, None, None] * np.diff(y)[None, :, None] * np.diff(z)[None, None, :]
    return BoxMesh(
        x=x, y=y, z=z, cells=cells, lattice=lattice, tets=tets,
        region_nodes={r: int(len(np.unique(tets[r]))) for r in regions},
        region_volume={r: float(dv[cells == r].sum()) for r in regions},
    )
