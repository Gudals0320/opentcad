"""3D 상자 메쉬(structure/box_mesh.py)의 기하 불변식: gmsh_mesh.md 식 (4)·(5).

무작위 Si(0)/SiO2(1)/빈 곳 배치(씨앗 고정, 칸 ≤ 6×6×6)와 ㄱ자·구멍·영역 다섯 배치에서, 기대값은 축 노드와
칸 배치에서 파이썬 반복으로 따로 다시 계산한다.
"""

from __future__ import annotations

import subprocess
import sys
from collections import Counter

import numpy as np
import pytest

from opentcad.structure import box_mesh
from opentcad.structure.box_mesh import EMPTY, build

SI, OX = 0, 1
NM = 1e-7


def _axis(rng: np.random.Generator, n_cells: int) -> np.ndarray:
    return np.concatenate([[0.0], np.cumsum(rng.uniform(0.3, 3.0, n_cells))]) * NM


def _random_layout(seed: int):
    """칸마다 Si·SiO2·빈 곳을 고르고 칸 하나를 상자 하나로 둔다(구멍·ㄱ자·떨어진 조각이 저절로 생긴다)."""
    rng = np.random.default_rng(seed)
    x, y, z = (_axis(rng, int(rng.integers(2, 7))) for _ in range(3))
    codes = rng.choice([EMPTY, SI, OX], size=(len(x) - 1, len(y) - 1, len(z) - 1), p=[0.25, 0.45, 0.30])
    boxes = [
        (int(codes[i, j, k]), (x[i], x[i + 1]), (y[j], y[j + 1]), (z[k], z[k + 1]))
        for i, j, k in np.ndindex(codes.shape)
        if codes[i, j, k] != EMPTY
    ]
    return x, y, z, boxes


def _l_shape_and_hole():
    """Si ㄱ자(상자 둘) + 닫힌 빈 구멍을 둘러싼 SiO2(아래·위 판과 가운데 층 고리 넷)."""
    x = np.array([0.0, 1.0, 2.5, 3.0, 4.0, 6.0]) * NM
    y = np.array([0.0, 0.5, 2.0, 3.0, 5.0]) * NM
    z = np.array([0.0, 1.0, 1.5, 4.0]) * NM
    boxes = [
        (SI, (x[0], x[2]), (y[0], y[1]), (z[0], z[3])),
        (SI, (x[0], x[1]), (y[1], y[4]), (z[0], z[3])),
        (OX, (x[2], x[5]), (y[0], y[4]), (z[0], z[1])),
        (OX, (x[2], x[5]), (y[0], y[4]), (z[2], z[3])),
        (OX, (x[2], x[5]), (y[0], y[1]), (z[1], z[2])),
        (OX, (x[2], x[5]), (y[3], y[4]), (z[1], z[2])),
        (OX, (x[2], x[3]), (y[1], y[3]), (z[1], z[2])),
        (OX, (x[4], x[5]), (y[1], y[3]), (z[1], z[2])),
    ]  # 빈 구멍: x[3..4] × y[1..3] × z[1..2]
    return x, y, z, boxes


def _five_regions():
    x = np.array([0.0, 1.0, 2.0, 3.0]) * NM
    y = np.array([0.0, 1.0, 2.0]) * NM
    z = np.array([0.0, 2.0, 3.0]) * NM
    boxes = [(r, (x[r % 3], x[r % 3 + 1]), (y[0], y[2]), (z[r // 3], z[r // 3 + 1])) for r in range(5)]
    return x, y, z, boxes


LAYOUTS = [pytest.param(*_random_layout(s), id=f"random{s}") for s in range(12)] + [
    pytest.param(*_l_shape_and_hole(), id="l_shape_hole"),
    pytest.param(*_five_regions(), id="five_regions"),
]


def _expected_cells(x, y, z, boxes) -> np.ndarray:
    out = np.full((len(x) - 1, len(y) - 1, len(z) - 1), EMPTY)
    for i, j, k in np.ndindex(out.shape):
        c = (0.5 * (x[i] + x[i + 1]), 0.5 * (y[j] + y[j + 1]), 0.5 * (z[k] + z[k + 1]))
        for region, *bounds in boxes:
            if all(lo < v < hi for v, (lo, hi) in zip(c, bounds)):
                out[i, j, k] = region
                break
    return out


def _cell_at(cells, idx) -> int:
    if any(v < 0 or v >= n for v, n in zip(idx, cells.shape)):
        return EMPTY
    return int(cells[idx])


def _tet_faces(mesh) -> tuple[Counter, dict[int, Counter]]:
    total, per_region = Counter(), {}
    for r, tets in mesh.tets.items():
        per_region[r] = Counter()
        for t in tets.tolist():
            for drop in range(4):
                f = tuple(sorted(t[:drop] + t[drop + 1 :]))
                total[f] += 1
                per_region[r][f] += 1
    return total, per_region


def _expected_face_count(mesh, face) -> int:
    """칸 면 위 삼각형이면 양쪽 칸 중 영역 칸 수, 칸 안 삼각형이면 2(식 (4))."""
    pts = mesh.lattice[list(face)]
    for axis in range(3):
        if len(set(pts[:, axis])) == 1:
            base = pts.min(axis=0)
            sides = []
            for d in (-1, 0):
                idx = list(base)
                idx[axis] += d
                sides.append(_cell_at(mesh.cells, tuple(idx)))
            return sum(s != EMPTY for s in sides)
    return 2


def _assert_tris_are_faces(tris, faces: Counter, expected: int, what: str) -> None:
    for t in tris.tolist():
        n = faces[tuple(sorted(t))]
        assert n == expected, f"{what} 삼각형이 사면체 면이 아니다: {t}, 사면체 {n}개(기대 {expected})"


def _tri_area(mesh, tris) -> float:
    p = mesh.coords[tris]
    return float(0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum())


@pytest.mark.parametrize(("x", "y", "z", "boxes"), LAYOUTS)
def test_cells_nodes_and_kuhn_paths(x, y, z, boxes):
    mesh = build(x, y, z, boxes)
    np.testing.assert_array_equal(mesh.cells, _expected_cells(x, y, z, boxes))

    # 쓰인 격자 점 = 영역 칸의 꼭짓점 전부, 번호는 (k, j, i) 사전순
    used = {(i + a, j + b, k + c) for i, j, k in zip(*np.nonzero(mesh.cells != EMPTY)) for a in (0, 1) for b in (0, 1) for c in (0, 1)}
    assert sorted(used, key=lambda q: (q[2], q[1], q[0])) == [tuple(q) for q in mesh.lattice.tolist()]
    np.testing.assert_array_equal(mesh.coords, np.array([[x[i], y[j], z[k]] for i, j, k in mesh.lattice.tolist()]))

    for r, tets in mesh.tets.items():
        assert len(tets) == 6 * int(np.sum(mesh.cells == r))
        steps = np.diff(mesh.lattice[tets], axis=1)  # (m, 3, 3): 경로의 걸음 셋
        assert np.all(np.abs(steps).sum(axis=2) == 1) and np.all(steps.min(axis=2) == 0), f"영역 {r}: 단위 걸음이 아니다"
        assert np.all(steps.sum(axis=1) == 1), f"영역 {r}: 세 걸음이 세 축을 한 번씩 가지 않는다"
        assert mesh.region_nodes[r] == len(set(tets.ravel().tolist()))


@pytest.mark.parametrize(("x", "y", "z", "boxes"), LAYOUTS)
def test_faces_shared_by_two_inside_one_outside(x, y, z, boxes):
    mesh = build(x, y, z, boxes)
    total, _ = _tet_faces(mesh)
    for face, n in total.items():
        assert n == _expected_face_count(mesh, face), f"면 {face}: 사면체 {n}개"


@pytest.mark.parametrize(("x", "y", "z", "boxes"), LAYOUTS)
def test_circumcenter_is_cell_center(x, y, z, boxes):
    """식 (5)의 근거: 모든 사면체의 외심이 칸 가운데(주 대각선 가운데)다."""
    mesh = build(x, y, z, boxes)
    for tets in mesh.tets.values():
        p = mesh.coords[tets]
        a = 2 * (p[:, 1:] - p[:, :1])
        rhs = (p[:, 1:] ** 2).sum(axis=2) - (p[:, :1] ** 2).sum(axis=2)
        center = np.linalg.solve(a, rhs[..., None])[..., 0]
        np.testing.assert_allclose(center, 0.5 * (p[:, 0] + p[:, 3]), rtol=0, atol=1e-9 * float(x[-1] - x[0]))


@pytest.mark.parametrize(("x", "y", "z", "boxes"), LAYOUTS)
def test_volume_is_cell_volume(x, y, z, boxes):
    """식 (5) 앞 단계: Σ 사면체 부피 = 영역 칸 부피(비볼록 영역 포함)."""
    mesh = build(x, y, z, boxes)
    for r, tets in mesh.tets.items():
        p = mesh.coords[tets]
        tet_volume = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])).sum() / 6
        cell_volume = sum(
            (x[i + 1] - x[i]) * (y[j + 1] - y[j]) * (z[k + 1] - z[k]) for i, j, k in zip(*np.nonzero(mesh.cells == r))
        )
        assert tet_volume == pytest.approx(cell_volume, rel=1e-12)
        assert mesh.region_volume[r] == pytest.approx(cell_volume, rel=1e-12)


@pytest.mark.parametrize(("x", "y", "z", "boxes"), LAYOUTS)
def test_interface_triangles_are_faces_of_both_sides(x, y, z, boxes):
    mesh = build(x, y, z, boxes)
    _, per_region = _tet_faces(mesh)
    regions = sorted(mesh.tets)
    for a in regions:
        for b in regions:
            if a >= b:
                continue
            tris, area = mesh.interface(a, b)
            pairs = 0
            for idx in np.ndindex(mesh.cells.shape):
                for axis in range(3):
                    nxt = list(idx)
                    nxt[axis] += 1
                    pairs += {_cell_at(mesh.cells, idx), _cell_at(mesh.cells, tuple(nxt))} == {a, b}
            assert len(tris) == 2 * pairs
            _assert_tris_are_faces(tris, per_region[a], 1, "계면")
            _assert_tris_are_faces(tris, per_region[b], 1, "계면")
            assert area == pytest.approx(_tri_area(mesh, tris), rel=1e-12)


def _contact_cases(mesh):
    """축마다 모든 격자 평면에서 경계 전체를 덮는 사각형(영역 Si)."""
    axes = (mesh.x, mesh.y, mesh.z)
    for axis in range(3):
        for value in axes[axis]:
            rect = [(a[0], a[-1]) for a in axes]
            rect[axis] = (value, value)
            yield axis, value, tuple(rect)


@pytest.mark.parametrize(("x", "y", "z", "boxes"), LAYOUTS)
def test_contact_triangles_are_faces_of_one_side(x, y, z, boxes):
    mesh = build(x, y, z, boxes)
    if SI not in mesh.tets:
        pytest.skip("Si 칸이 없다")
    total, per_region = _tet_faces(mesh)
    axes = (x, y, z)
    for axis, value, rect in _contact_cases(mesh):
        tris, area = mesh.contact(rect, SI)
        p = int(np.searchsorted(axes[axis], value))
        expected = 0
        for idx in np.ndindex(mesh.cells.shape):
            if idx[axis] != p:
                continue
            before = list(idx)
            before[axis] -= 1
            expected += (_cell_at(mesh.cells, idx) == SI) != (_cell_at(mesh.cells, tuple(before)) == SI)
        # 마지막 평면: 뒤 칸이 없으니 앞 칸만 본다
        if p == len(axes[axis]) - 1:
            for idx in np.ndindex(mesh.cells.shape):
                if idx[axis] == p - 1:
                    expected += _cell_at(mesh.cells, idx) == SI
        assert len(tris) == 2 * expected
        assert np.all(mesh.lattice[tris][..., axis] == p)
        _assert_tris_are_faces(tris, per_region[SI], 1, "전극")
        assert area == pytest.approx(_tri_area(mesh, tris), rel=1e-12)
        if p in (0, len(axes[axis]) - 1):
            _assert_tris_are_faces(tris, total, 1, "바깥 전극")


def test_contact_area_is_rect_area():
    x, y, z, boxes = _l_shape_and_hole()
    mesh = build(x, y, z, boxes)
    rect = ((x[0], x[0]), (y[0], y[4]), (z[0], z[3]))  # ㄱ자 Si의 x = 0 면 전체
    tris, area = mesh.contact(rect, SI)
    assert area == pytest.approx((y[4] - y[0]) * (z[3] - z[0]), rel=1e-12)
    part = ((x[0], x[0]), (y[1], y[3]), (z[1], z[2]))
    assert mesh.contact(part, SI)[1] == pytest.approx((y[3] - y[1]) * (z[2] - z[1]), rel=1e-12)
    assert mesh.contact(rect, OX)[1] == 0.0


def test_flipped_diagonal_is_caught():
    """대조: 면을 (b, c) 반대 대각선으로 나눈 삼각형은 사면체 면이 아니라고 잡혀야 한다."""
    x, y, z, boxes = _l_shape_and_hole()
    mesh = build(x, y, z, boxes)
    _, per_region = _tet_faces(mesh)
    tris, _ = mesh.contact(((x[0], x[0]), (y[0], y[4]), (z[0], z[3])), SI)
    _assert_tris_are_faces(tris, per_region[SI], 1, "전극")
    t0, t1 = tris[0::2], tris[1::2]  # (c00, c10, c11), (c00, c01, c11)
    flipped = np.concatenate([np.stack([t0[:, 0], t0[:, 1], t1[:, 1]], 1), np.stack([t0[:, 1], t0[:, 2], t1[:, 1]], 1)])
    with pytest.raises(AssertionError, match="전극 삼각형이 사면체 면이 아니다"):
        _assert_tris_are_faces(flipped, per_region[SI], 1, "전극")


def test_same_input_same_bytes():
    x, y, z, boxes = _random_layout(3)
    one, two = build(x, y, z, boxes), build(x.copy(), y.copy(), z.copy(), list(boxes))
    rect = ((x[0], x[-1]), (y[0], y[0]), (z[0], z[-1]))
    pairs = [(one.cells, two.cells), (one.lattice, two.lattice), (one.interface(SI, OX)[0], two.interface(SI, OX)[0]),
             (one.contact(rect, SI)[0], two.contact(rect, SI)[0])]
    pairs += [(one.tets[r], two.tets[r]) for r in one.tets]
    for a, b in pairs:
        assert a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()


def test_overlapping_boxes_first_wins_and_empty():
    x = y = z = np.array([0.0, 1.0, 2.0]) * NM
    boxes = [(OX, (x[0], x[1]), (y[0], y[2]), (z[0], z[2])), (SI, (x[0], x[2]), (y[0], y[1]), (z[0], z[2]))]
    cells = box_mesh.classify_cells(x, y, z, boxes)
    assert cells[0].tolist() == [[OX, OX], [OX, OX]]
    assert cells[1].tolist() == [[SI, SI], [EMPTY, EMPTY]]
    empty = build(x, y, z, [])
    assert empty.tets == {} and empty.lattice.shape == (0, 3)


def test_imports_neither_devsim_nor_gmsh():
    code = (
        "import sys, opentcad.structure.box_mesh\n"
        "bad = [m for m in ('devsim', 'gmsh') if m in sys.modules]\n"
        "assert not bad, f'box_mesh가 {bad}를 불러왔다'\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True, stdin=subprocess.DEVNULL)


def test_contact_rejects_bad_rect():
    x, y, z, boxes = _l_shape_and_hole()
    mesh = build(x, y, z, boxes)
    with pytest.raises(ValueError, match="축 하나만 길이 0"):
        mesh.contact(((x[0], x[1]), (y[0], y[1]), (z[0], z[1])), SI)
    with pytest.raises(ValueError, match="축 노드에 없다"):
        mesh.contact(((0.5 * (x[0] + x[1]),) * 2, (y[0], y[1]), (z[0], z[1])), SI)
