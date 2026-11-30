"""structure.gmsh_mesh: transfinite "Right" 단면과 Kuhn 순서 사면체를 msh 2.2로 쓴다(devsim 없이).

기대값은 구조 파일의 축 노드와 영역 상자에서 식으로 구한다(gmsh_mesh.md 식 (1)–(3)).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from opentcad.structure import axis_nodes, load_structure
from opentcad.structure.geometry import segment_of
from opentcad.structure.gmsh_mesh import write_msh

TINY = Path(__file__).parent / "data" / "stage3" / "mosfet2d_tiny.yaml"
WIDTH = 0.5e-4  # cm
LAYERS = 2


@pytest.fixture(scope="module")
def tiny():
    structure = load_structure(TINY)
    return structure, axis_nodes(structure)


def read_msh(path: Path) -> dict:
    """msh 2.2 ASCII를 읽는다: MeshFormat 줄, 노드 좌표(번호 순), 물리 그룹 이름별 (요소 type, 노드 번호 배열)."""
    lines = path.read_text(encoding="ascii").splitlines()
    fmt = lines[lines.index("$MeshFormat") + 1]
    start = lines.index("$PhysicalNames")
    names = {}
    for row in lines[start + 2 : start + 2 + int(lines[start + 1])]:
        _, tag, name = row.split(maxsplit=2)
        names[int(tag)] = name.strip('"')
    start = lines.index("$Nodes")
    rows = [row.split() for row in lines[start + 2 : start + 2 + int(lines[start + 1])]]
    assert [int(r[0]) for r in rows] == list(range(1, len(rows) + 1))
    coords = np.array([[float(v) for v in r[1:]] for r in rows])
    start = lines.index("$Elements")
    groups: dict[str, list] = {}
    for row in lines[start + 2 : start + 2 + int(lines[start + 1])]:
        v = [int(t) for t in row.split()]
        etype, ntags = v[1], v[2]
        groups.setdefault(names[v[3]], (etype, []))[1].append(v[3 + ntags :])
    return {"format": fmt, "coords": coords, "groups": {k: (t, np.array(e)) for k, (t, e) in groups.items()}}


def lattice(coords: np.ndarray, nodes: dict[str, np.ndarray], zs: np.ndarray) -> np.ndarray:
    """노드 좌표 → 축 번호 (i, j, k)."""
    return np.stack(
        [np.argmin(np.abs(coords[:, a][:, None] - arr[None, :]), axis=1) for a, arr in enumerate((nodes["x"], nodes["y"], zs))],
        axis=1,
    )


def test_2d_nodes_are_tensor_product_of_axis_nodes(tiny, tmp_path):
    """(1) 2D 노드 좌표 집합 = 영역 상자 안 축 노드의 텐서곱의 합집합(식 (1))."""
    structure, nodes = tiny
    msh = read_msh(_write(structure, nodes, tmp_path / "a.msh"))
    expected = set()
    for r in structure.regions:
        xs = nodes["x"][(nodes["x"] >= r.x[0]) & (nodes["x"] <= r.x[1])]
        ys = nodes["y"][(nodes["y"] >= r.y[0]) & (nodes["y"] <= r.y[1])]
        expected |= {(float(x), float(y)) for x in xs for y in ys}
    want = np.array(sorted(expected, key=lambda p: (p[1], p[0])))
    got = msh["coords"]
    assert got.shape == (len(want), 3) and np.all(got[:, 2] == 0)
    scale = nodes["x"][-1] - nodes["x"][0]
    np.testing.assert_allclose(got[:, :2], want, rtol=1e-12, atol=1e-12 * scale)


def test_3d_counts_kuhn_paths_and_volume(tiny, tmp_path):
    """(2) 노드 = 2D × (layers+1), 사면체 = 3 × 삼각형 × layers, 모두 단위 걸음 경로(식 (2)), 부피 합 = 영역 부피(식 (3))."""
    structure, nodes = tiny
    flat = read_msh(_write(structure, nodes, tmp_path / "2d.msh"))
    info = write_msh(structure, nodes, tmp_path / "3d.msh", width=WIDTH, layers=LAYERS)
    msh = read_msh(tmp_path / "3d.msh")
    assert len(msh["coords"]) == info.n_nodes == len(flat["coords"]) * (LAYERS + 1)
    zs = WIDTH * np.arange(LAYERS + 1) / LAYERS
    ijk = lattice(msh["coords"], nodes, zs)
    for r in structure.regions:
        etype, tets = msh["groups"][r.name]
        assert etype == 4
        assert len(tets) == 3 * len(flat["groups"][r.name][1]) * LAYERS
        path = ijk[tets - 1]  # (사면체, 꼭짓점, 축)
        order = np.argsort(path.sum(axis=2), axis=1, kind="stable")
        path = np.take_along_axis(path, order[:, :, None], axis=1)
        steps = np.diff(path, axis=1)
        assert np.all((steps >= 0).all(axis=2) & (steps.sum(axis=2) == 1)), "Kuhn 단위 걸음 경로가 아니다"
        assert np.all(steps.sum(axis=1) == 1)  # 세 걸음이 x·y·z 하나씩
        p = msh["coords"][tets - 1]
        volume = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])).sum() / 6
        box = (r.x[1] - r.x[0]) * (r.y[1] - r.y[0]) * WIDTH
        assert volume == pytest.approx(box, rel=1e-12)


def test_same_input_same_bytes(tiny, tmp_path):
    """(3) 같은 입력 두 번 → 파일 바이트가 같다(시각·경로 없음)."""
    structure, nodes = tiny
    a = write_msh(structure, nodes, tmp_path / "a.msh", width=WIDTH, layers=LAYERS)
    b = write_msh(structure, nodes, tmp_path / "b.msh", width=WIDTH, layers=LAYERS)
    assert a == b
    assert (tmp_path / "a.msh").read_bytes() == (tmp_path / "b.msh").read_bytes()


@pytest.mark.parametrize("three_d", [False, True])
def test_contact_elements_per_cell(tiny, tmp_path, three_d):
    """(4) 전극 요소 수 = 구간 칸 수(2D, 선) 또는 2 × 칸 수 × layers(3D, 삼각형)."""
    structure, nodes = tiny
    kw = {"width": WIDTH, "layers": LAYERS} if three_d else {}
    info = write_msh(structure, nodes, tmp_path / "c.msh", **kw)
    msh = read_msh(tmp_path / "c.msh")
    for c in structure.contacts:
        axis, _, (lo, hi) = segment_of(c.x, c.y)
        free = nodes["xy"[1 - axis]]
        span = free[(free >= lo) & (free <= hi)]
        cells = len(span) - 1
        etype, elements = msh["groups"][c.name]
        if three_d:
            assert (etype, len(elements)) == (2, 2 * cells * LAYERS)
            assert info.contact_nodes[c.name] == len(span) * (LAYERS + 1)
        else:
            assert (etype, len(elements)) == (1, cells)
            assert info.contact_nodes[c.name] == len(span)


def test_mesh_format_22(tiny, tmp_path):
    """(5) DEVSIM이 읽는 MeshFormat "2.2 0 8"이다."""
    structure, nodes = tiny
    assert read_msh(_write(structure, nodes, tmp_path / "f.msh"))["format"] == "2.2 0 8"


@pytest.mark.parametrize("kw", [{"width": WIDTH}, {"layers": LAYERS}])
def test_width_and_layers_together(tiny, tmp_path, kw):
    """(6) width·layers 중 하나만 주면 ValueError."""
    structure, nodes = tiny
    with pytest.raises(ValueError, match="width와 layers"):
        write_msh(structure, nodes, tmp_path / "w.msh", **kw)
    assert not (tmp_path / "w.msh").exists()


def test_left_diagonal_is_rejected(tiny, tmp_path, monkeypatch):
    """(7) transfinite 배열을 "Left"로 바꾸면 Kuhn 검사가 RuntimeError를 낸다(식 (1)·(2))."""
    import gmsh

    structure, nodes = tiny
    original = gmsh.model.geo.mesh.setTransfiniteSurface

    def left(tag, arrangement="Left", corner_tags=[]):  # noqa: B006 - gmsh API 서명 그대로
        return original(tag, "Left", corner_tags)

    monkeypatch.setattr(gmsh.model.geo.mesh, "setTransfiniteSurface", left)
    with pytest.raises(RuntimeError, match="단면 삼각형이 주 대각선이 아니다"):
        write_msh(structure, nodes, tmp_path / "l.msh")
    monkeypatch.undo()
    write_msh(structure, nodes, tmp_path / "after.msh")  # finally에서 finalize했으니 다시 쓸 수 있다


def _write(structure, nodes, path: Path) -> Path:
    write_msh(structure, nodes, path)
    return path
