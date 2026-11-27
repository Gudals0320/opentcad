"""structure/mesh.py 시험: DEVSIM 메셔 간격 규칙 복제(MeshUtil.cc getPoints)와 조각 간격·이분 반분.

복제가 DEVSIM 1D·2D 메셔가 만든 노드와 같은지(복제 = DEVSIM)를 `ds` fixture로 직접 대조하고,
계획의 기준 소자 선(diode1d, mosfet2d)에서 실측한 노드 수·간격비를 값으로 고정한다.
유도 노트: src/opentcad/structure/mesh.md
"""

from __future__ import annotations

import numpy as np
import pytest

from opentcad.structure import mesh as sm

NM = 1e-7  # cm
UM = 1e-4  # cm

DIODE_X = [(0.0, 10 * NM), (0.5 * UM, 1 * NM), (1 * UM, 10 * NM)]

# 계획의 mosfet2d 구조 파일(2D 구조 파일 형식)의 메쉬 선. (위치 cm, spacing cm)
MOS_X = [
    (0 * UM, 10 * NM),
    (0.4 * UM, 10 * NM),
    (0.5 * UM, 10 * NM),
    (0.6 * UM, 10 * NM),
    (1.2 * UM, 50 * NM),
    (1.8 * UM, 50 * NM),
    (2.4 * UM, 10 * NM),
    (2.5 * UM, 10 * NM),
    (2.6 * UM, 10 * NM),
    (3 * UM, 10 * NM),
]
MOS_Y = [
    (-10 * NM, 1 * NM),
    (-1 * NM, 1 * NM),
    (0 * NM, 0.1 * NM),
    (91 * NM, 10 * NM),
    (0.1 * UM, 10 * NM),
    (0.2 * UM, 10 * NM),
    (1 * UM, 50 * NM),
]


def _gaps(points) -> np.ndarray:
    return np.diff(np.asarray(points, dtype=float))


# --- 간격 규칙(get_points) -------------------------------------------------


def test_constants_follow_devsim_and_plan():
    assert sm.TOLERANCE == 1.0e-10
    assert sm.SLIVER_ABS == 1e-9
    assert sm.SLIVER_REL == 0.1


def test_equidistance_with_remainder_snaps_to_end():
    # 양쪽 간격이 같으면 equidistance(식 1): 3 nm씩 가다 마지막은 남은 1 nm로 xh에 붙는다.
    pts = sm.get_points(0.0, 10 * NM, 3 * NM, 3 * NM)
    assert pts[-1] == 10 * NM
    np.testing.assert_allclose(_gaps(pts), [3 * NM, 3 * NM, 3 * NM, 1 * NM], rtol=1e-12)


def test_variable_grows_geometrically_from_sl_to_xh():
    # 식 (2): 간격이 sl·r^i로 늘고 r = (L - sl)/(L - sh). 끝은 xh에 붙는다.
    xl, xh, sl, sh = 0.0, 100 * NM, 1 * NM, 10 * NM
    pts = sm.get_points(xl, xh, sl, sh)
    r = (xh - xl - sl) / (xh - xl - sh)
    gaps = _gaps(pts)
    assert pts[0] == xl and pts[-1] == xh
    assert gaps[0] == pytest.approx(sl, rel=1e-12)
    np.testing.assert_allclose(gaps[1:-1] / gaps[:-2], r, rtol=1e-9)
    assert np.all(gaps > 0)


def test_bad_input_branch_uses_single_interval():
    # 식 (4)의 둘째 갈래: xl + sl > xh - sh이면 구간 전체를 한 간격으로 쓴다.
    assert sm.get_points(0.0, 10 * NM, 6 * NM, 5 * NM) == [0.0, 10 * NM]


def test_equal_spacing_branch_is_relative_to_sh():
    # 식 (4)의 첫 갈래: |sh - sl|/sh < TOLERANCE이면 equidistance(sl).
    pts = sm.get_points(0.0, 100 * NM, 10 * NM, 10 * NM * (1 + 1e-12))
    np.testing.assert_allclose(_gaps(pts), 10 * NM, rtol=1e-9)


def test_variable_leaves_remainder_gap_at_end():
    # (b) 0.1 nm -> 10 nm가 70 nm에서 만나면 마지막 두 간격이 9.767 nm·1.642 nm다(이웃비 약 5.95).
    pts = sm.get_points(0.0, 70 * NM, 0.1 * NM, 10 * NM)
    last = _gaps(pts)[-2:]
    assert last[0] / NM == pytest.approx(9.767, rel=1e-3)
    assert last[1] / NM == pytest.approx(1.642, rel=1e-3)
    assert last[0] / last[1] == pytest.approx(5.95, rel=1e-2)


def test_variable_end_inserts_xh_minus_sh_point():
    # (a2) 식 (3): 직전 점이 xh - sh 바로 아래에 멈추면 xh - sh를 먼저 넣고 xh를 붙인다.
    xh = 100 * NM
    pts = sm.get_points(0.0, xh, 2 * NM, 0.1 * NM)
    np.testing.assert_allclose(np.array(pts[-3:]) / NM, [99.899, 99.9, 100.0], atol=1e-4)
    lines = [(0.0, 2 * NM), (xh, 0.1 * NM)]
    found = sm.slivers(lines, np.asarray(pts))
    assert len(found) == 1
    start, width = found[0]
    assert start / NM == pytest.approx(99.899, abs=1e-4)
    assert width / NM == pytest.approx(0.001, abs=1e-4)


# --- axis_nodes·axis_stats·slivers -----------------------------------------


def test_axis_nodes_sorts_lines_and_joins_intervals():
    nodes = sm.axis_nodes(list(reversed(DIODE_X)))
    assert nodes[0] == 0.0 and nodes[-1] == 1 * UM
    assert np.all(np.diff(nodes) > 0)
    # 이웃 구간 사이 선 위치는 한 번만 들어간다.
    assert np.count_nonzero(nodes == 0.5 * UM) == 1


def test_diode1d_lines_give_257_nodes_and_min_gap():
    nodes = sm.axis_nodes(DIODE_X)
    stats = sm.axis_stats(nodes)
    assert stats.n_nodes == 257
    assert stats.min_spacing / NM == pytest.approx(0.51, abs=0.01)
    assert sm.slivers(DIODE_X, nodes) == []


def test_mosfet2d_x_axis():
    nodes = sm.axis_nodes(MOS_X)
    stats = sm.axis_stats(nodes)
    assert stats.n_nodes == 181
    assert stats.max_ratio == pytest.approx(1.1566, abs=1e-3)
    assert sm.slivers(MOS_X, nodes) == []


def test_mosfet2d_y_axis_total_and_silicon_range():
    nodes = sm.axis_nodes(MOS_Y)
    assert len(nodes) == 95
    # 산화막 y in [-10 nm, 0]은 노드 11, Si [0, 1 um]는 85, 둘이 y = 0 노드를 공유한다.
    assert sm.axis_stats(nodes, -10 * NM, 0.0).n_nodes == 11
    si = sm.axis_stats(nodes, 0.0, 1 * UM)
    assert si.n_nodes == 85
    assert si.min_spacing / NM == pytest.approx(0.1, abs=1e-4)
    assert si.max_ratio == pytest.approx(1.1222, abs=1e-3)
    assert sm.slivers(MOS_Y, nodes) == []


def test_axis_stats_ratio_only_between_gaps_inside_range():
    nodes = np.array([0.0, 1.0, 2.0, 4.0, 8.0]) * NM
    assert sm.axis_stats(nodes).max_ratio == pytest.approx(2.0)
    # [0, 4]는 간격 1, 1, 2만 본다: 최대비 2. [0, 2]는 간격 1, 1: 비 1.
    assert sm.axis_stats(nodes, 0.0, 4 * NM).max_ratio == pytest.approx(2.0)
    assert sm.axis_stats(nodes, 0.0, 2 * NM).max_ratio == pytest.approx(1.0)
    # 간격이 하나뿐이면 1.0.
    assert sm.axis_stats(nodes, 0.0, 1 * NM).max_ratio == 1.0


def test_axis_stats_compares_closed_range_exactly():
    # 계약: 호출자가 노드 float로 맞춘(snap) 경계를 넘기고, axis_stats는 닫힌 범위를 정확히 비교한다.
    # 경계(6.995e-8)가 마지막 노드(7e-8)보다 5e-11 cm 안쪽이다(< TOLERANCE). 범위 밖 간격 5e-8은 세지 않는다:
    # 범위 안 노드는 0, 1e-8, 2e-8이고 간격은 1e-8 두 개라 최대비 1.0이다.
    lines = [(0.0, 1e-8), (1e-8, 1e-8), (2e-8, 5e-8), (7e-8, 5e-8)]
    nodes = sm.axis_nodes(lines)
    assert sm.slivers(lines, nodes) == []
    stats = sm.axis_stats(nodes, 0.0, 6.995e-8)
    assert stats.n_nodes == 3
    assert stats.min_spacing == pytest.approx(1e-8)
    assert stats.max_ratio == 1.0
    # 스냅하지 않은 경계는 허용 없이 정확히 비교한다: 노드보다 조금 작은 hi는 그 노드를 뺀다.
    assert sm.axis_stats(nodes, 0.0, 2e-8 * (1 - 1e-13)).n_nodes == 2
    # 같은 경계를 snap(D-5 허용치)으로 맞춰 넘기면 노드 float가 되어 끝 노드가 들어온다.
    hi = sm.snap(2e-8 * (1 - 1e-13), nodes, 1e-9 * 7e-8)
    assert sm.axis_stats(nodes, 0.0, hi).n_nodes == 3


def test_single_interval_line_pair_makes_one_sliver():
    # (e) D-4: (-10 nm, 2 nm)·(0, 0.1 nm)는 요청 0.1 nm의 0.05배인 조각 하나를 만든다. DEVSIM 1D 메셔도 같은
    # 마지막 간격 0.005265 nm를 낸다(계획 D-4 본문의 0.0026 nm는 이 구성의 값이 아니다: 할 일 2 보고 참조).
    lines = [(-10 * NM, 2 * NM), (0.0, 0.1 * NM)]
    nodes = sm.axis_nodes(lines)
    found = sm.slivers(lines, nodes)
    assert len(found) == 1
    assert found[0][1] < sm.SLIVER_ABS
    assert found[0][1] / NM == pytest.approx(0.005265, rel=1e-3)
    assert found[0][1] < sm.SLIVER_REL * 0.1 * NM


def test_slivers_flags_gap_below_relative_limit_only():
    # 절대 한도(0.01 nm)는 넘지만 둘러싼 선 spacing 최소(1 nm)의 0.1배(0.1 nm)보다 작은 간격도 조각이다.
    lines = [(0.0, 1 * NM), (10 * NM, 1 * NM)]
    nodes = np.array([0.0, 5 * NM, 9.95 * NM, 10 * NM])
    assert sm.slivers(lines, nodes) == [(pytest.approx(9.95 * NM), pytest.approx(0.05 * NM))]


# --- snap·on_node·bisect·explicit_lines ------------------------------------


def test_snap_returns_node_float_and_rejects_off_node():
    # (g) 2.6 um는 노드 float(2.6 * UM = 0.00026000000000000003)로 바뀐다.
    nodes = sm.axis_nodes(MOS_X)
    snapped = sm.snap(2.6e-4, nodes, 1e-9)
    assert type(snapped) is float
    assert snapped in nodes.tolist()
    assert snapped == 2.6 * UM
    with pytest.raises(ValueError):
        sm.snap(2.6e-4 + 5 * NM, nodes, 1e-9)
    with pytest.raises(ValueError):
        sm.snap(5e-4, nodes, 1e-9)


def test_on_node():
    nodes = sm.axis_nodes(MOS_X)
    assert sm.on_node(2.6e-4, nodes, 1e-9)
    assert not sm.on_node(2.6e-4 + 5 * NM, nodes, 1e-9)


def test_bisect_halves_every_gap():
    # (f) 모든 간격의 가운데 점을 더한다: 181 -> 361, 95 -> 189, 원래 노드는 그대로, 간격은 정확히 반.
    for lines, n_base, n_fine in ((MOS_X, 181, 361), (MOS_Y, 95, 189)):
        base = sm.axis_nodes(lines)
        fine = sm.bisect(base)
        assert (len(base), len(fine)) == (n_base, n_fine)
        np.testing.assert_array_equal(fine[0::2], base)
        # 좌표가 최대 3e-4 cm라 반올림 오차(약 5e-20 cm)가 5 nm 간격에 1e-11 상대로 남는다.
        np.testing.assert_allclose(_gaps(fine)[0::2], _gaps(base) / 2, rtol=1e-9)
        np.testing.assert_allclose(_gaps(fine)[1::2], _gaps(base) / 2, rtol=1e-9)


def test_explicit_lines_use_next_and_previous_gaps():
    nodes = np.array([0.0, 1.0, 3.0, 6.0]) * NM
    lines = sm.explicit_lines(nodes)
    assert [pos for pos, _, _ in lines] == nodes.tolist()
    # (pos, ps = 다음 간격, ns = 앞 간격), 끝은 있는 쪽 간격.
    np.testing.assert_allclose(
        np.array(lines) / NM,
        [[0, 1, 1], [1, 2, 1], [3, 3, 2], [6, 3, 3]],
        rtol=1e-12,
    )


# --- 복제 = DEVSIM ---------------------------------------------------------


def _devsim_nodes_1d(ds, lines) -> np.ndarray:
    ds.create_1d_mesh(mesh="m1")
    for i, (at, spacing) in enumerate(lines):
        tag = "left" if i == 0 else "right" if i == len(lines) - 1 else ""
        ds.add_1d_mesh_line(mesh="m1", pos=at, ps=spacing, ns=spacing, tag=tag)
    ds.add_1d_contact(mesh="m1", name="a", tag="left", material="metal")
    ds.add_1d_contact(mesh="m1", name="b", tag="right", material="metal")
    ds.add_1d_region(mesh="m1", material="Si", region="si", tag1="left", tag2="right")
    ds.finalize_mesh(mesh="m1")
    ds.create_device(mesh="m1", device="d1")
    return np.asarray(ds.get_node_model_values(device="d1", region="si", name="x"))


def _devsim_axes_2d(ds, x_lines, y_lines) -> tuple[np.ndarray, np.ndarray]:
    """2D 메셔에 (pos, ps, ns) 선을 넣어 만든 노드의 고유 x·y를 돌려준다(영역 하나 전체 Si)."""
    ds.create_2d_mesh(mesh="m2")
    for axis, lines in (("x", x_lines), ("y", y_lines)):
        for pos, ps, ns in lines:
            ds.add_2d_mesh_line(mesh="m2", dir=axis, pos=pos, ps=ps, ns=ns)
    ds.add_2d_region(mesh="m2", material="Si", region="si")
    ds.finalize_mesh(mesh="m2")
    ds.create_device(mesh="m2", device="d2")
    x = np.asarray(ds.get_node_model_values(device="d2", region="si", name="x"))
    y = np.asarray(ds.get_node_model_values(device="d2", region="si", name="y"))
    return np.unique(x), np.unique(y)


def _same_axis(replica: np.ndarray, devsim_axis: np.ndarray) -> None:
    assert len(devsim_axis) == len(replica)
    assert np.max(np.abs(devsim_axis - replica)) <= 1e-13


def test_replica_matches_devsim_1d_diode(ds):
    _same_axis(sm.axis_nodes(DIODE_X), np.unique(_devsim_nodes_1d(ds, DIODE_X)))


def test_replica_matches_devsim_2d_mosfet(ds):
    x, y = _devsim_axes_2d(
        ds,
        [(at, s, s) for at, s in MOS_X],
        [(at, s, s) for at, s in MOS_Y],
    )
    _same_axis(sm.axis_nodes(MOS_X), x)
    _same_axis(sm.axis_nodes(MOS_Y), y)


def test_explicit_bisect_lines_reproduce_nodes_in_devsim_2d(ds):
    # D-22: 이분 노드를 (pos, ps, ns)로 넘기면 DEVSIM이 그 노드를 그대로 낸다.
    x_fine = sm.bisect(sm.axis_nodes(MOS_X))
    y_fine = sm.bisect(sm.axis_nodes(MOS_Y))
    x, y = _devsim_axes_2d(ds, sm.explicit_lines(x_fine), sm.explicit_lines(y_fine))
    _same_axis(x_fine, x)
    _same_axis(y_fine, y)
