"""결과 꺼내기: 공통 결과 형식과 3D 단면 슬라이스에 필요한 값(좌표, 요소 연결, 영역별 값)을 DEVSIM에서 얻는다.

쓰는 API: get_node_model_values, get_edge_model_values, edge_from_node_model, get_element_node_list,
interface_model / get_interface_model_values, element_from_edge_model, write_devices, load_devices.
필요한 곳: PLAN 1단계 공통 결과 형식 첫판, BRIEF '무엇 > 결과'(3D 단면 슬라이스, 리포트).
3D 요소 연결(사면체)은 test_gmsh_3d.py에서 확인한다.
"""

from __future__ import annotations

import numpy as np
import pytest

import _cases as C


def _edge_nodes(ds, device: str, region: str) -> np.ndarray:
    """edge마다 (n0, n1) 노드 번호. node_index를 edge 모델로 펼쳐 얻는다."""
    ds.edge_from_node_model(device=device, region=region, node_model="node_index")
    n0 = ds.get_edge_model_values(device=device, region=region, name="node_index@n0")
    n1 = ds.get_edge_model_values(device=device, region=region, name="node_index@n1")
    return np.column_stack([n0, n1]).astype(int)


def test_extract_1d(ds):
    """1D: 노드 좌표·해, edge 연결·길이·전류, 전극 노드를 얻는다. edge 전류는 n0→n1 방향 성분이다."""
    dev = C.diode_1d(ds)
    C.equilibrium(ds, dev)
    C.set_bias(ds, dev, "anode", 0.3)
    assert C.solve_dc(ds, C.DD_TOL)["converged"]
    x = C.node_array(ds, dev.device, "si", "x")
    n = len(x)
    for name in ("Potential", "Electrons", "Holes", "NetDoping", "Donors", "Acceptors", "NodeVolume"):
        assert len(C.node_array(ds, dev.device, "si", name)) == n, name
    assert np.all(np.diff(x) > 0)  # 1D 노드 번호는 x 순서

    edges = _edge_nodes(ds, dev.device, "si")
    assert len(edges) == n - 1
    length = np.asarray(ds.get_edge_model_values(device=dev.device, region="si", name="EdgeLength"))
    assert length.sum() == pytest.approx(x[-1] - x[0])
    assert np.allclose(x[edges[:, 1]] - x[edges[:, 0]], length)  # 모든 edge가 +x 방향
    jn = np.asarray(ds.get_edge_model_values(device=dev.device, region="si", name="ElectronCurrent"))
    jp = np.asarray(ds.get_edge_model_values(device=dev.device, region="si", name="HoleCurrent"))
    # 순방향 전류는 양극(x=0)에서 음극으로 +x 방향으로 흐르고, 1D에서는 모든 edge에서 거의 같다.
    # 전극 전류는 전극에 닿은 edge의 전류와 같다. edge 사이 차이(잡음 바닥)는 바이어스와 상관없이
    # 절대 약 1.3e-9 A/cm^2(접합의 1 nm 격자 부근)다.
    jt = jn + jp
    i_anode = sum(C.contact_currents(ds, dev, "anode"))
    i_cathode = sum(C.contact_currents(ds, dev, "cathode"))
    assert jt[0] == pytest.approx(i_anode, rel=1e-12)
    assert jt[-1] == pytest.approx(-i_cathode, rel=1e-12)
    print("max |J_edge - I_anode| (A/cm^2):", np.abs(jt - i_anode).max())
    assert np.abs(jt - i_anode).max() < 1e-8

    anode = ds.get_element_node_list(device=dev.device, region="si", contact="anode")
    cathode = ds.get_element_node_list(device=dev.device, region="si", contact="cathode")
    assert anode == ((0,),) and cathode == ((n - 1,),)


def test_extract_2d(ds):
    """2D: 삼각형 요소 연결, 전극·계면 요소(선분), 계면 양쪽 노드 짝, 요소별 벡터 값을 얻는다."""
    dev = C.mos_2d(ds)
    C.equilibrium(ds, dev, C.MOS_POTENTIAL_TOL, C.MOS_DD_TOL)
    x = C.node_array(ds, dev.device, "silicon", "x")
    y = C.node_array(ds, dev.device, "silicon", "y")
    n = len(x)
    tris = ds.get_element_node_list(device=dev.device, region="silicon")
    assert all(len(t) == 3 for t in tris) and max(max(t) for t in tris) < n
    edges = _edge_nodes(ds, dev.device, "silicon")
    assert len(edges) == len(ds.get_edge_model_values(device=dev.device, region="silicon", name="ElectronCurrent"))
    for c in ("source", "drain", "body"):
        segs = ds.get_element_node_list(device=dev.device, region="silicon", contact=c)
        assert len(segs) > 0 and all(len(s) == 2 for s in segs), c
    gate = ds.get_element_node_list(device=dev.device, region="oxide", contact="gate")
    assert len(gate) > 0

    # 계면 노드 짝: 같은 자리의 실리콘 노드와 산화막 노드 번호.
    ds.interface_model(device=dev.device, interface="si_ox", name="i0", equation="node_index@r0")
    ds.interface_model(device=dev.device, interface="si_ox", name="i1", equation="node_index@r1")
    i0 = np.asarray(ds.get_interface_model_values(device=dev.device, interface="si_ox", name="i0"), dtype=int)
    i1 = np.asarray(ds.get_interface_model_values(device=dev.device, interface="si_ox", name="i1"), dtype=int)
    xo = C.node_array(ds, dev.device, "oxide", "x")
    yo = C.node_array(ds, dev.device, "oxide", "y")
    assert np.allclose(x[i0], xo[i1]) and np.allclose(y[i0], yo[i1])
    assert np.allclose(y[i0], 0.0)

    # 요소 모서리 벡터 값: 삼각형마다 모서리 3개.
    ds.element_from_edge_model(edge_model="ElectricField", device=dev.device, region="silicon")
    ex = ds.get_element_model_values(device=dev.device, region="silicon", name="ElectricField_x")
    assert len(ex) == 3 * len(tris)


def test_write_devices_formats(ds, tmp_path):
    """write_devices가 받는 형식은 devsim, devsim_data, tecplot, vtk 넷이다(HDF5 등은 없다).

    vtk는 .vtm 묶음 + 영역마다 .vtu + .visit 파일을 쓴다. devsim 형식은 load_devices로 다시 읽힌다.
    """
    dev = C.mos_2d(ds)
    C.equilibrium(ds, dev, C.MOS_POTENTIAL_TOL, C.MOS_DD_TOL)
    pot = {r: C.node_array(ds, dev.device, r, "Potential") for r in ("silicon", "oxide")}
    for typ, name in (("devsim", "m.devsim"), ("devsim_data", "m.devsim_data"), ("tecplot", "m.tec")):
        ds.write_devices(file=str(tmp_path / name), type=typ)
        assert (tmp_path / name).stat().st_size > 0, typ
    ds.write_devices(file=str(tmp_path / "m_vtk"), type="vtk")
    vtk = sorted(p.name for p in tmp_path.glob("m_vtk*"))
    regions = ds.get_region_list(device=dev.device)
    assert vtk == sorted(["m_vtk.vtm", "m_vtk.visit"] + [f"m_vtk_{i}.vtu" for i in range(len(regions))])
    with pytest.raises(ds.error, match='Please select from "devsim", "devsim_data", "vtk", or "tecplot"'):
        ds.write_devices(file=str(tmp_path / "m.h5"), type="hdf5")

    ds.reset_devsim()
    ds.load_devices(file=str(tmp_path / "m.devsim"))
    assert ds.get_device_list() == (dev.device,)
    for r, values in pot.items():
        assert np.allclose(C.node_array(ds, dev.device, r, "Potential"), values, rtol=1e-12, atol=1e-15), r
