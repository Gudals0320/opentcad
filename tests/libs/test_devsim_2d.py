"""DEVSIM 2D: create_2d_mesh로 산화막·실리콘 두 영역, 계면, 전극 4개(게이트·소스·드레인·기판)를 만들고 푼다.

필요한 곳: 3단계(2D 장채널 MOSFET), BRIEF '정한 것 > 3D 메쉬'(1D·2D는 DEVSIM 내장 메셔).
"""

from __future__ import annotations

import numpy as np

import _cases as C


def _surface_electrons(ds, dev):
    """게이트 가운데 아래 실리콘 표면(y = 0) 노드의 전자 농도."""
    x = C.node_array(ds, dev.device, "silicon", "x")
    y = C.node_array(ds, dev.device, "silicon", "y")
    n = C.node_array(ds, dev.device, "silicon", "Electrons")
    xc = 0.5 * sum(C.MOS2D["gate"])
    i = np.argmin(np.abs(y) * 1e6 + np.abs(x - xc))
    assert abs(y[i]) < 1e-12 and abs(x[i] - xc) < 1e-9
    return n[i]


def test_mos_2d_equilibrium(ds):
    """2D MOS 구조가 만들어지고 전위만 → 드리프트-확산 열평형이 수렴한다.

    산화막에는 전위 방정식만, 실리콘에는 전위·전자·정공 방정식이 있고, 계면에서 전위가 이어진다.
    열평형 단자 전류는 사실상 0이다(2D 단위 A/cm).
    """
    dev = C.mos_2d(ds)
    assert ds.get_dimension(device=dev.device) == 2
    assert set(ds.get_region_list(device=dev.device)) == {"air", "oxide", "silicon"}
    assert set(ds.get_contact_list(device=dev.device)) == {"gate", "source", "drain", "body"}
    assert ds.get_interface_list(device=dev.device) == ("si_ox",)

    info_p, info_dd = C.equilibrium(ds, dev, C.MOS_POTENTIAL_TOL, C.MOS_DD_TOL)
    print("iterations potential/dd:", len(info_p["iterations"]), len(info_dd["iterations"]))
    regions = {r["name"]: {e["name"] for e in r["equations"]} for r in info_dd["iterations"][-1]["devices"][0]["regions"]}
    assert regions["silicon"] == {C.PE, C.ECE, C.HCE}
    assert regions["oxide"] == {C.PE}
    assert regions["air"] == set()

    for c in ("source", "drain", "body"):
        i_n, i_p = C.contact_currents(ds, dev, c)
        assert abs(i_n + i_p) < 1e-10, (c, i_n, i_p)

    ds.interface_model(device=dev.device, interface="si_ox", name="dpot", equation="Potential@r0 - Potential@r1")
    dpot = np.asarray(ds.get_interface_model_values(device=dev.device, interface="si_ox", name="dpot"))
    assert np.max(np.abs(dpot)) < 1e-12


def test_mos_2d_gate_inverts_surface(ds):
    """게이트 바이어스가 산화막을 거쳐 실리콘 표면 전자 농도를 바꾼다(반전). 게이트 전하도 읽힌다.

    필요한 곳: 3단계 Id–Vg, SS·Vth 추출, C–V(get_contact_charge).
    """
    dev = C.mos_2d(ds)
    C.equilibrium(ds, dev, C.MOS_POTENTIAL_TOL, C.MOS_DD_TOL)
    n0 = _surface_electrons(ds, dev)
    q0 = ds.get_contact_charge(device=dev.device, contact="gate", equation=C.PE)
    for vg in (0.5, 1.0):
        C.set_bias(ds, dev, "gate", vg)
        assert C.solve_dc(ds, C.MOS_DD_TOL)["converged"], vg
    n1 = _surface_electrons(ds, dev)
    q1 = ds.get_contact_charge(device=dev.device, contact="gate", equation=C.PE)
    print(f"surface n: Vg=0 {n0:.3e}, Vg=1 V {n1:.3e} cm^-3; gate charge {q0:.3e} -> {q1:.3e} C/cm")
    assert n1 > C.MOS2D["na"]
    assert n1 > 100 * n0
    assert q1 > q0


def test_contact_on_outer_mesh_boundary_is_not_created(ds):
    """함정: create_2d_mesh 격자의 바깥 경계 선에 둔 add_2d_contact는 전극을 만들지 못한다(bloat를 줘도).

    DEVSIM 예제처럼 소자를 얇은 공기 영역으로 두르고 전극을 영역과 공기 사이 선에 둔다
    (_cases.mos_2d 참조). 이 동작이 바뀌면 이 시험이 알려 준다.
    """
    m = "edge_mesh"
    ds.create_2d_mesh(mesh=m)
    for pos in (0.0, 1 * C.UM):
        ds.add_2d_mesh_line(mesh=m, dir="x", pos=pos, ps=50 * C.NM)
    for pos in (0.0, 0.5 * C.UM):
        ds.add_2d_mesh_line(mesh=m, dir="y", pos=pos, ps=50 * C.NM)
    ds.add_2d_region(mesh=m, material="Si", region="si")
    ds.add_2d_contact(mesh=m, name="top", region="si", material="metal", yl=0.0, yh=0.0)
    ds.add_2d_contact(mesh=m, name="bot", region="si", material="metal", yl=0.5 * C.UM, yh=0.5 * C.UM, bloat=1e-10)
    ds.finalize_mesh(mesh=m)
    ds.create_device(mesh=m, device="edge")
    assert ds.get_contact_list(device="edge") == ()
