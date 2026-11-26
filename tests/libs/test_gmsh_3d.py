"""Gmsh → DEVSIM 3D: gmsh Python API로 실리콘·산화막 상자와 physical group을 만들어 .msh로 쓰고 DEVSIM으로 푼다.

필요한 곳: BRIEF '정한 것 > 3D 메쉬'(Gmsh 4.15.2로 만들고 create_gmsh_mesh로 읽는다), 5단계(3D = 2D × 폭),
6단계(FinFET·나노시트).

확인한 사실: DEVSIM 2.12.0의 Gmsh 읽기는 MeshFormat "2.2 0 8"과 "2.1 0 8"(ASCII)만 받는다.
Gmsh 4.15.2의 기본 출력은 "4.1 0 8"이라 ``Mesh.MshFileVersion = 2.2``를 줘야 한다.
길이는 um로 그리고 ``Mesh.ScalingFactor = 1e-4``로 cm 좌표를 쓴다.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import _cases as C

LX, LY, LZ, TOX = 1.0, 0.5, 0.5, 0.05  # um
GATE = (0.3, 0.7)  # 산화막·게이트 x 구간(um)
GROUPS = {"silicon": 3, "oxide": 3, "gate": 2, "si_ox": 2, "source": 2, "drain": 2, "body": 2}


def write_box_msh(path: Path, msh_version: float | None) -> str:
    """실리콘 상자 위 산화막 상자를 만들어 path에 쓴다. 파일의 MeshFormat 줄을 돌려준다."""
    import gmsh

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("box3d")
        occ = gmsh.model.occ
        si = occ.addBox(0, 0, 0, LX, LY, LZ)
        ox = occ.addBox(GATE[0], 0, LZ, GATE[1] - GATE[0], LY, TOX)
        occ.fragment([(3, si)], [(3, ox)])  # 맞닿은 면을 공유하는 등각(conformal) 메쉬
        occ.synchronize()
        eps = 1e-6

        def faces(x0, y0, z0, x1, y1, z1):
            ents = gmsh.model.getEntitiesInBoundingBox(x0 - eps, y0 - eps, z0 - eps, x1 + eps, y1 + eps, z1 + eps, 2)
            return [t for _, t in ents]

        vols = [t for _, t in gmsh.model.getEntities(3)]
        v_si = [t for t in vols if occ.getCenterOfMass(3, t)[2] < LZ]
        v_ox = [t for t in vols if occ.getCenterOfMass(3, t)[2] > LZ]
        tags = {
            "silicon": v_si,
            "oxide": v_ox,
            "gate": faces(GATE[0], 0, LZ + TOX, GATE[1], LY, LZ + TOX),
            "si_ox": faces(GATE[0], 0, LZ, GATE[1], LY, LZ),
            "source": faces(0, 0, 0, 0, LY, LZ),
            "drain": faces(LX, 0, 0, LX, LY, LZ),
            "body": faces(0, 0, 0, LX, LY, 0),
        }
        for name, dim in GROUPS.items():
            assert len(tags[name]) == 1, (name, tags[name])
            g = gmsh.model.addPhysicalGroup(dim, tags[name])
            gmsh.model.setPhysicalName(dim, g, name)
        gmsh.option.setNumber("Mesh.MeshSizeMax", 0.08)
        gmsh.option.setNumber("Mesh.ScalingFactor", 1e-4)  # um → cm
        if msh_version is not None:
            gmsh.option.setNumber("Mesh.MshFileVersion", msh_version)
        gmsh.model.mesh.generate(3)
        gmsh.write(str(path))
    finally:
        gmsh.finalize()
    with open(path, encoding="ascii") as f:
        assert f.readline().strip() == "$MeshFormat"
        return f.readline().strip()


def read_into_devsim(ds, path: Path, device: str = "box3d") -> C.Dev:
    mesh = f"{device}_mesh"
    ds.create_gmsh_mesh(mesh=mesh, file=str(path))
    ds.add_gmsh_region(mesh=mesh, gmsh_name="silicon", region="silicon", material="Si")
    ds.add_gmsh_region(mesh=mesh, gmsh_name="oxide", region="oxide", material="Ox")
    contacts = {"gate": "oxide", "source": "silicon", "drain": "silicon", "body": "silicon"}
    for c, r in contacts.items():
        ds.add_gmsh_contact(mesh=mesh, gmsh_name=c, region=r, name=c, material="metal")
    ds.add_gmsh_interface(mesh=mesh, gmsh_name="si_ox", region0="silicon", region1="oxide", name="si_ox")
    ds.finalize_mesh(mesh=mesh)
    ds.create_device(mesh=mesh, device=device)
    return C.Dev(device=device, silicon=["silicon"], oxide=["oxide"], contacts=contacts, interfaces=["si_ox"])


def test_gmsh_version():
    """pyproject가 고정한 gmsh 4.15.2가 설치되어 있다(BRIEF 정한 것 > 3D 메쉬)."""
    import gmsh

    assert gmsh.__version__ == "4.15.2"


@pytest.mark.slow
def test_gmsh_default_msh41_is_rejected_by_devsim(ds, tmp_path):
    """함정: gmsh 4.15.2 기본 출력(msh 4.1)은 DEVSIM create_gmsh_mesh가 거부한다."""
    path = tmp_path / "box_default.msh"
    assert write_box_msh(path, None) == "4.1 0 8"
    with pytest.raises(ds.error, match=r"MeshFormat 4\.1 0 8 not supported"):
        ds.create_gmsh_mesh(mesh="m41", file=str(path))


@pytest.mark.slow
def test_gmsh_msh22_to_devsim_3d_equilibrium(ds, tmp_path):
    """msh 2.2로 쓴 3D 상자를 DEVSIM이 영역·전극·계면으로 읽고 열평형을 푼다.

    좌표는 cm, 요소는 사면체(노드 4개), 전극·계면 요소는 삼각형(노드 3개)이다.
    """
    path = tmp_path / "box22.msh"
    assert write_box_msh(path, 2.2) == "2.2 0 8"
    dev = read_into_devsim(ds, path)
    assert ds.get_dimension(device=dev.device) == 3
    assert set(ds.get_region_list(device=dev.device)) == {"silicon", "oxide"}
    assert set(ds.get_contact_list(device=dev.device)) == set(dev.contacts)
    assert ds.get_interface_list(device=dev.device) == ("si_ox",)

    x = C.node_array(ds, dev.device, "silicon", "x")
    z = C.node_array(ds, dev.device, "silicon", "z")
    assert x.max() == pytest.approx(LX * C.UM) and z.max() == pytest.approx(LZ * C.UM)

    C.set_doping(ds, dev.device, "silicon", np.zeros_like(x), np.full_like(x, 1e16))
    info_p, info_dd = C.equilibrium(ds, dev, C.MOS_POTENTIAL_TOL, C.MOS_DD_TOL)
    print("3D nodes", len(x), "iterations potential/dd:", len(info_p["iterations"]), len(info_dd["iterations"]))
    for c in ("source", "drain", "body"):
        assert abs(sum(C.contact_currents(ds, dev, c))) < 1e-15  # 3D 단위 A

    tets = ds.get_element_node_list(device=dev.device, region="silicon")
    assert all(len(t) == 4 for t in tets) and max(max(t) for t in tets) < len(x)
    tris = ds.get_element_node_list(device=dev.device, region="silicon", contact="source")
    assert len(tris) > 0 and all(len(t) == 3 for t in tris)
    itris = ds.get_element_node_list(device=dev.device, region="silicon", interface="si_ox")
    assert len(itris) > 0 and all(len(t) == 3 for t in itris)

    ds.interface_model(device=dev.device, interface="si_ox", name="dpot", equation="Potential@r0 - Potential@r1")
    dpot = np.asarray(ds.get_interface_model_values(device=dev.device, interface="si_ox", name="dpot"))
    assert np.max(np.abs(dpot)) < 1e-12

    # 요소 모서리 벡터 값(단면 그림의 전계 화살표 등): 사면체마다 모서리 6개.
    ds.element_from_edge_model(edge_model="ElectricField", device=dev.device, region="silicon")
    ez = ds.get_element_model_values(device=dev.device, region="silicon", name="ElectricField_z")
    assert len(ez) == 6 * len(tets)

    C.set_bias(ds, dev, "gate", 0.5)
    assert C.solve_dc(ds, C.MOS_DD_TOL)["converged"]
