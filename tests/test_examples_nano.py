"""6단계 6b 나노 소자 예제(examples/nanosheet·finfet, 계획 m6-nano 할 일 10)의 sim check·노드 수·W_eff 시험(devsim 없이).

기대값은 박지 않는다: 노드 수는 축 노드(메셔 복제)로 box_mesh 메쉬를 만들어 다시 세고, W_eff는 Si 상자의 변 길이로
6b 기준 소자 표의 식(GAA 2(T + W), FinFET 2H + W)을 다시 계산한다.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from opentcad import cli
from opentcad.structure import axis_nodes, load_structure
from opentcad.structure import box_mesh
from opentcad.structure.geometry import mosfet_geometry, region_boxes, region_node_counts

ROOT = Path(__file__).resolve().parent.parent / "examples"
GAA = [ROOT / "nanosheet" / f"{name}.yaml" for name in ("gaa-L20", "gaa-L1000", "gaa-L1000-dg")]
FIN = [ROOT / "finfet" / "fin-L20.yaml"]


@pytest.mark.parametrize("path", GAA + FIN, ids=lambda p: p.stem)
def test_sim_check_통과와_노드_수(path, capsys):
    assert cli.main(["check", str(path)]) == 0
    lines = capsys.readouterr().out.splitlines()
    structure = load_structure(path)
    nodes = axis_nodes(structure)
    mesh = box_mesh.build(nodes["x"], nodes["y"], nodes["z"], [(k, *box) for k, box in region_boxes(structure)])
    counts, total = region_node_counts(structure)
    assert counts == {r.name: mesh.region_nodes[k] for k, r in enumerate(structure.regions)}
    assert total == len(mesh.lattice)
    assert f"3D 노드: {total}개" in lines
    assert "영역 노드: " + ", ".join(f"{name} {n}개" for name, n in counts.items()) in lines


def _si_spans(path: Path) -> tuple[float, float]:
    """Si 상자 하나의 (y 길이, z 길이)(cm)."""
    structure = load_structure(path)
    (box,) = [b for k, b in region_boxes(structure) if structure.regions[k].material == "Si"]
    return box[1][1] - box[1][0], box[2][1] - box[2][0]


@pytest.mark.parametrize("path", GAA, ids=lambda p: p.stem)
def test_GAA_W_eff는_2T_더하기_2W(path):
    thickness, width = _si_spans(path)
    assert mosfet_geometry(load_structure(path)).W == pytest.approx(2 * (thickness + width), rel=1e-12)


@pytest.mark.parametrize("path", FIN, ids=lambda p: p.stem)
def test_FinFET_W_eff는_2H_더하기_W(path):
    height, width = _si_spans(path)
    assert mosfet_geometry(load_structure(path)).W == pytest.approx(2 * height + width, rel=1e-12)


def test_DG_예제는_끔_짝과_이름_physics만_다르다():
    off = load_structure(ROOT / "nanosheet" / "gaa-L1000.yaml").model_dump(mode="json", by_alias=True)
    on = load_structure(ROOT / "nanosheet" / "gaa-L1000-dg.yaml").model_dump(mode="json", by_alias=True)
    assert on.pop("name") == "gaa-L1000-dg" and off.pop("name") == "gaa-L1000"
    on_models, off_models = on.pop("physics")["models"], off.pop("physics")["models"]
    assert on_models == off_models + ["density_gradient.electron"]
    assert on == off
