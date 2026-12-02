"""배치 작업 메모리 어림(B-16 고침, 계획 m5-3d 할 일 7): 실측 표의 모든 행에서 어림 ≥ 실측, 그리고 지나치게 크지 않다(≤ 1.6 × 실측).

노드 수는 구조 파일에서 ``structure.mesh``의 축 노드(``axis_nodes``·``snap``)로 따로 센다. DEVSIM은 부르지 않는다.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from opentcad import batch
from opentcad.structure import load_structure
from opentcad.structure.mesh import axis_nodes, snap

ROOT = Path(__file__).resolve().parent.parent
MODELS = ROOT / "examples" / "models"
GIB = 2**30
L1P00 = ROOT / "examples" / "shortchannel" / "mosfet2d-L1p00.yaml"
# 계획 실측(m5-plan 3절, proto 단독 프로세스): L1p00 4단계 단면(examples/shortchannel/mosfet2d-L1p00.yaml의 x·y 메쉬)을
# z 층 5(노드 층 6)로 늘인 3D, extended·threads 6, 최대 private 8.39 GB(Left extrude, Right Kuhn은 7.74 GB).
L1P00_3D_LAYERS = 6
L1P00_3D_GB = 8.39

# (구조 파일, 표기 출처, 실측 GiB). 2D·1D 행은 docs/experiments/devsim-parallel.md "모델 켠 자식의 메모리"(4b 모델 비교 배치,
# spawn 자식 프로세스 트리 private 최대, 범위면 큰 쪽)이고, 3D c20은 계획 실측(m5-plan 3절, 약 42,000 노드 4.68 GB)이다.
ROWS = [
    (MODELS / "mos-L0p50-off.yaml", "devsim-parallel 4b", 1.90),
    (MODELS / "mos-L0p50-vs.yaml", "devsim-parallel 4b", 2.82),
    (MODELS / "mos-L0p50-ii.yaml", "devsim-parallel 4b", 2.16),
    (MODELS / "mos-L2p00-off.yaml", "devsim-parallel 4b", 2.02),
    (MODELS / "mos-L2p00-dg.yaml", "devsim-parallel 4b", 2.32),
    (MODELS / "diode-off.yaml", "devsim-parallel 4b(하한)", 1.54),
    (ROOT / "examples" / "mosfet3d" / "mosfet3d.yaml", "계획 실측 c20", 4.68e9 / GIB),
]


def section_nodes(structure) -> int:
    """반도체 영역의 x(1D) 또는 x–y(2D·3D 단면) 노드 수. 1D는 첫째·마지막 메쉬 선이 영역의 양 끝이다."""
    if structure.dimension == 1:
        return len(axis_nodes([(line.at, line.spacing) for line in structure.mesh.x]))
    silicon = next(region for region in structure.regions if region.material == "Si")
    count = 1
    for axis in ("x", "y"):
        nodes = axis_nodes([(line.at, line.spacing) for line in getattr(structure.mesh, axis)])
        lo, hi = (snap(value, nodes, 1e-12) for value in getattr(silicon, axis))
        count *= sum(lo <= node <= hi for node in nodes)
    return count


def counted_nodes(structure) -> int:
    return section_nodes(structure) * (structure.z.n_layers + 1 if structure.dimension == 3 else 1)


@pytest.mark.parametrize(("path", "source", "measured"), ROWS, ids=[row[0].stem for row in ROWS])
def test_estimate_covers_measured_memory(path, source, measured):
    structure = load_structure(path)
    nodes = counted_nodes(structure)
    assert batch._semiconductor_nodes(structure, "base") == nodes  # 배치가 세는 노드(3D는 단면 × z 노드 층)와 같다
    estimate = batch.task_memory_gib(nodes, structure.dimension, structure.physics.models)
    assert measured <= estimate <= 1.6 * measured, (source, nodes, estimate)


def test_estimate_covers_four_stage_section_3d():
    structure = load_structure(L1P00)
    assert structure.dimension == 2
    nodes = section_nodes(structure) * L1P00_3D_LAYERS
    measured = L1P00_3D_GB * 1e9 / GIB
    estimate = batch.task_memory_gib(nodes, 3, structure.physics.models)
    assert measured <= estimate <= 1.6 * measured, (nodes, estimate)


def test_element_current_raises_only_two_dimensional_slope():
    vs = load_structure(MODELS / "mos-L0p50-vs.yaml").physics.models
    off = load_structure(MODELS / "mos-L0p50-off.yaml").physics.models
    assert batch.ELEMENT_MODEL in vs and batch.ELEMENT_MODEL not in off
    gain = batch.task_memory_gib(10_000, 2, vs) - batch.task_memory_gib(10_000, 2, off)
    assert gain == pytest.approx(batch.MEMORY_ELEMENT_PER_KNODE_GIB * 10)
    assert batch.task_memory_gib(10_000, 3, vs) == batch.task_memory_gib(10_000, 3, off)


# 3D 상자 모드 어림(계획 m6-nano 할 일 11): (이름, 전체 노드 수, 모델, 실측 GiB). 출처는 계획 기록 m6-plan-measurements.md
# (프로세스 최대 private, extended·스레드 6, 6a cubit02 double만 double). 6a는 devsim_3dmos Gmsh 메쉬(element 전자·정공, Klaassen)로
# element 계수의 근거다. 노드 수는 기록의 값이다(상자 구조 파일은 예제 할 일의 몸이다).
BOX_BASE = ("poisson", "continuity", "srh", "mobility.constant")
BOX_DG = (*BOX_BASE, batch.DG_MODEL)
ELEMENT_EH = ("poisson", "continuity", "srh", "mobility.klaassen", batch.ELEMENT_MODEL, "continuity.hole_element")
BOX_ROWS = [
    ("gaa20", 57_755, BOX_BASE, 5.04),
    ("gaa20-dg", 57_755, BOX_DG, 7.03),
    ("fin20", 74_145, BOX_BASE, 5.39),
    ("gaa1000", 66_689, BOX_BASE, 5.57),
    ("gaa1000-dg", 66_689, BOX_DG, 7.78),
    ("gaa20q-dg", 15_435, BOX_DG, 2.14),
    ("6a-cubit01-extended", 35_244, ELEMENT_EH, 6.51),
    ("6a-cubit02-double", 68_845, ELEMENT_EH, 8.19),
    ("6a-cubit02-extended", 68_845, ELEMENT_EH, 13.23),
]


@pytest.mark.parametrize(("name", "nodes", "models", "measured"), BOX_ROWS, ids=[row[0] for row in BOX_ROWS])
def test_box_estimate_covers_measured_memory(name, nodes, models, measured):
    estimate = batch.task_memory_gib(nodes, 3, models, box=True)
    assert measured <= estimate, (name, nodes, estimate)


def test_box_factors_follow_the_formula_and_leave_extrusion_unchanged():
    """상자 모드는 3D 항에 DG·element 계수를 곱하고, 늘이기 3D(box 거짓)는 모델과 상관없이 예전 어림이다."""
    nodes = 50_000
    term = batch.MEMORY_3D_REF_GIB * (nodes / batch.MEMORY_3D_REF_NODES) ** batch.MEMORY_3D_EXPONENT
    assert batch.task_memory_gib(nodes, 3, BOX_BASE, box=True) == pytest.approx(batch.MEMORY_BASE_GIB + term)
    assert batch.task_memory_gib(nodes, 3, BOX_DG, box=True) == pytest.approx(
        batch.MEMORY_BASE_GIB + batch.MEMORY_3D_DG_FACTOR * term)
    assert batch.task_memory_gib(nodes, 3, ELEMENT_EH, box=True) == pytest.approx(
        batch.MEMORY_BASE_GIB + batch.MEMORY_3D_ELEMENT_FACTOR * term)
    for models in (BOX_DG, ELEMENT_EH):
        assert batch.task_memory_gib(nodes, 3, models) == batch.task_memory_gib(nodes, 3, BOX_BASE)


def test_box_mode_nodes_are_region_node_sum():
    """3D 상자 모드: 배치가 세는 노드 = 영역 노드 합(반도체 + 절연체, 계면 노드는 영역마다).

    tiny-box-gaa에서 따로 센다: Si는 Si 상자 안 격자점(축별 곱), 산화막은 게이트 x 구간 × (산화막 바깥 y–z 사각형 안 격자점
    − Si y–z 사각형의 열린 안쪽 격자점)(산화막 상자 넷이 Si를 두른 고리라 고리 칸의 꼭짓점이 이 점들이다).
    """
    structure = load_structure(ROOT / "tests" / "data" / "stage6" / "tiny-box-gaa.yaml")
    nodes = {axis: axis_nodes([(line.at, line.spacing) for line in getattr(structure.mesh, axis)]) for axis in "xyz"}
    si = next(r for r in structure.regions if r.name == "si")
    ox = next(r for r in structure.regions if r.name == "ox")
    tol = 1e-12

    def within(axis, span, *, open_=False):
        return [n for n in nodes[axis] if (span[0] + tol < n < span[1] - tol if open_ else span[0] - tol <= n <= span[1] + tol)]

    si_nodes = len(within("x", si.x)) * len(within("y", si.y)) * len(within("z", si.z))
    gate_x = (min(b.x[0] for b in ox.boxes), max(b.x[1] for b in ox.boxes))
    outer = [(min(b.y[0] for b in ox.boxes), max(b.y[1] for b in ox.boxes)), (min(b.z[0] for b in ox.boxes), max(b.z[1] for b in ox.boxes))]
    ring = len(within("y", outer[0])) * len(within("z", outer[1])) - len(within("y", si.y, open_=True)) * len(within("z", si.z, open_=True))
    assert batch._semiconductor_nodes(structure, "base") == si_nodes + len(within("x", gate_x)) * ring
