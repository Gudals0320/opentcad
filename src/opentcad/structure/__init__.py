"""구조 레이어: YAML 스키마·검증, 1D·2D 내장 메셔, 3D Gmsh.

Gmsh msh 쓰기(``write_msh``)는 gmsh import가 무거워 여기서 내보내지 않는다:
``from opentcad.structure.gmsh_mesh import write_msh``로 부른다.
"""

from opentcad.structure.batch import (
    BatchChild,
    BatchSpec,
    CompareEntry,
    InterferenceEntry,
    PatternEntry,
    ReadCheckEntry,
    ReferenceDir,
    is_batch_file,
    load_batch,
    split_by_solve,
)
from opentcad.structure.doping import net_doping
from opentcad.structure.geometry import axis_nodes, insulator_interfaces, interfaces, mosfet_geometry
from opentcad.structure.schema import Structure
from opentcad.structure.validate import Issue, StructureError, load_structure, validate_structure

__all__ = [
    "BatchChild",
    "BatchSpec",
    "CompareEntry",
    "InterferenceEntry",
    "Issue",
    "PatternEntry",
    "ReadCheckEntry",
    "ReferenceDir",
    "Structure",
    "StructureError",
    "axis_nodes",
    "insulator_interfaces",
    "interfaces",
    "is_batch_file",
    "load_batch",
    "load_structure",
    "mosfet_geometry",
    "net_doping",
    "split_by_solve",
    "validate_structure",
]
