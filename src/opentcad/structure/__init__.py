"""구조 레이어: YAML 스키마·검증, 1D·2D 내장 메셔, 3D Gmsh."""

from opentcad.structure.doping import net_doping
from opentcad.structure.geometry import axis_nodes, interfaces, mosfet_geometry
from opentcad.structure.schema import Structure
from opentcad.structure.validate import Issue, StructureError, load_structure, validate_structure

__all__ = [
    "Issue",
    "Structure",
    "StructureError",
    "axis_nodes",
    "interfaces",
    "load_structure",
    "mosfet_geometry",
    "net_doping",
    "validate_structure",
]
