"""1D 참조 솔버: numpy/scipy만 쓰는 독립 구현. devsim과 다른 opentcad 모듈을 import하지 않는다.

식은 DEVSIM 2.12.0 python_packages/simple_physics.py·simple_dd.py(Apache-2.0)와 같게 독립 구현했다.
코드는 가져오지 않았다. 유도와 식 번호는 src/opentcad/refsolver/derivation.md.
"""

from .device import ContactState, Device1D
from .mesh import refine_nodes
from .params import Parameters
from .solve import RefSolverError, Solution, solve_equilibrium, solve_sweep
from .terminal import TerminalCurrents, edge_currents, edge_spread, recombination, terminal_currents

__all__ = [
    "ContactState",
    "Device1D",
    "Parameters",
    "RefSolverError",
    "Solution",
    "TerminalCurrents",
    "edge_currents",
    "edge_spread",
    "recombination",
    "refine_nodes",
    "solve_equilibrium",
    "solve_sweep",
    "terminal_currents",
]
