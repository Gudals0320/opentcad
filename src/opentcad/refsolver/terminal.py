"""edge 전류, 재결합률, 재결합 적분 꼴 단자 전류.

식은 DEVSIM 2.12.0 python_packages/simple_physics.py·simple_dd.py(Apache-2.0)와 같게 독립 구현했다.
코드는 가져오지 않았다. 노트: src/opentcad/refsolver/derivation.md §11, 식 (36)–(38).

단자 전류는 전극에서 소자로 들어가는 쪽이 양(testing.md §0.2)이고 단위는 A/cm^2다.
edge 0이 anode(device.contacts[0], 첫 노드) 쪽이다(testing.md §0.6).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .device import Device1D
from .equations import electron_current, hole_current, srh_rate


@dataclass(frozen=True)
class TerminalCurrents:
    """전극별 (I_n, I_p, I), A/cm^2. anode = device.contacts[0], cathode = device.contacts[1]. 식 (37)."""

    anode: tuple[float, float, float]
    cathode: tuple[float, float, float]


def edge_currents(device: Device1D, psi: np.ndarray, n: np.ndarray, p: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """edge별 SG 전류 (J_n, J_p), A/cm^2, 노드 k → k+1 방향이 양. 식 (11), (12)."""
    h = device.edge_length
    prm = device.params
    return electron_current(psi, n, h, prm).value, hole_current(psi, p, h, prm).value


def recombination(device: Device1D, n: np.ndarray, p: np.ndarray) -> np.ndarray:
    """노드별 SRH 순재결합률 U, cm^-3 s^-1. 식 (6)."""
    return srh_rate(n, p, device.params)[0]


def terminal_currents(device: Device1D, psi: np.ndarray, n: np.ndarray, p: np.ndarray) -> TerminalCurrents:
    """재결합 적분 꼴 단자 전류. 식 (37).

    I_n,a = J_n,0, I_p,a = J_p,M-1 + q Σ_{i=1}^{N-2} U_i V_i,
    I_n,c = -(J_n,0 + q Σ U_i V_i), I_p,c = -J_p,M-1, I_a = I_n,a + I_p,a, I_c = -I_a.
    전자 전류는 anode 쪽 edge에서, 정공 전류는 cathode 쪽 edge에서 읽고, 그 사이를 내부 노드 재결합의 합으로 잇는다.
    두 edge 전류의 차를 빼는 꼴(J_n,0 + J_p,0)보다 역방향 작은 전류에서 자리 상쇄가 적다(§11, §12).
    """
    jn, jp = edge_currents(device, psi, n, p)
    q = device.params.q
    recombined = q * float(np.sum((recombination(device, n, p) * device.node_volume)[1:-1]))  # 식 (36)
    i_na = float(jn[0])
    i_pa = float(jp[-1]) + recombined
    i_nc = -(float(jn[0]) + recombined)
    i_pc = -float(jp[-1])
    i_a = i_na + i_pa
    return TerminalCurrents(anode=(i_na, i_pa, i_a), cathode=(i_nc, i_pc, -i_a))


def edge_spread(device: Device1D, psi: np.ndarray, n: np.ndarray, p: np.ndarray) -> float:
    """max_k |J_n,k + J_p,k - I_a|, A/cm^2(절대, 진단). 해가 맞으면 반올림 수준이다. 식 (38)."""
    jn, jp = edge_currents(device, psi, n, p)
    i_a = terminal_currents(device, psi, n, p).anode[2]
    return float(np.max(np.abs(jn + jp - i_a)))
