"""동작 시퀀스(구조 파일 solve의 ``sequence``) 러너 보조: 터널 산화막·트랩층 영역과 z 칸 기하.

칸은 채널/터널 산화막 계면(r_a) 노드 z의 중점 상자이고(physics/fn_tunneling.md 식 F4), 트랩층 노드는 z로 칸에 든다.
칸 전하 λ_j와 노드 고정 전하 농도는 식 F5로 오간다(칸 부피 = 트랩층 노드 Pappus 부피 합). devsim을 import하지 않는다:
러너가 DEVSIM 노드 좌표·부피·FixedCharge를 넘겨 부른다. 단위는 cm·C·cm^-3이다.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from opentcad.physics.fn_tunneling import CylStack
from opentcad.physics.params import CONSTANTS
from opentcad.structure import Structure

# 계면 노드를 고르는 반지름 허용치(터널 산화막 두께 대비). 메쉬 노드는 구조 끝점에 맞춰져 있어 이보다 훨씬 가깝다.
_FACE_REL_TOL = 1e-3
# S-3 체크포인트 읽기: 시작 전압은 어림 V_th보다 이만큼 아래(V), 재시작이 실패하면 이만큼 올려(V) 모두 이 횟수까지 시도한다.
# 어림(fn_tunneling.md 식 F7의 ΔV_th = −K_λ·λ)은 큰 전하에서 참 V_th를 0.3 V까지 빗나가고, 어림보다 많이 아래(떠 있는 몸체 쪽)면
# 재시작이 수렴하지 않는다(fixed_charge.md 식 7).
READ_MARGIN = 0.1
READ_RETRY_STEP = 0.25
READ_TRIES = 3


def layer_regions(structure: Structure, stack: CylStack) -> tuple[str, str]:
    """(터널 산화막, 트랩층) 영역 이름. ``stack``은 같은 구조에서 층 규칙(structure/validate.py ``_sequence_layer_issues``)으로
    만든 것이라 두 영역은 반지름 구간 (r_a, r_c)·(r_c, r_n)이 그대로 같은 영역이다(트랩층은 charges 상자가 있다)."""
    charged = {c.region for c in structure.charges or ()}
    tox = next(r.name for r in structure.regions if tuple(r.x) == (stack.r_a, stack.r_c))
    trap = next(r.name for r in structure.regions if tuple(r.x) == (stack.r_c, stack.r_n) and r.name in charged)
    return tox, trap


def read_start(vth0: float, lam: np.ndarray, z: np.ndarray, gate_y: tuple[float, float], k_lambda: float) -> float:
    """S-3 체크포인트 읽기의 첫 시작 전압(V): round(V_th0 − K_λ·Σ_{z_j ∈ gate}λ_j/L_g − ``READ_MARGIN``, 2).

    Σ는 칸 z가 gate z 구간(양끝 포함)에 든 칸의 전하(C), L_g는 gate 길이, K_λ는 fn_tunneling.md 식 F7(V·cm/C)이다.
    """
    inside = (np.asarray(z) >= gate_y[0]) & (np.asarray(z) <= gate_y[1])
    shift = -k_lambda * float(np.asarray(lam)[inside].sum()) / (gate_y[1] - gate_y[0])
    return round(vth0 + shift - READ_MARGIN, 2)


def face_nodes(x: np.ndarray, y: np.ndarray, radius: float, tol: float) -> np.ndarray:
    """반지름 ``radius`` 면 위 노드 번호(|x − radius| ≤ tol)를 z(y) 오름차순으로."""
    nodes = np.flatnonzero(np.abs(np.asarray(x) - radius) <= tol)
    return nodes[np.argsort(np.asarray(y)[nodes], kind="stable")]


def slab_bounds(z: np.ndarray) -> np.ndarray:
    """fn_tunneling.md 식 F4의 칸 경계: 계면 노드 z의 중점, 양끝은 첫·마지막 노드 z. 칸 j의 폭은 경계 차이다."""
    z = np.asarray(z, dtype=float)
    return np.concatenate([z[:1], 0.5 * (z[1:] + z[:-1]), z[-1:]])


def slab_of(z: np.ndarray, y: np.ndarray) -> np.ndarray:
    """fn_tunneling.md 식 F5: z가 ``y``인 노드의 칸 번호: 안쪽 중점 경계로 나눈 구간 번호."""
    inner = slab_bounds(z)[1:-1]
    return np.searchsorted(inner, np.asarray(y, dtype=float))


@dataclass(frozen=True)
class Cells:
    """z 칸 기하. ``z``·``dz``는 칸(계면 노드) z와 폭, ``inner``·``outer``는 터널 산화막 영역의 r_a·r_c 면 노드 번호(z 차례),
    ``slab``·``node_volume``은 트랩층 노드마다 칸 번호와 Pappus 부피, ``volume``은 칸마다 그 합(fn_tunneling.md 식 F5),
    ``center``는 gate z 구간 가운데에 가장 가까운 칸이다."""

    z: np.ndarray
    dz: np.ndarray
    inner: np.ndarray
    outer: np.ndarray
    slab: np.ndarray
    node_volume: np.ndarray
    volume: np.ndarray
    center: int

    def charge(self, conc: np.ndarray) -> np.ndarray:
        """fn_tunneling.md 식 F5: 트랩층 노드 농도(cm^-3) → 칸마다 총전하 λ_j = Σ_{i∈j} q·N_i·V_i (C)."""
        q = CONSTANTS["q"].value
        weights = q * np.asarray(conc, dtype=float) * self.node_volume
        return np.bincount(self.slab, weights=weights, minlength=len(self.z))

    def node_conc(self, lam: np.ndarray) -> np.ndarray:
        """fn_tunneling.md 식 F5: 칸 전하 λ_j → 트랩층 노드 농도 N_i = λ_j(i) / (q·V_j(i)) (칸 안에서 반경으로 균일)."""
        q = CONSTANTS["q"].value
        return (np.asarray(lam, dtype=float) / (q * self.volume))[self.slab]


def cells(
    tox_x: np.ndarray,
    tox_y: np.ndarray,
    trap_y: np.ndarray,
    trap_volume: np.ndarray,
    stack: CylStack,
    gate_y: tuple[float, float],
) -> Cells:
    """터널 산화막 노드 좌표(r = x, z = y)와 트랩층 노드 z·Pappus 부피로 칸 기하를 만든다.

    r_a·r_c 두 면은 같은 z 노드 줄을 가진다(2D 텐서 메쉬). 칸 z는 r_a 면 노드 z다.
    """
    tol = _FACE_REL_TOL * (stack.r_c - stack.r_a)
    inner = face_nodes(tox_x, tox_y, stack.r_a, tol)
    outer = face_nodes(tox_x, tox_y, stack.r_c, tol)
    z = np.asarray(tox_y, dtype=float)[inner]
    slab = slab_of(z, trap_y)
    node_volume = np.asarray(trap_volume, dtype=float)
    volume = np.bincount(slab, weights=node_volume, minlength=len(z))
    center = int(np.argmin(np.abs(z - 0.5 * (gate_y[0] + gate_y[1]))))
    return Cells(z, np.diff(slab_bounds(z)), inner, outer, slab, node_volume, volume, center)
