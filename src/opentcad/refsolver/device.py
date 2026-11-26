"""1D 소자: 노드 좌표, 노드별 NetDoping, 파라미터, 양끝 옴 접촉.

식은 DEVSIM 2.12.0 python_packages/simple_physics.py·simple_dd.py(Apache-2.0)와 같게 독립 구현했다.
코드는 가져오지 않았다. 접촉 조건은 simple_physics.py 31-32, 211-213, 337-344줄의 식과 같다.
노트: src/opentcad/refsolver/derivation.md §3(box 기하, 식 (7)), §7(접촉, 식 (19)–(22)), §10(초기값, 식 (34)).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .params import Parameters


@dataclass(frozen=True)
class ContactState:
    """옴 접촉 노드에 고정하는 값(Dirichlet). 식 (19)–(21)."""

    psi: float  # V
    n: float  # cm^-3
    p: float  # cm^-3


@dataclass(frozen=True, eq=False)
class Device1D:
    """1D 소자. 첫 노드와 마지막 노드가 옴 접촉이다.

    x: 노드 좌표(cm), 엄격히 증가, 비균일 허용.
    net_doping: 노드별 NetDoping = N_D - N_A (cm^-3).
    contacts: (첫 노드 전극 이름, 마지막 노드 전극 이름). 단자 전류의 anode·cathode는 이 순서다(식 (37)).
    """

    x: np.ndarray
    net_doping: np.ndarray
    params: Parameters = field(default_factory=Parameters)
    contacts: tuple[str, str] = ("anode", "cathode")

    def __post_init__(self) -> None:
        x = np.array(self.x, dtype=float)
        doping = np.array(self.net_doping, dtype=float)
        if x.ndim != 1 or x.size < 3:
            raise ValueError("x는 노드가 3개 이상인 1차원 배열이어야 한다")
        if doping.shape != x.shape:
            raise ValueError("net_doping은 x와 같은 길이여야 한다")
        if not (np.all(np.isfinite(x)) and np.all(np.isfinite(doping))):
            raise ValueError("x와 net_doping은 유한한 값이어야 한다")
        if np.any(np.diff(x) <= 0):
            raise ValueError("x는 엄격히 증가해야 한다")
        if len(self.contacts) != 2 or self.contacts[0] == self.contacts[1]:
            raise ValueError("contacts는 서로 다른 이름 두 개여야 한다")
        x.flags.writeable = False
        doping.flags.writeable = False
        object.__setattr__(self, "x", x)
        object.__setattr__(self, "net_doping", doping)
        object.__setattr__(self, "contacts", tuple(self.contacts))

    @property
    def n_nodes(self) -> int:
        return self.x.size

    @property
    def edge_length(self) -> np.ndarray:
        """edge k(노드 k → k+1)의 길이 h_k, cm."""
        return np.diff(self.x)

    @property
    def node_volume(self) -> np.ndarray:
        """노드 i의 box 부피 V_i(1D에서는 길이, cm). 인접 edge 길이의 반씩. 식 (7)."""
        h = self.edge_length
        volume = np.zeros(self.n_nodes)
        volume[:-1] += 0.5 * h
        volume[1:] += 0.5 * h
        return volume

    @property
    def contact_nodes(self) -> tuple[int, int]:
        return (0, self.n_nodes - 1)

    def contact_state(self, node: int, voltage: float) -> ContactState:
        """옴 접촉 노드의 ψ, n, p. simple_physics의 ifelse 조건식 그대로. 식 (19)–(21)."""
        prm = self.params
        N = float(self.net_doping[node])
        root = np.sqrt(N**2 + 4.0 * prm.n_i**2)
        celec = 1e-10 + 0.5 * abs(N + root)  # 식 (19)
        chole = 1e-10 + 0.5 * abs(-N + root)
        n = celec if N > 0 else prm.n_i**2 / chole  # 식 (20)
        p = chole if N < 0 else prm.n_i**2 / celec
        if N > 0:  # 식 (21)
            psi = voltage + prm.V_t * np.log(celec / prm.n_i)
        else:
            psi = voltage - prm.V_t * np.log(chole / prm.n_i)
        return ContactState(psi=float(psi), n=float(n), p=float(p))

    def contact_states(self, bias: dict[str, float]) -> dict[int, ContactState]:
        """전극 전압 사전(이름 → V)에서 접촉 노드별 고정값. 빠진 전극은 0 V."""
        unknown = set(bias) - set(self.contacts)
        if unknown:
            raise ValueError(f"모르는 전극 이름: {sorted(unknown)} (있는 전극: {list(self.contacts)})")
        return {
            node: self.contact_state(node, float(bias.get(name, 0.0)))
            for node, name in zip(self.contact_nodes, self.contacts)
        }

    def charge_neutral_equilibrium(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """전하 중성 + 열평형 초기값(ψ, n, p). 식 (34).

        n - p = N, n p = n_i^2를 풀면 ψ = V_t asinh(N / (2 n_i)), n = n_i e^{ψ/V_t}, p = n_i e^{-ψ/V_t}.
        """
        prm = self.params
        psi = prm.V_t * np.arcsinh(self.net_doping / (2.0 * prm.n_i))
        n = prm.n_i * np.exp(psi / prm.V_t)
        p = prm.n_i * np.exp(-psi / prm.V_t)
        return psi, n, p
