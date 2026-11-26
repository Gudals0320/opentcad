"""물리 상수와 재료 파라미터.

식은 DEVSIM 2.12.0 python_packages/simple_physics.py·simple_dd.py(Apache-2.0)와 같게 독립 구현했다.
코드는 가져오지 않았다. 기본값은 simple_physics.py의 상수(34-44줄)와 `SetSiliconParameters`(122-141줄) 값이다.
같은 값을 써야 DEVSIM 결과와 비교가 된다. 단위는 DEVSIM 관례(cm, s, V, K)를 따른다.
노트: src/opentcad/refsolver/derivation.md §1, 식 (1)–(2).
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Parameters:
    """실리콘 한 영역의 상수 이동도·SRH 드리프트-확산 파라미터.

    n1, p1을 주지 않으면 n_i와 같게 둔다(DEVSIM `SetSiliconParameters`와 같다).
    """

    T: float = 300.0  # 온도, K
    q: float = 1.6e-19  # 기본 전하, C
    k: float = 1.3806503e-23  # Boltzmann 상수, J/K
    eps_0: float = 8.85e-14  # 진공 유전율, F/cm
    eps_r: float = 11.1  # 실리콘 비유전율
    n_i: float = 1.0e10  # 진성 운반자 농도, cm^-3
    mu_n: float = 400.0  # 전자 이동도, cm^2/(V s)
    mu_p: float = 200.0  # 정공 이동도, cm^2/(V s)
    taun: float = 1.0e-5  # 전자 SRH 수명, s
    taup: float = 1.0e-5  # 정공 SRH 수명, s
    n1: float | None = None  # SRH 트랩 준위 전자 농도, cm^-3 (기본 n_i)
    p1: float | None = None  # SRH 트랩 준위 정공 농도, cm^-3 (기본 n_i)

    def __post_init__(self) -> None:
        if self.n1 is None:
            object.__setattr__(self, "n1", self.n_i)
        if self.p1 is None:
            object.__setattr__(self, "p1", self.n_i)
        for name in ("T", "q", "k", "eps_0", "eps_r", "n_i", "mu_n", "mu_p", "taun", "taup", "n1", "p1"):
            value = getattr(self, name)
            if not value > 0:
                raise ValueError(f"파라미터 {name}는 양수여야 한다: {value}")

    @property
    def V_t(self) -> float:
        """열전압 kT/q, V. 식 (1). 상수로 박지 않는다(§12)."""
        return self.k * self.T / self.q

    @property
    def eps(self) -> float:
        """유전율 eps_r * eps_0, F/cm. 식 (2)."""
        return self.eps_r * self.eps_0
