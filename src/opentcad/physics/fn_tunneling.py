"""국소 Fowler–Nordheim 터널링과 준정적 전하 적분의 순수 함수.

출처: 문헌 M. Lenzlinger, E. H. Snow, J. Appl. Phys. 40, 278–283 (1969); E. H. Snow, Solid State Commun. 5, 813 (1967).
DEVSIM 코드는 옮기지 않았다. 유도 노트: fn_tunneling.md. 주석의 (식 F*)가 노트의 식 번호다. 단위는 cm·s·V, 전류 A, 전하 C.
이 모듈은 devsim도 runner도 import하지 않는다(러너가 노드 해를 넘겨 부른다).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from opentcad.physics.params import CONSTANTS

_FIRST_DECADE = -10  # 걸음 격자의 가장 작은 지수(식 F6)
_FIRST_READ_DECADE = -9  # 읽기 체크포인트의 가장 작은 지수(식 F6)


def fn_coefficients(barrier_ev: float, mass_rel: float) -> tuple[float, float]:
    """(식 F2) FN 계수 A [A/V²], B [V/cm]. 상수는 params.CONSTANTS(q, h = 2πħ, m_0)."""
    q = CONSTANTS["q"].value
    h = 2.0 * math.pi * CONSTANTS["hbar"].value
    m0 = CONSTANTS["m_0"].value
    a = q**2 / (8.0 * math.pi * h * barrier_ev) / mass_rel
    b = 8.0 * math.pi * math.sqrt(2.0 * mass_rel * m0) * (q * barrier_ev) ** 1.5 / (3.0 * q * h) / 100.0  # V/m → V/cm
    return a, b


def current_density(e, a: float, b: float) -> np.ndarray:
    """(식 F1) J = A·E²·exp(−B/E) [A/cm²], E ≤ 0이면 0. E는 음극 전계 크기(V/cm)."""
    e = np.asarray(e, dtype=float)
    pos = e > 0
    e_safe = np.where(pos, e, 1.0)  # E ≤ 0 자리에서 B/E를 계산하지 않는다
    return np.where(pos, a * e_safe**2 * np.exp(-b / e_safe), 0.0)


def shell_fields(psi_a, psi_c, r_a: float, r_c: float) -> tuple[np.ndarray, np.ndarray]:
    """(식 F3) 터널 산화막 껍질 양 면의 음극 쪽 전계 (E_a, E_c) [V/cm].

    E_a > 0이면 채널(r_a)이 음극(프로그램), E_c > 0이면 질화막 쪽 면(r_c)이 음극(소거)이다.
    """
    dpsi = np.asarray(psi_c, dtype=float) - np.asarray(psi_a, dtype=float)
    ln = math.log(r_c / r_a)
    return dpsi / (r_a * ln), -dpsi / (r_c * ln)


def slab_rates(e_a, e_c, dz, r_a: float, r_c: float, a: float, b: float) -> np.ndarray:
    """(식 F4) z 칸마다 dλ_j/dt [C/s]: 2π r_c Δz J(E_c) − 2π r_a Δz J(E_a)."""
    dz = np.asarray(dz, dtype=float)
    return 2.0 * math.pi * dz * (r_c * current_density(e_c, a, b) - r_a * current_density(e_a, a, b))


@dataclass(frozen=True)
class CylStack:
    """(식 F7) 원통 1D 스택: 채널 r_a, 터널 산화막 r_a..r_c, 트랩층 r_c..r_n, 바깥 층 r_n..r_g(gate).

    유전율은 비유전율이다(ε₀는 params.CONSTANTS).
    """

    r_a: float
    r_c: float
    r_n: float
    r_g: float
    eps_tunnel: float
    eps_trap: float
    eps_block: float

    @property
    def s_prime(self) -> float:
        """(식 F7) S' = Σ_k ln(r_{k+1}/r_k)·ε_tunnel/ε_k."""
        return (
            math.log(self.r_c / self.r_a)
            + math.log(self.r_n / self.r_c) * self.eps_tunnel / self.eps_trap
            + math.log(self.r_g / self.r_n) * self.eps_tunnel / self.eps_block
        )

    @property
    def k_lambda(self) -> float:
        """(식 F7) K_λ = −ΔV_th/λ > 0 [V·cm/C]: fixed_charge.md 식 5를 λ = ρ·π(r_n² − r_c²)로 나눈 것(ρ에 무관)."""
        eps0 = CONSTANTS["eps_0"].value
        ra, rb = self.r_c, self.r_n
        per_rho = ((rb**2 - ra**2) / 2.0 - ra**2 * math.log(rb / ra)) / (2.0 * self.eps_trap * eps0) + (
            rb**2 - ra**2
        ) * math.log(self.r_g / rb) / (2.0 * self.eps_block * eps0)
        return per_rho / (math.pi * (rb**2 - ra**2))

    def field_ra(self, v: float) -> float:
        """(식 F7) E(r_a) = v/(r_a·S'), v = V_G − V_0 + K_λ·λ."""
        return v / (self.r_a * self.s_prime)


def step_times(t_end: float) -> list[float]:
    """(식 F6) 걸음 시각 격자: m·10^k(m ∈ {1, 2, 5}, k ≥ −10) < t_end 리터럴과 t_end."""
    out: list[float] = []
    k = _FIRST_DECADE
    while True:
        for m in (1, 2, 5):
            t = float(f"{m}e{k}")
            if t >= t_end:
                return [*out, t_end]
            out.append(t)
        k += 1


def read_times(t_end: float) -> list[float]:
    """(식 F6) decade 읽기 시각: 1·10^k, 10^−9 ≤ t < t_end."""
    out: list[float] = []
    k = _FIRST_READ_DECADE
    while (t := float(f"1e{k}")) < t_end:
        out.append(t)
        k += 1
    return out


def next_dt(rate_total: float, dvth_max: float, k_lambda: float, l_gate: float, t: float, t_next: float) -> float:
    """(식 F6) Δt = min(t_next − t, ΔV_cap·L_g/(K_λ·|Σf₀|)), Σf₀ = 0이면 t_next − t."""
    dt = t_next - t
    if rate_total == 0:
        return dt
    return min(dt, dvth_max * l_gate / (k_lambda * abs(rate_total)))


def heun_update(lam, f0, f1, dt: float) -> np.ndarray:
    """(식 F6) λ_{n+1} = λ + ½(f₀ + f₁)Δt."""
    return np.asarray(lam, dtype=float) + 0.5 * (np.asarray(f0, dtype=float) + np.asarray(f1, dtype=float)) * dt
