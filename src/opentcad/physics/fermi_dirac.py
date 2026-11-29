"""Fermi-Dirac 통계: Joyce-Dixon 역함수 η(u), ln γ와 손 도함수, 유효 전위 보정 δ, S4-5 어림.

출처: 문헌: W.B. Joyce, R.W. Dixon, Appl. Phys. Lett. 31(5), 354-356 (1977) (역함수 계수 A_1…A_4), 큰 u의 Sommerfeld 전개.
DEVSIM 내장 InvFermi·Fermi는 Joyce-Dixon 계수 두 곳이 틀려(fermi_dirac.md 0절) 쓰지 않았고 소스도 옮기지 않았다.
이 저장소가 새로 쓴 모듈이다. 전류·접촉·SRH에 넣는 틀은 effective_potential.py(노트 effective_potential.md)다.
유도 노트: fermi_dirac.md
"""

from __future__ import annotations

import math
from types import ModuleType
from typing import TYPE_CHECKING

import numpy as np

from opentcad.physics.effective_potential import Shifts
from opentcad.physics.model_create import create_node_model
from opentcad.physics.params import CONSTANTS, MATERIAL_CLASS, parse_overrides, resolve_material

if TYPE_CHECKING:
    from opentcad.structure import Structure

NAME = "statistics.fermi_dirac"

# Joyce-Dixon 계수(식 3)와 Sommerfeld 전개의 접속점·상수.
A = (0.35355339, -4.95009e-3, 1.48386e-4, -4.42563e-6)
U_B = 8.46296036621705
_K = (3.0 * math.sqrt(math.pi) / 4.0) ** (4.0 / 3.0)  # (3√π/4)^(4/3)
_PI2_6 = math.pi**2 / 6.0
_JD_AT_UB = math.log(U_B) + U_B * (A[0] + U_B * (A[1] + U_B * (A[2] + U_B * A[3])))
C_OFF = _JD_AT_UB - math.sqrt(_K * U_B ** (4.0 / 3.0) - _PI2_6)  # u_b에서 두 식이 같도록(식 3)

# 노드 모델 이름(영역마다 같다).
LG_N, LG_P = "FD_lgn", "FD_lgp"  # ln γ_n, ln γ_p (식 4)
G_N, G_P = "FD_gn", "FD_gp"  # γ_n, γ_p (식 4)
D_N, D_P = "FD_dn", "FD_dp"  # δ_n, δ_p (식 5)


def eta(u: np.ndarray | float) -> np.ndarray:
    """η(u): u = F_{1/2}(η)의 Joyce-Dixon 근사(식 3), u > 0. 어떤 u에서도 유한하다."""
    u = np.asarray(u, dtype=float)
    joyce = np.log(u) + u * (A[0] + u * (A[1] + u * (A[2] + u * A[3])))
    sommerfeld = np.sqrt(_K * np.maximum(u, U_B) ** (4.0 / 3.0) - _PI2_6) + C_OFF
    return np.where(u < U_B, joyce, sommerfeld)


def _literal(x: float) -> str:
    return repr(float(x))


def _guarded(u: str) -> str:
    """Sommerfeld 가지의 인자 max(u, u_b). `ifelse`는 두 가지를 모두 평가하므로 u < u_b에서 sqrt 인자가 음수가 되지 않게 한다."""
    return f"ifelse({u} < {_literal(U_B)}, {_literal(U_B)}, {u})"


def _sommerfeld_s(u: str) -> str:
    return f"({_literal(_K)}*({_guarded(u)})^({_literal(4.0 / 3.0)}) - {_literal(_PI2_6)})"


def _joyce_poly(u: str) -> str:
    a1, a2, a3, a4 = (_literal(a) for a in A)
    return f"{u}*({a1} + {u}*({a2} + {u}*({a3} + {u}*{a4})))"


def eta_expression(u: str) -> str:
    """식 3의 η(u)를 DEVSIM 식 문자열로 돌려준다. ``u``는 식 문자열이다(예: "(Electrons/N_c)")."""
    return (
        f"ifelse({u} < {_literal(U_B)}, log({u}) + {_joyce_poly(u)}, "
        f"{_sommerfeld_s(u)}^(0.5) + {_literal(C_OFF)})"
    )


def ln_gamma_expression(u: str) -> str:
    """ln γ(u) = ln u − η(u)의 DEVSIM 식(식 4). u < u_b에서 ln u가 지워져 u → 0에서도 유한하다."""
    return (
        f"ifelse({u} < {_literal(U_B)}, -({_joyce_poly(u)}), "
        f"log({u}) - {_sommerfeld_s(u)}^(0.5) - {_literal(C_OFF)})"
    )


def d_ln_gamma_expression(u: str) -> str:
    """d(ln γ)/du의 손 도함수 식(식 4)."""
    a1, a2, a3, a4 = (_literal(a) for a in A)
    joyce = f"-({a1} + {u}*(2*{a2} + {u}*(3*{a3} + {u}*(4*{a4}))))"
    sommerfeld = (
        f"1/{u} - {_literal(2.0 / 3.0)}*{_literal(_K)}*({_guarded(u)})^({_literal(1.0 / 3.0)})/{_sommerfeld_s(u)}^(0.5)"
    )
    return f"ifelse({u} < {_literal(U_B)}, {joyce}, {sommerfeld})"


def _ln_gamma_n(concentration: str) -> str:
    return ln_gamma_expression(f"(({concentration})/N_c)")


def _ln_gamma_p(concentration: str) -> str:
    return ln_gamma_expression(f"(({concentration})/N_v)")


def shifts(base: Shifts | None = None) -> Shifts:
    """유효 전위 보정 이름(식 5). ``base``는 함께 켠 밴드갭 축소의 보정이다(δ^0, n_ie)."""
    return Shifts(
        delta_n=D_N,
        delta_p=D_P,
        n_ie=base.n_ie if base else "n_i",
        depends_n=("Electrons",),
        depends_p=("Holes",),
        gamma_n=G_N,
        gamma_p=G_P,
        fixed_n=base.delta_n if base else "0",
        fixed_p=base.delta_p if base else "0",
        ln_gamma_n=_ln_gamma_n,
        ln_gamma_p=_ln_gamma_p,
    )


def create_fermi_dirac(ds: ModuleType, device: str, region: str, base: Shifts | None = None) -> Shifts:
    """노드 모델 `FD_lgn`·`FD_lgp`(식 4), `FD_gn`·`FD_gp`, `FD_dn`·`FD_dp`(식 5)와 손 도함수를 만들고 보정 이름을 돌려준다.

    ``base``는 함께 켠 밴드갭 축소의 보정이다. 도함수는 Electrons(정공은 Holes)만이다.
    """
    for lg, g, d, variable, scale, fixed, sign in (
        (LG_N, G_N, D_N, "Electrons", "N_c", base.delta_n if base else None, ""),
        (LG_P, G_P, D_P, "Holes", "N_v", base.delta_p if base else None, "-"),
    ):
        u = f"({variable}/{scale})"
        term = f"{sign}V_t*{lg}"
        create_node_model(ds, device, region, lg, ln_gamma_expression(u))  # (식 4)
        create_node_model(ds, device, region, f"{lg}:{variable}", f"({d_ln_gamma_expression(u)})/{scale}")  # (식 4)
        create_node_model(ds, device, region, g, f"exp({lg})")  # (식 4)
        create_node_model(ds, device, region, f"{g}:{variable}", f"{g}*{lg}:{variable}")  # (식 4)
        create_node_model(ds, device, region, d, f"{fixed} + ({term})" if fixed else term)  # (식 5)
        create_node_model(ds, device, region, f"{d}:{variable}", f"{sign}V_t*{lg}:{variable}")  # (식 5)
    return shifts(base)


def _diode(structure: Structure):
    """어림 함수가 받는 1D 다이오드의 (acceptor 구간, donor 구간, 파라미터 값, V_t). p쪽이 왼쪽이고 구간이 하나씩이어야 한다."""
    semiconductors = [r for r in structure.regions if MATERIAL_CLASS.get(r.material) == "semiconductor"]
    if structure.dimension != 1 or len(semiconductors) != 1:
        raise ValueError("어림은 반도체 영역이 하나인 1D 다이오드만 받는다")
    region = semiconductors[0]
    donors = [d for d in structure.doping if d.region == region.name and d.species == "donor"]
    acceptors = [d for d in structure.doping if d.region == region.name and d.species == "acceptor"]
    if len(donors) != 1 or len(acceptors) != 1 or acceptors[0].x[1] > donors[0].x[0]:
        raise ValueError("어림은 왼쪽 acceptor 구간과 오른쪽 donor 구간이 하나씩이어야 한다")
    overrides = parse_overrides(structure.physics.params or {})[0].get(region.material)
    p = {n: r.value for n, r in resolve_material(region.material, overrides, models=(NAME,)).items()}
    q, k = CONSTANTS["q"].value, CONSTANTS["k"].value
    return acceptors[0], donors[0], p, k * structure.temperature / q


def fermi_half(eta_value: float) -> float:
    """식 2의 F_{1/2}(η)를 scipy 수치 적분으로 계산한다(2/√π 정규화)."""
    from scipy.integrate import quad
    from scipy.special import expit

    top = max(eta_value, 0.0) + 60.0
    points = [eta_value] if eta_value > 0.0 else None
    value = quad(lambda t: math.sqrt(t) * expit(eta_value - t), 0.0, top, points=points, limit=400, epsabs=1e-13, epsrel=1e-13)[0]
    return 2.0 / math.sqrt(math.pi) * value


def inverse_fermi_half(u: float) -> float:
    """식 2의 η(u)를 수치 적분 F_{1/2}의 브렌트 역함수로 구한다(식 3의 근사가 아닌 정확한 값)."""
    from scipy.optimize import brentq

    return brentq(lambda e: fermi_half(e) - u, -60.0, 80.0, xtol=1e-14, rtol=1e-14)


def estimate_vbi_shift(structure: Structure) -> float:
    """S4-5 어림: 열평형 접합 전위 V_bi의 FD 이동량 ΔV_bi, V (식 6). 두 접촉 항의 합이고 JD 식을 쓰지 않는다.

    ΔV_bi = V_t [η(N_D/N_c) − ln(N_D/N_c)] + V_t [η(N_A/N_v) − ln(N_A/N_v)]. n쪽 donor와 p쪽 acceptor 농도로 계산한다.
    """
    acceptor, donor, p, v_t = _diode(structure)
    u_n, u_p = donor.conc / p["N_c"], acceptor.conc / p["N_v"]
    return v_t * (inverse_fermi_half(u_n) - math.log(u_n) + inverse_fermi_half(u_p) - math.log(u_p))  # (식 6)


def neutral_p_nodes(structure: Structure, x: np.ndarray) -> np.ndarray:
    """S4-5 "바뀌지 않을 곳": p쪽 중성 영역 노드 마스크 x ≤ x_j − W_p − 3 L_D(식 7). ``x``는 노드 좌표(cm)다."""
    acceptor, donor, p, v_t = _diode(structure)
    q, eps_0 = CONSTANTS["q"].value, CONSTANTS["eps_0"].value
    eps = p["eps_r"] * eps_0
    n_a, n_d = acceptor.conc, donor.conc
    v_bi = v_t * math.log(n_a * n_d / p["n_i"] ** 2)
    width = math.sqrt(2.0 * eps * v_bi / (q * n_a))  # W_p
    debye = math.sqrt(eps * v_t / (q * n_a))  # L_D
    return np.asarray(x) <= acceptor.x[1] - width - 3.0 * debye  # (식 7)
