"""Slotboom-Klaassen 밴드갭 축소: 도핑 의존 ΔE_g, 유효 진성 농도 n_ie, 띠 끝 나눔 δ_n·δ_p, S4-5 어림.

출처: 문헌: D.B.M. Klaassen, J.W. Slotboom, H.C. de Graaff, Solid-State Electron. 35(2), 125-129 (1992) 식 (6).
DEVSIM 원본에 이 모델이 없어 이 저장소가 새로 쓴 모듈이다. 전류·접촉·SRH에 넣는 틀은 effective_potential.py(노트 effective_potential.md)다.
유도 노트: bandgap_narrowing.md
"""

from __future__ import annotations

import math
from types import ModuleType
from typing import TYPE_CHECKING

from opentcad.physics.effective_potential import Shifts
from opentcad.physics.model_create import create_node_model
from opentcad.physics.params import CONSTANTS, MATERIAL_CLASS, parse_overrides, resolve_material

if TYPE_CHECKING:
    from opentcad.structure import Structure

NAME = "bandgap_narrowing.slotboom"

# 노드 모델 이름(영역마다 같다). 켠 모델이 전류·접촉·SRH에 넘기는 보정은 이 이름이다.
SHIFTS = Shifts(delta_n="BGN_dn", delta_p="BGN_dp", n_ie="BGN_nie")
DELTA_EG = "BGN_dEg"


def create_bandgap_narrowing(ds: ModuleType, device: str, region: str) -> Shifts:
    """노드 모델 `BGN_dEg`(식 1), `BGN_nie`(식 2), `BGN_dn`·`BGN_dp`(식 3)를 만들고 유효 전위 보정 이름을 돌려준다.

    N = Donors + Acceptors는 노드 해이고 풀 변수가 아니므로 변수 도함수가 없다.
    """
    ln_n = "log((Donors + Acceptors)/bgn_N0)"
    create_node_model(  # (식 1) DEVSIM 식에 sqrt가 없어 ^(0.5)를 쓴다
        ds, device, region, DELTA_EG, f"bgn_V0*({ln_n} + ({ln_n}^2 + bgn_C)^(0.5))"
    )
    create_node_model(ds, device, region, SHIFTS.n_ie, f"n_i*exp({DELTA_EG}/(2*V_t))")  # (식 2)
    create_node_model(ds, device, region, SHIFTS.delta_n, f"{DELTA_EG}/2")  # (식 3)
    create_node_model(ds, device, region, SHIFTS.delta_p, f"-{DELTA_EG}/2")  # (식 3)
    return SHIFTS


def delta_eg(doping: float, v0: float, n0: float, c: float) -> float:
    """밴드갭 축소량 ΔE_g(N), V (식 1)."""
    x = math.log(doping / n0)
    return v0 * (x + math.sqrt(x * x + c))


def estimate_forward_increase(structure: Structure, bias: float) -> float:
    """S4-5 어림: 접합 전압 ``bias``(V)에서 켬/끔 순방향 전류비 - 1(짧은 다이오드 주입비, 식 4).

    반도체 영역이 하나이고 acceptor 구간·donor 구간이 하나씩 균일한 1D 다이오드만 받는다(S1-7 해석식의 전제와 같다).
    공핍 폭은 0.5 V 근사(밴드갭 축소를 넣지 않은 V_bi)이고 이동도는 상수다.
    """
    semiconductors = [r for r in structure.regions if MATERIAL_CLASS.get(r.material) == "semiconductor"]
    if structure.dimension != 1 or len(semiconductors) != 1:
        raise ValueError("어림은 반도체 영역이 하나인 1D 다이오드만 받는다")
    region = semiconductors[0]
    donors = [d for d in structure.doping if d.region == region.name and d.species == "donor"]
    acceptors = [d for d in structure.doping if d.region == region.name and d.species == "acceptor"]
    if len(donors) != 1 or len(acceptors) != 1:
        raise ValueError("어림은 donor 구간과 acceptor 구간이 하나씩이어야 한다")
    donor, acceptor = donors[0], acceptors[0]

    overrides = parse_overrides(structure.physics.params or {})[0].get(region.material)
    p = {n: r.value for n, r in resolve_material(region.material, overrides, models=(NAME,)).items()}
    q, k, eps_0 = CONSTANTS["q"].value, CONSTANTS["k"].value, CONSTANTS["eps_0"].value
    v_t = k * structure.temperature / q
    n_a, n_d = acceptor.conc, donor.conc
    v_bi = v_t * math.log(n_a * n_d / p["n_i"] ** 2)
    width = math.sqrt(2.0 * p["eps_r"] * eps_0 * (v_bi - bias) * (1.0 / n_a + 1.0 / n_d) / q)
    w_p = (acceptor.x[1] - acceptor.x[0]) - width * n_d / (n_a + n_d)
    w_n = (donor.x[1] - donor.x[0]) - width * n_a / (n_a + n_d)
    f_ratio = (p["mu_p"] / p["mu_n"]) * (n_a / n_d) * (w_p / w_n)  # f_p/f_n
    gain_n = math.expm1(delta_eg(n_a, p["bgn_V0"], p["bgn_N0"], p["bgn_C"]) / v_t)
    gain_p = math.expm1(delta_eg(n_d, p["bgn_V0"], p["bgn_N0"], p["bgn_C"]) / v_t)
    return (gain_n + f_ratio * gain_p) / (1.0 + f_ratio)  # (식 4)
