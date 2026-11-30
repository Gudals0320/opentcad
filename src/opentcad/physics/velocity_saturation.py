"""Philips 속도 포화: 전류에 평행한 전계 E_par에서 이동도를 mu_sat = 2*mu / (1 + sqrt(1 + 4*(max(0, mu*E_par)/v_sat)^2))로 낮춘다.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/Klaassen.py
Philips_VelocitySaturation(220-227), Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식·이름은 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
유도 노트: velocity_saturation.md
"""

from __future__ import annotations

from types import ModuleType

from opentcad.physics import current_direction
from opentcad.physics.model_create import create_element_model_2d, create_element_model_derivative_2d

ELECTRON = "mu_vsat_e"


def create_philips_vsat(
    ds: ModuleType, device: str, region: str, mu_sat: str, mu_bulk: str, eparallel: str, vsat: str
) -> None:
    """속도 포화 요소 모델 `mu_sat`(식 1)과 Potential·Electrons·Holes 도함수를 만든다.

    `mu_bulk`는 입력 이동도 모델 이름, `eparallel`은 평행 전계 요소 모델 이름, `vsat`는 포화 속도 파라미터 이름이다.
    """
    mu = "2*({mu_bulk}) / (1 + (1 + 4 * (max(0, ({mu_bulk}) * {eparallel})/{vsat})^2)^0.5)".format(
        mu_bulk=mu_bulk, eparallel=eparallel, vsat=vsat
    )
    create_element_model_2d(ds, device, region, mu_sat, mu)
    create_element_model_derivative_2d(ds, device, region, mu_sat, mu, "Potential", "Electrons", "Holes")


def create_philips_vsat_fulljac(
    ds: ModuleType, device: str, region: str, mu_sat: str, mu_bulk: str, low_curr: str, vsat: str
) -> None:
    """`create_philips_vsat`와 같은 식 1에 빠진 `Eparallel_<low_curr>`의 Electrons·Holes 도함수 6개(식 4)를 먼저 채운다.

    `low_curr`는 전류 방향 전계의 기준 edge 전류 모델 이름(예: "ElectronCurrent")이고, 평행 전계 모델은 `Eparallel_<low_curr>`다.
    채운 도함수가 `mu_sat`의 Electrons·Holes 도함수에 들어간다(식 5). 잔차 식과 해는 `create_philips_vsat`와 같다.
    """
    current_direction.create_eparallel_carrier_derivatives(ds, device, region, low_curr)  # 식 4
    create_philips_vsat(ds, device, region, mu_sat, mu_bulk, "Eparallel_{0}".format(low_curr), vsat)  # 식 5


def estimate_ion_change(length: float, v_gt: float, mu: float, v_sat: float) -> float:
    """S4-5 어림: 속도 포화를 켠 Ion의 상대 변화 I_vs/I_0 − 1(Taur–Ning, 노트 식 2). 순수 함수이고 devsim을 쓰지 않는다.

    ``length``(cm)는 채널 길이, ``v_gt``(V)는 V_g − V_th, ``mu``(cm²/(V·s))는 상수 이동도, ``v_sat``(cm/s)는 포화 속도다.
    E_c = 2 v_sat/μ이고 I_vs/I_0 = E_c L/(V_gt + E_c L)이므로 변화는 −V_gt/(V_gt + E_c L)(항상 음수)다.
    """
    e_c = 2.0 * v_sat / mu  # (식 2) 포화 전계
    return -v_gt / (v_gt + e_c * length)  # (식 2)
