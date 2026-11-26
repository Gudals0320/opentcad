"""Philips 속도 포화: 전류에 평행한 전계 E_par에서 이동도를 mu_sat = 2*mu / (1 + sqrt(1 + 4*(max(0, mu*E_par)/v_sat)^2))로 낮춘다.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/Klaassen.py
Philips_VelocitySaturation(220-227), Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식·이름은 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
유도 노트: velocity_saturation.md
"""

from __future__ import annotations

from types import ModuleType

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
