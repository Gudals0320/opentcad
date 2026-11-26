"""Philips(Lucent) 표면 이동도: 음향 포논 산란 mu_ac, 표면 거칠기 산란 mu_sr, Matthiessen 합 mu_e_0·mu_h_0.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/Klaassen.py
Philips_Surface_Mobility(232-318), Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식·이름·순서는 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
원본의 주석 처리된 대안 식(edgeElectrons 기반 gamma, mu_sr = 1e8, mu_*_ph)은 옮기지 않았다.
유도 노트: philips_surface.md
"""

from __future__ import annotations

from types import ModuleType

from opentcad.physics.model_create import (
    create_edge_model,
    create_element_model_2d,
    create_element_model_derivative_2d,
    create_geometric_mean,
    create_geometric_mean_derivative,
    create_node_model,
    create_node_model_derivative,
)

ELECTRON = "mu_e_0"
HOLE = "mu_h_0"


def create_philips_surface(ds: ModuleType, device: str, region: str, enormal_e: str, enormal_h: str) -> None:
    """표면 이동도 요소 모델 `mu_e_0`·`mu_h_0`(식 6)와 그 도함수를 만든다.

    `enormal_e`·`enormal_h`는 표면에 수직인 전계 요소 모델 이름이다(current_direction이 만든 `Enormal_<전류>`).
    Klaassen bulk 이동도 `mu_bulk_e`·`mu_bulk_h`와 노드 모델 `N_D`·`N_A`가 영역에 먼저 있어야 한다.
    """
    # 온도 항(식 1). 온도는 변수에 기대지 않는 edge 양으로 둔다.
    T_prime_e = "(T/300)^kappa_e"
    T_prime_h = "(T/300)^kappa_h"
    create_edge_model(ds, device, region, "T_prime_e", T_prime_e)
    create_edge_model(ds, device, region, "T_prime_h", T_prime_h)
    # 도핑 합 NI(식 2): 변수 없이 파라미터뿐
    create_node_model(ds, device, region, "NI_node", "(N_D + N_A)")
    create_geometric_mean(ds, device, region, "NI_node", "NI")

    # 음향 포논 산란 mu_ac(식 3). E_perp가 작을 때 이동도가 터무니없이 커지지 않게 1e2 V/cm 하한을 둔다.
    mu_ac_e = "B_e /max({0},1e2) + (C_e * NI^tau_e * max({0},1e2)^(-1/3)) / T_prime_e".format(enormal_e)
    mu_ac_h = "B_h /max({0},1e2) + (C_h * NI^tau_h * max({0},1e2)^(-1/3)) / T_prime_h".format(enormal_h)
    create_element_model_2d(ds, device, region, "mu_ac_e", mu_ac_e)
    create_element_model_derivative_2d(ds, device, region, "mu_ac_e", mu_ac_e, "Potential")
    create_element_model_2d(ds, device, region, "mu_ac_h", mu_ac_h)
    create_element_model_derivative_2d(ds, device, region, "mu_ac_h", mu_ac_h, "Potential")

    # 지수 gamma(식 4): 노드에서 만든 뒤 edge 기하 평균으로 옮긴다.
    gamma_e = "A_e + alpha_e * (Electrons + Holes) * NI_node^(-eta_e)"
    gamma_h = "A_h + alpha_h * (Electrons + Holes) * NI_node^(-eta_h)"
    create_node_model(ds, device, region, "gamma_e_Node", gamma_e)
    create_node_model_derivative(ds, device, region, "gamma_e_Node", gamma_e, "Electrons", "Holes")
    create_geometric_mean(ds, device, region, "gamma_e_Node", "gamma_e")
    create_geometric_mean_derivative(ds, device, region, "gamma_e_Node", "gamma_e", "Electrons", "Holes")
    create_node_model(ds, device, region, "gamma_h_Node", gamma_h)
    create_node_model_derivative(ds, device, region, "gamma_h_Node", gamma_h, "Electrons", "Holes")
    create_geometric_mean(ds, device, region, "gamma_h_Node", "gamma_h")
    create_geometric_mean_derivative(ds, device, region, "gamma_h_Node", "gamma_h", "Electrons", "Holes")

    # 표면 거칠기 산란 mu_sr(식 5)
    mu_sr_e = "delta_e *(max({0},1e2))^(-gamma_e)".format(enormal_e)
    mu_sr_h = "delta_h *(max({0},1e2))^(-gamma_h)".format(enormal_h)
    create_element_model_2d(ds, device, region, "mu_sr_e", mu_sr_e)
    create_element_model_derivative_2d(ds, device, region, "mu_sr_e", mu_sr_e, "Potential", "Electrons", "Holes")
    create_element_model_2d(ds, device, region, "mu_sr_h", mu_sr_h)
    create_element_model_derivative_2d(ds, device, region, "mu_sr_h", mu_sr_h, "Potential", "Electrons", "Holes")

    # Matthiessen 합(식 6)과 도함수(식 7, 원본이 손으로 쓴 식)
    mu_e_0 = "mu_bulk_e * mu_ac_e * mu_sr_e / (mu_bulk_e*mu_ac_e + mu_bulk_e*mu_sr_e + mu_ac_e*mu_sr_e)"
    mu_h_0 = "mu_bulk_h * mu_ac_h * mu_sr_h / (mu_bulk_h*mu_ac_h + mu_bulk_h*mu_sr_h + mu_ac_h*mu_sr_h)"
    create_element_model_2d(ds, device, region, "mu_e_0", mu_e_0)
    create_element_model_2d(ds, device, region, "mu_h_0", mu_h_0)

    for k in ("e", "h"):
        for i in ("Potential", "Electrons", "Holes"):
            for j in ("@en0", "@en1", "@en2"):
                ex = "mu_{k}_0^2 * (mu_bulk_{k}^(-2)*mu_bulk_{k}:{i}{j} + mu_ac_{k}^(-2)*mu_ac_{k}:{i}{j} + mu_sr_{k}^(-2) * mu_sr_{k}:{i}{j})".format(
                    i=i, j=j, k=k
                )
                create_element_model_2d(ds, device, region, "mu_{k}_0:{i}{j}".format(i=i, j=j, k=k), ex)
