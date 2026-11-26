"""Klaassen bulk 이동도: 격자 산란과 불순물·운반자 산란을 Matthiessen 규칙으로 합친 노드 모델과 그 edge 기하 평균.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/Klaassen.py Klaassen_Mobility(88-213), Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식·이름은 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 원본의 Set_Mobility_Parameters(18-78)는
옮기지 않았다(파라미터 값은 params.py가 갖고 조립 단계가 영역 파라미터로 넣는다).
유도 노트: klaassen.md

식 문자열의 번호는 klaassen.md의 식 번호다. 식을 정리하거나 분모 0 보호를 넣으면 원본과 비트 단위로 같음이 깨지므로 하지 않는다.
"""

from __future__ import annotations

from types import ModuleType

from opentcad.physics.model_create import (
    create_geometric_mean,
    create_geometric_mean_derivative,
    create_node_model,
    create_node_model_derivative,
)

ELECTRON = "mu_bulk_e"
HOLE = "mu_bulk_h"


def create_klaassen(ds: ModuleType, device: str, region: str) -> None:
    """Klaassen bulk 이동도 노드 모델과 edge 모델 `mu_bulk_e`·`mu_bulk_h`를 만든다.

    Electrons, Holes, Donors, Acceptors 노드 값이 이미 있어야 하고 T와 Set_Mobility_Parameters의 파라미터가
    영역 파라미터로 이미 설정돼 있어야 한다(원본의 가정). Donors·Acceptors가 정확히 0인 노드는 식 (5)에서 0으로 나눠
    DEVSIM이 평가 오류를 내므로 양수여야 한다(klaassen.md "원본의 가정과 이상한 점").
    """
    # 식 (1) 격자 산란
    mu_L_e = "(mu_max_e * (300 / T)^theta1_e)"
    mu_L_h = "(mu_max_h * (300 / T)^theta1_h)"
    create_node_model(ds, device, region, "mu_L_e", mu_L_e)
    create_node_model(ds, device, region, "mu_L_h", mu_L_h)

    # 식 (2) 불순물 산란 기준 이동도 mu_N
    mu_e_N = "(mu_max_e * mu_max_e / (mu_max_e - mu_min_e) * (T/300)^(3*alpha_1_e - 1.5))"
    mu_h_N = "(mu_max_h * mu_max_h / (mu_max_h - mu_min_h) * (T/300)^(3*alpha_1_h - 1.5))"
    create_node_model(ds, device, region, "mu_e_N", mu_e_N)
    create_node_model(ds, device, region, "mu_h_N", mu_h_N)

    # 식 (3) 운반자-운반자 산란 기준 이동도 mu_c
    mu_e_c = "(mu_min_e * mu_max_e / (mu_max_e - mu_min_e)) * (300/T)^(0.5)"
    mu_h_c = "(mu_min_h * mu_max_h / (mu_max_h - mu_min_h)) * (300/T)^(0.5)"
    create_node_model(ds, device, region, "mu_e_c", mu_e_c)
    create_node_model(ds, device, region, "mu_h_c", mu_h_c)

    # 식 (4) P_BH
    PBH_e = "(1.36e20/(Electrons + Holes) * (m_e) * (T/300)^2)"
    PBH_h = "(1.36e20/(Electrons + Holes) * (m_h) * (T/300)^2)"
    create_node_model(ds, device, region, "PBH_e", PBH_e)
    create_node_model_derivative(ds, device, region, "PBH_e", PBH_e, "Electrons", "Holes")
    create_node_model(ds, device, region, "PBH_h", PBH_h)
    create_node_model_derivative(ds, device, region, "PBH_h", PBH_h, "Electrons", "Holes")

    # 식 (5) 클러스터링 Z_D, Z_A
    Z_D = "(1 + 1 / (c_D + (Nref_D / Donors)^2))"
    Z_A = "(1 + 1 / (c_A + (Nref_A / Acceptors)^2))"
    create_node_model(ds, device, region, "Z_D", Z_D)
    create_node_model(ds, device, region, "Z_A", Z_A)

    # 식 (6) 클러스터링을 곱한 불순물 농도
    N_D = "(Z_D * Donors)"
    N_A = "(Z_A * Acceptors)"
    create_node_model(ds, device, region, "N_D", N_D)
    create_node_model(ds, device, region, "N_A", N_A)

    # 식 (7) 산란 중심 농도
    N_e_sc = "(N_D + N_A + Holes)"
    N_h_sc = "(N_A + N_D + Electrons)"
    create_node_model(ds, device, region, "N_e_sc", N_e_sc)
    create_node_model_derivative(ds, device, region, "N_e_sc", N_e_sc, "Electrons", "Holes")
    create_node_model(ds, device, region, "N_h_sc", N_h_sc)
    create_node_model_derivative(ds, device, region, "N_h_sc", N_h_sc, "Electrons", "Holes")

    # 식 (8) P_CW
    PCW_e = "(3.97e13 * (1/(Z_D^3 * N_e_sc) * (T/300)^3)^(2/3))"
    PCW_h = "(3.97e13 * (1/(Z_A^3 * N_h_sc) * (T/300)^3)^(2/3))"
    create_node_model(ds, device, region, "PCW_e", PCW_e)
    create_node_model_derivative(ds, device, region, "PCW_e", PCW_e, "Electrons", "Holes")
    create_node_model(ds, device, region, "PCW_h", PCW_h)
    create_node_model_derivative(ds, device, region, "PCW_h", PCW_h, "Electrons", "Holes")

    # 식 (9) 차폐 변수 P
    Pe = "(1/(f_CW / PCW_e + f_BH/PBH_e))"
    Ph = "(1/(f_CW / PCW_h + f_BH/PBH_h))"
    create_node_model(ds, device, region, "Pe", Pe)
    create_node_model_derivative(ds, device, region, "Pe", Pe, "Electrons", "Holes")
    create_node_model(ds, device, region, "Ph", Ph)
    create_node_model_derivative(ds, device, region, "Ph", Ph, "Electrons", "Holes")

    # 식 (10) G(P)
    G_Pe = "(1 - s1 / (s2 + (1.0/m_e * T/300)^s4 * Pe)^s3 + s5/((m_e * 300/T)^s7*Pe)^s6)"
    G_Ph = "(1 - s1 / (s2 + (1.0/m_h * T/300)^s4 * Ph)^s3 + s5/((m_h * 300/T)^s7*Ph)^s6)"
    create_node_model(ds, device, region, "G_Pe", G_Pe)
    create_node_model_derivative(ds, device, region, "G_Pe", G_Pe, "Electrons", "Holes")
    create_node_model(ds, device, region, "G_Ph", G_Ph)
    create_node_model_derivative(ds, device, region, "G_Ph", G_Ph, "Electrons", "Holes")

    # 식 (11) F(P)
    F_Pe = "((r1 * Pe^r6 + r2 + r3 * m_e/m_h)/(Pe^r6 + r4 + r5 * m_e/m_h))"
    F_Ph = "((r1 * Ph^r6 + r2 + r3 * m_h/m_e)/(Ph^r6 + r4 + r5 * m_h/m_e))"
    create_node_model(ds, device, region, "F_Pe", F_Pe)
    create_node_model_derivative(ds, device, region, "F_Pe", F_Pe, "Electrons", "Holes")
    create_node_model(ds, device, region, "F_Ph", F_Ph)
    create_node_model_derivative(ds, device, region, "F_Ph", F_Ph, "Electrons", "Holes")

    # 식 (12) 유효 산란 중심 농도
    N_e_sc_eff = "(N_D + G_Pe * N_A + Holes / F_Pe)"
    N_h_sc_eff = "(N_A + G_Ph * N_D + Electrons / F_Ph)"
    create_node_model(ds, device, region, "N_e_sc_eff", N_e_sc_eff)
    create_node_model_derivative(ds, device, region, "N_e_sc_eff", N_e_sc_eff, "Electrons", "Holes")
    create_node_model(ds, device, region, "N_h_sc_eff", N_h_sc_eff)
    create_node_model_derivative(ds, device, region, "N_h_sc_eff", N_h_sc_eff, "Electrons", "Holes")

    # 식 (13) 불순물·운반자 산란 이동도 mu_{D+A+h}
    mu_e_D_A_h = "mu_e_N * N_e_sc/N_e_sc_eff * (Nref_1_e / N_e_sc)^alpha_1_e + mu_e_c * ((Electrons + Holes)/N_e_sc_eff)"
    mu_h_D_A_e = "mu_h_N * N_h_sc/N_h_sc_eff * (Nref_1_h / N_h_sc)^alpha_1_h + mu_h_c * ((Electrons + Holes)/N_h_sc_eff)"
    create_node_model(ds, device, region, "mu_e_D_A_h", mu_e_D_A_h)
    create_node_model_derivative(ds, device, region, "mu_e_D_A_h", mu_e_D_A_h, "Electrons", "Holes")
    create_node_model(ds, device, region, "mu_h_D_A_e", mu_h_D_A_e)
    create_node_model_derivative(ds, device, region, "mu_h_D_A_e", mu_h_D_A_e, "Electrons", "Holes")

    # 식 (14) Matthiessen 합
    mu_bulk_e_Node = "mu_e_D_A_h * mu_L_e / (mu_e_D_A_h + mu_L_e)"
    create_node_model(ds, device, region, "mu_bulk_e_Node", mu_bulk_e_Node)
    create_node_model_derivative(ds, device, region, "mu_bulk_e_Node", mu_bulk_e_Node, "Electrons", "Holes")

    mu_bulk_h_Node = "mu_h_D_A_e * mu_L_h / (mu_h_D_A_e + mu_L_h)"
    create_node_model(ds, device, region, "mu_bulk_h_Node", mu_bulk_h_Node)
    create_node_model_derivative(ds, device, region, "mu_bulk_h_Node", mu_bulk_h_Node, "Electrons", "Holes")

    # 식 (15) edge 기하 평균과 도함수
    create_geometric_mean(ds, device, region, "mu_bulk_e_Node", ELECTRON)
    create_geometric_mean_derivative(ds, device, region, "mu_bulk_e_Node", ELECTRON, "Electrons", "Holes")

    create_geometric_mean(ds, device, region, "mu_bulk_h_Node", HOLE)
    create_geometric_mean_derivative(ds, device, region, "mu_bulk_h_Node", HOLE, "Electrons", "Holes")
