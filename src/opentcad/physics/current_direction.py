"""전류 방향 전계: 요소 위에서 전류에 평행한 전계 E_par와 수직인 전계 E_perp를 만든다.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/mos_physics.py
CreateNormalElectricFieldFromCurrentFlow(64-152), Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 식·이름·순서는 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
원본의 CreateNormalElectricFieldFromInterfaceNormal(46-61)은 옮기지 않았다(예제가 쓰지 않는다).
유도 노트: current_direction.md
"""

from __future__ import annotations

from types import ModuleType

from opentcad.physics.model_create import create_element_model_2d, create_element_model_derivative_2d


def create_from_current_flow(ds: ModuleType, device: str, region: str, low_curr: str) -> None:
    """edge 전류 모델 `low_curr`(예: "ElectronCurrent")의 방향 기준 E_par·E_perp 요소 모델을 만든다.

    만드는 모델(식 번호는 current_direction.md): `<low_curr>_mag`(식 1)와 그 도함수, `<low_curr>_norm_x`·`_y`(식 2),
    `Eparallel_<low_curr>`(식 3), `ElectricField_mag`(식 4)와 도함수, `Enormal_<low_curr>`(식 5)와 도함수.
    2D가 아닌 소자에는 ValueError.
    """
    dimension = ds.get_dimension(device=device)
    if dimension != 2:
        raise ValueError("Supported in 2d only")

    ds.element_from_edge_model(edge_model=low_curr, device=device, region=region)
    ds.element_from_edge_model(edge_model=low_curr, device=device, region=region, derivative="Potential")
    ds.element_from_edge_model(edge_model=low_curr, device=device, region=region, derivative="Electrons")
    ds.element_from_edge_model(edge_model=low_curr, device=device, region=region, derivative="Holes")

    # 전류 크기(식 1). 도함수는 방향만 바꾸므로 분모의 작은 값 1e-300이 한계다.
    J_lf_mag = "pow({0}_x^2 + {0}_y^2 + 1e-300, 0.5)".format(low_curr)
    create_element_model_2d(ds, device, region, "{0}_mag".format(low_curr), "{0}".format(J_lf_mag))
    for j in ("Electrons", "Holes", "Potential"):
        for i in ("@en0", "@en1", "@en2"):
            ex = "({0}_x * {0}_x:{1}{2} + {0}_y * {0}_y:{1}{2})/{0}_mag".format(low_curr, j, i)
            create_element_model_2d(ds, device, region, "{0}_mag:{1}{2}".format(low_curr, j, i), ex)

    # 방향별 단위 전류(식 2)
    for i in ("x", "y"):
        J_norm = "{0}_{1} / {0}_mag".format(low_curr, i)
        create_element_model_2d(ds, device, region, "{0}_norm_{1}".format(low_curr, i), J_norm)
        create_element_model_derivative_2d(
            ds,
            device,
            region,
            "{0}_norm_{1}".format(low_curr, i),
            J_norm,
            "Electrons",
            "Holes",
            "Potential",
        )

    # 요소 위의 전계
    ds.element_from_edge_model(edge_model="ElectricField", device=device, region=region)
    ds.element_from_edge_model(edge_model="ElectricField", device=device, region=region, derivative="Potential")

    # 전류에 평행한 전계(식 3)
    Eparallel_J = "{0}_norm_x * ElectricField_x + {0}_norm_y * ElectricField_y".format(low_curr)
    create_element_model_2d(ds, device, region, "Eparallel_{0}".format(low_curr), Eparallel_J)
    create_element_model_derivative_2d(ds, device, region, "Eparallel_{0}".format(low_curr), Eparallel_J, "Potential")

    # 전계 크기(식 4)
    ElectricField_mag = "pow(ElectricField_x^2 + ElectricField_y^2 + 1e-300, 0.5)"
    create_element_model_2d(ds, device, region, "ElectricField_mag", ElectricField_mag)
    for j in ("Potential",):
        for i in ("@en0", "@en1", "@en2"):
            ex = "(ElectricField_x * ElectricField_x:{0}{1} + ElectricField_y * ElectricField_y:{0}{1})/ElectricField_mag".format(
                j, i
            )
            create_element_model_2d(ds, device, region, "ElectricField_mag:{0}{1}".format(j, i), ex)

    # 전류에 수직인 전계(식 5). 도함수는 원본이 손으로 쓴 식이다(식 6).
    Enormal_J = "pow(max(ElectricField_mag^2 - Eparallel_{0}^2,1e-300), 0.5)".format(low_curr)
    create_element_model_2d(ds, device, region, "Enormal_{0}".format(low_curr), Enormal_J)

    for j in ("Electrons", "Holes", "Potential"):
        for i in ("@en0", "@en1", "@en2"):
            ex = "(ElectricField_mag * ElectricField_mag:{0}{1} - Eparallel_{2} * Eparallel_{2}:{0}{1})/Enormal_{2}".format(
                j, i, low_curr
            )
            create_element_model_2d(ds, device, region, "Enormal_{0}:{1}{2}".format(low_curr, j, i), ex)


def create_eparallel_carrier_derivatives(ds: ModuleType, device: str, region: str, low_curr: str) -> None:
    """`Eparallel_<low_curr>`(식 3)의 Electrons·Holes 도함수 `:Electrons@en<k>`·`:Holes@en<k>` 6개(k = 0, 1, 2)를 만든다.

    원본(mos_physics.py:121-123)은 Potential 도함수만 만들어 속도 포화 이동도의 Electrons·Holes 도함수가 0이 된다.
    이 함수가 빠진 6개를 식 3의 `diff`로 채운다(velocity_saturation.md 식 4). `create_from_current_flow`가 먼저 불려
    `<low_curr>_norm_x`·`_y`와 그 도함수(식 2)가 있어야 하고, 속도 포화 모델보다 먼저 불려야 `diff`가 이 모델을 본다.
    """
    Eparallel_J = "{0}_norm_x * ElectricField_x + {0}_norm_y * ElectricField_y".format(low_curr)
    create_element_model_derivative_2d(ds, device, region, "Eparallel_{0}".format(low_curr), Eparallel_J, "Electrons", "Holes")
