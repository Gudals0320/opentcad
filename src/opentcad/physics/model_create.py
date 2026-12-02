"""DEVSIM 모델 만들기 도우미: 이름이 붙은 노드·edge·요소·접촉·계면 모델과 그 도함수를 만든다.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/model_create.py
CreateSolution(22-28), CreateNodeModel(31-43), CreateNodeModelDerivative(46-56),
CreateContactNodeModel(59-73), CreateContactNodeModelDerivative(76-85), CreateEdgeModel(88-98),
CreateEdgeModelDerivatives(101-116), CreateInterfaceModel(148-162), CreateContinuousInterfaceModel(172-180),
InEdgeModelList(183-187), InNodeModelList(190-194), EnsureEdgeFromNodeModelExists(197-209),
CreateElementModel2d(212-223), CreateElementModelDerivative2d(226-236), CreateGeometricMean(240-247),
CreateGeometricMeanDerivative(250-261), Copyright 2013 DEVSIM LLC, Apache-2.0.
3D 요소 도함수: devsim_3dmos(커밋 405b05806c7f8843e21589eccb59024334367cab) ieee/newmodels/model_create.py
CreateElementModel(146-149), CreateElementModelDerivative(152-164), Copyright DEVSIM LLC, Apache-2.0.
고친 점: 식·이름은 그대로, 함수가 ds를 첫 인자로 받고 모듈 수준 devsim import가 없다. 함수 이름은 snake_case.
요소 모델 도우미는 3dmos 판(차원에 따라 꼭짓점 `@en0..@en2` 또는 `@en0..@en3`)이다. 2D의 모델 이름·식은 2.12.0의 *2d 판과 같다.
`debug` 출력과 예제가 쓰지 않는 CreateContactEdgeModel*(119-145)은 옮기지 않았다.
유도 노트 없음: 이 파일은 수치 방법이 아니라 DEVSIM 호출 도우미이고, 식은 부르는 모델의 노트에 있다.

도함수 식의 `simplify`는 함수마다 다르다(노드·edge·접촉 노드 도함수는 `simplify(diff())`, 요소 도함수는 `diff()`만).
DEVSIM이 평가하는 식 문자열이 달라지면 원본과 비트 단위로 같음이 깨지므로 통일하지 않는다.
"""

from __future__ import annotations

from types import ModuleType

# DEVSIM 내장 edge 모델 이름: EdgeCouple·EdgeLength/(2·dim). 내장 NodeVolume이 solve 때 이 이름에서 다시 평가되고,
# 영역 파라미터 edge_node0·1_volume_model의 값으로 density gradient와 충돌 이온화가 함께 쓴다(density_gradient.md 식 2).
BUILTIN_EDGE_VOLUME = "EdgeNodeVolume"


def create_solution(ds: ModuleType, device: str, region: str, name: str) -> None:
    """해 변수와 edge마다의 값(`name@n0`, `name@n1`)을 만든다."""
    ds.node_solution(name=name, device=device, region=region)
    ds.edge_from_node_model(node_model=name, device=device, region=region)


def create_node_model(ds: ModuleType, device: str, region: str, model: str, expression: str) -> None:
    """노드 모델 하나를 만든다."""
    ds.node_model(device=device, region=region, name=model, equation=expression)


def create_node_model_derivative(
    ds: ModuleType, device: str, region: str, model: str, expression: str, *variables: str
) -> None:
    """노드 모델의 변수별 도함수 `model:변수`를 만든다."""
    for v in variables:
        create_node_model(
            ds,
            device,
            region,
            "{m}:{v}".format(m=model, v=v),
            "simplify(diff({e},{v}))".format(e=expression, v=v),
        )


def create_contact_node_model(ds: ModuleType, device: str, contact: str, model: str, expression: str) -> None:
    """접촉 노드 모델 하나를 만든다."""
    ds.contact_node_model(device=device, contact=contact, name=model, equation=expression)


def create_contact_node_model_derivative(
    ds: ModuleType, device: str, contact: str, model: str, expression: str, variable: str
) -> None:
    """접촉 노드 모델의 도함수 `model:변수`를 만든다."""
    create_contact_node_model(
        ds,
        device,
        contact,
        "{m}:{v}".format(m=model, v=variable),
        "simplify(diff({e}, {v}))".format(e=expression, v=variable),
    )


def create_edge_model(ds: ModuleType, device: str, region: str, model: str, expression: str) -> None:
    """edge 모델 하나를 만든다."""
    ds.edge_model(device=device, region=region, name=model, equation=expression)


def create_edge_model_derivatives(
    ds: ModuleType, device: str, region: str, model: str, expression: str, variable: str
) -> None:
    """edge 모델의 양 끝 노드 도함수 `model:변수@n0`, `model:변수@n1`을 만든다."""
    create_edge_model(
        ds,
        device,
        region,
        "{m}:{v}@n0".format(m=model, v=variable),
        "simplify(diff({e}, {v}@n0))".format(e=expression, v=variable),
    )
    create_edge_model(
        ds,
        device,
        region,
        "{m}:{v}@n1".format(m=model, v=variable),
        "simplify(diff({e}, {v}@n1))".format(e=expression, v=variable),
    )


def create_interface_model(ds: ModuleType, device: str, interface: str, model: str, expression: str) -> None:
    """계면 모델 하나를 만든다."""
    ds.interface_model(device=device, interface=interface, name=model, equation=expression)


def create_continuous_interface_model(ds: ModuleType, device: str, interface: str, variable: str) -> str:
    """계면 양쪽 변수가 같다는 모델 `continuous<변수>`와 그 도함수(1, -1)를 만들고 모델 이름을 돌려준다."""
    mname = "continuous{0}".format(variable)
    meq = "{0}@r0 - {0}@r1".format(variable)
    mname0 = "{0}:{1}@r0".format(mname, variable)
    mname1 = "{0}:{1}@r1".format(mname, variable)
    create_interface_model(ds, device, interface, mname, meq)
    create_interface_model(ds, device, interface, mname0, "1")
    create_interface_model(ds, device, interface, mname1, "-1")
    return mname


def in_edge_model_list(ds: ModuleType, device: str, region: str, model: str) -> bool:
    """이 edge 모델이 소자·영역에 있는가."""
    return model in ds.get_edge_model_list(device=device, region=region)


def in_node_model_list(ds: ModuleType, device: str, region: str, model: str) -> bool:
    """이 노드 모델이 소자·영역에 있는가."""
    return model in ds.get_node_model_list(device=device, region=region)


def ensure_edge_from_node_model_exists(ds: ModuleType, device: str, region: str, nodemodel: str) -> None:
    """노드 모델의 edge 값(`@n0`, `@n1`)이 없으면 만든다. 노드 모델이 없으면 RuntimeError."""
    if not in_node_model_list(ds, device, region, nodemodel):
        raise RuntimeError(f"{nodemodel} must exist")

    _emlist = ds.get_edge_model_list(device=device, region=region)
    emtest = (f"{nodemodel}@n0" in _emlist) and (f"{nodemodel}@n1" in _emlist)
    if not emtest:
        ds.edge_from_node_model(device=device, region=region, node_model=nodemodel)


def create_element_model(ds: ModuleType, device: str, region: str, model: str, expression: str) -> None:
    """요소 모델 하나를 만든다(2D 삼각형, 3D 사면체)."""
    ds.element_model(device=device, region=region, name=model, equation=expression)


def create_element_model_derivative(
    ds: ModuleType, device: str, region: str, model_name: str, expression: str, *args: str
) -> None:
    """요소 모델의 꼭짓점 도함수 `model:변수@enK`를 만든다(2D `@en0..2`, 3D `@en0..3`). `diff`만 쓴다(simplify 없음).

    1D 소자에는 원본처럼 RuntimeError("DIMENSION 1 not supported").
    """
    if len(args) == 0:
        raise ValueError("Must specify a list of variable names")
    dimension = ds.get_dimension(device=device)
    if dimension == 2:
        ens = ("@en0", "@en1", "@en2")
    elif dimension == 3:
        ens = ("@en0", "@en1", "@en2", "@en3")
    else:
        raise RuntimeError("DIMENSION %d not supported" % dimension)
    for i in args:
        for j in ens:
            create_element_model(
                ds,
                device,
                region,
                "{0}:{1}{2}".format(model_name, i, j),
                "diff({0}, {1}{2})".format(expression, i, j),
            )


def create_geometric_mean(ds: ModuleType, device: str, region: str, nmodel: str, emodel: str) -> None:
    """노드 모델 `nmodel`의 edge 기하 평균 edge 모델 `emodel`을 만든다."""
    ds.edge_average_model(
        device=device,
        region=region,
        edge_model=emodel,
        node_model=nmodel,
        average_type="geometric",
    )


def create_geometric_mean_derivative(
    ds: ModuleType, device: str, region: str, nmodel: str, emodel: str, *args: str
) -> None:
    """기하 평균 edge 모델의 변수별 도함수를 만든다."""
    if len(args) == 0:
        raise ValueError("Must specify a list of variable names")
    for i in args:
        ds.edge_average_model(
            device=device,
            region=region,
            edge_model=emodel,
            node_model=nmodel,
            derivative=i,
            average_type="geometric",
        )
