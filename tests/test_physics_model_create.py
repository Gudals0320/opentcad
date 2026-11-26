"""physics/model_create.py 등가 시험: 원본(devsim.python_packages.model_create)과 옮긴 함수가 같은 상태를 만든다.

소자 o에는 원본을, 소자 n에는 옮긴 함수를 같은 인자로 부르고 `_equiv.snapshot`을 비트 단위로 비교한다.
공통 선행 상태(해·파라미터·방정식)는 두 소자에 같은 DEVSIM 호출로 깐다.
"""

from __future__ import annotations

import pytest
from _equiv import assert_same, devices_1d, devices_1d_two_regions, devices_2d, seed, snapshot

from opentcad.engine import load_devsim, set_precision
from opentcad.physics import model_create as new

DEVICES = ("o", "n")


@pytest.fixture
def ds():
    """시작과 끝에 reset. 끝에서는 정밀도 파라미터도 먼저 꺼 같은 프로세스의 뒤 시험이 double로 돈다."""
    devsim = load_devsim()
    devsim.reset_devsim()
    yield devsim
    set_precision(devsim, False)
    devsim.reset_devsim()


@pytest.fixture
def old(ds):
    """원본 모듈(소자 o에 쓴다). 원본은 모듈 수준에서 devsim 함수를 가져오므로 devsim을 불러온 뒤에 가져온다."""
    from devsim.python_packages import model_create

    return model_create


def _setup_1d(ds):
    devices_1d(ds)
    for device in DEVICES:
        seed(ds, device, "r")


def _setup_2d(ds):
    devices_2d(ds)
    for device in DEVICES:
        seed(ds, device, "r")


def _same(ds):
    assert_same(snapshot(ds, "o"), snapshot(ds, "n"))


def test_equiv_node_model_and_derivative(ds, old):
    """(1) 노드 모델 IntrinsicElectrons와 Potential 도함수."""
    _setup_1d(ds)
    expression = "n_i*exp(Potential/V_t)"
    old.CreateNodeModel("o", "r", "IntrinsicElectrons", expression)
    old.CreateNodeModelDerivative("o", "r", "IntrinsicElectrons", expression, "Potential")
    new.create_node_model(ds, "n", "r", "IntrinsicElectrons", expression)
    new.create_node_model_derivative(ds, "n", "r", "IntrinsicElectrons", expression, "Potential")
    snap = snapshot(ds, "n")
    assert "region/r/node/IntrinsicElectrons:Potential" in snap
    _same(ds)


def test_equiv_edge_model_and_derivatives(ds, old):
    """(2) edge 모델 ElectricField와 @n0·@n1 도함수."""
    _setup_1d(ds)
    expression = "(Potential@n0-Potential@n1)*EdgeInverseLength"
    old.CreateEdgeModel("o", "r", "ElectricField", expression)
    old.CreateEdgeModelDerivatives("o", "r", "ElectricField", expression, "Potential")
    new.create_edge_model(ds, "n", "r", "ElectricField", expression)
    new.create_edge_model_derivatives(ds, "n", "r", "ElectricField", expression, "Potential")
    snap = snapshot(ds, "n")
    assert "region/r/edge/ElectricField:Potential@n0" in snap
    assert "region/r/edge/ElectricField:Potential@n1" in snap
    _same(ds)


def test_equiv_contact_node_model_and_equation(ds, old):
    """(3) 접촉 노드 모델 anodenodemodel(+ Potential 도함수)과 그것을 쓰는 접촉 방정식."""
    _setup_1d(ds)
    for device in DEVICES:
        ds.set_parameter(device=device, name="a_bias", value=0.0)
        ds.node_model(device=device, region="r", name="PotentialNodeCharge", equation="Holes - Electrons")
        ds.equation(
            device=device,
            region="r",
            name="PotentialEquation",
            variable_name="Potential",
            node_model="PotentialNodeCharge",
            variable_update="log_damp",
        )
    expression = "Potential - a_bias"
    old.CreateContactNodeModel("o", "a", "anodenodemodel", expression)
    old.CreateContactNodeModelDerivative("o", "a", "anodenodemodel", expression, "Potential")
    new.create_contact_node_model(ds, "n", "a", "anodenodemodel", expression)
    new.create_contact_node_model_derivative(ds, "n", "a", "anodenodemodel", expression, "Potential")
    for device in DEVICES:
        ds.contact_equation(device=device, contact="a", name="PotentialEquation", node_model="anodenodemodel")
    snap = snapshot(ds, "n")
    assert "contact/a/equation/PotentialEquation" in snap
    _same(ds)


def test_equiv_continuous_interface_model_and_equation(ds, old):
    """(4) 1D 두 영역: create_continuous_interface_model(Potential)과 계면 방정식. 돌려주는 모델 이름도 같다."""
    devices_1d_two_regions(ds)
    for device in DEVICES:
        for region in ("r0", "r1"):
            seed(ds, device, region, ("Potential",))
            ds.node_model(device=device, region=region, name="PotentialNodeCharge", equation="NetDoping")
            ds.equation(
                device=device,
                region=region,
                name="PotentialEquation",
                variable_name="Potential",
                node_model="PotentialNodeCharge",
                variable_update="log_damp",
            )
    name_o = old.CreateContinuousInterfaceModel("o", "i", "Potential")
    name_n = new.create_continuous_interface_model(ds, "n", "i", "Potential")
    assert name_o == name_n == "continuousPotential"
    for device, name in (("o", name_o), ("n", name_n)):
        ds.interface_equation(
            device=device,
            interface="i",
            name="PotentialEquation",
            interface_model=name,
            type="continuous",
        )
    snap = snapshot(ds, "n")
    assert "interface/i/model/continuousPotential:Potential@r1" in snap
    assert "interface/i/equation/PotentialEquation" in snap
    _same(ds)


def test_equiv_element_model_and_derivative_2d(ds, old):
    """(5) 2D 요소 모델 x_el과 세 꼭짓점 도함수."""
    _setup_2d(ds)
    expression = "Potential@en0 + Potential@en1"
    old.CreateElementModel2d("o", "r", "x_el", expression)
    old.CreateElementModelDerivative2d("o", "r", "x_el", expression, "Potential")
    new.create_element_model_2d(ds, "n", "r", "x_el", expression)
    new.create_element_model_derivative_2d(ds, "n", "r", "x_el", expression, "Potential")
    snap = snapshot(ds, "n")
    assert "region/r/element/x_el:Potential@en2" in snap
    _same(ds)


def test_equiv_geometric_mean_and_derivative(ds, old):
    """(6) Electrons의 edge 기하 평균 eGM과 Electrons 도함수."""
    _setup_1d(ds)
    old.CreateGeometricMean("o", "r", "Electrons", "eGM")
    old.CreateGeometricMeanDerivative("o", "r", "Electrons", "eGM", "Electrons")
    new.create_geometric_mean(ds, "n", "r", "Electrons", "eGM")
    new.create_geometric_mean_derivative(ds, "n", "r", "Electrons", "eGM", "Electrons")
    snap = snapshot(ds, "n")
    assert "region/r/edge/eGM" in snap
    assert "region/r/edge/eGM:Electrons@n0" in snap
    _same(ds)


def test_equiv_ensure_edge_from_node_model_and_create_solution(ds, old):
    """(7) EnsureEdgeFromNodeModelExists는 edge 값을 만들고, 노드 모델이 없으면 같은 RuntimeError. CreateSolution도 같다."""
    _setup_1d(ds)
    assert not new.in_edge_model_list(ds, "n", "r", "NetDoping@n0")
    old.EnsureEdgeFromNodeModelExists("o", "r", "NetDoping")
    new.ensure_edge_from_node_model_exists(ds, "n", "r", "NetDoping")
    assert new.in_edge_model_list(ds, "n", "r", "NetDoping@n0")
    assert new.in_node_model_list(ds, "n", "r", "NetDoping")
    assert not new.in_node_model_list(ds, "n", "r", "Missing")
    with pytest.raises(RuntimeError, match="Missing must exist") as old_error:
        old.EnsureEdgeFromNodeModelExists("o", "r", "Missing")
    with pytest.raises(RuntimeError, match="Missing must exist") as new_error:
        new.ensure_edge_from_node_model_exists(ds, "n", "r", "Missing")
    assert str(old_error.value) == str(new_error.value)
    old.CreateSolution("o", "r", "Extra")
    new.create_solution(ds, "n", "r", "Extra")
    snap = snapshot(ds, "n")
    assert "region/r/edge/Extra@n1" in snap
    _same(ds)


def test_derivative_helpers_reject_empty_variable_list(ds, old):
    """변수 목록이 비면 원본처럼 ValueError."""
    _setup_2d(ds)
    with pytest.raises(ValueError, match="Must specify a list of variable names"):
        new.create_element_model_derivative_2d(ds, "n", "r", "x_el", "Potential@en0")
    with pytest.raises(ValueError, match="Must specify a list of variable names"):
        new.create_geometric_mean_derivative(ds, "n", "r", "Electrons", "eGM")


def test_assert_same_detects_difference(ds, old):
    """N이 다른 식(2*n_i*exp(...))을 만들면 assert_same이 AssertionError와 다른 키 이름을 보고한다."""
    _setup_1d(ds)
    old.CreateNodeModel("o", "r", "IntrinsicElectrons", "n_i*exp(Potential/V_t)")
    new.create_node_model(ds, "n", "r", "IntrinsicElectrons", "2*n_i*exp(Potential/V_t)")
    with pytest.raises(AssertionError) as caught:
        _same(ds)
    message = str(caught.value)
    print(message)
    assert "region/r/node/IntrinsicElectrons" in message
    assert "max|차|" in message


def test_assert_same_detects_missing_key(ds, old):
    """한쪽에만 있는 모델도 보고한다."""
    _setup_1d(ds)
    old.CreateNodeModel("o", "r", "Only_o", "n_i")
    with pytest.raises(AssertionError, match="O에만 있음: region/r/node/Only_o"):
        _same(ds)
