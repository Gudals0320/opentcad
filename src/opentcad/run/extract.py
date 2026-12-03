"""DEVSIM에서 값을 꺼내 numpy·파이썬 값으로 바꾼다(메쉬, 점별 필드, 전극 전류, solve 기록).

DEVSIM 내장 값을 읽을 뿐이다. 노드·edge 모델과 방정식은 만들지 않는다. 단, edge 연결을 얻으려고
``edge_from_node_model``로 내장 ``node_index``를 edge 쪽으로 펼친다(``tests/libs/test_devsim_extract.py``와 같은
방법이며 물리 모델이 아니다). 값은 모두 영역별이다(공기 영역은 ``DeviceInfo.regions``에 없어 꺼내지 않는다).
"""

from __future__ import annotations

import types

import numpy as np

from opentcad.physics import contacts, cylindrical, poisson
from opentcad.results.writer import EDGE_FIELDS, NODE_FIELDS
from opentcad.run.device import DeviceInfo
from opentcad.run.sweep import SolveOutcome

# 열평형 해(전위·전자·정공). 되돌릴 때 이 노드 해를 다시 넣는다. 절연체 영역은 전위만 있다.
SOLUTIONS = ("Potential", "Electrons", "Holes")
# 켠 모델이 더하는 해: density gradient의 Λ_n(B-10). 그 해가 있는 영역에서만 보관·복원·유한 검사에 든다.
MODEL_SOLUTIONS = ("Le",)
_STATIC = ("NetDoping", "Donors", "Acceptors")


def _node(ds: types.ModuleType, info: DeviceInfo, region: str, name: str) -> np.ndarray:
    return np.asarray(ds.get_node_model_values(device=info.device, region=region, name=name), dtype=np.float64)


def _edge(ds: types.ModuleType, info: DeviceInfo, region: str, name: str) -> np.ndarray:
    return np.asarray(ds.get_edge_model_values(device=info.device, region=region, name=name), dtype=np.float64)


def _dimension(ds: types.ModuleType, info: DeviceInfo) -> int:
    return int(ds.get_dimension(device=info.device))


def mesh_arrays(
    ds: types.ModuleType, info: DeviceInfo
) -> tuple[dict[str, dict[str, np.ndarray]], dict[str, dict[str, np.ndarray]]]:
    """``RunWriter.write_mesh``에 줄 (영역별 배열, 전극별 노드 번호). 1D 요소는 edge, 2D 요소는 삼각형 (M, 3), 3D 요소는 사면체 (M, 4)다.

    절연체 영역의 NetDoping·Donors·Acceptors는 0 배열이다(D-12). 원통 소자는 NodeVolume·EdgeCouple 키에 실제 쓴 원통 값
    (Pappus 노드 부피·CylindricalEdgeCouple, cylindrical.md 식 2·3)을 넣는다. 0이 아닌 conc 전하 상자가 있는 절연체 영역은
    노드 고정 전하 농도 ``FixedCharge``(fixed_charge.md 식 3)를 더한다(없으면 키 없음).
    """
    dimension = _dimension(ds, info)
    if info.coordinates == "cylindrical":
        node_volume, edge_couple = cylindrical.NODE_VOLUME, cylindrical.EDGE_COUPLE
    else:
        node_volume, edge_couple = "NodeVolume", "EdgeCouple"
    regions = {}
    for name in info.regions:
        ds.edge_from_node_model(device=info.device, region=name, node_model="node_index")
        edges = np.column_stack(
            [_edge(ds, info, name, "node_index@n0"), _edge(ds, info, name, "node_index@n1")]
        ).astype(np.int64)
        if dimension == 1:
            coords = _node(ds, info, name, "x")[:, None]
            elements = edges
        else:
            axes = ("x", "y", "z")[:dimension]
            coords = np.column_stack([_node(ds, info, name, axis) for axis in axes])
            elements = np.asarray(ds.get_element_node_list(device=info.device, region=name), dtype=np.int64)
        data = {
            "coords": coords,
            "edges": edges,
            "elements": elements,
            "NodeVolume": _node(ds, info, name, node_volume),
            "EdgeCouple": _edge(ds, info, name, edge_couple),
            "EdgeLength": _edge(ds, info, name, "EdgeLength"),
        }
        semiconductor = name in info.semiconductors
        for key in _STATIC:
            data[key] = _node(ds, info, name, key) if semiconductor else np.zeros(len(coords))
        if name in info.fixed_charge_regions:
            data[poisson.FIXED_CHARGE] = _node(ds, info, name, poisson.FIXED_CHARGE)
        regions[name] = data
    nodes = {}
    for contact in info.contacts:
        region = info.contact_regions[contact]
        elements = ds.get_element_node_list(device=info.device, region=region, contact=contact)
        # 전극 요소(2D 선분, 3D 삼각형)는 노드가 이웃 요소와 겹친다: 처음 나온 순서로 한 번씩만 센다.
        unique = dict.fromkeys(n for element in elements for n in element)
        nodes[contact] = {region: np.array(list(unique), dtype=np.int64)}
    return regions, nodes


def fields(ds: types.ModuleType, info: DeviceInfo) -> dict[str, dict[str, np.ndarray]]:
    """지금 풀린 점의 필드: {영역: {양 이름: 배열}}. 그 영역에 있는 양만(절연체는 보통 Potential·ElectricField)."""
    out = {}
    for region in info.regions:
        node_models = set(ds.get_node_model_list(device=info.device, region=region))
        edge_models = set(ds.get_edge_model_list(device=info.device, region=region))
        values = {name: _node(ds, info, region, name) for name in NODE_FIELDS if name in node_models}
        values.update({name: _edge(ds, info, region, name) for name in EDGE_FIELDS if name in edge_models})
        out[region] = values
    return out


def currents(ds: types.ModuleType, info: DeviceInfo) -> dict[str, tuple[float, float, float]]:
    """전극별 (In, Ip, I) = (전자, 정공, 합). ``get_contact_current``, 전극 → 소자 방향이 +, 1D A/cm^2, 2D A/cm, 3D A.

    type oxide 전극은 DC에서 캐리어 방정식이 없어 전류가 정의상 0이다(D-8).
    """
    out = {}
    for contact in info.contacts:
        if info.contact_types[contact] == "oxide":
            out[contact] = (0.0, 0.0, 0.0)
            continue
        i_n, i_p = contacts.contact_current(ds, info.device, contact)
        out[contact] = (i_n, i_p, i_n + i_p)
    return out


def _solution_names(ds: types.ModuleType, info: DeviceInfo, region: str) -> list[str]:
    """영역에 지금 있는 해 이름. 절연체는 Potential만, 전위만 푸는 단계의 반도체도 Potential만(DG를 켜면 Le도) 있다."""
    models = set(ds.get_node_model_list(device=info.device, region=region))
    return [name for name in (*SOLUTIONS, *MODEL_SOLUTIONS) if name in models]


def solution_values(ds: types.ModuleType, info: DeviceInfo) -> dict[str, dict[str, np.ndarray]]:
    """지금의 해를 {영역: {이름: 배열}}로 보관한다(영역에 있는 이름만: 절연체·전위만 푸는 단계는 Potential만)."""
    return {
        region: {name: _node(ds, info, region, name) for name in _solution_names(ds, info, region)}
        for region in info.regions
    }


def solution_finite(ds: types.ModuleType, info: DeviceInfo) -> bool:
    """영역에 있는 해(``solution_values``와 같은 이름)가 모두 유한한가. DEVSIM은 발산해 NaN이 된 해도 converged로 돌려준다(B-11)."""
    return all(
        bool(np.isfinite(_node(ds, info, region, name)).all())
        for region in info.regions
        for name in _solution_names(ds, info, region)
    )


def restore_solution(ds: types.ModuleType, info: DeviceInfo, values: dict[str, dict[str, np.ndarray]]) -> None:
    """보관한 해를 노드 해로 되돌린다."""
    for region, arrays in values.items():
        for name, array in arrays.items():
            ds.set_node_values(device=info.device, region=region, name=name, values=array.tolist())


def dc_solve(
    ds: types.ModuleType, *, absolute_error: float, relative_error: float, maximum_iterations: int
) -> SolveOutcome:
    """DC solve 한 번. 수렴하지 않아도 예외 없이 돌려주고 해는 직전 값으로 남는다(info=True)."""
    info = ds.solve(
        type="dc",
        absolute_error=absolute_error,
        relative_error=relative_error,
        maximum_iterations=maximum_iterations,
        info=True,
    )
    iterations = info["iterations"]
    errors = []
    if iterations:
        for device in iterations[-1]["devices"]:
            for region in device["regions"]:
                for equation in region["equations"]:
                    errors.append(
                        (region["name"], equation["name"], equation["absolute_error"], equation["relative_error"])
                    )
    return SolveOutcome(bool(info["converged"]), len(iterations), tuple(errors))
