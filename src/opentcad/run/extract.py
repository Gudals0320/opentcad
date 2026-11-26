"""DEVSIM에서 값을 꺼내 numpy·파이썬 값으로 바꾼다(메쉬, 점별 필드, 전극 전류, solve 기록).

DEVSIM 내장 값을 읽을 뿐이다. 노드·edge 모델과 방정식은 만들지 않는다. 단, edge 연결을 얻으려고
``edge_from_node_model``로 내장 ``node_index``를 edge 쪽으로 펼친다(``tests/libs/test_devsim_extract.py``와 같은
방법이며 물리 모델이 아니다).
"""

from __future__ import annotations

import types

import numpy as np

from opentcad.physics import devsim_simple
from opentcad.results.writer import EDGE_FIELDS, NODE_FIELDS
from opentcad.run.device import DeviceInfo
from opentcad.run.sweep import SolveOutcome

# 열평형 해(전위·전자·정공). 되돌릴 때 이 노드 해를 다시 넣는다.
SOLUTIONS = ("Potential", "Electrons", "Holes")


def _node(ds: types.ModuleType, info: DeviceInfo, name: str) -> np.ndarray:
    return np.asarray(ds.get_node_model_values(device=info.device, region=info.region, name=name), dtype=np.float64)


def _edge(ds: types.ModuleType, info: DeviceInfo, name: str) -> np.ndarray:
    return np.asarray(ds.get_edge_model_values(device=info.device, region=info.region, name=name), dtype=np.float64)


def mesh_arrays(
    ds: types.ModuleType, info: DeviceInfo
) -> tuple[dict[str, dict[str, np.ndarray]], dict[str, dict[str, np.ndarray]]]:
    """``RunWriter.write_mesh``에 줄 (영역별 배열, 전극별 노드 번호). 1D 요소는 edge와 같다."""
    ds.edge_from_node_model(device=info.device, region=info.region, node_model="node_index")
    edges = np.column_stack([_edge(ds, info, "node_index@n0"), _edge(ds, info, "node_index@n1")]).astype(np.int64)
    region = {
        "coords": _node(ds, info, "x")[:, None],
        "edges": edges,
        "elements": edges,
        "NodeVolume": _node(ds, info, "NodeVolume"),
        "EdgeCouple": _edge(ds, info, "EdgeCouple"),
        "EdgeLength": _edge(ds, info, "EdgeLength"),
        "NetDoping": _node(ds, info, "NetDoping"),
        "Donors": _node(ds, info, "Donors"),
        "Acceptors": _node(ds, info, "Acceptors"),
    }
    contacts = {}
    for contact in info.contacts:
        elements = ds.get_element_node_list(device=info.device, region=info.region, contact=contact)
        contacts[contact] = {info.region: np.array([n for element in elements for n in element], dtype=np.int64)}
    return {info.region: region}, contacts


def fields(ds: types.ModuleType, info: DeviceInfo) -> dict[str, dict[str, np.ndarray]]:
    """지금 풀린 점의 필드: {영역: {양 이름: 배열}}(노드 양 4개, edge 양 3개)."""
    values = {name: _node(ds, info, name) for name in NODE_FIELDS}
    values.update({name: _edge(ds, info, name) for name in EDGE_FIELDS})
    return {info.region: values}


def currents(ds: types.ModuleType, info: DeviceInfo) -> dict[str, tuple[float, float, float]]:
    """전극별 (In, Ip, I) = (전자, 정공, 합). ``get_contact_current``, 전극 → 소자 방향이 +, A/cm^2."""
    out = {}
    for contact in info.contacts:
        i_n, i_p = devsim_simple.contact_current(ds, info.device, contact)
        out[contact] = (i_n, i_p, i_n + i_p)
    return out


def solution_values(ds: types.ModuleType, info: DeviceInfo) -> dict[str, np.ndarray]:
    """열평형 해를 배열로 보관한다."""
    return {name: _node(ds, info, name) for name in SOLUTIONS}


def restore_solution(ds: types.ModuleType, info: DeviceInfo, values: dict[str, np.ndarray]) -> None:
    """보관한 해를 노드 해로 되돌린다."""
    for name, array in values.items():
        ds.set_node_values(device=info.device, region=info.region, name=name, values=array.tolist())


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
