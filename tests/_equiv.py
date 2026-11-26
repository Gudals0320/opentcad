"""O/N 등가 시험 도구: DEVSIM 원본 함수(O)와 opentcad.physics의 옮긴 함수(N)가 만든 소자 상태를 비교한다.

같은 메쉬에서 소자 둘(기본 이름 "o", "n")을 만들고, 같은 선행 상태(`seed`)를 깐 뒤 O에는 원본을 N에는 옮긴 함수를
부르고 `snapshot`끼리 `assert_same`으로 비트 단위로 비교한다.

이 파일은 모듈 수준에서 devsim도 devsim.python_packages도 import하지 않는다(`seed` 안에서만 원본 파라미터 함수를 부른다).
할 일 11의 N 하위 프로세스가 `snapshot`만 쓰고 "N은 python_packages를 부르지 않는다" 단언을 통과해야 하기 때문이다.
"""

from __future__ import annotations

from types import ModuleType

import numpy as np

UM = 1e-4  # cm

# `seed`가 깔아 두는 해 변수. 소자마다 같은 값이 들어간다.
SOLUTIONS = ("Potential", "Electrons", "Holes")

V_T_SEED = 0.0258872  # V. seed의 Electrons가 Potential에서 계산될 때 쓰는 열전압(비교용 임의 값, 물리값 아님)


def _finalize(ds: ModuleType, mesh: str, names: tuple[str, ...]) -> None:
    ds.finalize_mesh(mesh=mesh)
    for name in names:
        ds.create_device(mesh=mesh, device=name)


def devices_1d(ds: ModuleType, names: tuple[str, ...] = ("o", "n")) -> None:
    """1D Si 영역 `r` 하나(0 ~ 1e-4 cm), 접촉 `a`(왼쪽)·`b`(오른쪽). 같은 메쉬로 소자를 names만큼 만든다."""
    mesh = "eq1"
    ds.create_1d_mesh(mesh=mesh)
    ds.add_1d_mesh_line(mesh=mesh, pos=0, ps=1e-6, tag="l")
    ds.add_1d_mesh_line(mesh=mesh, pos=0.5e-4, ps=1e-7, tag="m")
    ds.add_1d_mesh_line(mesh=mesh, pos=1e-4, ps=1e-6, tag="r")
    ds.add_1d_contact(mesh=mesh, name="a", tag="l", material="metal")
    ds.add_1d_contact(mesh=mesh, name="b", tag="r", material="metal")
    ds.add_1d_region(mesh=mesh, material="Si", region="r", tag1="l", tag2="r")
    _finalize(ds, mesh, names)


def devices_1d_two_regions(ds: ModuleType, names: tuple[str, ...] = ("o", "n")) -> None:
    """1D 영역 `r0`(0 ~ 0.5e-4), `r1`(0.5e-4 ~ 1e-4)와 둘 사이 계면 `i`, 접촉 `a`(r0 끝)·`b`(r1 끝)."""
    mesh = "eq1two"
    ds.create_1d_mesh(mesh=mesh)
    ds.add_1d_mesh_line(mesh=mesh, pos=0, ps=1e-6, tag="l")
    ds.add_1d_mesh_line(mesh=mesh, pos=0.5e-4, ps=1e-7, tag="m")
    ds.add_1d_mesh_line(mesh=mesh, pos=1e-4, ps=1e-6, tag="r")
    ds.add_1d_contact(mesh=mesh, name="a", tag="l", material="metal")
    ds.add_1d_contact(mesh=mesh, name="b", tag="r", material="metal")
    ds.add_1d_region(mesh=mesh, material="Si", region="r0", tag1="l", tag2="m")
    ds.add_1d_region(mesh=mesh, material="Si", region="r1", tag1="m", tag2="r")
    ds.add_1d_interface(mesh=mesh, name="i", tag="m")
    _finalize(ds, mesh, names)


def devices_2d(ds: ModuleType, names: tuple[str, ...] = ("o", "n")) -> None:
    """2D Si 영역 `r`(x 0 ~ 1e-5, y 0 ~ 1e-5 cm)와 접촉 `a`(x = 0)·`b`(x = 1e-5).

    diode_common.Create2DMesh의 꼴을 줄인 것이다. 메쉬 바깥 경계에는 전극이 만들어지지 않아
    접촉 옆에 얇은 공기 영역(`air1`, `air2`)을 둔다.
    """
    mesh = "eq2"
    ds.create_2d_mesh(mesh=mesh)
    ds.add_2d_mesh_line(mesh=mesh, dir="x", pos=-1e-8, ps=1e-8)
    ds.add_2d_mesh_line(mesh=mesh, dir="x", pos=0, ps=1e-6)
    ds.add_2d_mesh_line(mesh=mesh, dir="x", pos=1e-5, ps=1e-6)
    ds.add_2d_mesh_line(mesh=mesh, dir="x", pos=1.001e-5, ps=1e-8)
    ds.add_2d_mesh_line(mesh=mesh, dir="y", pos=0, ps=1e-6)
    ds.add_2d_mesh_line(mesh=mesh, dir="y", pos=1e-5, ps=1e-6)
    ds.add_2d_region(mesh=mesh, material="Si", region="r")
    ds.add_2d_region(mesh=mesh, material="Si", region="air1", xl=-1e-8, xh=0)
    ds.add_2d_region(mesh=mesh, material="Si", region="air2", xl=1e-5, xh=1.001e-5)
    ds.add_2d_contact(mesh=mesh, name="a", material="metal", region="r", xl=0, xh=0, bloat=1e-10)
    ds.add_2d_contact(mesh=mesh, name="b", material="metal", region="r", xl=1e-5, xh=1e-5, bloat=1e-10)
    _finalize(ds, mesh, names)


def seed(
    ds: ModuleType,
    device: str,
    region: str,
    solutions: tuple[str, ...] = SOLUTIONS,
    *,
    oxide: bool = False,
) -> None:
    """한 영역에 결정적인 선행 상태를 깐다. 같은 호출을 두 소자에 하면 같은 배열이 들어간다.

    원본 `SetSiliconParameters(device, region, 300)`, 노드 해 Donors·Acceptors(영역 가운데보다 왼쪽이 Acceptors 1e17,
    나머지는 Donors 1e17)와 NetDoping = Donors - Acceptors, 그리고 `solutions`의 해 변수마다 node_solution과
    edge_from_node_model, 값은 Potential = 0.4*tanh((x - x_mid)/2e-6), Electrons = 1e10*exp(Potential/0.0258872),
    Holes = 1e20/Electrons. `oxide`면 SetSiliconParameters 대신 SetOxideParameters를 부르고 Donors·Acceptors는 깔지 않는다.
    """
    from devsim.python_packages import simple_physics

    x = np.asarray(ds.get_node_model_values(device=device, region=region, name="x"))
    x_mid = 0.5 * (x.min() + x.max())
    left = x < x_mid
    if oxide:
        simple_physics.SetOxideParameters(device, region, 300)
    else:
        simple_physics.SetSiliconParameters(device, region, 300)
        for name, values in (
            ("Acceptors", np.where(left, 1e17, 0.0)),
            ("Donors", np.where(left, 0.0, 1e17)),
        ):
            ds.node_solution(device=device, region=region, name=name)
            ds.set_node_values(device=device, region=region, name=name, values=values.tolist())
        ds.node_model(device=device, region=region, name="NetDoping", equation="Donors - Acceptors")

    potential = 0.4 * np.tanh((x - x_mid) / 2e-6)
    electrons = 1e10 * np.exp(potential / V_T_SEED)
    values_by_name = {"Potential": potential, "Electrons": electrons, "Holes": 1e20 / electrons}
    for name in solutions:
        ds.node_solution(device=device, region=region, name=name)
        ds.edge_from_node_model(device=device, region=region, node_model=name)
        ds.set_node_values(device=device, region=region, name=name, values=values_by_name[name].tolist())


def _without_device(command: dict) -> dict:
    return {k: v for k, v in command.items() if k != "device"}


def snapshot(ds: ModuleType, device: str) -> dict[str, object]:
    """소자의 모든 DEVSIM 상태를 "종류/이름" 키의 dict로 모은다.

    영역마다: 파라미터 값(Python에서 계산된 V_t·Permittivity까지), 노드·edge·(2D면) 요소 모델의 이름과 값,
    방정식과 그 명령 인자. 접촉마다: 접촉 방정식과 명령 인자. 계면마다: 계면 모델의 값, 계면 방정식과 명령 인자.
    장치 전역 파라미터도 든다. 명령 인자 dict에서 소자 이름("device" 키)은 뺀다.
    """
    out: dict[str, object] = {}
    for name in ds.get_parameter_list(device=device):
        out[f"device/param/{name}"] = ds.get_parameter(device=device, name=name)

    is_2d = ds.get_dimension(device=device) == 2
    for region in ds.get_region_list(device=device):
        for name in ds.get_parameter_list(device=device, region=region):
            out[f"region/{region}/param/{name}"] = ds.get_parameter(device=device, region=region, name=name)
        for name in ds.get_node_model_list(device=device, region=region):
            out[f"region/{region}/node/{name}"] = np.asarray(
                ds.get_node_model_values(device=device, region=region, name=name)
            )
        for name in ds.get_edge_model_list(device=device, region=region):
            out[f"region/{region}/edge/{name}"] = np.asarray(
                ds.get_edge_model_values(device=device, region=region, name=name)
            )
        if is_2d:
            for name in ds.get_element_model_list(device=device, region=region):
                out[f"region/{region}/element/{name}"] = np.asarray(
                    ds.get_element_model_values(device=device, region=region, name=name)
                )
        for name in ds.get_equation_list(device=device, region=region):
            out[f"region/{region}/equation/{name}"] = _without_device(
                ds.get_equation_command(device=device, region=region, name=name)
            )

    for contact in ds.get_contact_list(device=device):
        for name in ds.get_contact_equation_list(device=device, contact=contact):
            out[f"contact/{contact}/equation/{name}"] = _without_device(
                ds.get_contact_equation_command(device=device, contact=contact, name=name)
            )

    for interface in ds.get_interface_list(device=device):
        for name in ds.get_interface_model_list(device=device, interface=interface):
            out[f"interface/{interface}/model/{name}"] = np.asarray(
                ds.get_interface_model_values(device=device, interface=interface, name=name)
            )
        for name in ds.get_interface_equation_list(device=device, interface=interface):
            out[f"interface/{interface}/equation/{name}"] = _without_device(
                ds.get_interface_equation_command(device=device, interface=interface, name=name)
            )
    return out


def _equal(a: object, b: object) -> bool:
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return np.array_equal(np.asarray(a), np.asarray(b), equal_nan=True)
    return a == b


def _max_abs_difference(a: object, b: object) -> str:
    if isinstance(a, np.ndarray) and isinstance(b, np.ndarray) and a.shape == b.shape:
        return f"max|차| = {np.max(np.abs(a - b)):.3e}"
    if isinstance(a, np.ndarray) and isinstance(b, np.ndarray):
        return f"모양이 다르다 {a.shape} 대 {b.shape}"
    return f"{a!r} 대 {b!r}"


def assert_same(a: dict[str, object], b: dict[str, object]) -> None:
    """두 스냅샷의 키 집합이 같고 값이 비트 단위로 같다. 다르면 AssertionError에 다른 키와 최대 절대차를 적는다."""
    only_a = sorted(a.keys() - b.keys())
    only_b = sorted(b.keys() - a.keys())
    different = {k: _max_abs_difference(a[k], b[k]) for k in sorted(a.keys() & b.keys()) if not _equal(a[k], b[k])}
    if only_a or only_b or different:
        lines = [f"O/N 스냅샷이 다르다(키 {len(a)}개 대 {len(b)}개)"]
        lines += [f"  O에만 있음: {k}" for k in only_a]
        lines += [f"  N에만 있음: {k}" for k in only_b]
        lines += [f"  값이 다름: {k}: {d}" for k, d in different.items()]
        raise AssertionError("\n".join(lines))


def assert_same_devices(ds: ModuleType, o: str = "o", n: str = "n") -> None:
    """소자 o와 n의 스냅샷이 비트 단위로 같다(`assert_same(snapshot(ds, o), snapshot(ds, n))`)."""
    assert_same(snapshot(ds, o), snapshot(ds, n))
