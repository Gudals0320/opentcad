"""tests/libs 시험이 같이 쓰는 DEVSIM 소자 조립 도구.

opentcad 기능 코드가 아니라, 라이브러리 능력을 확인하려고 DEVSIM API와
DEVSIM 2.12.0 ``python_packages``(simple_physics, model_create)를 직접 부르는 최소 조립이다.
devsim 모듈은 호출하는 쪽이 ``opentcad.engine.load_devsim()``으로 불러와 넘긴다.
단위는 DEVSIM 관례(cm, s, V, K).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

UM = 1e-4  # cm
NM = 1e-7  # cm

# DEVSIM 예제(examples/diode/diode_1d.py)가 쓰는 수렴 조건.
POTENTIAL_TOL = {"absolute_error": 1.0, "relative_error": 1e-10, "maximum_iterations": 30}
DD_TOL = {"absolute_error": 1e10, "relative_error": 1e-10, "maximum_iterations": 30}

ECE = "ElectronContinuityEquation"
HCE = "HoleContinuityEquation"
PE = "PotentialEquation"


@dataclass
class Dev:
    """조립한 소자의 이름들."""

    device: str
    silicon: list[str]
    oxide: list[str] = field(default_factory=list)
    contacts: dict[str, str] = field(default_factory=dict)  # 전극 → 붙은 영역
    interfaces: list[str] = field(default_factory=list)
    # SetSiliconParameters 뒤에 덮어쓸 실리콘 파라미터(이름 → 값).
    silicon_params: dict[str, float] = field(default_factory=dict)


def sp():
    from devsim.python_packages import simple_physics

    return simple_physics


def set_doping(ds, device: str, region: str, donors, acceptors) -> None:
    """노드별 Donors·Acceptors 값을 넣고 NetDoping = Donors - Acceptors를 만든다."""
    from devsim.python_packages.model_create import CreateNodeModel

    for name, values in (("Donors", donors), ("Acceptors", acceptors)):
        ds.node_solution(device=device, region=region, name=name)
        ds.set_node_values(device=device, region=region, name=name, values=[float(v) for v in values])
    CreateNodeModel(device, region, "NetDoping", "Donors - Acceptors")


def node_array(ds, device: str, region: str, name: str) -> np.ndarray:
    return np.asarray(ds.get_node_model_values(device=device, region=region, name=name))


def setup_potential(ds, dev: Dev) -> None:
    """전위만 푸는 방정식(실리콘·산화막)과 전극·계면 조건을 만든다. 모든 전극 바이어스는 0 V."""
    s = sp()
    for r in dev.silicon:
        s.SetSiliconParameters(dev.device, r, 300.0)
        for name, value in dev.silicon_params.items():
            ds.set_parameter(device=dev.device, region=r, name=name, value=value)
        s.CreateSiliconPotentialOnly(dev.device, r)
    for r in dev.oxide:
        s.SetOxideParameters(dev.device, r, 300.0)
        s.CreateOxidePotentialOnly(dev.device, r, "log_damp")
    for c, r in dev.contacts.items():
        ds.set_parameter(device=dev.device, name=s.GetContactBiasName(c), value=0.0)
        if r in dev.oxide:
            s.CreateOxideContact(dev.device, r, c)
        else:
            s.CreateSiliconPotentialOnlyContact(dev.device, r, c)
    for i in dev.interfaces:
        s.CreateSiliconOxideInterface(dev.device, i)


def setup_drift_diffusion(ds, dev: Dev) -> None:
    """실리콘 영역에 전자·정공 연속 방정식을 더한다(초기값은 전위만 푼 해의 진성 농도)."""
    from devsim.python_packages.model_create import CreateSolution

    s = sp()
    for r in dev.silicon:
        CreateSolution(dev.device, r, "Electrons")
        CreateSolution(dev.device, r, "Holes")
        ds.set_node_values(device=dev.device, region=r, name="Electrons", init_from="IntrinsicElectrons")
        ds.set_node_values(device=dev.device, region=r, name="Holes", init_from="IntrinsicHoles")
        s.CreateSiliconDriftDiffusion(dev.device, r)
    for c, r in dev.contacts.items():
        if r in dev.silicon:
            s.CreateSiliconDriftDiffusionAtContact(dev.device, r, c)


def solve_dc(ds, tol: dict) -> dict:
    return ds.solve(type="dc", info=True, **tol)


def equilibrium(ds, dev: Dev, potential_tol: dict = POTENTIAL_TOL, dd_tol: dict = DD_TOL) -> tuple[dict, dict]:
    """전위만 → 드리프트-확산 순서로 열평형을 푼다. 두 solve의 info를 돌려준다."""
    setup_potential(ds, dev)
    info_p = solve_dc(ds, potential_tol)
    assert info_p["converged"], "전위만 푼 열평형이 수렴하지 않았다"
    setup_drift_diffusion(ds, dev)
    info_dd = solve_dc(ds, dd_tol)
    assert info_dd["converged"], "드리프트-확산 열평형이 수렴하지 않았다"
    return info_p, info_dd


def set_bias(ds, dev: Dev, contact: str, value: float) -> None:
    ds.set_parameter(device=dev.device, name=sp().GetContactBiasName(contact), value=value)


def contact_currents(ds, dev: Dev, contact: str) -> tuple[float, float]:
    """(전자 전류, 정공 전류). 1D는 A/cm^2, 2D는 A/cm, 3D는 A."""
    i_n = ds.get_contact_current(device=dev.device, contact=contact, equation=ECE)
    i_p = ds.get_contact_current(device=dev.device, contact=contact, equation=HCE)
    return i_n, i_p


def final_errors(info: dict) -> dict[tuple[str, str], tuple[float, float]]:
    """마지막 Newton 반복의 (영역, 방정식) → (absolute_error, relative_error)."""
    last = info["iterations"][-1]
    out = {}
    for d in last["devices"]:
        for r in d["regions"]:
            for e in r["equations"]:
                out[(r["name"], e["name"])] = (e["absolute_error"], e["relative_error"])
    return out


# ---------------------------------------------------------------------------
# 1D pn 다이오드: examples/diode1d.yaml과 같은 소자(1 um, 접합 0.5 um, 양쪽 1e17 cm^-3).


def diode_1d(ds, *, device: str = "diode1d", na: float = 1e17, nd: float = 1e17, tau: float = 1e-7) -> Dev:
    mesh = f"{device}_mesh"
    ds.create_1d_mesh(mesh=mesh)
    ds.add_1d_mesh_line(mesh=mesh, pos=0.0, ps=10 * NM, tag="left")
    ds.add_1d_mesh_line(mesh=mesh, pos=0.5 * UM, ps=1 * NM, tag="junction")
    ds.add_1d_mesh_line(mesh=mesh, pos=1.0 * UM, ps=10 * NM, tag="right")
    ds.add_1d_contact(mesh=mesh, name="anode", tag="left", material="metal")
    ds.add_1d_contact(mesh=mesh, name="cathode", tag="right", material="metal")
    ds.add_1d_region(mesh=mesh, material="Si", region="si", tag1="left", tag2="right")
    ds.finalize_mesh(mesh=mesh)
    ds.create_device(mesh=mesh, device=device)
    x = node_array(ds, device, "si", "x")
    # 반열린 구간: 접합 노드(0.5 um)는 donor만 받는다.
    set_doping(ds, device, "si", np.where(x >= 0.5 * UM, nd, 0.0), np.where(x < 0.5 * UM, na, 0.0))
    return Dev(
        device=device,
        silicon=["si"],
        contacts={"anode": "si", "cathode": "si"},
        silicon_params={"taun": tau, "taup": tau},
    )


# ---------------------------------------------------------------------------
# 2D MOS: create_2d_mesh 직사각 격자, 실리콘 + 게이트 산화막, 계면, 전극 4개.

MOS2D = {
    "L": 1.0 * UM,  # 실리콘 폭(x)
    "H": 0.5 * UM,  # 실리콘 두께(y, 아래로 +)
    "tox": 10 * NM,  # 산화막 두께(y < 0)
    "gate": (0.3 * UM, 0.7 * UM),  # 게이트·산화막 x 구간
    "sd": 0.25 * UM,  # 소스·드레인 n+ 폭
    "xj": 0.1 * UM,  # 소스·드레인 접합 깊이
    "na": 1e17,
    "nsd": 1e20,
}
MOS2D_AIR = 1 * NM  # 바깥을 두르는 공기 두께


def mos_2d(ds, *, device: str = "mos2d") -> Dev:
    p = MOS2D
    L, H, tox = p["L"], p["H"], p["tox"]
    g0, g1 = p["gate"]
    air = MOS2D_AIR
    mesh = f"{device}_mesh"
    ds.create_2d_mesh(mesh=mesh)
    x_lines = ((-air, air), (0.0, 20 * NM), (p["sd"], 10 * NM), (g0, 10 * NM), (g1, 10 * NM), (L - p["sd"], 10 * NM), (L, 20 * NM), (L + air, air))
    for pos, ps in x_lines:
        ds.add_2d_mesh_line(mesh=mesh, dir="x", pos=pos, ps=ps)
    y_lines = ((-tox - air, air, air), (-tox, 2 * NM, 2 * NM), (0.0, 1 * NM, 2 * NM), (p["xj"], 10 * NM, 10 * NM), (H, air, 50 * NM), (H + air, air, air))
    for pos, ps, ns in y_lines:
        ds.add_2d_mesh_line(mesh=mesh, dir="y", pos=pos, ps=ps, ns=ns)
    # 격자 전체를 먼저 공기로 채우고(물리 없음) 실리콘·산화막을 덮어쓴다(DEVSIM testing/mos_2d_create.py와 같은 방식).
    # 전극은 영역과 공기 사이의 선에 둔다. 격자 바깥 경계에 둔 전극은 노드를 거의 잡지 못한다(검증 보고 참조).
    ds.add_2d_region(mesh=mesh, material="Air", region="air")
    ds.add_2d_region(mesh=mesh, material="Si", region="silicon", xl=0.0, xh=L, yl=0.0, yh=H)
    ds.add_2d_region(mesh=mesh, material="Ox", region="oxide", xl=g0, xh=g1, yl=-tox, yh=0.0)
    ds.add_2d_contact(mesh=mesh, name="gate", region="oxide", material="metal", xl=g0, xh=g1, yl=-tox, yh=-tox)
    ds.add_2d_contact(mesh=mesh, name="source", region="silicon", material="metal", xl=-air, xh=p["sd"] * 0.8, yl=0.0, yh=0.0)
    ds.add_2d_contact(mesh=mesh, name="drain", region="silicon", material="metal", xl=L - p["sd"] * 0.8, xh=L + air, yl=0.0, yh=0.0)
    ds.add_2d_contact(mesh=mesh, name="body", region="silicon", material="metal", yl=H, yh=H)
    ds.add_2d_interface(mesh=mesh, name="si_ox", region0="silicon", region1="oxide")
    ds.finalize_mesh(mesh=mesh)
    ds.create_device(mesh=mesh, device=device)
    x = node_array(ds, device, "silicon", "x")
    y = node_array(ds, device, "silicon", "y")
    in_sd = ((x < p["sd"]) | (x > L - p["sd"])) & (y < p["xj"])
    set_doping(ds, device, "silicon", np.where(in_sd, p["nsd"], 0.0), np.full_like(x, p["na"]))
    return Dev(
        device=device,
        silicon=["silicon"],
        oxide=["oxide"],
        contacts={"gate": "oxide", "source": "silicon", "drain": "silicon", "body": "silicon"},
        interfaces=["si_ox"],
    )


# 2D MOS 예제(testing/mos_2d.py)가 쓰는 수렴 조건.
MOS_POTENTIAL_TOL = {"absolute_error": 1e-13, "relative_error": 1e-12, "maximum_iterations": 30}
MOS_DD_TOL = {"absolute_error": 1e30, "relative_error": 1e-10, "maximum_iterations": 30}
