"""DEVSIM 식을 만드는 유일한 곳: simple_physics 얇은 물리 층.

출처: DEVSIM 2.12.0 ``python_packages/simple_physics.py``, ``simple_dd.py``,
``model_create.py``(Apache-2.0)의 함수를 *부르기만* 한다. 원본을 복사하거나 고쳐 쓰지 않는다.
만들어지는 식과 파라미터 출처는 ``simple_physics.md``(이하 "노트")에 있고, 아래 주석의 (식 N)은
노트의 식 번호다.

규약:
- 모든 함수는 첫 인자로 ``ds``(``opentcad.engine.load_devsim()`` 결과)를 받는다.
- ``devsim.python_packages``는 ``load_devsim()`` 뒤에야 import할 수 있으므로 함수 안에서 import한다.
- 파라미터는 DEVSIM 이름 → 값 ``dict[str, float]``로 받는다(``opentcad.physics.params``를 import하지 않는다).
- 단위는 DEVSIM 관례(cm, s, V, K). 바이어스는 전극마다 전역 파라미터 ``<전극>_bias``다.
"""

from __future__ import annotations

import types
from collections.abc import Iterable, Sequence

ELECTRON_CONTINUITY = "ElectronContinuityEquation"
HOLE_CONTINUITY = "HoleContinuityEquation"


def bias_name(contact: str) -> str:
    """전극 바이어스를 담는 DEVSIM 전역 파라미터 이름(``<전극>_bias``)."""
    from devsim.python_packages.simple_physics import GetContactBiasName

    return GetContactBiasName(contact)


def set_silicon_parameters(
    ds: types.ModuleType, device: str, region: str, params: dict[str, float], temperature: float
) -> None:
    """실리콘 영역 파라미터를 DEVSIM 기본값으로 채운 뒤 ``params``로 전부 덮어쓴다(노트 §3).

    ``params`` 키: Permittivity, ElectronCharge, n_i, T, kT, V_t, mu_n, mu_p, n1, p1, taun, taup.
    ``SetSiliconParameters``의 V_t = k*T/q는 상수 ``k``·``q``로 계산되므로(노트 §3) 덮어쓰기가 값을 바꾸는 것은
    입력 파라미터 표가 다른 값을 줄 때뿐이다.
    """
    from devsim.python_packages.simple_physics import SetSiliconParameters

    SetSiliconParameters(device, region, temperature)
    for name, value in params.items():
        ds.set_parameter(device=device, region=region, name=name, value=float(value))


def set_doping(
    ds: types.ModuleType, device: str, region: str, donors: Iterable[float], acceptors: Iterable[float]
) -> None:
    """노드별 Donors·Acceptors 해를 넣고 ``NetDoping = Donors - Acceptors`` 노드 모델을 만든다(식 1의 N).

    노드 모델은 DEVSIM 안의 식이므로 ARCH 경계에 따라 이 층이 만든다.
    """
    from devsim.python_packages.model_create import CreateNodeModel

    for name, values in (("Donors", donors), ("Acceptors", acceptors)):
        ds.node_solution(device=device, region=region, name=name)
        ds.set_node_values(device=device, region=region, name=name, values=[float(v) for v in values])
    CreateNodeModel(device, region, "NetDoping", "Donors - Acceptors")


def setup_potential_only(ds: types.ModuleType, device: str, region: str, contacts: Sequence[str]) -> None:
    """전위만 푸는 Poisson 방정식(식 1)과 오믹 접촉 전위 조건(식 6)을 만든다. 모든 전극 바이어스는 0 V."""
    from devsim.python_packages.simple_physics import CreateSiliconPotentialOnly, CreateSiliconPotentialOnlyContact

    CreateSiliconPotentialOnly(device, region)
    for contact in contacts:
        set_bias(ds, device, contact, 0.0)
        CreateSiliconPotentialOnlyContact(device, region, contact)


def setup_drift_diffusion(ds: types.ModuleType, device: str, region: str, contacts: Sequence[str]) -> None:
    """전자·정공 연속 방정식(식 2–5)을 더하고 접촉에서 n·p를 평형값에 묶는다(식 7).

    n·p 초기값은 전위만 푼 해의 진성 농도 ``IntrinsicElectrons``·``IntrinsicHoles``다.
    호출 순서는 ``tests/libs/_cases.py``의 검증된 조립과 같다.
    """
    from devsim.python_packages.model_create import CreateSolution
    from devsim.python_packages.simple_physics import CreateSiliconDriftDiffusion, CreateSiliconDriftDiffusionAtContact

    CreateSolution(device, region, "Electrons")
    CreateSolution(device, region, "Holes")
    ds.set_node_values(device=device, region=region, name="Electrons", init_from="IntrinsicElectrons")
    ds.set_node_values(device=device, region=region, name="Holes", init_from="IntrinsicHoles")
    CreateSiliconDriftDiffusion(device, region)
    for contact in contacts:
        CreateSiliconDriftDiffusionAtContact(device, region, contact)


def set_bias(ds: types.ModuleType, device: str, contact: str, value: float) -> None:
    """전극 바이어스(V)를 설정한다."""
    ds.set_parameter(device=device, name=bias_name(contact), value=float(value))


def contact_current(ds: types.ModuleType, device: str, contact: str) -> tuple[float, float]:
    """전극 전류 (전자, 정공). 전극에서 소자 안으로 흘러드는 방향이 +, 1D 단위는 A/cm^2."""
    i_n = ds.get_contact_current(device=device, contact=contact, equation=ELECTRON_CONTINUITY)
    i_p = ds.get_contact_current(device=device, contact=contact, equation=HOLE_CONTINUITY)
    return i_n, i_p
