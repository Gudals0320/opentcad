"""충돌 이온화: van Overstraeten–de Man 이온화 계수 α(E∥J, 매끄러운 전류 방향 사영)로 전자·정공 연속 방정식에 쌍 생성항을 더한다.

출처: 문헌: R. van Overstraeten, H. de Man, Solid-State Electron. 13, 583-608 (1970) (이온화 계수 α = a exp(-b/F)).
연속 방정식에 생성항을 edge 부피로 적분하는 틀(EdgeNodeVolume, edge_node0·1_volume_model, edge_volume_model)은
devsim_density_gradient 58bc1bb dg_common.py: setup_edge_volume, setup_dg_equation, Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: DEVSIM 원본에 충돌 이온화가 없어 이 저장소가 새로 쓴 모듈이다. 3D(1/6)는 옮기지 않았고 함수가 ds를 첫 인자로 받으며
모듈 수준 devsim import가 없다. 이온화 계수 식과 S4-5 어림은 numpy만 쓰는 순수 함수다.
유도 노트: impact_ionization.md
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from pathlib import Path
from types import ModuleType
from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from opentcad.physics import models
from opentcad.physics.contacts import bias_name
from opentcad.physics.model_create import BUILTIN_EDGE_VOLUME, create_edge_model
from opentcad.physics.params import MATERIAL_CLASS, parse_overrides, resolve_material
from opentcad.results.extraction import fixed_bias_rows
from opentcad.results.reader import load_run
from opentcad.structure.geometry import mosfet_geometry

if TYPE_CHECKING:
    from opentcad.structure import Structure

NAME = models.IMPACT_IONIZATION
JUDGE_BIAS = 1.5  # S4-5 판정점 V_g = V_d (V)
EDGE_VOLUME = BUILTIN_EDGE_VOLUME  # 내장 이름을 같은 값(1/(2·dim))으로 다시 정의한다. density gradient와 함께 쓴다(식 4)
ACTIVE = "II_on"  # 모든 접촉이 0 V(열평형)이면 0, 아니면 1인 edge 모델(식 4)
GENERATION = "II_G"  # 전자 방정식의 edge 부피 모델(A/cm^3, 식 4)
GENERATION_HOLE = "II_G_p"  # 정공 방정식의 edge 부피 모델 = -II_G
_ENDS = ("n0", "n1")
_VARIABLES = ("Electrons", "Holes", "Potential")
_CARRIERS = (("n", "ElectronCurrent"), ("p", "HoleCurrent"))
# 구동력(식 3a–3c)의 수치 정규화 상수. 1 V/cm 바닥처럼 물리 파라미터가 아니다(문헌 출처 없음, 값과 근거는 노트 2절 (라)).
DRIVE_J0 = 1e-3  # 전류 방향 표시를 잇는 폭 j0 (A/cm^2, 식 3a)
DRIVE_W = 100.0  # max(0, x)를 잇는 폭 w (V/cm, 식 3c)
_J0_SQ = repr(DRIVE_J0**2)
_W_SQ = repr(DRIVE_W**2)


def _sign(model: str) -> str:
    """DEVSIM 식의 부호 함수. 내장 ``sign()``은 음수에도 1을 돌려줘(2.12 실측) 쓰지 않고 ifelse로 쓴다."""
    return f"ifelse({model} < 0, -1, 1)"


def _create_drive(ds: ModuleType, device: str, region: str, carrier: str, current: str) -> None:
    """구동력 `II_F_<c>`(식 3a–3c)와 Potential·Electrons·Holes 양 끝 손 도함수(식 3d). DEVSIM 2.12 식에 sqrt가 없어 pow(·, 0.5)를 쓴다."""
    s, x, force = f"II_s_{carrier}", f"II_x_{carrier}", f"II_F_{carrier}"
    create_edge_model(ds, device, region, s, f"pow({current}*{current} + {_J0_SQ}, 0.5)")  # (식 3a)
    create_edge_model(ds, device, region, f"II_a_{carrier}", f"{current}/{s}")  # dx/dE (식 3d)
    create_edge_model(ds, device, region, f"II_b_{carrier}", f"ElectricField*{_J0_SQ}/({s}*{s}*{s})")  # dx/dJ (식 3d)
    create_edge_model(ds, device, region, x, f"ElectricField*II_a_{carrier}")  # (식 3b)
    create_edge_model(ds, device, region, force, f"0.5*({x} + pow({x}*{x} + {_W_SQ}, 0.5)) + 1")  # (식 3c)
    create_edge_model(ds, device, region, f"II_dsm_{carrier}", f"0.5*(1 + {x}/pow({x}*{x} + {_W_SQ}, 0.5))")  # dF/dx (식 3d)
    for variable in _VARIABLES:
        for end in _ENDS:
            terms = [f"II_b_{carrier}*{current}:{variable}@{end}"]
            if variable == "Potential":
                terms.append(f"ElectricField:Potential@{end}*II_a_{carrier}")
            create_edge_model(ds, device, region, f"{force}:{variable}@{end}", f"II_dsm_{carrier}*({' + '.join(terms)})")  # (식 3d)


def _create_alpha(ds: ModuleType, device: str, region: str, carrier: str) -> None:
    """이온화 계수 `II_alpha_<c>`(식 2)와 dα/dF `II_dalpha_<c>`. 식을 펼치면 simplify가 끝나지 않아 손 도함수를 쓴다."""
    force = f"II_F_{carrier}"
    if carrier == "n":
        alpha = f"ii_an*exp(-ii_bn/{force})"  # (식 2)
        dalpha = f"II_alpha_n*ii_bn/{force}^2"
    else:
        alpha = (  # (식 2)
            f"ifelse({force} < ii_E0, ii_ap_lo*exp(-ii_bp_lo/{force}), ii_ap_hi*exp(-ii_bp_hi/{force}))"
        )
        dalpha = f"ifelse({force} < ii_E0, ii_bp_lo, ii_bp_hi)*II_alpha_p/{force}^2"
    create_edge_model(ds, device, region, f"II_alpha_{carrier}", alpha)
    create_edge_model(ds, device, region, f"II_dalpha_{carrier}", dalpha)


def create_impact_ionization(ds: ModuleType, device: str, region: str) -> None:
    """생성항 `II_G`(식 4)와 손 도함수를 만들고 전자·정공 연속 방정식을 edge_volume_model을 더한 꼴로 다시 정의한다.

    `ElectronCurrent`·`HoleCurrent`(켠 모델이 다시 정의했으면 그것)와 edge `ElectricField`, 연속 방정식의 `NCharge`·`PCharge`·
    `ElectronGeneration`·`HoleGeneration`이 영역에 먼저 있어야 한다. 1D·2D만 받는다.
    """
    coefficient = {1: "0.5", 2: "0.25"}[ds.get_dimension(device=device)]
    create_edge_model(ds, device, region, EDGE_VOLUME, f"{coefficient}*EdgeCouple*EdgeLength")  # dg_common.py setup_edge_volume
    for node in (0, 1):
        ds.set_parameter(device=device, region=region, name=f"edge_node{node}_volume_model", value=EDGE_VOLUME)

    for carrier, current in _CARRIERS:
        _create_drive(ds, device, region, carrier, current)
        _create_alpha(ds, device, region, carrier)

    biases = " + ".join(f"abs({bias_name(contact)})" for contact in ds.get_contact_list(device=device))
    create_edge_model(ds, device, region, ACTIVE, f"ifelse({biases} > 0, 1, 0)")  # (식 4) 열평형 보호
    generation = f"{ACTIVE}*(II_alpha_n*abs(ElectronCurrent) + II_alpha_p*abs(HoleCurrent))"  # (식 4)
    create_edge_model(ds, device, region, GENERATION, generation)
    create_edge_model(ds, device, region, GENERATION_HOLE, f"-{GENERATION}")
    for variable in _VARIABLES:
        for end in _ENDS:
            terms = []
            for carrier, current in _CARRIERS:
                terms.append(f"II_dalpha_{carrier}*II_F_{carrier}:{variable}@{end}*abs({current})")  # 구동력은 세 변수 모두에 기댄다(식 3d)
                terms.append(f"II_alpha_{carrier}*{_sign(current)}*{current}:{variable}@{end}")
            create_edge_model(ds, device, region, f"{GENERATION}:{variable}@{end}", f"{ACTIVE}*({' + '.join(terms)})")
            create_edge_model(ds, device, region, f"{GENERATION_HOLE}:{variable}@{end}", f"-{GENERATION}:{variable}@{end}")

    ds.equation(  # continuity.create_electron_equation과 같은 인자에 edge_volume_model만 더한다
        device=device, region=region, name="ElectronContinuityEquation", variable_name="Electrons",
        time_node_model="NCharge", edge_model="ElectronCurrent", variable_update="positive",
        node_model="ElectronGeneration", edge_volume_model=GENERATION,
    )
    ds.equation(  # continuity.create_hole_equation과 같은 인자에 edge_volume_model만 더한다
        device=device, region=region, name="HoleContinuityEquation", variable_name="Holes",
        time_node_model="PCharge", edge_model="HoleCurrent", variable_update="positive",
        node_model="HoleGeneration", edge_volume_model=GENERATION_HOLE,
    )


# 순수 함수(devsim 없음): 이온화 계수, 구동력, S4-5 섭동 어림, Hu 진단 -----------------------------------------


def ionization_coefficients(field: np.ndarray | float, parameters: Mapping[str, float]) -> tuple[np.ndarray, np.ndarray]:
    """구동력 F(V/cm)에서 전자·정공 이온화 계수 α_n, α_p (1/cm) (식 2). ``parameters``는 ``ii_*`` 값이다."""
    field = np.asarray(field, dtype=float)
    alpha_n = parameters["ii_an"] * np.exp(-parameters["ii_bn"] / field)
    low = field < parameters["ii_E0"]
    a = np.where(low, parameters["ii_ap_lo"], parameters["ii_ap_hi"])
    b = np.where(low, parameters["ii_bp_lo"], parameters["ii_bp_hi"])
    return alpha_n, a * np.exp(-b / field)


def drive_field(e_field: np.ndarray, current: np.ndarray) -> np.ndarray:
    """전류 방향 전계 구동력(식 3a–3c): max(0, E J/|J|)의 매끄러운 꼴에 1 V/cm. 켠 실행의 `II_F_<c>`와 같은 식·상수다."""
    e_field, current = np.asarray(e_field, dtype=float), np.asarray(current, dtype=float)
    projected = e_field * current / np.sqrt(current * current + DRIVE_J0**2)  # (식 3a, 3b)
    return 0.5 * (projected + np.sqrt(projected * projected + DRIVE_W**2)) + 1.0  # (식 3c)


def body_current_from_edges(
    e_field: np.ndarray, j_n: np.ndarray, j_p: np.ndarray, edge_volume: np.ndarray, parameters: Mapping[str, float]
) -> float:
    """섭동 어림 I_b,est = Σ_e (α_n |J_n| + α_p |J_p|)·2 V_e (식 5), A/cm.

    ``e_field``·``j_n``·``j_p``는 edge 값(V/cm, A/cm²), ``edge_volume``은 edge가 한 노드에 주는 EdgeNodeVolume(cm²)이다.
    """
    alpha_n = ionization_coefficients(drive_field(e_field, j_n), parameters)[0]
    alpha_p = ionization_coefficients(drive_field(e_field, j_p), parameters)[1]
    return float(np.sum((alpha_n * np.abs(j_n) + alpha_p * np.abs(j_p)) * 2.0 * np.asarray(edge_volume, dtype=float)))


class BodyCurrentEstimate(NamedTuple):
    body: float  # I_b,est (A/cm)
    drain: float  # 같은 점의 끈 자식 I_d (A/cm), ib_rel의 분모


def estimate_body_current(
    off_run_dir: str | Path, solve: str, parameters: Mapping[str, float], *, v_g: float = JUDGE_BIAS, v_d: float = JUDGE_BIAS
) -> BodyCurrentEstimate:
    """끈 자식 폴더의 스윕 ``solve``에서 V_g = ``v_g``, V_d = ``v_d``인 점(번호가 가장 작은 행)의 필드로 섭동 어림을 계산한다(식 5).

    반도체 영역의 edge `ElectricField`·`ElectronCurrent`·`HoleCurrent`와 mesh.npz의 `EdgeCouple`·`EdgeLength`를 읽는다.
    """
    run = load_run(off_run_dir)
    sweep = run.sweeps[solve]
    roles = run.device["roles"]
    rows = np.flatnonzero(fixed_bias_rows(sweep.columns, {roles["gate"]: v_g, roles["drain"]: v_d}))
    if rows.size == 0:
        raise ValueError(f"{solve}에 V_g = {v_g:g} V, V_d = {v_d:g} V인 점이 없다")
    row = int(rows[np.argmin(sweep.columns["point"][rows])])
    fields = run.fields(solve, int(sweep.columns["point"][row]))
    factor = {1: 0.5, 2: 0.25}[run.meta["dimension"]]
    body = 0.0
    for name, region in run.mesh.regions.items():
        if MATERIAL_CLASS.get(region.material) == "semiconductor":
            edge = fields.edge[name]
            volume = factor * region.edge_couple * region.edge_length  # (식 4) EdgeNodeVolume
            body += body_current_from_edges(edge["ElectricField"], edge["ElectronCurrent"], edge["HoleCurrent"], volume, parameters)
    return BodyCurrentEstimate(body, float(sweep.columns[f"I_{roles['drain']}"][row]))


def ii_parameters(structure: Structure) -> dict[str, float]:
    """구조의 반도체 재료에서 ``ii_*`` 파라미터 값(덮어쓰기 적용)을 모은다."""
    material = next(r.material for r in structure.regions if MATERIAL_CLASS.get(r.material) == "semiconductor")
    overrides = parse_overrides(structure.physics.params or {})[0].get(material)
    resolved = resolve_material(material, overrides, models=(NAME,))
    return {name: resolved[name].value for name in models.parameters(NAME, material)}


def hu_body_current_ratio(structure: Structure, v_th_lin: float) -> float:
    """진단 참고값: Hu 기판 전류 해석식 I_b/I_d (식 7). 판정이 아니다.

    L = 0.5 µm 같은 MOSFET 구조에서 V_g = V_d(= ``JUDGE_BIAS``), V_dsat = V_gt = V_g - ``v_th_lin``(V_d = 0.05 V의 V_th)로 계산한다.
    """
    geometry = mosfet_geometry(structure)
    parameters = ii_parameters(structure)
    eps = {}
    for role, material in (
        ("si", next(r.material for r in structure.regions if r.name == geometry.semiconductor_region)),
        ("ox", next(r.material for r in structure.regions if r.name == geometry.gate_region)),
    ):
        overrides = parse_overrides(structure.physics.params or {})[0].get(material)
        eps[role] = resolve_material(material, overrides)["eps_r"].value
    length = math.sqrt(eps["si"] * geometry.t_ox * geometry.x_j / eps["ox"])  # (식 7) 특성 길이 l
    v_over = v_th_lin  # (식 7) V_d - V_dsat = V_d - (V_g - V_th) = V_th (V_g = V_d)
    return (parameters["ii_an"] / parameters["ii_bn"]) * v_over * math.exp(-parameters["ii_bn"] * length / v_over)
