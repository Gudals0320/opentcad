"""검증 카드 S3-1…S3-7(정의와 허용치는 docs/testing.md 3단계 표, 근거는 docs/research/testing-basis.md "3단계 근거").

기호: D = primary(DEVSIM) 2D MOSFET 실행, H = 메쉬 반분 하위 실행 `mesh-half`(D-22·D-23).
카드 함수는 결과 파일(Run)과 추출 파일(extract.json 딕셔너리)만 읽는다. 해석식 카드(S3-1·2·6·7)는 전제 P1…P5(D-20)가
참일 때만 판정하고, 어기면 해당 없음(passed None)과 어긴 전제 목록이다(D-26). 판정 못 하면 passed False와 까닭이다.
"""

from __future__ import annotations

import dataclasses
import json
import math
from collections.abc import Callable
from pathlib import Path

import numpy as np

from opentcad.paosah import MosInputs, drain_current, reproduce, textbook_ss
from opentcad.physics.models import EXTENDED
from opentcad.physics.params import CONSTANTS
from opentcad.results import ResultsError, Run, load_run
from opentcad.results.extraction import (
    LINEAR_DRAIN_VOLTAGE,
    ExtractionError,
    critical_current,
    gm_mobility,
    linear_gate_sweep,
    load_extraction,
    noise_floor,
    subthreshold_swing,
    sweep_curve,
    threshold_voltage,
    write_extraction,
    zero_bias_points,
)
from opentcad.verify.card import SCHEMA_VERSION, Card, card_factory, not_applicable

# id -> (제목, 허용치, 단위[, 등급])
CARDS_S3: dict[str, tuple] = {
    "S3-1": ("SS(Pao–Sah 기준)", 0.05, "상대"),
    "S3-2": ("g_m 이동도", 0.10, "상대"),
    "S3-3": ("열평형 전류", 5e-10, "A/cm"),
    "S3-4": ("키르히호프 전류 합", 1e-3, "상대"),
    "S3-5": ("메쉬 수렴(간격 반)", 1.0, "허용 대비"),
    "S3-6": ("V_th(보조)", 0.020, "V", "warning"),
    "S3-7": ("SS_ref 재현", 1.0, "허용 대비"),
}
_card = card_factory(CARDS_S3)

I_MIN_COEFF = 1e-10  # S3-3 I_min = 1e-10/L × W (2D A/cm, W = 1; 3D A, W = z 폭), 허용치 = 1e-3 × I_min(기준 소자 L = 2 µm에서 5e-10)
I_MIN_FRACTION = 1e-3
MESH_TOL = {"d_ss": 0.01, "d_mu": 0.01, "d_vth": 0.002}  # S3-5 허용(상대, 상대, V)
VTH_TESTING = 0.946  # testing 3단계 표의 V_th 기준값(S3-6 details)
REPRO = {"ss": (79.77, 0.05), "vth": (0.946, 0.001), "mu_ratio": (0.954, 0.002)}  # S3-7 (기준값, 허용치)
BREWS_FACTOR = 2.0  # P1: L >= 2 L_min
CONSTANT_MOBILITY_MODELS = (
    {"poisson", "continuity", "srh", "mobility.constant"},
    {"poisson", "continuity", "mobility.constant"},
)
PREMISE_IDS = ("P1", "P2", "P3", "P4", "P5")
# P6: 평면 벌크 소자(3D 상자 구조가 아님). run.json device.geometry == "box"일 때만 premises에 나타난다
# (상자가 아닌 소자의 premises 출력은 P1…P5 그대로다).
BOX_PREMISE = "P6"
BOX_VIOLATION = "평면 벌크 소자가 아니다(3D 상자 구조)"
# P7: 평면 수평 gate 벌크 소자(원통 좌표도, body 없는 수직 gate 셀도 아님). 어기면 premises에 P7만 나타난다(P6 꼴).
# 수직 gate 셀은 x_j가 없어 Brews L_min(P1)이 정의되지 않고, 원통 셀은 해석식이 평면 벌크 식이 아니다.
CELL_PREMISE = "P7"
CELL_VIOLATION = "평면 수평 gate 벌크 소자가 아니다(원통·수직 gate 얇은 막 셀)"
X_J_MISSING = "x_j 없음(수직 gate 셀)"
SHAPE_PREMISES = (BOX_PREMISE, CELL_PREMISE)
MESH_HALF = "mesh-half"


# 전제(D-20) --------------------------------------------------------------------------------


def _region(meta: dict, name: str) -> dict:
    return next(r for r in meta["structure"]["regions"] if r["name"] == name)


def _param(run: Run, material: str, name: str) -> float:
    try:
        return float(run.meta["parameters"][material][name]["value"])
    except (KeyError, TypeError):
        raise ValueError(f"run.json parameters에 {material}.{name}이 없다") from None


def brews_l_min(run: Run) -> float:
    """Brews L_min = 0.4 [x_j t_ox (W_S + W_D)²]^{1/3} [µm]. x_j·W는 µm, t_ox는 Å, W_D는 V_d = 0.05 V에서."""
    device = run.device
    material = _region(run.meta, device["semiconductor_region"])["material"]
    q, k, eps_0 = (CONSTANTS[name].value for name in ("q", "k", "eps_0"))
    v_t = k * run.meta["temperature"] / q
    n_a, n_d = device["n_a"], device["n_d"]
    v_bi = v_t * math.log(n_d * n_a / _param(run, material, "n_i") ** 2)
    eps_si = _param(run, material, "eps_r") * eps_0

    def width(v: float) -> float:  # 공핍폭 [µm]
        return math.sqrt(2.0 * eps_si * (v_bi + v) / (q * n_a)) * 1e4

    x_j, t_ox = device["x_j"] * 1e4, device["t_ox"] * 1e8
    return 0.4 * (x_j * t_ox * (width(0.0) + width(LINEAR_DRAIN_VOLTAGE)) ** 2) ** (1.0 / 3.0)


def _p1(run: Run) -> str | None:
    # body 접촉이 있는 직교 수직 gate 셀은 P7 밖이지만 x_j가 없어 Brews L_min이 정의되지 않는다
    if run.device["x_j"] is None:
        return X_J_MISSING
    length = run.device["L"] * 1e4
    try:
        l_min = brews_l_min(run)
    except (ValueError, ZeroDivisionError, OverflowError) as exc:  # log 인자 <= 0 등: Brews 계산이 정의되지 않는 입력
        return f"L_min을 계산할 수 없다(Brews 계산이 정의되지 않는 입력: {type(exc).__name__}: {exc})"
    if length >= BREWS_FACTOR * l_min:
        return None
    return f"장채널이 아니다(L = {length:.4g} µm < {BREWS_FACTOR:g} L_min = {BREWS_FACTOR * l_min:.4g} µm, Brews)"


def _p2(run: Run) -> str | None:
    structure, device = run.meta["structure"], run.device
    region = _region(run.meta, device["semiconductor_region"])
    acceptors = [b for b in structure["doping"] if b["species"] == "acceptor"]
    donors = [b for b in structure["doping"] if b["species"] == "donor"]
    if len(acceptors) != 1:
        return f"균일 기판이 아니다(acceptor 상자 {len(acceptors)}개, 정확히 1개여야 한다)"
    box = acceptors[0]
    covers = all(
        box[axis][0] <= region[axis][0] + 1e-9 * (region[axis][1] - region[axis][0])
        and box[axis][1] >= region[axis][1] - 1e-9 * (region[axis][1] - region[axis][0])
        for axis in ("x", "y")
    )
    if box["profile"] != "uniform" or not covers:
        return "균일 기판이 아니다(acceptor 상자가 반도체 영역 전체를 균일하게 덮지 않는다)"
    if len(donors) != 2:
        return f"균일 기판이 아니다(donor 상자 {len(donors)}개, source·drain n+ 상자 둘뿐이어야 한다)"
    return None


def _p3(run: Run) -> str | None:
    """P3: 상수 이동도(srh는 있어도 됨)이고 확장 모델(models.EXTENDED)이 없다(B-15a: 확장 모델은 고전 해석식 전제 밖)."""
    models = run.meta["structure"]["physics"]["models"]
    extended = [name for name in models if name in EXTENDED]
    if set(models) - set(extended) not in CONSTANT_MOBILITY_MODELS:
        return f"상수 이동도가 아니다(physics.models = {list(models)})"
    if extended:
        return f"확장 모델이 켜져 있다({', '.join(extended)}, 고전 해석식 전제 밖)"
    return None


def _p4(run: Run) -> str | None:
    gate = run.device["roles"]["gate"]
    gate_type = next(c["type"] for c in run.meta["structure"]["contacts"] if c["name"] == gate)
    if gate_type == "oxide":
        return None
    return f"게이트 전극 type이 oxide가 아니다({gate_type}, 일함수 있음)"


def _p5(run: Run) -> str | None:
    if linear_gate_sweep(run.meta) is not None:
        return None
    return "선형 게이트 스윕이 없다(V_d = 0.05 V, source·body 0 V, gate 오름차순)"


def _p7(run: Run) -> str | None:
    """원통 좌표(device.coordinates)이거나 body 없는 수직 gate(gate 전극이 x 하나·y 구간) 셀이면 까닭, 아니면 None."""
    device = run.device
    gate = next(c for c in run.meta["structure"]["contacts"] if c["name"] == device["roles"]["gate"])
    found = ["원통 좌표"] if device.get("coordinates") == "cylindrical" else []
    if device["roles"]["body"] is None and isinstance(gate["y"], list):
        found.append(X_J_MISSING)
    return f"{CELL_VIOLATION}: {', '.join(found)}" if found else None


def premises(run: Run, extraction: dict) -> dict[str, str | None]:
    """해석식 카드의 전제 P1…P5(D-20). 만족이면 None, 아니면 까닭.

    run.json의 structure·device·sweeps만 읽는다(D-26, P5는 run.json 스윕 선언으로 판정). extraction은 호출 계약일 뿐 쓰지 않는다.

    P2를 P1보다 먼저 평가한다. P1(Brews L_min)은 균일 기판의 n_a에서 계산하므로 P2를 어기면 정의되지 않아 평가하지 않는다.
    3D 상자 구조(device.geometry == "box")는 P6 위반 하나만 돌려주고 P1…P5는 계산하지 않는다(x_j가 없어 L_min이 정의되지 않는다).
    원통·수직 gate 얇은 막 셀은 같은 꼴로 P7 위반 하나만 돌려준다.
    """
    if run.device.get("geometry") == "box":
        return {BOX_PREMISE: BOX_VIOLATION}
    p7 = _p7(run)
    if p7 is not None:
        return {CELL_PREMISE: p7}
    p2 = _p2(run)
    p1 = _p1(run) if p2 is None else "P2 위반으로 평가하지 않았다(균일 기판이 아니면 L_min이 정의되지 않는다)"
    checks: tuple[Callable[[Run], str | None], ...] = (_p3, _p4, _p5)
    held = {"P1": p1, "P2": p2}
    held.update({name: check(run) for name, check in zip(PREMISE_IDS[2:], checks, strict=True)})
    return held


# Pao–Sah 기준(D-21) ------------------------------------------------------------------------


@dataclasses.dataclass
class _Reference:
    vg: np.ndarray  # 선형 스윕 V_g 격자 [V]
    i_d: np.ndarray  # Pao–Sah I_d [run.json units.terminal_current] = (I_d L/W)/L × W(2D W = 1이라 A/cm, 3D A)
    inputs: MosInputs
    i_crit: float
    length: float
    width: float


def _reference(run: Run) -> _Reference:
    """실행의 파라미터와 선형 스윕의 V_g 격자로 Pao–Sah 전류를 구한다."""
    device, structure = run.device, run.meta["structure"]
    name = linear_gate_sweep(run.meta)
    decl = next(s for s in run.meta["sweeps"] if s["name"] == name)
    _, vg, _ = sweep_curve(run, decl)
    si = _region(run.meta, device["semiconductor_region"])["material"]
    ox = _region(run.meta, device["gate_region"])["material"]
    acceptor = next(b for b in structure["doping"] if b["species"] == "acceptor")
    inputs = MosInputs(
        n_a=float(acceptor["conc"]), t_ox=device["t_ox"], temperature=run.meta["temperature"],
        mu=_param(run, si, "mu_n"), v_d=float(decl["bias"][device["roles"]["drain"]]),
        q=CONSTANTS["q"].value, k=CONSTANTS["k"].value, eps_0=CONSTANTS["eps_0"].value,
        eps_si_r=_param(run, si, "eps_r"), eps_ox_r=_param(run, ox, "eps_r"), n_i=_param(run, si, "n_i"),
    )
    # 실행 전류·I_crit와 같은 단위가 되게 W를 곱한다(I_crit = 1e-7 W/L)
    return _Reference(vg, drain_current(vg, inputs) / device["L"] * device["W"], inputs,
                      critical_current(device["L"], device["W"]), device["L"], device["W"])


def _extracted(extraction: dict, sweep: str, key: str) -> dict:
    item = extraction["sweeps"][sweep][key]
    if "error" in item:
        raise ExtractionError(f"{key}: {item['error']}")
    return item


# 카드 -------------------------------------------------------------------------------------


@_card("S3-1")
def card_s3_1(d: Run, extraction: dict):
    """|SS/SS_ref − 1|. SS_ref는 같은 V_g 격자의 Pao–Sah 전류를 같은 I_crit·같은 함수로 맞춘 값."""
    ref = _reference(d)
    ss = _extracted(extraction, linear_gate_sweep(d.meta), "ss")
    ss_ref, ref_points = subthreshold_swing(ref.vg, ref.i_d, ref.i_crit)
    value = abs(ss["value"] / ss_ref - 1.0)
    return value <= CARDS_S3["S3-1"][1], value, {
        "ss": ss["value"], "ss_ref": ss_ref, "ss_textbook": textbook_ss(ref.inputs),
        "ss_points": ss["n_points"], "ss_ref_points": len(ref_points)}


@_card("S3-2")
def card_s3_2(d: Run, extraction: dict):
    """|μ_ext/μ_in − 1|, μ_in = Si mu_n."""
    ref = _reference(d)
    mu = _extracted(extraction, linear_gate_sweep(d.meta), "mu_ext")
    vth_ref, _ = threshold_voltage(ref.vg, ref.i_d, ref.i_crit)
    c_ox = ref.inputs.eps_ox_r * ref.inputs.eps_0 / ref.inputs.t_ox
    mu_ref = gm_mobility(ref.vg, ref.i_d, vth_ref, length=ref.length, width=ref.width, c_ox=c_ox, v_d=ref.inputs.v_d)
    ratio = mu["value"] / ref.inputs.mu
    value = abs(ratio - 1.0)
    return value <= CARDS_S3["S3-2"][1], value, {
        "mu_ext": mu["value"], "mu_in": ref.inputs.mu, "ratio": ratio, "mu_ratio_ref": mu_ref["mu_ext"] / ref.inputs.mu}


@_card("S3-3")
def _judge_s3_3(d: Run):
    i_min = I_MIN_COEFF / d.device["L"] * d.device["W"]
    per_contact: dict[str, float] = {}
    for sweep in d.sweeps.values():
        zeros = zero_bias_points(sweep)
        rows = [i for i, p in enumerate(sweep.columns["point"]) if int(p) in zeros]
        for name, column in sweep.columns.items():
            if name.startswith("I_") and rows:
                per_contact[name[2:]] = max(per_contact.get(name[2:], 0.0), float(max(abs(column[i]) for i in rows)))
    if not per_contact:
        return False, None, {"reason": "열평형 점 없음"}
    value = max(per_contact.values())
    return value <= I_MIN_FRACTION * i_min, value, {"per_contact": per_contact, "i_min": i_min}


def card_s3_3(d: Run) -> Card:
    """모든 스윕의 모든 전극 0 V 점에서 전극마다 |I_c|의 최댓값. 허용치는 1e-3 I_min, I_min = 1e-10/L × W다.
    단위는 run.json ``units.terminal_current``다(2D A/cm는 W = 1 cm당, 3D A는 W = z 폭).

    표의 5e-10은 기준 소자(L = 2 µm)의 값이고, 카드의 limit는 그 실행의 L로 다시 구한다.
    """
    card = _judge_s3_3(d)
    if "i_min" in card.details:
        card.limit = I_MIN_FRACTION * card.details["i_min"]
    card.unit = d.meta["units"]["terminal_current"]
    return card


@_card("S3-4")
def card_s3_4(d: Run, extraction: dict):
    """extract.json의 모든 스윕에서 값이 나온 vth·ss·mu_ext·vth_max_gm의 points와, 읽기 항목(`reads`)이 있으면 값이 나온
    셀 vth의 points마다 |Σ_c I_c|/|I_drain|의 최댓값."""
    drain = d.device["roles"]["drain"]
    per_point: dict[str, float] = {}
    undefined: list[str] = []
    used_by: dict[str, set[int]] = {
        name: {p for key in ("vth", "ss", "mu_ext", "vth_max_gm") if "error" not in entry[key] for p in entry[key]["points"]}
        for name, entry in extraction["sweeps"].items()}
    for name, entry in (extraction.get("reads") or {}).items():
        used_by[name] = {p for cell in entry["cells"] if "error" not in cell["vth"] for p in cell["vth"]["points"]}
    for name, used in used_by.items():
        columns = d.sweeps[name].columns
        rows = {int(p): i for i, p in enumerate(columns["point"])}
        total = sum(columns[c] for c in columns if c.startswith("I_"))
        for point in sorted(used):
            i_drain = abs(float(columns[f"I_{drain}"][rows[point]]))
            ratio = float(abs(total[rows[point]])) / i_drain if i_drain > 0.0 else math.nan
            if math.isfinite(ratio):
                per_point[f"{name}#{point}"] = ratio
            else:
                undefined.append(f"{name}#{point}")
    if undefined:  # I_drain = 0이면 비율이 정의되지 않는다(합이 0이어도 통과가 아니다). NaN·Infinity는 쓰지 않는다.
        return False, None, {"reason": f"판정 못 함(추출에 쓴 점 {', '.join(undefined)}에서 I_{drain} = 0이거나 비율이 유한하지 않다: |ΣI|/|I_{drain}| 정의 안 됨)",
                             "undefined_points": undefined, "per_point": per_point}
    if not per_point:
        return None, None, {"reason": "추출에 쓴 점이 없어 해당 없음"}
    value = max(per_point.values())
    return value <= CARDS_S3["S3-4"][1], value, {"per_point": per_point, "n_points": len(per_point)}


def _mesh_half_error(d: Run) -> str | None:
    path = d.path / f"{MESH_HALF}.error.txt"
    return path.read_text(encoding="utf-8").strip() if path.is_file() else None


def _child_failure(child: Run) -> str | None:
    """하위 실행이 끝까지 못 돌았으면 까닭(run.json status, 스윕 status·failure.reason, n_converged < n_requested), 아니면 None."""
    reasons = []
    if child.meta["status"] != "ok":
        reasons.append(f"실행 status {child.meta['status']}")
    for sweep in child.meta["sweeps"]:
        if sweep["status"] != "ok":
            failure = sweep["failure"] or {}
            detail = f"{sweep['name']} status {sweep['status']}"
            reasons.append(f"{detail}: {failure['reason']}" if "reason" in failure else detail)
        elif sweep["n_converged"] < sweep["n_requested"]:
            reasons.append(f"{sweep['name']} 수렴 {sweep['n_converged']}/{sweep['n_requested']}점")
    return "; ".join(reasons) or None


def _number(doc: dict, sweep: str, key: str) -> float:
    """extract.json의 `<스윕>.<값>`을 유한한 실수로 읽는다. 형식이 틀리거나 오류 항목이거나 숫자가 아니면 까닭을 담은 ExtractionError."""
    try:
        item = doc["sweeps"][sweep][key]
        if "error" in item:
            raise ExtractionError(f"{sweep}.{key} 추출 오류: {item['error']}")
        value = item["value"]
    except (TypeError, KeyError) as exc:
        raise ExtractionError(f"{sweep}.{key} extract.json 형식이 틀렸다({type(exc).__name__}: {exc})") from None
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ExtractionError(f"{sweep}.{key} 숫자가 아님: {value!r}")
    try:
        number = float(value)
    except OverflowError:  # JSON 정수가 float 범위를 넘는다
        raise ExtractionError(f"{sweep}.{key}가 유한한 수가 아니다(float 범위를 넘는 크기)") from None
    if not math.isfinite(number):
        raise ExtractionError(f"{sweep}.{key} 숫자가 아님: {value!r}")
    return number


@_card("S3-5")
def card_s3_5(d: Run, extraction: dict):
    """d_ss = |SS_H/SS − 1|/0.01, d_mu = |μ_H/μ − 1|/0.01, d_vth = |V_th,H − V_th|/0.002. value = 최댓값, 세 값 모두 < 1이면 통과."""
    error = _mesh_half_error(d)
    if error is not None:
        return False, None, {"reason": f"판정 못 함(하위 실행 실패: {error})"}
    if not any(entry["label"] == MESH_HALF for entry in d.meta["children"]):
        return None, None, {"reason": "`--mesh-check`로 돌리지 않음"}
    child = d.child(MESH_HALF)
    failure = _child_failure(child)
    if failure is not None:
        return False, None, {"reason": f"판정 못 함(하위 실행 실패: {failure})"}
    name = linear_gate_sweep(d.meta)
    try:
        half = load_extraction(child.path)
        base = {key: _number(extraction, name, key) for key in ("ss", "mu_ext", "vth")}
        other = {key: _number(half, name, key) for key in ("ss", "mu_ext", "vth")}
    except ExtractionError as exc:
        return False, None, {"reason": f"판정 못 함({exc})"}
    zero = [key for key in ("ss", "mu_ext") if base[key] == 0.0]
    if zero:  # 상대 차이의 분모가 0
        return False, None, {"reason": f"판정 못 함(기준 실행의 {', '.join(zero)}가 0이라 상대 차이가 정의되지 않는다)"}
    d_ss = abs(other["ss"] / base["ss"] - 1.0) / MESH_TOL["d_ss"]
    d_mu = abs(other["mu_ext"] / base["mu_ext"] - 1.0) / MESH_TOL["d_mu"]
    d_vth = abs(other["vth"] - base["vth"]) / MESH_TOL["d_vth"]
    if not all(math.isfinite(v) for v in (d_ss, d_mu, d_vth)):
        return False, None, {"reason": "판정 못 함(상대 차이가 유한하지 않다)"}
    value = max(d_ss, d_mu, d_vth)
    return value < CARDS_S3["S3-5"][1], value, {
        "d_ss": d_ss, "d_mu": d_mu, "d_vth": d_vth,
        "ss_half": other["ss"], "mu_half": other["mu_ext"], "vth_half": other["vth"]}


@_card("S3-6")
def card_s3_6(d: Run, extraction: dict):
    """|V_th − V_th,ref|. V_th,ref는 S3-1과 같은 Pao–Sah 전류의 threshold_voltage(경고 등급)."""
    ref = _reference(d)
    vth = _extracted(extraction, linear_gate_sweep(d.meta), "vth")["value"]
    vth_ref, _ = threshold_voltage(ref.vg, ref.i_d, ref.i_crit)
    value = abs(vth - vth_ref)
    return value <= CARDS_S3["S3-6"][1], value, {"vth": vth, "vth_ref": vth_ref, "vth_testing": VTH_TESTING}


@_card("S3-7")
def card_s3_7():
    """paosah.reproduce()의 SS·V_th·μ_ext/μ가 testing 기준값 대비 허용 안에 드는지(실행 파라미터와 무관)."""
    out = reproduce()
    value = max(abs(out[key] - REPRO[key][0]) / REPRO[key][1] for key in REPRO)
    return value <= 1.0, value, {
        "ss": out["ss"], "vth": out["vth"], "mu_ratio": out["mu_ratio"], "ss_textbook": out["ss_textbook"]}


# 실행·기록 --------------------------------------------------------------------------------


def run_cards_mosfet(primary_dir: Path) -> list[Card]:
    """primary_dir(과 children의 mesh-half)을 읽어 카드 7장을 만든다. 전제와 적용은 D-26이다.

    S3-1·2·6은 P1…P5가 모두 참이어야 판정하고, S3-7은 P1…P4, S3-3은 항상, S3-4는 추출에 쓴 점이 있으면,
    S3-5는 mesh-half가 있으면 판정한다. 3D 상자 구조는 S3-1·2·6·7이 P6 위반으로, S3-5가 `--mesh-check`
    없음으로 해당 없음이고 S3-3(I_min = 1e-10/L × W_eff)·S3-4는 그대로 판정한다. 원통·수직 gate 셀(P7)도 같다.
    """
    d = load_run(primary_dir)
    extraction = load_extraction(primary_dir)
    held = premises(d, extraction)

    def gated(card_id: str, needed: tuple[str, ...], judge: Callable[[], Card]) -> Card:
        broken = [f"{p}: {held[p]}" for p in (*needed, *SHAPE_PREMISES) if held.get(p) is not None]
        if broken:
            return not_applicable(CARDS_S3, card_id, "해석식 전제를 어겼다: " + "; ".join(broken))
        return judge()

    def s3_5() -> Card:
        # 반분(mesh-half) 등록·오류 여부와 상관없이, 선형 게이트 스윕이 없거나(P5) 단채널이면(P1) 메쉬 수렴은 S3-5가 아니라 S4-3이 판정한다(E-12).
        # premises()의 모음은 P2 위반 때 P1에 P2 까닭을 넣으므로 쓰지 않고, L_min을 실제로 계산해 확인한 P1만 본다.
        # 그 밖(장채널 선형 자식)만 card_s3_5가 반분 유무로 가린다. 종료 코드 4는 pipeline.exit_code가 따로 낸다.
        # 3D 상자 구조는 `--mesh-check`(dimension 2 MOSFET에만)가 없고 x_j가 없어 P1을 계산하지 않는다.
        if BOX_PREMISE in held:
            return not_applicable(CARDS_S3, "S3-5", "해당 없음(`--mesh-check`로 돌리지 않음: 3D 상자 구조)")
        if CELL_PREMISE in held:
            return not_applicable(CARDS_S3, "S3-5", "해당 없음(`--mesh-check`를 쓰지 않음: 원통·수직 gate 셀)")
        p5 = _p5(d)
        if p5 is not None:
            return not_applicable(CARDS_S3, "S3-5", f"해당 없음({p5})")
        p1 = _p1(d) if _p2(d) is None else None
        if p1 is not None and p1.startswith("장채널이 아니다"):
            return not_applicable(CARDS_S3, "S3-5", f"해당 없음(단채널: 메쉬 수렴은 S4-3이 판정): {p1}")
        return card_s3_5(d, extraction)

    return [
        gated("S3-1", PREMISE_IDS, lambda: card_s3_1(d, extraction)),
        gated("S3-2", PREMISE_IDS, lambda: card_s3_2(d, extraction)),
        card_s3_3(d),
        card_s3_4(d, extraction),
        s3_5(),
        gated("S3-6", PREMISE_IDS, lambda: card_s3_6(d, extraction)),
        gated("S3-7", PREMISE_IDS[:4], card_s3_7),
    ]


def write_verify_mosfet(primary_dir: Path, cards: list[Card]) -> Path:
    """primary_dir/verify.json을 쓴다(UTF-8, NaN 없음, schema_version 1). 받은 cards를 그대로 쓰며 기존 extract.json은 다시 읽지 않는다.

    extract.json이 없으면 함께 만든다. premises는 run.json만 읽으므로 extraction 자리에는 빈 딕셔너리를 준다(D-26).
    """
    primary_dir = Path(primary_dir)
    d = load_run(primary_dir)
    try:
        half = d.child(MESH_HALF)
    except ResultsError:
        half = None
    if not (primary_dir / "extract.json").is_file():
        write_extraction(primary_dir)
    doc = {
        "schema_version": SCHEMA_VERSION,
        "cards": [vars(c) for c in cards],
        "noise_floor": {"devsim": noise_floor(d), "mesh_half": noise_floor(half) if half else None},
        "diagnostics": {"premises": premises(d, {}), "extraction": "extract.json"},
    }
    path = primary_dir / "verify.json"
    path.write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8")
    return path
