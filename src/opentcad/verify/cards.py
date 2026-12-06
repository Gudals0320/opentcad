"""검증 카드 S1-1…S1-8(정의와 허용치는 docs/testing.md 1단계 판정 표, 근거는 docs/research/testing-basis.md).

기호: D = primary(DEVSIM) 실행, R = 같은 노드 참조 실행(ref/), F = 세분 참조 실행(ref-fine/).
카드 함수는 결과 파일을 읽은 Run만 받는다. 읽을 수 없거나 형식이 어긋나 판정할 수 없으면 passed = False와 까닭을 details["reason"]에 남긴다.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from functools import partial
from pathlib import Path

import numpy as np

from opentcad.physics.models import BANDGAP_NARROWING, FERMI_DIRAC
from opentcad.physics.params import CONSTANTS
from opentcad.results import ResultsError, Run, load_run
from opentcad.structure import load_structure
from opentcad.verify.analytic import builtin_potential, short_diode_current
from opentcad.verify.card import SCHEMA_VERSION, Card, card_factory, not_applicable, unjudged
from opentcad.verify.compare import (
    STATUS_OK,
    Comparison,
    compare_currents,
    noise_floor,
    zero_bias_points,
)
from opentcad.verify.cards_mosfet import run_cards_mosfet, write_verify_mosfet
from opentcad.verify.cards_multicell import run_cards_geometry
from opentcad.verify.cards_sequence import run_cards_sequence
from opentcad.verify.reference import end_contacts, reference_applicable, single_region

# id -> (제목, 허용치, 단위)
CARDS: dict[str, tuple[str, float, str]] = {
    "S1-1": ("열평형 전위", 0.01, "상대"),
    "S1-2": ("접촉 전위", 1e-6, "V"),
    "S1-3": ("I-V 점별 비교(참조 솔버 대 DEVSIM)", 0.01, "상대"),
    "S1-4": ("키르히호프 전류 합", 1e-3, "상대"),
    "S1-5": ("열평형 전류", 9.6e-12, "A/cm^2"),
    "S1-6": ("메쉬 수렴(1025노드 참조 솔버 대 DEVSIM)", 0.01, "상대"),
    "S1-7": ("짧은 다이오드 해석식", 0.05, "상대"),
    "S1-8": ("같은 노드 비교", 1e-6, "상대"),
}
CONTACT_POTENTIAL_MODELS = (BANDGAP_NARROWING, FERMI_DIRAC)  # S1-2의 고전 접촉식 전제를 깨는 모델(B-15a)
I_MIN = 9.6e-9  # S1-5 I_min(-0.1 V 전류), 허용치 = 1e-3 * I_MIN
S1_7_WINDOW = (0.45, 0.65)  # V
WINDOW_TOL = 1e-9  # V
PSI_LIMIT = 1e-6  # S1-8 전위 허용, V
UNIFORM_RTOL = 1e-9


_card = card_factory(CARDS)
_unjudged = partial(unjudged, CARDS)
_not_applicable = partial(not_applicable, CARDS)


# 공통 도우미 ------------------------------------------------------------------------------


def _material(run: Run, region: str) -> str:
    return run.mesh.regions[region].material


def _param(run: Run, material: str, name: str) -> float:
    try:
        return float(run.meta["parameters"][material][name]["value"])
    except (KeyError, TypeError):
        raise ValueError(f"run.json parameters에 {material}.{name}이 없다") from None


def _v_t(run: Run) -> float:
    temperature = run.meta.get("temperature")
    if temperature is None:
        raise ValueError("run.json에 temperature가 없다")
    return CONSTANTS["k"].value * float(temperature) / CONSTANTS["q"].value


def _equilibrium_points(run: Run) -> list[tuple[str, int]]:
    """(스윕, point): 모든 전극 0 V로 저장된 점."""
    return [(name, k) for name, sweep in run.sweeps.items() for k in sorted(zero_bias_points(sweep))]


def _psi(run: Run, region: str, sweep: str, point: int) -> np.ndarray:
    return run.fields(sweep, point).node[region]["Potential"]


def _point_name(sweep: str, point: int, bias: float | None = None) -> str:
    return f"{sweep}#{point}" if bias is None else f"{sweep}#{point} ({bias:+.4g} V)"


def _cmp_details(cmp: Comparison) -> dict:
    sweeps = {}
    for name, entry in cmp.per_sweep.items():
        thresholds = list(entry["thresholds"].values())
        sweeps[name] = {
            "status": entry["status"],
            "n_compared": len(entry["compared"]),
            "coverage": entry["coverage"],
            "excluded": [f"{_point_name(name, k, entry['bias'][k])}: {why}" for k, why in entry["excluded"]],
            "missing": [_point_name(name, k) for k in entry["missing"]],
            "min_abs_reference_current": entry["min_abs_ref"],
            "threshold_min": min(thresholds, default=None),
            "threshold_max": max(thresholds, default=None),
        }
    return {"comparison_status": cmp.status, "i_floor_a": cmp.floor_a, "i_floor_b": cmp.floor_b,
            "pointwise_floor": cmp.pointwise, "sweeps": sweeps}


def _judge_comparison(cmp: Comparison, limit: float, details: dict) -> tuple[bool, float | None, dict]:
    details = {**_cmp_details(cmp), **details}
    passed = cmp.status == STATUS_OK and cmp.e_max is not None and cmp.e_max <= limit
    if cmp.status != STATUS_OK:
        details["reason"] = cmp.status
    return passed, cmp.e_max, details


# 카드 -------------------------------------------------------------------------------------


@_card("S1-1")
def card_s1_1(d: Run, r: Run):
    """열평형 점마다 max_i|ψ_R - ψ_D| / (max ψ_D - min ψ_D), 모든 열평형 점의 최댓값."""
    region = single_region(d)
    points = _equilibrium_points(d)
    if not points:
        return False, None, {"reason": "열평형 점 없음"}
    values = {}
    for sweep, k in points:
        psi_d = _psi(d, region, sweep, k)
        psi_r = _psi(r, region, sweep, k)
        values[_point_name(sweep, k)] = float(np.max(np.abs(psi_r - psi_d)) / (psi_d.max() - psi_d.min()))
    value = max(values.values())
    return value <= CARDS["S1-1"][1], value, {"per_point": values}


def _contact_gap(run: Run, region: str, sweep: str, point: int, v_t: float, n_i: float) -> float:
    """|ψ(끝) - ψ(0) - 기대 접촉 전위차|."""
    psi = _psi(run, region, sweep, point)
    n = run.mesh.regions[region].static["NetDoping"]
    return abs(float(psi[-1] - psi[0]) - builtin_potential(float(n[0]), float(n[-1]), n_i, v_t))


@_card("S1-2")
def card_s1_2(d: Run, r: Run | None = None):
    """D 열평형 점의 |ψ(끝) - ψ(0) - V_t ln(celec(N_끝) chole(N_0)/n_i^2)|. R의 같은 값은 진단으로 적는다.

    밴드갭 축소나 Fermi-Dirac을 켜면 오믹 접촉 전위가 달라지므로(고전 접촉식 전제 밖) 해당 없음이다.
    """
    models = load_structure(d.path / "input.yaml").physics.models
    shifted = [name for name in CONTACT_POTENTIAL_MODELS if name in models]
    if shifted:
        return None, None, {"reason": f"{', '.join(shifted)}이 오믹 접촉 전위를 바꾼다(고전 접촉식 전제 밖)"}
    region = single_region(d)
    points = _equilibrium_points(d)
    if not points:
        return False, None, {"reason": "열평형 점 없음"}
    v_t, n_i = _v_t(d), _param(d, _material(d, region), "n_i")
    value = max(_contact_gap(d, region, s, k, v_t, n_i) for s, k in points)
    details = {"v_t": v_t}
    if r is not None:
        details["ref_value"] = max(_contact_gap(r, region, s, k, v_t, n_i) for s, k in points)
    return value <= CARDS["S1-2"][1], value, details


@_card("S1-3")
def card_s1_3(d: Run, r: Run):
    """A = R, B = D, §0.4."""
    return _judge_comparison(compare_currents(r, d), CARDS["S1-3"][1], {})


@_card("S1-4")
def card_s1_4(d: Run, r: Run):
    """D에서 S1-3이 비교한 점마다 |Σ_c I_c| / |I_스윕전극|(두 전극이면 |I_a + I_c| / |I_a|)."""
    cmp = compare_currents(r, d)
    values = {}
    for decl in d.meta["sweeps"]:
        sweep = d.sweeps[decl["name"]]
        rows = {int(p): i for i, p in enumerate(sweep.columns["point"])}
        total = sum(sweep.columns[name] for name in sweep.columns if name.startswith("I_"))
        own = sweep.columns[f"I_{decl['contact']}"]
        for k in cmp.per_sweep[decl["name"]]["compared"]:
            values[_point_name(decl["name"], k)] = float(abs(total[rows[k]]) / abs(own[rows[k]]))
    if not values:
        return False, None, {"reason": "S1-3이 비교한 점 없음"}
    value = max(values.values())
    return value <= CARDS["S1-4"][1], value, {"n_points": len(values), "comparison_status": cmp.status}


@_card("S1-5")
def card_s1_5(d: Run, r: Run | None = None):
    """D의 모든 전극 0 V 점에서 전극마다 |I_c|의 최댓값. 허용치는 1e-3 * I_min(9.6e-9) 고정."""
    values = {}
    for sweep_name, k in _equilibrium_points(d):
        sweep = d.sweeps[sweep_name]
        row = int(np.flatnonzero(sweep.columns["point"] == k)[0])
        for name, column in sweep.columns.items():
            if name.startswith("I_"):
                values[f"{_point_name(sweep_name, k)}:{name[2:]}"] = float(abs(column[row]))
    if not values:
        return False, None, {"reason": "열평형 점 없음"}
    details = {"i_min": I_MIN, "per_point_contact": values}
    if r is not None:
        entries = compare_currents(r, d).per_sweep.values()
        details["min_compared_reference_current"] = min(
            (e["min_abs_ref"] for e in entries if e["min_abs_ref"] is not None), default=None)
    value = max(values.values())
    return value <= CARDS["S1-5"][1], value, details


@_card("S1-6")
def card_s1_6(d: Run, f: Run):
    """A = F(1025노드), B = D, §0.4."""
    return _judge_comparison(compare_currents(f, d), CARDS["S1-6"][1], {})


@_card("S1-7")
def card_s1_7(d: Run):
    """D의 접합 전압 0.45–0.65 V 점에서 I_D / I_식 - 1의 최댓값. 접합이 하나이고 양쪽이 균일할 때만 판정한다."""
    region = single_region(d)
    reg = d.mesh.regions[region]
    material = _material(d, region)
    net = reg.static["NetDoping"]
    x = reg.coords[:, 0]
    if np.any(net == 0.0):
        return None, None, {"reason": "NetDoping이 0인 노드가 있어 해당 없음"}
    flips = np.flatnonzero(np.sign(net[:-1]) != np.sign(net[1:]))
    if len(flips) != 1:
        return None, None, {"reason": f"NetDoping 부호가 {len(flips)}번 바뀌어 해당 없음(정확히 한 번이어야 함)"}
    j = int(flips[0])
    for side in (net[: j + 1], net[j + 1 :]):
        if not np.allclose(side, side[0], rtol=UNIFORM_RTOL, atol=0.0):
            return None, None, {"reason": "접합 한쪽이 균일하지 않아 해당 없음"}
    junction = float(x[j + 1])  # 도핑 구간은 반열린이라 새 부호의 첫 노드가 접합 위치다
    p_left = net[0] < 0
    n_a, n_d = (-float(net[0]), float(net[-1])) if p_left else (-float(net[-1]), float(net[0]))
    len_left, len_right = junction - float(x[0]), float(x[-1]) - junction
    w_p, w_n = (len_left, len_right) if p_left else (len_right, len_left)
    left, right = end_contacts(d, region, len(x))
    p_contact, n_contact = (left, right) if p_left else (right, left)
    params = {
        "q": CONSTANTS["q"].value, "V_t": _v_t(d), "n_i": _param(d, material, "n_i"),
        "mu_n": _param(d, material, "mu_n"), "mu_p": _param(d, material, "mu_p"),
        "eps": _param(d, material, "eps_r") * CONSTANTS["eps_0"].value,
    }
    ratios = {}
    for name, sweep in d.sweeps.items():
        v_j = sweep.columns[f"V_{p_contact}"] - sweep.columns[f"V_{n_contact}"]
        current = sweep.columns[f"I_{p_contact}"]
        for row, k in enumerate(sweep.columns["point"]):
            if S1_7_WINDOW[0] - WINDOW_TOL <= v_j[row] <= S1_7_WINDOW[1] + WINDOW_TOL:
                formula = short_diode_current(float(v_j[row]), n_a=n_a, n_d=n_d, w_p=w_p, w_n=w_n, params=params)
                ratios[_point_name(name, int(k), float(v_j[row]))] = float(current[row] / formula)
    if not ratios:
        return None, None, {"reason": "0.45–0.65 V 구간에 점이 없어 해당 없음"}
    value = max(abs(v - 1.0) for v in ratios.values())
    return value <= CARDS["S1-7"][1], value, {"ratio": ratios, "w_p": w_p, "w_n": w_n, "n_a": n_a, "n_d": n_d}


@_card("S1-8")
def card_s1_8(d: Run, r: Run):
    """R은 D의 노드·NetDoping을 받는다. 열평형과 모든 바이어스 점에서 max|ψ_R - ψ_D| <= 1e-6 V이고
    anode 전류(스윕 전극 전류)가 점별 바닥 규칙의 §0.4 비교에서 max e_k <= 1e-6이어야 한다."""
    region = single_region(d)
    dpsi = 0.0
    n_points = 0
    for name, sweep in d.sweeps.items():
        stored_r = {int(p) for p in r.sweeps[name].columns["point"]}
        for k in (int(p) for p in sweep.columns["point"]):
            if k in stored_r:
                dpsi = max(dpsi, float(np.max(np.abs(_psi(r, region, name, k) - _psi(d, region, name, k)))))
                n_points += 1
    cmp = compare_currents(r, d, pointwise=True)
    passed, value, details = _judge_comparison(cmp, CARDS["S1-8"][1], {
        "dpsi_max": dpsi, "dpsi_limit": PSI_LIMIT, "dpsi_unit": "V", "n_psi_points": n_points})
    if n_points == 0:
        return False, value, {**details, "reason": "전위를 비교한 점 없음"}
    if dpsi > PSI_LIMIT:
        details["reason"] = "전위 차가 허용을 넘음"
    return passed and dpsi <= PSI_LIMIT, value, details


# 실행·기록 --------------------------------------------------------------------------------


def _child(primary: Run, label: str) -> tuple[Run | None, str | None]:
    try:
        return primary.child(label), None
    except ResultsError as exc:
        return None, f"하위 실행 {label}을 읽을 수 없다: {exc.reason}"


def run_cards(primary_dir: Path) -> list[Card]:
    """primary_dir과 그 children(ref, ref-fine)을 읽어 카드 8장을 만든다. 없는 하위 실행에 기대는 카드는 passed False.

    run.json device.kind가 mosfet이면 S3 카드 7장을 만든다(cards_mosfet, D-19). 원통 실행이면 그 뒤에 SM1-2(cards_multicell)를,
    동작 시퀀스 항목이 있는 실행이면 그 뒤에 SM5-1·SM5-2a·SM5-2b·SM5-3(cards_sequence)을 붙인다.

    참조 솔버가 풀 수 없는 모델 조합이면(``reference_applicable``) 참조 솔버·해석식에 기대는 S1-1·3·4·6·7·8은
    그 까닭으로 해당 없음(None)이고, 참조 실행 없이 판정하는 S1-2·S1-5만 판정한다.
    """
    d = load_run(primary_dir)
    if d.device["kind"] == "mosfet":
        return run_cards_mosfet(primary_dir) + run_cards_geometry(d) + run_cards_sequence(d)
    applicable, reason = reference_applicable(d)
    if not applicable:
        judged = {"S1-2": card_s1_2(d), "S1-5": card_s1_5(d)}
        return [judged[card_id] if card_id in judged else _not_applicable(card_id, reason) for card_id in CARDS]
    r, r_reason = _child(d, "ref")
    f, f_reason = _child(d, "ref-fine")

    def need(card: Callable[[Run, Run], Card], card_id: str, child: Run | None, reason: str | None) -> Card:
        return card(d, child) if child is not None else _unjudged(card_id, reason or "하위 실행 없음")

    return [
        need(card_s1_1, "S1-1", r, r_reason),
        card_s1_2(d, r),
        need(card_s1_3, "S1-3", r, r_reason),
        need(card_s1_4, "S1-4", r, r_reason),
        card_s1_5(d, r),
        need(card_s1_6, "S1-6", f, f_reason),
        card_s1_7(d),
        need(card_s1_8, "S1-8", r, r_reason),
    ]


def _max_edge_spread(run: Run | None) -> float | None:
    if run is None:
        return None
    spread = (run.meta.get("diagnostics") or {}).get("edge_spread") or {}
    return max((v for values in spread.values() for v in values), default=None)


def write_verify(primary_dir: Path, cards: list[Card]) -> Path:
    """primary_dir/verify.json을 쓴다(UTF-8, NaN 없음). 리포트가 이 파일을 읽는다. mosfet이면 S3 형식이다(cards_mosfet)."""
    primary_dir = Path(primary_dir)
    d = load_run(primary_dir)
    if d.device["kind"] == "mosfet":
        return write_verify_mosfet(primary_dir, cards)
    r, _ = _child(d, "ref")
    f, _ = _child(d, "ref-fine")
    s1_2 = next((c for c in cards if c.id == "S1-2"), None)
    doc = {
        "schema_version": SCHEMA_VERSION,
        "cards": [vars(c) for c in cards],
        "noise_floor": {"devsim": noise_floor(d),
                        "ref": noise_floor(r) if r else None,
                        "ref_fine": noise_floor(f) if f else None},
        "diagnostics": {"ref_edge_spread": {"ref": _max_edge_spread(r), "ref_fine": _max_edge_spread(f)},
                        "s1_2_ref": s1_2.details.get("ref_value") if s1_2 else None},
    }
    path = primary_dir / "verify.json"
    path.write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8")
    return path
