"""S2 비교 함수: 같은 드라이버로 돌린 O(DEVSIM 원본)와 N(opentcad.physics)의 기록(Side)을 비교한다.

devsim을 쓰지 않고 numpy만 쓴다(하위 프로세스가 쓴 파일을 읽은 Side를 받는다).

Side = {
    "attempts": [{"label", "phase", "biases": {접촉: V}, "converged", "iterations"}],
    "points": {label: {"phase", "biases", "potential": {영역: 배열}, "electrons": {...}, "holes": {...},
                       "currents": {접촉: [In, Ip]} | None}},
    "groups": [[접촉, ...], ...],      # 같은 전압을 받는 접촉 묶음(S2-1 덮개의 열평형 점 판정)
    "models": {"영역/node|edge/이름": 배열},   # 열평형 점의 모델 값(비트 보고용)
}

S2-1…S2-4의 기준은 docs/testing.md 2단계 표, 잡음 바닥은 §0.3이다.
이 모듈이 `verify/compare.py`에 있지 않은 까닭: compare.py는 결과 형식 `Run`(스위프의 전극 합계 전류, 요청 격자
point)을 읽는 S1 카드용이고, S2는 운반자별·전극별 값, 문턱 1e6, label 정렬, 접촉 묶음 규칙을 쓴다.
둘이 같은 것은 §0.3 잡음 바닥의 정의 하나뿐이고 `noise_floor`가 그것을 같은 식으로 구한다.
"""

from __future__ import annotations

import numpy as np

TOL_S2_1 = 1e-6  # 단자 전류 상대차
TOL_S2_2 = 1e-6  # 전위 절대차(V)
TOL_S2_3 = 1e-6  # 운반자 농도 상대차
THRESHOLD_FACTOR = 1e6  # S2-1: |I_O| < 1e6 * I_floor인 값은 비교하지 않는다
COVERAGE_MIN = 0.8  # S2-1: 비교된 점 / 비교 대상 점

CARRIER_KINDS = ("electrons", "holes")
KINDS = ("potential", *CARRIER_KINDS)
CURRENT_NAMES = ("In", "Ip")


def noise_floor(side: dict) -> float:
    """I_floor(§0.3, `verify/compare.py`의 `noise_floor`와 같은 정의).

    전류가 있는 점 중 모든 접촉 바이어스가 0인 점의 max_c |In + Ip|와, 모든 점의 |Σ_c (In + Ip)|의 최댓값 중 큰 값.
    """
    zero_level = 0.0
    kcl = 0.0
    for point in side["points"].values():
        currents = point["currents"]
        if not currents:
            continue
        totals = [i_n + i_p for i_n, i_p in currents.values()]
        kcl = max(kcl, abs(sum(totals)))
        if all(v == 0.0 for v in point["biases"].values()):
            zero_level = max(zero_level, max(abs(t) for t in totals))
    return max(zero_level, kcl)


def _is_equilibrium_like(point: dict, groups: list[list[str]]) -> bool:
    """묶음마다 안의 접촉이 모두 같은 전압을 받는 점(예: MOS에서 gate만 올린 점, 다이오드의 0 V 점)."""
    return all(len({point["biases"][c] for c in group if c in point["biases"]}) <= 1 for group in groups)


def _converged_labels(side: dict) -> list[str]:
    return [a["label"] for a in side["attempts"] if a["converged"]]


def s2_4(o: dict, n: dict) -> dict:
    """O가 수렴한 모든 label이 N에서도 수렴했는가. N만 수렴한 label은 `extra_n`에 알리기만 한다."""
    converged_o, converged_n = _converged_labels(o), _converged_labels(n)
    missing = [label for label in converged_o if label not in converged_n]
    extra_n = [label for label in converged_n if label not in converged_o]
    return {"passed": not missing, "missing": missing, "extra_n": extra_n}


def _common_labels(o: dict, n: dict) -> list[str]:
    return [label for label in o["points"] if label in n["points"]]


def s2_2(o: dict, n: dict) -> dict:
    """둘 다 수렴한 모든 label·모든 영역의 max |ψ_N − ψ_O|(V)와 그 위치. 한쪽에만 해가 있는 영역은 `mismatch`."""
    value, where, n_compared = 0.0, None, 0
    mismatch: list[str] = []
    for label in _common_labels(o, n):
        pot_o, pot_n = o["points"][label]["potential"], n["points"][label]["potential"]
        mismatch += [f"{label}/{r}" for r in sorted(pot_o.keys() ^ pot_n.keys())]
        for region in pot_o.keys() & pot_n.keys():
            diff = np.abs(pot_n[region] - pot_o[region])
            n_compared += 1
            k = int(np.argmax(diff))
            if diff[k] > value or where is None:
                value, where = float(diff[k]), {"label": label, "region": region, "index": k}
    return {"value": value, "where": where, "n_compared": n_compared, "mismatch": mismatch}


def s2_3(o: dict, n: dict) -> dict:
    """반도체 영역(Electrons 해가 있는 영역)의 max |Δn|/n, max |Δp|/p(분모는 O값)와 더 나쁜 쪽의 위치."""
    value, where, n_compared = 0.0, None, 0
    mismatch: list[str] = []
    for label in _common_labels(o, n):
        for kind in CARRIER_KINDS:
            conc_o, conc_n = o["points"][label][kind], n["points"][label][kind]
            mismatch += [f"{label}/{kind}/{r}" for r in sorted(conc_o.keys() ^ conc_n.keys())]
            for region in conc_o.keys() & conc_n.keys():
                rel = np.abs(conc_n[region] - conc_o[region]) / np.abs(conc_o[region])
                n_compared += 1
                k = int(np.argmax(rel))
                if rel[k] > value or where is None:
                    value, where = float(rel[k]), {"label": label, "region": region, "carrier": kind, "index": k}
    return {"value": value, "where": where, "n_compared": n_compared, "mismatch": mismatch}


def s2_1(o: dict, n: dict) -> dict:
    """단자 전류의 점별 상대차.

    문턱 = 1e6 × max(I_floor,O, I_floor,N). 점·접촉·운반자(In, Ip)마다 |I_O| ≥ 문턱이면 e = |I_N − I_O| / |I_O|.
    덮개는 phase별로 (값이 하나 이상 비교된 점) / (그 phase의 점 중 열평형 같은 점을 뺀 것)이다. 열평형 같은 점은 전류가
    이론상 0이라 비교 대상이 아니다(사람 결정 Q2). 남은 점이 없는 phase는 덮개 대상이 아니다.
    `passed`는 e_max ≤ 1e-6이고 모든 phase의 덮개 ≥ 0.8이다(비교된 값이 하나도 없으면 통과하지 않는다).
    """
    threshold = THRESHOLD_FACTOR * max(noise_floor(o), noise_floor(n))
    e_max, where, n_compared = None, None, 0
    excluded: list[str] = []
    total: dict[str, int] = {}
    hit: dict[str, int] = {}
    for label, point_o in o["points"].items():
        if not point_o["currents"]:
            continue
        if _is_equilibrium_like(point_o, o["groups"]):
            excluded.append(label)
            continue
        phase = point_o["phase"]
        total[phase] = total.get(phase, 0) + 1
        hit.setdefault(phase, 0)
        point_n = n["points"].get(label)
        if point_n is None or not point_n["currents"]:
            continue
        compared_here = False
        for contact, values_o in point_o["currents"].items():
            values_n = point_n["currents"].get(contact)
            if values_n is None:
                continue
            for name, i_o, i_n in zip(CURRENT_NAMES, values_o, values_n):
                if abs(i_o) < threshold:
                    continue
                e = abs(i_n - i_o) / abs(i_o)
                compared_here = True
                n_compared += 1
                if e_max is None or e > e_max:
                    e_max, where = e, {"label": label, "contact": contact, "carrier": name}
        hit[phase] += compared_here
    coverage = {phase: hit[phase] / total[phase] for phase in total}
    passed = e_max is not None and e_max <= TOL_S2_1 and all(c >= COVERAGE_MIN for c in coverage.values())
    return {
        "e_max": e_max,
        "where": where,
        "passed": passed,
        "coverage": coverage,
        "excluded": excluded,
        "threshold": threshold,
        "n_compared": n_compared,
    }


def _difference(a: np.ndarray, b: np.ndarray) -> tuple[float, float, int | None]:
    """(max 절대차, max 상대차(분모는 O값, O가 0인데 다르면 inf), 최대 절대차의 위치)."""
    diff = np.abs(b - a)
    if diff.size == 0:
        return 0.0, 0.0, None
    denominator = np.abs(a)
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.where(denominator > 0, diff / denominator, np.where(diff > 0, np.inf, 0.0))
    return float(diff.max()), float(rel.max()), int(np.argmax(diff))


def bitwise_report(o: dict, n: dict) -> dict:
    """둘 다 수렴한 점의 모든 배열(영역별 ψ·n·p)과 전류 값(접촉별 In·Ip)이 비트 단위로 같은지와 차이를 보고한다.

    `arrays`에 항목마다 {label, kind, name, bitwise, max_abs, max_rel, where}(전류 값은 where가 None),
    `n_equal`/`n_total`, `first_different`({label, kind, name} 또는 None), 열평형 점 모델 스냅샷에서 값이 다른
    모델 `models_different`({name, max_abs, max_rel}, 최대 상대차 큰 순)와 한쪽에만 있는 모델 이름을 돌려준다.
    """
    arrays: list[dict] = []
    for label in _common_labels(o, n):
        point_o, point_n = o["points"][label], n["points"][label]
        for kind in KINDS:
            for region in sorted(point_o[kind].keys() & point_n[kind].keys()):
                a, b = point_o[kind][region], point_n[kind][region]
                max_abs, max_rel, where = _difference(a, b)
                arrays.append(
                    {"label": label, "kind": kind, "name": region, "bitwise": bool(np.array_equal(a, b)),
                     "max_abs": max_abs, "max_rel": max_rel, "where": where}
                )
        if point_o["currents"] and point_n["currents"]:
            for contact in point_o["currents"].keys() & point_n["currents"].keys():
                for name, i_o, i_n in zip(CURRENT_NAMES, point_o["currents"][contact], point_n["currents"][contact]):
                    max_abs, max_rel, _ = _difference(np.float64(i_o), np.float64(i_n))
                    arrays.append(
                        {"label": label, "kind": f"current_{name}", "name": contact, "bitwise": i_o == i_n,
                         "max_abs": max_abs, "max_rel": max_rel, "where": None}
                    )
    first = next((a for a in arrays if not a["bitwise"]), None)
    models_o, models_n = o["models"], n["models"]
    models_different = []
    for name in sorted(models_o.keys() & models_n.keys()):
        if not np.array_equal(models_o[name], models_n[name]):
            max_abs, max_rel, _ = _difference(models_o[name], models_n[name])
            models_different.append({"name": name, "max_abs": max_abs, "max_rel": max_rel})
    models_different.sort(key=lambda m: m["max_rel"], reverse=True)
    return {
        "n_equal": sum(a["bitwise"] for a in arrays),
        "n_total": len(arrays),
        "first_different": None if first is None else {k: first[k] for k in ("label", "kind", "name")},
        "arrays": arrays,
        "models_different": models_different,
        "models_only_o": sorted(models_o.keys() - models_n.keys()),
        "models_only_n": sorted(models_n.keys() - models_o.keys()),
    }
