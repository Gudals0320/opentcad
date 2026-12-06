"""I-V 곡선에서 V_th·SS·이동도·DIBL·Ion/Ioff를 뽑는 함수와, 결과 폴더의 추출 파일 extract.json(`extract_run`·`write_extraction`·
`load_extraction`, 형식은 format.md)과 전류 잡음 바닥(`noise_floor`, docs/testing.md §0.3).

devsim·verify·run을 가져오지 않는다. 곡선 함수는 파일을 읽고 쓰지 않고 numpy 배열만 받는다. 입력은 같은 길이의 배열이고 V_g는 오름차순이다.
전류는 단위 폭당(A/cm), 길이는 cm, 전압은 V, C_ox는 F/cm²다(내부 단위). 정의는 docs/testing.md §0.8과 같다.

- I_crit = 1e-7 A × W/L. 2D에서는 W = 1 cm(전류가 A/cm)라 1e-7/L이다.
- V_th(정전류법): I_d ≥ I_crit인 첫 점과 그 앞 점 사이를 log10 I_d 선형 보간해 I_d = I_crit인 V_g를 구한다.
  그 앞까지 I_d가 단조 증가가 아니면 오류다.
- SS: I_d ∈ [1e-3, 1e-1] I_crit인 모든 점으로 V_g = a + SS·log10 I_d 최소제곱 기울기(mV/dec).
  점이 5개 미만이면 오류("스윕을 촘촘히"). 구간 하한 1e-3 I_crit가 1000 I_floor나 1000 I_leak보다 작아도 오류다.
  I_leak는 그 스윕 고정 바이어스 행의 min |I_drain|이다(`leakage_current`).
- g_m 이동도: V_g = V_th + 1.0 V에 가장 가까운 점 k*(같으면 작은 번호)에서 중앙 차분
  g_m = (I[k*+1] − I[k*−1])/(V[k*+1] − V[k*−1]), μ_ext = g_m L/(W C_ox V_d).
- 최대 g_m 외삽 V_th(참고값): V_g,m − I_d,m/g_m,m − V_d/2. g_m은 안쪽 점의 같은 중앙 차분이고 m은 그 최대인 점이다.
- DIBL = (V_th,lin − V_th,sat)/(V_DD − V_d,lin) × 1000 mV/V.
- Ion = I_d(V_g = V_DD, V_d = V_DD), Ioff = I_d(V_g = 0, V_d = V_DD). Ioff < 1000 I_floor면 Ioff는 상한
  1000 I_floor로 두고 Ion/Ioff는 하한으로 적는다.

값마다 쓴 점 번호(배열 안 번호)를 함께 돌려준다. 호출한 쪽이 실제 point 번호로 바꿔 저장한다.
I_d ≤ 0인 점은 log10 전에 빠지는데, 빠진 수는 `nonpositive_count`로 얻는다. extract_run이 SS·V_th 값과 함께 기록한다(D-16).
"""

from __future__ import annotations

import json
import math
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

from opentcad.results.reader import Run, Sweep, load_run

SCHEMA_VERSION = 1
KIND = "opentcad.extraction"

# 고정 바이어스를 같은 값으로 보는 허용치 [V] (D-15)
BIAS_TOLERANCE = 1e-9
# k* 동률 창 [V]: 거리가 최솟값보다 이만큼 이내로 더 큰 점도 같은 거리로 본다
TIE_TOLERANCE = BIAS_TOLERANCE
# 선형 영역 드레인 전압 [V] (testing 3단계·§0.8)
LINEAR_DRAIN_VOLTAGE = 0.05
# 0.1 V 격자 자식(extract_vth_ss false)의 V_th·SS 칸에 적는 까닭(B-12)
VTH_SS_OFF_REASON = "extract_vth_ss false: 0.1 V 격자, §0.8 간격 밖(head 결정 Q-cost)"
# SS 구간과 V_th 이후 이동도 측정 위치
SS_WINDOW = (1e-3, 1e-1)  # I_crit 배수
SS_MIN_POINTS = 5
MOBILITY_OFFSET = 1.0  # V_g = V_th + 1.0 V


class ExtractionError(ValueError):
    """곡선이 정의를 만족하지 않아 값을 뽑을 수 없다."""


def critical_current(length: float, width: float = 1.0) -> float:
    """I_crit = 1e-7 A × W/L. 2D(A/cm)에서는 width = 1이다."""
    return 1e-7 * width / length


def _curve(vg, i_d) -> tuple[np.ndarray, np.ndarray]:
    v = np.asarray(vg, dtype=float)
    i = np.asarray(i_d, dtype=float)
    if v.ndim != 1 or v.shape != i.shape:
        raise ExtractionError(f"V_g와 I_d는 같은 길이의 1차원 배열이어야 한다: {v.shape}, {i.shape}")
    if np.any(np.diff(v) <= 0.0):
        raise ExtractionError("V_g는 오름차순이어야 한다")
    return v, i


def threshold_voltage(vg, i_d, i_crit: float) -> tuple[float, tuple[int, int]]:
    """정전류법 V_th와 보간에 쓴 두 점 번호(k−1, k)."""
    v, i = _curve(vg, i_d)
    above = np.flatnonzero(i >= i_crit)
    if above.size == 0:
        raise ExtractionError(f"I_d가 I_crit = {i_crit:.6g}에 닿는 교차가 없다")
    k = int(above[0])
    if k == 0:
        raise ExtractionError("I_d가 첫 점에서 이미 I_crit 이상이라 앞 점이 없다")
    if np.any(np.diff(i[:k]) < 0.0):
        raise ExtractionError("교차 전 I_d가 단조 증가가 아니다")
    if i[k - 1] <= 0.0:
        raise ExtractionError("교차 바로 앞 점의 I_d가 0 이하라 log10 보간을 할 수 없다")
    # 전류끼리 나누지 않고 log10 공간에서만 보간한다. 양의 유한 float(비정규수 포함)의 log10은 항상 유한하므로
    # 극단적으로 떨어진 전류에서도 넘침이 없다. 인접한 두 전류의 log10이 같게 반올림되면(분모 0) 두 전류가 인접 float라
    # 전류 차가 넘치지 않으므로 같은 로그 공간 값 t = ln(I_crit/I[k−1]) / ln(I[k]/I[k−1])를 log1p(상대 차)로 계산하고
    # (1 근처 비에서 정확하다), 어느 경우든 [0, 1]로 자른다.
    l0, l1, lc = np.log10(i[k - 1]), np.log10(i[k]), np.log10(i_crit)
    if l1 != l0:
        t = (lc - l0) / (l1 - l0)
    else:
        t = math.log1p((i_crit - i[k - 1]) / i[k - 1]) / math.log1p((i[k] - i[k - 1]) / i[k - 1])
    t = min(max(float(t), 0.0), 1.0)
    vth = v[k - 1] + t * (v[k] - v[k - 1])
    return float(vth), (k - 1, k)


def leakage_current(i_d) -> float:
    """I_leak = min_k |I_drain,k| (고정 바이어스 행의 차단 상태 누설 바닥)."""
    return float(np.min(np.abs(np.asarray(i_d, dtype=float))))


def nonpositive_count(i_d) -> int:
    """log10 전에 빠지는 I_d ≤ 0인 점 수(D-16). 호출한 쪽이 `subthreshold_swing`·`threshold_voltage` 값과 함께 저장한다."""
    return int(np.count_nonzero(np.asarray(i_d, dtype=float) <= 0.0))


def subthreshold_swing(
    vg, i_d, i_crit: float, *, i_floor: float = 0.0, i_leak: float = 0.0
) -> tuple[float, tuple[int, ...]]:
    """SS [mV/dec]와 쓴 점 번호. I_d ≤ 0인 점은 구간(양수)에 들 수 없으므로 log10 전에 빠진다."""
    v, i = _curve(vg, i_d)
    lo, hi = SS_WINDOW[0] * i_crit, SS_WINDOW[1] * i_crit
    if lo < 1000.0 * i_floor:
        raise ExtractionError(f"SS 구간 하한 {lo:.6g}이 1000 I_floor = {1000.0 * i_floor:.6g}보다 작다")
    if lo < 1000.0 * i_leak:
        raise ExtractionError(f"SS 구간 하한 {lo:.6g}이 1000 I_leak = {1000.0 * i_leak:.6g}보다 작다")
    used = np.flatnonzero((i >= lo) & (i <= hi))
    if used.size < SS_MIN_POINTS:
        raise ExtractionError(f"SS 구간 점이 {used.size}개(5개 미만): 스윕을 촘촘히")
    x = np.log10(i[used])
    if x.max() == x.min():
        raise ExtractionError("SS 구간의 I_d가 모두 같아 기울기가 정의되지 않는다")
    y = v[used]
    xc = x - x.mean()
    slope = float(np.sum(xc * (y - y.mean())) / np.sum(xc * xc))
    return slope * 1e3, tuple(int(k) for k in used)


def nearest_index(vg, target: float) -> int:
    """거리 d = |V_g − target|의 최솟값 m에 대해 d ≤ m + TIE_TOLERANCE(1e-9 V)인 첫(가장 작은) 번호.

    격자 값의 반올림 잡음(~1e-16 V)이 거의 같은 거리의 두 점 중 어느 쪽을 고를지 뒤집어, 실행 중의 k*와 추출 단계의 k*가
    다른 점이 되는 일을 막는다.
    """
    d = np.abs(np.asarray(vg, dtype=float) - target)
    return int(np.flatnonzero(d <= d.min() + TIE_TOLERANCE)[0])


def _central_gm(v: np.ndarray, i: np.ndarray, k: int) -> float:
    return float((i[k + 1] - i[k - 1]) / (v[k + 1] - v[k - 1]))


def gm_mobility(vg, i_d, vth: float, *, length: float, width: float, c_ox: float, v_d: float) -> dict:
    """V_g = V_th + 1.0 V에서 중앙 차분 g_m으로 μ_ext를 구한다."""
    v, i = _curve(vg, i_d)
    k = nearest_index(v, vth + MOBILITY_OFFSET)
    if k == 0:
        raise ExtractionError("k*가 처음 점이라 중앙 차분을 할 수 없다")
    if k == v.size - 1:
        raise ExtractionError("k*가 끝 점이라 중앙 차분을 할 수 없다")
    gm = _central_gm(v, i, k)
    return {
        "mu_ext": gm * length / (width * c_ox * v_d),
        "gm": gm,
        "point": k,
        "points": (k - 1, k + 1),
        "vg": float(v[k]),
    }


def vth_max_gm(vg, i_d, v_d: float) -> tuple[float, tuple[int, int, int]]:
    """최대 g_m 외삽 V_th(참고값)와 쓴 행 (m−1, m, m+1)."""
    v, i = _curve(vg, i_d)
    if v.size < 3:
        raise ExtractionError("g_m을 구할 안쪽 점이 없다(점 3개 미만)")
    gm = np.array([_central_gm(v, i, k) for k in range(1, v.size - 1)])
    m = int(np.argmax(gm)) + 1
    if gm[m - 1] <= 0.0:
        raise ExtractionError("최대 g_m이 0 이하라 외삽할 수 없다")
    return float(v[m] - i[m] / gm[m - 1] - v_d / 2.0), (m - 1, m, m + 1)


def dibl(vth_lin: float, vth_sat: float, v_dd: float, v_d_lin: float) -> float:
    """DIBL [mV/V]."""
    return (vth_lin - vth_sat) / (v_dd - v_d_lin) * 1000.0


def on_off(i_on: float, i_off: float, i_floor: float) -> dict:
    """Ion·Ioff·Ion/Ioff. Ioff < 1000 I_floor이면 Ioff는 상한이고 비는 하한이다."""
    below = i_off < 1000.0 * i_floor  # Ioff는 부호 있는 drain 전류다(음수 잡음도 바닥 아래)
    ioff = 1000.0 * i_floor if below else i_off
    if ioff <= 0.0:
        raise ExtractionError("Ioff가 0 이하이고 I_floor가 0이라 Ion/Ioff를 구할 수 없다")
    return {
        "ion": i_on,
        "ioff": ioff,
        "ioff_below_floor": below,
        "ratio": i_on / ioff,
        "ratio_is_lower_bound": below,
    }


def fixed_bias_rows(columns: Mapping[str, np.ndarray], bias: Mapping[str, float]) -> np.ndarray:
    """`V_<c>`가 모두 bias와 1e-9 V 안인 행의 bool 마스크. bias가 비면 모든 행."""
    mask = np.ones(len(next(iter(columns.values()))), dtype=bool)
    for contact, value in bias.items():
        mask &= np.abs(np.asarray(columns[f"V_{contact}"], dtype=float) - value) <= BIAS_TOLERANCE
    return mask


def linear_gate_sweep(meta: Mapping) -> str | None:
    """D-15: run.json meta의 `device`·`sweeps`만 보고 선형 게이트 스윕 이름(없으면 None)을 고른다.

    MOSFET에서 스윕 전극이 gate이고, 마지막 목표가 from보다 크고(V_g 오름차순), 고정 바이어스에서 source·body가 정확히
    0 V(없으면 0 V)이며 drain이 0.05 V(허용 1e-9 V는 drain에만)인 첫 스윕이다.
    """
    device = meta.get("device")
    if not device or device.get("kind") != "mosfet":
        return None
    roles = device["roles"]
    for sweep in meta.get("sweeps") or []:
        if sweep["contact"] is None:  # 읽기 항목(format.md "셀 읽기(read)")은 스윕 전극이 없다
            continue
        if sweep["contact"] != roles["gate"] or not sweep["to"] > sweep["from"]:
            continue
        bias = sweep.get("bias") or {}
        if any(bias.get(roles[r], 0.0) != 0.0 for r in ("source", "body")):
            continue
        if abs(bias.get(roles["drain"], 0.0) - LINEAR_DRAIN_VOLTAGE) > BIAS_TOLERANCE:
            continue
        return sweep["name"]
    return None


def mobility_point(grid: Sequence[float], vg_so_far, i_d_so_far, i_crit: float) -> int | None:
    """스윕 도중의 값으로 D-11의 k*(grid 번호)를 돌려준다. 교차가 아직 없거나 V_th를 못 구하면 None."""
    try:
        vth, _ = threshold_voltage(vg_so_far, i_d_so_far, i_crit)
    except ExtractionError:
        return None
    return nearest_index(grid, vth + MOBILITY_OFFSET)


# 잡음 바닥(docs/testing.md §0.3) -----------------------------------------------------------------


def _contacts(sweep: Sweep) -> list[str]:
    return [name[2:] for name in sweep.columns if name.startswith("V_")]


def _zero_mask(sweep: Sweep) -> np.ndarray:
    volts = np.stack([sweep.columns[f"V_{c}"] for c in _contacts(sweep)])
    return np.all(volts == 0.0, axis=0)


def zero_bias_points(sweep: Sweep) -> set[int]:
    """모든 V_<전극> 열이 0인 point 번호(열평형 점)."""
    return {int(p) for p in sweep.columns["point"][_zero_mask(sweep)]}


def _currents(sweep: Sweep) -> np.ndarray:
    """(전극 수, 점 수) 전극별 전체 전류."""
    return np.stack([sweep.columns[f"I_{c}"] for c in _contacts(sweep)])


def _zero_level(run: Run) -> float:
    """모든 전극 0 V인 점의 max_c |I_c|(그런 점이 없으면 0)."""
    level = 0.0
    for sweep in run.sweeps.values():
        mask = _zero_mask(sweep)
        if mask.any():
            level = max(level, float(np.max(np.abs(_currents(sweep)[:, mask]))))
    return level


def _kcl_sums(sweep: Sweep) -> np.ndarray:
    """점마다 |Σ_c I_c|."""
    return np.abs(np.sum(_currents(sweep), axis=0))


def noise_floor(run: Run) -> float:
    """I_floor = max(모든 전극 0 V 점의 max_c|I_c|, 모든 점의 max|Σ_c I_c|). §0.3."""
    kcl = max((float(np.max(_kcl_sums(s), initial=0.0)) for s in run.sweeps.values()), default=0.0)
    return max(_zero_level(run), kcl)


# 추출 파일 ---------------------------------------------------------------------------------


def sweep_curve(run: Run, decl: Mapping) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """스윕 선언 하나의 (point 번호, V_g, I_drain). 고정 바이어스 행만이다(점 0 같은 다른 바이어스 행은 뺀다)."""
    columns = run.sweeps[decl["name"]].columns
    rows = fixed_bias_rows(columns, decl.get("bias") or {})
    return (
        columns["point"][rows].astype(int),
        columns[f"V_{decl['contact']}"][rows],
        columns[f"I_{run.device['roles']['drain']}"][rows],
    )


def _attempt(compute) -> dict:
    """값 하나를 구한다. 정의를 만족하지 못하면 예외 대신 {"error": 까닭}을 돌려준다."""
    try:
        return compute()
    except ExtractionError as exc:
        return {"error": str(exc)}


def _extract_sweep(run: Run, decl: Mapping, i_crit: float, i_floor: float) -> dict:
    device = run.device
    points, vg, i_d = sweep_curve(run, decl)
    v_d = float((decl.get("bias") or {}).get(device["roles"]["drain"], 0.0))
    out: dict = {"v_d": v_d, "points": [int(p) for p in points]}
    if not decl.get("extract_vth_ss", True):
        for name in ("vth", "ss", "mu_ext", "vth_max_gm"):
            out[name] = {"error": VTH_SS_OFF_REASON}
        return out
    if points.size == 0:
        for name in ("vth", "ss", "mu_ext", "vth_max_gm"):
            out[name] = {"error": "고정 바이어스 행이 없다"}
        return out
    n_dropped = nonpositive_count(i_d)

    def vth_value() -> dict:
        value, pair = threshold_voltage(vg, i_d, i_crit)
        return {"value": value, "points": [int(points[k]) for k in pair], "nonpositive_count": n_dropped}

    def ss_value() -> dict:
        value, used = subthreshold_swing(vg, i_d, i_crit, i_floor=i_floor, i_leak=leakage_current(i_d))
        return {"value": value, "points": [int(points[k]) for k in used], "n_points": len(used),
                "nonpositive_count": n_dropped}

    def mu_value() -> dict:
        if v_d <= 0.0:
            raise ExtractionError("V_d가 0 V 이하라 이동도를 정의할 수 없다")
        mu = gm_mobility(vg, i_d, out["vth"]["value"], length=device["L"], width=device["W"],
                         c_ox=device["C_ox"], v_d=v_d)
        return {"value": mu["mu_ext"], "gm": mu["gm"], "point": int(points[mu["point"]]),
                "points": [int(points[k]) for k in mu["points"]], "vg": mu["vg"]}

    def max_gm_value() -> dict:
        value, rows = vth_max_gm(vg, i_d, v_d)
        return {"value": value, "points": [int(points[k]) for k in rows]}

    out["vth"] = _attempt(vth_value)
    out["ss"] = _attempt(ss_value)
    out["mu_ext"] = (
        {"error": f"V_th를 구하지 못해 이동도를 정의할 수 없다: {out['vth']['error']}"}
        if "error" in out["vth"] else _attempt(mu_value)
    )
    out["vth_max_gm"] = _attempt(max_gm_value)
    return out


def _cell_vth(run: Run, decl: Mapping, result: Mapping) -> dict:
    """읽기 셀 하나의 V_th(format.md "셀 읽기(read)"): 그 셀 평가점 행을 셀 전압 오름차순으로 정렬한 threshold_voltage."""
    if result["status"] != "ok":
        failure = result["failure"] or {}
        return {"error": f"{result['status']}: {failure.get('reason', '-')}"}
    columns = run.sweeps[decl["name"]].columns
    first, last = result["points"]
    point = columns["point"].astype(int)
    rows = np.flatnonzero((point >= first) & (point <= last))
    rows = rows[np.argsort(columns[f"V_{result['cell']}"][rows], kind="stable")]

    def compute() -> dict:
        value, pair = threshold_voltage(
            columns[f"V_{result['cell']}"][rows], columns[f"I_{run.device['roles']['drain']}"][rows], result["i_crit"])
        return {"value": value, "points": [int(point[rows[k]]) for k in pair]}

    return _attempt(compute)


def _extract_read(run: Run, decl: Mapping) -> dict:
    """읽기 항목 하나의 extract.json `reads` 값(format.md "extract.json")."""
    columns = run.sweeps[decl["name"]].columns
    point = columns["point"].astype(int)
    cells = []
    for result in decl["read"]["results"]:
        span = result["points"]
        points = [] if span is None else [int(p) for p in point[(point >= span[0]) & (point <= span[1])]]
        cell = {"cell": result["cell"], "i_crit": result["i_crit"], "points": points, "vth": _cell_vth(run, decl, result)}
        if "at" in result:  # V_read 전류(format.md "셀 읽기(read)"): 닿았으면 i_drain, 아니면 그 status
            cell["at"] = [
                {"bias": a["bias"], "i_drain": a["i_drain"]} if a["status"] == "ok" else {"bias": a["bias"], "error": a["status"]}
                for a in result["at"]
            ]
        cells.append(cell)
    v_d = float((decl.get("bias") or {}).get(run.device["roles"]["drain"], 0.0))
    return {"v_d": v_d, "cells": cells}


def fn_fit(e_center, i_total, *, a: float, b: float, r_a: float, length: float) -> dict:
    """FN 맞춤(fn_tunneling.md 식 F1): 걸음마다 x = 1/E, y = ln(|I|/E²)의 최소제곱 직선과 η = |I|/(2π r_a L J(E)).

    J(E) = A E² exp(−B/E)이므로 직선이면 기울기가 −B다. `slope_rel_error` = slope/(−B) − 1(부호 있음), `eta`·`e_range`는
    [최솟값, 최댓값]이다. e_center·i_total은 걸음마다의 값(부호 무관, 0인 걸음은 뺀다). 쓸 걸음이 3개 미만이면 ExtractionError다.
    """
    e, i = np.abs(np.asarray(e_center, dtype=float)), np.abs(np.asarray(i_total, dtype=float))
    keep = (e > 0) & (i > 0)
    if int(keep.sum()) < 3:
        raise ExtractionError("FN 맞춤에 쓸 걸음(e_center, i_total이 0이 아닌 걸음)이 3개 미만이다")
    e, i = e[keep], i[keep]
    slope, intercept = np.polyfit(1.0 / e, np.log(i / e**2), 1)
    eta = np.exp(np.log(i) - np.log(2.0 * math.pi * r_a * length * a) - 2.0 * np.log(e) + b / e)
    return {
        "n": int(keep.sum()),
        "slope": float(slope),
        "intercept": float(intercept),
        "slope_rel_error": float(slope / -b - 1.0),
        "eta": [float(eta.min()), float(eta.max())],
        "e_range": [float(e.min()), float(e.max())],
    }


def _extract_sequence(run: Run, decl: Mapping) -> dict:
    """동작 시퀀스 항목 하나의 extract.json `sequences` 값(format.md "동작 시퀀스(sequence)").

    체크포인트마다 `_cell_vth`, window.program = V_th(마지막 program 뒤 첫 읽기) − V_th0, window.erase = V_th(마지막 erase 뒤
    첫 읽기) − V_th(그 erase 직전 읽기), retention_loss_ratio = 1 − Σλ(첫 retain 끝)/Σλ(그 retain 시작), fn_fit = 첫 program op의
    걸음에 대한 `fn_fit`이다. 필요한 V_th나 상태가 없으면 그 값은 null이다(체크포인트의 vth에 까닭이 있다).
    """
    sequence, device = decl["sequence"], run.device
    ops = sequence["ops"]
    series = run.sequence_series(decl["name"])
    entries = sequence["checkpoints"]
    # cell은 device.gate와 같아(구조 검사) 시퀀스의 I_crit은 이 하나다
    i_crit = critical_current(device["L"], device["W"])
    checkpoints = [
        {"index": c["index"], "op_index": c["op_index"], "op": ops[c["op_index"]]["op"], "t_op": c["t_op"],
         "q_total": c["q_total"],
         "vth": _cell_vth(run, decl, {"cell": sequence["cell"], "i_crit": i_crit, **c["result"]})}
        for c in entries
    ]

    def vth(checkpoint: Mapping | None) -> float | None:
        return None if checkpoint is None else checkpoint["vth"].get("value")

    def diff(after: float | None, before: float | None) -> float | None:
        return None if after is None or before is None else after - before

    def indices(kind: str) -> list[int]:
        return [k for k, op in enumerate(ops) if op["op"] == kind]

    def first_after(k: int) -> dict | None:
        return next((c for c in checkpoints if c["op_index"] > k), None)

    def q_at_start(k: int) -> float | None:
        rows = np.flatnonzero(series["op_index"] == k)
        return float(series["q_start"][rows[0]]) if len(rows) else None

    def q_at_end(k: int) -> float | None:
        """op k 끝의 Σλ: 다음 op의 첫 걸음 q_start, 없으면 다음 op 읽기 체크포인트의 q_total."""
        q = q_at_start(k + 1)
        if q is None:
            q = next((c["q_total"] for c in checkpoints if c["op_index"] == k + 1), None)
        return q

    vth0 = vth(next((c for c in checkpoints if c["op_index"] == 0 and ops[0]["op"] == "read"), None))
    programs, erases, retains = indices("program"), indices("erase"), indices("retain")
    window = {"program": None, "erase": None}
    if programs:
        window["program"] = diff(vth(first_after(programs[-1])), vth0)
    if erases:
        before = next((c for c in reversed(checkpoints) if c["op_index"] < erases[-1]), None)
        window["erase"] = diff(vth(first_after(erases[-1])), vth(before))
    retention = None
    if retains:
        start, end = q_at_start(retains[0]), q_at_end(retains[0])
        retention = None if not start or end is None else 1.0 - end / start
    fit = None
    if programs:
        rows = series["op_index"] == programs[0]
        r_a = next(r for r in run.meta["structure"]["regions"] if r["name"] == device["semiconductor_region"])["x"][1]
        model = sequence["model"]
        fit = _attempt(lambda: fn_fit(series["e_center"][rows], series["i_total"][rows], a=model["A"], b=model["B"],
                                      r_a=r_a, length=device["L"]))
    return {
        "cell": sequence["cell"],
        "i_crit": i_crit,
        "v_d": float((decl.get("bias") or {}).get(device["roles"]["drain"], 0.0)),
        "vth0": vth0,
        "checkpoints": checkpoints,
        "window": window,
        "retention_loss_ratio": retention,
        "fn_fit": fit,
    }


def extract_run(run: Run) -> dict:
    """MOSFET 실행에서 extract.json 내용(format.md)을 만든다. 값마다의 오류는 {"error": 까닭}이고 예외를 내지 않는다.

    sweeps에는 gate 역할 전극을 오름차순(마지막 목표 > from)으로 스윕하는 스윕만 든다. i_leak는 선형 게이트 스윕의
    min |I_drain|이고 그 스윕이 없으면 null이다. 읽기 항목이 있는 실행에만 `reads`(셀 V_th), 동작 시퀀스 항목이 있는 실행에만 `sequences`를 더한다.
    """
    device = run.device
    if device.get("kind") != "mosfet":
        raise ExtractionError("MOSFET 실행이 아니라 추출할 수 없다")
    i_crit = critical_current(device["L"], device["W"])
    i_floor = noise_floor(run)
    linear = linear_gate_sweep(run.meta)
    sweeps = {
        decl["name"]: _extract_sweep(run, decl, i_crit, i_floor)
        for decl in run.meta["sweeps"]
        if decl["contact"] == device["roles"]["gate"] and decl["to"] > decl["from"]
    }
    i_leak = None
    if linear is not None and sweeps[linear]["points"]:
        i_leak = leakage_current(sweep_curve(run, next(d for d in run.meta["sweeps"] if d["name"] == linear))[2])
    reads = {decl["name"]: _extract_read(run, decl) for decl in run.meta["sweeps"] if "read" in decl}
    sequences = {decl["name"]: _extract_sequence(run, decl) for decl in run.meta["sweeps"] if "sequence" in decl}
    return {
        "schema_version": SCHEMA_VERSION,
        "kind": KIND,
        # cell은 스트링 실행(run.json device에 cell이 있을 때)만
        "device": {key: device[key] for key in ("kind", "channel", "L", "t_ox", "W", "C_ox", "cell") if key in device},
        "i_crit": i_crit,
        "i_floor": i_floor,
        "i_leak": i_leak,
        "linear_sweep": linear,
        "sweeps": sweeps,
        **({"reads": reads} if reads else {}),
        **({"sequences": sequences} if sequences else {}),
    }


def write_extraction(run_dir: str | Path) -> Path:
    """run_dir/extract.json을 쓴다(UTF-8, NaN 없음)."""
    run_dir = Path(run_dir)
    path = run_dir / "extract.json"
    path.write_text(
        json.dumps(extract_run(load_run(run_dir)), ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8"
    )
    return path


def load_extraction(run_dir: str | Path) -> dict:
    """run_dir/extract.json을 읽는다. 파일이 없으면 결과 파일에서 `extract_run`으로 만든다(쓰지는 않는다)."""
    path = Path(run_dir) / "extract.json"
    if path.is_file():
        try:
            doc = json.loads(path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, UnicodeDecodeError) as exc:
            raise ExtractionError(f"{path}: extract.json을 읽을 수 없다(형식이 틀렸다: {exc})") from exc
        if not isinstance(doc, dict):
            raise ExtractionError(f"{path}: extract.json을 읽을 수 없다(형식이 틀렸다: 최상위가 객체가 아니다)")
        if doc.get("kind") != KIND:
            raise ExtractionError(f"{path}: extract.json을 읽을 수 없다(형식이 틀렸다: kind가 {KIND}가 아니다)")
        return doc
    return extract_run(load_run(run_dir))
