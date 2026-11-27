"""I-V 곡선에서 V_th·SS·이동도·DIBL·Ion/Ioff를 뽑는 순수 함수(numpy만).

devsim·verify·run을 가져오지 않고 파일도 읽고 쓰지 않는다. 입력은 같은 길이의 배열이고 V_g는 오름차순이다.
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
I_d ≤ 0인 점은 log10 전에 빠지는데, 빠진 수는 `nonpositive_count`로 얻는다. extract_run(할 일 9)이 SS·V_th 값과 함께 기록한다(D-16).
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence

import numpy as np

# 고정 바이어스를 같은 값으로 보는 허용치 [V] (D-15)
BIAS_TOLERANCE = 1e-9
# 선형 영역 드레인 전압 [V] (testing 3단계·§0.8)
LINEAR_DRAIN_VOLTAGE = 0.05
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
    """|V_g − target|이 가장 작은 점 번호(같으면 작은 번호)."""
    return int(np.argmin(np.abs(np.asarray(vg, dtype=float) - target)))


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
