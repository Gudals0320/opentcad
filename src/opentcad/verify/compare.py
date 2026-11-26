"""점별 전류 비교 규칙: 잡음 바닥(docs/testing.md §0.3)과 점별 비교(§0.4, S1-8 변형).

결과 파일(opentcad.results.Run)만 읽는다. devsim과 솔버를 부르지 않는다.
전류는 각 스윕이 올리는 전극의 전체 전류이고(run.json sweeps[].contact), 바이어스 값은
스윕 전극 전압에서 다른 전극 전압을 뺀 값이다.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from opentcad.results import Run, Sweep

FLOOR_FACTOR = 1000.0  # §0.4 제외 문턱 = 1000 * max(I_floor,A, I_floor,B)
POINTWISE_FACTOR = 1e7  # S1-8 제외 문턱 = 1e7 * 점별 바닥
MIN_COVERAGE = 0.8  # 스윕마다(열평형 점 제외) 이 비율 이상 비교되어야 한다
BIAS_TOL = 1e-9  # 같은 점으로 보는 바이어스 차, V

NOISE_REASON = "잡음 바닥 아래"
STATUS_OK = "ok"
STATUS_NOISE = "비교 불가(잡음)"
STATUS_MISSING = "점 누락"


@dataclass
class Comparison:
    """compare_currents 결과.

    per_sweep[이름]: compared(비교한 점), excluded([(점, 까닭)]), missing(비교 안 된 점), coverage,
    e({점: e_k}), bias({점: V}), thresholds({점: 제외 문턱}), min_abs_ref(비교한 점 중 최소 |I_B|),
    status. e_max는 비교한 점 전체의 최댓값(비교한 점이 없으면 None).
    """

    per_sweep: dict[str, dict]
    e_max: float | None
    status: str
    floor_a: float
    floor_b: float
    pointwise: bool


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


def _bias(sweep: Sweep, row: int) -> dict[str, float]:
    return {c: float(sweep.columns[f"V_{c}"][row]) for c in _contacts(sweep)}


def compare_currents(a: Run, b: Run, *, pointwise: bool = False) -> Comparison:
    """A(대상)와 B(기준)를 같은 스윕·같은 point 번호끼리 비교한다. e_k = |I_A - I_B| / |I_B|.

    기본(§0.4): |I_B,k| < 1000 * max(I_floor,A, I_floor,B)인 점을 제외한다.
    pointwise=True(S1-8): 점별 바닥 floor_k = max over {A, B}(max_c|I_c(0 V)|, |Σ_c I_c(V_k)|)를 쓰고
    문턱은 1e7 * floor_k.
    덮개 = 비교한 점 / (계획 격자 점 수 - 열평형 점 수). 저장 안 된 점과 한쪽에만 있는 점은 비교 안 된 것(missing)이다.
    같은 점의 바이어스가 BIAS_TOL V보다 다르면 ValueError.
    """
    floor_a, floor_b = noise_floor(a), noise_floor(b)
    zero_a, zero_b = _zero_level(a), _zero_level(b)
    per_sweep: dict[str, dict] = {}
    for decl in a.meta["sweeps"]:
        name, contact = decl["name"], decl["contact"]
        if name not in b.sweeps:
            raise ValueError(f"스윕 {name}이 기준 실행에 없다")
        sa, sb = a.sweeps[name], b.sweeps[name]
        rows_a = {int(p): i for i, p in enumerate(sa.columns["point"])}
        rows_b = {int(p): i for i, p in enumerate(sb.columns["point"])}
        zeros = zero_bias_points(sa) | zero_bias_points(sb)
        grid = [k for k in range(decl["n_requested"]) if k not in zeros]
        kcl_a, kcl_b = _kcl_sums(sa), _kcl_sums(sb)

        compared: list[int] = []
        excluded: list[tuple[int, str]] = []
        missing: list[int] = []
        e: dict[int, float] = {}
        bias: dict[int, float] = {}
        thresholds: dict[int, float] = {}
        for k in grid:
            if k not in rows_a or k not in rows_b:
                missing.append(k)
                continue
            ra, rb = rows_a[k], rows_b[k]
            va, vb = _bias(sa, ra), _bias(sb, rb)
            for c in va.keys() & vb.keys():
                if abs(va[c] - vb[c]) > BIAS_TOL:
                    raise ValueError(f"스윕 {name} 점 {k}의 바이어스가 다르다: {c} {va[c]!r} V 대 {vb[c]!r} V")
            bias[k] = va[contact] - sum(v for c, v in va.items() if c != contact)
            if pointwise:
                floor_k = max(max(zero_a, kcl_a[ra]), max(zero_b, kcl_b[rb]))
                threshold = POINTWISE_FACTOR * floor_k
            else:
                threshold = FLOOR_FACTOR * max(floor_a, floor_b)
            thresholds[k] = threshold
            i_a = float(sa.columns[f"I_{contact}"][ra])
            i_b = float(sb.columns[f"I_{contact}"][rb])
            if abs(i_b) < threshold:
                excluded.append((k, NOISE_REASON))
                continue
            compared.append(k)
            e[k] = abs(i_a - i_b) / abs(i_b)

        coverage = len(compared) / len(grid) if grid else 0.0
        if missing:
            status = STATUS_MISSING
        elif not compared or coverage < MIN_COVERAGE:
            status = STATUS_NOISE
        else:
            status = STATUS_OK
        per_sweep[name] = {
            "compared": compared,
            "excluded": excluded,
            "missing": missing,
            "coverage": coverage,
            "e": e,
            "bias": bias,
            "thresholds": thresholds,
            "min_abs_ref": min((abs(float(sb.columns[f"I_{contact}"][rows_b[k]])) for k in compared), default=None),
            "status": status,
        }

    statuses = [entry["status"] for entry in per_sweep.values()]
    if STATUS_MISSING in statuses:
        status = STATUS_MISSING
    elif STATUS_NOISE in statuses or not statuses:
        status = STATUS_NOISE
    else:
        status = STATUS_OK
    values = [v for entry in per_sweep.values() for v in entry["e"].values()]
    return Comparison(per_sweep=per_sweep, e_max=max(values) if values else None, status=status,
                      floor_a=floor_a, floor_b=floor_b, pointwise=pointwise)
