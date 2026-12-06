"""멀티셀 M5 동작 시퀀스 카드 SM5-1·SM5-2a·SM5-2b·SM5-3(계획 mc-m5 할 일 8, "정한 사양 J"). devsim을 import하지 않는다.

동작 시퀀스 항목(run.json `sweeps[]`의 `sequence`, results/format.md "동작 시퀀스(sequence)")이 있는 MOSFET 실행에만
`verify.cards.run_cards`가 S3·SM1-2 카드 뒤에 붙인다. 식 번호는 physics/fn_tunneling.md다.

SM5-1: 첫 program op 걸음의 x = 1/e_center, y = ln(|i_total|/e_center²) 최소제곱(`extraction.fn_fit`, 식 F1), 값 = |slope/(−B) − 1|.
       추가 조건 η_n = |i_total|/(2π r_a L_g J(e_center)) ∈ [0.90, 1.02] 모든 걸음. 전제 Q1(`analytic.long_gate`)과 걸음 ≥ 10.
SM5-2a: max(체크포인트마다 run.json `identity_rel`(= |qΣN_iV_i(DEVSIM FixedCharge·Pappus) − Σλ_j| / Σ|λ_j|),
        op마다 |Σ_n ½(i_total_n + i_end_n)dt_n − (Σλ_끝 − Σλ_시작)| / max(|Σλ_끝|, |Σλ_시작|)(식 F6)). seq.csv에는 칸별 λ가 없어
        op 항의 분모는 |Σλ| ≤ Σ|λ|를 쓴다(값이 커지는 쪽). 분모가 0이면 그 항 0. Σλ_끝은 다음 op 첫 걸음의 q_start, 없으면 바로 뒤
        read op 체크포인트의 q_total이다. 둘 다 없는 op(시퀀스 마지막 op)는 항이 없다(details `unpaired_ops`).
SM5-2b: op마다(걸음 ≥ 3, q_start[N−1] ≠ q_start[0]) |Σ_{n<N−1} ½(i_total_n + i_total_{n+1})dt_n / (q_start[N−1] − q_start[0]) − 1|의 최댓값.
        조건에 맞는 op가 없으면 해당 없음.
SM5-3: 첫 program op의 decade 체크포인트와 바로 뒤 read op 체크포인트 가운데 ΔV_sim = V_th − V_th0 ≥ 0.2 V인 것마다
       |ΔV_sim/ΔV_F7 − 1|의 최댓값(식 F7, V_0 = V_G − e_center(첫 걸음)·r_a·S', `analytic.fn_v0`). 추가 조건 포화: 그 점들(시각 차례)의
       마지막 세 점에서 decade당 증분 ΔV/Δlog10 t가 줄어든다. 전제 Q1.
V_th는 extract.json `sequences`(셀 읽기와 같은 정전류법)에서 읽는다. 읽지 못하거나 값이 없으면 판정 못 함(passed False)이다.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from opentcad.physics.fn_tunneling import CylStack
from opentcad.results import ResultsError, Run
from opentcad.results.extraction import ExtractionError, fn_fit, load_extraction
from opentcad.verify.analytic import fn_program_transient, fn_stack_from_meta, fn_v0, long_gate
from opentcad.verify.card import Card, card_factory, unjudged

# id -> (제목, 허용치, 단위). 값은 계획 mc-m5 "정한 사양 J"와 같다.
CARDS_SM5: dict[str, tuple[str, float, str]] = {
    "SM5-1": ("FN 기울기", 0.03, "상대"),
    "SM5-2a": ("전하 항등식(적분 대 상태)", 1e-9, "상대"),
    "SM5-2b": ("사다리꼴 대 상태", 1e-2, "상대"),
    "SM5-3": ("1D 원통 FN 해석", 0.03, "상대"),
}
ETA_BAND = (0.90, 1.02)  # SM5-1 η 범위
MIN_FIT_STEPS = 10  # SM5-1 전제: 첫 program op 걸음 수
MIN_TRAPEZOID_STEPS = 3  # SM5-2b: op 걸음 수
DV_MIN = 0.2  # SM5-3: 판정하는 ΔV_sim 하한(V)
SATURATION_POINTS = 3  # SM5-3 포화 조건을 보는 마지막 점 수

_card = card_factory(CARDS_SM5)


@dataclass(frozen=True)
class SequenceData:
    """카드가 읽는 시퀀스 항목 하나: run.json 전체, 그 sweeps[] 항목, seq.csv 열, V_th0와 체크포인트 차례의 V_th(없으면 None)."""

    meta: dict
    decl: dict
    series: dict[str, np.ndarray]
    vth0: float | None
    vth: list[float | None]

    @property
    def ops(self) -> list[dict]:
        return self.decl["sequence"]["ops"]

    @property
    def checkpoints(self) -> list[dict]:
        return self.decl["sequence"]["checkpoints"]

    def rows(self, op_index: int) -> np.ndarray:
        """op 하나의 seq.csv 행 번호(걸음 차례)."""
        return np.flatnonzero(self.series["op_index"] == op_index)

    def first_program(self) -> int | None:
        return next((k for k, op in enumerate(self.ops) if op["op"] == "program"), None)

    def _gate(self) -> dict:
        cell = self.decl["sequence"]["cell"]
        return next(c for c in self.meta["structure"]["contacts"] if c["name"] == cell)

    def gate_length(self) -> float:
        """셀 gate 전극 y 구간 길이 L_g(cm)."""
        y0, y1 = self._gate()["y"]
        return float(y1) - float(y0)

    def long_gate(self) -> str | None:
        """Q1(SM1과 같은 `long_gate`): L_g ≥ 10 × (gate x − 반도체 영역 바깥면 r_a)이면 None, 아니면 까닭."""
        semi = next(r for r in self.meta["structure"]["regions"] if r["name"] == self.meta["device"]["semiconductor_region"])
        return long_gate(self.gate_length(), float(self._gate()["x"]), float(semi["x"][1]))

    def stack(self) -> CylStack:
        """run.json 구조·파라미터의 원통 FN 스택(`analytic.fn_stack_from_meta`). 형식이 틀리면 ValueError(판정 못 함)."""
        try:
            return fn_stack_from_meta(self.meta)
        except (TypeError, StopIteration, IndexError) as exc:
            raise ValueError(f"run.json 구조·파라미터에서 원통 스택을 만들 수 없다: {type(exc).__name__}") from None


def _program_premise(seq: SequenceData) -> tuple[int | None, str | None]:
    """(첫 program op 번호, 해당 없음 까닭). SM5-1·SM5-3이 함께 쓴다: program op가 없거나 Q1을 어기면 까닭이 있다."""
    k = seq.first_program()
    if k is None:
        return None, "program op가 없다"
    return k, seq.long_gate()


@_card("SM5-1")
def card_sm5_1(seq: SequenceData):
    k, reason = _program_premise(seq)
    if reason is not None:
        return None, None, {"reason": reason}
    rows = seq.rows(k)
    if len(rows) < MIN_FIT_STEPS:
        return None, None, {"reason": f"첫 program op(ops[{k}]) 걸음 {len(rows)} < {MIN_FIT_STEPS}"}
    model, stack, length = seq.decl["sequence"]["model"], seq.stack(), seq.gate_length()
    fit = fn_fit(seq.series["e_center"][rows], seq.series["i_total"][rows], a=model["A"], b=model["B"], r_a=stack.r_a,
                 length=length)
    value = abs(fit["slope_rel_error"])
    checks = {"slope": value <= CARDS_SM5["SM5-1"][1], "eta_band": ETA_BAND[0] <= fit["eta"][0] and fit["eta"][1] <= ETA_BAND[1]}
    details = {"op_index": k, "fit": fit, "eta_band": list(ETA_BAND), "gate_length": length, "checks": checks}
    failed = [key for key, ok in checks.items() if not ok]
    if failed:
        details["reason"] = "통과하지 못한 조건: " + ", ".join(failed)
    return not failed, value, details


def _op_end_charge(seq: SequenceData, k: int) -> float | None:
    """op k 끝의 Σλ: 다음 op 첫 걸음의 q_start, 없으면 바로 뒤 read op 체크포인트의 q_total, 둘 다 없으면 None."""
    after = seq.rows(k + 1)
    if len(after):
        return float(seq.series["q_start"][after[0]])
    if k + 1 < len(seq.ops) and seq.ops[k + 1]["op"] == "read":
        return next((float(c["q_total"]) for c in seq.checkpoints if c["op_index"] == k + 1), None)
    return None


@_card("SM5-2a")
def card_sm5_2a(seq: SequenceData):
    s = seq.series
    terms = {f"checkpoint {c['index']}": float(c["identity_rel"]) for c in seq.checkpoints}
    unpaired = []
    for k, op in enumerate(seq.ops):
        rows = seq.rows(k)
        if op["op"] == "read" or not len(rows):
            continue
        q_end = _op_end_charge(seq, k)
        if q_end is None:
            unpaired.append(k)
            continue
        q_start = float(s["q_start"][rows[0]])
        flux = float(np.sum(0.5 * (s["i_total"][rows] + s["i_end"][rows]) * s["dt"][rows]))  # 식 F6 Heun 갱신의 합
        scale = max(abs(q_end), abs(q_start))
        terms[f"op {k}"] = abs(flux - (q_end - q_start)) / scale if scale else 0.0
    details = {"terms": terms, "unpaired_ops": unpaired}
    if not terms:
        return None, None, {**details, "reason": "체크포인트도 끝 상태를 아는 op도 없다"}
    value = max(terms.values())
    return value <= CARDS_SM5["SM5-2a"][1], value, details


@_card("SM5-2b")
def card_sm5_2b(seq: SequenceData):
    s = seq.series
    values, skipped = {}, {}
    for k, op in enumerate(seq.ops):
        if op["op"] == "read":
            continue
        rows = seq.rows(k)
        q = s["q_start"][rows]
        if len(rows) < MIN_TRAPEZOID_STEPS:
            skipped[f"op {k}"] = f"걸음 {len(rows)} < {MIN_TRAPEZOID_STEPS}"
            continue
        if q[-1] == q[0]:
            skipped[f"op {k}"] = "q_start[N−1] = q_start[0]"
            continue
        i, dt = s["i_total"][rows], s["dt"][rows]
        trapezoid = float(np.sum(0.5 * (i[:-1] + i[1:]) * dt[:-1]))
        values[f"op {k}"] = abs(trapezoid / float(q[-1] - q[0]) - 1.0)
    details = {"per_op": values, "skipped": skipped}
    if not values:
        return None, None, {**details, "reason": f"걸음 ≥ {MIN_TRAPEZOID_STEPS}이고 상태가 바뀐 op가 없다"}
    value = max(values.values())
    return value <= CARDS_SM5["SM5-2b"][1], value, details


def _per_decade_increments(times: np.ndarray, dv: np.ndarray) -> list[float]:
    return [float((dv[n + 1] - dv[n]) / math.log10(times[n + 1] / times[n])) for n in range(len(times) - 1)]


@_card("SM5-3")
def card_sm5_3(seq: SequenceData):
    k, reason = _program_premise(seq)
    if reason is not None:
        return None, None, {"reason": reason}
    rows = seq.rows(k)
    if not len(rows):
        raise ValueError(f"첫 program op(ops[{k}])의 걸음이 없다")
    op, model, stack = seq.ops[k], seq.decl["sequence"]["model"], seq.stack()
    follows_read = k + 1 < len(seq.ops) and seq.ops[k + 1]["op"] == "read"
    points = [(float(c["t_op"]), n) for n, c in enumerate(seq.checkpoints) if c["op_index"] == k and c["t_op"] is not None]
    points += [(float(op["t"]), n) for n, c in enumerate(seq.checkpoints) if follows_read and c["op_index"] == k + 1]
    if seq.vth0 is None:
        raise ValueError("V_th0가 없다")
    missing = [seq.checkpoints[n]["index"] for _, n in points if seq.vth[n] is None]
    if missing:
        raise ValueError(f"V_th가 없는 체크포인트: {missing}")
    if not points:
        raise ValueError(f"첫 program op(ops[{k}])의 decade 체크포인트도 뒤 read op도 없다")
    points.sort()
    times = np.array([t for t, _ in points])
    dv_sim = np.array([seq.vth[n] - seq.vth0 for _, n in points])
    v_0 = fn_v0(float(op["gate"]), float(seq.series["e_center"][rows[0]]), stack)
    dv_f7 = fn_program_transient(float(op["gate"]), v_0, times, model["A"], model["B"], stack)  # 식 F7
    judged = dv_sim >= DV_MIN
    table = [{"index": seq.checkpoints[n]["index"], "t": float(t), "dv_sim": float(a), "dv_f7": float(b)}
             for (t, n), a, b in zip(points, dv_sim, dv_f7, strict=True)]
    details: dict = {"op_index": k, "v_0": v_0, "vth0": seq.vth0, "points": table, "dv_min": DV_MIN}
    if not judged.any():
        raise ValueError(f"ΔV_sim ≥ {DV_MIN} V인 체크포인트가 없다(최대 {float(dv_sim.max()):.4g} V)")
    value = float(np.max(np.abs(dv_sim[judged] / dv_f7[judged] - 1.0)))
    increments = _per_decade_increments(times[-SATURATION_POINTS:], dv_sim[-SATURATION_POINTS:])
    saturating = len(times) >= SATURATION_POINTS and all(b < a for a, b in zip(increments, increments[1:]))
    checks = {"analytic": value <= CARDS_SM5["SM5-3"][1], "saturation": saturating}
    details.update(checks=checks, increments_per_decade=increments)
    failed = [key for key, ok in checks.items() if not ok]
    if failed:
        details["reason"] = "통과하지 못한 조건: " + ", ".join(failed)
    return not failed, value, details


def sequence_data(run: Run, decl: dict) -> SequenceData:
    """결과 폴더에서 시퀀스 항목 하나의 카드 입력을 만든다(seq.csv, extract.json `sequences`). 못 읽으면 ResultsError·ExtractionError."""
    name = decl["name"]
    extracted = load_extraction(run.path).get("sequences", {}).get(name)
    if extracted is None:
        raise ExtractionError(f"extract.json sequences에 {name}이 없다")
    vth = [c["vth"].get("value") for c in extracted["checkpoints"]]
    return SequenceData(run.meta, decl, run.sequence_series(name), extracted["vth0"], vth)


def run_cards_sequence(d: Run) -> list[Card]:
    """동작 시퀀스 항목이 있으면 [SM5-1, SM5-2a, SM5-2b, SM5-3], 없으면 빈 목록. 구조 검사가 시퀀스 항목을 하나로 정한다."""
    decl = next((s for s in d.meta["sweeps"] if "sequence" in s), None)
    if decl is None:
        return []
    try:
        seq = sequence_data(d, decl)
    except ResultsError as exc:
        return [unjudged(CARDS_SM5, card_id, f"시퀀스 결과를 읽을 수 없다: {exc.reason}") for card_id in CARDS_SM5]
    except ExtractionError as exc:
        return [unjudged(CARDS_SM5, card_id, f"시퀀스 추출을 읽을 수 없다: {exc}") for card_id in CARDS_SM5]
    return [card_sm5_1(seq), card_sm5_2a(seq), card_sm5_2b(seq), card_sm5_3(seq)]
