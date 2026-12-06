"""동작 시퀀스 카드 SM5-1·SM5-2a·SM5-2b·SM5-3(멀티셀 M5 할 일 8, 정한 사양 J). DEVSIM 없음.

합성 걸음은 fn_tunneling.md 식 F1(J = A E² exp(−B/E))과 식 F6(Heun 갱신 q_{n+1} = q_n + ½(i_n + i_end_n)Δt)으로, 합성 체크포인트
V_th는 식 F7 닫힌 꼴(E(t) = B/ln(e^{B/E0} + kBt), k = 2πA·K_λ/S')로 입력에서 다시 계산한다. 셀 기하는 test_fn_analytic의 MACARONI 발췌다.
"""

from __future__ import annotations

import copy
import math

import numpy as np
import pytest
from test_fn_analytic import NM, _cell_meta

from opentcad.physics.fn_tunneling import fn_coefficients, read_times
from opentcad.verify.analytic import fn_stack_from_meta
from opentcad.verify.cards_sequence import (
    CARDS_SM5,
    SequenceData,
    card_sm5_1,
    card_sm5_2a,
    card_sm5_2b,
    card_sm5_3,
)

A, B = fn_coefficients(3.1, 0.42)
LONG = _cell_meta((100, 600))  # L_g 500 nm ≥ 10 × (r_g − r_a) = 190 nm(Q1)
SHORT = _cell_meta((40, 70))  # L_g 30 nm
STACK = fn_stack_from_meta(LONG)
L_G = 500 * NM
V_G, T_PROGRAM, V_TH0 = 18.0, 1e-4, 0.5
N_STEPS = 12
OPS = [{"op": "read"}, {"op": "program", "gate": V_G, "t": T_PROGRAM, "checkpoints": "decade"}, {"op": "read"}]
CELL = LONG["structure"]["contacts"][0]["name"]
# 첫 걸음 전계: V_0 = 0.68 V(표면 전위 어림)인 t = 0 전계 E0 = (V_G − V_0)/(r_a S')(식 F7)
E0 = (V_G - 0.68) / (STACK.r_a * STACK.s_prime)


def _current(e: np.ndarray, b: float, eta: float) -> np.ndarray:
    """program 걸음의 Σf0 = −η·2π r_a L_g·A E² exp(−b/E)(식 F1, 전자가 쌓여 음)."""
    return -eta * 2.0 * math.pi * STACK.r_a * L_G * A * e**2 * np.exp(-b / e)


def _program_rows(b: float = B, eta: float = 1.0) -> tuple[dict[str, np.ndarray], float]:
    """program op 걸음 N_STEPS개와 op 끝 Σλ. i_end_n = 다음 걸음의 i_total이고 q_start는 식 F6 Heun 갱신으로 쌓는다."""
    e = np.linspace(E0, 0.8 * E0, N_STEPS + 1)
    i = _current(e, b, eta)
    dt = np.geomspace(1e-10, T_PROGRAM / 10, N_STEPS)
    q = np.concatenate([[0.0], np.cumsum(0.5 * (i[:-1] + i[1:]) * dt)])
    series = {"op_index": np.full(N_STEPS, 1), "q_start": q[:-1], "i_total": i[:-1], "i_end": i[1:], "dt": dt,
              "e_center": e[:-1]}
    return series, float(q[-1])


def _f7(times: np.ndarray) -> np.ndarray:
    """식 F7 ΔV(t), V_0 = V_G − E0·r_a·S'(첫 걸음 전계)."""
    scale = STACK.r_a * STACK.s_prime
    k = 2.0 * math.pi * A * STACK.k_lambda / STACK.s_prime
    e_t = B / np.log(np.exp(B / E0) + k * B * times)
    return (E0 - e_t) * scale


def _data(meta: dict = LONG, *, b: float = B, eta: float = 1.0, dv_scale: float = 1.0) -> SequenceData:
    """read → program(decade) → read 합성. 체크포인트 V_th = V_th0 + dv_scale × ΔV_F7(t)."""
    series, q_end = _program_rows(b, eta)
    times = [*read_times(T_PROGRAM), T_PROGRAM]
    checkpoints = [{"index": 0, "op_index": 0, "t_op": None, "q_total": 0.0, "identity_rel": 0.0}]
    checkpoints += [{"index": n + 1, "op_index": 1, "t_op": t, "q_total": 0.0, "identity_rel": 0.0}
                    for n, t in enumerate(times[:-1])]
    checkpoints.append({"index": len(times), "op_index": 2, "t_op": None, "q_total": q_end, "identity_rel": 0.0})
    vth = [V_TH0, *(V_TH0 + dv_scale * _f7(np.array(times)))]
    decl = {"name": "pe", "sequence": {"cell": CELL, "ops": OPS, "model": {"A": A, "B": B}, "checkpoints": checkpoints}}
    return SequenceData(meta, decl, series, V_TH0, [float(v) for v in vth])


def test_정확한_FN_걸음에서_SM5_1이_0에_가깝게_통과한다():
    card = card_sm5_1(_data())
    assert card.passed is True
    assert card.value <= 1e-9
    assert card.details["fit"]["eta"] == pytest.approx([1.0, 1.0], rel=1e-9)


def test_B를_5퍼센트_바꾼_합성에서_SM5_1이_실패한다():
    card = card_sm5_1(_data(b=1.05 * B))
    assert card.passed is False
    assert card.value == pytest.approx(0.05, rel=1e-6)


def test_η_0_85인_합성에서_SM5_1이_η_범위로_실패한다():
    card = card_sm5_1(_data(eta=0.85))
    assert card.passed is False
    assert card.value <= CARDS_SM5["SM5-1"][1]
    assert card.details["checks"] == {"slope": True, "eta_band": False}


def test_짧은_게이트에서_SM5_1과_SM5_3은_Q1으로_해당_없음이다():
    data = _data(SHORT)
    for card in (card_sm5_1(data), card_sm5_3(data)):
        assert card.passed is None
        assert card.details["reason"].startswith("Q1")


def test_Heun_합성에서_SM5_2a와_SM5_2b가_통과하고_틀어진_항등식은_SM5_2a가_잡는다():
    data = _data()
    a, b = card_sm5_2a(data), card_sm5_2b(data)
    assert a.passed is True and a.value <= 1e-12
    assert set(a.details["terms"]) == {*(f"checkpoint {c['index']}" for c in data.checkpoints), "op 1"}
    assert b.passed is True and b.value <= 1e-12

    broken = copy.deepcopy(data.decl)
    broken["sequence"]["checkpoints"][-1]["identity_rel"] = 1e-6
    card = card_sm5_2a(SequenceData(data.meta, broken, data.series, data.vth0, data.vth))
    assert card.passed is False and card.value == 1e-6


def test_i_total을_1_1배로_바꾸면_SM5_2b가_실패한다():
    data = _data()
    series = {**data.series, "i_total": 1.1 * data.series["i_total"]}
    card = card_sm5_2b(SequenceData(data.meta, data.decl, series, data.vth0, data.vth))
    assert card.passed is False
    assert card.value == pytest.approx(0.1, rel=1e-9)


def test_retain_하나만_있는_합성에서_SM5_2b는_건너뛴다():
    n = 5
    series = {"op_index": np.zeros(n, dtype=int), "q_start": np.full(n, -1e-17), "i_total": np.zeros(n),
              "i_end": np.zeros(n), "dt": np.full(n, 1.0), "e_center": np.full(n, 1e5)}
    decl = {"name": "pe", "sequence": {"cell": CELL, "ops": [{"op": "retain", "gate": 0.0, "t": 5.0, "checkpoints": "none"}],
                                       "model": {"A": A, "B": B}, "checkpoints": []}}
    data = SequenceData(LONG, decl, series, None, [])
    card = card_sm5_2b(data)
    assert card.passed is None
    assert card.details["skipped"] == {"op 0": "q_start[N−1] = q_start[0]"}
    assert card_sm5_1(data).passed is None and card_sm5_3(data).passed is None  # program op가 없다


def test_체크포인트_V_th가_식_F7_더하기_2퍼센트면_SM5_3이_통과하고_5퍼센트면_실패한다():
    times = np.array([*read_times(T_PROGRAM), T_PROGRAM])
    assert (_f7(times) >= 0.2).sum() >= 2  # 판정하는 점(ΔV ≥ 0.2 V)이 있다

    passed = card_sm5_3(_data(dv_scale=1.02))
    assert passed.passed is True
    assert passed.value == pytest.approx(0.02, rel=1e-9)
    assert passed.details["checks"]["saturation"] is True
    assert passed.details["v_0"] == pytest.approx(0.68, abs=1e-12)

    failed = card_sm5_3(_data(dv_scale=1.05))
    assert failed.passed is False
    assert failed.value == pytest.approx(0.05, rel=1e-9)
    assert failed.details["checks"] == {"analytic": False, "saturation": True}
