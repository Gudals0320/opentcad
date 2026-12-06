"""스크립트 에이전트(examples/agent/scripted_agent.py)의 탐색 알고리즘과 결론 스키마. DEVSIM·하위 프로세스 없음.

가짜 evaluate = 바닥 + 지수 곡선 f(s) = F + A·exp(−(s − 20)/λ). A·λ는 두 점 ΔV(20)·ΔV(60)에서 구한다.
"""

from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path

import pytest

AGENT = Path(__file__).resolve().parent.parent / "examples" / "agent"
_spec = importlib.util.spec_from_file_location("scripted_agent", AGENT / "scripted_agent.py")
agent = importlib.util.module_from_spec(_spec)
sys.modules["scripted_agent"] = agent  # pydantic 모델의 전방 참조 풀이
_spec.loader.exec_module(agent)

S_MIN, S_MAX, G, T = 20.0, 240.0, 0.5, 5e-3
F, DV20, DV60 = 0.4934e-3, 32.63e-3, 2.18e-3


def curve(floor=F, dv20=DV20, dv60=DV60):
    a = dv20 - floor
    lam = 40.0 / math.log(a / (dv60 - floor))
    return lambda s: floor + a * math.exp(-(s - 20.0) / lam)


class Fake:
    """evaluate(spacing) 대역. fail에 든 간격은 status failed, 부른 간격을 차례로 기록한다."""

    def __init__(self, f, fail=()):
        self.f, self.fail, self.calls = f, set(fail), []

    def __call__(self, s):
        self.calls.append(s)
        return ("failed", None) if s in self.fail else ("ok", self.f(s))


def run(fake, budget=7, target=T):
    return agent.search(fake, s_min=S_MIN, s_max=S_MAX, g=G, target=target, budget=budget)


def grid_answer(f):
    """격자 g 위에서 f ≤ T인 최소 간격(f 단조 감소)."""
    s = S_MIN
    while f(s) > T:
        s += G
    return s


def test_found_certified():
    f = curve()
    fake = Fake(f)
    c = run(fake)
    assert c.status == "found"
    lo, hi = c.answer.bracket_nm
    assert hi - lo == G and c.answer.min_spacing_nm == hi == grid_answer(f)
    assert f(hi) <= T < f(lo) and c.answer.certified
    assert c.budget.used == len(fake.calls) <= 7 and c.budget.failures == 0
    assert fake.calls[:4] == [240.0, 120.0, 60.0, 30.0]
    assert [p.spacing_nm for p in c.curve] == sorted(set(fake.calls))
    agent.Conclusion.model_validate_json(c.model_dump_json())


def test_at_range_minimum():
    fake = Fake(curve(floor=0.1e-3, dv20=0.9 * T, dv60=0.2e-3))
    c = run(fake)
    assert c.status == "at_range_minimum"
    assert fake.calls == [240.0, 120.0, 60.0, 30.0, 20.0]
    assert c.answer.min_spacing_nm == S_MIN and c.answer.certified


def test_infeasible():
    fake = Fake(curve(floor=2 * T, dv20=10 * T, dv60=3 * T))
    c = run(fake)
    assert c.status == "infeasible" and c.answer is None
    assert fake.calls == [240.0]


def test_budget_exhausted():
    c = run(Fake(curve()), budget=4)
    assert c.status == "budget_exhausted"
    assert c.budget.used == 4 and not c.answer.certified
    assert c.answer.bracket_nm == [30.0, 60.0]


def test_failed_twice_no_repeat():
    f = curve()
    fake = Fake(f, fail={s * G for s in range(int(30 / G) + 1, int(60 / G))})  # 좁히기 탐침이 모두 실패
    c = run(fake)
    assert c.status == "failed" and c.answer is None
    assert c.budget.failures == 2
    assert len(fake.calls) == len(set(fake.calls)) == 6
    a = fake.calls[4]
    assert fake.calls[5] == a + G  # 실패 뒤 다음 탐침 a + g


def test_flat_floor_bisects():
    step = lambda s: 3 * T if s < 45.0 else F  # noqa: E731, ΔV(hi) − 바닥 = 0
    c = run(Fake(step))
    narrow = [e for e in c.evaluations if e.rule != "ladder"]
    assert narrow and all(e.rule == "bisect" for e in narrow)
    assert narrow[0].spacing_nm == 45.0  # (30 + 60)/2


def test_deterministic_bytes():
    assert run(Fake(curve())).model_dump_json(indent=2) == run(Fake(curve())).model_dump_json(indent=2)


def test_schema_matches_committed(capsysbinary):
    assert agent.main(["--schema"]) == 0
    out = capsysbinary.readouterr().out
    assert out == (AGENT / "conclusion.schema.json").read_bytes().replace(b"\r\n", b"\n")
    assert agent.main(["--check-schema"]) == 0


def test_ladder_failure_skips_point():
    f = curve()
    fake = Fake(f, fail={120.0})
    c = run(fake)
    assert fake.calls[:3] == [240.0, 120.0, 60.0]
    assert c.budget.failures == 1 and c.status == "found"
    assert c.answer.min_spacing_nm == grid_answer(f)


@pytest.mark.parametrize("request_, ok", [
    ({"spacing_nm": 30.0, "n_wl": 3, "cell": 1, "pattern": "330"}, True),
    ({"spacing_nm": 30.0, "n_wl": 3, "pattern": "330"}, False),
])
def test_request_matches_input_schema(request_, ok):
    schema = {"properties": dict.fromkeys(["spacing_nm", "n_wl", "cell", "pattern"], {}),
              "required": ["spacing_nm", "n_wl", "cell", "pattern"]}
    assert (agent.request_mismatch(schema, request_) is None) == ok
