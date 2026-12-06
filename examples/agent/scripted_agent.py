"""결정적 스크립트 에이전트: `sim tool`만 불러 "ΔV_th ≤ 목표인 최소 WL 간격"을 찾는다(LLM 없음).

흐름: `sim tool --list` → `sim tool describe --json {}` → evaluate_interference 여러 번 → `<out>/conclusion.json`과
`<out>/transcript.jsonl`. opentcad를 import하지 않고 파일도 직접 읽지 않는다(도구 stdout JSON만 쓴다).
질문은 고정이다: n_wl 3, cell 1(wl1), pattern "330", 목표 ΔV_th ≤ T(``--target-mv``, 기본 5 mV).

탐색(``search``, 순수 함수):
1. 사다리 s_k = max(s_min, snap(s_max / 2^k)) = 240, 120, 60, 30, 20 nm를 차례로 평가한다. 처음으로 ΔV > T인 점이 lo,
   그 앞의 ok 점이 hi다. s_max부터 ΔV > T면 ``infeasible``, s_min까지 모두 ≤ T면 ``at_range_minimum``.
2. 좁히기(hi − lo > g 동안): 바닥 f = 평가한 ok 가운데 가장 큰 간격의 ΔV,
   est = lo + (hi − lo)·ln((ΔV(lo) − f)/(T − f)) / ln((ΔV(lo) − f)/(ΔV(hi) − f))(곡선 f + A·exp(−s/λ)의 두 점 보간).
   ΔV(hi) − f ≤ 1e-4 V이거나 log 인자가 양수가 아니면 이분 est = (lo + hi)/2. 탐침 a = clamp(snap(est), lo + g, hi − g),
   snap(s) = floor(s/g + 0.5)·g. ΔV(a) ≤ T면 hi = a, 아니면 lo = a.
3. 멈춤: hi − lo = g → ``found``(답 hi, certified), 예산 소진 → ``budget_exhausted``(답 hi, certified false),
   평가 실패 두 번 → ``failed``. 실패한 평가는 예산에 세고 같은 간격을 다시 부르지 않는다
   (사다리는 다음 사다리 점, 좁히기는 a + g, a − g, a + 2g … 차례로 아직 실패하지 않은 점).
   실패 때문에 결론이 증명되지 않는 경우(s_max가 실패한 채 첫 ok 점이 > T, s_min이 실패한 채 모두 ≤ T)도 ``failed``다.

결론 JSON은 시각·벽시계·절대 경로·cache 표시가 없어 같은 도구 응답이면 바이트가 같다.
``--schema``는 결론 JSON Schema를 출력하고, ``--check-schema``는 커밋된 conclusion.schema.json과 다르면 종료 1이다.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

HERE = Path(__file__).resolve().parent
SCHEMA_FILE = HERE / "conclusion.schema.json"

TOOL = "evaluate_interference"
N_WL, CELL, PATTERN = 3, 1, "330"
FLOOR_TOL_V = 1e-4  # ΔV(hi) − 바닥이 이보다 작으면 보간 대신 이분
MAX_FAILURES = 2

Status = Literal["found", "at_range_minimum", "infeasible", "budget_exhausted", "failed"]
EvalStatus = Literal["ok", "failed", "invalid_input", "error"]


class _Model(BaseModel):
    model_config = ConfigDict(extra="forbid")


class Question(_Model):
    tool: Literal["evaluate_interference"]
    metric: Literal["dvth"]
    target_v: float = Field(description="목표 ΔV_th(V). 답은 ΔV_th ≤ target_v인 최소 간격.")
    n_wl: int
    cell: int
    pattern: str


class Answer(_Model):
    min_spacing_nm: float = Field(description="ΔV_th ≤ 목표인 최소 간격(nm, 격자 g 위).")
    dvth_v: float = Field(description="min_spacing_nm의 ΔV_th(V).")
    bracket_nm: list[float] = Field(min_length=2, max_length=2, description="[lo, hi](nm). 답은 (lo, hi] 안.")
    certified: bool = Field(description="평가로 최소임이 확인됨: found는 ΔV(hi) ≤ T < ΔV(lo)이고 hi − lo = g, "
                                        "at_range_minimum은 s_min에서 ΔV ≤ T.")


class CurvePoint(_Model):
    spacing_nm: float
    dvth_v: float


class Evaluation(_Model):
    step: int = Field(description="평가 차례(1부터).")
    rule: Literal["ladder", "interp", "bisect"]
    spacing_nm: float
    status: EvalStatus
    dvth_v: float | None
    meets_target: bool | None


class Budget(_Model):
    max_evaluations: int
    used: int
    failures: int


class Conclusion(_Model):
    """스크립트 에이전트 결론. curve는 ok 평가를 간격 오름차순으로, evaluations는 부른 차례로 담는다."""

    schema_version: Literal[1]
    question: Question
    status: Status
    answer: Answer | None
    curve: list[CurvePoint]
    evaluations: list[Evaluation]
    budget: Budget


Evaluate = Callable[[float], tuple[str, float | None]]


def snap(s: float, g: float) -> float:
    return math.floor(s / g + 0.5) * g


def ladder(s_min: float, s_max: float, g: float) -> list[float]:
    """s_k = max(s_min, snap(s_max / 2^k)), s_min에 닿을 때까지(겹침 없음)."""
    out, k = [], 0
    while not out or out[-1] > s_min:
        s = max(s_min, snap(s_max / 2**k, g))
        if not out or s < out[-1]:
            out.append(s)
        k += 1
    return out


def search(evaluate: Evaluate, *, s_min: float, s_max: float, g: float, target: float, budget: int) -> Conclusion:
    """평가 함수 evaluate(spacing) -> (status, dvth | None)로 최소 간격을 찾는다(모듈 머리말의 알고리즘)."""
    evals: list[dict] = []
    ok: dict[float, float] = {}
    tried: set[float] = set()
    failures = 0

    def run(s: float, rule: str) -> float | None:
        nonlocal failures
        tried.add(s)
        status, dvth = evaluate(s)
        good = status == "ok" and dvth is not None
        evals.append({"step": len(evals) + 1, "rule": rule, "spacing_nm": s, "status": status,
                      "dvth_v": dvth if good else None, "meets_target": (dvth <= target) if good else None})
        if not good:
            failures += 1
            return None
        ok[s] = dvth
        return dvth

    def done(status: str, answer: dict | None = None) -> Conclusion:
        return Conclusion.model_validate({
            "schema_version": 1,
            "question": {"tool": TOOL, "metric": "dvth", "target_v": target, "n_wl": N_WL, "cell": CELL, "pattern": PATTERN},
            "status": status, "answer": answer,
            "curve": [{"spacing_nm": s, "dvth_v": ok[s]} for s in sorted(ok)],
            "evaluations": evals,
            "budget": {"max_evaluations": budget, "used": len(evals), "failures": failures},
        })

    def answer(lo: float, hi: float, certified: bool) -> dict:
        return {"min_spacing_nm": hi, "dvth_v": ok[hi], "bracket_nm": [lo, hi], "certified": certified}

    # 1. 사다리
    hi = lo = None
    points = ladder(s_min, s_max, g)
    for s in points:
        if len(evals) >= budget:
            return done("budget_exhausted", answer(s_min, hi, False) if hi is not None else None)
        dvth = run(s, "ladder")
        if failures >= MAX_FAILURES:
            return done("failed")
        if dvth is None:
            continue
        if dvth > target:
            if hi is None:
                return done("infeasible" if s == s_max else "failed")
            lo = s
            break
        hi = s
    if lo is None:
        if hi == s_min:
            return done("at_range_minimum", answer(s_min, s_min, True))
        return done("failed")

    # 2. 좁히기
    while hi - lo > g:
        if len(evals) >= budget:
            return done("budget_exhausted", answer(lo, hi, False))
        floor_v = ok[max(ok)]
        d_lo, d_hi, d_t = ok[lo] - floor_v, ok[hi] - floor_v, target - floor_v
        if d_hi <= FLOOR_TOL_V or d_lo <= 0 or d_t <= 0:
            rule, est = "bisect", (lo + hi) / 2
        else:
            rule, est = "interp", lo + (hi - lo) * math.log(d_lo / d_t) / math.log(d_lo / d_hi)
        a = min(max(snap(est, g), lo + g), hi - g)
        probe = _untried(a, lo + g, hi - g, g, tried)
        if probe is None:
            return done("failed")
        dvth = run(probe, rule)
        if failures >= MAX_FAILURES:
            return done("failed")
        if dvth is None:
            continue
        if dvth <= target:
            hi = probe
        else:
            lo = probe
    return done("found", answer(lo, hi, True))


def _untried(a: float, low: float, high: float, g: float, tried: set[float]) -> float | None:
    """a, a + g, a − g, a + 2g, … 가운데 [low, high] 안의 아직 부르지 않은 첫 점."""
    n = round((high - low) / g) + 1
    for k in range(n + 1):
        for s in ((a,) if k == 0 else (a + k * g, a - k * g)):
            if low <= s <= high and s not in tried:
                return s
    return None


def render_schema() -> str:
    return json.dumps(Conclusion.model_json_schema(), indent=2, ensure_ascii=False) + "\n"


def request_mismatch(input_schema: dict, request: dict) -> str | None:
    """요청 키 집합이 도구 input_schema의 properties와 같고 required를 모두 담는지. 어긋나면 까닭."""
    keys, props, required = set(request), set(input_schema.get("properties", {})), set(input_schema.get("required", []))
    if keys != props or not required <= keys:
        return f"요청 키 {sorted(keys)}가 스키마 properties {sorted(props)}·required {sorted(required)}와 맞지 않는다"
    return None


class SimCaller:
    """`sim tool` 하위 프로세스 호출자. 호출마다 transcript 레코드를 쌓는다."""

    def __init__(self, sim: list[str], tool_out: str):
        self.sim, self.tool_out, self.transcript = sim, tool_out, []

    def __call__(self, tool: str | None, payload: dict | None) -> dict | list | None:
        """stdout이 JSON 하나면 파싱한 값, 아니면 None."""
        args = ["tool", "--list"] if tool is None else ["tool", tool, "--json", json.dumps(payload), "--out", self.tool_out]
        p = subprocess.run([*self.sim, *args], capture_output=True, encoding="utf-8", stdin=subprocess.DEVNULL)
        if p.stderr:
            sys.stderr.write(p.stderr)
        try:
            output = json.loads(p.stdout)
        except json.JSONDecodeError:
            output = None
        self.transcript.append({"step": len(self.transcript) + 1, "tool": tool or "--list", "input": payload,
                                "exit_code": p.returncode, "output": output})
        return output


def _write(path: Path, text: str) -> None:
    path.write_bytes(text.encode("utf-8"))  # 바이너리: Windows에서도 LF


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", help="conclusion.json·transcript.jsonl을 쓸 폴더(필수)")
    parser.add_argument("--target-mv", type=float, default=5.0, help="목표 ΔV_th(mV), 기본 5")
    parser.add_argument("--budget", type=int, default=7, help="평가 예산, 기본 7")
    parser.add_argument("--tool-out", help="sim tool --out(기본 <out>/tools)")
    parser.add_argument("--sim", help="sim 명령(공백으로 나눔), 기본 '<python> -m opentcad.cli'")
    parser.add_argument("--schema", action="store_true", help="결론 JSON Schema를 출력하고 끝낸다")
    parser.add_argument("--check-schema", action="store_true", help="커밋된 conclusion.schema.json과 다르면 종료 1")
    args = parser.parse_args(argv)
    if args.schema:
        sys.stdout.buffer.write(render_schema().encode("utf-8"))
        sys.stdout.flush()
        return 0
    if args.check_schema:
        if not SCHEMA_FILE.is_file() or SCHEMA_FILE.read_bytes().replace(b"\r\n", b"\n") != render_schema().encode("utf-8"):
            print(f"커밋된 {SCHEMA_FILE.name}이 Conclusion 모델과 다르다(--schema로 다시 쓴다)", file=sys.stderr)
            return 1
        return 0
    if not args.out:
        parser.error("--out이 필요하다")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    sim = args.sim.split() if args.sim else [sys.executable, "-m", "opentcad.cli"]
    call = SimCaller(sim, args.tool_out or str(out / "tools"))

    listing = call(None, None)
    tools = {t.get("name"): t for t in listing if isinstance(t, dict)} if isinstance(listing, list) else {}
    if TOOL not in tools or "describe" not in tools:
        print("scripted_agent: sim tool --list에 evaluate_interference·describe가 없다", file=sys.stderr)
        return 1
    desc = call("describe", {})
    try:
        ranges = desc["result"]["ranges"]["spacing_nm"]
        s_min, s_max, g = float(ranges["min"]), float(ranges["max"]), float(ranges["multiple_of"])
    except (TypeError, KeyError, ValueError):
        print("scripted_agent: describe 출력에 ranges.spacing_nm이 없다", file=sys.stderr)
        return 1
    schema = tools[TOOL].get("input_schema", {})

    def evaluate(s: float) -> tuple[str, float | None]:
        request = {"spacing_nm": s, "n_wl": N_WL, "cell": CELL, "pattern": PATTERN}
        bad = request_mismatch(schema, request)
        if bad:
            raise SystemExit(f"scripted_agent: {bad}")
        env = call(TOOL, request)
        if not isinstance(env, dict):
            return "failed", None
        status = env.get("status")
        if status not in ("ok", "failed", "invalid_input", "error"):
            return "failed", None
        dvth = (env.get("result") or {}).get("dvth")
        return status, dvth if isinstance(dvth, (int, float)) and not isinstance(dvth, bool) else None

    conclusion = search(evaluate, s_min=s_min, s_max=s_max, g=g, target=args.target_mv / 1000.0, budget=args.budget)
    text = conclusion.model_dump_json(indent=2) + "\n"
    _write(out / "conclusion.json", text)
    _write(out / "transcript.jsonl", "".join(json.dumps(r, ensure_ascii=False) + "\n" for r in call.transcript))
    sys.stdout.buffer.write(text.encode("utf-8"))
    sys.stdout.flush()
    return 0


if __name__ == "__main__":
    sys.exit(main())
