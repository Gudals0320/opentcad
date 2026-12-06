"""멀티셀 M4 SM4-1·SM4-2: 결정적 스크립트 에이전트(examples/agent/scripted_agent.py)가 `sim tool`만으로 끝까지 가고,
도구 ΔV_th가 M2 간격 기준 고정본(tests/data/multicell/m2-spacing/)과 같다. evaluate_pattern 실제 경로도 한 번 돈다.

모듈 fixture가 세션에서 한 번(tests/_shared.py ``shared_dir``) 아래 다섯 단계를 차례로 하위 프로세스로 돌린다.
모두 같은 도구 캐시 ``<out>/tools``를 쓴다.

1. ``agent``: 스크립트 에이전트 차가운 실행(``--out <out>/agent``).
2. ``m2``: M2 간격 가운데 에이전트 트랜스크립트에 없는 것만 ``sim tool evaluate_interference``(같은 질문의 n_wl·cell·pattern).
3. ``agent2``: 같은 에이전트를 ``--out <out>/agent2``로 다시(모든 평가가 cache hit).
4. ``repeat``: 트랜스크립트의 s30 입력으로 ``sim tool`` 한 번 더(cache hit).
5. ``pattern``: ``sim tool evaluate_pattern``(s30, "330", V_read = multicell/string.md 표 V-1 WL 3 × 상태 4의 위 둘).

단계마다 종료 코드·stdout 전부·stderr 꼬리·벽시계·``_tools`` 아래 키 폴더 목록을 ``sm4-proc.json``에 남긴다
(tests/multicell/conftest.py 꼴). 실제 시뮬을 돌린 ``sim tool`` stdout은 run_batch spawn 자식이 OS stdout을 물려받아도
JSON 한 줄(LF 하나로 끝, CR 없음)이어야 한다(``_one_line``).

실측(2026-12, jobs 2): ``uv run pytest -m slow -n 0 tests/multicell/test_sm4.py`` 한 번 1310.8 s(에이전트 820.2 s, s20 109.5 s,
캐시 에이전트 9.8 s, cache hit 1.2 s, evaluate_pattern 366.4 s), 프로세스 트리 최대 PeakPagedMemorySize64 2.65 GiB.
"""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest
from _shared import shared_dir

from opentcad.structure import load_batch
from opentcad.tools.models import DescribeOutput, InterferenceOutput, PatternOutput
from opentcad.verify.cards_pattern import CARDS_SM3

pytestmark = pytest.mark.slow

REPO = Path(__file__).resolve().parents[2]
AGENT_FILE = REPO / "examples" / "agent" / "scripted_agent.py"
M2_FIXTURE = REPO / "tests" / "data" / "multicell" / "m2-spacing" / "m2-spacing.json"

_spec = importlib.util.spec_from_file_location("scripted_agent", AGENT_FILE)
agent = importlib.util.module_from_spec(_spec)
sys.modules["scripted_agent"] = agent  # pydantic 모델의 전방 참조 풀이
_spec.loader.exec_module(agent)

# 하위 프로세스 하나의 한도(s). 처음 2700 s로 두고 한 번 돌린 에이전트 차가운 실행 벽시계 820.2 s(2026-12 실측, 평가 6)
# × 1.5의 올림으로 바꿨다. 다른 단계(평가 하나 또는 cache hit)는 에이전트 실행보다 짧아 같은 한도를 쓴다.
AGENT_TIMEOUT_S = 1231
MAX_EVALUATIONS = 7  # 스크립트 에이전트 기본 예산(--budget)
REPEAT_SPACING_NM = 30.0
# 표 V-1(multicell/string.md) WL 3 × 상태 4 행의 V_read 위 둘(P1–P2, P2–P3)
PATTERN_INPUT = {"spacing_nm": 30, "n_wl": 3, "pattern": "330", "v_read": [0.6343, 1.3474]}
# SM4-2 한도(V): 도구 V_th는 셀 읽기, M2 값은 gate 스윕 보간이라 두 ΔV_th에 읽기 − 스윕 차(SM3-1a 한도)가 쌍마다
# 따로 들어간다. 두 차가 반대로 가는 최악을 더해 SM3-1a 한도의 2배로 잡는다.
SM4_2_LIMIT = 2 * CARDS_SM3["SM3-1a"][1]
PROC_FILE = "sm4-proc.json"


def _keys(tool_out: Path) -> dict[str, list[str]]:
    root = tool_out / "_tools"
    if not root.is_dir():
        return {}
    return {t.name: sorted(k.name for k in t.iterdir() if k.is_dir()) for t in sorted(root.iterdir()) if t.is_dir()}


def _sim_tool(name: str, payload: dict, tool_out: Path) -> list[str]:
    return [sys.executable, "-m", "opentcad.cli", "tool", name, "--json", json.dumps(payload), "--out", str(tool_out)]


def _agent(out: Path, tool_out: Path) -> list[str]:
    return [sys.executable, str(AGENT_FILE), "--out", str(out), "--tool-out", str(tool_out)]


def transcript(agent_out: Path) -> list[dict]:
    return [json.loads(line) for line in (agent_out / "transcript.jsonl").read_text(encoding="utf-8").splitlines()]


def _question(spacing_nm: float) -> dict:
    return {"spacing_nm": spacing_nm, "n_wl": agent.N_WL, "cell": agent.CELL, "pattern": agent.PATTERN}


def _build(out: Path) -> None:
    tool_out = out / "tools"
    records: list[dict] = []

    def step(kind: str, cmd: list[str]) -> dict:
        start = time.perf_counter()
        proc = subprocess.run(cmd, cwd=REPO, env={**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"},
                              stdin=subprocess.DEVNULL, capture_output=True, timeout=AGENT_TIMEOUT_S)
        record = {"kind": kind, "args": cmd[1:], "returncode": proc.returncode, "stdout": proc.stdout.decode("utf-8"),
                  "stderr": proc.stderr.decode("utf-8", errors="replace")[-3000:],
                  "wall_s": round(time.perf_counter() - start, 1), "keys": _keys(tool_out)}
        records.append(record)
        (out / PROC_FILE).write_text(json.dumps(records, ensure_ascii=False, indent=1), encoding="utf-8")
        return record

    step("agent", _agent(out / "agent", tool_out))
    done = {e["input"]["spacing_nm"] for e in transcript(out / "agent") if e["tool"] == agent.TOOL}
    for row in m2_rows(M2_FIXTURE):
        if row["spacing_nm"] not in done:
            step("m2", _sim_tool(agent.TOOL, _question(row["spacing_nm"]), tool_out))
    step("agent2", _agent(out / "agent2", tool_out))
    (s30,) = (e for e in transcript(out / "agent") if e["tool"] == agent.TOOL and e["input"]["spacing_nm"] == REPEAT_SPACING_NM)
    step("repeat", _sim_tool(agent.TOOL, s30["input"], tool_out))
    step("pattern", _sim_tool("evaluate_pattern", PATTERN_INPUT, tool_out))


@pytest.fixture(scope="module")
def sm4(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> tuple[Path, list[dict]]:
    """(결과 폴더, sm4-proc.json 단계 기록 목록)."""
    out = shared_dir(tmp_path_factory, worker_id, "multicell-sm4", _build)
    return out, json.loads((out / PROC_FILE).read_text(encoding="utf-8"))


def _only(records: list[dict], kind: str) -> dict:
    (record,) = (r for r in records if r["kind"] == kind)
    return record


def _one_line(record: dict) -> dict:
    """stdout 바이트가 LF로 끝나는 JSON 한 줄(CR 없음)이고 schema_version을 가진 객체인지 보고 파싱한 봉투를 준다."""
    raw = record["stdout"].encode("utf-8")
    assert raw.endswith(b"\n") and raw.count(b"\n") == 1 and b"\r" not in raw, raw[-300:]
    env = json.loads(raw)
    assert isinstance(env, dict) and "schema_version" in env
    return env


def _line(env: dict) -> str:
    """봉투의 한 줄 직렬화(tools.md "출력 봉투")."""
    return json.dumps(env, ensure_ascii=False, allow_nan=False, separators=(",", ":")) + "\n"


def m2_rows(path: Path) -> list[dict]:
    return json.loads(path.read_text(encoding="utf-8"))["rows"]


def tool_dvth(agent_transcript: list[dict], records: list[dict]) -> dict[float, float]:
    """간격(nm) → 도구 ΔV_th(V): 트랜스크립트의 ok 평가와 ``m2`` 단계 출력."""
    envs = [e["output"] for e in agent_transcript if e["tool"] == agent.TOOL]
    envs += [json.loads(r["stdout"]) for r in records if r["kind"] == "m2"]
    return {env["input"]["spacing_nm"]: env["result"]["dvth"] for env in envs if env["status"] == "ok"}


def sm4_2_diffs(rows: list[dict], tool: dict[float, float]) -> list[tuple[float, float, float, float]]:
    """고정본 행마다 (간격, 도구 ΔV_th, M2 ΔV_th, 도구 − M2). 모든 간격이 ``tool``에 있어야 한다."""
    return [(r["spacing_nm"], tool[r["spacing_nm"]], r["dvth"], tool[r["spacing_nm"]] - r["dvth"]) for r in rows]


def test_SM4_1_스크립트_에이전트가_끝까지_간다(sm4):
    out, records = sm4
    assert _only(records, "agent")["returncode"] == 0
    conclusion = agent.Conclusion.model_validate_json((out / "agent" / "conclusion.json").read_bytes())
    entries = transcript(out / "agent")
    assert all(e["exit_code"] == 0 for e in entries), [(e["step"], e["exit_code"]) for e in entries]

    (describe,) = (e for e in entries if e["tool"] == "describe")
    g = DescribeOutput.model_validate(describe["output"]).result.ranges.spacing_nm.multiple_of
    evaluations = [e for e in entries if e["tool"] == agent.TOOL]
    for e in evaluations:  # 에이전트는 stdout이 JSON 한 줄일 때만 status ok를 받는다
        assert InterferenceOutput.model_validate(e["output"]).status == "ok", e["step"]
    assert len(evaluations) == len(conclusion.evaluations) <= MAX_EVALUATIONS == conclusion.budget.max_evaluations

    assert conclusion.status == "found"
    lo, hi = conclusion.answer.bracket_nm
    assert conclusion.answer.certified and hi - lo == g and conclusion.answer.min_spacing_nm == hi


def test_SM4_1_같은_입력은_같은_바이트(sm4):
    out, records = sm4
    cold, warm = _only(records, "agent"), _only(records, "agent2")
    assert warm["returncode"] == 0
    assert (out / "agent2" / "conclusion.json").read_bytes() == (out / "agent" / "conclusion.json").read_bytes()
    before = records[records.index(warm) - 1]["keys"]
    assert warm["keys"] == before and cold["keys"] != {}

    repeat = _only(records, "repeat")
    (s30,) = (e for e in transcript(out / "agent") if e["tool"] == agent.TOOL and e["input"]["spacing_nm"] == REPEAT_SPACING_NM)
    assert repeat["returncode"] == 0 and repeat["keys"] == warm["keys"]
    assert repeat["stdout"] == _line(s30["output"])


def test_SM4_2_도구_ΔV는_M2와_같다(sm4):
    out, records = sm4
    for record in (r for r in records if r["kind"] == "m2"):  # 실제 시뮬을 돌린 sim tool 호출
        env = _one_line(record)
        assert record["returncode"] == 0 and InterferenceOutput.model_validate(env).status == "ok"
    rows = m2_rows(M2_FIXTURE)
    tool = tool_dvth(transcript(out / "agent"), records)
    assert {r["spacing_nm"] for r in rows} <= set(tool), sorted(tool)
    diffs = sm4_2_diffs(rows, tool)
    assert len(diffs) == 5
    assert max(abs(d) for *_, d in diffs) <= SM4_2_LIMIT, diffs


def test_evaluate_pattern_실제_경로(sm4):
    out, records = sm4
    record = _only(records, "pattern")
    env = _one_line(record)
    assert record["returncode"] == 0
    output = PatternOutput.model_validate(env)
    assert output.status == "ok" and output.exit_code == 0
    result = output.result

    (s30,) = (e for e in transcript(out / "agent") if e["tool"] == agent.TOOL and e["input"]["spacing_nm"] == REPEAT_SPACING_NM)
    cell = s30["output"]["result"]["cell"]
    assert result.vth[result.cells.index(cell)] == s30["output"]["result"]["vth"]

    assert len(result.i_read) == PATTERN_INPUT["n_wl"]
    for currents in result.i_read:
        assert len(currents) == len(PATTERN_INPUT["v_read"]) and None not in currents
        assert all(a < b for a, b in zip(currents, currents[1:])), currents

    tool_out = out / "tools"
    assert (tool_out / output.artifacts.run_dir / "report.html").is_file()
    load_batch(tool_out / output.artifacts.list)
