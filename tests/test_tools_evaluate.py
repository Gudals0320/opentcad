"""도구 평가 경로·캐시·결과 조립(src/opentcad/tools/evaluate.py·cache.py, 노트 tools.md 식 TL-1…TL-4). DEVSIM 없음.

``run_batch``를 가짜로 바꿔 받은 자식으로 `_pattern_synth`의 합성 배치 폴더를 쓴다. 셀 V_th·전류는 아래 ``_vth``·``_current``가
코드·셀에서 정하고 기대값은 같은 함수로 다시 계산한다.
"""

from __future__ import annotations

import inspect
import json
import os
import re
from pathlib import Path

import pytest

from _pattern_synth import FAILED, make_batch
from opentcad import tools
from opentcad.batch import BatchResult, _semiconductor_nodes
from opentcad.results import write_batch_meta
from opentcad.tools import cache, evaluate
from opentcad.tools.models import INPUTS, InterferenceOutput, PatternOutput

IFR = {"spacing_nm": 30.0, "n_wl": 3, "cell": 1, "pattern": "330"}
PAT = {"spacing_nm": 30.0, "n_wl": 3, "pattern": "330", "v_read": [0.5, 0.7]}
DEAD_PID = 4_000_000_000  # Windows pid는 4의 배수이고 이 값까지 쓰지 않는다(DWORD 안)


def _code(label: str) -> str:
    return label.split(".")[0].rsplit("-", 1)[1]


def _vth(code: str, cell: str) -> float:
    return 1.0 + 0.05 * sum(int(d) for d in code) + 0.002 * int(cell[2:])


def _current(code: str, cell: str, j: int) -> float:
    return 1e-7 * (j + 1) * (int(cell[2:]) + 1) * (1 + int(code[0]))


class FakeBatch:
    """가짜 ``run_batch``: 합성 배치 폴더를 쓰고 BatchResult를 돌려준다. fail = {(코드, 셀)}은 V_th 없는 실패 셀이다."""

    def __init__(self, fail=(), exc: Exception | None = None, diagnostics: str | None = None):
        self.fail, self.exc, self.diagnostics, self.calls, self.labels = set(fail), exc, diagnostics, 0, []

    def __call__(self, children, out_dir, *, name, jobs, pattern):
        self.calls += 1
        self.labels, self.jobs = [c.label for c in children], jobs
        print("가짜 배치 진행")  # stdout에 써도 도구 stdout은 비어야 한다(i)
        if self.exc is not None:
            raise self.exc
        rows = []
        for c in children:
            code, read = _code(c.label), c.structure.solve[0].read
            vth = {cell: None if (code, cell) in self.fail else _vth(code, cell) for cell in read.cells}
            currents = None if read.at is None else {cell: [_current(code, cell, j) for j in range(len(read.at))]
                                                     for cell in read.cells}
            # 자식 구조 name은 이미 레이블이다. make_batch는 `<name>.<solve>`를 폴더로 쓰므로 규칙 이름으로 되돌린다
            s = c.structure.model_copy(update={"name": c.label.removesuffix(f".{c.structure.solve[0].name}")})
            rows.append((s, vth) + (() if currents is None else (currents,)))
        batch_dir = make_batch(Path(out_dir), rows, {"pattern": {"states": list(pattern.states), "judge": False}}, name=name)
        meta = json.loads((batch_dir / "batch.json").read_text(encoding="utf-8"))
        bad = {label for label in self.labels if any((_code(label), cell) in self.fail for cell in ("wl0", "wl1", "wl2"))}
        for entry in meta["children"]:  # make_batch는 자식 status를 ok로 박는다
            if entry["label"] in bad:
                entry.update(status="failed", reason=FAILED)
        if bad:
            meta["status"] = "failed"
            write_batch_meta(batch_dir, meta)
        code = 3 if bad else 0
        if self.diagnostics is not None:
            meta["diagnostics"], code = [self.diagnostics.format(dir=batch_dir.resolve())], 5
        return BatchResult(batch_dir, meta, [], None, code)


@pytest.fixture
def fake(monkeypatch):
    def install(**kw):
        f = FakeBatch(**kw)
        monkeypatch.setattr(evaluate, "run_batch", f)
        return f
    return install


@pytest.fixture(scope="module")
def structures():
    """입력별 (자식 목록, 정규화 입력)을 한 번만 만든다. 값은 읽기 전용으로만 쓴다(구조 생성이 시험마다 0.1초 안팎이다)."""
    memo: dict = {}

    def get(tool: str, payload: dict):
        key = (tool, json.dumps(payload, sort_keys=True))
        if key not in memo:
            model, errors = tools.validate_input(tool, payload)
            assert errors == []
            data = cache.normalized(model)
            memo[key] = (evaluate.children_for(tool, data), data)
        return memo[key]

    return get


@pytest.fixture(scope="module")
def key_dir(structures):
    """캐시 키 폴더(식 TL-2)를 입력에서 다시 계산한다. 키는 입력만의 함수라 모듈에서 공유한다."""
    def locate(out: Path, tool: str, payload: dict) -> Path:
        children, data = structures(tool, payload)
        return out / "_tools" / tool / cache.cache_key(tool, data, [c.source_text for _, c, _ in children])[:16]

    return locate


def test_interference_ok(tmp_path, fake, key_dir):
    f = fake()
    out = tools.evaluate_interference(**IFR, out=tmp_path)
    assert f.labels == ["string3-s30-read-330.read", "string3-s30-read-030.read"]  # (a)
    assert f.jobs == 2
    InterferenceOutput.model_validate(out)  # (c)
    assert out["status"] == "ok" and out["exit_code"] == 0
    r = out["result"]
    assert r["vth"] == _vth("330", "wl1") and r["vth_ref"] == _vth("030", "wl1")
    assert r["dvth"] == _vth("330", "wl1") - _vth("030", "wl1")  # (b) 식 TL-3
    assert out["units"]["dvth"] == "V" and out["units"]["i_crit"] == "A"
    key = key_dir(tmp_path, "evaluate_interference", IFR)
    rel = key.relative_to(tmp_path).as_posix()
    assert out["artifacts"] == {"run_dir": f"{rel}/batch/eval", "list": None,
                                "structures": [f"{rel}/string3-s30-read-330.yaml", f"{rel}/string3-s30-read-030.yaml"]}
    for p in out["artifacts"]["structures"]:
        assert (tmp_path / p).is_file()
    batch = tmp_path / out["artifacts"]["run_dir"]
    reads = [json.loads((batch / label / "run.json").read_text(encoding="utf-8"))["sweeps"][0]["read"]["cells"]
             for label in f.labels]
    assert reads == [["wl1"], ["wl1"]]


def test_cache_hit_same_bytes(tmp_path, fake, capsys, key_dir):
    f = fake()
    first = tools.evaluate_interference(**IFR, out=tmp_path)
    key = key_dir(tmp_path, "evaluate_interference", IFR)
    data = (key / cache.RESULT).read_bytes()
    assert b"\r\n" not in data  # (p)
    assert data == evaluate.dumps(first)
    capsys.readouterr()
    second = tools.evaluate_interference(**{**IFR, "spacing_nm": 30}, out=tmp_path)  # (d) 30 대 30.0
    assert f.calls == 1 and evaluate.dumps(second) == data
    assert f"sim tool: cache hit {key.name}" in capsys.readouterr().err
    p1 = tools.evaluate_pattern(**{**PAT, "v_read": [0.5, 0.59]}, out=tmp_path)
    p2 = tools.evaluate_pattern(**{**PAT, "v_read": [0.5, 0.590000001]}, out=tmp_path)  # {v:g} 규칙으로 같은 키
    assert f.calls == 2 and evaluate.dumps(p1) == evaluate.dumps(p2)


def test_reference_pattern_single_child(tmp_path, fake):
    f = fake()
    out = tools.evaluate_interference(**{**IFR, "pattern": "030"}, out=tmp_path)  # (e)
    assert f.labels == ["string3-s30-read-030.read"] and f.jobs == 1
    assert out["status"] == "ok" and out["result"]["dvth"] == 0.0
    assert len(out["artifacts"]["structures"]) == 1


def test_read_failure(tmp_path, fake, key_dir):
    fake(fail={("330", "wl1")})
    out = tools.evaluate_interference(**IFR, out=tmp_path)  # (f)
    InterferenceOutput.model_validate(out)
    assert out["status"] == "failed" and out["exit_code"] == 3
    assert out["result"]["vth"] is None and out["result"]["dvth"] is None
    assert out["result"]["vth_ref"] == _vth("030", "wl1")
    runs = out["failure"]["runs"]
    assert [(r["role"], r["pattern"], r["cell"], r["status"]) for r in runs] == [("pattern", "330", "wl1", FAILED)]
    assert runs[0]["failure"]["reason"] == FAILED
    assert (key_dir(tmp_path, "evaluate_interference", IFR) / cache.RESULT).is_file()  # failed도 캐시한다


def test_exception_not_cached(tmp_path, fake, capsys, key_dir):
    f = fake(exc=RuntimeError("가짜 실패"))
    out = tools.evaluate_interference(**IFR, out=tmp_path)  # (g)
    assert out["status"] == "error" and out["exit_code"] == 5
    assert [(e["field"], e["code"]) for e in out["errors"]] == [(None, "internal")]
    assert out["errors"][0]["reason"].startswith("RuntimeError: ")
    key = key_dir(tmp_path, "evaluate_interference", IFR)
    assert not (key / cache.RESULT).exists() and not (key / cache.LOCK).exists()
    assert "Traceback" in capsys.readouterr().err
    f.exc = None
    assert tools.evaluate_interference(**IFR, out=tmp_path)["status"] == "ok" and f.calls == 2  # 남은 부분 폴더를 지우고 다시 돈다


@pytest.mark.parametrize(("pid", "busy"), [(None, True), (DEAD_PID, False)])
def test_lock(tmp_path, fake, key_dir, pid, busy):
    f = fake()
    key = key_dir(tmp_path, "evaluate_interference", IFR)
    key.mkdir(parents=True)
    (key / cache.LOCK).write_text(str(os.getpid() if pid is None else pid), encoding="ascii")  # (h)·(o)
    out = tools.evaluate_interference(**IFR, out=tmp_path)
    if busy:
        assert out["status"] == "error" and out["exit_code"] == 5 and f.calls == 0
        assert [(e["field"], e["code"]) for e in out["errors"]] == [(None, "busy")]
        assert str(tmp_path) not in out["errors"][0]["reason"] and str(tmp_path.as_posix()) not in out["errors"][0]["reason"]
        assert (key / cache.LOCK).exists()
    else:
        assert out["status"] == "ok" and f.calls == 1 and not (key / cache.LOCK).exists()


def test_pid_alive():
    assert cache.pid_alive(os.getpid()) and not cache.pid_alive(DEAD_PID)


def test_stdout_redirected(tmp_path, fake, capsys):
    fake()
    tools.evaluate_interference(**IFR, out=tmp_path)  # (i)
    captured = capsys.readouterr()
    assert captured.out == "" and "가짜 배치 진행" in captured.err


def test_memory_warnings(tmp_path, fake, structures):
    def children(payload):
        return structures("evaluate_interference", payload)[0]

    big = {"spacing_nm": 240.0, "n_wl": 8, "cell": 4, "pattern": "00030000"}
    big_children = children(big)
    (w,) = evaluate.memory_warnings(big_children)  # (j)
    nodes = _semiconductor_nodes(big_children[0][1].structure, "base")
    assert w["code"] == "memory_estimate"
    assert re.search(r"\d+\.\d{2} GiB", w["message"]).group() == f"{tools.memory_gib(nodes):.2f} GiB"  # 식 TL-4
    assert str(nodes) in w["message"]
    assert evaluate.memory_warnings(children(IFR)) == []
    fake()
    assert tools.evaluate_interference(**big, out=tmp_path)["warnings"] == [w]


@pytest.mark.parametrize("payload", [{**IFR, "spacing_nm": 25.2}, {**IFR, "cell": 3}, {**IFR, "extra": 1}, ["x"]])
def test_invalid_input_makes_no_folder(tmp_path, fake, payload):
    f = fake()
    out = tools.call("evaluate_interference", payload, out=tmp_path)  # (k)
    assert out["status"] == "invalid_input" and out["exit_code"] == 1 and out["input"] is None
    assert out["errors"] and f.calls == 0 and not (tmp_path / "_tools").exists()


@pytest.mark.parametrize("name", list(tools.TOOLS))
def test_function_signature_matches_input_model(name):
    params = dict(inspect.signature(tools.TOOLS[name].function).parameters)  # (l)
    params.pop("out", None), params.pop("jobs", None)
    fields = INPUTS[name].model_fields
    assert list(params) == list(fields)
    for key, p in params.items():
        assert all(q.kind is inspect.Parameter.KEYWORD_ONLY for q in params.values())
        if fields[key].is_required():
            assert p.default is inspect.Parameter.empty
        else:
            assert list(p.default) == fields[key].get_default(call_default_factory=True)


def test_batch_internal_error(tmp_path, fake, key_dir):
    fake(diagnostics="배치 추출·카드·리포트 실패: ValueError: {dir}\n둘째 줄")  # (m)
    out = tools.evaluate_interference(**IFR, out=tmp_path)
    assert out["status"] == "error" and out["exit_code"] == 5
    assert [(e["field"], e["code"]) for e in out["errors"]] == [(None, "internal")]
    reason = out["errors"][0]["reason"]
    assert "<out>" in reason and str(tmp_path.resolve()) not in reason
    assert not (key_dir(tmp_path, "evaluate_interference", IFR) / cache.RESULT).exists()


def test_result_independent_of_out(tmp_path, fake, key_dir):
    fake()
    for sub in ("a", "b"):  # (n)
        tools.evaluate_interference(**IFR, out=tmp_path / sub)
    a, b = (key_dir(tmp_path / sub, "evaluate_interference", IFR) / cache.RESULT for sub in ("a", "b"))
    assert a.read_bytes() == b.read_bytes()


def test_pattern_failure_and_currents(tmp_path, fake, key_dir):
    f = fake(fail={("330", "wl2")})
    out = tools.evaluate_pattern(**PAT, out=tmp_path)  # (q)
    PatternOutput.model_validate(out)
    assert f.labels == ["string3-s30-vread-330.read"] and f.jobs == 1
    assert out["status"] == "failed" and out["exit_code"] == 3
    assert [(r["role"], r["cell"]) for r in out["failure"]["runs"]] == [("pattern", "wl2")]
    r = out["result"]
    assert r["cells"] == ["wl0", "wl1", "wl2"] and r["v_read"] == PAT["v_read"]
    assert r["vth"] == [_vth("330", "wl0"), _vth("330", "wl1"), None]
    assert r["i_read"] == [[_current("330", c, j) for j in range(2)] for c in ("wl0", "wl1")] + [[None, None]]
    rel = key_dir(tmp_path, "evaluate_pattern", PAT).relative_to(tmp_path).as_posix()
    assert out["artifacts"]["list"] == f"{rel}/list.yaml" and (tmp_path / out["artifacts"]["list"]).is_file()
    assert out["units"]["i_read"] == "A"


def test_pattern_without_v_read(tmp_path, fake):
    fake()
    out = tools.evaluate_pattern(spacing_nm=30, n_wl=3, pattern="330", out=tmp_path)
    PatternOutput.model_validate(out)
    assert out["status"] == "ok" and out["result"]["i_read"] == [] and out["input"]["v_read"] == []
