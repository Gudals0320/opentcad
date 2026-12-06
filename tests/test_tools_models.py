"""도구 모델·스키마 파일·입력 검사·describe(src/opentcad/tools, 노트 tools.md). DEVSIM 없음.

(a) 커밋 schema.json = render_schema(), (b) input_schema가 평평한 object, (c) 오류 코드마다 (field, code),
(d) 오류 여럿이 한 번에 모임, (e) describe 출력 = DescribeOutput, 어림 표 30행, 식 TL-4, (f) STATES는 한 객체.
"""

from __future__ import annotations

import importlib.util
import json
from dataclasses import replace
from pathlib import Path

import pytest

from opentcad import tools
from opentcad.batch import _semiconductor_nodes
from opentcad.multicell import patterns
from opentcad.multicell.string import MACARONI, string_structure
from opentcad.tools.models import DescribeOutput

SCHEMA = Path(tools.__file__).with_name("schema.json")
EXAMPLES = Path(__file__).resolve().parent.parent / "examples" / "multicell"

BASE = {"spacing_nm": 30.0, "n_wl": 3, "cell": 1, "pattern": "330"}


def test_schema_file_matches_models():
    # 줄바꿈은 LF로 맞춰 비교(Windows autocrlf 체크아웃 대비, __main__ --check와 같다)
    assert SCHEMA.read_bytes().replace(b"\r\n", b"\n") == tools.render_schema().encode("utf-8")


@pytest.mark.parametrize("name", list(tools.TOOLS))
def test_input_schema_is_flat_object(name):
    entry = next(t for t in json.loads(SCHEMA.read_text(encoding="utf-8")) if t["name"] == name)
    schema = entry["input_schema"]
    assert schema["type"] == "object"
    assert schema["additionalProperties"] is False
    assert "$ref" not in json.dumps(schema) and "$defs" not in schema


_DROP = object()  # _with에서 키를 뺀다


def _with(**changes):
    payload = {**BASE, **changes}
    return {k: v for k, v in payload.items() if v is not _DROP}


@pytest.mark.parametrize(
    ("payload", "expected"),
    [
        (_with(spacing_nm=19.5), ("spacing_nm", "out_of_range")),
        (_with(spacing_nm=45.3), ("spacing_nm", "not_multiple")),
        (_with(n_wl=9), ("n_wl", "out_of_range")),
        (_with(pattern="3a0"), ("pattern", "bad_digit")),
        (_with(pattern="33"), ("pattern", "length_mismatch")),
        (_with(pattern="3300"), ("pattern", "length_mismatch")),
        (_with(cell=3), ("cell", "cell_out_of_range")),
        (_with(extra=1), ("extra", "unknown_field")),
        (_with(cell=_DROP), ("cell", "missing")),
        (_with(spacing_nm="30"), ("spacing_nm", "type")),
        (_with(n_wl=3.0), ("n_wl", "type")),
        (_with(n_wl=True), ("n_wl", "type")),
        (_with(spacing_nm=30), None),
    ],
)
def test_interference_input_codes(payload, expected):
    model, errors = tools.validate_input("evaluate_interference", payload)
    if expected is None:
        assert errors == [] and model is not None
    else:
        assert [(e["field"], e["code"]) for e in errors] == [expected]
        assert model is None


@pytest.mark.parametrize(
    ("v_read", "expected"),
    [([0.7, 0.6], ("v_read", "not_increasing")), ([0.1 * k for k in range(9)], ("v_read", "out_of_range")),
     ([0.1, "x"], ("v_read.1", "type"))],
)
def test_pattern_v_read_codes(v_read, expected):
    payload = {"spacing_nm": 30.0, "n_wl": 3, "pattern": "330", "v_read": v_read}
    model, errors = tools.validate_input("evaluate_pattern", payload)
    assert model is None and [(e["field"], e["code"]) for e in errors] == [expected]


def test_pattern_v_read_optional():
    model, errors = tools.validate_input("evaluate_pattern", {"spacing_nm": 30.0, "n_wl": 3, "pattern": "330"})
    assert errors == [] and model.v_read == []


def test_errors_collected_together():
    payload = {"spacing_nm": 45.3, "n_wl": 4, "cell": 5, "pattern": "330", "v_read": [1.0]}
    model, errors = tools.validate_input("evaluate_interference", payload)
    assert model is None
    assert {(e["field"], e["code"]) for e in errors} == {
        ("spacing_nm", "not_multiple"), ("v_read", "unknown_field"), ("pattern", "length_mismatch"),
        ("cell", "cell_out_of_range"),
    }


def test_cross_rule_skips_failed_field():
    # n_wl이 형 오류면 길이·셀 규칙은 n_wl을 볼 수 없어 건너뛴다
    _, errors = tools.validate_input("evaluate_interference", _with(n_wl="3", cell=6, pattern="33000"))
    assert [(e["field"], e["code"]) for e in errors] == [("n_wl", "type")]


def test_describe_output():
    out = tools.describe()
    DescribeOutput.model_validate(out)
    assert out["status"] == "ok" and out["exit_code"] == 0
    rows = out["result"]["estimates"]
    assert len(rows) == 6 * 5
    row = next(r for r in rows if r["n_wl"] == 8 and r["spacing_nm"] == 240)
    t = replace(MACARONI, spacing=240.0)
    nodes = _semiconductor_nodes(string_structure(t, patterns.pattern_rule(t, "0" * 8, patterns.STATES, order=(4,))), "base")
    assert row["nodes"] == nodes
    assert row["memory_gib"] == round(tools.MEM_A_GIB + tools.MEM_B_GIB * nodes, 2)  # 식 TL-4
    assert row["memory_gib"] > out["result"]["memory_limit_gib"]


def test_states_single_object():
    spec = importlib.util.spec_from_file_location("make_strings", EXAMPLES / "make_strings.py")
    make_strings = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(make_strings)
    assert make_strings.STATES is patterns.STATES
