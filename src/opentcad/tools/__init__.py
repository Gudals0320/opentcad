"""에이전트·스크립트용 도구: describe, evaluate_interference, evaluate_pattern(노트 tools.md).

결과는 JSON 직렬화되는 출력 봉투(dict)다. 스키마 파일 schema.json은 ``render_schema()``가 만들고
``python -m opentcad.tools --write-schema``가 쓴다. devsim을 import하지 않는다(describe도 구조 생성·노드 수만 쓴다).
"""

from __future__ import annotations

import json
from dataclasses import replace
from typing import NamedTuple

from pydantic import BaseModel

from opentcad.batch import _semiconductor_nodes
from opentcad.multicell.patterns import STATES, pattern_rule
from opentcad.multicell.string import MACARONI, string_structure
from opentcad.tools.errors import input_errors, validate_input
from opentcad.tools.models import (
    DescribeInput,
    DescribeOutput,
    InterferenceInput,
    InterferenceOutput,
    PatternInput,
    PatternOutput,
)

__all__ = ["TOOLS", "Tool", "describe", "input_errors", "memory_gib", "render_schema", "validate_input"]

SCHEMA_VERSION = 1
MEMORY_LIMIT_GIB = 4.0  # 이 값을 넘는 자식 메모리 어림은 경고만 한다(tools.md "입력 범위")
MEM_A_GIB, MEM_B_GIB = 1.5845, 1.2870e-5  # GiB, GiB/노드, tools.md 식 TL-4
ALPHA_S, BETA_S = 1.600e-3, 8.934e-4  # s/노드, s/노드/셀, tools.md 식 TL-5
ESTIMATE_SPACINGS = (20.0, 30.0, 60.0, 120.0, 240.0)  # nm, describe 어림 표본
VTH_DEFINITION = "정전류 V_th(docs/testing.md §0.8), 셀 읽기 목표 풀이"


class Tool(NamedTuple):
    input: type[BaseModel]
    output: type[BaseModel]
    description: str


TOOLS: dict[str, Tool] = {
    "describe": Tool(
        DescribeInput, DescribeOutput,
        "템플릿(MACARONI 층·길이 nm), 입력 범위, 상태 표(cm^-3), V_th 정의, WL 수 × 간격별 노드 수·메모리 어림(GiB)·"
        "시간 어림(s)을 알려 준다. 시뮬을 돌리지 않는다.",
    ),
    "evaluate_interference": Tool(
        InterferenceInput, InterferenceOutput,
        "셀 하나의 간섭 ΔV_th(V) = pattern의 셀 V_th − 이웃을 모두 0으로 둔 기준 패턴의 셀 V_th. "
        "간격 nm, WL 수, 셀 번호, 상태 코드를 받는다.",
    ),
    "evaluate_pattern": Tool(
        PatternInput, PatternOutput,
        "한 패턴의 모든 셀 V_th(V)와, v_read(V)를 주면 셀마다 V_read drain 전류(A)를 낸다.",
    ),
}


def render_schema() -> str:
    """스키마 파일 내용: 도구 차례 ``[{name, description, input_schema, output_schema}]``, indent 2, 끝 ``\\n``."""
    tools = [
        {"name": name, "description": t.description, "input_schema": t.input.model_json_schema(),
         "output_schema": t.output.model_json_schema()}
        for name, t in TOOLS.items()
    ]
    return json.dumps(tools, indent=2, ensure_ascii=False) + "\n"


def memory_gib(nodes: int) -> float:
    """자식 메모리 어림(GiB), tools.md 식 TL-4."""
    return MEM_A_GIB + MEM_B_GIB * nodes


def _estimates() -> list[dict]:
    """n_wl 3–8 × ESTIMATE_SPACINGS의 노드 수와 어림(식 TL-4·TL-5), 소수 둘째 자리."""
    rows = []
    for n_wl in range(3, 9):
        for s in ESTIMATE_SPACINGS:
            t = replace(MACARONI, spacing=s)
            nodes = _semiconductor_nodes(string_structure(t, pattern_rule(t, "0" * n_wl, STATES, order=(n_wl // 2,))), "base")
            rows.append({
                "n_wl": n_wl, "spacing_nm": s, "nodes": nodes, "memory_gib": round(memory_gib(nodes), 2),
                "evaluate_interference_s": round(nodes * (ALPHA_S + BETA_S), 2),
                "evaluate_pattern_s": round(nodes * (ALPHA_S + BETA_S * n_wl), 2),
            })
    return rows


def describe() -> dict:
    """describe 도구: 템플릿·범위·상태 표·V_th 정의·비용 어림을 출력 봉투로 돌려준다."""
    rule = pattern_rule(MACARONI, "000", STATES)  # 읽기 규칙의 통과·drain 바이어스 기본값
    props = InterferenceInput.model_json_schema()["properties"]
    spacing, n_wl = props["spacing_nm"], props["n_wl"]
    result = {
        "template": {
            "name": "macaroni",
            "layers": [{"name": x.name, "material": x.material, "r_in_nm": x.r_in, "r_out_nm": x.r_out}
                       for x in MACARONI.layers],
            "wl_length_nm": MACARONI.wl_length, "end_length_nm": MACARONI.end_length,
            "pass_bias_v": rule.pass_bias, "drain_bias_v": rule.drain_bias,
        },
        "ranges": {
            "spacing_nm": {"min": spacing["minimum"], "max": spacing["maximum"], "multiple_of": spacing["multipleOf"]},
            "n_wl": {"min": n_wl["minimum"], "max": n_wl["maximum"]},
        },
        "states": [{"digit": d, "conc_cm3": c} for d, c in enumerate(STATES)],
        "vth_definition": VTH_DEFINITION,
        "estimates": _estimates(),
        "memory_limit_gib": MEMORY_LIMIT_GIB,
    }
    units = {"r_in_nm": "nm", "r_out_nm": "nm", "wl_length_nm": "nm", "end_length_nm": "nm", "pass_bias_v": "V",
             "drain_bias_v": "V", "spacing_nm": "nm", "conc_cm3": "cm^-3", "memory_gib": "GiB",
             "memory_limit_gib": "GiB", "evaluate_interference_s": "s", "evaluate_pattern_s": "s"}
    return {"schema_version": SCHEMA_VERSION, "tool": "describe", "status": "ok", "exit_code": 0, "input": {},
            "result": result, "units": units, "artifacts": None, "warnings": [], "errors": [], "failure": None}
