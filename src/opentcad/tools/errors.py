"""도구 입력 검사: pydantic 오류를 오류 코드(tools.md "오류 코드" 표)로 바꾸고 교차 규칙을 모은다. devsim을 import하지 않는다."""

from __future__ import annotations

from pydantic import BaseModel, ValidationError

from opentcad.structure.validate import schema_issue
from opentcad.tools.models import INPUTS

_CODES = {
    "missing": "missing",
    "extra_forbidden": "unknown_field",
    "int_from_float": "type",
    "greater_than_equal": "out_of_range",
    "less_than_equal": "out_of_range",
    "greater_than": "out_of_range",
    "less_than": "out_of_range",
    "too_long": "out_of_range",
    "multiple_of": "not_multiple",
}
_DIGITS = set("0123")


def _code(err: dict) -> str:
    kind = err["type"]
    if kind == "string_pattern_mismatch":
        # 글자가 모두 상태 번호면 자리 수만 틀렸다
        return "length_mismatch" if set(err["input"]) <= _DIGITS else "bad_digit"
    if kind.endswith(("_type", "_parsing")):
        return "type"
    return _CODES.get(kind, "type")


def _reason(err: dict) -> str:
    kind, ctx = err["type"], err.get("ctx", {})
    if kind == "less_than_equal":
        return f"{ctx['le']} 이하여야 한다"
    if kind == "multiple_of":
        return f"{ctx['multiple_of']}의 정수배여야 한다"
    if kind == "string_pattern_mismatch":
        return "0–3 숫자 3–8자리여야 한다"
    if kind == "too_long":
        return f"{ctx['max_length']}개 이하여야 한다"
    return schema_issue(err).message


def input_errors(exc: ValidationError) -> list[dict]:
    """pydantic 오류 → ``[{field, code, reason}]``. field는 loc 점 경로(빈 loc은 None)."""
    return [
        {"field": ".".join(str(p) for p in err["loc"]) or None, "code": _code(err), "reason": _reason(err)}
        for err in exc.errors()
    ]


def _cross_errors(payload: dict, fields: set[str], failed: set[str]) -> list[dict]:
    """교차 규칙(길이·셀·오름차순). 필드 검사를 통과한 값만 본다(빠졌거나 오류가 난 필드가 얽힌 규칙은 건너뛴다)."""

    def ok(*keys: str) -> bool:
        return all(k in fields and k in payload and k not in failed for k in keys)

    errors = []
    if ok("pattern", "n_wl") and len(payload["pattern"]) != payload["n_wl"]:
        errors.append({"field": "pattern", "code": "length_mismatch",
                       "reason": f"pattern 길이 {len(payload['pattern'])}가 n_wl {payload['n_wl']}과 같아야 한다"})
    if ok("cell", "n_wl") and payload["cell"] >= payload["n_wl"]:
        errors.append({"field": "cell", "code": "cell_out_of_range",
                       "reason": f"cell {payload['cell']}은 n_wl {payload['n_wl']}보다 작아야 한다"})
    if ok("v_read"):
        v = payload["v_read"]
        if any(b <= a for a, b in zip(v, v[1:])):
            errors.append({"field": "v_read", "code": "not_increasing", "reason": "v_read는 엄격한 오름차순이어야 한다"})
    return errors


def validate_input(tool: str, payload: dict) -> tuple[BaseModel | None, list[dict]]:
    """입력 검사: 모델 검사 오류와 교차 규칙 오류를 한 목록으로 모은다. 오류가 하나라도 있으면 모델은 None."""
    model_cls = INPUTS[tool]
    model, errors = None, []
    try:
        model = model_cls.model_validate(payload)
    except ValidationError as e:
        errors = input_errors(e)
    if isinstance(payload, dict):
        failed = {e["field"].split(".")[0] for e in errors if e["field"]}
        errors += _cross_errors(payload, set(model_cls.model_fields), failed)
    return (None if errors else model), errors
