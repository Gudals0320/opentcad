"""도구 입력·출력 모델(pydantic v2). 스키마 파일 schema.json은 이 모델에서 만든다(tools.md "스키마 파일").

입력 모델은 ``extra="forbid", strict=True``다: JSON 정수 30은 float 필드가 받고, 문자열 "30"·정수 필드의 3.0·true는
거부한다. 여러 필드를 함께 보는 규칙(길이·셀·오름차순)은 모델 validator가 아니라 errors.validate_input이 낸다.
devsim을 import하지 않는다.
"""

from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

_IN = ConfigDict(extra="forbid", strict=True)
_OUT = ConfigDict(extra="forbid")

ErrorCode = Literal[
    "missing", "unknown_field", "type", "out_of_range", "not_multiple", "length_mismatch", "bad_digit",
    "not_increasing", "cell_out_of_range", "not_constructible", "bad_json", "internal", "busy",
]
Status = Literal["ok", "failed", "invalid_input", "error"]
_Paths = list[str]  # Artifacts의 필드 이름 list가 클래스 안 주석의 list를 가리지 않게

_SPACING = "WL 사이 간격(nm). 20–240 nm, 0.5 nm의 정수배."
_N_WL = "스트링의 WL 수. 3–8."
_PATTERN = "WL 차례(wl0 = source 쪽)의 상태 번호 숫자열(0–3, 길이 = n_wl). 상태 0 = 지움, 3 = P(describe의 states)."


# ---- 입력 ----


class InterferenceInput(BaseModel):
    """셀 하나의 간섭 ΔV_th: pattern의 V_th − 이웃을 모두 0으로 둔 기준 패턴의 V_th."""

    model_config = _IN
    spacing_nm: float = Field(ge=20, le=240, multiple_of=0.5, description=_SPACING)
    n_wl: int = Field(ge=3, le=8, description=_N_WL)
    cell: int = Field(ge=0, le=7, description="읽을 셀 번호(0 = wl0). n_wl보다 작아야 한다.")
    pattern: str = Field(pattern=r"^[0-3]{3,8}$", description=_PATTERN)


class PatternInput(BaseModel):
    """한 패턴의 모든 셀 V_th(V)와, v_read를 주면 셀마다 V_read 전류(A)."""

    model_config = _IN
    spacing_nm: float = Field(ge=20, le=240, multiple_of=0.5, description=_SPACING)
    n_wl: int = Field(ge=3, le=8, description=_N_WL)
    pattern: str = Field(pattern=r"^[0-3]{3,8}$", description=_PATTERN)
    v_read: list[float] = Field(
        default_factory=list, max_length=8,
        description="읽기 전압 목록(V), 0–8개, 엄격한 오름차순. 생략하면 [](전류를 읽지 않는다).",
    )


class DescribeInput(BaseModel):
    """입력 없음({})."""

    model_config = _IN


# ---- 출력 봉투의 공통 부분 ----


class ErrorItem(BaseModel):
    model_config = _OUT
    field: str | None = Field(description="입력 키(중첩이면 점 경로 v_read.2, 입력 전체면 null)")
    code: ErrorCode
    reason: str = Field(description="한국어 까닭")


class WarningItem(BaseModel):
    model_config = _OUT
    code: Literal["memory_estimate"]
    message: str


class Artifacts(BaseModel):
    model_config = _OUT
    run_dir: str = Field(description="실행 폴더(<out> 기준 상대 posix 경로)")
    structures: _Paths = Field(description="쓴 자식 구조 YAML 경로(<out> 기준 상대 posix)")
    list: str | None = Field(description="목록 파일 경로(evaluate_pattern만, 아니면 null)")


class FailureRun(BaseModel):
    model_config = _OUT
    role: Literal["pattern", "reference"]
    pattern: str
    cell: str = Field(description="읽은 셀(wl<k>)")
    status: str
    failure: dict[str, Any] | None = Field(
        description="run.json read.results[]의 failure(모양은 status마다 다르다) 또는 셀 결과가 없을 때 {reason: batch.json 자식 까닭}"
    )


class Failure(BaseModel):
    model_config = _OUT
    reason: Literal["read"]
    runs: list[FailureRun]


# ---- 도구별 결과 ----


class InterferenceResult(BaseModel):
    model_config = _OUT
    cell: str = Field(description="읽은 셀(wl<k>)")
    pattern: str
    reference_pattern: str = Field(description="셀 k만 남기고 나머지를 0으로 둔 기준 패턴(string.md 식 S10)")
    vth: float | None = Field(description="pattern의 셀 V_th(V)")
    vth_ref: float | None = Field(description="기준 패턴의 셀 V_th(V)")
    dvth: float | None = Field(description="vth − vth_ref(V), tools.md 식 TL-3")
    i_crit: float | None = Field(description="V_th 정의 전류(A)")


class PatternResult(BaseModel):
    model_config = _OUT
    pattern: str
    cells: list[str]
    vth: list[float | None] = Field(description="셀 차례 V_th(V)")
    i_crit: list[float | None] = Field(description="셀 차례 V_th 정의 전류(A)")
    v_read: list[float] = Field(description="읽기 전압(V)")
    i_read: list[list[float | None]] = Field(description="셀 차례 × v_read 차례 drain 전류(A), v_read가 비면 []")


class TemplateLayer(BaseModel):
    model_config = _OUT
    name: str
    material: str
    r_in_nm: float
    r_out_nm: float


class Template(BaseModel):
    model_config = _OUT
    name: Literal["macaroni"]
    layers: list[TemplateLayer]
    wl_length_nm: float
    end_length_nm: float
    pass_bias_v: float
    drain_bias_v: float


class SpacingRange(BaseModel):
    model_config = _OUT
    min: float
    max: float
    multiple_of: float


class WlRange(BaseModel):
    model_config = _OUT
    min: int
    max: int


class Ranges(BaseModel):
    model_config = _OUT
    spacing_nm: SpacingRange
    n_wl: WlRange


class State(BaseModel):
    model_config = _OUT
    digit: int
    conc_cm3: float = Field(description="질화막 전하 농도(cm^-3)")


class Estimate(BaseModel):
    model_config = _OUT
    n_wl: int
    spacing_nm: float
    nodes: int = Field(description="자식 구조 노드 수")
    memory_gib: float = Field(description="자식 메모리 어림(GiB), tools.md 식 TL-4")
    evaluate_interference_s: float = Field(description="시간 어림(s), tools.md 식 TL-5")
    evaluate_pattern_s: float = Field(description="시간 어림(s), tools.md 식 TL-5")


class DescribeResult(BaseModel):
    model_config = _OUT
    template: Template
    ranges: Ranges
    states: list[State]
    vth_definition: str
    estimates: list[Estimate]
    memory_limit_gib: float


# ---- 출력 봉투(키 차례 고정, tools.md "출력 봉투") ----


class _Envelope(BaseModel):
    model_config = _OUT
    schema_version: Literal[1]
    tool: str
    status: Status
    exit_code: int
    input: dict | None
    result: dict | None
    units: dict[str, str]
    artifacts: Artifacts | None
    warnings: list[WarningItem]
    errors: list[ErrorItem]
    failure: Failure | None


class InterferenceOutput(_Envelope):
    tool: Literal["evaluate_interference"]
    input: InterferenceInput | None
    result: InterferenceResult | None


class PatternOutput(_Envelope):
    tool: Literal["evaluate_pattern"]
    input: PatternInput | None
    result: PatternResult | None


class DescribeOutput(_Envelope):
    tool: Literal["describe"]
    input: DescribeInput | None
    result: DescribeResult | None


INPUTS: dict[str, type[BaseModel]] = {
    "describe": DescribeInput,
    "evaluate_interference": InterferenceInput,
    "evaluate_pattern": PatternInput,
}
