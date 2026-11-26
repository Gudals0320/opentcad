"""구조 YAML 스키마(pydantic v2).

형식 규칙은 examples/diode1d.yaml 머리 주석에 있다. 요약:

- 길이·전압·시간·온도에는 단위를 붙이고, 농도는 단위를 빼면 cm^-3로 읽는다.
- 영역·도핑·전극은 좌표 축별 구간으로 쓴다(1D x, 2D x·y, 3D x·y·z).
- 값은 읽을 때 내부 단위(cm, s, V, K, cm^-3)의 float로 바뀐다.

필드 하나만 보고 알 수 있는 오류는 여기서, 여러 필드를 함께 봐야 하는 오류(영역 밖 도핑, 없는
전극을 스윕 등)는 ``validate.py``에서 거른다.
"""

from __future__ import annotations

import re
from typing import Annotated, Any, Literal

from pydantic import AfterValidator, BaseModel, BeforeValidator, ConfigDict, Field, field_validator

from opentcad.units import UnitError, parse_quantity

AXES = ("x", "y", "z")

_NAME = re.compile(r"^[A-Za-z][A-Za-z0-9_-]*$")
_RUN_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


def _conv(kind: str, v: object) -> float:
    try:
        return parse_quantity(v, kind)
    except UnitError as e:
        raise ValueError(str(e)) from None


def _quantity(kind: str) -> BeforeValidator:
    return BeforeValidator(lambda v: _conv(kind, v))


def _interval(v: object) -> tuple[float, float]:
    if not isinstance(v, (list, tuple)) or len(v) != 2:
        raise ValueError(f"구간은 [시작, 끝] 두 값으로 쓴다: {v!r}")
    a = _conv("length", v[0])
    b = _conv("length", v[1])
    if not b > a:
        raise ValueError(f"구간의 끝이 시작보다 커야 한다(길이 0이거나 거꾸로 된 구간): {list(v)!r}")
    return (a, b)


def _extent(v: object) -> float | tuple[float, float]:
    if isinstance(v, (list, tuple)):
        return _interval(v)
    return _conv("length", v)


def _name(v: str) -> str:
    if not _NAME.match(v):
        raise ValueError(f"이름은 영문자로 시작하고 영문자·숫자·_·-만 쓴다: {v!r}")
    return v


def _run_name(v: str) -> str:
    if not _RUN_NAME.match(v):
        raise ValueError(f"name은 결과 폴더 이름이 되므로 영문자·숫자·_·-·.만 쓴다: {v!r}")
    return v


Length = Annotated[float, _quantity("length")]
Voltage = Annotated[float, _quantity("voltage")]
Temperature = Annotated[float, _quantity("temperature")]
Concentration = Annotated[float, _quantity("concentration")]
Interval = Annotated[tuple[float, float], BeforeValidator(_interval)]
Extent = Annotated[float | tuple[float, float], BeforeValidator(_extent)]
Name = Annotated[str, AfterValidator(_name)]
RunName = Annotated[str, AfterValidator(_run_name)]


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid")


class MeshLine(_Strict):
    at: Length
    spacing: Length

    @field_validator("spacing")
    @classmethod
    def _positive(cls, v: float) -> float:
        if v <= 0:
            raise ValueError("spacing은 양수여야 한다")
        return v


class Mesh(_Strict):
    x: list[MeshLine] | None = None
    y: list[MeshLine] | None = None
    z: list[MeshLine] | None = None


class Region(_Strict):
    name: Name
    material: str
    x: Interval | None = None
    y: Interval | None = None
    z: Interval | None = None


class Doping(_Strict):
    region: str
    species: Literal["donor", "acceptor"]
    profile: Literal["uniform"]
    conc: Concentration
    x: Interval | None = None
    y: Interval | None = None
    z: Interval | None = None

    @field_validator("conc")
    @classmethod
    def _positive(cls, v: float) -> float:
        if v <= 0:
            raise ValueError("농도는 양수여야 한다")
        return v


class Contact(_Strict):
    name: Name
    type: Literal["ohmic"]
    x: Extent | None = None
    y: Extent | None = None
    z: Extent | None = None


class Physics(_Strict):
    models: list[str] = Field(min_length=1)
    # 재료 → 파라미터 → 값. 이름과 단위는 physics.params 표로 validate.py에서 확인한다.
    params: dict[str, Any] | None = None


class Sweep(_Strict):
    model_config = ConfigDict(extra="forbid", populate_by_name=True)

    contact: str
    start: Voltage = Field(alias="from")
    stop: Voltage = Field(alias="to")
    step: Voltage

    @field_validator("step")
    @classmethod
    def _positive(cls, v: float) -> float:
        if v <= 0:
            raise ValueError("step은 크기(양수)다. 방향은 from에서 to 쪽으로 정해진다")
        return v


class SolveStep(_Strict):
    name: Name
    sweep: Sweep


class Solver(_Strict):
    """Newton 수렴 조건과 스텝 축소 설정. 생략하면 기본값을 쓴다."""

    max_iterations: int = Field(30, ge=1)
    # DEVSIM solve의 relative_error / absolute_error(갱신량 노름 기준).
    # 기본 1e-12는 DEVSIM extended 정밀도로 참조 솔버와 1e-6 안에 맞는 조건이다(testing.md §0.6, §0.7).
    relative_error: float = Field(1e-12, gt=0)
    absolute_error: float = Field(1e10, gt=0)
    # 전위만 푸는 열평형 첫 단계의 absolute_error(V).
    potential_absolute_error: float = Field(1.0, gt=0)
    # 스텝을 반으로 줄이다가 이보다 작아지면 그 스윕을 실패로 멈춘다.
    min_step: Voltage = 1e-4
    # 한 목표 바이어스에서 연속으로 실패해도 되는 횟수(넘으면 그 스윕을 실패로 멈춘다).
    max_retries: int = Field(8, ge=0)


class Structure(_Strict):
    name: RunName
    dimension: Literal[1, 2, 3]
    temperature: Temperature = 300.0
    mesh: Mesh
    regions: list[Region] = Field(min_length=1)
    doping: list[Doping] = Field(default_factory=list)
    contacts: list[Contact] = Field(min_length=1)
    physics: Physics
    solve: list[SolveStep] = Field(default_factory=list)
    solver: Solver = Field(default_factory=Solver)

    @field_validator("temperature")
    @classmethod
    def _positive_t(cls, v: float) -> float:
        if v <= 0:
            raise ValueError("온도는 양수여야 한다")
        return v
