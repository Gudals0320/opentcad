"""구조 YAML 스키마(pydantic v2).

형식 규칙은 examples/diode1d.yaml 머리 주석에 있다. 요약:

- 길이·전압·시간·온도에는 단위를 붙이고, 농도는 단위를 빼면 cm^-3로 읽는다.
- 영역·도핑·전극은 좌표 축별 구간으로 쓴다(1D x, 2D·3D x·y). 3D 늘이기 모드는 x·y 단면을 최상위 ``z``(폭과 층)만큼
  z 방향으로 늘인 소자이고, 영역·도핑·전극은 z 방향으로 균일하다.
- 3D 상자 모드(최상위 ``z`` 없음, ``mesh.z``·항목의 z·``boxes``·``faces`` 중 하나)는 영역을 x·y·z 상자(여럿이면
  ``boxes``)로, 전극을 축에 수직인 면(여럿이면 ``faces``)으로 쓴다. 어느 상자에도 없는 곳은 빈 곳이다.
- 값은 읽을 때 내부 단위(cm, s, V, K, cm^-3)의 float로 바뀐다.

필드 하나만 보고 알 수 있는 오류는 여기서, 여러 필드를 함께 봐야 하는 오류(영역 밖 도핑, 없는
전극을 스윕 등)는 ``validate.py``에서 거른다.
"""

from __future__ import annotations

import math
import re
from typing import Annotated, Any, Literal

from pydantic import (
    AfterValidator,
    BaseModel,
    BeforeValidator,
    ConfigDict,
    Field,
    ValidationInfo,
    field_validator,
    model_serializer,
    model_validator,
)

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
# 생략할 수 있는 전압: 단위 변환 오류의 위치가 필드 자체로 나오도록 Voltage | None 대신 쓴다.
OptionalVoltage = Annotated[float | None, BeforeValidator(lambda v: None if v is None else _conv("voltage", v))]
OptionalLength = Annotated[float | None, BeforeValidator(lambda v: None if v is None else _conv("length", v))]
Temperature = Annotated[float, _quantity("temperature")]
Energy = Annotated[float, _quantity("energy")]
# 생략할 수 있는 시간: OptionalVoltage와 같은 까닭으로 Time | None 대신 쓴다.
OptionalTime = Annotated[float | None, BeforeValidator(lambda v: None if v is None else _conv("time", v))]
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
    # 메셔: devsim(1D·2D 내장 메셔) 또는 gmsh(2D·3D 사면체·삼각형). 생략하면 2D는 devsim, 3D는 gmsh다.
    mesher: Literal["devsim", "gmsh"] | None = None

    @model_serializer(mode="wrap")
    def _omit_default_mesher(self, handler):
        # 생략한 mesher는 dump에서 빼서 기존 run.json의 structure dump가 바뀌지 않게 한다.
        data = handler(self)
        if self.mesher is None:
            data.pop("mesher", None)
        return data


def z_layers(width: float, spacing: float) -> int | float:
    """z 간격 ``spacing``으로 폭 ``width``를 덮는 층 수 ``ceil(width/spacing - 1e-9)``.

    몫이 float 범위를 넘으면(극소 spacing) ``math.inf``다. 배열을 만들지 않으므로 검사 쪽 상한 비교에 그대로 쓴다.
    """
    ratio = width / spacing
    return math.ceil(ratio - 1e-9) if math.isfinite(ratio) else math.inf


class ZBlock(_Strict):
    """3D의 z 방향: 소자 전체에 걸친 폭 ``width``와 층 수(``layers`` 또는 간격 ``spacing`` 중 하나)."""

    width: Length
    layers: int | None = None
    spacing: OptionalLength = None

    @field_validator("width")
    @classmethod
    def _positive_width(cls, v: float) -> float:
        if not v > 0:
            raise ValueError("0보다 커야 한다")
        return v

    @field_validator("layers", mode="before")
    @classmethod
    def _layers(cls, v: object) -> object:
        # bool·실수·문자열은 정수로 바꾸지 않는다(pydantic 느슨한 변환을 막는다).
        if v is not None and (isinstance(v, bool) or not isinstance(v, int) or v < 1):
            raise ValueError("1 이상의 정수여야 한다")
        return v

    @field_validator("spacing")
    @classmethod
    def _spacing(cls, v: float | None, info: ValidationInfo) -> float | None:
        width = info.data.get("width")
        if v is not None and not (v > 0 and (width is None or v <= width)):
            raise ValueError("0보다 크고 width 이하여야 한다")
        return v

    @model_validator(mode="after")
    def _one_of(self) -> ZBlock:
        if (self.layers is None) == (self.spacing is None):
            raise ValueError("layers와 spacing 중 하나만 쓴다")
        return self

    @property
    def n_layers(self) -> int:
        """z 층 수(z 노드는 층 + 1개). spacing이면 ``z_layers``로 정한다."""
        return self.layers if self.layers is not None else z_layers(self.width, self.spacing)

    @model_serializer(mode="wrap")
    def _omit_unset(self, handler):
        data = handler(self)
        for key in ("layers", "spacing"):
            if getattr(self, key) is None:
                data.pop(key, None)
        return data


def _omit_none(data: dict, model: BaseModel, keys: tuple[str, ...]) -> dict:
    """생략한(None) 키를 dump에서 뺀다: 기존 run.json의 structure dump가 바뀌지 않게 한다."""
    for key in keys:
        if getattr(model, key) is None:
            data.pop(key, None)
    return data


class Box3(_Strict):
    """3D 상자 모드의 상자 하나: x·y·z 구간(모두 필수)."""

    x: Interval
    y: Interval
    z: Interval


class Face(_Strict):
    """3D 상자 모드의 전극 면 하나: 한 축은 값, 나머지 두 축은 구간(축에 수직인 직사각형, validate.py가 본다)."""

    x: Extent
    y: Extent
    z: Extent


class Region(_Strict):
    name: Name
    material: str
    x: Interval | None = None
    y: Interval | None = None
    z: Interval | None = None
    # 3D 상자 모드에서 상자 여럿으로 된 영역(x·y·z와 배타, validate.py가 본다).
    boxes: list[Box3] | None = Field(None, min_length=1)

    @model_serializer(mode="wrap")
    def _omit_unset(self, handler):
        return _omit_none(handler(self), self, ("boxes",))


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


class Charge(_Strict):
    """절연체 영역의 고정 전하 상자(2D, DEVSIM 내장 메셔). 겹치는 상자는 더한다(validate.py가 영역·축을 본다).

    ``conc``는 부호 있는 elementary charge 농도(cm^-3)다: 전하 밀도 ρ = q·conc이고 0도 받는다.
    """

    region: Name
    x: Interval
    y: Interval
    conc: float = Field(allow_inf_nan=False)


class Contact(_Strict):
    name: Name
    type: Literal["ohmic", "oxide"]
    x: Extent | None = None
    y: Extent | None = None
    z: Extent | None = None
    # 3D 상자 모드에서 면 여럿으로 된 전극(x·y·z와 배타, validate.py가 본다).
    faces: list[Face] | None = Field(None, min_length=1)

    @model_serializer(mode="wrap")
    def _omit_unset(self, handler):
        return _omit_none(handler(self), self, ("faces",))


class Device(_Strict):
    """소자 종류와 전극 역할. 전극 이름은 contacts의 이름이고, 역할 검사는 validate.py가 한다."""

    kind: Literal["diode", "mosfet"]
    channel: Literal["n", "p"] | None = None
    gate: Name | None = None
    source: Name | None = None
    drain: Name | None = None
    body: Name | None = None


class Physics(_Strict):
    models: list[str] = Field(min_length=1)
    # 재료 → 파라미터 → 값. 이름과 단위는 physics.params 표로 validate.py에서 확인한다.
    params: dict[str, Any] | None = None


class SweepSegment(_Strict):
    """구간 스윕의 한 구간: 앞 구간 끝에서 ``to``까지 ``step`` 간격."""

    to: Voltage
    step: Voltage

    @field_validator("step")
    @classmethod
    def _positive(cls, v: float) -> float:
        if v <= 0:
            raise ValueError("step은 크기(양수)다. 방향은 앞 구간 끝에서 to 쪽으로 정해진다")
        return v


class Sweep(_Strict):
    # 필드 이름(start·stop)으로도 읽는다(1D 기존 동작). validate.py가 두 이름을 같은 검사로 읽는다.
    model_config = ConfigDict(extra="forbid", populate_by_name=True)

    contact: str
    start: Voltage = Field(alias="from")
    # 한 간격 스윕(to·step) 또는 구간 스윕(segments) 중 하나다.
    stop: OptionalVoltage = Field(None, alias="to")
    step: OptionalVoltage = None
    segments: list[SweepSegment] | None = Field(None, min_length=1)

    @field_validator("step")
    @classmethod
    def _positive(cls, v: float | None) -> float | None:
        if v is not None and v <= 0:
            raise ValueError("step은 크기(양수)다. 방향은 from에서 to 쪽으로 정해진다")
        return v

    @model_validator(mode="after")
    def _form(self) -> Sweep:
        if self.segments is not None:
            if self.stop is not None or self.step is not None:
                raise ValueError("segments와 to·step을 함께 쓸 수 없다")
        elif self.stop is None or self.step is None:
            raise ValueError("to·step 또는 segments가 필요하다")
        return self

    def segment_list(self) -> list[tuple[float, float]]:
        """(to, step) 구간 목록. 한 간격 스윕은 구간 하나다."""
        if self.segments is None:
            return [(self.stop, self.step)]
        return [(segment.to, segment.step) for segment in self.segments]


class ReadSpec(_Strict):
    """읽기 항목: 셀(WL)마다 V_th를 찾는다. ``start``는 셀마다의 시작 gate 전압(cells와 같은 순서·길이).

    ``at``(생략 가능)은 모든 셀에 같은 V_read 목록이다. 셀 목표 풀이 뒤 같은 소자에서 차례로 옮겨 drain 전류를 잰다(run/target.md 식 T6).
    경로가 한 가지로 정해지게 엄격히 오름차순이어야 한다.
    """

    cells: list[Name] = Field(min_length=1)
    start: list[Voltage] = Field(min_length=1)
    at: list[Voltage] | None = Field(None, min_length=1)

    @model_validator(mode="after")
    def _same_length(self) -> ReadSpec:
        if len(self.start) != len(self.cells):
            raise ValueError(f"start는 cells와 같은 길이여야 한다(cells {len(self.cells)}개, start {len(self.start)}개)")
        return self

    @model_validator(mode="after")
    def _ascending(self) -> ReadSpec:
        for j in range(1, len(self.at or ())):
            if self.at[j] <= self.at[j - 1]:
                raise ValueError(
                    f"at은 엄격히 오름차순이어야 한다(겹치지 않게): at.{j} = {self.at[j]} V ≤ at.{j - 1} = {self.at[j - 1]} V"
                )
        return self

    @model_serializer(mode="wrap")
    def _omit_unset(self, handler):
        return _omit_none(handler(self), self, ("at",))


class SequenceOp(_Strict):
    """동작 시퀀스의 op 하나. program·erase·retain은 gate 전압을 시간 ``t`` 동안 건다. read는 다른 키가 없다.

    ``checkpoints``는 op 도중 읽기 시각(decade: 1·10^k) 또는 none이다. 생략하면 ``checkpoint_kind``가 정한다.
    op별 필수 키·부호 규칙은 validate.py ``_sequence_issues``가 본다.
    """

    op: Literal["program", "erase", "retain", "read"]
    gate: OptionalVoltage = None
    t: OptionalTime = None
    checkpoints: Literal["decade", "none"] | None = None

    @property
    def checkpoint_kind(self) -> str:
        """읽기 체크포인트 종류: 적은 값, 생략하면 program·erase는 decade, retain·read는 none."""
        if self.checkpoints is not None:
            return self.checkpoints
        return "decade" if self.op in ("program", "erase") else "none"


class Tunneling(_Strict):
    """터널 산화막의 FN 터널링 파라미터: 장벽 높이(eV)와 산화막 안 전자 유효 질량(m_0 배수)."""

    barrier: Energy = Field(3.1, gt=0)
    mass: float = Field(0.42, gt=0, allow_inf_nan=False)


class SequenceSpec(_Strict):
    """동작 시퀀스 항목: 셀 ``cell``(device.gate)에 op를 차례로 건다. ``start``는 첫 읽기(ops[0] read)의 시작 gate 전압,
    ``dvth_max``는 걸음 하나의 V_th 변화 상한이다. 구조와 함께 보는 규칙은 validate.py ``_sequence_issues``가 본다.
    """

    cell: Name
    start: Voltage
    ops: list[SequenceOp] = Field(min_length=1)
    tunneling: Tunneling = Field(default_factory=Tunneling)
    dvth_max: Voltage = Field(0.05, gt=0)


class SolveStep(_Strict):
    name: Name
    # 스윕(sweep)·읽기(read)·동작 시퀀스(sequence) 가운데 하나만 쓴다.
    sweep: Sweep | None = None
    read: ReadSpec | None = None
    sequence: SequenceSpec | None = None
    # 스윕하지 않는 전극의 고정 전압(전극 이름 -> 전압).
    bias: dict[str, Voltage] | None = None
    extract_vth_ss: bool = True

    @model_validator(mode="after")
    def _one_kind(self) -> SolveStep:
        if sum(kind is not None for kind in (self.sweep, self.read, self.sequence)) != 1:
            raise ValueError("solve 항목은 sweep·read·sequence 가운데 하나만 쓴다")
        return self

    @model_serializer(mode="wrap")
    def _omit_unset(self, handler):
        return _omit_none(handler(self), self, ("sweep", "read", "sequence"))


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
    # 좌표계: cylindrical은 2D x를 반지름(축 x = 0), y를 축 방향으로 읽는다(validate.py가 차원·메셔·x ≥ 0을 본다).
    coordinates: Literal["cartesian", "cylindrical"] = "cartesian"
    device: Device | None = None
    # dimension 3의 z 방향(폭·층). 1D·2D에는 쓰지 않는다(validate.py가 거른다).
    z: ZBlock | None = None
    mesh: Mesh
    regions: list[Region] = Field(min_length=1)
    doping: list[Doping] = Field(default_factory=list)
    contacts: list[Contact] = Field(min_length=1)
    charges: list[Charge] | None = Field(None, min_length=1)
    physics: Physics
    solve: list[SolveStep] = Field(default_factory=list)
    solver: Solver = Field(default_factory=Solver)

    @field_validator("temperature")
    @classmethod
    def _positive_t(cls, v: float) -> float:
        if v <= 0:
            raise ValueError("온도는 양수여야 한다")
        return v

    @property
    def box3d(self) -> bool:
        """3D 상자 모드: dimension 3, 최상위 z 없음, mesh.z·항목의 z·boxes·faces 중 하나라도 있음.

        validate.py ``_is_box3d``가 읽은 그대로의 dict에 같은 규칙을 쓴다.
        """
        if self.dimension != 3 or self.z is not None:
            return False
        items = [*self.regions, *self.doping, *self.contacts]
        return (
            self.mesh.z is not None
            or any(item.z is not None for item in items)
            or any(r.boxes is not None for r in self.regions)
            or any(c.faces is not None for c in self.contacts)
        )

    @model_serializer(mode="wrap")
    def _omit_defaults(self, handler):
        # 생략한 z·charges와 기본 좌표계(cartesian)는 dump에서 빼서 기존 run.json의 structure dump가 바뀌지 않게 한다.
        data = _omit_none(handler(self), self, ("z", "charges"))
        if self.coordinates == "cartesian":
            data.pop("coordinates", None)
        return data
