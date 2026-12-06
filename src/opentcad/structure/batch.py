"""배치 목록 파일 읽기와 solve마다 자식 나누기.

목록 파일은 구조 파일 경로의 목록이다(``batch_version: 1``, ``name``, ``children``). 모델 비교 목록에는
``compare``와 선택 ``reference``·``diagnostic``도 쓴다. 폭 비교 목록에는 ``width_compare``(3D·2D 자식 레이블 쌍)를, 6단계 나노 판정
목록에는 ``nano``(장채널 DG 끔·켬 쌍 ``long``과 단채널 lin·sat 쌍 목록 ``short``)를, 갇힌 전하 목록에는 ``trap``(기준·전하 자식
레이블 쌍 목록 ``pairs``와 선택 ``planar_limit``)을, 스트링 간섭 목록에는 ``interference``(기준·전하 스트링 쌍 ``pairs``와 선택
``single``·``mirror``·``symmetric``)를, 패턴 목록에는 ``pattern``(상태 conc ``states``와 선택 ``judge``)을, 읽기 대조 목록에는
``read_check``(읽기·스윕 쌍 ``sweep``과 읽기 차례 쌍 ``order``)를 쓴다. 읽기(read) solve 자식은 이 두 목록에서만 쓴다. 목록 파일 읽기(``load_batch``)가
각 구조 파일을 검사하고, solve 항목 하나마다 자식 하나로 나눈다. 자식 원문은 그 solve 하나만 가진 완전한 구조 파일이라
목록 파일 없이 다시 돌릴 수 있다. 거부는 구조 파일과 같은 ``StructureError``이고 줄마다 ``<파일>: <위치>: <까닭>``이다.

devsim을 쓰지 않는다.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from itertools import combinations
from math import isclose
from pathlib import Path, PurePosixPath, PureWindowsPath
from typing import Any, Literal

import yaml
from pydantic import Field, StrictBool, ValidationError, field_validator

from opentcad.physics import models
from opentcad.physics.params import MATERIAL_CLASS
from opentcad.structure.geometry import LENGTH_REL_TOL, mosfet_geometry, word_lines
from opentcad.structure.schema import Concentration, RunName, Structure, Sweep, _Strict
from opentcad.structure.validate import (
    Issue,
    StructureError,
    _DuplicateKeyError,
    schema_issue,
    _UniqueKeyLoader,
    _yaml_issue,
    validate_structure,
)

BATCH_VERSION = 1
# 배치 출력 폴더의 파일 이름(E-7). 자식 폴더 이름(레이블)이 이것이거나 `.error.txt`로 끝나면 부딪친다.
_RESERVED_LABELS = frozenset({"input.yaml", "batch.json", "batch-extract.json", "verify.json", "report.html"})
# 3D 상자 구조(``Structure.box3d``)는 2D 단면이 없어 폭 비교(width_compare)와 L 스윕(모델 비교 L 조건)에 쓰지 않는다.
BOX_REJECT = "3D 상자 구조는 폭 비교·L 스윕에 쓰지 않는다"


@dataclass(frozen=True)
class BatchChild:
    """배치 자식 하나: solve 하나를 가진 구조와 그 구조의 완전한 원문(``structure``를 다시 읽으면 같다)."""

    label: str
    structure: Structure
    source_text: str


@dataclass(frozen=True)
class CompareEntry:
    """모델 판정에 쓸 끔·켬 자식 레이블 한 쌍."""

    model: str
    off: str
    on: str
    invariant: bool = False


@dataclass(frozen=True)
class WidthEntry:
    """폭 비교에 쓸 3D 자식과 같은 단면의 2D(gmsh) 자식 레이블 한 쌍."""

    three_d: str
    two_d: str


@dataclass(frozen=True)
class NanoEntry:
    """nano 블록(6단계 S6 카드): 장채널 (끔, density gradient 켬) 자식 레이블 쌍(없으면 None)과 단채널 (lin, sat) 레이블 쌍 목록."""

    long: tuple[str, str] | None = None
    short: tuple[tuple[str, str], ...] = ()


@dataclass(frozen=True)
class TrapEntry:
    """trap 블록(갇힌 전하 SM1 카드): (기준, 전하) 자식 레이블 쌍 목록과 평면 극한 비교 여부."""

    pairs: tuple[tuple[str, str], ...]
    planar_limit: bool = False


@dataclass(frozen=True)
class InterferenceEntry:
    """interference 블록(스트링 간섭 SM2 카드): (기준, 전하) 스트링 자식 레이블 쌍, 단일 셀 기준, 거울 쌍(charged 레이블), 대칭 패턴 자식."""

    pairs: tuple[tuple[str, str], ...]
    single: str | None = None
    mirror: tuple[tuple[str, ...], ...] = ()
    symmetric: tuple[str, ...] = ()


@dataclass(frozen=True)
class PatternEntry:
    """pattern 블록(셀 패턴 분포, multicell/string.md 식 S10): 상태 번호 = 위치인 conc(cm^-3, 0번이 기준 지움)와 SM3-2 판정 여부."""

    states: tuple[float, ...]
    judge: bool = False


@dataclass(frozen=True)
class ReadCheckEntry:
    """read_check 블록: (읽기, 스윕) 자식 레이블 쌍과 (읽기, 읽기) 차례 대조 쌍."""

    sweep: tuple[tuple[str, str], ...] = ()
    order: tuple[tuple[str, str], ...] = ()


@dataclass(frozen=True)
class ReferenceDir:
    """목록에 쓴 기준 폴더 경로와 목록 파일 폴더에서 푼 절대 경로."""

    path: str
    resolved: Path


@dataclass(frozen=True)
class BatchSpec:
    """읽은 목록 파일: 실행 이름, 자식(목록 순서, 구조 파일 안에서는 solve 순서), 목록 파일 원문."""

    name: str
    children: tuple[BatchChild, ...]
    source_text: str
    compare: tuple[CompareEntry, ...] = ()
    reference: dict[str, ReferenceDir] = field(default_factory=dict)
    diagnostic: tuple[str, ...] = ()
    width_compare: tuple[WidthEntry, ...] = ()
    nano: NanoEntry | None = None
    trap: TrapEntry | None = None
    interference: InterferenceEntry | None = None
    pattern: PatternEntry | None = None
    read_check: ReadCheckEntry | None = None


class _CompareFileEntry(_Strict):
    model: str
    off: str
    on: str
    invariant: StrictBool = False


class _WidthFileEntry(_Strict):
    three_d: str = Field(alias="3d")
    two_d: str = Field(alias="2d")


class _NanoLongFile(_Strict):
    off: str
    dg: str


class _NanoShortFile(_Strict):
    lin: str
    sat: str


class _NanoFile(_Strict):
    long: _NanoLongFile | None = None
    short: list[_NanoShortFile] = Field(default_factory=list)


class _TrapPairFile(_Strict):
    reference: str
    charged: str


class _TrapFile(_Strict):
    pairs: list[_TrapPairFile] = Field(min_length=1)
    planar_limit: StrictBool = False


class _InterferenceFile(_Strict):
    pairs: list[_TrapPairFile] = Field(min_length=1)
    single: str | None = None
    mirror: list[list[str]] = Field(default_factory=list)
    symmetric: list[str] = Field(default_factory=list)


class _PatternFile(_Strict):
    states: list[Concentration]
    judge: StrictBool = False


class _ReadSweepFile(_Strict):
    read: str
    sweep: str


class _ReadCheckFile(_Strict):
    sweep: list[_ReadSweepFile] = Field(default_factory=list)
    order: list[tuple[str, str]] = Field(default_factory=list)


class _BatchFile(_Strict):
    batch_version: Literal[1]
    name: RunName
    children: list[str] = Field(min_length=1)
    compare: list[_CompareFileEntry] = Field(default_factory=list, min_length=1)
    reference: dict[str, str] = Field(default_factory=dict)
    diagnostic: list[str] = Field(default_factory=list)
    width_compare: list[_WidthFileEntry] = Field(default_factory=list)
    nano: _NanoFile | None = None
    trap: _TrapFile | None = None
    interference: _InterferenceFile | None = None
    pattern: _PatternFile | None = None
    read_check: _ReadCheckFile | None = None

    @field_validator("batch_version", mode="before")
    @classmethod
    def _integer_one(cls, v: Any) -> Any:
        # Literal[1]은 true와 1.0도 1로 받으므로 정수 1만 통과시킨다.
        if type(v) is not int or v != BATCH_VERSION:
            raise ValueError(f"정수 {BATCH_VERSION}만 쓸 수 있다: {v!r}")
        return v


def is_batch_file(path: str | Path) -> bool:
    """YAML 최상위가 ``batch_version`` 키를 가진 표이면 목록 파일이다. 읽을 수 없으면 거짓이고 구조 검사가 오류를 낸다."""
    try:
        data = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, yaml.YAMLError):
        return False
    return isinstance(data, dict) and "batch_version" in data


def split_by_solve(structure: Structure, raw: dict, source: str) -> list[BatchChild]:
    """구조를 solve 항목마다 자식으로 나눈다. 레이블은 ``<구조 name>.<solve name>``이다.

    ``raw``는 그 구조 파일을 중복 키 거부 로더로 읽은 표다. 자식 원문은 ``raw``의 ``name``을 레이블로, ``solve``를
    그 항목 하나의 목록으로 바꿔 쓴 것이고, 그 원문을 다시 검증한 결과가 자식 구조다. solve가 없으면 빈 목록이다.
    """
    children = []
    for k, entry in enumerate(structure.solve):
        label = f"{structure.name}.{entry.name}"
        text = yaml.safe_dump({**raw, "name": label, "solve": [raw["solve"][k]]}, allow_unicode=True, sort_keys=False)
        children.append(BatchChild(label, validate_structure(yaml.safe_load(text), source), text))
    return children


def _list_issue(err: dict) -> Issue:
    loc = err["loc"]
    if loc[:1] in (("compare",), ("width_compare",)) and len(loc) > 1:
        base = schema_issue(err)
        key = f"{loc[2]}: " if len(loc) > 2 else ""
        return Issue(f"{loc[0]}.{loc[1]}", key + base.message)
    if loc[:1] in (("nano",), ("trap",), ("interference",), ("pattern",), ("read_check",)) and err["type"] == "extra_forbidden":
        return Issue(".".join(str(p) for p in loc[:-1]), f"모르는 키다(쓸 수 없는 항목): {loc[-1]}")
    if err["type"] == "extra_forbidden":
        return Issue("(최상위)", f"모르는 키다(쓸 수 없는 항목): {loc[-1]}")
    return schema_issue(err)


def _parse_list(data: Any) -> tuple[_BatchFile | None, list[Issue]]:
    """목록 형식을 검사한다. 최상위의 모르는 키는 위치 ``(최상위)``다."""
    try:
        return _BatchFile.model_validate(data), []
    except ValidationError as e:
        return None, [_list_issue(err) for err in e.errors()]


def _read_child(child_path: Path) -> tuple[Structure, Any]:
    """자식 구조 파일을 한 번만 읽어 검증한 구조와 중복 키 거부 로더로 읽은 표를 함께 돌려준다."""
    source = str(child_path)
    try:
        text = child_path.read_text(encoding="utf-8")
    except FileNotFoundError:
        raise StructureError(source, [Issue("(파일)", "파일을 찾을 수 없다")]) from None
    except (OSError, UnicodeDecodeError) as e:
        raise StructureError(source, [Issue("(파일)", f"파일을 읽을 수 없다(UTF-8 텍스트여야 한다): {e}")]) from None
    try:
        raw = yaml.load(text, Loader=_UniqueKeyLoader)
    except yaml.YAMLError as e:
        raise StructureError(source, [_yaml_issue(e)]) from None
    return validate_structure(raw, source), raw


_VS = models.VELOCITY_SATURATION
_VS_FULLJAC = models.VS_FULLJAC
_VS_MODELS = (_VS, _VS_FULLJAC)  # 같은 조건·같은 판정량(B-19)
_BGN = models.BANDGAP_NARROWING
_FD = "statistics.fermi_dirac"
_II = "impact_ionization.vanoverstraeten"
_DG = models.DENSITY_GRADIENT
_REQUIRED_ROWS = {_VS: (False, True), _VS_FULLJAC: (False, True), _BGN: (False,), _FD: (False,), _II: (False, True), _DG: (False, True)}
_VOLT_TOL = 1e-9  # B-13의 판정점 조회 허용치(V).


def _model_closure(model: str) -> set[str]:
    pending, closure = [model], set()
    while pending:
        name = pending.pop()
        if name not in closure:
            closure.add(name)
            pending.extend(models.MODELS[name].requires)
    return closure


def _without_models_and_name(structure: Structure) -> dict:
    return structure.model_dump(exclude={"name": True, "physics": {"models"}})


def _requested(sweep: Sweep, voltage: float) -> bool:
    """실행 격자와 같은 점을 검사하되 1D에 상한이 없는 점 목록을 만들지 않는다."""
    start = sweep.start
    for stop, step in sweep.segment_list():
        if min(start, stop) - _VOLT_TOL <= voltage <= max(start, stop) + _VOLT_TOL:
            count = round(abs(stop - start) / step)
            delta = min(max(voltage, min(start, stop)), max(start, stop)) - start
            k = round(abs(delta) / step)
            signed_step = step if stop > start else -step
            point = start if k == 0 else stop if k == count else round(start + k * signed_step, 12)
            if abs(point - voltage) <= _VOLT_TOL:
                return True
        start = stop
    return False


def _diode_conditions(structure: Structure, entry: CompareEntry) -> str | None:
    if structure.dimension != 1:
        return "1D pn 다이오드가 필요하다"
    lo, hi = structure.regions[0].x
    eps = (hi - lo) * LENGTH_REL_TOL
    contacts = {c.name: c.x for c in structure.contacts}
    if abs(contacts.get("anode", float("inf")) - lo) > eps or abs(contacts.get("cathode", float("inf")) - hi) > eps:
        return "pn 다이오드의 양끝에 anode·cathode 전극이 필요하다"
    donor = 1e17 if entry.invariant else 1e20
    p = [d for d in structure.doping if d.species == "acceptor"]
    n = [d for d in structure.doping if d.species == "donor"]
    if (
        len(p) != 1 or len(n) != 1 or p[0].conc != 1e17 or n[0].conc != donor
        or abs(p[0].x[0] - lo) > eps or abs(n[0].x[1] - hi) > eps or abs(p[0].x[1] - n[0].x[0]) > eps
    ):
        return f"도핑은 anode 쪽 acceptor 1e17와 cathode 쪽 donor {donor:.0e} cm^-3인 pn 접합이어야 한다"
    sweep = structure.solve[0].sweep
    if entry.invariant:
        if not isclose(hi - lo, 1e-4, rel_tol=LENGTH_REL_TOL):
            return "1단계 다이오드 길이는 1 µm여야 한다"
        lower = 0.3 if entry.model == _DG else 0.0
        if sweep.contact != "anode":
            return "1단계 다이오드의 anode 순방향 스윕이 필요하다"
        if sweep.stop < 0.6 - _VOLT_TOL or sweep.step > 0.6 + _VOLT_TOL:
            return f"anode 순방향 스윕은 {lower:g}–0.6 V 판정 범위를 포함해야 한다"
    elif entry.model == _BGN and (sweep.contact != "anode" or not _requested(sweep, 0.5)):
        return "anode 스윕 격자에 0.5 V 요청 점이 필요하다"
    return None


def _mosfet_conditions(structure: Structure, entry: CompareEntry) -> str | None:
    model, invariant = entry.model, entry.invariant
    if structure.box3d:
        return BOX_REJECT
    length = 2 if model == _DG else 0.5
    if structure.dimension != 2 or not isclose(mosfet_geometry(structure).L, length * 1e-4, rel_tol=LENGTH_REL_TOL):
        return f"MOSFET 채널 길이 L = {length:g} µm가 필요하다"
    solve, device = structure.solve[0], structure.device
    sweep, bias = solve.sweep, solve.bias or {}
    drain = 0.05 if model == _DG or invariant else 1.5
    if sweep.contact != device.gate:
        return "gate 스윕이 필요하다"
    if abs(bias.get(device.drain, 0.0) - drain) > _VOLT_TOL:
        return f"고정 V_d = {drain:g} V가 필요하다"
    segments = sweep.segment_list()
    if model in (_DG, _II):
        end = 2.5 if model == _DG else 1.5
        if abs(segments[-1][0] - end) > _VOLT_TOL:
            return f"마지막 요청 V_g = {end:g} V가 필요하다"
    if model == _DG:
        if any(bias.get(contact, 0.0) != 0.0 for contact in (device.source, device.body)):
            return "선형 gate 스윕은 source·body가 0 V여야 한다"
        if any(step > 0.01 + 1e-12 for _, step in segments):
            return "선형 gate 스윕은 ΔV_g ≤ 10 mV여야 한다"
    elif model in _VS_MODELS and not _requested(sweep, 1.5):
        return "gate 스윕 격자에 1.5 V 요청 점이 필요하다"
    return None


def _pair_problem(entry: CompareEntry, children: dict[str, Structure]) -> str | None:
    model, invariant = entry.model, entry.invariant
    if model not in _REQUIRED_ROWS:
        return f"모르는 확장 모델이다: {model!r}"
    if invariant not in _REQUIRED_ROWS[model]:
        return f"{model}에 invariant: {str(invariant).lower()} 비교가 없다"
    for label in (entry.off, entry.on):
        if label not in children:
            return f"없는 자식 레이블이다: {label!r}"
    if entry.off == entry.on:
        return "off와 on에 같은 레이블을 쓸 수 없다"
    off, on = children[entry.off], children[entry.on]
    off_models, on_models = set(off.physics.models), set(on.physics.models)
    if extended := off_models.intersection(models.EXTENDED):
        return f"off에 확장 모델이 있다: {', '.join(sorted(extended))}"

    mosfet = model in _VS_MODELS or (model in (_II, _DG) and not invariant)
    if mosfet:
        extract = model == _DG
        if any(s.solve[0].extract_vth_ss != extract for s in (off, on)):
            return f"두 자식 모두 extract_vth_ss: {str(extract).lower()}여야 한다"
    if _without_models_and_name(off) != _without_models_and_name(on):
        return "physics.models와 name 외에 두 자식 구조가 다르다"
    if model not in models.MODELS or on_models != off_models | _model_closure(model):
        return f"on 모델 집합은 off 모델 집합에 {model}과 requires 닫힘을 더한 것과 같아야 한다"
    return _mosfet_conditions(off, entry) if mosfet else _diode_conditions(off, entry)


def _reference_dir(path: str, base: Path, sweep: str) -> ReferenceDir:
    if not path or "\0" in path or PurePosixPath(path).is_absolute() or PureWindowsPath(path).anchor:
        raise ValueError("기준 폴더는 목록 파일 기준 상대 경로여야 한다")
    try:
        resolved = (base / path).resolve()
        if not resolved.is_dir():
            raise ValueError(f"기준 폴더를 찾을 수 없다: {path!r}")
        iv = f"{sweep}.iv.csv"
        if not (resolved / iv).is_file():
            raise ValueError(f"기준 폴더에 {iv}가 없다: {path!r}")
    except (OSError, RuntimeError) as e:
        raise ValueError(f"기준 폴더를 읽을 수 없다: {path!r}") from e
    return ReferenceDir(path, resolved)


def _compare_options(
    batch: _BatchFile, children: dict[str, Structure], base: Path
) -> tuple[tuple[CompareEntry, ...], dict[str, ReferenceDir], tuple[str, ...], list[Issue]]:
    compare = tuple(CompareEntry(**entry.model_dump()) for entry in batch.compare)
    issues: list[Issue] = []
    rows: dict[str, set[bool]] = {}
    compared = {label for entry in compare for label in (entry.off, entry.on)}
    for i, entry in enumerate(compare):
        if problem := _pair_problem(entry, children):
            issues.append(Issue(f"compare.{i}", problem))
        if entry.model in _REQUIRED_ROWS:
            rows.setdefault(entry.model, set()).add(entry.invariant)
    for model, present in rows.items():
        missing = [str(value).lower() for value in _REQUIRED_ROWS[model] if value not in present]
        if missing:
            issues.append(Issue("compare", f"{model}의 필수 비교 쌍이 빠졌다: {', '.join(missing)}"))

    reference: dict[str, ReferenceDir] = {}
    for label, path in batch.reference.items():
        loc = f"reference.{label}"
        if label not in children:
            issues.append(Issue(loc, f"없는 자식 레이블이다: {label!r}"))
        elif set(children[label].physics.models).intersection(models.EXTENDED):
            issues.append(Issue(loc, "확장 모델이 있는 자식은 기준으로 쓸 수 없다"))
        else:
            try:
                reference[label] = _reference_dir(path, base, children[label].solve[0].name)
            except ValueError as e:
                issues.append(Issue(loc, str(e)))

    for i, label in enumerate(batch.diagnostic):
        loc = f"diagnostic.{i}"
        if label not in children:
            issues.append(Issue(loc, f"없는 자식 레이블이다: {label!r}"))
        if label in compared:
            issues.append(Issue(loc, f"진단 자식은 compare에 쓸 수 없다: {label!r}"))
        if label in batch.reference:
            issues.append(Issue(loc, f"진단 자식은 reference에 쓸 수 없다: {label!r}"))
    return compare, reference, tuple(batch.diagnostic), issues


def _width_view(structure: Structure) -> dict:
    """폭 비교에서 3D·2D 자식이 같아야 하는 표: 구조 dump에서 name·dimension·z·mesh.mesher를 뺀 것."""
    dump = structure.model_dump(exclude={"name", "dimension", "z"})
    if isinstance(dump.get("mesh"), dict):
        dump["mesh"].pop("mesher", None)
    return dump


def _first_difference(a: Any, b: Any, path: str = "") -> str | None:
    """두 dump가 처음 다른 키 경로(점으로 잇고 목록은 번호). 같으면 None이다."""
    if isinstance(a, dict) and isinstance(b, dict):
        for key in [*a, *(k for k in b if k not in a)]:
            sub = f"{path}.{key}" if path else str(key)
            if key not in a or key not in b:
                return sub
            if (found := _first_difference(a[key], b[key], sub)) is not None:
                return found
        return None
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if len(a) != len(b):
            return path or "(최상위)"
        for k, (x, y) in enumerate(zip(a, b, strict=True)):
            if (found := _first_difference(x, y, f"{path}.{k}" if path else str(k))) is not None:
                return found
        return None
    return None if a == b else (path or "(최상위)")


def _width_options(batch: _BatchFile, children: dict[str, Structure]) -> tuple[tuple[WidthEntry, ...], list[Issue]]:
    """width_compare 쌍을 검사한다. 위치는 ``width_compare``(다른 비교 키와 함께 씀) 또는 ``width_compare.<i>``다."""
    entries = tuple(WidthEntry(e.three_d, e.two_d) for e in batch.width_compare)
    issues: list[Issue] = []
    if entries and (batch.compare or batch.reference or batch.diagnostic):
        issues.append(Issue("width_compare", "width_compare는 compare·reference·diagnostic과 함께 쓸 수 없다"))
    used: set[str] = set()
    for i, entry in enumerate(entries):
        loc = f"width_compare.{i}"
        for label in (entry.three_d, entry.two_d):
            if label in used:
                issues.append(Issue(loc, "레이블은 width_compare에 한 번만 쓴다"))
            used.add(label)
        unknown = [label for label in dict.fromkeys((entry.three_d, entry.two_d)) if label not in children]
        issues.extend(Issue(loc, f"모르는 자식 레이블: {label}") for label in unknown)
        if unknown:
            continue
        three, two = children[entry.three_d], children[entry.two_d]
        if three.box3d or two.box3d:
            issues.append(Issue(loc, BOX_REJECT))
            continue
        shape_ok = True
        if three.dimension != 3:
            issues.append(Issue(loc, "3d 자식은 dimension 3이어야 한다"))
            shape_ok = False
        if two.dimension != 2 or two.mesh.mesher != "gmsh":
            issues.append(Issue(loc, "2d 자식은 dimension 2이고 mesh.mesher가 gmsh여야 한다"))
            shape_ok = False
        if shape_ok and (diff := _first_difference(_width_view(three), _width_view(two))) is not None:
            issues.append(Issue(loc, f"3d와 2d 자식의 단면·물리·스윕이 다르다: {diff}"))
    return entries, issues


# nano 블록(6단계 S6 카드, docs/testing.md 6단계 표·§0.8)
NANO_CONFLICT = "nano는 compare·reference·diagnostic·width_compare와 함께 쓸 수 없다"
_NANO_LIN_DRAIN = 0.05  # 단채널 lin과 DIBL의 V_d(§0.8)


def _gate_sweep_problem(structure: Structure, role: str) -> str | None:
    if not structure.box3d:
        return f"{role} 자식은 3D 상자 구조여야 한다"
    if structure.solve[0].sweep.contact != structure.device.gate:
        return f"{role} 자식은 gate 스윕이어야 한다"
    return None


def _drain_bias(structure: Structure) -> float:
    return (structure.solve[0].bias or {}).get(structure.device.drain, 0.0)


def _nano_long_issues(off: Structure, dg: Structure) -> list[Issue]:
    issues = []
    for role, structure in (("off", off), ("dg", dg)):
        if problem := _gate_sweep_problem(structure, f"long.{role}"):
            issues.append(Issue(f"nano.long.{role}", problem))
    if _DG in off.physics.models:
        issues.append(Issue("nano.long.off", f"long.off에 {_DG}가 켜져 있다"))
    if _DG not in dg.physics.models:
        issues.append(Issue("nano.long.dg", f"long.dg에 {_DG}가 없다"))
    if issues:
        return issues
    if set(dg.physics.models) != set(off.physics.models) | _model_closure(_DG):
        return [Issue("nano.long", f"dg 모델 집합은 off 모델 집합에 {_DG}와 requires 닫힘을 더한 것과 같아야 한다")]
    if (diff := _first_difference(_without_models_and_name(off), _without_models_and_name(dg))) is not None:
        return [Issue("nano.long", f"density gradient 모델과 name 외에 두 자식 구조가 다르다: {diff}")]
    return []


def _nano_short_issues(loc: str, lin: Structure, sat: Structure) -> list[Issue]:
    issues = [Issue(f"{loc}.{role}", problem) for role, structure in (("lin", lin), ("sat", sat))
              if (problem := _gate_sweep_problem(structure, role)) is not None]
    if issues:
        return issues
    if abs(_drain_bias(lin) - _NANO_LIN_DRAIN) > _VOLT_TOL:
        issues.append(Issue(f"{loc}.lin", f"lin의 고정 drain 바이어스가 {_NANO_LIN_DRAIN:g} V가 아니다: {_drain_bias(lin):g} V"))
    v_dd = _drain_bias(sat)
    if abs(v_dd - _NANO_LIN_DRAIN) <= _VOLT_TOL:
        issues.append(Issue(f"{loc}.sat", f"sat의 고정 drain 바이어스(V_DD)가 lin과 같은 {_NANO_LIN_DRAIN:g} V다"))
    missing = [f"{v:g} V" for v in dict.fromkeys((0.0, v_dd)) if not _requested(sat.solve[0].sweep, v)]
    if missing:
        issues.append(Issue(f"{loc}.sat", f"sat의 V_g 스윕 격자에 0 V와 V_DD(= 고정 drain {v_dd:g} V)가 있어야 한다: 없는 점 {', '.join(missing)}"))
    return issues


def _nano_options(batch: _BatchFile, children: dict[str, Structure]) -> tuple[NanoEntry | None, list[Issue]]:
    """nano 블록을 검사한다. 위치는 ``nano``(블록 전체), ``nano.long[.off|.dg]``, ``nano.short.<i>[.lin|.sat]``다."""
    if batch.nano is None:
        return None, []
    long = None if batch.nano.long is None else (batch.nano.long.off, batch.nano.long.dg)
    entry = NanoEntry(long, tuple((s.lin, s.sat) for s in batch.nano.short))
    issues: list[Issue] = []
    if batch.compare or batch.reference or batch.diagnostic or batch.width_compare:
        issues.append(Issue("nano", NANO_CONFLICT))
    if long is None and not entry.short:
        issues.append(Issue("nano", "long과 short 중 하나 이상이 있어야 한다"))
    groups = [("nano.long", ("off", "dg"), long)] if long is not None else []
    groups += [(f"nano.short.{i}", ("lin", "sat"), pair) for i, pair in enumerate(entry.short)]
    for loc, roles, labels in groups:
        unknown = [Issue(f"{loc}.{role}", f"없는 자식 레이블이다: {label!r}")
                   for role, label in zip(roles, labels, strict=True) if label not in children]
        if unknown:
            issues.extend(unknown)
        elif loc == "nano.long":
            issues.extend(_nano_long_issues(*(children[label] for label in labels)))
        else:
            issues.extend(_nano_short_issues(loc, *(children[label] for label in labels)))
    return entry, issues


# trap 블록(갇힌 전하 SM1 카드, 계획 mc-m1 할 일 8)
TRAP_CONFLICT = "trap은 compare·reference·diagnostic·width_compare·nano와 함께 쓸 수 없다"
_SWEEP_GRID_KEYS = ("start", "stop", "step", "segments")


def _trap_view(structure: Structure) -> dict:
    """trap 쌍에서 같아야 하는 표: 구조 dump에서 name·charges와 스윕의 from/to/step/segments를 뺀 것."""
    dump = structure.model_dump(exclude={"name", "charges"})
    for key in _SWEEP_GRID_KEYS:
        dump["solve"][0]["sweep"].pop(key, None)
    return dump


def _trap_gate_problem(structure: Structure) -> str | None:
    device = structure.device
    if device is None or device.kind != "mosfet" or structure.solve[0].sweep.contact != device.gate:
        return "MOSFET gate 스윕 하나여야 한다"
    return None


def _outer_stack(structure: Structure) -> list[tuple]:
    """반도체 바깥면(x 위끝) 기준의 스택: 반도체와 그 바깥 영역 (x 아래, x 위, y 아래, y 위, 재료)과 전하 상자
    (x 아래, x 위, y 아래, y 위, conc). 평면 극한 쌍들은 이 표가 같아야 한다(원통은 R0만큼 옮긴 사본)."""
    semi = next(r for r in structure.regions if MATERIAL_CLASS.get(r.material) == "semiconductor")
    top = semi.x[1]
    layers = sorted((r.x[0] - top, r.x[1] - top, *r.y, r.material) for r in structure.regions if r.x[0] >= semi.x[0])
    charges = sorted((c.x[0] - top, c.x[1] - top, *c.y, c.conc) for c in structure.charges or [] if c.conc != 0)
    return [*layers, "charges", *charges]


def _stack_difference(a: list[tuple], b: list[tuple], tol: float) -> str | None:
    if len(a) != len(b):
        return "영역·전하 상자 수가 다르다"
    for x, y in zip(a, b, strict=True):
        if isinstance(x, str) or isinstance(y, str):
            same = x == y
        else:
            same = all(isclose(p, q, abs_tol=tol) for p, q in zip(x[:4], y[:4], strict=True)) and (
                x[4] == y[4] if isinstance(x[4], str) else isclose(x[4], y[4], rel_tol=1e-12))
        if not same:
            return f"{x} 대 {y}"
    return None


def _trap_planar_issues(pairs: tuple[tuple[str, str], ...], children: dict[str, Structure]) -> list[Issue]:
    charged = [children[c] for _, c in pairs]
    cartesian = [i for i, s in enumerate(charged) if s.coordinates == "cartesian"]
    cylindrical = [i for i, s in enumerate(charged) if s.coordinates == "cylindrical"]
    if len(cartesian) != 1 or len(cylindrical) < 2:
        return [Issue("trap.planar_limit", f"planar_limit은 직교 쌍 하나와 원통 쌍 둘 이상이어야 한다(직교 {len(cartesian)}, 원통 {len(cylindrical)})")]
    base = _outer_stack(charged[cartesian[0]])
    issues = []
    for i in cylindrical:
        structure = charged[i]
        tol = LENGTH_REL_TOL * max(r.x[1] for r in structure.regions)
        if (diff := _stack_difference(_outer_stack(structure), base, tol)) is not None:
            issues.append(Issue(f"trap.pairs.{i}", f"원통 쌍의 스택이 직교 쌍과 다르다(반도체 바깥면 기준): {diff}"))
    return issues


def _trap_options(batch: _BatchFile, children: dict[str, Structure]) -> tuple[TrapEntry | None, list[Issue]]:
    """trap 블록을 검사한다. 위치는 ``trap``(다른 비교 키와 함께 씀), ``trap.pairs.<i>[.reference|.charged]``, ``trap.planar_limit``다."""
    if batch.trap is None:
        return None, []
    entry = TrapEntry(tuple((p.reference, p.charged) for p in batch.trap.pairs), batch.trap.planar_limit)
    if batch.compare or batch.reference or batch.diagnostic or batch.width_compare or batch.nano is not None:
        return entry, [Issue("trap", TRAP_CONFLICT)]
    issues: list[Issue] = []
    for i, labels in enumerate(entry.pairs):
        loc = f"trap.pairs.{i}"
        unknown = [Issue(f"{loc}.{role}", f"없는 자식 레이블이다: {label!r}")
                   for role, label in zip(("reference", "charged"), labels, strict=True) if label not in children]
        if unknown:
            issues.extend(unknown)
            continue
        if labels[0] == labels[1]:
            issues.append(Issue(loc, "reference와 charged에 같은 레이블을 쓸 수 없다"))
            continue
        gate = [Issue(f"{loc}.{role}", problem) for role, label in zip(("reference", "charged"), labels, strict=True)
                if (problem := _trap_gate_problem(children[label])) is not None]
        if gate:
            issues.extend(gate)
        elif (diff := _first_difference(*(_trap_view(children[label]) for label in labels))) is not None:
            issues.append(Issue(loc, f"charges·name·스윕 격자(from/to/step/segments) 외에 두 자식 구조가 다르다: {diff}"))
    if entry.planar_limit and not issues:
        issues.extend(_trap_planar_issues(entry.pairs, children))
    return entry, issues


# interference 블록(스트링 간섭 SM2 카드, multicell/string.md 식 S7–S8)
INTERFERENCE_CONFLICT = "interference는 compare·reference·diagnostic·width_compare·nano·trap과 함께 쓸 수 없다"


def wl_concs(dump: Mapping, cells: Sequence[str]) -> list[float]:
    """WL마다(``cells`` 순서) 그 전극 y 구간과 겹치는 전하 상자 conc의 합(cm^-3). ``dump``는 구조 dump(run.json ``structure``와 같은 꼴)."""
    contacts = {c["name"]: c for c in dump["contacts"]}
    boxes = dump.get("charges") or []
    return [sum(b["conc"] for b in boxes if b["y"][0] < contacts[n]["y"][1] and b["y"][1] > contacts[n]["y"][0])
            for n in cells]


def _ordered_word_lines(structure: Structure) -> list[str]:
    """WL 이름을 y 아래끝 오름차순으로(run.json ``device.cells``와 같은 순서)."""
    contacts = {c.name: c for c in structure.contacts}
    return sorted(word_lines(structure), key=lambda name: contacts[name].y[0])


def _interference_pair_issues(loc: str, labels: tuple[str, str], children: dict[str, Structure]) -> list[Issue]:
    roles = ("reference", "charged")
    unknown = [Issue(f"{loc}.{role}", f"없는 자식 레이블이다: {label!r}")
               for role, label in zip(roles, labels, strict=True) if label not in children]
    if unknown:
        return unknown
    if labels[0] == labels[1]:
        return [Issue(loc, "reference와 charged에 같은 레이블을 쓸 수 없다")]
    gate = [Issue(f"{loc}.{role}", problem) for role, label in zip(roles, labels, strict=True)
            if (problem := _trap_gate_problem(children[label])) is not None]
    if gate:
        return gate
    strings = [Issue(f"{loc}.{role}", "스트링(WL 여러 개 중 선택 WL 하나)이 아니다")
               for role, label in zip(roles, labels, strict=True) if mosfet_geometry(children[label]).cell is None]
    if strings:
        return strings
    ref, charged = (children[label] for label in labels)
    if (diff := _first_difference(_trap_view(ref), _trap_view(charged))) is not None:
        return [Issue(loc, f"charges·name·스윕 격자(from/to/step/segments) 외에 두 자식 구조가 다르다: {diff}")]
    cells = _ordered_word_lines(ref)
    k = cells.index(ref.device.gate)
    if wl_concs(ref.model_dump(), cells)[k] != wl_concs(charged.model_dump(), cells)[k]:
        return [Issue(loc, f"선택 WL {cells[k]}의 전하 conc가 두 자식에서 다르다")]
    return []


def _interference_options(batch: _BatchFile, children: dict[str, Structure]) -> tuple[InterferenceEntry | None, list[Issue]]:
    """interference 블록을 검사한다. 위치는 ``interference``(다른 비교 키와 함께 씀), ``interference.pairs.<i>[.reference|.charged]``,
    ``interference.single``, ``interference.mirror.<i>``, ``interference.symmetric.<i>``다."""
    block = batch.interference
    if block is None:
        return None, []
    entry = InterferenceEntry(tuple((p.reference, p.charged) for p in block.pairs), block.single,
                              tuple(tuple(m) for m in block.mirror), tuple(block.symmetric))
    if batch.compare or batch.reference or batch.diagnostic or batch.width_compare or batch.nano is not None or batch.trap is not None:
        return entry, [Issue("interference", INTERFERENCE_CONFLICT)]
    issues: list[Issue] = []
    for i, labels in enumerate(entry.pairs):
        issues.extend(_interference_pair_issues(f"interference.pairs.{i}", labels, children))
    if entry.single is not None:
        loc = "interference.single"
        if entry.single not in children:
            issues.append(Issue(loc, f"없는 자식 레이블이다: {entry.single!r}"))
        elif (problem := _trap_gate_problem(children[entry.single])) is not None:
            issues.append(Issue(loc, problem))
        elif (n := len(word_lines(children[entry.single]))) != 1:
            issues.append(Issue(loc, f"단일 셀 기준은 WL이 하나여야 한다(WL {n}개)"))
    charged = {c for _, c in entry.pairs}
    for i, labels in enumerate(entry.mirror):
        if len(labels) != 2 or any(label not in charged for label in labels):
            issues.append(Issue(f"interference.mirror.{i}", f"pairs의 charged 레이블 둘이어야 한다: {list(labels)}"))
    for i, label in enumerate(entry.symmetric):
        loc = f"interference.symmetric.{i}"
        if label not in children:
            issues.append(Issue(loc, f"없는 자식 레이블이다: {label!r}"))
        elif (problem := _trap_gate_problem(children[label])) is not None:
            issues.append(Issue(loc, problem))
        else:
            concs = wl_concs(children[label].model_dump(), _ordered_word_lines(children[label]))
            if concs != concs[::-1]:
                issues.append(Issue(loc, f"WL 순서의 전하 conc 목록이 회문이 아니다: {concs}"))
    return entry, issues


# pattern·read_check 블록(셀 읽기 배치, multicell/string.md 식 S9–S10)
READ_CHILD_REJECT = "읽기(read) solve 자식은 pattern·read_check 목록에서만 쓴다"
# 동작 시퀀스(sequence) 자식은 어느 배치 목록에도 두지 않는다(목록 읽기와 run_batch 둘 다 거부한다).
SEQUENCE_CHILD_REJECT = "배치 자식은 sequence를 쓸 수 없다"
PATTERN_CONFLICT = "pattern은 compare·reference·diagnostic·width_compare·nano·trap·interference·read_check와 함께 쓸 수 없다"
READ_CHECK_CONFLICT = "read_check는 compare·reference·diagnostic·width_compare·nano·trap·interference·pattern과 함께 쓸 수 없다"
STATE_RTOL = 1e-9  # WL conc를 states에 맞추는 상대 허용
_MAX_STATES = 10  # 코드 한 자리 = 상태 하나
_NOT_READ = "읽기(read) solve 자식이 아니다"


def state_index(states: Sequence[float], conc: float) -> int | None:
    """conc가 상대 ``STATE_RTOL`` 안에서 같은 첫 상태 번호. 없으면 None이다."""
    return next((i for i, state in enumerate(states) if isclose(conc, state, rel_tol=STATE_RTOL)), None)


def _comparison_keys(batch: _BatchFile) -> set[str]:
    present = {
        "compare": bool(batch.compare), "reference": bool(batch.reference), "diagnostic": bool(batch.diagnostic),
        "width_compare": bool(batch.width_compare), "nano": batch.nano is not None, "trap": batch.trap is not None,
        "interference": batch.interference is not None, "pattern": batch.pattern is not None,
        "read_check": batch.read_check is not None,
    }
    return {key for key, used in present.items() if used}


def _read_view(structure: Structure) -> dict:
    """읽기 대조 쌍에서 같아야 하는 표: 구조 dump에서 name·solve·device.gate를 뛴 것."""
    return structure.model_dump(exclude={"name": True, "solve": True, "device": {"gate"}})


def _pattern_view(structure: Structure) -> dict:
    """pattern 자식끼리 같아야 하는 표: ``_read_view``에서 charges conc도 뛴 것."""
    dump = _read_view(structure)
    for box in dump.get("charges") or []:
        box.pop("conc")
    return dump


def _pattern_child_issues(loc: str, structure: Structure, states: tuple[float, ...]) -> tuple[str | None, list[Issue]]:
    """pattern 자식 하나의 코드(WL y 아래끝 오름차순의 상태 번호 숫자열)와 거부. 코드를 못 정하면 None이다."""
    read = structure.solve[0].read
    if read is None:
        return None, [Issue(loc, _NOT_READ)]
    cells = _ordered_word_lines(structure)
    if set(read.cells) != set(cells):
        return None, [Issue(loc, f"읽기 cells가 WL 전부가 아니다(WL {len(cells)}개, 읽기 {len(read.cells)}개)")]
    concs = wl_concs(structure.model_dump(), cells)
    digits = [state_index(states, conc) for conc in concs]
    issues = [Issue(loc, f"WL '{wl}' conc {conc:g}가 states에 없다")
              for wl, conc, digit in zip(cells, concs, digits, strict=True) if digit is None]
    return (None if issues else "".join(str(d) for d in digits)), issues


def _pattern_options(batch: _BatchFile, children: Sequence[BatchChild]) -> tuple[PatternEntry | None, list[Issue]]:
    """pattern 블록을 검사한다. 위치는 ``pattern``(다른 비교 키와 함께 씀), ``pattern.states``, ``pattern.children.<i>``(자식 번호)다.

    읽기 자식의 ``read.at``(V_read 목록, multicell/string.md 식 S11)은 첫 읽기 자식과 같아야 한다(없음도 같은 값이다).
    기대 패턴 p_k(식 S10a)가 목록에 없어도 거부하지 않는다(추출이 null과 까닭을 낸다).
    """
    block = batch.pattern
    if block is None:
        return None, []
    entry = PatternEntry(tuple(block.states), block.judge)
    if _comparison_keys(batch) - {"pattern"}:
        return entry, [Issue("pattern", PATTERN_CONFLICT)]
    if len(entry.states) < 2 or any(isclose(a, b, rel_tol=STATE_RTOL) for a, b in combinations(entry.states, 2)):
        return entry, [Issue("pattern.states", "states는 서로 다른 conc 둘 이상이다")]
    if len(entry.states) > _MAX_STATES:
        return entry, [Issue("pattern.states", f"states는 {_MAX_STATES}개 이하다(코드 한 자리 = 상태 하나)")]
    issues: list[Issue] = []
    first: dict | None = None
    first_at: list[float] | None = None
    seen: dict[str, str] = {}
    for i, child in enumerate(children):
        loc = f"pattern.children.{i}"
        code, problems = _pattern_child_issues(loc, child.structure, entry.states)
        issues.extend(problems)
        if child.structure.solve[0].read is None:
            continue
        view, at = _pattern_view(child.structure), child.structure.solve[0].read.at
        if first is None:
            first, first_at = view, at
        else:
            if (diff := _first_difference(first, view)) is not None:
                issues.append(Issue(loc, f"첫 자식과 charges conc·name·solve·device.gate 밖에서 다르다: {diff}"))
            if at != first_at:
                issues.append(Issue(loc, "읽기 at이 첫 자식과 다르다"))
        if code is not None and code in seen:
            issues.append(Issue(loc, f"패턴 '{code}'이 '{seen[code]}'과 겹친다"))
        elif code is not None:
            seen[code] = child.label
    return entry, issues


def _unknown_labels(loc: str, roles: Sequence[tuple[str, str]], children: Mapping[str, Structure]) -> list[Issue]:
    """(역할 위치 꼬리, 레이블) 가운데 목록에 없는 레이블의 거부. 꼬리가 빈 문자열이면 위치는 ``loc`` 그대로다."""
    return [Issue(f"{loc}.{role}" if role else loc, f"없는 자식 레이블이다: {label!r}")
            for role, label in roles if label not in children]


def _read_sweep_issues(loc: str, labels: tuple[str, str], children: Mapping[str, Structure]) -> list[Issue]:
    if unknown := _unknown_labels(loc, list(zip(("read", "sweep"), labels, strict=True)), children):
        return unknown
    read, sweep = (children[label] for label in labels)
    problems = []
    if read.solve[0].read is None:
        problems.append(Issue(f"{loc}.read", _NOT_READ))
    if sweep.solve[0].read is not None or _trap_gate_problem(sweep) is not None:
        problems.append(Issue(f"{loc}.sweep", "MOSFET gate 스윕 하나여야 한다"))
    if problems:
        return problems
    if sweep.device.gate not in read.solve[0].read.cells:
        return [Issue(loc, f"스윕 gate '{sweep.device.gate}'이 읽기 cells에 없다")]
    if (diff := _first_difference(_read_view(read), _read_view(sweep))) is not None:
        return [Issue(loc, f"name·solve·device.gate 밖에서 두 자식 구조가 다르다: {diff}")]
    return []


def _read_order_issues(loc: str, labels: tuple[str, str], children: Mapping[str, Structure]) -> list[Issue]:
    if unknown := _unknown_labels(loc, [("", label) for label in labels], children):
        return unknown
    a, b = (children[label] for label in labels)
    if a.solve[0].read is None or b.solve[0].read is None:
        return [Issue(loc, _NOT_READ)]
    if set(a.solve[0].read.cells) != set(b.solve[0].read.cells):
        return [Issue(loc, "두 자식의 읽기 cells 집합이 다르다")]
    if (diff := _first_difference(_read_view(a), _read_view(b))) is not None:
        return [Issue(loc, f"name·solve·device.gate 밖에서 두 자식 구조가 다르다: {diff}")]
    return []


def _read_check_options(batch: _BatchFile, children: Mapping[str, Structure]) -> tuple[ReadCheckEntry | None, list[Issue]]:
    """read_check 블록을 검사한다. 위치는 ``read_check``, ``read_check.sweep.<i>[.read|.sweep]``, ``read_check.order.<i>``다."""
    block = batch.read_check
    if block is None:
        return None, []
    entry = ReadCheckEntry(tuple((p.read, p.sweep) for p in block.sweep), tuple(block.order))
    if _comparison_keys(batch) - {"read_check"}:
        return entry, [Issue("read_check", READ_CHECK_CONFLICT)]
    if not entry.sweep and not entry.order:
        return entry, [Issue("read_check", "read_check에는 sweep이나 order가 하나 이상 필요하다")]
    issues = [issue for i, labels in enumerate(entry.sweep) for issue in _read_sweep_issues(f"read_check.sweep.{i}", labels, children)]
    issues += [issue for i, labels in enumerate(entry.order) for issue in _read_order_issues(f"read_check.order.{i}", labels, children)]
    return entry, issues


def load_batch(path: str | Path) -> BatchSpec:
    """목록 파일을 읽어 자식으로 나눈다. 거부하면 ``StructureError``(위치 ``children.<i>``는 목록의 i번째 구조 파일)."""
    source = str(path)
    try:
        text = Path(path).read_text(encoding="utf-8")
    except FileNotFoundError:
        raise StructureError(source, [Issue("(파일)", "파일을 찾을 수 없다")]) from None
    except (OSError, UnicodeDecodeError) as e:
        raise StructureError(source, [Issue("(파일)", f"파일을 읽을 수 없다(UTF-8 텍스트여야 한다): {e}")]) from None
    try:
        data = yaml.load(text, Loader=_UniqueKeyLoader)
    except yaml.YAMLError as e:
        issue = _yaml_issue(e)
        raise StructureError(source, [Issue("(최상위)", issue.message) if isinstance(e, _DuplicateKeyError) else issue]) from None
    if not isinstance(data, dict):
        raise StructureError(source, [Issue("(최상위)", "최상위는 키와 값을 가진 표여야 한다")])

    batch, issues = _parse_list(data)
    reads_allowed = data.get("pattern") is not None or data.get("read_check") is not None
    children: list[BatchChild] = []
    seen: set[str] = set()
    entries = data.get("children")
    for i, entry in enumerate(entries if isinstance(entries, list) else []):
        if not isinstance(entry, str):
            continue  # 형이 틀린 항목은 형식 검사가 이미 말했다
        loc, child_path = f"children.{i}", Path(path).parent / entry
        if Path(entry).is_absolute() or PurePosixPath(entry).is_absolute():
            issues.append(Issue(loc, "절대 경로는 쓸 수 없다(목록 파일 폴더 기준 상대 경로)"))
            continue
        try:
            structure, raw = _read_child(child_path)
        except StructureError as e:
            issues.extend(Issue(loc, f"{child_path.name}: {issue.loc}: {issue.message}") for issue in e.issues)
            continue
        split = split_by_solve(structure, raw, str(child_path))
        if not split:
            issues.append(Issue(loc, f"{child_path.name}: solve가 없는 구조는 배치 자식이 될 수 없다"))
        for child in split:
            if child.label in _RESERVED_LABELS or child.label.endswith(".error.txt"):
                issues.append(Issue(loc, f"{child_path.name}: 자식 이름이 배치 출력 파일 이름과 부딪치는 예약 이름이다: {child.label}"))
            # 읽기 자식은 solve[0].sweep이 없다: sweep을 읽는 비교 블록 검사보다 먼저 거부한다.
            if child.structure.solve[0].read is not None and not reads_allowed:
                issues.append(Issue(loc, f"{child_path.name}: {READ_CHILD_REJECT}"))
            if child.structure.solve[0].sequence is not None:
                issues.append(Issue(loc, f"{child_path.name}: {SEQUENCE_CHILD_REJECT}"))
            if child.label in seen:
                issues.append(Issue("children", f"자식 이름이 겹친다: {child.label}"))
            seen.add(child.label)
            children.append(child)
    if issues:
        raise StructureError(source, issues)
    assert batch is not None
    structures = {child.label: child.structure for child in children}
    # 읽기 자식은 solve[0].sweep이 없다: 충돌을 여기서 먼저 거부해 sweep을 읽는 다른 블록 검사에 닿지 않게 한다.
    pattern, issues = _pattern_options(batch, children)
    read_check, read_issues = _read_check_options(batch, structures)
    if issues or read_issues:
        raise StructureError(source, issues + read_issues)
    interference, issues = _interference_options(batch, structures)
    if issues:
        raise StructureError(source, issues)
    trap, issues = _trap_options(batch, structures)
    if issues:
        raise StructureError(source, issues)
    width_compare, issues = _width_options(batch, structures)
    if issues:
        raise StructureError(source, issues)
    nano, issues = _nano_options(batch, structures)
    if issues:
        raise StructureError(source, issues)
    compare, reference, diagnostic, issues = _compare_options(batch, structures, Path(path).parent)
    if issues:
        raise StructureError(source, issues)
    return BatchSpec(batch.name, tuple(children), text, compare, reference, diagnostic, width_compare, nano, trap, interference,
                     pattern, read_check)
