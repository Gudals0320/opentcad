"""구조 YAML 읽기와 검증.

pydantic 스키마(schema.py)가 필드 하나로 알 수 있는 오류를 걸러 내고, 이 모듈이 여러 필드를 함께
봐야 하는 오류(겹치는 영역, 영역 밖 도핑, 없는 전극을 스윕 등)를 거른다. 모든 문제를 모아 한 번에
``StructureError``로 돌려주고, 줄마다 ``<파일>: <위치>: <까닭>``이다. 위치는 점으로 잇는다(``doping.1.x``).

검사 순서: 스키마 오류 → 구간 검사(메쉬·영역 겹침·도핑·전극 범위) → 일관성 검사(재료·이름·참조·
스윕 값) → 1단계 제한(dimension, 영역 수, 전극 배치, 모델 조합·도핑, 스윕 시작점). 구간 검사를 제한보다
먼저 하되 모두 보고한다. 스키마 오류가 있어도 나머지 검사는 값을 하나씩 느슨하게 읽어(읽히지 않는
값은 건너뛰고) 계속한다. 같은 오류를 두 번 말하지 않는다.

구간 검사는 1D에서만 한다(2D·3D는 "아직 지원하지 않음" 한 줄로 거부하고 구간은 보지 않는다).
"""

from __future__ import annotations

from collections.abc import Hashable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml
from pydantic import ValidationError

from opentcad.physics.models import check
from opentcad.physics.params import MATERIAL_CLASS, MATERIALS, parse_overrides
from opentcad.structure.schema import AXES, Structure, _conv, _extent, _interval
from opentcad.units import format_length

# 점 수 검사(상대)와 구간 비교(소자 길이에 대한 상대) 허용치.
_POINTS_REL_TOL = 1e-9
_LENGTH_REL_TOL = 1e-9


@dataclass(frozen=True)
class Issue:
    """검증 오류 하나: 점으로 이은 위치와 한국어 까닭."""

    loc: str
    message: str


class StructureError(ValueError):
    """구조 파일이 거부되었다. ``issues``에 모든 문제가 있다."""

    def __init__(self, source: str, issues: list[Issue]):
        self.source = source
        self.issues = issues
        super().__init__("\n".join(f"{source}: {i.loc}: {i.message}" for i in issues))


# ---- YAML 읽기 ----


class _DuplicateKeyError(yaml.MarkedYAMLError):
    pass


class _UniqueKeyLoader(yaml.SafeLoader):
    """PyYAML은 중복 키를 조용히 덮어쓰므로, 중복을 오류로 올리는 로더."""

    def construct_mapping(self, node, deep=False):
        seen = set()
        for key_node, _ in node.value:
            key = self.construct_object(key_node, deep=True)
            if not isinstance(key, Hashable):
                continue  # 해시할 수 없는 키는 상위 구현이 오류로 낸다
            if key in seen:
                raise _DuplicateKeyError(
                    None, None, f"중복된 키 {key!r}: 뒤의 값이 앞의 값을 조용히 덮어쓰므로 거부한다", key_node.start_mark
                )
            seen.add(key)
        return super().construct_mapping(node, deep=deep)


def _yaml_issue(error: yaml.YAMLError) -> Issue:
    mark = getattr(error, "problem_mark", None)
    loc = f"{mark.line + 1}:{mark.column + 1}" if mark else "(파일)"
    if isinstance(error, _DuplicateKeyError):
        return Issue(loc, error.problem)
    return Issue(loc, f"YAML 문법 오류: {getattr(error, 'problem', None) or error}")


def load_structure(path: str | Path) -> Structure:
    """YAML 파일을 읽어 검증하고 ``Structure``를 돌려준다. 거부하면 ``StructureError``."""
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
        raise StructureError(source, [_yaml_issue(e)]) from None
    return validate_structure(data, source)


def validate_structure(data: Any, source: str) -> Structure:
    """읽은 YAML 값을 검증한다. ``source``는 오류 줄 앞에 붙는 파일 이름이다."""
    if not isinstance(data, dict):
        raise StructureError(source, [Issue("(최상위)", "최상위는 키와 값을 가진 표여야 한다")])
    issues: list[Issue] = []
    structure = None
    try:
        structure = Structure.model_validate(data)
    except ValidationError as e:
        issues.extend(_schema_issue(err) for err in e.errors())
    issues.extend(_cross_checks(data))
    if issues:
        raise StructureError(source, issues)
    return structure


# ---- pydantic 오류를 한국어로 ----

_TYPE_MESSAGES = {
    "missing": "필수 항목이 없다",
    "extra_forbidden": "모르는 키다(쓸 수 없는 항목)",
    "string_type": "문자열이어야 한다",
    "list_type": "목록이어야 한다",
    "dict_type": "키와 값을 가진 표여야 한다",
    "model_type": "키와 값을 가진 표여야 한다",
    "model_attributes_type": "키와 값을 가진 표여야 한다",
    "int_type": "정수여야 한다",
    "int_parsing": "정수여야 한다",
    "int_from_float": "정수여야 한다",
    "float_type": "숫자여야 한다",
    "float_parsing": "숫자여야 한다",
}


def _schema_issue(err: dict[str, Any]) -> Issue:
    loc = ".".join(str(p) for p in err["loc"]) or "(최상위)"
    kind, ctx = err["type"], err.get("ctx", {})
    if kind == "value_error":
        message = err["msg"].removeprefix("Value error, ")
    elif kind == "literal_error":
        message = f"허용되는 값이 아니다(허용: {ctx['expected'].replace(' or ', ', ')}): {err['input']!r}"
    elif kind == "too_short":
        message = f"{ctx['min_length']}개 이상 있어야 한다"
    elif kind == "greater_than_equal":
        message = f"{ctx['ge']} 이상이어야 한다"
    elif kind == "greater_than":
        message = f"{ctx['gt']}보다 커야 한다"
    else:
        message = _TYPE_MESSAGES.get(kind, f"값이 올바르지 않다(pydantic {kind})")
    return Issue(loc, message)


# ---- 여러 필드를 함께 보는 검사 ----
# 입력은 읽은 그대로의 dict다. 값마다 느슨하게 읽고 읽히지 않으면(스키마가 이미 보고한다) 건너뛴다.


def _items(raw: dict, key: str) -> list[tuple[int, dict]]:
    value = raw.get(key)
    return [(i, d) for i, d in enumerate(value) if isinstance(d, dict)] if isinstance(value, list) else []


def _lenient(read, value: object):
    try:
        return read(value)
    except ValueError:
        return None


def _length(value: object) -> float | None:
    return _lenient(lambda v: _conv("length", v), value)


def _voltage(value: object) -> float | None:
    return _lenient(lambda v: _conv("voltage", v), value)


def _span(interval: tuple[float, float]) -> str:
    return f"[{format_length(interval[0])}, {format_length(interval[1])}]"


def _cross_checks(raw: dict) -> list[Issue]:
    dimension = raw.get("dimension")
    geometry = _geometry(raw) if dimension == 1 else []
    return [*geometry, *_consistency(raw), *_stage1_limits(raw, dimension)]


def _region_intervals(raw: dict) -> list[tuple[int, str | None, tuple[float, float]]]:
    """읽을 수 있는 구간을 가진 영역: (번호, 이름, 구간)."""
    out = []
    for i, d in _items(raw, "regions"):
        interval = _lenient(_interval, d.get("x"))
        if interval is not None:
            out.append((i, d.get("name"), interval))
    return out


def _geometry(raw: dict) -> list[Issue]:
    """1D 구간 검사: 축, 메쉬 선, 영역 겹침, 도핑 구간, 전극 범위."""
    issues: list[Issue] = []
    mesh = raw.get("mesh")
    for section, entries in (("regions", _items(raw, "regions")), ("doping", _items(raw, "doping")), ("contacts", _items(raw, "contacts"))):
        for i, d in entries:
            for axis in AXES[1:]:
                if d.get(axis) is not None:
                    issues.append(Issue(f"{section}.{i}.{axis}", f"1D에서는 {axis} 축을 쓰지 않는다"))
            if d.get("x") is None:
                issues.append(Issue(f"{section}.{i}.x", "dimension 1에는 x가 필요하다"))
    if isinstance(mesh, dict):
        for axis in AXES[1:]:
            if mesh.get(axis) is not None:
                issues.append(Issue(f"mesh.{axis}", f"1D에서는 {axis} 축을 쓰지 않는다"))

    regions = _region_intervals(raw)
    extent = (min(iv[0] for _, _, iv in regions), max(iv[1] for _, _, iv in regions)) if regions else None
    eps = _LENGTH_REL_TOL * (extent[1] - extent[0]) if extent else 0.0

    # 메쉬 선
    if isinstance(mesh, dict):
        lines = mesh.get("x")
        if lines is None:
            issues.append(Issue("mesh.x", "dimension 1에는 mesh.x(메쉬 선 목록)가 필요하다"))
        elif isinstance(lines, list):
            if len(lines) < 2:
                issues.append(Issue("mesh.x", "메쉬 선은 2개 이상 있어야 한다"))
            previous = None
            for i, line in enumerate(lines):
                at = _length(line.get("at")) if isinstance(line, dict) else None
                if at is None:
                    continue
                loc = f"mesh.x.{i}.at"
                if previous is not None and at - previous <= eps:
                    issues.append(Issue(loc, "메쉬 선 위치는 앞의 선보다 커야 한다(엄격히 증가)"))
                previous = at
                if extent is None:
                    continue
                lo, hi = extent
                if at < lo - eps or at > hi + eps:
                    issues.append(Issue(loc, f"소자 범위 {_span(extent)} 밖이다: {format_length(at)}"))
                elif i == 0 and abs(at - lo) > eps:
                    issues.append(Issue(loc, f"첫 메쉬 선은 소자 시작({format_length(lo)})과 같은 위치여야 한다"))
                elif i == len(lines) - 1 and abs(at - hi) > eps:
                    issues.append(Issue(loc, f"마지막 메쉬 선은 소자 끝({format_length(hi)})과 같은 위치여야 한다"))

    # 영역 겹침(맞닿는 것은 겹침이 아니다)
    for n, (j, name_j, (aj, bj)) in enumerate(regions):
        for i, name_i, (ai, bi) in regions[:n]:
            if aj < bi - eps and ai < bj - eps:
                issues.append(Issue(f"regions.{j}.x", f"영역 '{name_i}'(regions.{i})과 겹친다: {_span((aj, bj))}"))

    # 도핑 구간은 가리키는 영역 안에 있어야 한다
    for i, d in _items(raw, "doping"):
        interval = _lenient(_interval, d.get("x"))
        owner = next((iv for _, name, iv in regions if name == d.get("region")), None)
        if interval is not None and owner is not None and (interval[0] < owner[0] - eps or interval[1] > owner[1] + eps):
            issues.append(
                Issue(f"doping.{i}.x", f"도핑 구간 {_span(interval)}이 영역 '{d['region']}' {_span(owner)} 밖으로 나간다")
            )

    # 전극 위치
    for i, d in _items(raw, "contacts"):
        position = _lenient(_extent, d.get("x"))
        if isinstance(position, tuple):
            issues.append(Issue(f"contacts.{i}.x", "1D 전극 위치는 한 점이어야 한다(구간이 아니다)"))
        elif position is not None and extent is not None and not extent[0] - eps <= position <= extent[1] + eps:
            issues.append(Issue(f"contacts.{i}.x", f"소자 범위 {_span(extent)} 밖이다: {format_length(position)}"))
    return issues


def _duplicates(raw: dict, section: str) -> list[Issue]:
    first: dict[str, int] = {}
    issues = []
    for i, d in _items(raw, section):
        name = d.get("name")
        if not isinstance(name, str):
            continue
        if name in first:
            issues.append(Issue(f"{section}.{i}.name", f"이름 '{name}'이 중복이다(앞의 {section}.{first[name]}과 같다)"))
        else:
            first[name] = i
    return issues


def _sweeps(raw: dict) -> list[tuple[int, dict, float | None, float | None, float | None]]:
    out = []
    for i, d in _items(raw, "solve"):
        sweep = d.get("sweep")
        if isinstance(sweep, dict):
            out.append((i, sweep, *(_voltage(sweep.get(k)) for k in ("from", "to", "step"))))
    return out


def _consistency(raw: dict) -> list[Issue]:
    issues: list[Issue] = []
    for i, d in _items(raw, "regions"):
        material = d.get("material")
        if isinstance(material, str) and material not in MATERIALS:
            issues.append(Issue(f"regions.{i}.material", f"모르는 재료 '{material}' (아는 재료: {', '.join(MATERIALS)})"))
    region_names = {d.get("name") for _, d in _items(raw, "regions")}
    for i, d in _items(raw, "doping"):
        if isinstance(d.get("region"), str) and d["region"] not in region_names:
            issues.append(Issue(f"doping.{i}.region", f"없는 영역 '{d['region']}'을 가리킨다"))
    for section in ("regions", "contacts", "solve"):
        issues.extend(_duplicates(raw, section))
    contact_names = {d.get("name") for _, d in _items(raw, "contacts")}
    for i, sweep, *_ in _sweeps(raw):
        if isinstance(sweep.get("contact"), str) and sweep["contact"] not in contact_names:
            issues.append(Issue(f"solve.{i}.sweep.contact", f"없는 전극 '{sweep['contact']}'을 스윕한다"))

    physics = raw.get("physics")
    if isinstance(physics, dict):
        if isinstance(physics.get("params"), dict):
            issues.extend(Issue(loc, message) for loc, message in parse_overrides(physics["params"])[1])

    for i, sweep, start, stop, step in _sweeps(raw):
        if start is not None and stop is not None and start == stop:
            issues.append(Issue(f"solve.{i}.sweep.to", "from과 to가 같다(스윕할 구간이 없다)"))
        elif None not in (start, stop, step) and step > 0:
            points = abs(stop - start) / step
            if abs(points - round(points)) > _POINTS_REL_TOL * points:
                issues.append(
                    Issue(f"solve.{i}.sweep.step", f"(to − from)/step가 정수가 아니다: {points:.12g} (점이 격자에 맞지 않는다)")
                )
    return issues


def _stage1_limits(raw: dict, dimension: object) -> list[Issue]:
    issues: list[Issue] = []
    if dimension in (2, 3):
        issues.append(Issue("dimension", f"{dimension}D는 아직 지원하지 않음(1단계는 1D만 실행한다)"))
    if dimension == 1:
        if len(_items(raw, "regions")) >= 2:
            issues.append(Issue("regions", "1D 다중 영역은 아직 지원하지 않음(영역은 1개만 쓴다)"))
        for i, d in _items(raw, "regions"):
            if _material_class(d.get("material")) == "insulator":
                issues.append(Issue(f"regions.{i}.material", "1D 실행은 반도체 영역 하나만 받는다"))
        issues.extend(_contact_limits(raw))
    issues.extend(_model_issues(raw, dimension))
    for i, sweep, start, *_ in _sweeps(raw):
        if start is not None and start != 0:
            issues.append(Issue(f"solve.{i}.sweep.from", f"1단계는 from 0 V만(열평형에서 시작) 받는다: {sweep['from']!r}"))
    return issues


def _material_class(material: object) -> str | None:
    return MATERIAL_CLASS.get(material) if isinstance(material, str) else None


def _model_issues(raw: dict, dimension: object) -> list[Issue]:
    """``physics.models`` 조합 규칙(카탈로그), 1D 실행 조건, 꺼진 모델의 파라미터 덮어쓰기, Klaassen 도핑."""
    physics = raw.get("physics")
    models = physics.get("models") if isinstance(physics, dict) else None
    if not (isinstance(models, list) and all(isinstance(m, str) for m in models)):
        return []  # 형이 틀린 목록은 스키마가 이미 말했다
    # 3D는 "아직 지원하지 않음" 한 줄로 거부되므로 모델 차원 검사는 하지 않는다(2D 기준으로 이름·조합만 본다).
    issues = [
        Issue(f"physics.models.{suffix}" if suffix else "physics.models", message)
        for suffix, message in check(models, 1 if dimension == 1 else 2)
    ]
    if dimension == 1:
        if "continuity" not in models:
            issues.append(Issue("physics.models", "1D 실행은 continuity가 필요하다(단자 전류)"))
        if "mobility.klaassen" in models:
            issues.extend(_klaassen_doping(raw, models.index("mobility.klaassen")))
    if isinstance(physics.get("params"), dict):
        for material, table in parse_overrides(physics["params"])[0].items():
            for name in table:
                model = MATERIALS[material][name].model
                if model is not None and model not in models:
                    issues.append(Issue(f"physics.params.{material}.{name}", f"모델 '{model}'이 꺼져 있어 쓰이지 않는다"))
    return issues


def _uncovered(span: tuple[float, float], intervals: list[tuple[float, float]], eps: float) -> tuple[float, float] | None:
    """``span``에서 ``intervals``의 합집합이 덮지 못하는 첫 구간(모두 덮으면 None)."""
    cursor = span[0]
    for start, stop in sorted(intervals):
        if start > cursor + eps:
            return cursor, start
        cursor = max(cursor, stop)
    return (cursor, span[1]) if cursor < span[1] - eps else None


def _klaassen_doping(raw: dict, index: int) -> list[Issue]:
    """``mobility.klaassen``은 반도체 영역 전체에서 donor와 acceptor가 모두 양수여야 한다.

    원본 식(Klaassen.py)이 Donors 또는 Acceptors가 0인 곳에서 0으로 나눠(Z_D·Z_A) DEVSIM이 치명 오류를
    내므로(klaassen.md), YAML에서 한 종류의 도핑 구간 합집합이 영역을 덮지 못하면 거부한다.
    """
    issues: list[Issue] = []
    materials = {i: d.get("material") for i, d in _items(raw, "regions")}
    for i, name, (lo, hi) in _region_intervals(raw):
        if _material_class(materials[i]) != "semiconductor":
            continue
        for species in ("donor", "acceptor"):
            intervals = [
                iv
                for _, d in _items(raw, "doping")
                if d.get("region") == name and d.get("species") == species
                for iv in [_lenient(_interval, d.get("x"))]
                if iv is not None
            ]
            gap = _uncovered((lo, hi), intervals, _LENGTH_REL_TOL * (hi - lo))
            if gap is not None:
                issues.append(
                    Issue(
                        f"physics.models.{index}",
                        "mobility.klaassen은 donor·acceptor가 영역 전체에서 양수여야 한다(원본 식이 0 도핑에서 0으로 나눈다): "
                        f"영역 '{name}'에 {species} 도핑이 없는 구간 {_span(gap)}",
                    )
                )
    return issues


def _contact_limits(raw: dict) -> list[Issue]:
    """1D 전극은 소자 양끝에 하나씩 정확히 둘."""
    contacts = _items(raw, "contacts")
    regions = _region_intervals(raw)
    issues: list[Issue] = []
    if isinstance(raw.get("contacts"), list) and len(contacts) != 2:
        issues.append(Issue("contacts", f"1D는 전극이 정확히 2개(소자 양끝에 하나씩)여야 한다: 지금 {len(contacts)}개"))
    if not regions:
        return issues
    lo, hi = min(iv[0] for _, _, iv in regions), max(iv[1] for _, _, iv in regions)
    eps = _LENGTH_REL_TOL * (hi - lo)
    at_end: dict[str, str] = {}
    for i, d in contacts:
        position = _lenient(_extent, d.get("x"))
        if not isinstance(position, float) or not lo - eps <= position <= hi + eps:
            continue  # 읽히지 않거나 범위 밖이면 구간 검사가 이미 말했다
        end = "시작" if abs(position - lo) <= eps else "끝" if abs(position - hi) <= eps else None
        if end is None:
            issues.append(Issue(f"contacts.{i}.x", f"1D 전극은 소자 양끝({format_length(lo)}, {format_length(hi)})에만 둘 수 있다"))
        elif end in at_end:
            issues.append(Issue(f"contacts.{i}.x", f"전극 '{at_end[end]}'과 소자 {end}의 같은 끝에 있다"))
        else:
            at_end[end] = str(d.get("name"))
    return issues
