"""구조 YAML 읽기와 검증.

pydantic 스키마(schema.py)가 필드 하나로 알 수 있는 오류를 걸러 내고, 이 모듈이 여러 필드를 함께
봐야 하는 오류(겹치는 영역, 영역 밖 도핑, 없는 전극을 스윕 등)를 거른다. 모든 문제를 모아 한 번에
``StructureError``로 돌려주고, 줄마다 ``<파일>: <위치>: <까닭>``이다. 위치는 점으로 잇는다(``doping.1.x``).

검사 순서: 스키마 오류 → 구간 검사(메쉬·영역 겹침·도핑·전극 범위) → 일관성 검사(재료·이름·참조·
스윕 값) → 차원별 제한(dimension, 영역 수, 전극 배치, 소자 역할, 모델 조합·도핑, 고정 바이어스·구간 스윕,
스윕 시작점) → 소자 기하(MOSFET 정의 길이, 앞 검사를 모두 통과했을 때만). 구간 검사를 제한보다 먼저
하되 모두 보고한다. 스키마 오류가 있어도 나머지 검사는 값을 하나씩 느슨하게 읽어(읽히지 않는 값은
건너뛰고) 계속한다. 같은 오류를 두 번 말하지 않는다.

구간 검사는 1D(축 x)와 2D·3D(상자 영역·선분 전극, 축 x·y)에서 한다. 3D는 x·y 단면을 2D 규칙으로
보고, 최상위 ``z``(폭·층)와 ``mesh.mesher``는 ``_z_issues``가 본다.
"""

from __future__ import annotations

import math
import re
from collections.abc import Hashable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml
from pydantic import ValidationError

from opentcad.physics.models import BANDGAP_NARROWING, check, parameter_models
from opentcad.physics.params import MATERIAL_CLASS, MATERIALS, parse_overrides
from opentcad.structure.geometry import (
    LENGTH_REL_TOL,
    Box,
    GeometryError,
    boxes_overlap,
    mosfet_geometry,
    segment_hosts,
    segment_of,
    shares_edge,
)
from opentcad.structure.mesh import SLIVER_ABS, on_node, slivers
from opentcad.structure.mesh import axis_nodes as mesh_nodes
from opentcad.structure.schema import AXES, Structure, _conv, _extent, _interval, z_layers
from opentcad.units import format_length

# 점 수 검사(상대)와 구간 비교(소자 길이에 대한 상대) 허용치.
_POINTS_REL_TOL = 1e-9
_LENGTH_REL_TOL = LENGTH_REL_TOL
# 한 축의 복제 노드 수 상한(메모리 폭주 방지, 검사 쪽 보호).
_MAX_AXIS_NODES = 100_000
# 스윕 하나의 점 수 상한: 목록을 만들기 전에 세어 오버플로·거대 할당만 막는다(기존 1D 입력은 이 상한 밑이다).
_MAX_SWEEP_POINTS = 10_000_000
_ULP_MARGIN = 4  # 메쉬 spacing 하한을 좌표 부동소수점 한 칸(ulp)의 몇 배로 잡는가
# 2D 소자 역할(device)과 예약된 영역 이름(실행이 소자를 두르는 공기 영역).
_ROLES = ("gate", "source", "drain", "body")
_RESERVED_REGIONS = ("air",)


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
    if structure is not None and not issues and structure.dimension in (2, 3):
        issues.extend(_mosfet_issues(structure))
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


def _off_grid(points: float) -> bool:
    """(to − 시작)/step가 정수가 아니거나 유한하지 않다(유한한 두 전압의 나눔셈도 극소 step에서는 inf가 된다)."""
    return not math.isfinite(points) or abs(points - round(points)) > _POINTS_REL_TOL * points


def _off_grid_issue(start: float, stop: float, step: float, loc: str, what: str) -> Issue | None:
    """점 수가 정수가 아니거나 유한하지 않으면 격자 오류. 1D 단일 스윕은 기준(9b3566e)처럼 이 검사만 받는다."""
    points = abs(stop - start) / step
    if _off_grid(points):
        return Issue(loc, f"({what})/step가 정수가 아니다: {points:.12g} (점이 격자에 맞지 않는다)")
    return None


def _count_issue(start: float, stop: float, step: float, loc: str, what: str, before: float = 0.0) -> Issue | None:
    """점 수 검사(격자를 만들지 않는다): 정수가 아니거나 유한하지 않으면 격자 오류, 상한을 넘으면 개수 오류.

    ``before``는 같은 스윕의 앞 구간들의 점 수 합이다(합이 상한을 넘는지 본다).
    """
    issue = _off_grid_issue(start, stop, step, loc, what)
    if issue is not None:
        return issue
    points = abs(stop - start) / step
    if before + points > _MAX_SWEEP_POINTS:
        return Issue(loc, f"스윕 점이 너무 많다({before + points:.12g}개, 상한 {_MAX_SWEEP_POINTS})")
    return None


def _monotonic_issue(start: float, stop: float, step: float, loc: str) -> Issue | None:
    """격자 점이 겹치면 간격 오류. 점 수 검사(``_count_issue``)를 통과한 구간에만 부른다.

    실제 격자(``run.sweep.targets``, 앞 구간의 끝 ``start``는 정확한 값)를 만들어
    이웃 점이 스윕 방향으로 엄격히 단조가 아닌(12자리 반올림이나 부동소수점 때문에 같아지는) 곳을 정확한 부동소수점 비교로 찾는다.
    """
    from opentcad.run.sweep import targets  # 지연 import: opentcad.run이 structure를 import한다(순환 방지)

    grid = [start, *targets(start, stop, step)[1:]]
    sign = 1.0 if stop >= start else -1.0
    for k, (a, b) in enumerate(zip(grid, grid[1:])):
        if not sign * (b - a) > 0:
            return Issue(loc, f"step이 너무 작아 격자 점이 겹친다: {step:.6g} V (격자 점 {k}와 {k + 1}이 {a!r} V, {b!r} V로 엄격히 단조가 아니다)")
    return None


def _alias(sweep: dict, key: str, alias: str) -> object:
    """스키마는 필드 이름(start·stop)으로도 읽으므로(1D 기존 동작) 원시 키 from·to와 같은 검사를 받게 한다."""
    return sweep[key] if key in sweep else sweep.get(alias)


def _cross_checks(raw: dict) -> list[Issue]:
    dimension = raw.get("dimension")
    geometry = _geometry(raw) if dimension == 1 else _geometry_2d(raw, dimension) if dimension in (2, 3) else []
    # 전극 종류가 지정한 영역 종류와 다른 전극(contacts.<i>.type 이슈)은 device 역할 이슈에도 쓴다.
    misplaced = {int(i.loc.split(".")[1]) for i in geometry if re.fullmatch(r"contacts\.\d+\.type", i.loc)}
    return [*geometry, *_consistency(raw), *_limits(raw, dimension, misplaced)]


def _region_intervals(raw: dict) -> list[tuple[int, str | None, tuple[float, float]]]:
    """읽을 수 있는 구간을 가진 영역: (번호, 이름, 구간)."""
    out = []
    for i, d in _items(raw, "regions"):
        interval = _lenient(_interval, d.get("x"))
        if interval is not None:
            out.append((i, d.get("name"), interval))
    return out


def _mesh_axis(
    mesh: dict, axis: str, extent: tuple[float, float] | None, eps: float, dimension: int
) -> tuple[list[Issue], list[tuple[float, float]] | None]:
    """축 하나의 메쉬 선 검사. 돌려주는 값: (이슈, 문제 없이 읽힌 (at, spacing) 목록 또는 None)."""
    lines = mesh.get(axis)
    if lines is None:
        return [Issue(f"mesh.{axis}", f"dimension {dimension}에는 mesh.{axis}(메쉬 선 목록)가 필요하다")], None
    if not isinstance(lines, list):
        return [], None
    issues: list[Issue] = []
    pairs: list[tuple[float, float]] = []
    if len(lines) < 2:
        issues.append(Issue(f"mesh.{axis}", "메쉬 선은 2개 이상 있어야 한다"))
    previous = None
    for i, line in enumerate(lines):
        at = _length(line.get("at")) if isinstance(line, dict) else None
        spacing = _length(line.get("spacing")) if isinstance(line, dict) else None
        if at is None:
            continue
        if spacing is not None and spacing > 0:
            pairs.append((at, spacing))
            if dimension in (2, 3) and spacing < SLIVER_ABS:
                # 조각 간격 하한 밑 spacing은 좌표가 늘지 않는 등간격 생성을 만들 수 있어 메쉬를 만들기 전에 막는다(D-4).
                issues.append(
                    Issue(f"mesh.{axis}.{i}.spacing", f"spacing은 {format_length(SLIVER_ABS)} 이상이어야 한다(조각 간격 하한): {format_length(spacing)}")
                )
        loc = f"mesh.{axis}.{i}.at"
        if previous is not None and at - previous <= eps:
            issues.append(Issue(loc, "메쉬 선 위치는 앞의 선보다 커야 한다(엄격히 증가)"))
        previous = at
        if extent is None:
            continue
        lo, hi = extent
        if dimension == 1 and (at < lo - eps or at > hi + eps):  # 1D는 기존 순서: 밖이면 우선 "밖"이다
            issues.append(Issue(loc, f"소자 범위 {_span(extent)} 밖이다: {format_length(at)}"))
        elif i == 0 and abs(at - lo) > eps:
            issues.append(Issue(loc, f"첫 메쉬 선은 소자 시작({format_length(lo)})과 같은 위치여야 한다"))
        elif i == len(lines) - 1 and abs(at - hi) > eps:
            issues.append(Issue(loc, f"마지막 메쉬 선은 소자 끝({format_length(hi)})과 같은 위치여야 한다"))
        elif at < lo - eps or at > hi + eps:
            issues.append(Issue(loc, f"소자 범위 {_span(extent)} 밖이다: {format_length(at)}"))
    if dimension in (2, 3) and not issues and len(pairs) == len(lines):
        # 복제가 진행하지 못하는 spacing(좌표에 더해도 같은 수, x + spacing == x)은 좌표 배열을 만들기 전에 막는다(무진행 반복 방지).
        resolution = _ULP_MARGIN * math.ulp(max(abs(at) for at, _ in pairs))
        stalled = [
            Issue(f"mesh.{axis}.{i}.spacing", f"spacing {format_length(spacing)}이 좌표 크기에 비해 너무 작다(부동소수점 간격의 {_ULP_MARGIN}배 이하): 복제가 진행하지 못한다")
            for i, (_, spacing) in enumerate(pairs)
            if spacing <= resolution
        ]
        if stalled:
            return stalled, None
        # 좌표 배열을 만들기 전에 노드 수를 셌다: 선 쌍마다 안전한 상한 ceil(길이 / 작은 spacing) + 2의 합.
        bound = sum(math.ceil((xh - xl) / min(sl, sh)) + 2 for (xl, sl), (xh, sh) in zip(pairs, pairs[1:]))
        if bound > _MAX_AXIS_NODES:
            return [Issue(f"mesh.{axis}", f"메쉬 노드가 너무 많다({bound})")], None
    return issues, (pairs if not issues and len(pairs) == len(lines) else None)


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
        issues.extend(_mesh_axis(mesh, "x", extent, eps, 1)[0])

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


def _name(d: dict) -> str | None:
    """항목의 이름(문자열이 아니면 스키마가 이미 말했으므로 None)."""
    return d["name"] if isinstance(d.get("name"), str) else None


def _region_boxes(raw: dict) -> list[tuple[int, str | None, object, Box]]:
    """x·y 구간을 모두 읽을 수 있는 영역: (번호, 이름, 재료, 상자)."""
    out = []
    for i, d in _items(raw, "regions"):
        x, y = _lenient(_interval, d.get("x")), _lenient(_interval, d.get("y"))
        if x is not None and y is not None:
            out.append((i, _name(d), d.get("material"), (x, y)))
    return out


def _box_text(box: Box) -> str:
    return f"x {_span(box[0])}, y {_span(box[1])}"


def _contact_nodes(segment: tuple[int, float, tuple[float, float]], nodes: tuple, eps: float) -> set[tuple[int, int]]:
    """전극 선분 위 메쉬 노드 (x 번호, y 번호) 집합. 선분의 값이 노드 위에 없으면 빈 집합."""
    axis, value, (lo, hi) = segment
    fixed, varying = nodes[axis], nodes[1 - axis]
    if not on_node(value, fixed, eps):
        return set()
    fixed_index = int(abs(fixed - value).argmin())
    along = [int(k) for k in ((varying >= lo - eps) & (varying <= hi + eps)).nonzero()[0]]
    return {(fixed_index, k) if axis == 0 else (k, fixed_index) for k in along}


def _geometry_2d(raw: dict, dimension: int = 2) -> list[Issue]:
    """2D·3D 단면 구간 검사: 축, 메쉬 선·조각 간격, 상자 영역, 도핑 상자, 선분 전극, 전극 노드 공유.

    3D는 x·y 단면을 z 방향으로 균일하게 늘이므로 단면 규칙이 2D와 같다(z는 최상위 ``z``로만 쓴다).
    """
    issues: list[Issue] = []
    mesh = raw.get("mesh")
    z_message = "2D에서는 z 축을 쓰지 않는다" if dimension == 2 else "3D의 z는 최상위 z(폭·층)로만 쓴다(z 방향으로 균일하다)"
    for section in ("regions", "doping", "contacts"):
        for i, d in _items(raw, section):
            if d.get("z") is not None:
                issues.append(Issue(f"{section}.{i}.z", z_message))
            for axis in ("x", "y"):
                if d.get(axis) is None:
                    issues.append(Issue(f"{section}.{i}.{axis}", f"dimension {dimension}에는 {axis}가 필요하다"))
    if isinstance(mesh, dict) and mesh.get("z") is not None:
        issues.append(Issue("mesh.z", z_message))

    regions = _region_boxes(raw)
    extent = None
    eps = 0.0
    if regions:
        extent = tuple((min(r[3][a][0] for r in regions), max(r[3][a][1] for r in regions)) for a in (0, 1))
        eps = _LENGTH_REL_TOL * max(hi - lo for lo, hi in extent)
    boxes = [r[3] for r in regions]

    # 메쉬 선과 조각 간격: 축 노드는 두 축 모두 문제 없이 읽혔을 때만 만든다.
    nodes = []
    if isinstance(mesh, dict):
        for a, axis in enumerate(("x", "y")):
            axis_issues, lines = _mesh_axis(mesh, axis, extent[a] if extent else None, eps, dimension)
            issues.extend(axis_issues)
            if lines is None:
                nodes.append(None)
                continue
            nodes.append(mesh_nodes(lines))
            for position, width in slivers(lines, nodes[-1]):
                label = "간격 조각(1e-9 cm 미만)" if width < SLIVER_ABS else "간격 조각(이웃 메쉬 선 spacing의 0.1배 미만)"
                issues.append(Issue(f"mesh.{axis}", f"{label}: 위치 {position * 1e7:.6g} nm에서 폭 {width * 1e7:.6g} nm"))
    node_axes = tuple(nodes) if len(nodes) == 2 and all(n is not None for n in nodes) else None

    # 영역: 넓이 겹침(맞닿음은 겹침이 아니다), 반도체 하나, 절연체는 반도체와 변을 공유
    for n, (j, name_j, _, box_j) in enumerate(regions):
        for i, name_i, _, box_i in regions[:n]:
            if boxes_overlap(box_i, box_j, eps):
                issues.append(Issue(f"regions.{j}", f"영역 '{name_i}'(regions.{i})과 겹친다: {_box_text(box_j)}"))
    classes = [_material_class(r[2]) for r in regions]
    if regions and None not in classes:
        semiconductors = [r for r, c in zip(regions, classes) if c == "semiconductor"]
        if len(semiconductors) != 1:
            issues.append(Issue("regions", f"{dimension}D 실행은 반도체 영역은 하나여야 한다(지금 {len(semiconductors)}개)"))
        for r, c in zip(regions, classes):
            if c == "insulator" and not any(shares_edge(r[3], s[3], eps) or boxes_overlap(r[3], s[3], eps) for s in semiconductors):
                issues.append(Issue(f"regions.{r[0]}", f"절연체 영역 '{r[1]}'이 반도체 영역과 맞닿지 않는다(빈틈)"))

    # 도핑 상자는 그 영역 상자 안, 절연체 영역에는 도핑이 없다
    owners = {r[1]: (r[3], c) for r, c in zip(regions, classes)}
    for i, d in _items(raw, "doping"):
        owner = owners.get(d["region"]) if isinstance(d.get("region"), str) else None
        if owner is None:
            continue
        if owner[1] == "insulator":
            issues.append(Issue(f"doping.{i}.region", f"절연체 영역에는 도핑을 두지 않는다: '{d['region']}'"))
        for a, axis in enumerate(("x", "y")):
            interval = _lenient(_interval, d.get(axis))
            if interval is not None and (interval[0] < owner[0][a][0] - eps or interval[1] > owner[0][a][1] + eps):
                issues.append(
                    Issue(
                        f"doping.{i}.{axis}",
                        f"도핑 구간 {_span(interval)}이 영역 '{d['region']}' 밖으로 나간다(영역 {_span(owner[0][a])})",
                    )
                )

    # 전극: 선분 하나, 어느 영역의 맞닿지 않은 변 위, 종류와 영역 짝
    segments: list[tuple[int, str, tuple[int, float, tuple[float, float]]]] = []
    for i, d in _items(raw, "contacts"):
        x, y = _lenient(_extent, d.get("x")), _lenient(_extent, d.get("y"))
        if x is None or y is None:
            continue
        segment = segment_of(x, y)
        if segment is None:
            issues.append(Issue(f"contacts.{i}", "전극은 선분(한 축은 값)이고 다른 축은 구간이어야 한다"))
            continue
        segments.append((i, str(d.get("name")), segment))
        if not boxes:
            continue
        hosts = segment_hosts(segment, boxes, eps)
        free = [k for k, covered in hosts if not covered]
        if not hosts:
            issues.append(Issue(f"contacts.{i}", "전극 선분이 어느 영역 경계에도 없다(선분 전체가 한 영역의 변 위에 있어야 한다)"))
        elif not free:
            issues.append(Issue(f"contacts.{i}", "전극 선분이 다른 영역과 맞닿은 계면 위에 있다(맞닿지 않은 영역 경계에 둔다)"))
        else:
            wanted = {"ohmic": "semiconductor", "oxide": "insulator"}.get(d["type"]) if isinstance(d.get("type"), str) else None
            if wanted is not None and all(classes[k] not in (None, wanted) for k in free):
                kind = "반도체" if wanted == "semiconductor" else "절연체"
                particle = "은" if d["type"] == "ohmic" else "는"
                issues.append(Issue(f"contacts.{i}.type", f"{d['type']}{particle} {kind} 영역 경계에 둔다: 이 전극은 '{regions[free[0]][1]}' 경계에 있다"))

    # 모든 끝점은 복제 노드 위(D-5)
    if node_axes is not None and extent is not None:
        entries = [(f"regions.{i}", {"x": b[0], "y": b[1]}) for i, _, _, b in regions]
        for section in ("doping", "contacts"):
            for i, d in _items(raw, section):
                entries.append((f"{section}.{i}", {axis: _lenient(_extent, d.get(axis)) for axis in ("x", "y")}))
        for loc, values in entries:
            for a, axis in enumerate(("x", "y")):
                value = values[axis]
                for v in value if isinstance(value, tuple) else () if value is None else (value,):
                    lo, hi = extent[a]
                    if lo - eps <= v <= hi + eps and not on_node(v, node_axes[a], eps):
                        issues.append(Issue(f"{loc}.{axis}", f"끝점 {format_length(v)}이 메쉬 노드에 없다(메쉬 선에 맞춘다)"))

        # 서로 다른 두 전극이 메쉬 노드 하나라도 공유하면 거부(DEVSIM 2D 메셔는 첫 전극에만 경계 노드를 준다)
        claimed: list[tuple[str, set[tuple[int, int]]]] = []
        for i, name, segment in segments:
            mine = _contact_nodes(segment, node_axes, eps)
            for other, taken in claimed:
                if mine & taken:
                    issues.append(Issue(f"contacts.{i}", f"전극 '{other}'와 메쉬 노드를 공유한다(끝점·모서리 포함, 전극은 노드를 나누지 못한다)"))
                    break
            claimed.append((name, mine))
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
            out.append((i, sweep, *(_voltage(v) for v in (_alias(sweep, "from", "start"), _alias(sweep, "to", "stop"), sweep.get("step")))))
    return out


def _consistency(raw: dict) -> list[Issue]:
    issues: list[Issue] = []
    for i, d in _items(raw, "regions"):
        material = d.get("material")
        if isinstance(material, str) and material not in MATERIALS:
            issues.append(Issue(f"regions.{i}.material", f"모르는 재료 '{material}' (아는 재료: {', '.join(MATERIALS)})"))
    for i, d in _items(raw, "regions"):
        # 공기 영역은 devsim 메셔의 2D 실행만 더한다(1D에는 없고, gmsh 메셔는 두르지 않는다).
        if raw.get("dimension") == 2 and _mesher(raw) in (None, "devsim") and d.get("name") in _RESERVED_REGIONS:
            issues.append(Issue(f"regions.{i}.name", f"영역 이름 '{d['name']}'은 예약이다(실행이 소자를 두르는 공기 영역의 이름)"))
    region_names = {_name(d) for _, d in _items(raw, "regions")}
    for i, d in _items(raw, "doping"):
        if isinstance(d.get("region"), str) and d["region"] not in region_names:
            issues.append(Issue(f"doping.{i}.region", f"없는 영역 '{d['region']}'을 가리킨다"))
    for section in ("regions", "contacts", "solve"):
        issues.extend(_duplicates(raw, section))
    contact_names = {_name(d) for _, d in _items(raw, "contacts")}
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
            # 1D 단일 스윕은 기준 동작(정수 등분만)을 지킨다. 점 수 상한과 격자 단조 검사는 2D 단일 스윕과 segments만 받는다.
            loc = f"solve.{i}.sweep.step"
            if raw.get("dimension") == 1:
                issue = _off_grid_issue(start, stop, step, loc, "to − from")
            else:
                issue = _count_issue(start, stop, step, loc, "to − from") or _monotonic_issue(start, stop, step, loc)
            if issue is not None:
                issues.append(issue)
    return issues


def _limits(raw: dict, dimension: object, misplaced: set[int]) -> list[Issue]:
    """차원별 제한: dimension, 영역 수, 전극 배치, 소자 역할, 모델 조합·도핑, 고정 바이어스·구간 스윕, 스윕 시작점."""
    issues: list[Issue] = _z_issues(raw, dimension)
    if dimension == 1:
        if len(_items(raw, "regions")) >= 2:
            issues.append(Issue("regions", "1D 다중 영역은 아직 지원하지 않음(영역은 1개만 쓴다)"))
        for i, d in _items(raw, "regions"):
            if _material_class(d.get("material")) == "insulator":
                issues.append(Issue(f"regions.{i}.material", "1D 실행은 반도체 영역 하나만 받는다"))
        issues.extend(_contact_limits(raw))
    if dimension in (2, 3) and not raw.get("solve"):
        issues.append(Issue("solve", f"{dimension}D는 스윕이 하나 이상 필요하다(점 0 저장·검증·리포트가 스윕을 전제한다)"))
    issues.extend(_device_issues(raw, dimension, misplaced))
    issues.extend(_solve_issues(raw, dimension))
    issues.extend(_model_issues(raw, dimension))
    for i, sweep, start, *_ in _sweeps(raw):
        if start is not None and start != 0:
            issues.append(Issue(f"solve.{i}.sweep.from", f"스윕은 from 0 V만(열평형에서 시작) 받는다: {_alias(sweep, 'from', 'start')!r}"))
    return issues


def _mesher(raw: dict) -> object:
    mesh = raw.get("mesh")
    return mesh.get("mesher") if isinstance(mesh, dict) else None


def _z_issues(raw: dict, dimension: object) -> list[Issue]:
    """최상위 ``z``와 ``mesh.mesher``의 차원 규칙, z 층 수 상한(배열을 만들지 않고 센다).

    필드 하나로 알 수 있는 오류(width ≤ 0, layers < 1, spacing 범위, layers·spacing 둘 중 하나)는 스키마가 말한다.
    """
    issues: list[Issue] = []
    z = raw.get("z")
    mesher = _mesher(raw)
    if dimension == 3:
        if z is None:
            issues.append(Issue("z", "dimension 3에는 z(width와 layers 또는 spacing)가 필요하다"))
        elif isinstance(z, dict):
            layers = _z_layer_count(z)
            if layers is not None and layers + 1 > _MAX_AXIS_NODES:
                issues.append(Issue("z.layers", f"메쉬 노드가 너무 많다({layers + 1})"))
        if mesher == "devsim":
            issues.append(Issue("mesh.mesher", "dimension 3은 gmsh만 쓴다"))
    elif dimension in (1, 2) and z is not None:
        issues.append(Issue("z", "z는 dimension 3에서만 쓴다"))
    if dimension == 1 and mesher is not None:
        issues.append(Issue("mesh.mesher", "dimension 1에는 쓸 수 없다"))
    return issues


def _z_layer_count(z: dict) -> int | float | None:
    """읽을 수 있는 z의 층 수(스키마가 거부할 값이면 None). spacing이면 ``z_layers``로 센다."""
    layers, spacing = z.get("layers"), z.get("spacing")
    if (layers is None) == (spacing is None):
        return None
    if layers is not None:
        return layers if isinstance(layers, int) and not isinstance(layers, bool) and layers >= 1 else None
    width, spacing = _length(z.get("width")), _length(spacing)
    if width is None or spacing is None or not (width > 0 and 0 < spacing <= width):
        return None
    return z_layers(width, spacing)


def _device_issues(raw: dict, dimension: object, misplaced: set[int]) -> list[Issue]:
    """``device``(소자 종류와 전극 역할) 규칙. 기하가 필요한 규칙(채널 길이, gate 덮음)은 ``_mosfet_issues``다."""
    device = raw.get("device")
    if dimension not in (1, 2, 3) or (device is not None and not isinstance(device, dict)):
        return []  # 형이 틀린 값은 스키마가 이미 말했다
    issues: list[Issue] = []
    kind = device.get("kind") if device else None
    if dimension == 1:
        if kind == "mosfet":
            issues.append(Issue("device.kind", "1D는 diode만 쓴다(mosfet은 2D에서만)"))
        elif kind == "diode":
            issues.extend(
                Issue(f"device.{key}", "diode는 channel·역할 전극을 쓰지 않는다")
                for key in ("channel", *_ROLES)
                if device.get(key) is not None
            )
        return issues
    if device is None or kind == "diode":
        topic = "dimension 2는" if dimension == 2 else "dimension 3은"
        return [Issue("device.kind" if kind else "device", f"{topic} device.kind: mosfet이 필수다")]
    if kind != "mosfet":
        return issues
    channel = device.get("channel")
    if channel is None:
        issues.append(Issue("device.channel", "mosfet은 channel이 필요하다"))
    elif channel == "p":
        issues.append(Issue("device.channel", "p채널은 아직 지원하지 않음(channel: n만 실행한다)"))
    contacts: dict[str, tuple[int, dict]] = {}  # misplaced: 선언한 type이 놓인 영역 종류와 맞지 않는 전극 번호
    for i, d in _items(raw, "contacts"):
        if _name(d) is not None:
            contacts.setdefault(d["name"], (i, d))
    roles: dict[str, str] = {}
    for role in _ROLES:
        name = device.get(role)
        if name is None:
            issues.append(Issue(f"device.{role}", f"mosfet은 {role} 전극 이름이 필요하다"))
        elif isinstance(name, str) and name not in contacts:
            issues.append(Issue(f"device.{role}", f"없는 전극 '{name}'을 가리킨다"))
        elif isinstance(name, str):
            roles[role] = name
    if len(set(roles.values())) < len(roles):
        issues.append(Issue("device", f"역할마다 다른 전극이어야 한다: {', '.join(f'{r} = {n}' for r, n in roles.items())}"))
    for role, name in roles.items():
        index, contact = contacts[name]
        kind_of = contact.get("type")
        if role == "gate":
            if kind_of != "oxide":
                issues.append(Issue("device.gate", f"gate는 산화막 위의 oxide 전극이어야 한다: 전극 '{name}'의 type은 {kind_of!r}"))
            elif index in misplaced:
                issues.append(Issue("device.gate", f"gate는 산화막 위의 oxide 전극이어야 한다: 전극 '{name}'(contacts.{index})은 절연체 영역 경계에 없다"))
        elif kind_of != "ohmic":
            issues.append(Issue(f"device.{role}", f"{role} 전극은 반도체 영역의 ohmic 전극이어야 한다: 전극 '{name}'의 type은 {kind_of!r}"))
        elif index in misplaced:
            issues.append(Issue(f"device.{role}", f"{role} 전극은 반도체 영역의 ohmic 전극이어야 한다: 전극 '{name}'(contacts.{index})은 반도체 영역 경계에 없다"))
    return issues


def _mosfet_issues(structure: Structure) -> list[Issue]:
    """MOSFET 기하(D-13): 채널 길이·산화막 두께·n+ 상자·gate 덮음. 앞 검사를 모두 통과한 구조에만 부른다."""
    if structure.device is None or structure.device.kind != "mosfet":
        return []
    try:
        mosfet_geometry(structure)
    except GeometryError as e:
        return [Issue(e.loc, str(e))]
    return []


def _solve_issues(raw: dict, dimension: object) -> list[Issue]:
    """고정 바이어스(``bias``)와 구간 스윕(``segments``) 규칙."""
    issues: list[Issue] = []
    contacts = {_name(d) for _, d in _items(raw, "contacts")}
    for i, d in _items(raw, "solve"):
        sweep = d.get("sweep")
        bias = d.get("bias")
        if bias is not None and dimension == 1:
            issues.append(Issue(f"solve.{i}.bias", "1D에서는 bias를 아직 지원하지 않음(스윕 전극만 전압을 건다)"))
        elif isinstance(bias, dict):
            swept = sweep.get("contact") if isinstance(sweep, dict) else None
            for name in bias:
                if name == swept:
                    issues.append(Issue(f"solve.{i}.bias.{name}", f"스윕 전극 '{name}'에는 bias를 줄 수 없다(스윕이 전압을 정한다)"))
                elif name not in contacts:
                    issues.append(Issue(f"solve.{i}.bias.{name}", f"없는 전극 '{name}'을 가리킨다"))
        segments = sweep.get("segments") if isinstance(sweep, dict) else None
        if segments is None:
            continue
        if dimension == 1:
            issues.append(Issue(f"solve.{i}.sweep.segments", "1D에서는 segments를 아직 지원하지 않음(to·step 하나만 쓴다)"))
        elif isinstance(segments, list):
            issues.extend(_segment_issues(i, _voltage(_alias(sweep, "from", "start")), segments))
    return issues


def _segment_issues(index: int, start: float | None, segments: list) -> list[Issue]:
    """구간 스윕: to가 같은 방향으로 엄격히 늘거나 줄고, 구간마다 (to − 시작)/step이 정수다."""
    issues: list[Issue | None] = []
    # 점 수 검사는 모든 구간에 먼저 하고, 격자를 만드는 단조 검사는 상한을 한 번도 넘지 않았을 때만 한다.
    # 단조 검사의 이슈는 구간 순서를 지키도록 자리(None)를 잡아 둔다.
    pending: list[tuple[int, float, float, float, str]] = []
    over_limit = False
    previous, direction, total = start, None, 0.0
    for j, segment in enumerate(segments):
        if not isinstance(segment, dict) or previous is None:
            break
        to, step = _voltage(segment.get("to")), _voltage(segment.get("step"))
        if to is None:
            break
        base = f"solve.{index}.sweep.segments.{j}"
        sign = (to > previous) - (to < previous)
        if direction is None and sign == 0:
            issues.append(Issue(f"{base}.to", "from과 to가 같다(스윕할 구간이 없다)"))
        elif direction is None:
            direction = sign
        elif sign != direction:
            issues.append(Issue(f"{base}.to", f"to는 같은 방향으로 엄격히 늘거나 줄어야 한다: 앞 구간 끝 {previous:g} V -> {to:g} V"))
        if step is not None and step > 0:
            points = abs(to - previous) / step
            issue = _count_issue(previous, to, step, f"{base}.step", "to − 시작", total)
            if issue is None:
                total += points
                pending.append((len(issues), previous, to, step, f"{base}.step"))
                issues.append(None)
            else:
                over_limit = over_limit or "너무 많다" in issue.message
                issues.append(issue)
        previous = to
    if not over_limit:
        for slot, begin, end, step, loc in pending:
            issues[slot] = _monotonic_issue(begin, end, step, loc)
    return [i for i in issues if i is not None]


def _material_class(material: object) -> str | None:
    return MATERIAL_CLASS.get(material) if isinstance(material, str) else None


def _model_issues(raw: dict, dimension: object) -> list[Issue]:
    """``physics.models`` 조합 규칙(카탈로그), 1D 실행 조건, 꺼진 모델의 파라미터 덮어쓰기, Klaassen 도핑."""
    physics = raw.get("physics")
    models = physics.get("models") if isinstance(physics, dict) else None
    if not (isinstance(models, list) and all(isinstance(m, str) for m in models)):
        return []  # 형이 틀린 목록은 스키마가 이미 말했다
    # 차원은 그대로 넘긴다(R7). 스키마가 이미 거부한 차원 값이면 2D 기준으로 이름·조합만 본다.
    issues = [
        Issue(f"physics.models.{suffix}" if suffix else "physics.models", message)
        for suffix, message in check(models, dimension if dimension in (1, 2, 3) else 2)
    ]
    if dimension in (1, 2, 3):
        if "continuity" not in models:
            # assemble.drift_diffusion은 연속 방정식을 항상 조립하므로 빼면 선언하지 않은 물리가 돈다.
            issues.append(Issue("physics.models", f"{dimension}D 실행은 continuity가 필요하다(단자 전류)"))
        # Klaassen·BGN의 도핑 규칙은 그 모델을 쓸 수 있는 차원에서만 본다(3D는 R7이 이미 거부한다).
        if "mobility.klaassen" in models and dimension in (1, 2):
            klaassen = _klaassen_doping if dimension == 1 else _klaassen_doping_2d
            issues.extend(klaassen(raw, models.index("mobility.klaassen")))
        if BANDGAP_NARROWING in models and dimension in (1, 2):
            issues.extend(_undoped(raw, dimension))
    if isinstance(physics.get("params"), dict):
        owners = parameter_models(models)  # assemble·카드와 같은 소유자 별칭(fulljac은 philips 파라미터를 쓴다)
        for material, table in parse_overrides(physics["params"])[0].items():
            for name in table:
                model = MATERIALS[material][name].model
                if model is not None and model not in owners:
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


def _undoped(raw: dict, dimension: int) -> list[Issue]:
    """R10: ``bandgap_narrowing.slotboom``은 모든 반도체 노드에 도핑(donor 또는 acceptor)이 있어야 한다(ln N).

    donor 구간과 acceptor 구간의 합집합이 반도체 영역을 덮지 못하면 거부한다(덮개 판단은 Klaassen 검사와 같은 도우미).
    """
    issues: list[Issue] = []
    species = ("donor", "acceptor")
    if dimension == 1:
        materials = {i: d.get("material") for i, d in _items(raw, "regions")}
        for i, name, (lo, hi) in _region_intervals(raw):
            if _material_class(materials[i]) != "semiconductor":
                continue
            intervals = [
                iv
                for _, d in _items(raw, "doping")
                if d.get("region") == name and d.get("species") in species
                for iv in [_lenient(_interval, d.get("x"))]
                if iv is not None
            ]
            gap = _uncovered((lo, hi), intervals, _LENGTH_REL_TOL * (hi - lo))
            if gap is not None:
                issues.append(Issue("doping", _undoped_message(name, _span(gap))))
    else:
        for _, name, material, region in _region_boxes(raw):
            if _material_class(material) != "semiconductor":
                continue
            eps = _LENGTH_REL_TOL * max(region[a][1] - region[a][0] for a in (0, 1))
            boxes = []
            for _, d in _items(raw, "doping"):
                if d.get("region") == name and d.get("species") in species:
                    x, y = _lenient(_interval, d.get("x")), _lenient(_interval, d.get("y"))
                    if x is not None and y is not None:
                        boxes.append((x, y))
            gap = _uncovered_box(region, boxes, eps)
            if gap is not None:
                issues.append(Issue("doping", _undoped_message(name, _box_text(gap))))
    return issues


def _undoped_message(region: str, where: str) -> str:
    return f"{BANDGAP_NARROWING}은 모든 반도체 노드에 도핑이 있어야 한다(ln N): 영역 '{region}'에 도핑이 없는 구간 {where}"


def _uncovered_box(region: Box, boxes: list[Box], eps: float) -> Box | None:
    """``region``에서 ``boxes``의 합집합이 덮지 못하는 첫 칸(끝점으로 좌표를 압축한 격자 칸, 모두 덮으면 None)."""
    cuts = []
    for a in (0, 1):
        lo, hi = region[a]
        points = {lo, hi} | {min(max(v, lo), hi) for box in boxes for v in box[a]}
        cuts.append(sorted(points))
    for x0, x1 in zip(cuts[0], cuts[0][1:]):
        for y0, y1 in zip(cuts[1], cuts[1][1:]):
            if x1 - x0 <= eps or y1 - y0 <= eps:
                continue
            cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
            if not any(b[0][0] <= cx < b[0][1] and b[1][0] <= cy < b[1][1] for b in boxes):
                return (x0, x1), (y0, y1)
    return None


def _klaassen_doping_2d(raw: dict, index: int) -> list[Issue]:
    """2D ``mobility.klaassen``: 반도체 영역 상자를 donor 상자 합집합과 acceptor 상자 합집합이 각각 덮어야 한다."""
    issues: list[Issue] = []
    for _, name, material, region in _region_boxes(raw):
        if _material_class(material) != "semiconductor":
            continue
        eps = _LENGTH_REL_TOL * max(region[a][1] - region[a][0] for a in (0, 1))
        for species in ("donor", "acceptor"):
            boxes = []
            for _, d in _items(raw, "doping"):
                if d.get("region") == name and d.get("species") == species:
                    x, y = _lenient(_interval, d.get("x")), _lenient(_interval, d.get("y"))
                    if x is not None and y is not None:
                        boxes.append((x, y))
            gap = _uncovered_box(region, boxes, eps)
            if gap is not None:
                issues.append(
                    Issue(
                        f"physics.models.{index}",
                        "mobility.klaassen은 donor·acceptor가 영역 전체에서 양수여야 한다(원본 식이 0 도핑에서 0으로 나눈다): "
                        f"영역 '{name}'에 {species} 도핑이 없는 구간 {_box_text(gap)}",
                    )
                )
    return issues


def _contact_limits(raw: dict) -> list[Issue]:
    """1D 전극은 소자 양끝에 하나씩 정확히 둘이고 종류는 ohmic이다."""
    contacts = _items(raw, "contacts")
    regions = _region_intervals(raw)
    issues: list[Issue] = []
    for i, d in contacts:
        if d.get("type") == "oxide":
            issues.append(Issue(f"contacts.{i}.type", "1D 전극은 ohmic만 쓴다(oxide 전극은 2D 게이트용이다)"))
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
