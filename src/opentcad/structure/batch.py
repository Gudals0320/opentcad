"""배치 목록 파일 읽기와 solve마다 자식 나누기.

목록 파일은 구조 파일 경로의 목록이다(``batch_version: 1``, ``name``, ``children``). 목록 파일 읽기(``load_batch``)가
각 구조 파일을 검사하고, solve 항목 하나마다 자식 하나로 나눈다. 자식 원문은 그 solve 하나만 가진 완전한 구조 파일이라
목록 파일 없이 다시 돌릴 수 있다. 거부는 구조 파일과 같은 ``StructureError``이고 줄마다 ``<파일>: <위치>: <까닭>``이다.

devsim을 쓰지 않는다.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Any, Literal

import yaml
from pydantic import Field, ValidationError, field_validator

from opentcad.structure.schema import RunName, Structure, _Strict
from opentcad.structure.validate import (
    Issue,
    StructureError,
    _DuplicateKeyError,
    _schema_issue,
    _UniqueKeyLoader,
    _yaml_issue,
    validate_structure,
)

BATCH_VERSION = 1
# 배치 출력 폴더의 파일 이름(E-7). 자식 폴더 이름(레이블)이 이것이거나 `.error.txt`로 끝나면 부딪친다.
_RESERVED_LABELS = frozenset({"input.yaml", "batch.json", "batch-extract.json", "verify.json", "report.html"})


@dataclass(frozen=True)
class BatchChild:
    """배치 자식 하나: solve 하나를 가진 구조와 그 구조의 완전한 원문(``structure``를 다시 읽으면 같다)."""

    label: str
    structure: Structure
    source_text: str


@dataclass(frozen=True)
class BatchSpec:
    """읽은 목록 파일: 실행 이름, 자식(목록 순서, 구조 파일 안에서는 solve 순서), 목록 파일 원문."""

    name: str
    children: tuple[BatchChild, ...]
    source_text: str


class _BatchFile(_Strict):
    batch_version: Literal[1]
    name: RunName
    children: list[str] = Field(min_length=1)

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


def _top_issues(data: Any) -> list[Issue]:
    """목록 파일 최상위 표의 형식 오류. 모르는 키는 위치 ``(최상위)``다."""
    try:
        _BatchFile.model_validate(data)
    except ValidationError as e:
        return [
            Issue("(최상위)", f"모르는 키다(쓸 수 없는 항목): {err['loc'][-1]}")
            if err["type"] == "extra_forbidden"
            else _schema_issue(err)
            for err in e.errors()
        ]
    return []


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

    issues = _top_issues(data)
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
            if child.label in seen:
                issues.append(Issue("children", f"자식 이름이 겹친다: {child.label}"))
            seen.add(child.label)
            children.append(child)
    if issues:
        raise StructureError(source, issues)
    return BatchSpec(data["name"], tuple(children), text)
