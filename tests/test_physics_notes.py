"""물리 모듈·유도 노트·파라미터 출처의 기계 검사(내용의 맞고 틀림은 사람이 노트를 읽어 본다).

검사하는 것: 노트 파일이 있는가, 코드 주석의 ``(식 N)``이 짝 노트의 식 번호 ``(N)``을 가리키는가,
파라미터 출처가 원본 파일 줄·입력·문헌을 가리키는가, 옮긴 파일 머리에 출처 문구가 있는가.

식 번호 규칙: 같은 이름 노트의 식은 괄호 안 정수 ``(식 N)``이고, 다른 노트는 괄호 밖에 '<노트>.md 식 N'으로 쓴다.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from opentcad.physics import models
from opentcad.physics.params import MATERIALS

PHYSICS_DIR = Path(models.__file__).parent

# 노트가 따로 없는 파일: 식 도우미(model_create), 카탈로그·조립·파라미터 표, 패키지 표지.
NO_NOTE = {"model_create", "models", "assemble", "params", "__init__"}

# 모델 노트 말고도 있어야 하는 노트(접촉·계면·전류 방향 전계).
EXTRA_NOTES = ["contacts.md", "interfaces.md", "current_direction.md"]

MODULES = sorted(p for p in PHYSICS_DIR.glob("*.py") if p.stem not in NO_NOTE)


def test_모델_노트와_추가_노트가_있다():
    for name in [spec.note for spec in models.MODELS.values()] + EXTRA_NOTES:
        assert (PHYSICS_DIR / name).is_file(), name


def test_노트가_필요한_모든_py에_같은_이름의_md가_있다():
    assert MODULES  # 검사 대상이 비어 있으면 시험이 아무것도 보지 않는다
    for path in MODULES:
        assert path.with_suffix(".md").is_file(), path.name


@pytest.mark.parametrize("path", MODULES, ids=lambda p: p.stem)
def test_주석의_식_번호는_짝_노트에_있다(path):
    note = path.with_suffix(".md").read_text(encoding="utf-8")
    numbers = {int(n) for group in re.findall(r"\(식 ([^)]*)\)", path.read_text(encoding="utf-8")) for n in re.findall(r"\d+", group)}
    for n in sorted(numbers):
        # 노트는 식 번호를 "(N)" 또는 굵은 글씨 "**식 N (제목)**"로 적는다.
        assert f"({n})" in note or re.search(rf"\*\*식 {n}\b", note), f"{path.name}: (식 {n})이 {path.with_suffix('.md').name}에 없다"


# 원본 파일 뒤에 줄 번호 또는 원본의 대입 식("simple_physics.py: eps_si = 11.1"), 또는 입력("input:..."), 문헌("문헌: 저자, ...").
SOURCE_POINTER = re.compile(r"\.py:\s*\S|input:|문헌:\s*\S")


def test_모든_ParamSpec_출처가_원본_줄이나_입력을_가리킨다():
    specs = [(m, n, s) for m, table in MATERIALS.items() for n, s in table.items()]
    assert specs
    for material, name, spec in specs:
        assert spec.source, f"{material}.{name}"
        assert SOURCE_POINTER.search(spec.source), f"{material}.{name}: {spec.source}"


@pytest.mark.parametrize("path", MODULES, ids=lambda p: p.stem)
def test_옮긴_py_머리에_출처가_있다(path):
    head = path.read_text(encoding="utf-8").split('"""')[1]
    assert "출처:" in head, path.name
    if "출처: 문헌" not in head:
        assert "DEVSIM 2.12.0" in head or "devsim_density_gradient 58bc1bb" in head, path.name
    if "DEVSIM 2.12.0" in head or "devsim_density_gradient 58bc1bb" in head:
        assert "Apache-2.0" in head, path.name
