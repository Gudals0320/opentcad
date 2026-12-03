"""멀티셀 M1 할 일 1: ``insulator_interfaces``(절연체-절연체 계면 목록) 시험(devsim 없이).

기준 입력은 tests/data/multicell/tiny-cyl.yaml(core | ch | tox | nit | box 스택)이다. 순수 기하 질의라 스키마만 통과한
``Structure``(교차 검사 없이)로 gmsh·3D 갈래도 본다.
"""

from __future__ import annotations

from pathlib import Path

import yaml

from opentcad.structure import insulator_interfaces
from opentcad.structure.schema import Structure

TINY_CYL = Path(__file__).resolve().parent / "data" / "multicell" / "tiny-cyl.yaml"


def _raw() -> dict:
    return yaml.safe_load(TINY_CYL.read_text(encoding="utf-8"))


def test_변을_공유하는_절연체_쌍을_구조_파일_순서로_낸다():
    structure = Structure.model_validate(_raw())
    assert insulator_interfaces(structure) == [("tox_nit", "tox", "nit"), ("nit_box", "nit", "box")]


def test_앞_영역이_region0이다():
    raw = _raw()
    core, ch, tox, nit, box = raw["regions"]
    raw["regions"] = [core, ch, tox, box, nit]
    assert insulator_interfaces(Structure.model_validate(raw)) == [("tox_nit", "tox", "nit"), ("box_nit", "box", "nit")]


def test_gmsh와_3D는_빈_목록이다():
    raw = _raw()
    raw["mesh"]["mesher"] = "gmsh"
    assert insulator_interfaces(Structure.model_validate(raw)) == []
    raw = _raw()
    raw["dimension"] = 3
    assert insulator_interfaces(Structure.model_validate(raw)) == []
