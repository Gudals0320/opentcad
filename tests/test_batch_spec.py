"""structure/batch.py 시험: 배치 목록 파일 읽기, solve마다 자식 나누기, 기준 L 스윕 예제(examples/shortchannel).

devsim 없이 돈다. 거부 사례는 위치(``children.<i>`` 등)와 문구의 핵심 낱말로 확인한다.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
import yaml

from opentcad.structure import (
    Structure,
    StructureError,
    axis_nodes,
    is_batch_file,
    load_batch,
    load_structure,
    mosfet_geometry,
    split_by_solve,
    validate_structure,
)
from opentcad.structure.batch import BATCH_VERSION, BatchChild, BatchSpec
from opentcad.structure.mesh import axis_stats

ROOT = Path(__file__).resolve().parent.parent
SHORT = ROOT / "examples" / "shortchannel"
BATCH = SHORT / "batch.yaml"
REFERENCE = ROOT / "examples" / "mosfet2d.yaml"

UM = 1e-4  # cm
# (파일 이름 꼴, 채널 길이 L [cm], x 노드 수)
SWEEP = [("L2p00", 2.0 * UM, 181), ("L1p00", 1.0 * UM, 155), ("L0p50", 0.5 * UM, 151), ("L0p35", 0.35 * UM, 136), ("L0p25", 0.25 * UM, 126)]
LABELS = [f"mosfet-2d-{tag}.{solve}" for tag, _, _ in SWEEP for solve in ("idvg", "idvg-sat")]


@pytest.fixture(scope="module")
def spec() -> BatchSpec:
    return load_batch(BATCH)


def _write(tmp_path: Path, text: str, children: tuple[str, ...] = ("mosfet2d-L2p00.yaml",)) -> Path:
    """tmp_path에 목록 파일 text와 예제 자식 파일(있는 이름만) 복사본을 둔다."""
    for name in children:
        if (SHORT / name).exists():
            shutil.copy(SHORT / name, tmp_path / name)
    path = tmp_path / "batch.yaml"
    path.write_text(text, encoding="utf-8")
    return path


def _reject(path: Path) -> list[tuple[str, str]]:
    with pytest.raises(StructureError) as e:
        load_batch(path)
    return [(i.loc, i.message) for i in e.value.issues]


def _assert_issue(issues: list[tuple[str, str]], loc: str, word: str) -> None:
    assert any(l == loc and word in m for l, m in issues), f"{loc!r}에 {word!r}가 든 문구가 없다: {issues}"


# --- (d) 거부 사례 -----------------------------------------------------------

GOOD_CHILDREN = "children:\n  - mosfet2d-L2p00.yaml\n"


@pytest.mark.parametrize(
    ("text", "loc", "word"),
    [
        ("batch_version: 2\nname: x\n" + GOOD_CHILDREN, "batch_version", "1"),
        ("batch_version: '1'\nname: x\n" + GOOD_CHILDREN, "batch_version", "1"),
        ("batch_version: true\nname: x\n" + GOOD_CHILDREN, "batch_version", "1"),
        ("batch_version: false\nname: x\n" + GOOD_CHILDREN, "batch_version", "1"),
        ("batch_version: 1.0\nname: x\n" + GOOD_CHILDREN, "batch_version", "1"),
        ("name: x\n" + GOOD_CHILDREN, "batch_version", "필수"),
        ("batch_version: 1\nname: -bad\n" + GOOD_CHILDREN, "name", "name"),
        ("batch_version: 1\nchildren:\n  - mosfet2d-L2p00.yaml\n", "name", "필수"),
        ("batch_version: 1\nname: x\nchildren: []\n", "children", "1개 이상"),
        ("batch_version: 1\nname: x\nchildren: mosfet2d-L2p00.yaml\n", "children", "목록"),
        ("batch_version: 1\nname: x\n", "children", "필수"),
        ("batch_version: 1\nname: x\nchildren:\n  - 3\n", "children.0", "문자열"),
        ("batch_version: 1\nname: x\nchildren:\n  - nothere.yaml\n", "children.0", "파일을 찾을 수 없다"),
        ("batch_version: 1\nname: x\n" + GOOD_CHILDREN + "extra: 1\n", "(최상위)", "extra"),
        ("batch_version: 1\nname: x\nname: y\n" + GOOD_CHILDREN, "(최상위)", "중복"),
        ("- 1\n- 2\n", "(최상위)", "표"),
        ("batch_version: 1\nname: x\nchildren:\n  - mosfet2d-L2p00.yaml\n  - mosfet2d-L2p00.yaml\n", "children", "자식 이름이 겹친다: mosfet-2d-L2p00.idvg"),
    ],
)
def test_rejects(tmp_path, text, loc, word):
    _assert_issue(_reject(_write(tmp_path, text)), loc, word)


def test_rejects_all_problems_at_once(tmp_path):
    issues = _reject(_write(tmp_path, "batch_version: 2\nname: -bad\nchildren: []\nextra: 1\n"))
    assert {loc for loc, _ in issues} == {"batch_version", "name", "children", "(최상위)"}


def test_rejects_missing_batch_file(tmp_path):
    _assert_issue(_reject(tmp_path / "none.yaml"), "(파일)", "찾을 수 없다")


def test_rejects_child_with_structure_error(tmp_path):
    text = (SHORT / "mosfet2d-L2p00.yaml").read_text(encoding="utf-8")
    assert "temperature: 300 K" in text
    (tmp_path / "bad.yaml").write_text(text.replace("temperature: 300 K", "temperature: 0 K"), encoding="utf-8")
    path = _write(tmp_path, "batch_version: 1\nname: x\nchildren:\n  - bad.yaml\n", children=())
    # 위치는 자식 번호, 문구는 `<파일 이름>: <원래 위치>: <원래 문구>`다.
    issues = _reject(path)
    assert issues == [("children.0", "bad.yaml: temperature: 온도는 양수여야 한다")]


@pytest.mark.parametrize(
    ("name", "solve"),
    [
        ("input", "yaml"),
        ("batch", "json"),
        ("batch-extract", "json"),
        ("verify", "json"),
        ("report", "html"),
        ("trial.error", "txt"),
        ("a.b.error", "txt"),
    ],
)
def test_rejects_reserved_child_label(tmp_path, name, solve):
    # 레이블이 배치 폴더의 파일 이름과 같거나 .error.txt로 끝나면 자식 폴더·오류 파일과 부딪친다(E-8).
    raw = yaml.safe_load((SHORT / "mosfet2d-L2p00.yaml").read_text(encoding="utf-8"))
    raw["name"] = name
    raw["solve"] = [{**raw["solve"][0], "name": solve}]
    (tmp_path / "reserved.yaml").write_text(yaml.safe_dump(raw, allow_unicode=True, sort_keys=False), encoding="utf-8")
    path = _write(tmp_path, "batch_version: 1\nname: x\nchildren:\n  - reserved.yaml\n", children=())
    _assert_issue(_reject(path), "children.0", f"{name}.{solve}")
    _assert_issue(_reject(path), "children.0", "예약")


def test_rejects_structure_without_solve(tmp_path):
    raw = yaml.safe_load((ROOT / "examples" / "diode1d.yaml").read_text(encoding="utf-8"))
    del raw["solve"]
    (tmp_path / "nosolve.yaml").write_text(yaml.safe_dump(raw, allow_unicode=True, sort_keys=False), encoding="utf-8")
    path = _write(tmp_path, "batch_version: 1\nname: x\nchildren:\n  - nosolve.yaml\n", children=())
    _assert_issue(_reject(path), "children.0", "solve가 없는 구조는 배치 자식이 될 수 없다")


def test_rejects_absolute_child_path(tmp_path):
    # 절대 경로 항목은 목록 파일 폴더 밖을 가리키므로 거부한다. 파일이 실제로 있어도 같다.
    child = tmp_path / "mosfet2d-L2p00.yaml"
    shutil.copy(SHORT / "mosfet2d-L2p00.yaml", child)
    path = _write(tmp_path, f"batch_version: 1\nname: x\nchildren:\n  - {child.as_posix()}\n", children=())
    assert _reject(path) == [("children.0", "절대 경로는 쓸 수 없다(목록 파일 폴더 기준 상대 경로)")]


def test_child_file_is_read_once(tmp_path, monkeypatch):
    # 두 번째 읽기에서 다른 내용(solve 없음)을 주면 두 번 읽던 코드는 KeyError였다. 한 번만 읽으면 정상이다.
    path = _write(tmp_path, GOOD_CHILDREN.join(["batch_version: 1\nname: x\n", ""]))
    child = (tmp_path / "mosfet2d-L2p00.yaml").resolve()
    original, reads = Path.read_text, []

    def read_text(self, *args, **kwargs):
        text = original(self, *args, **kwargs)
        if self.resolve() != child:
            return text
        reads.append(text)
        return text if len(reads) == 1 else "name: swapped\n"

    monkeypatch.setattr(Path, "read_text", read_text)
    spec = load_batch(path)
    assert len(reads) == 1 and [c.label for c in spec.children] == ["mosfet-2d-L2p00.idvg", "mosfet-2d-L2p00.idvg-sat"]


def test_rejection_keeps_every_child_problem(tmp_path):
    # 한 자식의 문제와 다른 자식 파일 없음이 한 번에 나온다.
    path = _write(tmp_path, "batch_version: 1\nname: x\nchildren:\n  - nothere.yaml\n  - nope.yaml\n")
    assert [loc for loc, _ in _reject(path)] == ["children.0", "children.1"]


# --- (a) 예제 목록 -----------------------------------------------------------


def test_example_batch_children_in_order(spec):
    assert isinstance(spec, BatchSpec)
    assert spec.name == "shortchannel-L"
    assert spec.source_text == BATCH.read_text(encoding="utf-8")
    assert [c.label for c in spec.children] == LABELS
    assert all(isinstance(c, BatchChild) for c in spec.children)
    assert BATCH_VERSION == 1


def test_example_children_one_solve_with_expected_L_and_bias(spec):
    lengths = {tag: length for tag, length, _ in SWEEP}
    for child in spec.children:
        assert child.structure.name == child.label
        assert len(child.structure.solve) == 1
        tag = child.label.split(".")[0].removeprefix("mosfet-2d-")
        solve = child.structure.solve[0]
        assert child.label.endswith("." + solve.name)
        assert mosfet_geometry(child.structure).L == pytest.approx(lengths[tag], rel=1e-9)
        assert solve.bias == {"drain": pytest.approx(0.05 if solve.name == "idvg" else 1.5)}
        assert solve.name in ("idvg", "idvg-sat")


def test_child_source_text_revalidates_to_same_structure(spec):
    for child in spec.children:
        again = validate_structure(yaml.safe_load(child.source_text), child.label)
        assert again == child.structure
        assert "batch" not in child.source_text  # 목록 파일 경로는 자식 원문에 들어가지 않는다


def test_split_by_solve_one_child_per_solve():
    path = SHORT / "mosfet2d-L2p00.yaml"
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    children = split_by_solve(load_structure(path), raw, str(path))
    assert [c.label for c in children] == ["mosfet-2d-L2p00.idvg", "mosfet-2d-L2p00.idvg-sat"]
    assert [yaml.safe_load(c.source_text)["solve"][0]["name"] for c in children] == ["idvg", "idvg-sat"]
    assert all(isinstance(c.structure, Structure) for c in children)


# --- (b) 기준 소자와의 관계 ----------------------------------------------------


def test_L2p00_idvg_equals_reference_except_name(spec):
    child = spec.children[0]
    assert child.label == "mosfet-2d-L2p00.idvg"
    reference = load_structure(REFERENCE).model_dump()
    got = child.structure.model_dump()
    assert got.pop("name") == "mosfet-2d-L2p00.idvg"
    assert reference.pop("name") == "mosfet-2d"
    assert got == reference


# --- (c) 메쉬 ----------------------------------------------------------------


@pytest.mark.parametrize(("tag", "length", "n_x"), SWEEP)
def test_x_mesh_node_counts_and_ratio(tag, length, n_x):
    structure = load_structure(SHORT / f"mosfet2d-{tag}.yaml")
    x = axis_nodes(structure)["x"]
    assert len(x) == n_x
    # Si 영역은 x 전체를 덮으므로 Si 범위 = 축 전체다.
    assert axis_stats(x).max_ratio <= 1.2


# --- (e) is_batch_file -------------------------------------------------------


def test_is_batch_file(tmp_path):
    assert is_batch_file(BATCH)
    assert not is_batch_file(REFERENCE)
    assert not is_batch_file(tmp_path / "none.yaml")
    (tmp_path / "bin.yaml").write_bytes(b"\xff\xfe\x00bad")
    assert not is_batch_file(tmp_path / "bin.yaml")
    (tmp_path / "list.yaml").write_text("- batch_version\n", encoding="utf-8")
    assert not is_batch_file(tmp_path / "list.yaml")
    (tmp_path / "dup.yaml").write_text("batch_version: 1\nbatch_version: 1\n", encoding="utf-8")
    assert is_batch_file(tmp_path / "dup.yaml")  # 중복 키 거부는 load_batch의 일이다
