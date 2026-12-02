"""structure/batch.py 시험: 배치 목록 파일 읽기, solve마다 자식 나누기, 기준 L 스윕 예제(examples/shortchannel).

devsim 없이 돈다. 거부 사례는 위치(``children.<i>`` 등)와 문구의 핵심 낱말로 확인한다.
"""

from __future__ import annotations

import copy
import shutil
from functools import lru_cache
from pathlib import Path

import pytest
import yaml

from opentcad import cli
from opentcad.physics import models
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
    assert (spec.compare, spec.reference, spec.diagnostic) == ((), {}, ())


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


# --- (f) 모델 비교 목록 -----------------------------------------------------

MODEL_INPUTS = ROOT / "examples" / "models"
BGN = "bandgap_narrowing.slotboom"
FD = "statistics.fermi_dirac"
II = "impact_ionization.vanoverstraeten"
DG = "density_gradient.electron"
VS = "velocity_saturation.philips"
VSFJ = models.VS_FULLJAC
VS_MODELS = (VS, VSFJ)  # 같은 조건·같은 필수 쌍(B-19)


def _put_yaml(path, data):
    path.write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
    return path


@lru_cache
def _model_input(example):
    return yaml.safe_load((MODEL_INPUTS / f"{example}.yaml").read_text(encoding="utf-8"))


def _pair(batch, tmp_path, example, model, tag, *, invariant=False):
    off = copy.deepcopy(_model_input(example))
    on = copy.deepcopy(off)
    if model in VS_MODELS:
        on["physics"]["models"].append(models.ELEMENT_CURRENT)
    on["physics"]["models"].append(model)
    for key, raw in (("off", off), ("on", on)):
        raw["name"] = f"{tag}-{key}"
        batch["children"].append(_put_yaml(tmp_path / f"{tag}-{key}.yaml", raw).name)
    sweep = off["solve"][0]["name"]
    entry = {"model": model, "off": f"{tag}-off.{sweep}", "on": f"{tag}-on.{sweep}"}
    if invariant:
        entry["invariant"] = True
    batch["compare"].append(entry)
    return off, on


def _compare_batch():
    return {"batch_version": 1, "name": "model-compare", "children": [], "compare": []}


@pytest.fixture
def bgn_batch(tmp_path):
    batch = _compare_batch()
    off, on = _pair(batch, tmp_path, "diode-n20-off", BGN, "n20")
    return batch, off, on


def test_compare_loads_entries_reference_and_diagnostic(bgn_batch, tmp_path, monkeypatch):
    from opentcad.structure import CompareEntry, ReferenceDir

    batch, _, _ = bgn_batch
    extra = yaml.safe_load((MODEL_INPUTS / "diode-off.yaml").read_text(encoding="utf-8"))
    batch["children"].append(_put_yaml(tmp_path / "diode.yaml", extra).name)
    for label in ("forward", "primary"):
        (tmp_path / label).mkdir()
        (tmp_path / label / "forward.iv.csv").touch()
    batch["reference"] = {"diode-off.forward": "./forward", "n20-off.forward": "primary"}
    batch["diagnostic"] = ["diode-off.reverse"]
    extra["name"] = "ordinary"
    batch["children"].append(_put_yaml(tmp_path / "ordinary.yaml", extra).name)
    path = _put_yaml(tmp_path / "batch.yaml", batch)
    monkeypatch.chdir(tmp_path.parent)
    spec = load_batch(Path(tmp_path.name) / path.name)
    assert spec.compare == (CompareEntry(BGN, "n20-off.forward", "n20-on.forward", False),)
    assert list(spec.reference.items()) == [
        ("diode-off.forward", ReferenceDir("./forward", tmp_path / "forward")),
        ("n20-off.forward", ReferenceDir("primary", tmp_path / "primary")),
    ]
    assert spec.diagnostic == ("diode-off.reverse",)
    assert [child.label for child in spec.children[-2:]] == ["ordinary.forward", "ordinary.reverse"]
    assert spec.source_text == path.read_text(encoding="utf-8")


@pytest.mark.parametrize(("edit", "word"), [
    ({"typo": True}, "모르는 키"),
    ({"model": "srh"}, "확장 모델"),
    ({"off": "missing.forward"}, "없는 자식"),
    ({"on": "missing.forward"}, "없는 자식"),
    ({"on": "n20-off.forward"}, "같은 레이블"),
    ({"invariant": True}, "invariant"),
    ({"invariant": "true"}, "invariant"),
])
def test_compare_rejects_bad_entry(tmp_path, bgn_batch, edit, word):
    batch, _, _ = bgn_batch
    batch["compare"][0].update(edit)
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), "compare.0", word)


@pytest.mark.parametrize(("section", "value"), [("compare", []), ("compare", {}), ("reference", []), ("diagnostic", {})])
def test_compare_rejects_bad_section_shape(tmp_path, bgn_batch, section, value):
    batch, _, _ = bgn_batch
    batch[section] = value
    assert any(loc == section for loc, _ in _reject(_put_yaml(tmp_path / "batch.yaml", batch)))


def test_compare_rejects_different_structure(tmp_path, bgn_batch):
    batch, _, on = bgn_batch
    on["mesh"]["x"][0]["spacing"] = "20 nm"
    _put_yaml(tmp_path / "n20-on.yaml", on)
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), "compare.0", "구조가 다르다")


def test_compare_rejects_model_removed_from_on_in_check(tmp_path, bgn_batch, capsys):
    batch, _, on = bgn_batch
    on["physics"]["models"].remove("srh")
    _put_yaml(tmp_path / "n20-on.yaml", on)
    path = _put_yaml(tmp_path / "batch.yaml", batch)
    assert cli.main(["check", str(path)]) == 1
    stdout, stderr = capsys.readouterr()
    assert stdout == ""
    assert f"{path}: compare.0: " in stderr
    assert "off 모델 집합" in stderr


def test_compare_rejects_extended_off(tmp_path, bgn_batch):
    batch, off, _ = bgn_batch
    off["physics"]["models"].append(BGN)
    _put_yaml(tmp_path / "n20-off.yaml", off)
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), "compare.0", "off에 확장 모델")


@pytest.mark.parametrize(("label", "path", "word"), [
    ("missing.forward", "ref", "없는 자식"),
    ("n20-on.forward", "ref", "확장 모델"),
    ("n20-off.forward", "gone", "폴더"),
    ("n20-off.forward", "ref", "forward.iv.csv"),
    ("n20-off.forward", "absolute", "상대 경로"),
    ("n20-off.forward", "", "상대 경로"),
])
def test_compare_rejects_reference(tmp_path, bgn_batch, label, path, word):
    batch, _, _ = bgn_batch
    (tmp_path / "ref").mkdir()
    (tmp_path / "ref" / "reverse.iv.csv").touch()
    batch["reference"] = {label: str(tmp_path / "ref") if path == "absolute" else path}
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), f"reference.{label}", word)


@pytest.mark.parametrize(("label", "word"), [
    ("missing.forward", "없는 자식"),
    ("n20-off.forward", "compare"),
    ("n20-on.forward", "compare"),
    ("diode-off.reverse", "reference"),
])
def test_compare_rejects_diagnostic(tmp_path, bgn_batch, label, word):
    batch, _, _ = bgn_batch
    shutil.copy(MODEL_INPUTS / "diode-off.yaml", tmp_path)
    batch["children"].append("diode-off.yaml")
    (tmp_path / "ref").mkdir()
    (tmp_path / "ref" / "reverse.iv.csv").touch()
    batch["reference"] = {"diode-off.reverse": "ref"}
    batch["diagnostic"] = [label]
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), "diagnostic.0", word)


@pytest.mark.parametrize("model", [BGN, FD])
def test_compare_rejects_wrong_n20_doping(tmp_path, monkeypatch, model):
    if model == FD:
        monkeypatch.setitem(models.MODELS, FD, models.ModelSpec(FD, "", "", None, requires=("continuity",)))
        monkeypatch.setattr(models, "EXTENDED", (*models.EXTENDED, FD))
    batch = _compare_batch()
    _pair(batch, tmp_path, "diode-off", model, "d")
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), "compare.0", "도핑")


def test_compare_rejects_bgn_when_half_volt_is_between_requests(tmp_path, bgn_batch):
    batch, off, on = bgn_batch
    for key, raw in (("off", off), ("on", on)):
        raw["solve"][0]["sweep"]["step"] = "0.2 V"
        _put_yaml(tmp_path / f"n20-{key}.yaml", raw)
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), "compare.0", "격자에 0.5 V")


@pytest.fixture
def ii_dg_catalog(monkeypatch):
    for model in (II, DG):
        monkeypatch.setitem(models.MODELS, model, models.ModelSpec(model, "", "", None, requires=("continuity",)))
    monkeypatch.setattr(models, "EXTENDED", (*models.EXTENDED, II, DG))


def _mosfet_pairs(tmp_path, model, *, end=None, flags=(None, None), bias=None, contact=None, step=None, with_diode=False):
    batch = _compare_batch()
    example = {VS: "mos-L0p50-vsoff", VSFJ: "mos-L0p50-vsoff", II: "mos-L0p50-off", DG: "mos-L2p00-off"}[model]
    off, on = _pair(batch, tmp_path, example, model, "m")
    for side, data, flag in zip(("off", "on"), (off, on), flags):
        for solve in data["solve"]:
            if model in VS_MODELS:
                solve["extract_vth_ss"] = False
            if flag is not None and (model not in VS_MODELS or solve["name"] == "sat"):
                solve["extract_vth_ss"] = flag
            if end is not None:
                solve["sweep"]["segments"][-1]["to"] = end
            if step is not None:
                solve["sweep"]["segments"][-1]["step"] = step
            if bias is not None:
                solve["bias"]["drain"] = bias
            if contact is not None:
                solve["sweep"]["contact"] = contact
        _put_yaml(tmp_path / f"m-{side}.yaml", data)
    if model in VS_MODELS:
        batch["compare"][0] = {"model": model, "off": "m-off.sat", "on": "m-on.sat"}
        batch["compare"].append({"model": model, "off": "m-off.lin", "on": "m-on.lin", "invariant": True})
    elif with_diode:
        _pair(batch, tmp_path, "diode-off", model, "d", invariant=True)
    return batch


@pytest.mark.parametrize(("model", "end", "flags", "word"), [
    (DG, "1.5 V", (None, None), "마지막 요청 V_g = 2.5 V"),
    (II, "1.6 V", (False, False), "마지막 요청 V_g = 1.5 V"),
    (DG, None, (False, None), "extract_vth_ss: true"),
    (DG, None, (None, False), "extract_vth_ss: true"),
    (II, None, (True, False), "extract_vth_ss: false"),  # 예제 mos-L0p50-off는 이미 false라 기본값(true) 쪽은 True로 적는다
    (II, None, (False, True), "extract_vth_ss: false"),
    (VS, None, (True, False), "extract_vth_ss: false"),
    (VS, None, (False, True), "extract_vth_ss: false"),
    (VSFJ, None, (True, False), "extract_vth_ss: false"),
    (VSFJ, None, (False, True), "extract_vth_ss: false"),
])
def test_compare_rejects_bad_main_endpoint_or_extraction(tmp_path, ii_dg_catalog, model, end, flags, word):
    batch = _mosfet_pairs(tmp_path, model, end=end, flags=flags)
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), "compare.0", word)


@pytest.mark.parametrize("side", ["off", "on"])
def test_compare_rejects_vs_lin_with_default_extraction(tmp_path, side):
    batch = _mosfet_pairs(tmp_path, VS)
    path = tmp_path / f"m-{side}.yaml"
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    del raw["solve"][0]["extract_vth_ss"]
    _put_yaml(path, raw)
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), "compare.1", "extract_vth_ss: false")


@pytest.mark.parametrize(("model", "change", "word"), [
    (DG, {"bias": "0.1 V"}, "고정 V_d = 0.05 V"),
    (DG, {"step": "20 mV"}, "10 mV"),
    (II, {"bias": "0.05 V"}, "고정 V_d = 1.5 V"),
    (II, {"contact": "body"}, "gate 스윕"),
    (VS, {"end": "1.4 V"}, "격자에 1.5 V"),
    (VS, {"end": "1.6 V", "step": "0.2 V"}, "격자에 1.5 V"),
    (VSFJ, {"end": "1.4 V"}, "격자에 1.5 V"),
    (VSFJ, {"bias": "0.05 V"}, "고정 V_d = 1.5 V"),
])
def test_compare_rejects_wrong_mosfet_sweep(tmp_path, ii_dg_catalog, model, change, word):
    flags = (None, None) if model == DG else (False, False)
    batch = _mosfet_pairs(tmp_path, model, flags=flags, **change)
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), "compare.0", word)


def test_compare_rejects_wrong_mosfet_length(tmp_path, ii_dg_catalog):
    batch = _compare_batch()
    off, on = _pair(batch, tmp_path, "mos-L0p50-off", DG, "m")
    for side, data in (("off", off), ("on", on)):
        del data["solve"][0]["extract_vth_ss"]  # 예제 mos-L0p50-off는 false다. DG는 true(기본값)여야 L 검사까지 닿는다
        _put_yaml(tmp_path / f"m-{side}.yaml", data)
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), "compare.0", "L = 2")


@pytest.mark.parametrize(("edit", "word"), [
    ({"doping": True}, "도핑"),
    ({"length": True}, "1 µm"),
    ({"to": "0.5 V"}, "0.3–0.6 V"),
    ({"contact": "cathode", "to": "0.8 V"}, "anode"),
])
def test_compare_rejects_wrong_invariant_diode(tmp_path, ii_dg_catalog, edit, word):
    batch = _compare_batch()
    _pair(batch, tmp_path, "diode-off", DG, "d", invariant=True)
    for name in ("d-off.yaml", "d-on.yaml"):
        path = tmp_path / name
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
        if "doping" in edit:
            raw["doping"][1]["conc"] = 1e20
        if "length" in edit:
            for value in (raw["mesh"]["x"][-1], raw["contacts"][-1]):
                value[next(k for k in ("at", "x") if k in value)] = "1.1 um"
            raw["doping"][1]["x"][-1] = raw["regions"][0]["x"][-1] = "1.1 um"
        raw["solve"][0]["sweep"].update({key: edit[key] for key in ("to", "contact") if key in edit})
        _put_yaml(path, raw)
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), "compare.0", word)


@pytest.mark.parametrize("model", [VS, VSFJ, II, DG])
def test_compare_accepts_both_rows(tmp_path, ii_dg_catalog, model):
    flags = (None, None) if model == DG else (False, False)
    batch = _mosfet_pairs(tmp_path, model, flags=flags, with_diode=True)
    path = _put_yaml(tmp_path / "batch.yaml", batch)
    assert [(e.model, e.invariant) for e in load_batch(path).compare] == [(model, False), (model, True)]


@pytest.mark.parametrize("model", [VS, VSFJ, II, DG])
@pytest.mark.parametrize("missing", [False, True])
def test_compare_requires_both_rows(tmp_path, ii_dg_catalog, model, missing):
    flags = (None, None) if model == DG else (False, False)
    batch = _mosfet_pairs(tmp_path, model, flags=flags, with_diode=True)
    del batch["compare"][int(missing)]
    word = f"{model}의 필수 비교 쌍이 빠졌다: {str(missing).lower()}"
    _assert_issue(_reject(_put_yaml(tmp_path / "batch.yaml", batch)), "compare", word)


def _fulljac_list(tmp_path, on_text=None):
    """실제 예제 vsoff ↔ vs(fulljac)의 sat·lin 비교 목록. `on_text`가 있으면 켬 쪽 파일 내용으로 쓴다."""
    for example in ("mos-L0p50-vsoff", "mos-L0p50-vs"):
        shutil.copy(MODEL_INPUTS / f"{example}.yaml", tmp_path / f"{example}.yaml")
    if on_text is not None:
        (tmp_path / "mos-L0p50-vs.yaml").write_text(on_text, encoding="utf-8")
    return {
        "batch_version": 1,
        "name": "vs-fulljac",
        "children": ["mos-L0p50-vsoff.yaml", "mos-L0p50-vs.yaml"],
        "compare": [
            {"model": VSFJ, "off": "mos-L0p50-vsoff.sat", "on": "mos-L0p50-vs.sat"},
            {"model": VSFJ, "off": "mos-L0p50-vsoff.lin", "on": "mos-L0p50-vs.lin", "invariant": True},
        ],
    }


def test_compare_fulljac_예제_쌍을_받아들인다(tmp_path):
    path = _put_yaml(tmp_path / "batch.yaml", _fulljac_list(tmp_path))
    assert [(e.model, e.invariant) for e in load_batch(path).compare] == [(VSFJ, False), (VSFJ, True)]


@pytest.mark.parametrize(("old", "new"), [
    (VSFJ, VS),  # 켬 쪽이 philips이면 모델 집합이 항목의 모델과 다르다
    (f"{VSFJ}]", f"{VS}, {VSFJ}]"),  # 둘을 함께 켜면 켜기 규칙(R) 거부가 먼저 온다
])
def test_compare_fulljac_켬_쪽이_다른_모델이면_거부된다(tmp_path, old, new):
    text = (MODEL_INPUTS / "mos-L0p50-vs.yaml").read_text(encoding="utf-8")
    assert old in text
    issues = _reject(_put_yaml(tmp_path / "batch.yaml", _fulljac_list(tmp_path, text.replace(old, new))))
    assert issues, "거부해야 한다"
    assert any(loc.startswith(("compare.", "children.", "physics.models")) for loc, _ in issues), issues


# --- (g) 폭 비교 목록(width_compare) ----------------------------------------

STAGE5 = ROOT / "tests" / "data" / "stage5"
W3D, W2D = "mosfet-3d-tiny", "mosfet-2d-gmsh-tiny"
WIDTH_CONFLICT = "width_compare는 compare·reference·diagnostic과 함께 쓸 수 없다"


def _width_list(tmp_path, pairs, *, two_d_text=None, extra=None) -> Path:
    """tmp_path에 stage5 tiny3d·tiny2d-gmsh 복사본(2D는 two_d_text로 바꿀 수 있다)과 width_compare 목록을 둔다."""
    shutil.copy(STAGE5 / "tiny3d.yaml", tmp_path / "tiny3d.yaml")
    text = (STAGE5 / "tiny2d-gmsh.yaml").read_text(encoding="utf-8") if two_d_text is None else two_d_text
    (tmp_path / "tiny2d-gmsh.yaml").write_text(text, encoding="utf-8")
    batch = {"batch_version": 1, "name": "width", "children": ["tiny3d.yaml", "tiny2d-gmsh.yaml"],
             "width_compare": pairs, **(extra or {})}
    return _put_yaml(tmp_path / "batch.yaml", batch)


def _two_d_with(old: str, new: str) -> str:
    text = (STAGE5 / "tiny2d-gmsh.yaml").read_text(encoding="utf-8")
    assert old in text
    return text.replace(old, new)


def _wpair(three: str, two: str) -> dict:
    return {"3d": three, "2d": two}


def test_width_compare_loads_pairs(tmp_path):
    from opentcad.structure.batch import WidthEntry

    pairs = [_wpair(f"{W3D}.lin", f"{W2D}.lin"), _wpair(f"{W3D}.sat", f"{W2D}.sat")]
    spec = load_batch(_width_list(tmp_path, pairs))
    assert spec.width_compare == (WidthEntry(f"{W3D}.lin", f"{W2D}.lin"), WidthEntry(f"{W3D}.sat", f"{W2D}.sat"))
    assert (spec.compare, spec.reference, spec.diagnostic) == ((), {}, ())


def test_width_compare_absent_is_empty(spec):
    assert spec.width_compare == ()


@pytest.mark.parametrize(("pairs", "two_d", "extra", "issues"), [
    ([_wpair(f"{W3D}.lin", f"{W2D}.lin")], None, {"diagnostic": [f"{W3D}.sat"]}, [("width_compare", WIDTH_CONFLICT)]),
    ([_wpair(f"{W3D}.lin", "nothere.lin")], None, None, [("width_compare.0", "모르는 자식 레이블: nothere.lin")]),
    ([_wpair(f"{W2D}.lin", f"{W2D}.sat")], None, None, [("width_compare.0", "3d 자식은 dimension 3이어야 한다")]),
    ([_wpair(f"{W3D}.lin", f"{W3D}.sat")], None, None,
     [("width_compare.0", "2d 자식은 dimension 2이고 mesh.mesher가 gmsh여야 한다")]),
    ([_wpair(f"{W3D}.lin", f"{W2D}.lin")], ("mesher: gmsh", "mesher: devsim"), None,
     [("width_compare.0", "2d 자식은 dimension 2이고 mesh.mesher가 gmsh여야 한다")]),
    ([_wpair(f"{W3D}.lin", f"{W2D}.lin")], ("  mesher: gmsh\n", ""), None,  # 생략한 2D mesher는 devsim이다
     [("width_compare.0", "2d 자식은 dimension 2이고 mesh.mesher가 gmsh여야 한다")]),
    ([_wpair(f"{W3D}.lin", f"{W2D}.lin")], ("temperature: 300 K", "temperature: 310 K"), None,
     [("width_compare.0", "3d와 2d 자식의 단면·물리·스윙이 다르다: temperature")]),
    ([_wpair(f"{W3D}.lin", f"{W2D}.lin")], ("conc: 1e17", "conc: 2e17"), None,
     [("width_compare.0", "3d와 2d 자식의 단면·물리·스윙이 다르다: doping.0.conc")]),
    ([_wpair(f"{W3D}.lin", f"{W2D}.lin"), _wpair(f"{W3D}.lin", f"{W2D}.sat")], None, None,
     [("width_compare.1", "레이블은 width_compare에 한 번만 쓴다"),
      ("width_compare.1", "3d와 2d 자식의 단면·물리·스윙이 다르다: solve.0.name")]),
])
def test_width_compare_rejects(tmp_path, pairs, two_d, extra, issues):
    text = None if two_d is None else _two_d_with(*two_d)
    assert _reject(_width_list(tmp_path, pairs, two_d_text=text, extra=extra)) == issues


@pytest.mark.parametrize(("pairs", "loc", "word"), [
    ([{"3d": f"{W3D}.lin"}], "width_compare.0", "2d"),
    ([{**_wpair(f"{W3D}.lin", f"{W2D}.lin"), "w": 1}], "width_compare.0", "w"),
    ([{"3d": 3, "2d": f"{W2D}.lin"}], "width_compare.0", "3d"),
    (f"{W3D}.lin", "width_compare", "목록"),
])
def test_width_compare_rejects_malformed_entries(tmp_path, pairs, loc, word):
    _assert_issue(_reject(_width_list(tmp_path, pairs)), loc, word)


def test_width_compare_sweep_difference_names_the_first_key(tmp_path):
    # V_d만 바꾸면 처음 다른 키는 solve.0.bias.drain이다.
    text = _two_d_with("bias: {drain: 0.05 V}", "bias: {drain: 0.1 V}")
    issues = _reject(_width_list(tmp_path, [_wpair(f"{W3D}.lin", f"{W2D}.lin")], two_d_text=text))
    assert issues == [("width_compare.0", "3d와 2d 자식의 단면·물리·스윙이 다르다: solve.0.bias.drain")]


def test_width_compare_rejected_by_sim_batch(tmp_path, capsys):
    text = _two_d_with("mesher: gmsh", "mesher: devsim")
    path = _width_list(tmp_path, [_wpair(f"{W3D}.lin", f"{W2D}.lin")], two_d_text=text)
    assert cli.main(["batch", str(path), "--out", str(tmp_path / "out")]) == 1
    assert "mesh.mesher가 gmsh여야 한다" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


# 3D 상자 구조 자식 거부(계획 m6-nano 할 일 8) ------------------------------------------------

STAGE6 = ROOT / "tests" / "data" / "stage6"
BOX_REJECT = "3D 상자 구조는 폭 비교·L 스윕에 쓰지 않는다"


def test_width_compare_rejects_box_child_in_sim_batch(tmp_path, capsys):
    path = STAGE6 / "box-width-compare.yaml"
    assert _reject(path) == [("width_compare.0", BOX_REJECT)]
    assert cli.main(["batch", str(path), "--out", str(tmp_path / "out")]) == 1
    assert BOX_REJECT in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("model", [models.DENSITY_GRADIENT, "impact_ionization.vanoverstraeten"])
def test_compare_mosfet_conditions_reject_box_child(model):
    from opentcad.structure.batch import CompareEntry, _mosfet_conditions

    box = load_structure(STAGE6 / "tiny-box-gaa.yaml")
    assert box.box3d
    assert _mosfet_conditions(box, CompareEntry(model, "off", "on")) == BOX_REJECT


# nano 블록(계획 m6-nano 할 일 11) ------------------------------------------------------------

NANO_CONFLICT = "nano는 compare·reference·diagnostic·width_compare와 함께 쓸 수 없다"
NANO_LONG, NANO_LONG_DG, NANO_SHORT = "gaa-long.idvg", "gaa-long-dg.idvg", "gaa-short"


def _box_raw(name: str, *, dg: bool = False, solve: list | None = None, temperature: str | None = None) -> dict:
    """tiny-box-gaa를 이름·모델(dg면 density_gradient.electron을 더한다)·solve·온도만 바꾼 표."""
    raw = yaml.safe_load((STAGE6 / "tiny-box-gaa.yaml").read_text(encoding="utf-8"))
    raw["name"] = name
    if dg:
        raw["physics"]["models"] = [*raw["physics"]["models"], models.DENSITY_GRADIENT]
    if solve is not None:
        raw["solve"] = solve
    if temperature is not None:
        raw["temperature"] = temperature
    return raw


def _solve(name: str, drain: str, start: str = "0 V", stop: str = "0.4 V") -> dict:
    return {"name": name, "bias": {"drain": drain}, "sweep": {"contact": "gate", "from": start, "to": stop, "step": "0.2 V"}}


def _nano_list(tmp_path: Path, nano: dict, *, files: dict | None = None, extra: dict | None = None) -> Path:
    """tmp_path에 장채널 끔·켬(gaa-long, gaa-long-dg)과 단채널 lin·sat(gaa-short) 상자 구조와 nano 목록을 둔다."""
    files = {
        "long.yaml": _box_raw("gaa-long"),
        "long-dg.yaml": _box_raw("gaa-long-dg", dg=True),
        "short.yaml": _box_raw(NANO_SHORT, solve=[_solve("lin", "0.05 V"), _solve("sat", "0.4 V")]),
        **(files or {}),
    }
    for name, raw in files.items():
        _put_yaml(tmp_path / name, raw)
    batch = {"batch_version": 1, "name": "nano", "children": list(files), "nano": nano, **(extra or {})}
    return _put_yaml(tmp_path / "batch.yaml", batch)


GOOD_NANO = {"long": {"off": NANO_LONG, "dg": NANO_LONG_DG}, "short": [{"lin": f"{NANO_SHORT}.lin", "sat": f"{NANO_SHORT}.sat"}]}


def test_nano_loads_long_and_short(tmp_path):
    from opentcad.structure.batch import NanoEntry

    spec = load_batch(_nano_list(tmp_path, GOOD_NANO))
    assert spec.nano == NanoEntry((NANO_LONG, NANO_LONG_DG), ((f"{NANO_SHORT}.lin", f"{NANO_SHORT}.sat"),))
    assert (spec.compare, spec.width_compare) == ((), ())


def test_nano_absent_is_none(spec):
    assert spec.nano is None


@pytest.mark.parametrize(("nano", "files", "extra", "issues"), [
    ({"long": {"off": NANO_LONG, "dg": "nothere.idvg"}}, None, None, [("nano.long.dg", "없는 자식 레이블이다: 'nothere.idvg'")]),
    ({"short": [{"lin": f"{NANO_SHORT}.lin", "sat": "nothere.sat"}]}, None, None,
     [("nano.short.0.sat", "없는 자식 레이블이다: 'nothere.sat'")]),
    ({"long": {"off": NANO_LONG_DG, "dg": NANO_LONG}}, None, None,
     [("nano.long.off", f"long.off에 {models.DENSITY_GRADIENT}가 켜져 있다"),
      ("nano.long.dg", f"long.dg에 {models.DENSITY_GRADIENT}가 없다")]),
    ({"long": {"off": NANO_LONG, "dg": NANO_LONG}}, None, None, [("nano.long.dg", f"long.dg에 {models.DENSITY_GRADIENT}가 없다")]),
    ({"long": {"off": NANO_LONG, "dg": NANO_LONG_DG}}, {"long-dg.yaml": _box_raw("gaa-long-dg", dg=True, temperature="310 K")}, None,
     [("nano.long", "density gradient 모델과 name 외에 두 자식 구조가 다르다: temperature")]),
    ({"short": [{"lin": f"{NANO_SHORT}.lin", "sat": f"{NANO_SHORT}.sat"}]},
     {"short.yaml": _box_raw(NANO_SHORT, solve=[_solve("lin", "0.1 V"), _solve("sat", "0.4 V")])}, None,
     [("nano.short.0.lin", "lin의 고정 drain 바이어스가 0.05 V가 아니다: 0.1 V")]),
    ({"short": [{"lin": f"{NANO_SHORT}.lin", "sat": f"{NANO_SHORT}.sat"}]},
     {"short.yaml": _box_raw(NANO_SHORT, solve=[_solve("lin", "0.05 V"), _solve("sat", "0.5 V")])}, None,
     [("nano.short.0.sat", "sat의 V_g 스윕 격자에 0 V와 V_DD(= 고정 drain 0.5 V)가 있어야 한다: 없는 점 0.5 V")]),
    (GOOD_NANO, None, {"diagnostic": [NANO_LONG]}, [("nano", NANO_CONFLICT)]),
    ({}, None, None, [("nano", "long과 short 중 하나 이상이 있어야 한다")]),
])
def test_nano_rejects(tmp_path, nano, files, extra, issues):
    assert _reject(_nano_list(tmp_path, nano, files=files, extra=extra)) == issues


def test_nano_rejects_child_that_is_not_box_mode(tmp_path):
    tiny3d = yaml.safe_load((STAGE5 / "tiny3d.yaml").read_text(encoding="utf-8"))
    path = _nano_list(tmp_path, {"short": [{"lin": f"{W3D}.lin", "sat": f"{W3D}.sat"}]}, files={"tiny3d.yaml": tiny3d})
    assert _reject(path) == [("nano.short.0.lin", "lin 자식은 3D 상자 구조여야 한다"),
                             ("nano.short.0.sat", "sat 자식은 3D 상자 구조여야 한다")]


@pytest.mark.parametrize(("nano", "loc", "word"), [
    ({"long": {"off": NANO_LONG, "dg": NANO_LONG_DG, "x": 1}}, "nano.long", "x"),
    ({"short": [{"lin": f"{NANO_SHORT}.lin"}]}, "nano.short.0.sat", "필수"),
    ({"long": {"off": NANO_LONG, "dg": NANO_LONG_DG}, "mid": []}, "nano", "mid"),
])
def test_nano_rejects_malformed_block(tmp_path, nano, loc, word):
    _assert_issue(_reject(_nano_list(tmp_path, nano)), loc, word)


def test_nano_bad_label_rejected_by_sim_batch(tmp_path, capsys):
    path = STAGE6 / "nano-bad-label.yaml"
    assert _reject(path) == [("nano.long.dg", "없는 자식 레이블이다: 'tiny-box-gaa-dg.idvg'")]
    assert cli.main(["batch", str(path), "--out", str(tmp_path / "out")]) == 1
    assert "nano.long.dg: 없는 자식 레이블이다" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()
