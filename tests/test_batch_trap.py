"""갇힌 전하 배치(trap): 목록 검사, batch-extract 값, 절연체 스택 셀 메모리 어림(계획 mc-m1 할 일 8). devsim을 부르지 않는다.

기대값은 합성 입력(`_trap_synth`의 셀 스택·V_th)과 fixed_charge.md 식 4–6(`verify.analytic`)에서 다시 계산한다.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import yaml
from _trap_synth import CELL_LONG, CELL_LONG_PEAK_GIB, LENGTH, NM, analytic_layers, cell, make_trap_batch, write_cell

from opentcad import batch, cli
from opentcad.physics.params import MATERIAL_CLASS
from opentcad.results import ResultsError
from opentcad.results.batch import TRAP_KIND, extract_trap, write_trap_extraction
from opentcad.structure import Structure, StructureError, load_batch, validate_structure
from opentcad.structure.batch import TRAP_CONFLICT, NanoEntry, TrapEntry
from opentcad.structure.mesh import axis_nodes, snap
from opentcad.verify import analytic

MULTICELL = Path(__file__).resolve().parent / "data" / "multicell"
Q0, QM = "tiny-cyl-q0.idvg", "tiny-cyl-qm1e19.idvg"
PAIR = f"trap:\n  pairs:\n    - {{reference: {Q0}, charged: {QM}}}\n"
GIB = 2**30


def _tiny_list(tmp_path: Path, tail: str = PAIR, edit=None) -> Path:
    """tiny-cyl-q0·qm1e19 자식 둘의 목록. edit(name, dict)는 자식 구조 표를 고친다."""
    for name in ("tiny-cyl-q0.yaml", "tiny-cyl-qm1e19.yaml"):
        data = yaml.safe_load((MULTICELL / name).read_text(encoding="utf-8"))
        if edit is not None:
            edit(name, data)
        write_cell(tmp_path / name, data)
    path = tmp_path / "trap.yaml"
    path.write_text("batch_version: 1\nname: trap\nchildren:\n  - tiny-cyl-q0.yaml\n  - tiny-cyl-qm1e19.yaml\n" + tail,
                    encoding="utf-8")
    return path


# 평면 극한 셀: 직교 하나와 원통 R0 0.1 µm·1 µm(nm 단위).
PLANAR = ((None, "cart"), (100.0, "r0p1"), (1000.0, "r1"))


def _planar_list(tmp_path: Path, charged_conc=lambda r0: -1e19, cells=PLANAR) -> Path:
    names, pairs = [], []
    for r0, tag in cells:
        for suffix, conc in (("q0", 0.0), ("qm", charged_conc(r0))):
            name = f"planar-{tag}-{suffix}"
            write_cell(tmp_path / f"{name}.yaml", cell(name, r0=r0, conc=conc))
            names.append(name)
        pairs.append(f"    - {{reference: planar-{tag}-q0.idvg, charged: planar-{tag}-qm.idvg}}\n")
    path = tmp_path / "planar.yaml"
    path.write_text("batch_version: 1\nname: planar\nchildren:\n" + "".join(f"  - {n}.yaml\n" for n in names)
                    + "trap:\n  planar_limit: true\n  pairs:\n" + "".join(pairs), encoding="utf-8")
    return path


def _issues(path: Path) -> list[tuple[str, str]]:
    with pytest.raises(StructureError) as e:
        load_batch(path)
    return [(i.loc, i.message) for i in e.value.issues]


def _has(issues, loc: str, word: str) -> None:
    assert any(l == loc and word in m for l, m in issues), f"{loc!r}에 {word!r}가 든 문구가 없다: {issues}"


# --- 목록 검사 -------------------------------------------------------------------------------


def test_trap_list_accepted_and_summarized(tmp_path, capsys):
    path = _tiny_list(tmp_path)
    assert load_batch(path).trap == TrapEntry(((Q0, QM),), False)
    assert cli.main(["check", str(path)]) == 0
    assert f"  trap: reference {Q0} charged {QM}" in capsys.readouterr().out.splitlines()


def test_planar_limit_list_accepted(tmp_path, capsys):
    path = _planar_list(tmp_path)
    spec = load_batch(path)
    assert spec.trap.planar_limit is True
    assert [charged for _, charged in spec.trap.pairs] == [f"planar-{tag}-qm.idvg" for _, tag in PLANAR]
    assert cli.main(["check", str(path)]) == 0
    assert "  trap.planar_limit: true" in capsys.readouterr().out.splitlines()


def _source_sweep(name, data):
    if name == "tiny-cyl-q0.yaml":
        data["solve"][0]["sweep"]["contact"] = "source"


def _other_doping(name, data):
    if name == "tiny-cyl-qm1e19.yaml":
        data["doping"][0]["conc"] = 2e17


@pytest.mark.parametrize(
    ("tail", "edit", "loc", "word"),
    [
        (f"trap:\n  pairs:\n    - {{reference: {Q0}, charged: nothere.idvg}}\n", None, "trap.pairs.0.charged", "없는 자식 레이블"),
        (f"trap:\n  pairs:\n    - {{reference: {Q0}, charged: {Q0}}}\n", None, "trap.pairs.0", "같은 레이블"),
        (PAIR, _source_sweep, "trap.pairs.0.reference", "gate 스윕"),
        (PAIR, _other_doping, "trap.pairs.0", "doping"),
        (PAIR + f"nano:\n  short:\n    - {{lin: {Q0}, sat: {QM}}}\n", None, "trap", TRAP_CONFLICT),
        (PAIR + "compare:\n  - {model: x, 'off': a, 'on': b}\n", None, "trap", TRAP_CONFLICT),
        (PAIR + "  extra: 1\n", None, "trap", "모르는 키"),
        ("trap:\n  pairs: []\n", None, "trap.pairs", "1"),
        (PAIR + "  planar_limit: true\n", None, "trap.planar_limit", "직교 0, 원통 1"),
    ],
)
def test_trap_list_rejected(tmp_path, tail, edit, loc, word):
    _has(_issues(_tiny_list(tmp_path, tail, edit)), loc, word)


def test_trap_with_nano_rejected_by_sim_check(tmp_path, capsys):
    path = _tiny_list(tmp_path, PAIR + f"nano:\n  short:\n    - {{lin: {Q0}, sat: {QM}}}\n")
    assert cli.main(["check", str(path)]) == 1
    assert f"{path}: trap: {TRAP_CONFLICT}" in capsys.readouterr().err


def test_planar_limit_rejects_two_cartesian(tmp_path):
    issues = _issues(_planar_list(tmp_path, cells=((None, "cart"), (None, "cart2"), (100.0, "r0p1"))))
    _has(issues, "trap.planar_limit", "직교 2, 원통 1")


def test_planar_limit_rejects_different_charge_stack(tmp_path):
    issues = _issues(_planar_list(tmp_path, charged_conc=lambda r0: -2e19 if r0 == 1000.0 else -1e19))
    _has(issues, "trap.pairs.2", "스택이 직교 쌍과 다르다")
    assert not any(loc == "trap.pairs.1" for loc, _ in issues)


def test_run_batch_rejects_trap_with_nano(tmp_path):
    spec = load_batch(_tiny_list(tmp_path))
    with pytest.raises(ValueError, match=TRAP_CONFLICT):
        batch.run_batch(spec.children, tmp_path / "out", name="trap", trap=spec.trap, nano=NanoEntry(short=((Q0, QM),)))
    assert not (tmp_path / "out").exists()


# --- batch-extract ---------------------------------------------------------------------------

CONC = -1e19
# (R0 nm 또는 직교 None, 기준 V_th, 전하 V_th): 합성 곡선의 정전류법 V_th. V_g = 0 전류가 I_crit보다 6자리 이상 작아
# (V_th ≥ 6 × SS 80 mV) SS 구간도 구해진다.
VTH = ((None, 0.60, 1.10), (100.0, 0.61, 1.16), (1000.0, 0.62, 1.13))


def _planar_batch(tmp_path: Path, failed: tuple[str, ...] = ()) -> Path:
    pairs = [(cell(f"p{k}-q0", r0=r0, conc=0.0), ref, cell(f"p{k}-qm", r0=r0, conc=CONC), vth)
             for k, (r0, ref, vth) in enumerate(VTH)]
    return make_trap_batch(tmp_path, pairs, planar_limit=True, failed=failed)


def _expected_analytic(r0: float | None) -> float:
    formula = analytic.dvth_planar if r0 is None else analytic.dvth_cylindrical
    return formula(CONC, *analytic_layers(r0))


def test_extract_trap_pair_values(tmp_path):
    doc = extract_trap(_planar_batch(tmp_path))
    assert doc["kind"] == TRAP_KIND
    for k, (row, (r0, vth_ref, vth)) in enumerate(zip(doc["pairs"], VTH, strict=True)):
        expected = _expected_analytic(r0)
        assert (row["reference"], row["charged"]) == (f"p{k}-q0.idvg", f"p{k}-qm.idvg")
        assert row["coordinates"] == ("cartesian" if r0 is None else "cylindrical")
        assert row["vth_ref"] == pytest.approx(vth_ref, abs=1e-9)
        assert row["vth"] == pytest.approx(vth, abs=1e-9)
        assert row["dvth"] == pytest.approx(vth - vth_ref, abs=1e-9)
        assert row["dvth_analytic"] == pytest.approx(expected, rel=1e-12)
        assert row["ratio"] == pytest.approx((vth - vth_ref) / expected, rel=1e-8)
        assert row["i_crit"]["reference"] == row["i_crit"]["charged"]
        # Q1 긴 게이트: 게이트 길이 L < 10 × (gate x − 반도체 위끝 = 19 nm)이면 위반이다.
        assert any(p.startswith("Q1") for p in row["premises"]) == (LENGTH < 10 * 19 * NM)
        assert row["errors"] == []


def test_extract_trap_planar_limit(tmp_path):
    doc = extract_trap(_planar_batch(tmp_path))
    block = doc["planar_limit"]
    assert block["cartesian"] == 0 and block["errors"] == []
    cart_sim, cart_analytic = VTH[0][2] - VTH[0][1], _expected_analytic(None)
    assert [entry["pair"] for entry in block["cylindrical"]] == [1, 2]
    for entry, (r0, vth_ref, vth) in zip(block["cylindrical"], VTH[1:], strict=True):
        assert entry["r0"] == pytest.approx(r0 * NM, rel=1e-12)
        assert entry["ratio_sim"] == pytest.approx((vth - vth_ref) / cart_sim, rel=1e-8)
        assert entry["ratio_analytic"] == pytest.approx(_expected_analytic(r0) / cart_analytic, rel=1e-12)


def test_extract_trap_failed_child_gives_nulls_and_errors(tmp_path):
    doc = extract_trap(_planar_batch(tmp_path, failed=("p1-qm.idvg",)))
    row = doc["pairs"][1]
    assert (row["vth"], row["dvth"], row["dvth_analytic"], row["ratio"]) == (None,) * 4
    assert row["vth_ref"] == pytest.approx(VTH[1][1], abs=1e-9)
    assert row["coordinates"] == "cylindrical"  # 기하는 reference run.json에서 읽는다
    assert any("charged p1-qm.idvg: 자식 실행 실패" in e for e in row["errors"])
    entry = doc["planar_limit"]["cylindrical"][0]
    assert entry["pair"] == 1 and entry["ratio_sim"] is None
    assert entry["r0"] == pytest.approx(VTH[1][0] * NM, rel=1e-12)
    assert doc["pairs"][0]["errors"] == []


def test_write_trap_extraction(tmp_path):
    batch_dir = _planar_batch(tmp_path)
    path = write_trap_extraction(batch_dir)
    assert path == batch_dir / "batch-extract.json"
    assert json.loads(path.read_text(encoding="utf-8")) == extract_trap(batch_dir)


@pytest.mark.parametrize("trap", [None, {"pairs": [], "planar_limit": False}, {"pairs": [{"reference": "a"}], "planar_limit": False},
                                  {"pairs": [{"reference": "a", "charged": "b"}]}])
def test_extract_trap_rejects_bad_block(tmp_path, trap):
    batch_dir = _planar_batch(tmp_path)
    meta = json.loads((batch_dir / "batch.json").read_text(encoding="utf-8"))
    meta.pop("trap") if trap is None else meta.update(trap=trap)
    (batch_dir / "batch.json").write_text(json.dumps(meta), encoding="utf-8")
    with pytest.raises(ResultsError, match="trap"):
        extract_trap(batch_dir)


# --- 메모리 어림 -----------------------------------------------------------------------------


def _region_nodes(structure, region) -> int:
    count = 1
    for axis in ("x", "y"):
        nodes = axis_nodes([(line.at, line.spacing) for line in getattr(structure.mesh, axis)])
        lo, hi = (snap(value, nodes, 1e-12) for value in getattr(region, axis))
        count *= sum(lo <= node <= hi for node in nodes)
    return count


def test_cell_long_memory_estimate_covers_measured_peak():
    structure = Structure.model_validate(yaml.safe_load(CELL_LONG))
    nodes = batch._semiconductor_nodes(structure, "base")
    assert nodes == sum(_region_nodes(structure, r) for r in structure.regions)
    semiconductor = next(r for r in structure.regions if MATERIAL_CLASS[r.material] == "semiconductor")
    assert nodes > _region_nodes(structure, semiconductor)
    assert batch.task_memory_gib(nodes, 2, structure.physics.models) * GIB >= CELL_LONG_PEAK_GIB * GIB


def test_cartesian_without_charges_keeps_semiconductor_count():
    path = Path(__file__).resolve().parent.parent / "examples" / "shortchannel" / "mosfet2d-L2p00.yaml"
    structure = validate_structure(yaml.safe_load(path.read_text(encoding="utf-8")), str(path))
    semiconductor = next(r for r in structure.regions if MATERIAL_CLASS[r.material] == "semiconductor")
    assert batch._semiconductor_nodes(structure, "base") == _region_nodes(structure, semiconductor)

