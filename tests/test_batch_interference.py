"""스트링 간섭 배치(interference): 목록 검사와 batch-extract 값(계획 mc-m2 할 일 7). devsim을 부르지 않는다.

목록 시험은 `examples/multicell`의 생성 스트링 구조를 쓴다. 추출 기대값은 합성 입력(`_interference_synth`의 V_th·SS·C_ox·μ_n·
점 0 전위)과 multicell/string.md 식 S5·S8에서 다시 계산한다.
"""

from __future__ import annotations

import json
import math
import shutil
from pathlib import Path

import pytest
import yaml
from _interference_synth import C_OX, EXAMPLES, MU_N, SS, Z_FRACTIONS, make_interference_batch, structure

from opentcad import batch, cli
from opentcad.multicell.string import MACARONI, dvth_self
from opentcad.physics.params import CONSTANTS
from opentcad.results import ResultsError
from opentcad.results.batch import INTERFERENCE_KIND, extract_interference, write_interference_extraction
from opentcad.results.extraction import critical_current
from opentcad.structure import InterferenceEntry, StructureError, load_batch, mosfet_geometry
from opentcad.structure.batch import INTERFERENCE_CONFLICT

EPE, PPE, EPP, PPP = (f"string3-s30-{p}.idvg" for p in ("epe", "ppe", "epp", "ppp"))
SINGLE = "string1-p.idvg"


def _label(name: str) -> str:
    return f"{name}.idvg"


# --- 목록 검사 -------------------------------------------------------------------------------


def _list(tmp_path: Path, names: list[str], tail: str, edit=None) -> Path:
    """예제 구조 names를 tmp에 옮긴 목록. edit(data)가 있으면 그 결과를 `mod.yaml`(name mod)로 더한다."""
    children = []
    for name in names:
        shutil.copy(EXAMPLES / f"{name}.yaml", tmp_path / f"{name}.yaml")
        children.append(f"{name}.yaml")
    if edit is not None:
        data = yaml.safe_load((EXAMPLES / "string3-s30-epe.yaml").read_text(encoding="utf-8"))
        edit(data)
        data["name"] = "mod"
        (tmp_path / "mod.yaml").write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
        children.append("mod.yaml")
    path = tmp_path / "interference.yaml"
    path.write_text("batch_version: 1\nname: interference\nchildren:\n" + "".join(f"  - {c}\n" for c in children) + tail,
                    encoding="utf-8")
    return path


def _pair(reference: str, charged: str) -> str:
    return f"interference:\n  pairs:\n    - {{reference: {reference}, charged: {charged}}}\n"


def test_interference_list_accepted_and_summarized(tmp_path, capsys):
    tail = (f"interference:\n  pairs:\n    - {{reference: {EPE}, charged: {PPE}}}\n    - {{reference: {EPE}, charged: {EPP}}}\n"
            f"  single: {SINGLE}\n  mirror: [[{PPE}, {EPP}]]\n  symmetric: [{EPE}]\n")
    path = _list(tmp_path, ["string3-s30-epe", "string3-s30-ppe", "string3-s30-epp", "string1-p"], tail)
    assert load_batch(path).interference == InterferenceEntry(((EPE, PPE), (EPE, EPP)), SINGLE, ((PPE, EPP),), (EPE,))
    assert cli.main(["check", str(path)]) == 0
    lines = capsys.readouterr().out.splitlines()
    for line in (f"  interference: reference {EPE} charged {PPE}", f"  interference: reference {EPE} charged {EPP}",
                 f"  interference.single: {SINGLE}", f"  interference.mirror: {PPE} {EPP}", f"  interference.symmetric: {EPE}"):
        assert line in lines


def _middle_erased(data: dict) -> None:
    data["charges"][1]["conc"] = 0.0


S30 = ["string3-s30-epe", "string3-s30-ppe"]


@pytest.mark.parametrize(
    ("names", "tail", "edit", "loc", "word"),
    [
        (S30, _pair(EPE, PPE) + f"trap:\n  pairs:\n    - {{reference: {EPE}, charged: {PPE}}}\n", None, "interference",
         INTERFERENCE_CONFLICT),
        (S30, _pair(EPE, "nothere.idvg"), None, "interference.pairs.0.charged", "없는 자식 레이블"),
        (S30, _pair(EPE, EPE), None, "interference.pairs.0", "같은 레이블"),
        (["string3-s30-epe", "cell-short-q0"], _pair(EPE, "cell-short-q0.idvg"), None, "interference.pairs.0.charged", "스트링"),
        (["string3-s30-epe", "string3-s60-ppe"], _pair(EPE, "string3-s60-ppe.idvg"), None, "interference.pairs.0", "다르다"),
        (["string3-s30-epe"], _pair(EPE, "mod.idvg"), _middle_erased, "interference.pairs.0", "선택 WL"),
        (S30, _pair(EPE, PPE) + f"  single: {EPE}\n", None, "interference.single", "WL 3개"),
        (S30, _pair(EPE, PPE) + f"  mirror: [[{EPE}, {PPE}]]\n", None, "interference.mirror.0", "charged"),
        (S30, _pair(EPE, PPE) + f"  symmetric: [{PPE}]\n", None, "interference.symmetric.0", "회문"),
        (S30, _pair(EPE, PPE) + "  extra: 1\n", None, "interference", "모르는 키"),
    ],
)
def test_interference_list_rejected(tmp_path, names, tail, edit, loc, word):
    with pytest.raises(StructureError) as e:
        load_batch(_list(tmp_path, names, tail, edit))
    issues = [(i.loc, i.message) for i in e.value.issues]
    assert any(l == loc and word in m for l, m in issues), issues


def test_interference_with_trap_rejected_by_sim_check(tmp_path, capsys):
    path = _list(tmp_path, S30, _pair(EPE, PPE) + f"trap:\n  pairs:\n    - {{reference: {EPE}, charged: {PPE}}}\n")
    assert cli.main(["check", str(path)]) == 1
    assert f"{path}: interference: {INTERFERENCE_CONFLICT}" in capsys.readouterr().err


def test_run_batch_rejects_interference_with_trap(tmp_path):
    spec = load_batch(_list(tmp_path, S30, _pair(EPE, PPE)))
    with pytest.raises(ValueError, match=INTERFERENCE_CONFLICT):
        batch.run_batch(spec.children, tmp_path / "out", name="interference", interference=spec.interference,
                        trap=batch.TrapEntry(((EPE, PPE),)))
    assert not (tmp_path / "out").exists()


# --- batch-extract ---------------------------------------------------------------------------

SPACINGS = (60, 20, 240, 30, 120)  # 목록 순서(묶음은 간격 오름차순으로 다시 놓는다)
NAMES = [f"string3-s{s}-{p}" for s in SPACINGS for p in ("epe", "ppe")] + ["string3-s30-epp", "string3-s30-ppp", "string1-p"]
ASYM = 0.004  # string3-s30-ppp 점 0 전위의 비대칭 크기(V)


def _vth() -> dict[str, float]:
    """자식마다 스윕 창 안의 V_th: from + 0.25 V + 1 mV × 순서."""
    return {name: structure(name).model_dump(by_alias=True)["solve"][0]["sweep"]["from"] + 0.25 + 1e-3 * i
            for i, name in enumerate(NAMES)}


VTH = _vth()
PAIRS = [(f"string3-s{s}-epe", f"string3-s{s}-ppe") for s in SPACINGS] + [
    ("string3-s30-epe", "string3-s30-epp"), ("string3-s30-epe", "string3-s30-ppp")]
BLOCK = {"pairs": [{"reference": _label(r), "charged": _label(c)} for r, c in PAIRS], "single": SINGLE,
         "mirror": [[PPE, EPP]], "symmetric": [EPE, PPP]}


@pytest.fixture(scope="module")
def doc(tmp_path_factory):
    batch_dir = make_interference_batch(tmp_path_factory.mktemp("interference"), VTH, BLOCK, asym={"string3-s30-ppp": ASYM})
    return extract_interference(batch_dir)


def _spacing(name: str) -> float:
    contacts = {c.name: c for c in structure(name).contacts}
    return contacts["wl1"].y[0] - contacts["wl0"].y[1]


def test_extract_interference_pairs(doc):
    assert doc["kind"] == INTERFERENCE_KIND
    programmed = [[-1]] * len(SPACINGS) + [[1], [-1, 1]]
    for row, (ref, charged), prog in zip(doc["pairs"], PAIRS, programmed, strict=True):
        assert (row["reference"], row["charged"]) == (_label(ref), _label(charged))
        assert (row["cell"], row["n_wl"], row["selected"], row["programmed"]) == ("wl1", 3, 1, prog)
        assert row["spacing"] == pytest.approx(_spacing(charged), rel=1e-12)
        assert row["vth_ref"] == pytest.approx(VTH[ref], abs=1e-9)
        assert row["dvth"] == pytest.approx(VTH[charged] - VTH[ref], abs=1e-9)
        assert row["errors"] == []


def test_extract_interference_groups(doc):
    first, *rest = doc["groups"]
    order = sorted(range(len(SPACINGS)), key=lambda i: SPACINGS[i])
    assert (first["n_wl"], first["selected"], first["programmed"]) == (3, 1, [-1])
    assert first["pairs"] == order
    assert first["spacing"] == pytest.approx([_spacing(f"string3-s{SPACINGS[i]}-ppe") for i in order], rel=1e-12)
    assert first["dvth"] == [doc["pairs"][i]["dvth"] for i in order]
    assert [(g["programmed"], g["pairs"]) for g in rest] == [([1], [5]), ([-1, 1], [6])]


def test_extract_interference_mirror_and_superposition(doc):
    da = VTH["string3-s30-ppe"] - VTH["string3-s30-epe"]
    db = VTH["string3-s30-epp"] - VTH["string3-s30-epe"]
    (mirror,) = doc["mirror"]
    assert (mirror["a"], mirror["b"]) == (PPE, EPP)
    assert mirror["diff"] == pytest.approx(abs(da - db), abs=1e-9)
    assert mirror["rel"] == pytest.approx(abs(da - db) / (0.5 * (abs(da) + abs(db))), rel=1e-6)
    (sup,) = doc["superposition"]
    both = VTH["string3-s30-ppp"] - VTH["string3-s30-epe"]
    assert (sup["reference"], sup["both"]) == (EPE, pytest.approx(both, abs=1e-9))
    assert sup["sum"] == pytest.approx(da + db, abs=1e-9)
    assert sup["diff"] == pytest.approx(both - da - db, abs=1e-9)


def test_extract_interference_symmetric(doc):
    sym, asym = doc["symmetric"]
    assert (sym["label"], sym["unmatched"], sym["errors"]) == (EPE, 0, [])
    assert sym["max_abs_dpsi"] == pytest.approx(0.0, abs=1e-12)
    # 비대칭 몫 a(2z/Z − 1)의 거울 차는 a·|4z/Z − 2|이고 격자 끝(z = 0, Z)에서 가장 크다.
    assert asym["label"] == PPP and asym["unmatched"] == 0
    assert asym["max_abs_dpsi"] == pytest.approx(ASYM * max(abs(4 * f - 2) for f in Z_FRACTIONS), rel=1e-9)


def test_extract_interference_single_and_series(doc):
    single = doc["single"]
    far = SPACINGS.index(240)
    assert (single["label"], single["far_pair"], single["errors"]) == (SINGLE, far, [])
    assert single["vth"] == pytest.approx(VTH["string1-p"], abs=1e-9)
    assert single["vth_far"] == pytest.approx(VTH["string3-s240-epe"], abs=1e-9)
    assert single["dv"] == pytest.approx(VTH["string3-s240-epe"] - VTH["string1-p"], abs=1e-9)

    # 식 S8을 입력에서 따로 계산한다: far 행 reference(지움 통과 둘, 6 V)와 단일 P 셀.
    string, cell = structure("string3-s240-epe"), structure("string1-p")
    g = mosfet_geometry(string)
    q = CONSTANTS["q"].value
    v_t = CONSTANTS["k"].value * 300.0 / q
    f = 1.0 / (math.exp(0.05 / v_t) - 1.0)
    alpha_g = math.log(10.0) * v_t / SS
    alpha_s = (1.0 - alpha_g) / 2.0
    kappa_s, kappa_d = (1.0 - alpha_s + f) / alpha_g, (alpha_s + f) / alpha_g
    vth_pass = VTH["string1-p"] - dvth_self(MACARONI, -1e19)  # 지움 통과 = single V_th − ΔV_cyl(single conc)
    r_pass = (g.L / g.W) / (MU_N * C_OX * (6.0 - vth_pass))

    def nplus(s) -> float:
        return sum(d.y[1] - d.y[0] for d in s.doping if d.species == "donor")

    ch = next(r for r in string.regions if r.name == "ch")
    r_n = (nplus(string) - nplus(cell)) / (q * MU_N * g.n_d) / (math.pi * (ch.x[1] ** 2 - ch.x[0] ** 2))
    i_crit = critical_current(g.L, g.W)
    series = single["series"]
    assert series["errors"] == []
    assert series["ss_loc"] == pytest.approx(SS, rel=1e-9)
    assert (series["kappa_s"], series["kappa_d"]) == (pytest.approx(kappa_s, rel=1e-6), pytest.approx(kappa_d, rel=1e-6))
    assert series["r_pass"] == pytest.approx([r_pass, r_pass], rel=1e-9)
    assert series["r_n"] == pytest.approx(r_n, rel=1e-9)
    assert series["dv_series"] == pytest.approx(i_crit * (kappa_s + kappa_d) * (r_pass + r_n / 2.0), rel=1e-6)


def test_extract_interference_failed_child_and_unmatched_node(tmp_path):
    vth = {name: VTH[name] for name in ("string3-s30-epe", "string3-s30-ppe", "string3-s30-ppp")}
    block = {"pairs": [{"reference": EPE, "charged": PPE}], "single": None, "mirror": [], "symmetric": [PPP]}
    out = extract_interference(make_interference_batch(tmp_path, vth, block, drop=("string3-s30-ppp",),
                                                       failed=("string3-s30-ppe",)))
    (row,) = out["pairs"]
    assert (row["vth"], row["dvth"], row["programmed"]) == (None, None, None)
    assert any(e.startswith(f"charged {PPE}: 자식 실행 실패") for e in row["errors"])
    assert out["groups"] == [] and out["single"] is None
    (sym,) = out["symmetric"]
    assert sym["unmatched"] == 1 and sym["errors"]  # ch의 (x 위끝, Z) 노드가 빠져 (x 위끝, 0) 노드가 짝이 없다


def test_write_interference_extraction(tmp_path):
    vth = {name: VTH[name] for name in ("string3-s30-epe", "string3-s30-ppe")}
    block = {"pairs": [{"reference": EPE, "charged": PPE}], "single": None, "mirror": [], "symmetric": []}
    batch_dir = make_interference_batch(tmp_path, vth, block)
    path = write_interference_extraction(batch_dir)
    assert path == batch_dir / "batch-extract.json"
    assert json.loads(path.read_text(encoding="utf-8")) == extract_interference(batch_dir)


@pytest.mark.parametrize("block", [None, {"pairs": [], "single": None, "mirror": [], "symmetric": []},
                                   {"pairs": [{"reference": EPE, "charged": PPE}], "single": None, "mirror": [[PPE]],
                                    "symmetric": []}])
def test_extract_interference_rejects_bad_block(tmp_path, block):
    batch_dir = make_interference_batch(tmp_path, {"string3-s30-epe": VTH["string3-s30-epe"]},
                                        {"pairs": [{"reference": EPE, "charged": EPE}], "single": None, "mirror": [],
                                         "symmetric": []})
    meta = json.loads((batch_dir / "batch.json").read_text(encoding="utf-8"))
    meta.pop("interference") if block is None else meta.update(interference=block)
    (batch_dir / "batch.json").write_text(json.dumps(meta), encoding="utf-8")
    with pytest.raises(ResultsError, match="interference"):
        extract_interference(batch_dir)
