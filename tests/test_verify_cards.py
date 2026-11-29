"""검증 카드 S1-1…S1-8과 참조 솔버 하네스 시험. devsim 없이 돈다(밴드갭 축소 `sim run` 종료 코드 시험만 devsim을 쓴다).

"가짜 primary"는 참조 솔버로 기준 소자를 풀어 RunWriter로 쓴 합성 실행이다(solver를 devsim으로 표시, I_c = -I_a).
기준 소자 입력은 examples/diode1d.yaml이다. 메쉬는 DEVSIM 메셔와 같은 선(10 nm - 1 nm - 10 nm)으로 만든 257노드 격자다.
"""

import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

from _graded import graded_nodes
from opentcad import cli
from opentcad.physics.params import CONSTANTS, MATERIALS, parse_overrides, resolve_material
from opentcad.refsolver import Device1D, Parameters, solve_equilibrium, solve_sweep
from opentcad.results import RunWriter, load_run
from opentcad.structure import load_structure, net_doping
from opentcad.verify import run_cards, run_reference, write_verify
from opentcad.verify.cards import CARDS, card_s1_3, card_s1_5, card_s1_7, card_s1_8
from opentcad.verify.reference import REFERENCE_MODELS, reference_applicable

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "diode1d.yaml"
IDS = list(CARDS)
NOT_APPLICABLE = ["S1-1", "S1-3", "S1-4", "S1-6", "S1-7", "S1-8"]  # 참조 솔버·해석식에 기대는 카드
NO_SRH = ["poisson", "continuity", "mobility.constant"]
BGN = "bandgap_narrowing.slotboom"
FD = "statistics.fermi_dirac"
N20_SMALL = Path(__file__).resolve().parent / "data" / "stage4b" / "n20-small.yaml"
UNITS = {"length": "cm", "potential": "V", "concentration": "cm^-3",
         "edge_current_density": "A/cm^2", "terminal_current": "A/cm^2"}


def _input_text(models: list[str] | None) -> str:
    """기준 예제의 입력. models를 주면 physics.models만 그 목록으로 바꾼다."""
    text = EXAMPLE.read_text(encoding="utf-8")
    if models is None:
        return text
    old = "[poisson, continuity, srh, mobility.constant]"
    assert old in text
    return text.replace(old, f"[{', '.join(models)}]")


def _make_primary(path: Path, *, tau_actual: float = 1e-7, models: list[str] | None = None) -> None:
    """가짜 primary. run.json은 입력의 τ(1e-7, 출처 input:)를 적지만 실제로는 tau_actual로 푼다(변이용).

    models를 주면 input.yaml의 physics.models만 그 목록이다(푸는 물리는 그대로 srh를 켠 참조 솔버)."""
    structure = load_structure(EXAMPLE)
    x = graded_nodes()
    donors, acceptors = net_doping(structure, "si", x)
    device = Device1D(x, donors - acceptors, Parameters(taun=tau_actual, taup=tau_actual), ("anode", "cathode"))
    resolved = resolve_material("Si", parse_overrides(structure.physics.params)[0]["Si"])
    sweeps = []
    for step in structure.solve:
        sw = step.sweep
        n = int(round(abs(sw.stop - sw.start) / sw.step)) + 1
        sign = 1.0 if sw.stop > sw.start else -1.0
        sweeps.append({"name": step.name, "contact": sw.contact, "from": sw.start, "to": sw.stop,
                       "step": sw.step, "n_requested": n,
                       "biases": [round(sw.start + k * sign * sw.step, 12) for k in range(n)]})
    meta = {
        "name": structure.name, "solver": "devsim", "role": "primary", "dimension": 1, "units": UNITS,
        "current_method": "contact_current", "temperature": structure.temperature,
        "parameters": {"Si": {name: p.as_dict() for name, p in resolved.items()}},
        "sweeps": [{k: v for k, v in s.items() if k != "biases"} for s in sweeps],
    }
    writer = RunWriter(path, meta)
    writer.write_input(_input_text(models))
    n_nodes = len(x)
    h = np.diff(x)
    edges = np.stack([np.arange(n_nodes - 1), np.arange(1, n_nodes)], axis=1)
    writer.write_mesh(
        {"si": {"coords": x[:, None], "edges": edges, "elements": edges.copy(), "NodeVolume": device.node_volume,
                "EdgeCouple": 1.0 / h, "EdgeLength": h, "NetDoping": device.net_doping,
                "Donors": donors, "Acceptors": acceptors}},
        {"anode": {"si": np.array([0])}, "cathode": {"si": np.array([n_nodes - 1])}},
        region_materials={"si": "Si"}, contact_types={"anode": "ohmic", "cathode": "ohmic"})
    equilibrium = solve_equilibrium(device)
    for s in sweeps:
        solutions = solve_sweep(device, s["contact"], s["biases"], equilibrium)
        for k, sol in enumerate(solutions):
            writer.add_point(
                s["name"], k, sol.bias, {"anode": sol.currents.anode, "cathode": sol.currents.cathode},
                {"si": {"Potential": sol.psi, "Electrons": sol.n, "Holes": sol.p}})
        writer.finish_sweep(s["name"], "ok")
    writer.close("ok")


@pytest.fixture(scope="module")
def base_dir(tmp_path_factory) -> Path:
    path = tmp_path_factory.mktemp("primary") / "run"
    _make_primary(path)
    return path


@pytest.fixture(scope="module")
def primary_dir(base_dir, tmp_path_factory) -> Path:
    path = tmp_path_factory.mktemp("with-ref") / "run"
    shutil.copytree(base_dir, path)
    run_reference(path)
    return path


@pytest.fixture(scope="module")
def cards(primary_dir) -> dict:
    return {c.id: c for c in run_cards(primary_dir)}


@pytest.fixture(scope="module")
def no_srh_dir(tmp_path_factory) -> Path:
    """models가 [poisson, continuity, mobility.constant]인 primary에 run_reference를 돌린 폴더."""
    path = tmp_path_factory.mktemp("no-srh") / "run"
    _make_primary(path, models=NO_SRH)
    run_reference(path)
    return path


def _read_iv(path: Path) -> tuple[list[str], list[list[str]]]:
    with path.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh))
    return rows[0], rows[1:]


def test_cards_are_eight_and_all_pass_on_a_consistent_primary(cards, primary_dir, capsys):
    assert list(cards) == IDS
    with capsys.disabled():
        print()
        for c in cards.values():
            print(f"{c.id}  passed={c.passed}  value={c.value}  limit={c.limit} {c.unit}  {c.title}")
        fine = load_run(primary_dir / "ref-fine")
        print(f"ref-fine: 노드 {len(fine.mesh.regions['si'].coords)}개, 걸린 시간 {fine.meta['provenance']['wall_time_s']:.3f} s")
        with (primary_dir / "ref-fine" / "solver_log.csv").open(encoding="utf-8", newline="") as fh:
            log = list(csv.DictReader(fh))
        for sweep in ("equilibrium", "forward", "reverse"):
            print(f"  {sweep} 반복 수: {[int(r['iterations']) for r in log if r['sweep'] == sweep]}")
    for c in cards.values():
        assert c.passed is True, (c.id, c.value, c.details)


def test_s1_1_equilibrium_potential_card(cards):
    c = cards["S1-1"]
    assert c.passed and c.limit == 0.01 and c.value < 1e-6  # 같은 노드·같은 식이면 반올림 수준


def test_s1_2_contact_potential_card(cards):
    c = cards["S1-2"]
    assert c.passed and c.limit == 1e-6 and c.value < 1e-9
    assert c.details["ref_value"] < 1e-9  # R의 값도 진단으로 적힌다


def test_s1_3_iv_card_compares_every_point(cards):
    c = cards["S1-3"]
    assert c.passed and c.limit == 0.01
    assert all(s["status"] == "ok" and s["coverage"] == 1.0 and not s["missing"] for s in c.details["sweeps"].values())
    assert c.details["sweeps"]["forward"]["n_compared"] == 16 and c.details["sweeps"]["reverse"]["n_compared"] == 20


def test_s1_4_kirchhoff_card(cards):
    c = cards["S1-4"]
    assert c.passed and c.limit == 1e-3 and c.details["n_points"] == 36


def test_s1_5_equilibrium_current_card_uses_fixed_limit(cards):
    c = cards["S1-5"]
    assert c.limit == 9.6e-12 and c.passed
    assert c.details["i_min"] == 9.6e-9
    assert c.details["min_compared_reference_current"] > 0


def test_s1_5_without_equilibrium_point_fails(primary_dir):
    run = load_run(primary_dir)
    for sweep in run.sweeps.values():
        sweep.columns["V_anode"] = sweep.columns["V_anode"] + 1e-3
    card = card_s1_5(run)
    assert card.passed is False and card.details["reason"] == "열평형 점 없음"


def test_s1_6_mesh_convergence_card_uses_1025_nodes(cards, primary_dir):
    c = cards["S1-6"]
    assert c.passed and c.limit == 0.01 and c.value < 0.01
    assert len(load_run(primary_dir / "ref-fine").mesh.regions["si"].coords) == 1025


def test_s1_7_short_diode_card(cards):
    c = cards["S1-7"]
    assert c.passed is True and c.limit == 0.05 and len(c.details["ratio"]) == 5


def test_s1_7_not_applicable_without_window_points_or_with_nonuniform_doping(primary_dir):
    run = load_run(primary_dir)
    for sweep in run.sweeps.values():
        sweep.columns["V_anode"] = sweep.columns["V_anode"] * 0.5  # 순방향 최대 0.4 V
    card = card_s1_7(run)
    assert card.passed is None and "구간" in card.details["reason"]
    run = load_run(primary_dir)
    run.mesh.regions["si"].static["NetDoping"][10] *= 2.0
    card = card_s1_7(run)
    assert card.passed is None and "균일" in card.details["reason"]


def test_s1_8_same_node_card_is_tight(cards):
    c = cards["S1-8"]
    assert c.passed and c.limit == 1e-6 and c.value <= 1e-6
    assert c.details["dpsi_max"] <= 1e-6 and c.details["pointwise_floor"] is True
    assert all(s["coverage"] == 1.0 for s in c.details["sweeps"].values())


def test_reference_same_nodes_gets_primary_geometry_doping_and_biases_verbatim(primary_dir, base_dir):
    primary, ref = load_run(base_dir), load_run(primary_dir / "ref")
    assert ref.meta["role"] == "reference-same-nodes" and ref.meta["current_method"] == "recombination_integral"
    assert np.array_equal(ref.mesh.regions["si"].coords, primary.mesh.regions["si"].coords)
    assert np.array_equal(ref.mesh.regions["si"].static["NetDoping"], primary.mesh.regions["si"].static["NetDoping"])
    for name in primary.sweeps:
        assert np.array_equal(ref.sweeps[name].columns["V_anode"], primary.sweeps[name].columns["V_anode"])
        assert np.array_equal(ref.sweeps[name].columns["point"], primary.sweeps[name].columns["point"])
    assert ref.meta["parameters"]["Si"]["taun"]["value"] == 1e-7
    assert ref.meta["parameters"]["Si"]["taun"]["source"].startswith("primary")
    assert ref.meta["parameters"]["Si"]["n_i"]["source"].startswith("opentcad.refsolver")
    assert ref.meta["diagnostics"]["edge_spread"]["forward"]  # 점별 edge 전류 차 진단


def test_reference_fine_refines_twice_and_reevaluates_doping(primary_dir, base_dir):
    primary, fine = load_run(base_dir), load_run(primary_dir / "ref-fine")
    x, xf = primary.mesh.regions["si"].coords[:, 0], fine.mesh.regions["si"].coords[:, 0]
    assert fine.meta["role"] == "reference-fine" and len(xf) == 4 * (len(x) - 1) + 1
    assert np.array_equal(xf[::4], x)
    net = fine.mesh.regions["si"].static["NetDoping"]
    assert net[xf < 0.5e-4].max() == -1e17 and net[xf >= 0.5e-4].min() == 1e17


def test_children_are_added_atomically_to_primary_run_json(primary_dir, base_dir):
    meta = json.loads((primary_dir / "run.json").read_text(encoding="utf-8"))
    assert meta["children"] == [{"label": "ref", "path": "ref", "role": "reference-same-nodes"},
                                {"label": "ref-fine", "path": "ref-fine", "role": "reference-fine"}]
    before = json.loads((base_dir / "run.json").read_text(encoding="utf-8"))
    assert {k: v for k, v in meta.items() if k != "children"} == {k: v for k, v in before.items() if k != "children"}
    assert not (primary_dir / "run.json.tmp").exists()
    assert load_run(primary_dir).child("ref-fine").meta["role"] == "reference-fine"


def test_reference_run_is_repeatable_and_does_not_duplicate_children(primary_dir, tmp_path):
    copy = tmp_path / "run"
    shutil.copytree(primary_dir, copy)
    run_reference(copy)
    assert [c["label"] for c in load_run(copy).meta["children"]] == ["ref", "ref-fine"]


def test_only_input_sourced_parameters_override_refsolver_defaults(base_dir, tmp_path):
    path = tmp_path / "run"
    shutil.copytree(base_dir, path)
    meta = json.loads((path / "run.json").read_text(encoding="utf-8"))
    meta["parameters"]["Si"]["n_i"] = {"value": 2e10, "unit": "cm^-3", "source": "표 기본값(input:이 아님)"}
    meta["parameters"]["Si"]["mu_n"] = {"value": 300.0, "unit": "cm^2/(V s)", "source": "input:physics.params"}
    (path / "run.json").write_text(json.dumps(meta, ensure_ascii=False), encoding="utf-8")
    run_reference(path)
    ref = load_run(path / "ref").meta["parameters"]["Si"]
    assert ref["n_i"]["value"] == 1e10 and ref["mu_n"]["value"] == 300.0
    assert ref["taun"]["value"] == 1e-7


def test_missing_children_make_dependent_cards_fail_with_reason(base_dir):
    result = {c.id: c for c in run_cards(base_dir)}
    for card_id in ("S1-1", "S1-3", "S1-4", "S1-6", "S1-8"):
        assert result[card_id].passed is False and "하위 실행" in result[card_id].details["reason"]
    assert result["S1-5"].passed and result["S1-7"].passed


def test_write_verify_json_layout(primary_dir, cards, tmp_path):
    copy = tmp_path / "run"
    shutil.copytree(primary_dir, copy)
    write_verify(copy, list(cards.values()))
    doc = json.loads((copy / "verify.json").read_text(encoding="utf-8"))
    assert doc["schema_version"] == 1 and [c["id"] for c in doc["cards"]] == IDS
    assert set(doc["noise_floor"]) == {"devsim", "ref", "ref_fine"}
    assert doc["noise_floor"]["devsim"] >= 0.0
    assert set(doc["diagnostics"]) == {"ref_edge_spread", "s1_2_ref"}
    assert doc["cards"][0]["passed"] is True


def test_mutation_wrong_tau_in_primary_fails_s1_3_and_s1_8(tmp_path, capsys):
    """D가 입력(τ = 1e-7)과 다른 τ = 1e-5로 풀렸다면 두 카드가 잡아야 한다."""
    path = tmp_path / "run"
    _make_primary(path, tau_actual=1e-5)
    run_reference(path)
    result = {c.id: c for c in run_cards(path)}
    with capsys.disabled():
        print()
        for card_id in ("S1-1", "S1-3", "S1-6", "S1-8"):
            c = result[card_id]
            print(f"[변이 τ=1e-5] {c.id} passed={c.passed} value={c.value} limit={c.limit}")
    assert result["S1-3"].passed is False and result["S1-8"].passed is False
    assert result["S1-6"].passed is False
    assert result["S1-1"].passed is True  # 열평형 전위는 τ와 무관


def test_mutation_two_percent_change_in_one_ref_current_fails_s1_3(primary_dir, tmp_path, capsys):
    path = tmp_path / "run"
    shutil.copytree(primary_dir, path)
    iv = path / "ref" / "forward.iv.csv"
    header, rows = _read_iv(iv)
    for col, name in enumerate(header):  # 0.5 V 점의 전류 열 전부(키르히호프 합을 유지해 잡음 바닥이 늘지 않게)
        if name.startswith(("I_", "In_", "Ip_")):
            rows[10][col] = format(float(rows[10][col]) * 1.02, ".17g")
    with iv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        writer.writerows(rows)
    result = {c.id: c for c in run_cards(path)}
    with capsys.disabled():
        print()
        for card_id in ("S1-3", "S1-8"):
            c = result[card_id]
            print(f"[변이 ref 전류 +2%] {c.id} passed={c.passed} value={c.value} limit={c.limit}")
    assert result["S1-3"].passed is False and result["S1-3"].value == pytest.approx(0.02, rel=1e-6)
    assert result["S1-8"].passed is False
    assert result["S1-6"].passed is True and result["S1-4"].passed is True


def test_mutation_potential_shift_in_one_ref_node_fails_s1_8_only(primary_dir, tmp_path):
    """R의 한 바이어스 점에서 내부 노드 전위를 +2e-6 V 밀면 S1-8만 전위 조건으로 실패한다(전류는 그대로)."""
    path = tmp_path / "run"
    shutil.copytree(primary_dir, path)
    npz_path = path / "ref" / "fields" / "forward" / "0010.npz"
    with np.load(npz_path, allow_pickle=False) as npz:
        arrays = {key: npz[key] for key in npz.files}
    key = "region/si/Potential"
    arrays[key] = arrays[key].copy()
    arrays[key][len(arrays[key]) // 2] += 2e-6
    np.savez(npz_path, **arrays)
    d = load_run(path)
    r = d.child("ref")
    s1_8 = card_s1_8(d, r)
    assert s1_8.passed is False and s1_8.details["dpsi_max"] == pytest.approx(2e-6, rel=1e-3)
    assert "전위" in s1_8.details["reason"]
    assert card_s1_3(d, r).passed is True


def test_reference_table_matches_opentcad_parameter_table():
    """참조 솔버 상수(자기 표)와 opentcad 파라미터 표가 항목마다 같은 값이어야 비교가 의미 있다."""
    ref, si = Parameters(), {name: spec.default for name, spec in MATERIALS["Si"].items()}
    assert (ref.q, ref.k, ref.eps_0) == (CONSTANTS["q"].value, CONSTANTS["k"].value, CONSTANTS["eps_0"].value)
    for name in ("eps_r", "n_i", "mu_n", "mu_p", "taun", "taup"):
        assert getattr(ref, name) == si[name], name
    assert ref.n1 == ref.n_i == si["n_i"] and ref.p1 == ref.n_i
    assert ref.T == 300.0


def test_reference_applicable_only_for_the_reference_models(base_dir, no_srh_dir, tmp_path):
    assert REFERENCE_MODELS == {"poisson", "continuity", "srh", "mobility.constant"}
    assert reference_applicable(load_run(base_dir)) == (True, "")
    applicable, reason = reference_applicable(load_run(no_srh_dir))
    assert applicable is False and "mobility.constant" in reason and "srh" in reason
    reordered = tmp_path / "run"  # 순서는 상관없다(집합이 같으면 적용 가능)
    _make_primary(reordered, models=["mobility.constant", "srh", "continuity", "poisson"])
    assert reference_applicable(load_run(reordered)) == (True, "")


def test_run_reference_makes_no_children_when_models_are_not_solvable(no_srh_dir):
    assert not (no_srh_dir / "ref").exists() and not (no_srh_dir / "ref-fine").exists()
    assert load_run(no_srh_dir).meta["children"] == []


def test_not_applicable_cards_are_null_with_reason_and_two_cards_are_judged(no_srh_dir, tmp_path):
    result = {c.id: c for c in run_cards(no_srh_dir)}
    assert list(result) == IDS
    reason = reference_applicable(load_run(no_srh_dir))[1]
    for card_id in NOT_APPLICABLE:
        card = result[card_id]
        assert card.passed is None and card.value is None, card_id
        assert card.details == {"reason": reason} and (card.limit, card.unit) == CARDS[card_id][1:]
    assert result["S1-2"].passed is True and result["S1-5"].passed is True
    copy = tmp_path / "run"
    shutil.copytree(no_srh_dir, copy)
    write_verify(copy, list(result.values()))
    doc = json.loads((copy / "verify.json").read_text(encoding="utf-8"))
    assert [c["id"] for c in doc["cards"] if c["passed"] is None] == NOT_APPLICABLE
    assert doc["noise_floor"]["ref"] is None and doc["noise_floor"]["ref_fine"] is None


@pytest.mark.parametrize("model", [BGN, FD])
def test_s1_2_접촉_전위를_바꾸는_모델을_켠_실행은_해당_없음과_까닭을_적고_S1_5는_판정한다(model, tmp_path):
    path = tmp_path / "run"
    _make_primary(path, models=["poisson", "continuity", "srh", "mobility.constant", model])
    result = {c.id: c for c in run_cards(path)}
    card = result["S1-2"]
    assert card.passed is None and card.value is None and (card.limit, card.unit) == CARDS["S1-2"][1:]
    assert card.details == {"reason": f"{model}이 오믹 접촉 전위를 바꾼다(고전 접촉식 전제 밖)"}
    assert result["S1-5"].passed is True
    assert [c.id for c in result.values() if c.passed is None] == ["S1-1", "S1-2", "S1-3", "S1-4", "S1-6", "S1-7", "S1-8"]


def test_밴드갭_축소_작은_다이오드_sim_run은_종료_코드_0이다(tmp_path):
    assert cli.main(["run", str(N20_SMALL), "--out", str(tmp_path / "out"), "--threads", "1"]) == 0


def test_Fermi_Dirac_작은_다이오드_sim_run은_종료_코드_0이다(tmp_path):
    data = yaml.safe_load(N20_SMALL.read_text(encoding="utf-8"))
    data["physics"]["models"] = ["poisson", "continuity", "srh", "mobility.constant", FD]
    source = tmp_path / "n20-fd.yaml"
    source.write_text(yaml.safe_dump(data, allow_unicode=True), encoding="utf-8")
    assert cli.main(["run", str(source), "--out", str(tmp_path / "out"), "--threads", "1"]) == 0


def test_verify_import_does_not_load_devsim():
    code = "import sys, opentcad.verify; assert 'devsim' not in sys.modules"
    done = subprocess.run(
        [sys.executable, "-I", "-c", code], capture_output=True, text=True, encoding="utf-8", stdin=subprocess.DEVNULL
    )
    assert done.returncode == 0, done.stderr
