"""모델 비교 카드 S4-4·S4-5 시험(합성 배치 폴더, devsim 없음). 계획 B-14.

S4-4는 자식 run 폴더와 `reference` 기준 폴더(`<sweep>.iv.csv`, `fields.npz`, `mesh.npz`)를 읽으므로 작은 1D 합성 자식(RunWriter)과
그 값에서 한 군데만 고친 기준 폴더로 경계 사례를 만든다. S4-5는 batch.json `compare`와 batch-extract.json 비교 행, 자식 `input.yaml`
(어림이 쓰는 구조)을 읽으므로 비교 행의 값을 직접 쓰고 구조는 examples/models의 끔 구조에 모델 이름만 더해 쓴다.
"""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest
from _batch_synth import make_batch

from opentcad.results import RunWriter, load_batch_meta, write_batch_extraction, write_batch_meta
from opentcad.verify import cards_compare, run_cards_batch, run_cards_compare, write_verify_batch, write_verify_compare
from opentcad.verify.cards_compare import DG_DIODE_RANGE, ESTIMATES, II_DIODE_RANGE, VTH_L0P50_LIN

EXAMPLES = Path(__file__).resolve().parent.parent / "examples" / "models"
VS, BGN, FD = "velocity_saturation.philips", "bandgap_narrowing.slotboom", "statistics.fermi_dirac"
II = "impact_ionization.vanoverstraeten"
BASE_MODELS = "models: [poisson, continuity, srh, mobility.constant]"
EXTRA = {VS: ("continuity.electron_element", VS), BGN: (BGN,), FD: (FD,)}
EXAMPLE_OF = {VS: "mos-L0p50-vsoff", BGN: "diode-n20-off", FD: "diode-n20-off"}
SOLVE_OF = {VS: ("sat", "lin"), BGN: ("forward",), FD: ("forward",)}
ESTIMATE_VS = -0.19000531356514305  # 노트 식 2의 손 계산(−0.19001): E_c L = 2.5 V, V_gt = 1.5 − 0.91356 V
ESTIMATE_BGN = 0.154862  # bandgap_narrowing.md 식 4 손 계산 표
ESTIMATE_FD = 31.2988e-3  # fermi_dirac.md 식 6(계획 단계 수치 적분): n쪽 31.2109 mV + p쪽 0.0880 mV


# S4-5: 합성 비교 배치 -----------------------------------------------------------------------------


def _structure_text(example: str, extra: tuple[str, ...] = ()) -> str:
    text = (EXAMPLES / f"{example}.yaml").read_text(encoding="utf-8")
    assert BASE_MODELS in text
    return text.replace(BASE_MODELS, f"models: [poisson, continuity, srh, mobility.constant{''.join(', ' + m for m in extra)}]")


def _row(model, off, on, quantity, delta, *, invariant=False, reason=None, off_value=1.0, on_value=1.0):
    value = lambda x: None if delta is None else x  # noqa: E731
    return {"model": model, "off": off, "on": on, "quantity": quantity, "off_value": value(off_value),
            "on_value": value(on_value), "delta": delta, "unit": "1", "invariant": invariant, "points": None,
            "reason": reason}


def _compare_batch(tmp_path: Path, model: str, deltas: dict[str, float | None], *, relative_error: float | None = None) -> Path:
    """model의 끔·켬 자식 폴더(input.yaml)와 batch.json compare, batch-extract.json 비교 행을 만든다. deltas: 양 이름 -> delta."""
    batch = tmp_path / "compare-batch"
    batch.mkdir()
    example = EXAMPLE_OF.get(model, "diode-n20-off")
    children, compare, rows = [], [], []
    for solve in SOLVE_OF.get(model, ("forward",)):
        pair = (f"{example}.{solve}", f"{example}-on.{solve}")
        for label, extra in zip(pair, ((), EXTRA.get(model, (model,))), strict=True):
            (batch / label).mkdir()
            (batch / label / "input.yaml").write_text(_structure_text(example, extra), encoding="utf-8")
            if relative_error is not None:
                (batch / label / "run.json").write_text(
                    json.dumps({"solver_settings": {"relative_error": relative_error}}), encoding="utf-8")
            children.append({"label": label, "path": label, "solve": solve, "status": "ok"})
        invariant = solve == "lin"
        compare.append({"model": model, "off": pair[0], "on": pair[1], "invariant": invariant})
        names = {"sat": ["ion_rel"], "lin": ["id_lin_rel"]}.get(solve) or {BGN: ["i_fwd_rel"], FD: ["vbi_shift", "psi_p_neutral"]}.get(model, ["unknown"])
        rows += [_row(model, *pair, quantity, deltas.get(quantity), invariant=invariant, reason="값 없음(합성)" if deltas.get(quantity) is None else None)
                 for quantity in names]
    write_batch_meta(batch, {"schema_version": 1, "kind": "opentcad.batch", "batch_version": 1, "name": "compare-batch",
                             "status": "ok", "compare": compare, "children": children})
    (batch / "batch-extract.json").write_text(json.dumps({"kind": "model_compare", "comparisons": rows}), encoding="utf-8")
    return batch


def _s45(batch: Path, model: str):
    cards = {card.id: card for card in run_cards_compare(batch)}
    return cards[f"S4-5:{model}"]


def test_cards_are_s4_4_then_one_s4_5_per_compared_model(tmp_path):
    batch = _compare_batch(tmp_path, VS, {"ion_rel": -0.2, "id_lin_rel": -0.0016})
    assert [card.id for card in run_cards_compare(batch)] == ["S4-4", f"S4-5:{VS}"]


def test_estimate_table_and_diode_ranges():
    assert set(ESTIMATES) >= {VS, BGN, FD} and II not in ESTIMATES  # II·DG는 할 일 18·19가 더한다
    assert VTH_L0P50_LIN == 0.91356 and II_DIODE_RANGE == (0.0, 0.6) and DG_DIODE_RANGE == (0.3, 0.6)


@pytest.mark.parametrize(
    ("model", "main", "other", "estimate", "wrong_sign"),
    [(VS, "ion_rel", {"id_lin_rel": -0.0016}, ESTIMATE_VS, 0.19), (BGN, "i_fwd_rel", {}, ESTIMATE_BGN, -0.15),
     (FD, "vbi_shift", {"psi_p_neutral": 5e-4}, ESTIMATE_FD, -0.03)],
    ids=["vs", "bgn", "fd"],
)
class TestS45:
    def test_pass_and_estimate_value(self, tmp_path, model, main, other, estimate, wrong_sign):
        card = _s45(_compare_batch(tmp_path, model, {main: 1.2 * estimate, **other}), model)
        assert card.passed is True, card.details
        assert card.value == pytest.approx(1.2, rel=1e-4)  # 노트의 손 계산 값은 반올림 값이다
        checks = {c["quantity"]: c for c in card.details["checks"]}
        assert checks[main]["estimate"] == pytest.approx(estimate, rel=1e-4)
        assert math.copysign(1.0, checks[main]["estimate"]) == math.copysign(1.0, estimate)

    @pytest.mark.parametrize(("factor", "passed"), [(0.29, False), (0.31, True), (2.99, True), (3.01, False)])
    def test_ratio_window_is_0p3_to_3(self, tmp_path, model, main, other, estimate, wrong_sign, factor, passed):
        card = _s45(_compare_batch(tmp_path, model, {main: factor * estimate, **other}), model)
        assert card.passed is passed, (factor, card.details)
        assert card.value == pytest.approx(factor, rel=1e-4)

    def test_wrong_sign_fails_even_inside_window(self, tmp_path, model, main, other, estimate, wrong_sign):
        card = _s45(_compare_batch(tmp_path, model, {main: wrong_sign * 1.0, **other}), model)
        assert card.passed is False
        assert any(c["quantity"] == main and c["passed"] is False for c in card.details["checks"])

    def test_missing_value_is_failure_with_reason(self, tmp_path, model, main, other, estimate, wrong_sign):
        card = _s45(_compare_batch(tmp_path, model, {main: None, **other}), model)
        assert card.passed is False and "값 없음(합성)" in json.dumps(card.details, ensure_ascii=False)


@pytest.mark.parametrize(("delta", "passed"), [(0.9, True), (-0.9, True), (1.1, False), (-1.1, False)])
@pytest.mark.parametrize(("model", "main", "estimate", "quantity", "limit"),
                         [(VS, "ion_rel", ESTIMATE_VS, "id_lin_rel", 0.05), (FD, "vbi_shift", ESTIMATE_FD, "psi_p_neutral", 1e-3)])
def test_unchanged_place_limit(tmp_path, model, main, estimate, quantity, limit, delta, passed):
    """바뀌지 않을 곳: |값| ≤ testing 한도(속도 포화 I_d 5%, Fermi–Dirac 1e17 영역 ψ 1 mV)."""
    card = _s45(_compare_batch(tmp_path, model, {main: 1.1 * estimate, quantity: delta * limit}), model)
    assert card.passed is passed, card.details


def test_unchanged_place_missing_value_is_failure(tmp_path):
    card = _s45(_compare_batch(tmp_path, VS, {"ion_rel": -0.2, "id_lin_rel": None}), VS)
    assert card.passed is False


def test_model_without_estimate_is_failure_not_not_applicable(tmp_path, monkeypatch):
    monkeypatch.delitem(cards_compare.RUN_ESTIMATES, II)  # 판정 모델로 선언됐지만 어림 함수가 없는 모델 대역
    assert II not in cards_compare.ESTIMATES
    card = _s45(_compare_batch(tmp_path, II, {"unknown": 1.0}), II)
    assert card.passed is False and "어림 함수 없음" in card.details["reason"]


def test_relative_error_of_the_pair_is_in_the_details(tmp_path):
    card = _s45(_compare_batch(tmp_path, VS, {"ion_rel": -0.2, "id_lin_rel": 0.0}, relative_error=1e-10), VS)
    assert card.details["relative_error"] == {"off": 1e-10, "on": 1e-10}


def test_missing_batch_extract_makes_every_card_unjudged_not_not_applicable(tmp_path):
    batch = _compare_batch(tmp_path, VS, {"ion_rel": -0.2, "id_lin_rel": 0.0})
    (batch / "batch-extract.json").unlink()
    assert _s45(batch, VS).passed is False


def test_write_verify_compare_has_no_4a_premises(tmp_path):
    batch = _compare_batch(tmp_path, VS, {"ion_rel": -0.2, "id_lin_rel": -0.0016})
    cards = run_cards_compare(batch)
    path = write_verify_compare(batch, cards)
    doc = json.loads(path.read_text(encoding="utf-8"))
    assert path == batch / "verify.json" and doc["schema_version"] == 1
    assert [c["id"] for c in doc["cards"]] == [card.id for card in cards]
    assert doc["diagnostics"] == {"extraction": "batch-extract.json"} and "Q1" not in path.read_text(encoding="utf-8")


# S4-4 -------------------------------------------------------------------------------------------

CONTACTS = ("anode", "cathode")
FIELD_POINTS = (0, 2)


def _state() -> dict:
    return {
        "V": {"anode": [0.0, 0.1, 0.2], "cathode": [0.0, 0.0, 0.0]},
        "In": {"anode": [0.0, 1e-6, 4e-6], "cathode": [0.0, -1e-6, -4e-6]},
        "Ip": {"anode": [0.0, 2e-7, 8e-7], "cathode": [0.0, -2e-7, -8e-7]},
        "coords": {"si": [[0.0, 0.0], [1e-5, 0.0], [2e-5, 0.0]], "ox": [[0.0, -1e-6], [1e-5, -1e-6], [2e-5, -1e-6]]},
        "fields": {point: {"si": {"Potential": [0.0, 0.3 + point * 0.1, 0.6], "Electrons": [1e10, 1e15 * (1 + point), 1e20],
                                  "Holes": [1e20, 1e15 * (1 + point), 1e10]},
                           "ox": {"Potential": [0.1, 0.2 + point * 0.1, 0.3]}} for point in FIELD_POINTS},
    }


def _region(coords) -> dict:
    n = len(coords)
    edges = np.column_stack((np.arange(n - 1), np.arange(1, n)))
    zeros = np.zeros(n)
    return {"coords": np.array(coords), "edges": edges, "elements": edges, "NodeVolume": np.ones(n),
            "EdgeCouple": np.ones(n - 1), "EdgeLength": np.ones(n - 1), "NetDoping": zeros, "Donors": zeros, "Acceptors": zeros}


def _write_child(path: Path, sweep: str, state: dict) -> None:
    writer = RunWriter(path, {
        "name": path.name, "solver": "devsim", "role": "primary", "dimension": 2,
        "units": {"terminal_current": "A/cm"}, "current_method": "contact_current", "temperature": 300.0,
        "sweeps": [{"name": sweep, "contact": "anode", "from": 0.0, "to": 0.2, "step": 0.1, "n_requested": 3, "bias": None}],
    })
    writer.write_mesh({r: _region(c) for r, c in state["coords"].items()}, {"anode": {"si": [0]}, "cathode": {"si": [2]}},
                      region_materials={"si": "Si", "ox": "SiO2"}, contact_types={c: "ohmic" for c in CONTACTS})
    for k in range(3):
        currents = {c: (state["In"][c][k], state["Ip"][c][k], state["In"][c][k] + state["Ip"][c][k]) for c in CONTACTS}
        fields = {r: {q: np.array(v) for q, v in qs.items()} for r, qs in state["fields"].get(k, {}).items()}
        writer.add_point(sweep, k, {c: state["V"][c][k] for c in CONTACTS}, currents, fields)
    writer.finish_sweep(sweep, "ok")
    writer.close("ok")


def _write_reference(path: Path, sweep: str, state: dict) -> None:
    path.mkdir(parents=True)
    header = ["point", *(f"V_{c}" for c in CONTACTS)] + [f"{kind}_{c}" for c in CONTACTS for kind in ("In", "Ip", "I")]
    lines = [",".join(header)]
    for k in range(3):
        cells = [str(k), *(format(state["V"][c][k], ".17g") for c in CONTACTS)]
        for c in CONTACTS:
            cells += [format(x, ".17g") for x in (state["In"][c][k], state["Ip"][c][k], state["In"][c][k] + state["Ip"][c][k])]
        lines.append(",".join(cells))
    (path / f"{sweep}.iv.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    np.savez_compressed(path / "fields.npz", **{f"{p}/region/{r}/{q}": np.array(v) for p, rs in state["fields"].items()
                                                for r, qs in rs.items() for q, v in qs.items()})
    np.savez(path / "mesh.npz", **{f"region/{r}/coords": np.array(c) for r, c in state["coords"].items()})


def _compare4(tmp_path: Path, reference=lambda state: None, labels=("pn.forward",), *, drop_reference=False, child_status="ok") -> Path:
    """합성 자식(원본 상태)과 기준 폴더(reference가 고친 상태)로 S4-4 배치 폴더를 만든다."""
    batch = tmp_path / "s44-batch"
    children, references = [], {}
    for label in labels:
        _, sweep = label.split(".")
        _write_child(batch / label, sweep, _state())
        children.append({"label": label, "path": label, "solve": sweep, "status": child_status})
        edited = copy.deepcopy(_state())
        reference(edited)
        _write_reference(tmp_path / "ref" / label, sweep, edited)
        references[label] = {"path": f"ref/{label}", "path_abs": str(tmp_path / "ref" / label)}
    meta = {"schema_version": 1, "kind": "opentcad.batch", "batch_version": 1, "name": "s44-batch", "status": "ok",
            "compare": [], "children": children}
    if not drop_reference:
        meta["reference"] = references
    write_batch_meta(batch, meta)
    (batch / "batch-extract.json").write_text(json.dumps({"kind": "model_compare", "comparisons": []}), encoding="utf-8")
    return batch


def _s44(batch: Path):
    return next(card for card in run_cards_compare(batch) if card.id == "S4-4")


def _scale(state: dict, e: float, kind="In", k=1) -> None:
    """기준값을 I/(1 − e)로 해서 점별 상대차 |I_N − I_O|/|I_O|가 정확히 e가 되게 한다. 전극 합(KCL)이 0으로 남도록 두 전극에 모두 쓴다."""
    for contact in CONTACTS:
        state[kind][contact][k] /= 1.0 - e


def test_S4_4_identical_passes(tmp_path):
    card = _s44(_compare4(tmp_path))
    assert card.passed is True and card.value == 0.0 and card.limit == 1.0
    assert "pn.forward" in json.dumps(card.details)


@pytest.mark.parametrize(("e", "passed"), [(0.9e-6, True), (1.1e-6, False)])
@pytest.mark.parametrize("kind", ["In", "Ip"])
def test_S4_4_terminal_current_relative_error_limit_1e_6(tmp_path, e, passed, kind):
    card = _s44(_compare4(tmp_path, lambda s: _scale(s, e, kind=kind)))
    assert card.passed is passed, card.details
    assert card.value == pytest.approx(e / 1e-6, rel=1e-6)


def test_S4_4_fails_when_fewer_than_80_percent_of_points_are_comparable(tmp_path):
    """S2-1 덮개: 최대 상대차가 1e-6 아래여도 비교된 점이 80% 미만이면 실패한다(점 0은 열평형 같은 점이라 제외)."""
    def edit(state):
        state["In"]["anode"][0] = 3e-12  # I_floor 3e-12 -> 문턱 3e-6: 점 1(In 1e-6, Ip 2e-7)은 비교 못 하고 점 2(In 4e-6)는 비교한다

    card = _s44(_compare4(tmp_path, edit))
    assert card.passed is False, card.details
    label = card.details["labels"]["pn.forward"]
    s2_1 = label["s2_1"]
    assert s2_1["e_max"] == 0.0 and card.value == 0.0
    assert (s2_1["n_points"], s2_1["n_points_excluded"], s2_1["n_points_compared"], s2_1["coverage"]) == (2, 1, 1, 0.5)
    assert "덮개" in label["reason"]


def _iv_columns(n_small: int) -> dict[str, np.ndarray]:
    """7점 I–V. 점 0·1은 반도체 접촉(anode·cathode)이 같은 전압(점 1은 gate만 1 V)이라 제외 대상, 점 2…6이 5점이고 그 뒤쪽 n_small점의 전류는 문턱(1e-6) 아래다."""
    zero = np.zeros(7)
    in_anode = np.full(7, 1e-3)
    in_anode[:2] = (1e-12, 0.0)
    in_anode[7 - n_small:] = 1e-9
    return {"point": np.arange(7.0), "V_anode": np.array([0.0, 0.0, 0.2, 0.3, 0.4, 0.5, 0.6]), "V_cathode": zero,
            "V_gate": np.array([0.0, 1.0, 0.2, 0.3, 0.4, 0.5, 0.6]), "In_anode": in_anode, "Ip_anode": zero, "I_anode": in_anode,
            "In_cathode": -in_anode, "Ip_cathode": zero, "I_cathode": -in_anode, "In_gate": zero, "Ip_gate": zero, "I_gate": zero}


@pytest.mark.parametrize(("n_small", "coverage", "covered"), [(0, 1.0, True), (1, 0.8, True), (2, 0.6, False)])
def test_compare_currents_coverage_is_80_percent_of_points_without_equal_semiconductor_voltage(n_small, coverage, covered):
    """제외는 반도체 접촉(anode·cathode)이 같은 전압인 점만이다(gate는 보지 않는다). 점 1을 세면 6점 중 4점(0.667)이라 경계가 어긋난다."""
    ref = _iv_columns(n_small)
    result = cards_compare.compare_currents(ref, {name: column.copy() for name, column in ref.items()}, {"anode", "cathode"})
    assert (result["n_points"], result["n_points_excluded"]) == (5, 2)
    assert result["coverage"] == pytest.approx(coverage) and result["covered"] is covered
    assert result["e_max"] == 0.0


@pytest.mark.parametrize(("region", "quantity"), [("si", "Potential"), ("ox", "Potential")])
@pytest.mark.parametrize(("dv", "passed"), [(0.9e-6, True), (2e-6, False)])
def test_S4_4_potential_of_every_region_incl_oxide(tmp_path, region, quantity, dv, passed):
    def edit(state):
        state["fields"][2][region][quantity][1] += dv

    card = _s44(_compare4(tmp_path, edit))
    assert card.passed is passed, card.details
    if not passed:
        assert region in json.dumps(card.details)


@pytest.mark.parametrize("quantity", ["Electrons", "Holes"])
@pytest.mark.parametrize(("e", "passed"), [(0.9e-6, True), (1.1e-6, False)])
def test_S4_4_carrier_relative_error(tmp_path, quantity, e, passed):
    def edit(state):
        state["fields"][0]["si"][quantity][1] /= 1.0 - e

    assert _s44(_compare4(tmp_path, edit)).passed is passed


def test_S4_4_mesh_difference_is_failure(tmp_path):
    def edit(state):
        state["coords"]["si"][1][0] += 1e-9

    card = _s44(_compare4(tmp_path, edit))
    assert card.passed is False and "메쉬" in card.details["reason"]


def test_S4_4_missing_last_point_field_of_off_child_is_failure(tmp_path):
    batch = _compare4(tmp_path)
    assert _s44(batch).passed is True
    (batch / "pn.forward" / "fields" / "forward" / "0002.npz").unlink()
    card = _s44(batch)
    assert card.passed is False and card.value is None and card.details["reason"]


def test_S4_4_failed_child_and_missing_child_are_failures(tmp_path):
    assert _s44(_compare4(tmp_path / "a", child_status="failed")).passed is False
    batch = _compare4(tmp_path / "b")
    meta = load_batch_meta(batch)
    meta["children"] = []
    write_batch_meta(batch, meta)
    assert _s44(batch).passed is False


def test_S4_4_without_reference_is_not_applicable(tmp_path):
    card = _s44(_compare4(tmp_path, drop_reference=True))
    assert card.passed is None and card.details["reason"]


def test_S4_4_judges_every_reference_label_and_leaves_other_children_alone(tmp_path):
    batch = _compare4(tmp_path, labels=("pn.forward", "pn2.forward"))
    meta = load_batch_meta(batch)
    meta["children"].append({"label": "extra.forward", "path": "extra.forward", "solve": "forward", "status": "ok"})
    del meta["reference"]["pn2.forward"]  # reference가 없는 자식은 그 자식만 해당 없음
    write_batch_meta(batch, meta)
    card = _s44(batch)
    assert card.passed is True
    assert set(card.details["labels"]) == {"pn.forward"} and "extra.forward" not in json.dumps(card.details)


def test_S4_4_second_reference_label_failure_fails_the_card(tmp_path):
    batch = _compare4(tmp_path, labels=("pn.forward", "pn2.forward"))
    ref = tmp_path / "ref" / "pn2.forward" / "forward.iv.csv"
    ref.write_text(ref.read_text(encoding="utf-8").replace("\n1,", "\n7,", 1), encoding="utf-8")  # 점 번호가 다르다
    card = _s44(batch)
    assert card.passed is False and "pn2.forward" in json.dumps(card.details, ensure_ascii=False)


@pytest.mark.parametrize("changed", ["diode-off.reverse", "mos-L0p50-vsoff.sat"])
def test_S4_4_detects_current_change_in_each_declared_reference(tmp_path, changed):
    labels = ("diode-n20-off.forward", "diode-off.forward", "diode-off.reverse", "mos-L0p50-vsoff.lin",
              "mos-L0p50-vsoff.sat", "mos-L0p50-off.sat", "mos-L2p00-off.idvg")
    batch = _compare4(tmp_path, labels=labels)
    assert _s44(batch).passed is True

    state = _state()
    _scale(state, 2e-6)
    _, sweep = changed.rsplit(".", 1)
    edited = tmp_path / "edited"
    _write_reference(edited, sweep, state)
    (edited / f"{sweep}.iv.csv").replace(tmp_path / "ref" / changed / f"{sweep}.iv.csv")

    card = _s44(batch)
    assert card.passed is False, card.details
    assert card.value == pytest.approx(2.0)
    assert {label: value["passed"] for label, value in card.details["labels"].items()} == {
        label: label != changed for label in labels
    }


def test_S4_4_uses_path_abs_not_the_listed_relative_path(tmp_path, monkeypatch):
    batch = _compare4(tmp_path)
    monkeypatch.chdir(tmp_path / "ref")  # 목록에 쓴 상대 경로는 여기서 풀리지 않는다
    assert _s44(batch).passed is True
    assert tmp_path.name not in json.dumps(_s44(batch).details)  # 카드 세부에는 절대 경로를 쓰지 않는다(바이트 불변)


def test_4a_cards_and_verify_json_untouched(tmp_path):
    batch = make_batch(tmp_path, [{"L": 2e-4, "v_d": 0.05, "vth": 0.9}, {"L": 2e-4, "v_d": 1.5, "vth": 0.89},
                                  {"L": 0.5e-4, "v_d": 0.05, "vth": 0.88}, {"L": 0.5e-4, "v_d": 1.5, "vth": 0.8}])
    write_batch_extraction(batch)
    doc = json.loads(write_verify_batch(batch, run_cards_batch(batch)).read_text(encoding="utf-8"))
    assert [c["id"] for c in doc["cards"]] == ["S4-1", "S4-2", "S4-3"]
    assert set(doc["diagnostics"]) == {"premises", "extraction"} and set(doc["diagnostics"]["premises"]) == {"Q1", "Q2", "Q3", "Q4"}
