"""배치 결과 형식(batch.json)과 배치 추출(batch-extract.json) 시험(합성 배치 폴더, devsim 없음). 계획 E-4·E-7·E-10."""

from __future__ import annotations

import json
import math
import shutil

import pytest
from _batch_synth import V_DD, default_label, edit_run_json, make_batch, make_comparison_batch

from opentcad.results import (
    BATCH_EXTRACT_KIND,
    BATCH_KIND,
    ResultsError,
    extract_batch,
    load_batch_meta,
    load_run,
    write_batch_extraction,
    write_batch_meta,
)
from opentcad.results.reader import Run
from opentcad.verify import run_cards_batch

UM = 1e-4
SLOPE = 0.08  # 합성 곡선의 SS [V/dec]


def _rows(vth_lin: dict[float, float], vth_sat: dict[float, float]) -> list[dict]:
    """L [µm]마다 lin(V_d 0.05)·sat(V_d V_DD) 두 자식 행."""
    rows = []
    for length_um in vth_lin:
        rows.append({"L": length_um * UM, "v_d": 0.05, "vth": vth_lin[length_um]})
        rows.append({"L": length_um * UM, "v_d": V_DD, "vth": vth_sat[length_um]})
    return rows


def _ion(length_um: float, vth: float, v_g: float = V_DD) -> float:
    return 1e-7 / (length_um * UM) * 10.0 ** ((v_g - vth) / SLOPE)


def _dibl(lin: float, sat: float) -> float:
    return (lin - sat) / (V_DD - 0.05) * 1000.0


LIN = {1.0: 0.55, 0.5: 0.45}
SAT = {1.0: 0.50, 0.5: 0.35}


@pytest.fixture(scope="module")
def base_batch(tmp_path_factory) -> object:
    return make_batch(tmp_path_factory.mktemp("batch"), _rows(LIN, SAT))


@pytest.fixture(scope="module")
def base_doc(base_batch) -> dict:
    return extract_batch(base_batch)


def _entry(doc: dict, length_um: float) -> dict:
    return next(t for t in doc["table"] if t["L"] == pytest.approx(length_um * UM, rel=1e-9))


def test_table_values_match_written_thresholds(base_doc):
    doc = base_doc
    assert (doc["kind"], doc["schema_version"]) == (BATCH_EXTRACT_KIND, 1)
    assert (doc["v_dd"], doc["v_d_lin"], doc["errors"]) == (V_DD, 0.05, [])
    assert [c["label"] for c in doc["children"]] == [
        default_label(1.0 * UM, 0.05), default_label(1.0 * UM, V_DD),
        default_label(0.5 * UM, 0.05), default_label(0.5 * UM, V_DD)]
    wanted = [LIN[1.0], SAT[1.0], LIN[0.5], SAT[0.5]]
    for child, vth in zip(doc["children"], wanted):
        assert child["vth"]["value"] == pytest.approx(vth, abs=1e-9)
    assert [t["L"] for t in doc["table"]] == pytest.approx([1.0 * UM, 0.5 * UM], rel=1e-12)  # L 내림차순
    for length_um in (1.0, 0.5):
        row = _entry(doc, length_um)
        assert row["vth_lin"] == pytest.approx(LIN[length_um], abs=1e-9)
        assert row["vth_sat"] == pytest.approx(SAT[length_um], abs=1e-9)
        assert row["dibl"] == pytest.approx(_dibl(LIN[length_um], SAT[length_um]), abs=1e-6)
        assert row["labels"] == {"lin": default_label(length_um * UM, 0.05), "sat": default_label(length_um * UM, V_DD)}
    # 2 µm 행이 없으면 L_max가 기준이다
    assert doc["l_ref"] == pytest.approx(1.0 * UM, rel=1e-12)
    assert _entry(doc, 1.0)["dvth_lin"] == 0.0
    assert _entry(doc, 0.5)["dvth_lin"] == pytest.approx(LIN[0.5] - LIN[1.0], abs=1e-9)


def test_ion_ioff_come_from_the_saturation_child(base_doc):
    for length_um in (1.0, 0.5):
        row = _entry(base_doc, length_um)
        ion, ioff = _ion(length_um, SAT[length_um]), _ion(length_um, SAT[length_um], 0.0)
        assert row["ion"] == pytest.approx(ion, rel=1e-9)
        assert row["ioff"] == pytest.approx(ioff, rel=1e-9)
        assert row["ratio"] == pytest.approx(ion / ioff, rel=1e-9)
        assert (row["ioff_below_floor"], row["ratio_is_lower_bound"]) == (False, False)
    sat_child = next(c for c in base_doc["children"] if c["label"] == default_label(0.5 * UM, V_DD))
    lin_child = next(c for c in base_doc["children"] if c["label"] == default_label(0.5 * UM, 0.05))
    assert "on_off" in sat_child and "on_off" not in lin_child  # Ion·Ioff는 V_d = V_DD 행만


def test_ioff_below_floor_is_an_upper_bound(tmp_path):
    rows = _rows(LIN, SAT)
    rows[1]["floor"] = 1e-9  # L 1 µm sat: Ioff(5.6e-10 A/cm) < 1000 I_floor = 1e-6
    doc = extract_batch(make_batch(tmp_path, rows))
    row = _entry(doc, 1.0)
    assert row["ioff_below_floor"] is True and row["ratio_is_lower_bound"] is True
    assert row["ioff"] == pytest.approx(1e-6, rel=1e-12)
    assert row["ratio"] == pytest.approx(_ion(1.0, SAT[1.0]) / 1e-6, rel=1e-9)
    assert _entry(doc, 0.5)["ioff_below_floor"] is False


def test_saturation_child_has_no_linear_sweep_but_still_gives_vth_and_dibl(base_batch, base_doc):
    label = default_label(1.0 * UM, V_DD)
    extract = json.loads((base_batch / label / "extract.json").read_text(encoding="utf-8"))
    assert extract["linear_sweep"] is None  # B31: drain 0.05 V 스윕이 없다
    row = next(c for c in base_doc["children"] if c["label"] == label)
    assert row["vth"]["value"] == pytest.approx(SAT[1.0], abs=1e-9)
    assert row["v_d"] == V_DD
    entry = _entry(base_doc, 1.0)
    assert entry["vth_sat"] is not None and entry["dibl"] is not None


def test_reference_length_is_two_um_when_present(tmp_path):
    lin = {3.0: 0.62, 2.0: 0.60, 1.0: 0.55, 0.5: 0.45}
    sat = {3.0: 0.61, 2.0: 0.59, 1.0: 0.50, 0.5: 0.35}
    doc = extract_batch(make_batch(tmp_path / "all", _rows(lin, sat)))
    assert doc["l_ref"] == pytest.approx(2e-4, rel=1e-12)
    assert _entry(doc, 2.0)["dvth_lin"] == 0.0
    assert _entry(doc, 3.0)["dvth_lin"] == pytest.approx(lin[3.0] - lin[2.0], abs=1e-9)
    short = {k: v for k, v in lin.items() if k != 3.0}
    doc2 = extract_batch(make_batch(tmp_path / "no3", _rows(short, {k: sat[k] for k in short})))
    assert doc2["l_ref"] == pytest.approx(2e-4, rel=1e-12)
    for length_um in short:  # 3 µm 행이 더해져도 L ≤ 2 µm 행의 dvth_lin이 같다
        assert _entry(doc, length_um)["dvth_lin"] == _entry(doc2, length_um)["dvth_lin"]
    assert _entry(doc2, 0.5)["dvth_lin"] == pytest.approx(lin[0.5] - lin[2.0], abs=1e-9)


def test_failed_child_is_a_row_error_and_a_table_error(tmp_path):
    bad = default_label(0.5 * UM, V_DD)
    doc = extract_batch(make_batch(tmp_path, _rows(LIN, SAT), failed=(bad,)))
    row = next(c for c in doc["children"] if c["label"] == bad)
    assert row["vth"]["error"] == "자식 실행 실패(status failed)"  # batch.json의 자유 문구(reason)는 옮기지 않는다
    assert row["L"] == pytest.approx(0.5 * UM, rel=1e-12)  # 실패 자식의 L은 run.json에서 읽는다
    assert any(e.startswith(f"{bad}: ") for e in doc["errors"])
    short = _entry(doc, 0.5)
    assert short["vth_lin"] == pytest.approx(LIN[0.5], abs=1e-9)
    assert (short["vth_sat"], short["dibl"], short["ion"]) == (None, None, None)
    assert _entry(doc, 1.0)["dibl"] == pytest.approx(_dibl(LIN[1.0], SAT[1.0]), abs=1e-6)  # 다른 자식은 그대로


def test_failed_reference_child_keeps_l_ref_and_nulls_dvth(tmp_path):
    """F2 재현 꼴: 실패한 2 µm lin 자식 + 성공한 0.35 µm 두 V_d. 짧은 소자가 기준으로 승격되면 안 된다(E-10)."""
    lin, sat = 0.896, 0.856
    rows = [{"L": 2.0 * UM, "v_d": 0.05, "vth": 0.9},
            {"L": 0.35 * UM, "v_d": 0.05, "vth": lin}, {"L": 0.35 * UM, "v_d": V_DD, "vth": sat}]
    reference = default_label(2.0 * UM, 0.05)
    doc = extract_batch(make_batch(tmp_path, rows, failed=(reference,)))
    assert doc["l_ref"] == pytest.approx(2e-4, rel=1e-12)
    ref_row = next(c for c in doc["children"] if c["label"] == reference)
    assert (ref_row["vth"], ref_row["v_d"]) == ({"error": "자식 실행 실패(status failed)"}, None)
    assert _entry(doc, 2.0)["vth_lin"] is None and _entry(doc, 2.0)["dvth_lin"] is None
    short = _entry(doc, 0.35)
    assert short["dvth_lin"] is None  # 기준 V_th가 없으므로 0 V가 아니라 null
    assert short["vth_lin"] == pytest.approx(lin, abs=1e-9) and short["vth_sat"] == pytest.approx(sat, abs=1e-9)
    assert short["dibl"] == pytest.approx(_dibl(lin, sat), abs=1e-6)
    assert short["ion"] == pytest.approx(_ion(0.35, sat), rel=1e-9)
    assert f"{reference}: vth: 자식 실행 실패(status failed)" in doc["errors"]
    assert any("기준 길이 자식 실패" in e and "dvth_lin" in e for e in doc["errors"])
    assert str(tmp_path) not in json.dumps(doc, ensure_ascii=False)
    # 배치 카드는 이 표에서 예외 없이 판정 못 함 또는 해당 없음이다
    batch = tmp_path / "synth-batch"
    write_batch_extraction(batch)
    assert [card.passed is not True for card in run_cards_batch(batch)] == [True, True, True]


def test_ok_reference_child_without_vth_is_not_reported_as_failed(tmp_path):
    """모든 자식이 ok인 배치에서 2 µm lin 자식의 전류가 I_crit을 지나지 않아 V_th가 없을 뿐이면 '자식 실패'를 기록하지 않는다."""
    lin, sat = 0.896, 0.856
    rows = [{"L": 2.0 * UM, "v_d": 0.05, "vth": 9.0}, {"L": 2.0 * UM, "v_d": V_DD, "vth": 0.9},
            {"L": 0.35 * UM, "v_d": 0.05, "vth": lin}, {"L": 0.35 * UM, "v_d": V_DD, "vth": sat}]
    reference = default_label(2.0 * UM, 0.05)
    batch = make_batch(tmp_path, rows)
    assert load_batch_meta(batch)["status"] == "ok"
    doc = extract_batch(batch)
    assert doc["l_ref"] == pytest.approx(2e-4, rel=1e-12)
    assert _entry(doc, 2.0)["vth_lin"] is None and _entry(doc, 0.35)["dvth_lin"] is None
    # 정상 자식의 V_th 없음은 행 오류 하나일 뿐이다(기준 길이 자식 실패 문구는 실패한 자식에게만 쓴다)
    assert doc["errors"] == [f"{reference}: vth: {next(c for c in doc['children'] if c['label'] == reference)['vth']['error']}"]


def _set_reason(batch, label: str, reason: str) -> None:
    meta = load_batch_meta(batch)
    next(c for c in meta["children"] if c["label"] == label)["reason"] = reason
    write_batch_meta(batch, meta)


def test_failure_reason_with_absolute_path_does_not_leak_into_batch_extract(tmp_path):
    bad = default_label(0.5 * UM, V_DD)
    gone = default_label(1.0 * UM, 0.05)  # run.json까지 없는 실패 자식
    written = []
    for name in ("root-a", "second-output-root"):
        root = tmp_path / name
        batch = make_batch(root, _rows(LIN, SAT), failed=(bad, gone))
        (batch / gone / "run.json").unlink()
        for label in (bad, gone):
            _set_reason(batch, label, f"ResultsError: {batch / label}: run.json이 없다")
        text = write_batch_extraction(batch).read_text(encoding="utf-8")
        assert str(root) not in text and root.as_posix() not in text and name not in text
        written.append(text.encode("utf-8"))
    assert written[0] == written[1]
    doc = json.loads(written[0])
    for label in (bad, gone):
        row = next(c for c in doc["children"] if c["label"] == label)
        assert row["vth"] == {"error": "자식 실행 실패(status failed)"}
        assert f"{label}: vth: 자식 실행 실패(status failed)" in doc["errors"]
    assert next(c for c in doc["children"] if c["label"] == gone)["L"] is None  # run.json이 없으면 L도 모른다
    assert len(doc["children"]) == 4  # 실패 자식도 행으로 남는다


DIODE = {"label": "pn-diode-1d.forward", "L": 1.0 * UM, "v_d": 0.0, "vth": 0.0, "device": {"kind": "diode"},
         "no_extract": True}


def test_non_mosfet_children_give_no_row_and_no_error(tmp_path, base_doc):
    doc = extract_batch(make_batch(tmp_path / "ok", [*_rows(LIN, SAT), DIODE]))
    assert doc == base_doc  # 정상 다이오드 자식은 행도, extract.json 없음 오류도 만들지 않는다
    failed = extract_batch(make_batch(tmp_path / "failed", [*_rows(LIN, SAT), DIODE], failed=(DIODE["label"],)))
    assert failed == base_doc  # 실패한 다이오드 자식도 MOSFET 표의 일이 아니다


def test_batch_without_a_mosfet_child_has_empty_children_and_a_reason(tmp_path):
    doc = extract_batch(make_batch(tmp_path, [DIODE]))
    assert (doc["children"], doc["table"], doc["v_dd"], doc["l_ref"]) == ([], [], None, None)
    assert doc["errors"] == ["MOSFET 자식이 없어 표를 만들 수 없다"]


def test_missing_extract_json_is_a_row_error(tmp_path):
    batch = make_batch(tmp_path, _rows(LIN, SAT))
    label = default_label(0.5 * UM, 0.05)
    (batch / label / "extract.json").unlink()
    doc = extract_batch(batch)
    row = next(c for c in doc["children"] if c["label"] == label)
    assert row["vth"] == {"error": "extract.json이 없다"}
    assert _entry(doc, 0.5)["vth_lin"] is None and _entry(doc, 0.5)["dibl"] is None
    assert doc["errors"][0] == f"{label}: vth: extract.json이 없다"
    assert len(doc["errors"]) == 2 and "값을 읽은 자식이 없다" in doc["errors"][1]
    # extract.json을 일부러 안 쓴 자식도 같다
    other = make_batch(tmp_path / "flag", [{**r, "no_extract": r["v_d"] == 0.05} for r in _rows(LIN, SAT)])
    assert len(extract_batch(other)["errors"]) == 4  # lin 자식 둘 각각 vth 오류와 L 행의 값 없음


def test_corrupt_extract_json_error_has_no_absolute_path(tmp_path):
    batch = make_batch(tmp_path, _rows(LIN, SAT))
    label = default_label(1.0 * UM, V_DD)
    (batch / label / "extract.json").write_text("{깨진", encoding="utf-8")
    row = next(c for c in extract_batch(batch)["children"] if c["label"] == label)
    assert "extract.json을 읽을 수 없다" in row["vth"]["error"]
    assert str(tmp_path) not in json.dumps(extract_batch(batch), ensure_ascii=False)


def test_two_saturation_voltages_leave_the_table_empty(tmp_path):
    rows = _rows(LIN, SAT) + [{"L": 1.0 * UM, "v_d": 1.0, "vth": 0.52}]
    doc = extract_batch(make_batch(tmp_path, rows))
    assert doc["table"] == [] and doc["v_dd"] is None and doc["l_ref"] is None
    assert len(doc["children"]) == 5
    assert any("V_DD가 둘 이상" in e for e in doc["errors"])


def test_no_saturation_child_leaves_the_table_empty(tmp_path):
    doc = extract_batch(make_batch(tmp_path, [r for r in _rows(LIN, SAT) if r["v_d"] == 0.05]))
    assert doc["table"] == [] and doc["v_dd"] is None
    assert any("V_DD 자식이 없어" in e for e in doc["errors"])


@pytest.mark.parametrize("sweeps", [{}, "two"])
def test_gate_sweep_count_other_than_one_is_a_row_error(tmp_path, sweeps):
    batch = make_batch(tmp_path, _rows(LIN, SAT))
    label = default_label(1.0 * UM, V_DD)
    path = batch / label / "extract.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    doc["sweeps"] = {"a": doc["sweeps"]["idvg"], "b": doc["sweeps"]["idvg"]} if sweeps == "two" else sweeps
    path.write_text(json.dumps(doc), encoding="utf-8")
    row = next(c for c in extract_batch(batch)["children"] if c["label"] == label)
    assert row["vth"]["error"].startswith("게이트 스윕이")
    assert row["v_d"] is None


def test_batch_extract_bytes_do_not_depend_on_place_or_repeat(tmp_path):
    batch = make_batch(tmp_path / "a", _rows(LIN, SAT), failed=(1,))
    first = write_batch_extraction(batch).read_bytes()
    assert write_batch_extraction(batch).read_bytes() == first
    copy = tmp_path / "elsewhere" / "synth-batch"
    shutil.copytree(batch, copy)
    assert write_batch_extraction(copy).read_bytes() == first
    assert not list(batch.glob("*.tmp"))
    assert json.loads(first)["kind"] == BATCH_EXTRACT_KIND


def test_mesh_half_children_are_not_table_rows_and_are_written(tmp_path):
    label = default_label(0.5 * UM, 0.05)
    batch = make_batch(tmp_path, _rows(LIN, SAT), mesh_half={label: {"vth": 0.4506}, 3: {"failed": True}})
    meta = load_batch_meta(batch)
    assert meta["mesh_check"] is True and meta["status"] == "failed"
    half = next(c for c in meta["children"] if c["label"] == label)["mesh_half"]
    assert half == {"path": f"{label}/mesh-half", "status": "ok", "reason": None}
    run = load_run(batch / label)
    assert [(c["label"], c["role"]) for c in run.meta["children"]] == [("mesh-half", "mesh-half")]
    extract = json.loads((batch / label / "mesh-half" / "extract.json").read_text(encoding="utf-8"))
    assert extract["sweeps"]["idvg"]["vth"]["value"] == pytest.approx(0.4506, abs=1e-9)
    assert (batch / default_label(0.5 * UM, V_DD) / "mesh-half.error.txt").is_file()
    assert len(extract_batch(batch)["children"]) == 4


def test_synthetic_child_fields_can_be_overridden(tmp_path):
    seg = [{"from": 0.0, "to": 0.6, "step": 0.05}, {"from": 0.6, "to": 2.0, "step": 0.1}]
    rows = [{"L": 1.0 * UM, "v_d": 0.05, "vth": 0.5, "device": {"t_ox": 2e-6}, "sweep": {"segments": seg}}]
    batch = make_batch(tmp_path, rows)
    meta = load_run(batch / default_label(1.0 * UM, 0.05)).meta
    assert meta["device"]["t_ox"] == 2e-6 and meta["device"]["C_ox"] == pytest.approx(3.4515e-13 / 2e-6)
    assert next(c for c in meta["structure"]["contacts"] if c["name"] == "gate")["y"] == -2e-6
    assert meta["sweeps"][0]["segments"] == seg and meta["sweeps"][0]["step"] is None
    edit_run_json(batch / default_label(1.0 * UM, 0.05), lambda doc: doc["device"].update(t_ox=3e-6))
    assert load_run(batch / default_label(1.0 * UM, 0.05)).meta["device"]["t_ox"] == 3e-6


def test_batch_meta_roundtrip_and_rejections(tmp_path):
    doc = {"schema_version": 1, "kind": BATCH_KIND, "batch_version": 1, "name": "b", "children": []}
    write_batch_meta(tmp_path, doc)
    assert load_batch_meta(tmp_path) == doc
    assert not list(tmp_path.glob("*.tmp"))
    for bad, text in (("kind", {**doc, "kind": "opentcad.run"}), ("version", {**doc, "schema_version": 2}),
                      ("children", {**doc, "children": {}}), ("object", [1])):
        (tmp_path / "batch.json").write_text(json.dumps(text), encoding="utf-8")
        with pytest.raises(ResultsError):
            load_batch_meta(tmp_path)
    (tmp_path / "batch.json").write_text("{깨진", encoding="utf-8")
    with pytest.raises(ResultsError):
        load_batch_meta(tmp_path)
    (tmp_path / "batch.json").unlink()
    with pytest.raises(ResultsError, match="batch.json이 없다"):
        load_batch_meta(tmp_path)


_DIODE_RANGES = {"ii_diode_range": (0.0, 0.6), "dg_diode_range": (0.3, 0.6)}


@pytest.fixture(scope="module")
def comparison_doc(tmp_path_factory):
    from opentcad.results import write_comparison_extraction

    batch = make_comparison_batch(tmp_path_factory.mktemp("compare"))
    path = write_comparison_extraction(batch, **_DIODE_RANGES)
    data = path.read_bytes()
    assert path.name == "batch-extract.json"
    assert write_comparison_extraction(batch, **_DIODE_RANGES).read_bytes() == data
    assert not list(batch.glob("*.tmp"))
    return json.loads(data)


@pytest.mark.parametrize(("case", "quantity", "off", "on", "delta", "unit", "points"), [
    ("vs", "ion_rel", 8.0, 6.0, -0.25, "1", [2]),
    ("vs-lin", "id_lin_rel", 8.0, 9.0, 0.125, "1", [2]),
    ("bgn", "i_fwd_rel", 32.0, 48.0, 0.5, "1", [5]),
    ("fd", "vbi_shift", 1.0, 1.1875, 0.1875, "V", [0]),
    ("fd", "psi_p_neutral", 0.125, 0.25, 0.125, "V", [0]),
    ("ii", "ib_rel", 1.0, 2.0, 0.125, "1", [2]),
    ("ii", "id_rel", 8.0, 10.0, 0.25, "1", [2]),
    ("ii-diode", "diode_max_rel", 4.0, 5.0, 0.25, "1", [2, 3, 4, 5, 6]),
    ("dg", "vth_shift", 0.75, 0.875, 0.125, "V", None),
    ("dg", "n_interface_ratio", 8.0, 4.0, 0.5, "1", [251]),
    ("dg-diode", "diode_max_rel", 32.0, 28.0, 0.125, "1", [3, 4, 5, 6]),
])
def test_comparison_quantities(comparison_doc, case, quantity, off, on, delta, unit, points):
    assert set(comparison_doc) == {"kind", "comparisons"}
    assert comparison_doc["kind"] == "model_compare"
    assert len(comparison_doc["comparisons"]) == 11
    (row,) = [r for r in comparison_doc["comparisons"] if r["off"] == f"{case}-off" and r["quantity"] == quantity]
    assert row["on"] == f"{case}-on" and row["model"]
    assert row["invariant"] is (case in {"vs-lin", "ii-diode", "dg-diode"})
    assert row["unit"] == unit and row["reason"] is None
    assert (row["off_value"], row["on_value"], row["delta"]) == pytest.approx((off, on, delta), abs=1e-12)
    assert row["points"] == ({"off": points, "on": points} if points is not None
                             else {"off": [75, 76], "on": [88, 89]})


def test_comparison_failed_child_keeps_other_pair(tmp_path):
    from opentcad.results import extract_comparisons

    batch = make_comparison_batch(tmp_path, ("fd", "bgn"), failed=("fd-on",))
    rows = extract_comparisons(batch)["comparisons"]
    assert [r["quantity"] for r in rows] == ["vbi_shift", "psi_p_neutral", "i_fwd_rel"]
    for row in rows[:2]:
        assert (row["off_value"], row["on_value"], row["delta"], row["points"]) == (None, None, None, None)
        assert row["reason"] == "fd-on: 자식 실행 실패(status failed)"
    assert rows[2]["delta"] == 0.5 and rows[2]["reason"] is None


def test_comparison_missing_bias_point_is_not_a_zero_delta(tmp_path):
    from opentcad.results import extract_comparisons

    batch = make_comparison_batch(tmp_path, ("bgn",))
    child = batch / "bgn-on"
    iv = child / "forward.iv.csv"
    lines = iv.read_text(encoding="utf-8").splitlines()
    iv.write_text("\n".join(line for line in lines if not line.startswith("5,")) + "\n", encoding="utf-8")
    edit_run_json(child, lambda doc: doc["sweeps"][0].update(n_converged=8))
    (row,) = extract_comparisons(batch)["comparisons"]
    assert (row["off_value"], row["on_value"], row["delta"], row["points"]) == (None, None, None, None)
    assert "점이 없다" in row["reason"] and "0.5 V" in row["reason"]


def test_comparison_rejects_stale_field_bias_and_missing_field(tmp_path, monkeypatch):
    from opentcad.results import extract_comparisons

    batch = make_comparison_batch(tmp_path, ("dg",))
    original = Run.fields

    def stale_field(run, sweep, point):
        fields = original(run, sweep, point)
        if run.path.name == "dg-on":
            fields.meta["bias"]["body"] = 0.1
        return fields

    monkeypatch.setattr(Run, "fields", stale_field)
    vth, n = extract_comparisons(batch)["comparisons"]
    assert vth["delta"] == pytest.approx(0.125)
    assert n["delta"] is None and "필드 바이어스" in n["reason"]
    (batch / "dg-on" / "fields" / "idvg" / "0251.npz").unlink()
    vth, n = extract_comparisons(batch)["comparisons"]
    assert vth["delta"] == pytest.approx(0.125)
    assert n["delta"] is None and "필드 파일이 없다" in n["reason"]
    assert str(tmp_path) not in n["reason"]


def test_comparison_diode_range_must_come_from_caller_and_cover_grid(tmp_path):
    from opentcad.results import extract_comparisons

    batch = make_comparison_batch(tmp_path, ("ii-diode",))
    (missing_range,) = extract_comparisons(batch)["comparisons"]
    assert missing_range["delta"] is None and "범위" in missing_range["reason"]
    (noise,) = extract_comparisons(batch, ii_diode_range=(0.0, 0.1))["comparisons"]
    assert noise["delta"] is None and "잡음" in noise["reason"]
    for side in ("off", "on"):
        child = batch / f"ii-diode-{side}"
        iv = child / "forward.iv.csv"
        lines = iv.read_text(encoding="utf-8").splitlines()
        iv.write_text("\n".join(line for line in lines if not line.startswith("3,")) + "\n", encoding="utf-8")
        edit_run_json(child, lambda doc: doc["sweeps"][0].update(n_converged=8))
    (missing_point,) = extract_comparisons(batch, **_DIODE_RANGES)["comparisons"]
    assert missing_point["delta"] is None and "0.3 V" in missing_point["reason"]


def test_comparison_malformed_declaration_does_not_look_successful(tmp_path):
    from opentcad.results import extract_comparisons

    batch = make_comparison_batch(tmp_path, ("bgn",))
    meta = load_batch_meta(batch)
    meta["compare"][0]["invariant"] = "false"
    write_batch_meta(batch, meta)
    with pytest.raises(ResultsError, match=r"compare\.0"):
        extract_comparisons(batch)


def test_comparison_fulljac_rows_use_the_philips_quantities(tmp_path):
    """B-19: fulljac 항목은 philips와 같은 양(ion_rel, id_lin_rel)과 같은 조회 규칙을 쓴다."""
    from opentcad.results import extract_comparisons, load_batch_meta, write_batch_meta

    fulljac = "velocity_saturation.philips_fulljac"
    batch = make_comparison_batch(tmp_path, ("vs", "vs-lin"))
    meta = load_batch_meta(batch)
    for entry in meta["compare"]:
        entry["model"] = fulljac
    write_batch_meta(batch, meta)
    rows = extract_comparisons(batch)["comparisons"]
    assert [(r["model"], r["quantity"], r["invariant"], r["delta"], r["reason"]) for r in rows] == [
        (fulljac, "ion_rel", False, -0.25, None),
        (fulljac, "id_lin_rel", True, 0.125, None),
    ]



# --- 폭 비교(width_compare) -------------------------------------------------------------

W3D_LABEL, W2D_LABEL = "m3d.lin", "m2d.lin"
WIDTH = 0.2e-4  # 3D 자식 device.W [cm]
VTH_3D, VTH_2D = 0.81, 0.809  # 정전류법 V_th [V]
SS_3D, SS_2D = 81.0, 80.0  # SS [mV/dec]


def _width_rows(**over) -> list[dict]:
    """3D·2D 자식 한 쌍. 합성 곡선은 I_crit(L, W = 1)에서 쓰므로 3D 자식(I_crit(L, W))의 V_th가 VTH_3D가 되게
    쓴 값을 S·log10(W)만큼 옮긴다: I_crit·10^((V_g − v)/S) = W·I_crit ⇒ V_g = v + S·log10(W)."""
    shift = SS_3D * 1e-3 * math.log10(WIDTH)
    grid = {"step": 0.01}  # SS 구간에 5점 이상이 들게 10 mV 격자
    three = {"label": W3D_LABEL, "L": 1.0 * UM, "v_d": 0.05, "vth": VTH_3D - shift, "ss_mv": SS_3D,
             "device": {"W": WIDTH}, "sweep": grid}
    two = {"label": W2D_LABEL, "L": 1.0 * UM, "v_d": 0.05, "vth": VTH_2D, "ss_mv": SS_2D, "sweep": grid}
    for key, value in over.items():
        (three if key.startswith("three_") else two)[key.split("_", 1)[1]] = value
    return [three, two]


def _width_batch(tmp_path, rows=None, *, failed=(), pairs=None):
    batch = make_batch(tmp_path, rows or _width_rows(), failed=failed)
    meta = load_batch_meta(batch)
    meta["width_compare"] = pairs if pairs is not None else [{"3d": W3D_LABEL, "2d": W2D_LABEL}]
    write_batch_meta(batch, meta)
    return batch


def test_width_extraction_values(tmp_path):
    from opentcad.results.batch import WIDTH_COMPARE_KIND, extract_width

    batch = _width_batch(tmp_path)
    doc = extract_width(batch)
    assert (doc["schema_version"], doc["kind"], WIDTH_COMPARE_KIND) == (1, "width_compare", "width_compare")
    (pair,) = doc["pairs"]
    assert list(pair) == ["3d", "2d", "sweep", "v_d", "width", "vth_3d", "vth_2d", "dvth", "ss_3d", "ss_2d", "ss_rel",
                          "points", "reason"]
    assert (pair["3d"], pair["2d"], pair["sweep"], pair["v_d"], pair["width"]) == (W3D_LABEL, W2D_LABEL, "idvg", 0.05, WIDTH)
    assert pair["vth_3d"] == pytest.approx(VTH_3D, abs=1e-9)
    assert pair["vth_2d"] == pytest.approx(VTH_2D, abs=1e-9)
    assert pair["dvth"] == pytest.approx(VTH_3D - VTH_2D, abs=1e-9)
    assert pair["ss_3d"] == pytest.approx(SS_3D, rel=1e-6) and pair["ss_2d"] == pytest.approx(SS_2D, rel=1e-6)
    assert pair["ss_rel"] == pytest.approx(SS_3D / SS_2D - 1.0, rel=1e-5)
    for side, label in (("3d", W3D_LABEL), ("2d", W2D_LABEL)):
        written = json.loads((batch / label / "extract.json").read_text(encoding="utf-8"))
        assert pair["points"][side] == written["sweeps"]["idvg"]["vth"]["points"]
        assert len(pair["points"][side]) == 2
    assert pair["reason"] is None


def test_width_extraction_file_is_atomic_and_location_free(tmp_path):
    from opentcad.results.batch import extract_width, write_width_extraction

    first = _width_batch(tmp_path / "a")
    path = write_width_extraction(first)
    assert path == first / "batch-extract.json" and not (first / "batch-extract.json.tmp").exists()
    assert json.loads(path.read_text(encoding="utf-8")) == extract_width(first)
    text = path.read_text(encoding="utf-8")
    assert str(tmp_path) not in text and tmp_path.as_posix() not in text
    # 다른 폴더의 같은 입력이면 바이트가 같다(E-4)
    second = tmp_path / "b" / "moved"
    shutil.copytree(first, second)
    (second / "batch-extract.json").unlink()
    assert write_width_extraction(second).read_bytes() == path.read_bytes()


@pytest.mark.parametrize(("failed", "rows", "null", "kept", "reason"), [
    ((W2D_LABEL,), None, ("vth_2d", "ss_2d", "dvth", "ss_rel"), ("vth_3d", "ss_3d", "width"),
     f"2d {W2D_LABEL}: 자식 실행 실패(status failed)"),
    ((), _width_rows(two_no_extract=True), ("vth_2d", "dvth", "ss_rel"), ("vth_3d", "width"),
     f"2d {W2D_LABEL}: extract.json이 없다"),
    ((), _width_rows(three_vth=9.0), ("vth_3d", "dvth"), ("vth_2d", "ss_2d", "width"), f"3d {W3D_LABEL}: vth: "),
    ((), _width_rows(two_v_d=0.1), ("dvth", "ss_rel"), ("vth_3d", "vth_2d", "width"), "두 자식의 V_d가 다르다"),
])
def test_width_extraction_null_with_reason(tmp_path, failed, rows, null, kept, reason):
    from opentcad.results.batch import extract_width

    (pair,) = extract_width(_width_batch(tmp_path, rows, failed=failed))["pairs"]
    assert all(pair[key] is None for key in null), pair
    assert all(pair[key] is not None for key in kept), pair
    assert reason in pair["reason"]
    assert str(tmp_path) not in pair["reason"]


def test_width_extraction_missing_width_keeps_vth(tmp_path):
    from opentcad.results.batch import extract_width

    batch = _width_batch(tmp_path)
    edit_run_json(batch / W3D_LABEL, lambda doc: doc["device"].pop("W"))
    (pair,) = extract_width(batch)["pairs"]
    assert pair["width"] is None and pair["dvth"] is not None
    assert pair["reason"] == f"3d {W3D_LABEL}: run.json device.W가 양의 유한한 수가 아니다"


def test_width_extraction_unknown_label_and_bad_list(tmp_path):
    from opentcad.results.batch import extract_width

    batch = _width_batch(tmp_path, pairs=[{"3d": "nothere", "2d": W2D_LABEL}])
    (pair,) = extract_width(batch)["pairs"]
    assert (pair["vth_3d"], pair["width"], pair["dvth"]) == (None, None, None)
    assert pair["vth_2d"] == pytest.approx(VTH_2D, abs=1e-9)
    assert pair["reason"].startswith("3d nothere: batch.json에 자식이 없다")
    for bad in ([], [{"3d": W3D_LABEL}], "x"):
        meta = load_batch_meta(batch)
        meta["width_compare"] = bad
        write_batch_meta(batch, meta)
        with pytest.raises(ResultsError, match="width_compare"):
            extract_width(batch)
    meta = load_batch_meta(batch)
    del meta["width_compare"]
    write_batch_meta(batch, meta)
    with pytest.raises(ResultsError, match="width_compare"):
        extract_width(batch)


# --- 나노(nano, 6단계) --------------------------------------------------------------------


def test_nano_extraction_values_follow_section_0_8(tmp_path):
    from _nano_synth import (
        LONG, LONG_INPUT, PROFILE_DG, PROFILE_OFF, SHORT_INPUT, SHORT_L, SHORTS, V_DD as NANO_V_DD, V_LIN, W_EFF, YS,
        drain_current, make_nano_batch,
    )

    from opentcad.results.batch import NANO_KIND, extract_nano, write_nano_extraction

    batch = make_nano_batch(tmp_path)
    path = write_nano_extraction(batch)
    doc = json.loads(path.read_text(encoding="utf-8"))
    assert doc == extract_nano(batch)
    assert (doc["schema_version"], doc["kind"]) == (1, NANO_KIND)
    long, short = doc["nano"]["long"], doc["nano"]["short"]
    assert (long["off"]["label"], long["dg"]["label"], long["reason"]) == (LONG["off"], LONG["dg"], None)
    assert long["dvth"] == pytest.approx(LONG_INPUT["dg"]["vth"] - LONG_INPUT["off"]["vth"], rel=1e-9)
    interface = long["interface"]
    assert interface["n_ratio"] == pytest.approx(PROFILE_DG[0] / PROFILE_OFF[0])
    assert interface["dg"]["profile"]["depth_nm"] == pytest.approx(list((YS - YS[0]) * 1e7))
    assert [row["structure"] for row in short] == [s for s, _, _ in SHORTS]
    lin, sat = SHORT_INPUT["lin"], SHORT_INPUT["sat"]
    for row in short:
        assert row["reason"] is None and row["v_dd"] == NANO_V_DD and row["lin"]["W"] == pytest.approx(W_EFF)
        assert row["lin"]["i_crit"] == pytest.approx(1e-7 * W_EFF / SHORT_L)  # §0.8 I_crit = 1e-7 A × W_eff/L
        assert row["dibl"] == pytest.approx((lin["vth"] - sat["vth"]) / (NANO_V_DD - V_LIN) * 1000.0, rel=1e-9)
        assert row["ion"] == pytest.approx(drain_current(NANO_V_DD, length=SHORT_L, **sat), rel=1e-9)
        assert row["ioff"] == pytest.approx(drain_current(0.0, length=SHORT_L, **sat), rel=1e-9)
        assert row["ratio_is_lower_bound"] is False


def test_nano_extraction_marks_ioff_below_floor_and_failed_children(tmp_path):
    from _nano_synth import SHORT_INPUT, SHORT_L, V_DD as NANO_V_DD, drain_current, make_nano_batch

    from opentcad.results.batch import extract_nano

    floor = 1e-16  # 1000 I_floor = 1e-13 A > Ioff
    ioff = drain_current(0.0, length=SHORT_L, **SHORT_INPUT["sat"])
    assert ioff < 1000.0 * floor
    batch = make_nano_batch(tmp_path, floor=floor, failed=("gaa-L1000-dg.lin",))
    doc = extract_nano(batch)["nano"]
    row = doc["short"][0]
    assert row["ioff_below_floor"] is True and row["ratio_is_lower_bound"] is True
    assert row["ioff"] == pytest.approx(1000.0 * floor)
    assert row["ratio"] == pytest.approx(drain_current(NANO_V_DD, length=SHORT_L, **SHORT_INPUT["sat"]) / (1000.0 * floor))
    long = doc["long"]
    assert long["dvth"] is None and long["dg"]["vth"] is None and long["off"]["vth"] is not None
    assert long["reason"] == "dg gaa-L1000-dg.lin: 자식 실행 실패(status failed)"
    assert long["interface"]["n_ratio"] is None and "실패" in long["interface"]["reason"]
    assert str(tmp_path) not in json.dumps(doc, ensure_ascii=False)


def test_nano_extraction_rejects_missing_or_malformed_block(tmp_path):
    from _nano_synth import make_nano_batch

    from opentcad.results.batch import extract_nano

    batch = make_nano_batch(tmp_path)
    for bad in (None, {}, {"long": None, "short": []}, {"long": {"off": "x"}}, {"short": [{"lin": "x"}]}, "x"):
        meta = load_batch_meta(batch)
        meta["nano"] = bad
        write_batch_meta(batch, meta)
        with pytest.raises(ResultsError, match="nano"):
            extract_nano(batch)


@pytest.mark.parametrize("gate_region", [None, "nope"], ids=["missing", "not-in-mesh"])
def test_comparison_interface_ratio_without_usable_gate_region_is_a_row_reason(tmp_path, gate_region):
    from opentcad.results import extract_comparisons

    batch = make_comparison_batch(tmp_path, ("dg",))
    edit_run_json(batch / "dg-on", lambda doc: doc["device"].pop("gate_region") if gate_region is None
                  else doc["device"].update(gate_region=gate_region))
    vth, n = extract_comparisons(batch)["comparisons"]
    assert vth["delta"] == pytest.approx(0.125) and vth["reason"] is None
    assert n["delta"] is None and n["reason"] == f"run.json device.gate_region이 없거나 메쉬에 없다({gate_region})"
