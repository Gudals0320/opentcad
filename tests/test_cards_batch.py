"""배치 카드 S4-1…S4-3과 같은 소자 계열 전제 Q1…Q4 시험(합성 배치 폴더, devsim 없음). 계획 E-12.

카드는 batch-extract.json, 자식 run.json, 자식 mesh-half/extract.json만 읽으므로 경계 사례는 그 파일의 값을 직접 쓴다.
기본 합성 배치는 L ∈ {2, 1, 0.5, 0.35, 0.25} µm, V_d = 0.05·1.5 V, 가장 짧은 L 두 자식에 mesh-half가 붙는다.
"""

from __future__ import annotations

import ast
import json
import shutil
from pathlib import Path

import pytest
from _batch_synth import V_DD, default_label, edit_run_json, make_batch

from opentcad.results import load_batch_meta, write_batch_extraction, write_batch_meta
from opentcad.verify import run_cards_batch, write_verify_batch
from opentcad.verify.analytic import liu_inputs, liu_reference

UM = 1e-4
V_LIN = 0.05
STEP = V_DD - V_LIN
LIN = {2.0: 0.900, 1.0: 0.895, 0.5: 0.880, 0.35: 0.840, 0.25: 0.780}
SAT = {2.0: 0.890, 1.0: 0.870, 0.5: 0.800, 0.35: 0.700, 0.25: 0.580}
LIN_LABEL = default_label(0.25 * UM, V_LIN)
SAT_LABEL = default_label(0.25 * UM, V_DD)


def _label(length_um: float, v_d: float) -> str:
    return default_label(length_um * UM, v_d)


def _dibl(lin: float, sat: float) -> float:
    return (lin - sat) / STEP * 1000.0


def _build(tmp: Path, lin: dict | None = None, sat: dict | None = None) -> Path:
    """lin·sat는 L [µm] -> V_th [V]. 가장 짧은 L(0.25 µm) 두 자식에 mesh-half가 붙는다."""
    lin, sat = lin or LIN, sat or SAT
    rows = [{"L": length * UM, "v_d": v_d, "vth": (lin if v_d == V_LIN else sat)[length]}
            for length in lin for v_d in (V_LIN, V_DD)]
    batch = make_batch(tmp, rows, mesh_half={LIN_LABEL: {}, SAT_LABEL: {}})
    write_batch_extraction(batch)
    return batch


def _light_copy(source: Path, target: Path) -> Path:
    """카드가 읽지 않는 큰 파일(mesh.npz·iv.csv)은 빼고 복사한다. mesh-half 폴더는 `load_run`이 읽으므로 통째로 둔다."""

    def ignore(directory: str, names: list[str]) -> list[str]:
        if "mesh-half" in Path(directory).parts:
            return []
        return [name for name in names if name.endswith((".npz", ".csv", ".yaml"))]

    return Path(shutil.copytree(source, target, ignore=ignore))


@pytest.fixture(scope="module")
def _base(tmp_path_factory) -> Path:
    return _build(tmp_path_factory.mktemp("base"))


@pytest.fixture(scope="module")
def _wide(tmp_path_factory) -> Path:
    """기본 배치에 L = 3 µm 행을 더한 배치(읽기 전용)."""
    return _build(tmp_path_factory.mktemp("wide"), {3.0: 0.91, **LIN}, {3.0: 0.90, **SAT})


@pytest.fixture
def batch(_base, tmp_path) -> Path:
    """기본 합성 배치의 복사본(시험이 값을 고쳐도 된다)."""
    return _light_copy(_base, tmp_path / "batch")


def _drop(path: Path, *labels: str) -> None:
    """자식을 빼고(batch.json·폴더) batch-extract.json을 다시 만든다."""
    meta = load_batch_meta(path)
    meta["children"] = [c for c in meta["children"] if c["label"] not in labels]
    write_batch_meta(path, meta)
    for label in labels:
        shutil.rmtree(path / label)
    write_batch_extraction(path)


def _edit_batch_child(path: Path, label: str, **fields) -> None:
    meta = load_batch_meta(path)
    next(c for c in meta["children"] if c["label"] == label).update(fields)
    write_batch_meta(path, meta)


def _unregister_half(path: Path, *labels: str) -> None:
    """자식 run.json의 children에서 mesh-half 등록을 뺀다(반분 실행이 없는 배치)."""
    for label in labels:
        edit_run_json(path / label, lambda doc: doc.update(children=[]))


def _cards(path: Path) -> dict:
    return {card.id: card for card in run_cards_batch(path)}


def _edit_extract(path: Path, mutate) -> None:
    target = path / "batch-extract.json"
    doc = json.loads(target.read_text(encoding="utf-8"))
    mutate(doc)
    target.write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8")


def _set_table(path: Path, values: dict[float, dict]) -> None:
    """batch-extract.json table의 L [µm] 행 값을 직접 쓴다."""

    def mutate(doc: dict) -> None:
        for length_um, fields in values.items():
            entry = next(e for e in doc["table"] if abs(e["L"] - length_um * UM) < 1e-12)
            entry.update(fields)

    _edit_extract(path, mutate)


def _set_vth(path: Path, values: dict[float, tuple[float, float]]) -> None:
    """L [µm] -> (V_th lin, V_th sat). dvth_lin·dibl도 같이 맞춘다(기준은 2 µm 행의 vth_lin)."""

    def mutate(doc: dict) -> None:
        ref = next(e for e in doc["table"] if abs(e["L"] - 2.0 * UM) < 1e-12)["vth_lin"]
        for length_um, (lin, sat) in values.items():
            entry = next(e for e in doc["table"] if abs(e["L"] - length_um * UM) < 1e-12)
            entry.update(vth_lin=lin, vth_sat=sat, dvth_lin=lin - ref, dibl=_dibl(lin, sat))

    _edit_extract(path, mutate)


def _set_half(path: Path, label: str, vth: float) -> None:
    target = path / label / "mesh-half" / "extract.json"
    doc = json.loads(target.read_text(encoding="utf-8"))
    doc["sweeps"]["idvg"]["vth"]["value"] = vth
    target.write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8")


def _assert_na(cards: dict, *needles: str, ids=("S4-1", "S4-2", "S4-3")) -> None:
    for card_id in ids:
        card = cards[card_id]
        assert card.passed is None and card.value is None, (card_id, card)
        for needle in needles:
            assert needle in card.details["reason"], (card_id, needle, card.details["reason"])


def _assert_unjudged(card, *needles: str) -> None:
    assert card.passed is False and card.value is None, card
    for needle in needles:
        assert needle in card.details["reason"], (needle, card.details["reason"])


# 통과 · 형식 ---------------------------------------------------------------------------------


def test_pass_happy(batch):
    cards = _cards(batch)
    assert list(cards) == ["S4-1", "S4-2", "S4-3"]
    s1, s2, s3 = cards["S4-1"], cards["S4-2"], cards["S4-3"]
    assert (s1.passed, s2.passed, s3.passed) == (True, True, True)
    assert (s1.limit, s1.unit, s2.limit, s2.unit) == (2.0, "mV(최소 감소)", 2.0, "mV/V(최소 증가)")
    assert (s3.limit, s3.unit) == (1.0, "허용 대비")
    assert s1.value == pytest.approx(40.0, abs=1e-6)  # 0.5→0.35 µm 40 mV, 0.35→0.25 µm 60 mV
    assert s1.details["dvth_1um_mv"] == pytest.approx(-5.0, abs=1e-6)
    expected = [_dibl(LIN[length], SAT[length]) for length in (0.5, 0.35, 0.25)]
    assert s2.value == pytest.approx(min(expected[1] - expected[0], expected[2] - expected[1]), abs=1e-6)
    assert s2.details["dibl_2um_mv_per_v"] == pytest.approx(_dibl(LIN[2.0], SAT[2.0]), abs=1e-6)
    assert s3.value == pytest.approx(0.0, abs=1e-6)  # 반분 값이 기준과 같다


def test_liu_reported_not_judged(batch):
    cards = _cards(batch)
    meta = json.loads((batch / _label(2.0, V_LIN) / "run.json").read_text(encoding="utf-8"))
    inputs = liu_inputs(meta)
    ref = liu_reference(2.0 * UM, V_LIN, **inputs)
    short = liu_reference(0.25 * UM, V_LIN, **inputs)
    for card_id in ("S4-1", "S4-2"):
        rows = {row["l_um"]: row for row in cards[card_id].details["liu"]["rows"]}
        assert rows[0.25]["dvth_mv"] == pytest.approx((short["dvth"] - ref["dvth"]) * 1e3)
        assert rows[0.25]["dibl_mv_per_v"] == pytest.approx(short["dibl"])


def test_extra_longer_row_does_not_change_s4_1_s4_2(batch, _wide):
    base, wide = _cards(batch), _cards(_wide)
    for card_id in ("S4-1", "S4-2"):
        assert wide[card_id].passed is base[card_id].passed is True
        assert wide[card_id].value == base[card_id].value


def test_single_segment_declaration_is_same_grid(batch):
    segments = [{"from": 0.0, "to": 2.5, "step": 0.05}]  # runner가 단일 간격 스윕에는 null을 쓴다
    edit_run_json(batch / _label(2.0, V_LIN), lambda doc: doc["sweeps"][0].update(segments=segments, step=None))
    cards = _cards(batch)
    assert (cards["S4-1"].passed, cards["S4-2"].passed) == (True, True)


# S4-1 · S4-2 판정 ----------------------------------------------------------------------------

CASES_ROLLOFF = [  # (감소 1, 감소 2 [mV], |ΔV_th(1 µm)| [mV], 기대)
    (3.0, 4.0, 1.0, True),
    (3.0, 4.0, 9.99, True),
    (3.0, 4.0, -9.99, True),
    (3.0, 4.0, 10.01, False),
    (3.0, 4.0, -10.01, False),
    (1.99, 4.0, 1.0, False),
    (3.0, 1.99, 1.0, False),
    (2.01, 2.01, 1.0, True),
]


@pytest.mark.parametrize(("first", "second", "dvth_1um", "expected"), CASES_ROLLOFF)
def test_s4_1_cases(batch, first, second, dvth_1um, expected):
    dvth = {1.0: dvth_1um * 1e-3, 0.5: -0.020, 0.35: -0.020 - first * 1e-3, 0.25: -0.020 - (first + second) * 1e-3}
    _set_table(batch, {length: {"dvth_lin": value} for length, value in dvth.items()})
    card = _cards(batch)["S4-1"]
    assert card.passed is expected
    assert card.value == pytest.approx(min(first, second), abs=1e-9)
    assert card.details["dvth_1um_mv"] == pytest.approx(dvth_1um, abs=1e-9)


@pytest.mark.parametrize(("first", "second", "dibl_2um", "expected"), CASES_ROLLOFF)
def test_s4_2_cases(batch, first, second, dibl_2um, expected):
    dibl = {2.0: abs(dibl_2um), 0.5: 60.0, 0.35: 60.0 + first, 0.25: 60.0 + first + second}
    _set_table(batch, {length: {"dibl": value} for length, value in dibl.items()})
    card = _cards(batch)["S4-2"]
    assert card.passed is expected
    assert card.value == pytest.approx(min(first, second), abs=1e-9)
    assert card.details["dibl_2um_mv_per_v"] == pytest.approx(abs(dibl_2um), abs=1e-9)


# 전제 Q1…Q4: 해당 없음 -----------------------------------------------------------------------


def test_missing_batch_extract_is_na_q1(batch):
    (batch / "batch-extract.json").unlink()
    _assert_na(_cards(batch), "Q1", "batch-extract.json")


def test_non_mosfet_child_is_na_q1(batch):
    edit_run_json(batch / _label(1.0, V_LIN), lambda doc: doc["device"].update(kind="diode"))
    _assert_na(_cards(batch), "Q1", "MOSFET")


def test_missing_1um_is_na_only_for_s4_1(batch):
    _drop(batch, _label(1.0, V_LIN), _label(1.0, V_DD))
    cards = _cards(batch)
    _assert_na(cards, "Q4", "1 µm", ids=("S4-1",))
    assert cards["S4-2"].passed is True and cards["S4-3"].passed is True


def test_missing_vdd_child_is_na_q3(batch):
    _drop(batch, _label(0.35, V_DD))
    _assert_na(_cards(batch), "Q3", "0.35")


def _add_child(path: Path, source: str, label: str, *, failed: bool = False) -> None:
    """source 자식의 복사본을 같은 (L, V_d) 자식으로 batch.json에 더한다. failed면 실패 기록(extract.json 없음)이다."""
    shutil.copytree(path / source, path / label)
    meta = load_batch_meta(path)
    entry = {**next(c for c in meta["children"] if c["label"] == source), "label": label, "path": label,
             "mesh_half": None}
    if failed:
        (path / label / "extract.json").unlink()
        entry.update(status="failed", exit_code=1, reason="수렴 실패(합성)")
    meta["children"].append(entry)
    write_batch_meta(path, meta)
    write_batch_extraction(path)


def test_duplicate_vdd_child_is_na_q3(batch):
    _add_child(batch, _label(0.5, V_DD), "dup")
    _assert_na(_cards(batch), "Q3", "L = 0.5 µm", "V_d = 1.5 V", "dup")


def test_duplicate_plus_failed_child_at_same_l_and_vd_is_na_q3(batch):
    """성공한 중복과 같은 (L, V_d)의 실패 자식이 함께 있어도 중복이 상쇄되지 않는다(검증 보고서의 재현)."""
    _add_child(batch, _label(0.5, V_DD), "dup")
    _add_child(batch, _label(0.5, V_DD), "fail", failed=True)
    _assert_na(_cards(batch), "Q3", "L = 0.5 µm", "V_d = 1.5 V", "fail")


def test_duplicate_linear_child_is_na_q3(batch):
    _add_child(batch, _label(1.0, V_LIN), "dup")
    _assert_na(_cards(batch), "Q3", "L = 1 µm", "V_d = 0.05 V")


def test_second_vdd_value_is_na_q3(batch):
    edit_run_json(batch / _label(0.5, V_DD), lambda doc: doc["sweeps"][0]["bias"].update(drain=1.2))
    _assert_na(_cards(batch), "Q3", "V_DD")


def test_failed_vdd_child_without_duplicate_is_unjudged_not_q3(batch):
    label = _label(0.5, V_DD)
    _edit_batch_child(batch, label, status="failed", exit_code=1)
    (batch / label / "extract.json").unlink()
    write_batch_extraction(batch)
    cards = _cards(batch)
    assert cards["S4-1"].passed is True  # S4-1은 V_th(선형)만 쓰고 실패한 자식은 V_DD 쪽이다
    for card_id in ("S4-2", "S4-3"):
        _assert_unjudged(cards[card_id], label)
        assert "Q3" not in cards[card_id].details["reason"]


def test_different_t_ox_child_is_na_q2(batch):
    edit_run_json(batch / _label(0.5, V_LIN), lambda doc: doc["device"].update(t_ox=2.0e-6))
    _assert_na(_cards(batch), "Q2", "t_ox")


def _mutate_contact(name: str, **fields):
    def mutate(doc: dict) -> None:
        next(c for c in doc["structure"]["contacts"] if c["name"] == name).update(fields)

    return mutate


def _mutate_box(species: str, index: int, **fields):
    def mutate(doc: dict) -> None:
        [b for b in doc["structure"]["doping"] if b["species"] == species][index].update(fields)

    return mutate


PREMISE_CASES = [  # (번호, 자식 run.json을 고치는 함수, 까닭에 들어갈 낱말)
    ("-4", _mutate_contact("source", x=[0.1 * UM, 0.4 * UM]), "전극"),
    ("-3", _mutate_box("acceptor", 0, x=[0.0, 1.5 * UM]), "도핑"),
    ("-2", _mutate_contact("gate", x=[0.5 * UM, 2.5 * UM]), "게이트 겹침"),
    ("-1", _mutate_box("donor", 1, conc=1e19), "도핑"),
    ("0", lambda doc: doc["sweeps"][0].update(step=0.1), "게이트 스윕"),
    ("1", lambda doc: doc["sweeps"][0]["bias"].update(body=-0.1), "body 바이어스"),
]


@pytest.mark.parametrize(("name", "mutate", "needle"), PREMISE_CASES, ids=[c[0] for c in PREMISE_CASES])
def test_one_child_differs_is_na_q2(batch, name, mutate, needle):
    edit_run_json(batch / _label(2.0, V_LIN), mutate)
    _assert_na(_cards(batch), "Q2", needle)


def test_only_long_and_one_short_length_is_na_q4(batch):
    _drop(batch, *(_label(length, v_d) for length in (1.0, 0.5, 0.35) for v_d in (V_LIN, V_DD)))
    _assert_na(_cards(batch), "Q4", "비교할 짧은 L 쌍이 없음")  # r_vth·r_dibl은 0이지만 짧은 L 쌍이 없다


def test_no_2um_child_is_na_q4(batch):
    _drop(batch, _label(2.0, V_LIN), _label(2.0, V_DD))
    _assert_na(_cards(batch), "Q4", "2 µm")


def test_l_ref_other_than_2um_is_na_q4(batch):
    _edit_extract(batch, lambda doc: doc.update(l_ref=1.0 * UM))
    _assert_na(_cards(batch), "Q4", "l_ref")


# 판정 못 함 ----------------------------------------------------------------------------------


def _extract_json(path: Path, label: str, mutate) -> None:
    target = path / label / "extract.json"
    doc = json.loads(target.read_text(encoding="utf-8"))
    mutate(doc)
    target.write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8")


def test_vth_error_child_is_unjudged(batch):
    label = _label(0.35, V_LIN)
    _extract_json(batch, label, lambda doc: doc["sweeps"]["idvg"].update(vth={"error": "정전류 문턱에 닿지 않는다(합성)"}))
    write_batch_extraction(batch)
    doc = json.loads((batch / "batch-extract.json").read_text(encoding="utf-8"))
    assert next(e for e in doc["table"] if abs(e["L"] - 0.35 * UM) < 1e-12)["vth_lin"] is None
    cards = _cards(batch)
    for card_id in ("S4-1", "S4-2", "S4-3"):
        _assert_unjudged(cards[card_id], label, "정전류 문턱에 닿지 않는다")


@pytest.mark.parametrize("kind", ["failed", "no_extract"])
def test_failed_or_unextracted_child_is_unjudged(batch, kind):
    label = _label(0.5, V_LIN)
    if kind == "failed":
        _edit_batch_child(batch, label, status="failed", exit_code=1)
    else:
        (batch / label / "extract.json").unlink()
    write_batch_extraction(batch)
    cards = _cards(batch)
    _assert_unjudged(cards["S4-1"], label)
    _assert_unjudged(cards["S4-2"], label)


# S4-3 ----------------------------------------------------------------------------------------

REF_LIN_DEN = LIN[2.0] - LIN[0.25]
REF_SAT_DEN = SAT[2.0] - SAT[0.25]


def test_s4_3_plan_values_pass(batch):
    half_lin = LIN[0.25] + 0.039 * REF_LIN_DEN
    half_sat = half_lin - (_dibl(LIN[0.25], SAT[0.25]) * (1 - 0.058) * STEP / 1000.0)
    _set_half(batch, LIN_LABEL, half_lin)
    _set_half(batch, SAT_LABEL, half_sat)
    card = _cards(batch)["S4-3"]
    details = card.details
    r_sat = abs(half_sat - SAT[0.25]) / REF_SAT_DEN
    assert card.passed is True
    assert details["r_vth"]["lin"] == pytest.approx(0.039, abs=1e-9)
    assert details["r_vth"]["sat"] == pytest.approx(r_sat, abs=1e-9)
    assert details["r_dibl"] == pytest.approx(0.058, abs=1e-9)
    assert details["d_vth_mv"]["lin"] == pytest.approx(0.039 * REF_LIN_DEN * 1e3, abs=1e-6)
    assert details["trend_with_half"]["holds"] is True
    assert card.value == pytest.approx(max(0.039, r_sat, 0.058) / 0.1, abs=1e-9)
    assert details["dibl_base_mv_per_v"] == pytest.approx(_dibl(LIN[0.25], SAT[0.25]), abs=1e-6)


def test_s4_3_r_vth_out_of_tolerance_fails(batch):
    _set_half(batch, LIN_LABEL, LIN[0.25] + 0.101 * REF_LIN_DEN)
    card = _cards(batch)["S4-3"]
    assert card.passed is False and card.value == pytest.approx(1.01, abs=1e-9)
    assert card.details["r_vth"]["lin"] == pytest.approx(0.101, abs=1e-9)


def test_s4_3_r_dibl_out_of_tolerance_fails(batch):
    _set_half(batch, SAT_LABEL, SAT[0.25] - 0.101 * _dibl(LIN[0.25], SAT[0.25]) * STEP / 1000.0)
    card = _cards(batch)["S4-3"]
    assert card.passed is False
    assert card.details["r_dibl"] == pytest.approx(0.101, abs=1e-9)
    assert card.details["r_vth"]["lin"] == 0.0 and card.details["r_vth"]["sat"] < 0.1
    assert card.details["trend_with_half"]["holds"] is True


def test_s4_3_trend_with_half_false_fails(batch):
    # 기준은 L = 0.35 → 0.25 µm에서 10 mV 감소, 반분은 2 mV 증가라 r은 모두 허용 안인데 경향이 깨진다
    _set_vth(batch, {0.35: (0.770, 0.683), 0.25: (0.760, 0.615)})
    _set_half(batch, LIN_LABEL, 0.772)
    _set_half(batch, SAT_LABEL, 0.615)
    card = _cards(batch)["S4-3"]
    assert card.passed is False
    assert card.details["r_vth"]["lin"] < 0.1 and card.details["r_dibl"] < 0.1
    assert card.details["trend_with_half"]["holds"] is False
    assert card.details["trend_with_half"]["decrease_mv"] == pytest.approx(-2.0, abs=1e-6)
    assert card.value < 1.0  # 값이 허용 안이어도 경향이 거짓이면 실패


def test_s4_3_without_mesh_half_is_na(batch):
    _unregister_half(batch, LIN_LABEL, SAT_LABEL)
    cards = _cards(batch)
    _assert_na(cards, "--mesh-check", ids=("S4-3",))
    assert cards["S4-1"].passed is True and cards["S4-2"].passed is True


def test_s4_3_mesh_half_failure_is_unjudged(batch):
    _unregister_half(batch, LIN_LABEL)
    (batch / LIN_LABEL / "mesh-half.error.txt").write_text("반분 메쉬 수렴 실패(합성)\n", encoding="utf-8")
    _assert_unjudged(_cards(batch)["S4-3"], "반분 메쉬 수렴 실패(합성)")


def test_s4_3_mesh_half_on_one_child_only_is_unjudged(batch):
    _unregister_half(batch, SAT_LABEL)
    _assert_unjudged(_cards(batch)["S4-3"], SAT_LABEL)


def test_s4_3_zero_dibl_is_unjudged(batch):
    _set_vth(batch, {0.25: (0.700, 0.700)})
    _set_half(batch, LIN_LABEL, 0.700)
    _assert_unjudged(_cards(batch)["S4-3"], "DIBL")


# 쓰기 ----------------------------------------------------------------------------------------


def test_write_verify_batch_is_byte_stable_and_formatted(batch):
    cards = run_cards_batch(batch)
    path = write_verify_batch(batch, cards)
    first = path.read_bytes()
    assert write_verify_batch(batch, cards).read_bytes() == first
    doc = json.loads(first.decode("utf-8"))
    assert path.name == "verify.json" and doc["schema_version"] == 1
    assert [c["id"] for c in doc["cards"]] == ["S4-1", "S4-2", "S4-3"]
    assert set(doc["cards"][0]) == {"id", "title", "passed", "value", "limit", "unit", "details", "severity"}
    assert doc["diagnostics"]["extraction"] == "batch-extract.json"
    assert doc["diagnostics"]["premises"]["Q2"] is None
    assert "NaN" not in first.decode("utf-8")


def test_write_verify_batch_records_violated_premise(batch):
    edit_run_json(batch / _label(0.5, V_LIN), lambda doc: doc["device"].update(t_ox=2.0e-6))
    path = write_verify_batch(batch, run_cards_batch(batch))
    assert "t_ox" in json.loads(path.read_text(encoding="utf-8"))["diagnostics"]["premises"]["Q2"]


def test_module_imports_no_devsim():
    source = Path(__file__).resolve().parents[1] / "src" / "opentcad" / "verify" / "cards_batch.py"
    imported = {
        alias.name for node in ast.walk(ast.parse(source.read_text(encoding="utf-8")))
        for alias in (node.names if isinstance(node, ast.Import) else [])
    } | {
        node.module for node in ast.walk(ast.parse(source.read_text(encoding="utf-8")))
        if isinstance(node, ast.ImportFrom) and node.module
    }
    assert not {name for name in imported if name.split(".")[0] == "devsim" or name == "opentcad.engine"}


def test_signature_skips_missing_body_role(batch):
    """3D 상자 구조처럼 roles.body가 null이고 body 전극이 없으면 계열 서명은 그 전극을 건너뛴다(카드 판정은 그대로)."""
    before = {card.id: (card.passed, card.value) for card in run_cards_batch(batch)}

    def drop_body(doc):
        body = doc["device"]["roles"]["body"]
        doc["device"]["roles"]["body"] = None
        doc["structure"]["contacts"] = [c for c in doc["structure"]["contacts"] if c["name"] != body]

    for child in load_batch_meta(batch)["children"]:
        edit_run_json(batch / child["label"], drop_body)
    assert {card.id: (card.passed, card.value) for card in run_cards_batch(batch)} == before
