"""검증 카드 S3-1…S3-7과 전제(D-20·D-26) 시험.

3단계 스모크 실행(`stage3_smoke_run`, 세션 fixture)의 결과 폴더를 `shutil.copytree`한 복사본만 고친다(원본은 그대로).
카드 정의는 docs/testing.md 3단계 표, 결정은 계획 D-15…D-21·D-26·D-27이다.
"""

from __future__ import annotations

import csv
import json
import math
import shutil
from pathlib import Path

import pytest

from opentcad.results import load_run, register_child
from opentcad.results.extraction import load_extraction, write_extraction
from opentcad.verify import run_cards, write_verify
from opentcad.verify import cards_mosfet
from opentcad.verify.cards_mosfet import CARDS_S3, premises, run_cards_mosfet

IDS = ["S3-1", "S3-2", "S3-3", "S3-4", "S3-5", "S3-6", "S3-7"]
SOUND_MODELS = ["poisson", "continuity", "srh", "mobility.klaassen"]


@pytest.fixture(scope="module", autouse=True)
def _paosah_once():
    """Pao–Sah 계산(드레인 전류·reproduce)을 입력이 같으면 모듈 안에서 한 번만 한다.

    키는 입력 전체(V_g 격자 바이트 + MosInputs)라 t_ox 같은 입력을 바꾸는 변이 시험은 다른 키로 다시 계산한다.
    """
    drain, repro = {}, {}
    real_drain, real_repro = cards_mosfet.drain_current, cards_mosfet.reproduce

    def cached_drain(vg, inputs):
        key = (vg.tobytes(), repr(inputs))
        if key not in drain:
            drain[key] = real_drain(vg, inputs)
        return drain[key].copy()

    def cached_repro(*args, **kwargs):
        key = (args, tuple(sorted(kwargs.items())))
        if key not in repro:
            repro[key] = real_repro(*args, **kwargs)
        return dict(repro[key])

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(cards_mosfet, "drain_current", cached_drain)
        mp.setattr(cards_mosfet, "reproduce", cached_repro)
        yield


def _copy(src: Path, dst: Path) -> Path:
    shutil.copytree(src, dst)
    return dst


def _edit_run_json(run_dir: Path, edit) -> None:
    path = run_dir / "run.json"
    meta = json.loads(path.read_text(encoding="utf-8"))
    edit(meta)
    path.write_text(json.dumps(meta, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _edit_iv(run_dir: Path, edit, name: str = "idvg.iv.csv") -> None:
    """edit(rows: list[dict[str, str]]): 행(열 이름 -> 문자열)을 제자리에서 고친다."""
    path = run_dir / name
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        header, rows = reader.fieldnames, list(reader)
    edit(rows)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=header, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _scale_currents(run_dir: Path, points: set[int], factor: float) -> None:
    def edit(rows):
        for row in rows:
            if int(row["point"]) in points:
                for column in row:
                    if column.startswith(("In_", "Ip_", "I_")):
                        row[column] = repr(float(row[column]) * factor)

    _edit_iv(run_dir, edit)


def _break_kcl(run_dir: Path, point: int, name: str = "idvg.iv.csv") -> None:
    """그 점의 I_body만 |I_drain|의 1 %만큼 옮겨 키르히호프 합을 깬다."""

    def edit(rows):
        for row in rows:
            if int(row["point"]) == point:
                row["I_body"] = repr(float(row["I_body"]) + 0.01 * float(row["I_drain"]))

    _edit_iv(run_dir, edit, name)


def _by_id(cards) -> dict:
    return {card.id: card for card in cards}


@pytest.fixture(scope="module")
def smoke(tmp_path_factory, stage3_smoke_run):
    """스모크 복사본에 write_extraction·run_cards·write_verify를 돌린 결과(읽기 전용으로 쓴다)."""
    path = _copy(stage3_smoke_run, tmp_path_factory.mktemp("s3cards") / "run")
    write_extraction(path)
    cards = run_cards(path)
    verify = write_verify(path, cards)
    return {
        "path": path,
        "cards": _by_id(cards),
        "ordered": cards,
        "extract": json.loads((path / "extract.json").read_text(encoding="utf-8")),
        "verify": json.loads(verify.read_text(encoding="utf-8")),
    }


# 기본 판정 ----------------------------------------------------------------------------------


def test_seven_cards_in_order_with_table_titles(smoke):
    assert [c.id for c in smoke["ordered"]] == IDS
    assert [c.title for c in smoke["ordered"]] == [CARDS_S3[i][0] for i in IDS]
    assert [c.unit for c in smoke["ordered"]] == ["상대", "상대", "A/cm", "상대", "허용 대비", "V", "허용 대비"]


def test_only_s3_6_is_a_warning(smoke):
    assert {c.id: c.severity for c in smoke["ordered"]} == {i: ("warning" if i == "S3-6" else "error") for i in IDS}


def test_s3_5_is_not_applicable_without_mesh_check(smoke):
    card = smoke["cards"]["S3-5"]
    assert card.passed is None and card.value is None
    assert "--mesh-check" in card.details["reason"]


def test_smoke_judgements(smoke):
    cards = smoke["cards"]
    for card_id in ("S3-3", "S3-4", "S3-7"):
        assert cards[card_id].passed is True, cards[card_id]
    assert cards["S3-3"].limit == pytest.approx(1e-3 * 1e-10 / 2e-4, rel=1e-12)  # 1e-3 × 1e-10/L = 5e-10
    assert set(cards["S3-3"].details) >= {"per_contact", "i_min"}
    assert cards["S3-3"].details["i_min"] == pytest.approx(1e-10 / 2e-4, rel=1e-12)
    assert set(cards["S3-4"].details) >= {"per_point", "n_points"}
    assert set(cards["S3-7"].details) >= {"ss", "vth", "mu_ratio", "ss_textbook"}


def test_s3_1_s3_2_s3_6_values_are_finite(smoke):
    cards = smoke["cards"]
    for card_id in ("S3-1", "S3-2", "S3-6"):
        assert cards[card_id].value is not None and math.isfinite(cards[card_id].value), cards[card_id]
    assert set(cards["S3-1"].details) >= {"ss", "ss_ref", "ss_textbook", "ss_points", "ss_ref_points"}
    assert set(cards["S3-2"].details) >= {"mu_ext", "mu_in", "ratio", "mu_ratio_ref"}
    assert set(cards["S3-6"].details) >= {"vth", "vth_ref", "vth_testing"}
    assert cards["S3-6"].details["vth_testing"] == 0.946
    assert cards["S3-2"].details["mu_in"] == 400.0


def test_premises_hold_for_smoke_device(smoke):
    assert premises(load_run(smoke["path"]), smoke["extract"]) == {p: None for p in ("P1", "P2", "P3", "P4", "P5")}


def test_verify_json_has_severity_noise_floor_and_diagnostics(smoke):
    doc = smoke["verify"]
    assert doc["schema_version"] == 1
    assert [c["id"] for c in doc["cards"]] == IDS
    assert all("severity" in c for c in doc["cards"])
    assert set(doc["noise_floor"]) == {"devsim", "mesh_half"}
    assert doc["noise_floor"]["devsim"] >= 0.0 and doc["noise_floor"]["mesh_half"] is None
    assert doc["diagnostics"]["extraction"] == "extract.json"
    assert doc["diagnostics"]["premises"] == {p: None for p in ("P1", "P2", "P3", "P4", "P5")}


def test_run_cards_dispatches_on_device_kind(smoke):
    assert [c.id for c in run_cards_mosfet(smoke["path"])] == IDS


# 전제 위반(run.json만 고친 복사본) ------------------------------------------------------------------


def test_premise_constant_mobility(tmp_path, stage3_smoke_run):
    path = _copy(stage3_smoke_run, tmp_path / "run")
    _edit_run_json(path, lambda m: m["structure"]["physics"].update(models=SOUND_MODELS))
    cards = _by_id(run_cards(path))
    for card_id in ("S3-1", "S3-2", "S3-6", "S3-7"):
        assert cards[card_id].passed is None and "상수 이동도" in cards[card_id].details["reason"], card_id
    assert cards["S3-3"].passed is True
    assert cards["S3-4"].passed is True


@pytest.mark.parametrize("extra", ["density_gradient.electron", "impact_ionization.vanoverstraeten"])
def test_premise_P3_extended_model(tmp_path, stage3_smoke_run, smoke, extra):
    """B-15a: 확장 모델(models.EXTENDED)을 켠 실행은 P3 위반이다. S3-1·2·6·7 해당 없음, S3-3·S3-4는 같은 값으로 판정한다."""
    path = _copy(stage3_smoke_run, tmp_path / "run")
    _edit_run_json(path, lambda m: m["structure"]["physics"]["models"].append(extra))
    cards = _by_id(run_cards(path))
    for card_id in ("S3-1", "S3-2", "S3-6", "S3-7"):
        reason = cards[card_id].details["reason"]
        assert cards[card_id].passed is None and "P3: 확장 모델이 켜져 있다" in reason and extra in reason, card_id
    for card_id in ("S3-3", "S3-4"):
        assert cards[card_id].passed is True and cards[card_id].value == smoke["cards"][card_id].value, card_id
    held = premises(load_run(path), {})
    assert held["P3"] is not None and {p for p, why in held.items() if why is not None} == {"P3"}


def test_premise_P3_names_constant_mobility_before_extended_model(tmp_path, stage3_smoke_run):
    path = _copy(stage3_smoke_run, tmp_path / "run")
    _edit_run_json(path, lambda m: m["structure"]["physics"].update(models=[*SOUND_MODELS, "density_gradient.electron"]))
    assert premises(load_run(path), {})["P3"].startswith("상수 이동도가 아니다")


def test_premise_uniform_substrate(tmp_path, stage3_smoke_run):
    path = _copy(stage3_smoke_run, tmp_path / "run")
    box = {"region": "si", "species": "acceptor", "profile": "uniform", "conc": 1e16,
           "x": [0.0, 1e-4], "y": [0.0, 1e-5], "z": None}
    _edit_run_json(path, lambda m: m["structure"]["doping"].append(box))
    cards = _by_id(run_cards(path))
    for card_id in ("S3-1", "S3-2", "S3-6", "S3-7"):
        assert cards[card_id].passed is None and "균일" in cards[card_id].details["reason"], card_id


def test_premise_long_channel(tmp_path, stage3_smoke_run):
    path = _copy(stage3_smoke_run, tmp_path / "run")
    _edit_run_json(path, lambda m: m["device"].update(L=5e-6))
    cards = _by_id(run_cards(path))
    for card_id in ("S3-1", "S3-2", "S3-6", "S3-7"):
        assert cards[card_id].passed is None and "장채널" in cards[card_id].details["reason"], card_id
    assert cards["S3-3"].passed is True


def test_premise_gate_electrode_must_be_oxide(tmp_path, stage3_smoke_run):
    path = _copy(stage3_smoke_run, tmp_path / "run")

    def edit(meta):
        next(c for c in meta["structure"]["contacts"] if c["name"] == "gate")["type"] = "ohmic"

    _edit_run_json(path, edit)
    reasons = premises(load_run(path), load_extraction(path))
    assert reasons["P4"] is not None and "oxide" in reasons["P4"]
    assert _by_id(run_cards(path))["S3-7"].passed is None


def test_consistent_body_bias_copy_has_no_linear_sweep_but_judges_s3_4_and_s3_7(tmp_path, stage3_smoke_run):
    path = _copy(stage3_smoke_run, tmp_path / "run")
    _edit_run_json(path, lambda m: m["sweeps"][0]["bias"].update(body=-0.1))

    def edit(rows):
        for row in rows:
            if int(row["point"]) >= 1:
                row["V_body"] = "-0.1"

    _edit_iv(path, edit)
    write_extraction(path)
    ext = json.loads((path / "extract.json").read_text(encoding="utf-8"))
    assert ext["linear_sweep"] is None and "idvg" in ext["sweeps"]
    cards = _by_id(run_cards(path))
    for card_id in ("S3-1", "S3-2", "S3-6"):
        assert cards[card_id].passed is None and "선형 게이트 스윕" in cards[card_id].details["reason"], card_id
    assert cards["S3-4"].passed is True and cards["S3-4"].details["n_points"] > 0
    assert all(key.startswith("idvg#") for key in cards["S3-4"].details["per_point"])
    assert cards["S3-7"].passed is True


# 키르히호프(S3-4) ----------------------------------------------------------------------------


def test_s3_4_fails_when_kcl_is_broken_at_a_vth_max_gm_point(tmp_path, smoke):
    path = _copy(smoke["path"], tmp_path / "run")  # 복사본에는 smoke의 extract.json이 들어 있다(다시 만들지 않는다)
    sweep = smoke["extract"]["sweeps"]["idvg"]
    others = set(sweep["vth"]["points"]) | set(sweep["ss"]["points"]) | set(sweep["mu_ext"]["points"])
    points = sweep["vth_max_gm"]["points"]
    free = [p for p in [points[1], *points] if p not in others]
    assert free, "vth_max_gm의 세 점이 모두 다른 추출 점과 겹친다"
    point = free[0]
    _break_kcl(path, point)
    card = _by_id(run_cards(path))["S3-4"]
    assert card.passed is False
    assert card.details["per_point"][f"idvg#{point}"] > CARDS_S3["S3-4"][1]


def test_s3_4_uses_every_gate_sweep_not_only_the_linear_one(tmp_path, stage3_smoke_run):
    path = _copy(stage3_smoke_run, tmp_path / "run")

    def duplicate(meta):
        second = {**meta["sweeps"][0], "name": "idvg2", "iv": "idvg2.iv.csv"}
        meta["sweeps"].append(second)

    _edit_run_json(path, duplicate)
    shutil.copy(path / "idvg.iv.csv", path / "idvg2.iv.csv")
    write_extraction(path)
    ext = json.loads((path / "extract.json").read_text(encoding="utf-8"))
    assert set(ext["sweeps"]) == {"idvg", "idvg2"} and ext["linear_sweep"] == "idvg"
    point = ext["sweeps"]["idvg2"]["ss"]["points"][0]
    assert _by_id(run_cards(path))["S3-4"].passed is True
    _break_kcl(path, point, "idvg2.iv.csv")
    card = _by_id(run_cards(path))["S3-4"]
    assert card.passed is False
    assert card.details["per_point"][f"idvg2#{point}"] > CARDS_S3["S3-4"][1]
    assert card.details["per_point"][f"idvg#{point}"] < CARDS_S3["S3-4"][1]


# 메쉬 수렴(S3-5) ----------------------------------------------------------------------------


def test_s3_5_fails_with_mesh_half_error_file(tmp_path, stage3_smoke_run):
    path = _copy(stage3_smoke_run, tmp_path / "run")
    (path / "mesh-half.error.txt").write_text("RuntimeError: 수렴하지 않았다\n", encoding="utf-8")
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is False and card.value is None
    assert "RuntimeError: 수렴하지 않았다" in card.details["reason"]


def test_s3_5_identical_mesh_half_gives_zero(tmp_path, smoke):
    path = _copy(smoke["path"], tmp_path / "run")
    _copy(smoke["path"], path / "mesh-half")
    register_child(path, "mesh-half", "mesh-half", "mesh-half")
    card = _by_id(run_cards(path))["S3-5"]
    assert card.value == 0.0 and card.passed is True
    assert set(card.details) >= {"d_ss", "d_mu", "d_vth", "ss_half", "mu_half", "vth_half"}
    doc = json.loads(write_verify(path, run_cards(path)).read_text(encoding="utf-8"))
    assert doc["noise_floor"]["mesh_half"] >= 0.0


def test_s3_5_mobility_difference_exceeds_tolerance_only_in_d_mu(tmp_path, smoke):
    path = _copy(smoke["path"], tmp_path / "run")
    half = _copy(smoke["path"], path / "mesh-half")
    register_child(path, "mesh-half", "mesh-half", "mesh-half")
    # g_m 중앙 차분 두 행만 1.05배(KCL 유지). 모든 행을 바꾸면 V_th가 옮겨 가 d_vth가 커진다.
    _scale_currents(half, set(smoke["extract"]["sweeps"]["idvg"]["mu_ext"]["points"]), 1.05)
    write_extraction(half)
    ext_half = json.loads((half / "extract.json").read_text(encoding="utf-8"))
    sweep = ext_half["sweeps"]["idvg"]
    assert "error" not in sweep["ss"] and "error" not in sweep["mu_ext"]
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is False
    assert card.details["d_mu"] == pytest.approx(5.0, abs=0.3)
    assert card.details["d_ss"] < 0.1
    assert card.details["d_vth"] < 1.0
    assert card.value == card.details["d_mu"]


def test_s3_5_extraction_error_in_mesh_half_is_not_a_pass(tmp_path, smoke):
    path = _copy(smoke["path"], tmp_path / "run")
    half = _copy(smoke["path"], path / "mesh-half")
    register_child(path, "mesh-half", "mesh-half", "mesh-half")
    doc = json.loads((half / "extract.json").read_text(encoding="utf-8"))
    doc["sweeps"]["idvg"]["ss"] = {"error": "SS 구간 점이 3개(5개 미만): 스윕을 촘촘히"}
    (half / "extract.json").write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is False and "스윕을 촘촘히" in card.details["reason"]


def _registered_half(tmp_path, smoke) -> tuple[Path, Path]:
    path = _copy(smoke["path"], tmp_path / "run")
    half = _copy(smoke["path"], path / "mesh-half")
    register_child(path, "mesh-half", "mesh-half", "mesh-half")
    return path, half


def _drop_last_row(run_dir: Path, *, status: str, failure: dict | None) -> None:
    """하위 실행이 스윙을 끝까지 못 돈 것처럼: 마지막 행을 빼고 n_converged를 하나 줄이고 상태를 바꾼다(이전 extract.json은 그대로)."""

    def edit(meta):
        if status != "ok":
            meta["status"] = status
        meta["sweeps"][0].update(status=status, failure=failure, n_converged=meta["sweeps"][0]["n_converged"] - 1)

    _edit_run_json(run_dir, edit)
    _edit_iv(run_dir, lambda rows: rows.pop())


def test_s3_5_failed_mesh_half_run_is_not_judged_from_stale_extract_json(tmp_path, smoke):
    path, half = _registered_half(tmp_path, smoke)
    assert (half / "extract.json").is_file()
    _drop_last_row(half, status="failed", failure={"reason": "수렴 실패: dt 바닥"})
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is False and card.value is None
    assert card.details["reason"].startswith("판정 못 함(하위 실행 실패: ")
    assert "failed" in card.details["reason"] and "수렴 실패: dt 바닥" in card.details["reason"]
    doc = json.loads(write_verify(path, run_cards(path)).read_text(encoding="utf-8"))
    assert doc["cards"][4]["passed"] is False


def test_s3_5_short_n_converged_in_mesh_half_is_not_a_pass(tmp_path, smoke):
    path, half = _registered_half(tmp_path, smoke)
    _drop_last_row(half, status="ok", failure=None)
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is False and "수렴" in card.details["reason"]


@pytest.mark.parametrize("text", ["null", "[]", "{}", '{"sweeps": {"idvg": 5}}', '{"sweeps": {"idvg": {"ss": null}}}'])
def test_s3_5_malformed_mesh_half_extract_json_is_a_failed_card(tmp_path, smoke, text):
    path, half = _registered_half(tmp_path, smoke)
    (half / "extract.json").write_text(text, encoding="utf-8")
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is False and card.value is None and "형식" in card.details["reason"]


@pytest.mark.parametrize("key", ["ss", "mu_ext", "vth"])
@pytest.mark.parametrize("bad", [None, "79.7", float("nan"), float("inf"), True], ids=["null", "string", "nan", "inf", "bool"])
def test_s3_5_non_numeric_mesh_half_value_is_a_failed_card(tmp_path, smoke, key, bad):
    path, half = _registered_half(tmp_path, smoke)
    doc = json.loads((half / "extract.json").read_text(encoding="utf-8"))
    doc["sweeps"]["idvg"][key]["value"] = bad
    (half / "extract.json").write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is False and card.value is None
    assert card.details["reason"] == f"판정 못 함(idvg.{key} 숫자가 아님: {bad!r})"


def test_s3_5_integer_beyond_float_range_is_a_failed_card(tmp_path, smoke):
    path, half = _registered_half(tmp_path, smoke)
    text = (half / "extract.json").read_text(encoding="utf-8")
    doc = json.loads(text)
    marker = "\"__BIG__\""
    doc["sweeps"]["idvg"]["ss"]["value"] = "__BIG__"
    (half / "extract.json").write_text(json.dumps(doc, ensure_ascii=False).replace(marker, "1" + "0" * 400), encoding="utf-8")
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is False and card.value is None
    assert "유한" in card.details["reason"]


def test_s3_5_not_applicable_without_linear_gate_sweep(tmp_path, smoke):
    path, _ = _registered_half(tmp_path, smoke)
    _edit_run_json(path, lambda meta: meta["sweeps"][0]["bias"].update(drain=1.5))
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is None and card.value is None
    assert "선형 게이트 스윕이 없다" in card.details["reason"]


def test_s3_5_not_applicable_for_short_channel(tmp_path, smoke):
    path, _ = _registered_half(tmp_path, smoke)
    _edit_run_json(path, lambda meta: meta["device"].update(L=0.25e-4))
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is None and card.value is None
    assert "해당 없음(단채널: 메쉬 수렴은 S4-3이 판정)" in card.details["reason"]
    assert "장채널이 아니다" in card.details["reason"]


def _failed_half_without_registration(tmp_path, smoke) -> Path:
    """`--mesh-check`의 반분이 실패한 실행: 오류 파일만 있고 children에는 등록되지 않는다."""
    path = _copy(smoke["path"], tmp_path / "run")
    (path / "mesh-half.error.txt").write_text("RuntimeError: 반분 수렴 실패\n", encoding="utf-8")
    assert load_run(path).meta["children"] == []
    return path


def test_s3_5_short_channel_with_failed_mesh_half_is_not_applicable(tmp_path, smoke):
    path = _failed_half_without_registration(tmp_path, smoke)
    _edit_run_json(path, lambda meta: meta["device"].update(L=0.25e-4))
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is None and card.value is None
    assert "해당 없음(단채널: 메쉬 수렴은 S4-3이 판정)" in card.details["reason"]
    assert "장채널이 아니다" in card.details["reason"]


def test_s3_5_without_mesh_half_saturation_child_is_not_applicable_p5(tmp_path, smoke):
    path = _copy(smoke["path"], tmp_path / "run")
    _edit_run_json(path, lambda meta: meta["sweeps"][0]["bias"].update(drain=1.5))
    assert load_run(path).meta["children"] == []
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is None and card.value is None
    assert "해당 없음(선형 게이트 스윕이 없다" in card.details["reason"]
    assert "--mesh-check" not in card.details["reason"]


def test_s3_5_without_mesh_half_short_channel_is_not_applicable_p1(tmp_path, smoke):
    path = _copy(smoke["path"], tmp_path / "run")
    _edit_run_json(path, lambda meta: meta["device"].update(L=0.25e-4))
    assert load_run(path).meta["children"] == []
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is None and card.value is None
    assert "해당 없음(단채널: 메쉬 수렴은 S4-3이 판정)" in card.details["reason"]
    assert "장채널이 아니다" in card.details["reason"]


def test_s3_5_long_channel_with_failed_mesh_half_stays_not_judged(tmp_path, smoke):
    path = _failed_half_without_registration(tmp_path, smoke)
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is False and card.value is None
    assert card.details["reason"].startswith("판정 못 함(하위 실행 실패: ") and "반분 수렴 실패" in card.details["reason"]


def test_s3_5_still_judged_when_only_p2_is_violated(tmp_path, smoke):
    path, _ = _registered_half(tmp_path, smoke)
    _edit_run_json(path, lambda meta: meta["structure"]["doping"].remove(
        next(b for b in meta["structure"]["doping"] if b["species"] == "donor")))
    assert cards_mosfet._p2(load_run(path)) is not None
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is not None


def test_write_verify_records_cards_it_is_given_even_if_primary_extract_json_is_corrupted(tmp_path, smoke):
    path, _ = _registered_half(tmp_path, smoke)
    passing = run_cards(path)
    assert _by_id(passing)["S3-5"].passed is True
    write_verify(path, passing)
    (path / "mesh-half.error.txt").write_text("RuntimeError: 수렴하지 않았다\n", encoding="utf-8")
    failing = run_cards(path)
    assert _by_id(failing)["S3-5"].passed is False
    (path / "extract.json").write_text("{", encoding="utf-8")
    doc = json.loads(write_verify(path, failing).read_text(encoding="utf-8"))
    assert doc["cards"][4]["passed"] is False
    assert "수렴하지 않았다" in doc["cards"][4]["details"]["reason"]


# 변이: Pao–Sah 입력이 실제 소자에서 오는지 --------------------------------------------------------


def _with_t_ox_factor(tmp_path, stage3_smoke_run, factor: float):
    path = _copy(stage3_smoke_run, tmp_path / "run")
    _edit_run_json(path, lambda m: m["device"].update(t_ox=factor * m["device"]["t_ox"]))
    return _by_id(run_cards(path))["S3-1"]


def test_doubling_t_ox_in_run_json_breaks_s3_1(tmp_path, stage3_smoke_run):
    # SS_ref가 바뀌어 성긴 스모크 격자에서 SS 구간이 비는 지경이 된다: 판정 못 함도 통과가 아니다.
    card = _with_t_ox_factor(tmp_path, stage3_smoke_run, 2.0)
    assert card.passed is False


def test_small_t_ox_change_moves_ss_ref_and_s3_1_value(tmp_path, stage3_smoke_run, smoke):
    base = smoke["cards"]["S3-1"]
    card = _with_t_ox_factor(tmp_path, stage3_smoke_run, 1.2)
    assert card.value > 10 * base.value
    assert card.details["ss_ref"] != pytest.approx(base.details["ss_ref"], rel=1e-2)
    assert card.details["ss"] == base.details["ss"]  # 추출값은 시뮬레이션 전류에서만 온다


# 0 분모·정의역: 예외나 NaN 대신 까닭 있는 카드 --------------------------------------------------------


def _non_uniform_substrate(meta) -> None:
    """acceptor 상자의 x 시작을 안쪽으로 옮기고(source n+ 아래에 acceptor가 없다) 기하 메타의 n_a를 0으로 둔다(실행이 기록하는 값)."""
    box = next(b for b in meta["structure"]["doping"] if b["species"] == "acceptor")
    box["x"] = [0.5 * (box["x"][0] + box["x"][1]), box["x"][1]]
    meta["device"]["n_a"] = 0.0


def test_non_uniform_substrate_is_not_applicable_by_p2_not_an_exception(tmp_path, stage3_smoke_run):
    """P1(Brews)의 log 인자가 0이 되는 입력도 P2가 먼저 판정해 해당 없음으로 남는다."""
    path = _copy(stage3_smoke_run, tmp_path / "run")
    _edit_run_json(path, _non_uniform_substrate)
    held = premises(load_run(path), load_extraction(path))
    assert held["P2"] is not None and "균일 기판이 아니다" in held["P2"]
    assert held["P1"] is not None and "P2" in held["P1"]
    cards = _by_id(run_cards(path))
    for card_id in ("S3-1", "S3-2", "S3-6", "S3-7"):
        assert cards[card_id].passed is None and "균일 기판이 아니다" in cards[card_id].details["reason"], card_id
    assert cards["S3-3"].passed is True
    json.loads(write_verify(path, list(cards.values())).read_text(encoding="utf-8"))


def test_p1_undefined_brews_input_is_not_applicable_with_reason(tmp_path, stage3_smoke_run):
    """균일 기판(P2 참)인데 L_min의 log 인자가 0 이하(n_a = 0)면 P1이 까닭을 단다."""
    path = _copy(stage3_smoke_run, tmp_path / "run")
    _edit_run_json(path, lambda m: m["device"].update(n_a=0.0))
    held = premises(load_run(path), load_extraction(path))
    assert held["P2"] is None
    assert held["P1"] is not None and "L_min" in held["P1"]
    cards = _by_id(run_cards(path))
    for card_id in ("S3-1", "S3-2", "S3-6", "S3-7"):
        assert cards[card_id].passed is None and "L_min" in cards[card_id].details["reason"], card_id


def test_s3_4_zero_drain_current_at_used_point_is_a_failed_card_without_nan(tmp_path, smoke):
    path = _copy(smoke["path"], tmp_path / "run")
    point = smoke["extract"]["sweeps"]["idvg"]["vth_max_gm"]["points"][1]
    _scale_currents(path, {point}, 0.0)  # 모든 전극 전류 0: 합도 0이라 예전에는 통과였다
    card = _by_id(run_cards(path))["S3-4"]
    assert card.passed is False and card.value is None
    assert f"idvg#{point}" in card.details["reason"] and "I_drain = 0" in card.details["reason"]
    assert all(math.isfinite(v) for v in card.details["per_point"].values())
    write_verify(path, run_cards(path))  # allow_nan=False: NaN·Infinity가 있으면 여기서 ValueError


def test_s3_4_zero_drain_with_nonzero_sum_is_a_failed_card_not_infinity(tmp_path, smoke):
    path = _copy(smoke["path"], tmp_path / "run")
    point = smoke["extract"]["sweeps"]["idvg"]["vth_max_gm"]["points"][1]

    def edit(rows):
        for row in rows:
            if int(row["point"]) == point:
                row["I_drain"] = "0.0"
                row["I_body"] = "1e-8"

    _edit_iv(path, edit)
    card = _by_id(run_cards(path))["S3-4"]
    assert card.passed is False and card.value is None and "I_drain = 0" in card.details["reason"]
    write_verify(path, run_cards(path))


@pytest.mark.parametrize("key", ["ss", "mu_ext"])
def test_s3_5_zero_reference_value_is_a_failed_card_not_zero_division(tmp_path, smoke, key):
    path, _ = _registered_half(tmp_path, smoke)
    doc = json.loads((path / "extract.json").read_text(encoding="utf-8"))
    doc["sweeps"]["idvg"][key]["value"] = 0.0
    (path / "extract.json").write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
    card = _by_id(run_cards(path))["S3-5"]
    assert card.passed is False and card.value is None
    assert key in card.details["reason"] and "0" in card.details["reason"]
    write_verify(path, run_cards(path))


# 3D 상자 구조(device.geometry "box", 계획 m6-nano 할 일 8) -----------------------------------------------


def test_box_device_breaks_only_p6_without_brews(tmp_path, stage3_smoke_run, smoke, monkeypatch):
    """상자 소자: premises는 P6 하나, P1…P5(Brews L_min)는 계산하지 않는다. S3-1·2·6·7은 P6으로, S3-5는 --mesh-check
    없음으로 해당 없음이고 S3-3은 같은 L·W에서 그대로 판정한다(I_min = 1e-10/L × W)."""
    path = _copy(stage3_smoke_run, tmp_path / "run")
    write_extraction(path)

    def box(meta):
        meta["device"].update(x_j=None, geometry="box", center=[0.0, 0.0, 0.0])

    _edit_run_json(path, box)

    def no_brews(run):
        raise AssertionError("상자 소자에서 brews_l_min을 불렀다")

    monkeypatch.setattr(cards_mosfet, "brews_l_min", no_brews)
    held = premises(load_run(path), {})
    assert list(held) == [cards_mosfet.BOX_PREMISE] and held[cards_mosfet.BOX_PREMISE]
    cards = _by_id(run_cards_mosfet(path))
    assert [c for c in cards] == IDS
    for card_id in ("S3-1", "S3-2", "S3-6", "S3-7"):
        assert cards[card_id].passed is None and f"{cards_mosfet.BOX_PREMISE}: " in cards[card_id].details["reason"], card_id
    assert cards["S3-5"].passed is None and "--mesh-check" in cards["S3-5"].details["reason"]
    device = load_run(path).device
    assert cards["S3-3"].details["i_min"] == pytest.approx(cards_mosfet.I_MIN_COEFF / device["L"] * device["W"], rel=1e-12)
    assert (cards["S3-3"].passed, cards["S3-3"].value) == (smoke["cards"]["S3-3"].passed, smoke["cards"]["S3-3"].value)
    assert cards["S3-4"].passed == smoke["cards"]["S3-4"].passed
    doc = json.loads(write_verify(path, list(cards.values())).read_text(encoding="utf-8"))
    assert doc["diagnostics"]["premises"] == held
