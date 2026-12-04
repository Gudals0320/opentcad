"""스트링 실행(멀티셀 M2 할 일 3, format.md "device"·"solver_log.csv"·"점 번호와 고정 바이어스"·"extract.json").

- 기본 묶음(DEVSIM 없음): run.json ``device``의 ``cell``·``cells``는 스트링에만 있다(``_Run``은 DEVSIM 없이 만든다).
  B′(``_restart_passes``)는 스트링에서만 통과 WL을 돌려주고, oxide 고정 바이어스 전극이 있어도 스트링이 아니면 빈 dict다.
- slow: 생성기로 만든 작은 3 WL 스트링을 돌려 H-10b 재시작의 통과 WL 계단(B′) 행 넷이 모두 수렴하고, extract.json
  ``device.cell``과 유한한 V_th가 있는지 본다. B′를 끈 실행(통과 WL을 재시작 뒤 ramp, 전략 A)의 V_th와 1e-9 V 안이다.
- slow: B′ 계단 k = 2에 미수렴을 넣으면 그 스윕 failure ``details``에 ``stage``·``fraction``이 남고, ``_rebuild`` 뒤
  다음 스윕이 0 V 열평형 해에서 점 0부터 이어 간다.
"""

from __future__ import annotations

import math
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml
from _shared import shared_dir

from opentcad.multicell.string import CellTemplate, StringRule, ZMesh, string_raw, string_yaml, sweep_window
from opentcad.results import load_run
from opentcad.results.extraction import load_extraction, write_extraction
from opentcad.run import runner
from opentcad.structure import load_structure
from opentcad.structure.geometry import mosfet_geometry, word_lines
from opentcad.structure.validate import validate_structure

DATA = Path(__file__).resolve().parent / "data"
EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "multicell"

# 거친 x 메쉬(차단 산화막 36–44 nm는 0.5 nm 균일: 끝 간격을 키우면 44 nm 앞에 간격 조각이 생겨 구조 검사가 거부한다)
TEMPLATE = CellTemplate(
    x_mesh=((0, 2), (15, 0.5), (25, 0.25), (30, 0.5), (36, 0.5), (44, 0.5)),
    z_mesh=ZMesh(fine_p=1.0, fine_w=6.0),
    end_length=40,
)
_BASE = StringRule(n_wl=3, charges=(-1e19,) * 3, selected=1)
RULE = replace(_BASE, sweep=(*sweep_window(TEMPLATE, _BASE)[:2], 0.05))


def _device_meta(path: Path) -> dict:
    structure = load_structure(path)
    run = runner._Run(None, structure, path.parent, "", mesh="base", role="primary", parallel={})
    return run._device_meta()


def test_스트링_device에만_cell과_cells():
    path = DATA / "multicell" / "string3.yaml"
    structure = load_structure(path)
    wls = sorted((c for c in structure.contacts if c.type == "oxide"), key=lambda c: c.y[0])
    meta = _device_meta(path)
    assert meta["cell"] == structure.device.gate
    assert meta["cells"] == [c.name for c in wls]
    single = _device_meta(EXAMPLES / "cell-short-q0.yaml")
    assert "cell" not in single and "cells" not in single


def _restart_passes(structure, bias: dict[str, float]) -> dict[str, float]:
    run = runner._Run(None, structure, Path("."), "", mesh="base", role="primary", parallel={})
    run.info = SimpleNamespace(contact_types={c.name: c.type for c in structure.contacts})  # build_device와 같은 값
    return run._restart_passes(bias)


def _backgate_cell():
    """스트링 아닌 단일 셀(cell-short-q0)에 코어 바닥 oxide 전극 ``bg``(고정 바이어스 1 V)를 더한 합성 구조."""
    raw = yaml.safe_load((EXAMPLES / "cell-short-q0.yaml").read_text(encoding="utf-8"))
    x = raw["mesh"]["x"]
    raw["mesh"]["x"] = [x[0], {"at": "10 nm", "spacing": "1 nm"}, *x[1:]]  # 전극 끝점을 노드에(source와 노드를 나누지 않게)
    raw["contacts"].append({"name": "bg", "type": "oxide", "x": ["0 nm", "10 nm"], "y": "0 nm"})
    raw["solve"][0]["bias"] = {"bg": "1 V", **raw["solve"][0]["bias"]}
    return validate_structure(raw, "backgate")


def test_B_prime는_스트링_재시작에서만():
    cell = _backgate_cell()
    assert mosfet_geometry(cell).cell is None
    bias = dict(cell.solve[0].bias)
    assert {c.name for c in cell.contacts if c.type == "oxide"} & set(bias) == {"bg"}
    assert _restart_passes(cell, bias) == {}
    string = load_structure(DATA / "multicell" / "string3.yaml")
    bias = dict(string.solve[0].bias)
    passes = {c: v for c, v in bias.items() if c in word_lines(string)}
    assert passes and _restart_passes(string, bias) == passes


def _run(tmp_path_factory, worker_id, name: str) -> Path:
    def build(out: Path) -> None:
        source = out / "s3.yaml"
        source.write_text(string_yaml(TEMPLATE, RULE), encoding="utf-8")
        run_dir = out / "run"
        runner.run_structure(load_structure(source), run_dir, source_text=source.read_text(encoding="utf-8"), threads=1)
        write_extraction(run_dir)

    return shared_dir(tmp_path_factory, worker_id, name, build) / "run"


@pytest.fixture(scope="session")
def bprime_run(tmp_path_factory, worker_id) -> Path:
    return _run(tmp_path_factory, worker_id, "string3-bprime")


@pytest.fixture(scope="session")
def plain_run(tmp_path_factory, worker_id) -> Path:
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(runner._Run, "_restart_passes", lambda self, bias: {})
        return _run(tmp_path_factory, worker_id, "string3-plain")


def _totals(run) -> list[tuple[str, float, bool]]:
    log = run.solver_log()
    return [
        (contact, bias, converged)
        for contact, bias, converged, region in zip(log["contact"], log["bias"], log["converged"], log["region"], strict=True)
        if region == ""
    ]


@pytest.mark.slow
def test_재시작_통과_WL_계단과_셀_이름(bprime_run):
    run = load_run(bprime_run)
    assert run.meta["status"] == "ok"
    names = [f"wl{k}" for k in range(RULE.n_wl)]
    assert run.device["cell"] == names[RULE.selected]
    assert run.device["cells"] == names
    totals = _totals(run)
    steps = [(bias, converged) for contact, bias, converged in totals if contact == runner.PASS_CONTACT]
    assert [bias for bias, _ in steps] == [k / runner.PASS_STEPS for k in range(1, runner.PASS_STEPS + 1)]
    assert all(converged for _, converged in steps)
    assert all(converged for _, _, converged in totals)
    extracted = load_extraction(bprime_run)
    assert extracted["device"]["cell"] == names[RULE.selected]
    assert math.isfinite(extracted["sweeps"]["idvg"]["vth"]["value"])


@pytest.mark.slow
def test_B_prime를_끈_실행과_vth가_같다(bprime_run, plain_run):
    plain = load_run(plain_run)
    assert all(contact != runner.PASS_CONTACT for contact, _, _ in _totals(plain))
    vth = [load_extraction(d)["sweeps"]["idvg"]["vth"]["value"] for d in (bprime_run, plain_run)]
    assert abs(vth[0] - vth[1]) <= 1e-9


FAIL_STEP = 2  # 미수렴을 넣을 B′ 계단 k


@pytest.mark.slow
def test_B_prime_계단_실패_뒤_다음_스윕은_0V_열평형에서(tmp_path, monkeypatch):
    raw = string_raw(TEMPLATE, RULE)
    first = raw["solve"][0]
    start, _, step = RULE.sweep
    again = {**first, "name": "again", "sweep": {**first["sweep"], "to": f"{start + step:g} V"}}
    raw["solve"] = [first, again]
    structure = validate_structure(raw, "string3-pass-fail")

    restart_at, dc_solve = runner._Run._restart_at, runner.extract.dc_solve
    armed = {"sweep": None, "solves": 0}

    def restart_first(self, sweep, gate, value, passes=None):
        armed.update(sweep=sweep, solves=0)
        try:
            return restart_at(self, sweep, gate, value, passes)
        finally:
            armed["sweep"] = None

    def failing(ds, **kwargs):
        outcome = dc_solve(ds, **kwargs)
        if armed["sweep"] == first["name"]:
            armed["solves"] += 1
            if armed["solves"] == 1 + FAIL_STEP:  # 재시작의 첫 전위 solve(gate = from) 뒤 k번째 계단
                return replace(outcome, converged=False)
        return outcome

    monkeypatch.setattr(runner._Run, "_restart_at", restart_first)
    monkeypatch.setattr(runner.extract, "dc_solve", failing)
    run_dir = tmp_path / "run"
    runner.run_structure(structure, run_dir, source_text=yaml.safe_dump(raw, allow_unicode=True), threads=1)

    run = load_run(run_dir)
    sweeps = {s["name"]: s for s in run.meta["sweeps"]}
    failure = sweeps[first["name"]]["failure"]
    assert sweeps[first["name"]]["status"] == "failed"
    assert failure["reason"] == runner.EQUILIBRIUM_AT_GATE
    assert failure["details"]["stage"] == "pass-step"
    assert failure["details"]["fraction"] == FAIL_STEP / runner.PASS_STEPS
    assert sweeps["again"]["status"] == "ok"

    log = run.solver_log()
    columns = (log["sweep"], log["point"], log["contact"], log["bias"], log["converged"], log["region"])
    totals = [row[:5] for row in zip(*columns, strict=True) if row[5] == ""]
    steps = [(bias, ok) for sweep, _, contact, bias, ok in totals if sweep == first["name"] and contact == runner.PASS_CONTACT]
    assert steps == [(k / runner.PASS_STEPS, k < FAIL_STEP) for k in range(1, FAIL_STEP + 1)]
    # _rebuild: 실패한 계단 뒤 열평형을 다시 풀고, 다음 스윕의 점 0은 모든 전극 0 V에서 그 해로 수렴한다
    failed = next(k for k, row in enumerate(totals) if row[2] == runner.PASS_CONTACT and not row[4])
    after = totals[failed + 1 :]
    rebuild = after[: next(k for k, row in enumerate(after) if row[0] == "again")]
    assert rebuild and all(row[0] == runner.EQUILIBRIUM and row[4] for row in rebuild)
    assert after[len(rebuild)][1:] == (0, first["sweep"]["contact"], 0.0, True)
    again_steps = [ok for sweep, _, contact, _, ok in after if sweep == "again" and contact == runner.PASS_CONTACT]
    assert again_steps == [True] * runner.PASS_STEPS
