"""스트링 실행(멀티셀 M2 할 일 3, format.md "device"·"solver_log.csv"·"점 번호와 고정 바이어스"·"extract.json").

- 기본 묶음(DEVSIM 없음): run.json ``device``의 ``cell``·``cells``는 스트링에만 있다(``_Run``은 DEVSIM 없이 만든다).
- slow: 생성기로 만든 작은 3 WL 스트링을 돌려 H-10b 재시작의 통과 WL 계단(B′) 행 넷이 모두 수렴하고, extract.json
  ``device.cell``과 유한한 V_th가 있는지 본다. B′를 끈 실행(통과 WL을 재시작 뒤 ramp, 전략 A)의 V_th와 1e-9 V 안이다.
"""

from __future__ import annotations

import math
from dataclasses import replace
from pathlib import Path

import pytest
from _shared import shared_dir

from opentcad.multicell.string import CellTemplate, StringRule, ZMesh, string_yaml, sweep_window
from opentcad.results import load_run
from opentcad.results.extraction import load_extraction, write_extraction
from opentcad.run import runner
from opentcad.structure import load_structure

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
