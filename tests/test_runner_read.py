"""읽기 항목 실행(멀티셀 M3 할 일 3, format.md "셀 읽기(read)"·"run.json"·"읽기 계약").

- 기본 묶음(DEVSIM 없음): ``cell_geometry``가 셀마다 그 WL의 L·W를 주고(셀별 I_crit의 입력), 읽기 항목 선언(스윕 키 null + ``read``)이
  writer → reader 왕복에서 run.json 키·셀 결과·iv 행 수로 남는다. 스윕 항목에는 ``read`` 키가 없다.
- slow: 생성기로 만든 WL1 읽기 자식을 ``sim run``으로 돌려 셀 하나가 ok이고, iv 행 = 점 0 + 평가점, solver_log에 통과 WL 계단
  (``@pass``) 행이 없고 평가점마다 수렴한 point 행이 있는지 본다. 같은 폴더에서 extract.json 셀 V_th, verify.json S3-3·S3-4·SM1-2,
  report.html 셀 읽기 표, ``sim run`` 읽기 줄도 본다(할 일 4).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import yaml

from opentcad import cli
from opentcad.multicell.string import MACARONI, StringRule, string_yaml
from opentcad.results import RunWriter, load_run
from opentcad.results.extraction import critical_current, threshold_voltage
from opentcad.results.writer import SWEEP_DECLARATION_KEYS
from opentcad.run import runner
from opentcad.run.sweep import SolveOutcome
from opentcad.run.target import SETTINGS, TargetResult, find_crossing
from opentcad.structure import Structure, load_structure
from opentcad.structure.validate import validate_structure
from opentcad.structure.geometry import cell_geometry

READ3 = Path(__file__).resolve().parent / "data" / "multicell" / "string3-read.yaml"
REGION = "ch"
N_NODES, N_EDGES = 5, 4
# 합성 곡선의 V_th = start + MARGIN: 읽기 시작 여유(start = V_est − 0.3 V, string3-read.yaml 머리) 안쪽이고 목표 풀이의
# 첫 걸음 상한(step_max 0.3 V)과 다르다(첫 걸음이 근에 정확히 닿지 않게)
MARGIN = 0.25
# 합성 곡선의 곡률 κ(1/V): run/target.md 식 T5의 κ ≈ 0.72/V. log10 I가 실제처럼 오목해 외삽·할선이 근에 정확히 닿지 않는다
KAPPA = 0.72


def test_cell_geometry는_셀마다_그_WL의_L과_W를_준다():
    structure = load_structure(READ3)
    contacts = {c.name: c for c in structure.contacts}
    radius = next(r.x[1] for r in structure.regions if r.material == "Si")
    cells = structure.solve[0].read.cells
    assert structure.device.gate != cells[0]  # 선택 WL이 아닌 셀도 읽는다

    geometries = [cell_geometry(structure, cell) for cell in cells]

    assert [g.cell for g in geometries] == cells
    assert structure.device.gate == "wl1"  # 구조는 그대로다
    for cell, g in zip(cells, geometries, strict=True):
        y0, y1 = contacts[cell].y
        assert g.L == pytest.approx(y1 - y0, rel=1e-12)
        assert g.W == pytest.approx(2 * math.pi * radius, rel=1e-12)
        assert critical_current(g.L, g.W) == pytest.approx(1e-7 * 2 * math.pi * radius / (y1 - y0), rel=1e-12)
        assert g.L == pytest.approx(geometries[0].L, rel=1e-12)
        assert g.W == pytest.approx(geometries[0].W, rel=1e-12)


def _region() -> dict[str, np.ndarray]:
    edges = np.stack([np.arange(N_EDGES), np.arange(1, N_NODES)], axis=1)
    return {
        "coords": np.stack([np.linspace(0.0, 1e-6, N_NODES), np.zeros(N_NODES)], axis=1),
        "edges": edges,
        "elements": edges.copy(),
        "NodeVolume": np.full(N_NODES, 1e-18),
        "EdgeCouple": np.ones(N_EDGES),
        "EdgeLength": np.full(N_EDGES, 2.5e-7),
        "NetDoping": np.zeros(N_NODES),
        "Donors": np.zeros(N_NODES),
        "Acceptors": np.zeros(N_NODES),
    }


def _writer(path: Path, structure: Structure, sweeps: list[dict]) -> RunWriter:
    """합성 메쉬(영역 하나, 전극은 구조 파일의 이름·type)를 쓴 writer."""
    writer = RunWriter(
        path,
        {
            "name": structure.name,
            "solver": "devsim",
            "role": "primary",
            "dimension": 2,
            "units": {"length": "cm", "potential": "V", "concentration": "cm^-3",
                      "edge_current_density": "A/cm^2", "terminal_current": "A"},
            "current_method": "contact_current",
            "sweeps": sweeps,
        },
    )
    writer.write_mesh(
        {REGION: _region()},
        {c.name: {REGION: np.array([k])} for k, c in enumerate(structure.contacts)},
        region_materials={REGION: "Si"},
        contact_types={c.name: c.type for c in structure.contacts},
    )
    return writer


def _i_crit(structure: Structure, cell: str) -> float:
    g = cell_geometry(structure, cell)
    return critical_current(g.L, g.W)


def synthetic_current(start: float, i_crit: float):
    """합성 I(V). x = V − (start + MARGIN)에서 log10(I/I_crit) = x/S · (1 − κ x/2), S = ``SETTINGS.slope``: V_th = start + MARGIN이고
    근에서 f″/f′ = −κ인 오목 곡선이다(|x| < 1/κ에서 단조 증가)."""

    def current(v: float) -> float:
        x = v - start - MARGIN
        return i_crit * 10.0 ** (x / SETTINGS.slope * (1.0 - KAPPA * x / 2.0))

    return current


def synthetic_points(start: float, i_crit: float) -> TargetResult:
    """합성 I(V)(``synthetic_current``)에 목표 풀이를 돌린 평가점(실행이 저장하는 것과 같은 꼴)."""
    current = synthetic_current(start, i_crit)
    return find_crossing(current, start, current(start), i_crit)


def write_read_run(path: Path, structure: Structure, failed: frozenset[str] = frozenset()) -> list[dict]:
    """읽기 항목 하나(``structure.solve[0]``)의 합성 실행 폴더를 쓰고 셀 결과 목록을 돌려준다(DEVSIM 없음).

    점 0(필드 포함) 뒤 셀마다 ``synthetic_points``의 평가점을 이어 쓴다. ``failed``의 셀은 재시작 실패(평가점 없음)로 쓴다.
    읽기에 V_read 목록(``read.at``)이 있으면 셀 결과에 ``at``을 더한다: 성공 셀은 합성 곡선 전류, 실패 셀은 skipped(iv 행 없음).
    """
    at = structure.solve[0].read.at
    entry = structure.solve[0]
    drain, source = structure.device.drain, structure.device.source
    zero = {c.name: 0.0 for c in structure.contacts}
    writer = _writer(path, structure, [runner._read_declaration(entry)])

    def add(point: int, bias: dict[str, float], i_d: float, fields: dict) -> None:
        currents = {name: (0.0, 0.0, 0.0) for name in zero}
        currents[drain], currents[source] = (i_d, 0.0, i_d), (-i_d, 0.0, -i_d)
        writer.add_point(entry.name, point, bias, currents, fields)

    add(0, zero, 0.0, {REGION: {"Potential": np.zeros(N_NODES)}})
    results: list[dict] = []
    point = 1
    for cell, start in zip(entry.read.cells, entry.read.start, strict=True):
        result = {"cell": cell, "i_crit": _i_crit(structure, cell)}
        if cell in failed:
            reason = runner.EQUILIBRIUM_AT_GATE
            result |= {"status": reason, "points": None, "n_points": 0, "failure": {"reason": reason, "details": {}}}
            if at is not None:
                result["at"] = [{"bias": v, "status": runner.SKIPPED, "i_drain": None, "failure": None} for v in at]
        else:
            found = synthetic_points(start, result["i_crit"])
            for k, (v, i_d) in enumerate(found.points):
                add(point + k, {**zero, **entry.bias, cell: v}, i_d, {})
            n = len(found.points)
            result |= {"status": found.status, "points": [point, point + n - 1], "n_points": n, "failure": found.failure}
            if at is not None:
                current = synthetic_current(start, result["i_crit"])
                result["at"] = [{"bias": v, "status": "ok", "i_drain": current(v), "failure": None} for v in at]
            point += n
        results.append(result)
    bad = [r["cell"] for r in results if r["status"] != "ok"]
    failure = {**runner._failure(runner.READ), "details": {"cells": bad}} if bad else None
    status = "failed" if bad else "ok"
    writer.finish_sweep(entry.name, status, failure, read_results=results)
    writer.close(status)
    return results


def test_읽기_항목_선언은_스윕_키가_null이고_격자가_없다():
    structure = load_structure(READ3)
    entry = structure.solve[0]

    run = runner._Run(None, structure, Path("."), "", mesh="base", role="primary", parallel={})
    declaration = runner._read_declaration(entry)

    assert run.grids == {}
    assert {key: declaration[key] for key in SWEEP_DECLARATION_KEYS} == {
        **dict.fromkeys(SWEEP_DECLARATION_KEYS), "name": entry.name
    }
    assert declaration["segments"] is None
    assert declaration["bias"] == entry.bias
    assert declaration["read"] == {"cells": entry.read.cells, "start": entry.read.start}


def test_읽기_항목이_writer에서_reader로_왕복한다(tmp_path):
    structure = load_structure(READ3)
    entry = structure.solve[0]
    cells, starts = entry.read.cells, entry.read.start
    failed = cells[1]

    results = write_read_run(tmp_path / "run", structure, failed=frozenset({failed}))

    run = load_run(tmp_path / "run")
    (meta,) = run.meta["sweeps"]
    sweep = run.sweeps[entry.name]
    assert sweep.contact is None
    assert [meta[key] for key in ("contact", "from", "to", "step", "n_requested", "segments")] == [None] * 6
    assert meta["read"] == {"cells": cells, "start": starts, "results": results}
    assert meta["field_points"] == [0]
    assert (meta["status"], meta["failure"]["reason"], meta["failure"]["details"]) == ("failed", runner.READ, {"cells": [failed]})

    # iv 행 = 점 0 + 셀마다의 평가점(실패 셀은 없음), 셀 결과의 points가 그 행을 가리킨다
    expected = {cell: synthetic_points(start, _i_crit(structure, cell)).points
                for cell, start in zip(cells, starts, strict=True) if cell != failed}
    n_points = sum(len(points) for points in expected.values())
    assert meta["n_converged"] == 1 + n_points
    assert sweep.columns["point"].tolist() == list(range(1 + n_points))
    by_cell = {r["cell"]: r for r in results}
    assert (by_cell[failed]["points"], by_cell[failed]["n_points"]) == (None, 0)
    for cell, points in expected.items():
        first, last = by_cell[cell]["points"]
        rows = slice(first, last + 1)  # 점 번호 = 행 번호(빠진 점이 없다)
        assert by_cell[cell]["n_points"] == len(points) == last - first + 1
        assert sweep.columns[f"V_{cell}"][rows].tolist() == [v for v, _ in points]
        assert sweep.columns[f"I_{structure.device.drain}"][rows].tolist() == [i for _, i in points]
        for other, value in entry.bias.items():
            if other != cell:
                assert set(sweep.columns[f"V_{other}"][rows].tolist()) == {value}


def test_스윕_항목에는_read_키가_없고_셀_결과를_받지_않는다(tmp_path):
    structure = load_structure(READ3)
    gate = structure.device.gate
    declaration = {"name": "idvg", "contact": gate, "from": 0.0, "to": 0.1, "step": 0.1, "n_requested": 2}
    writer = _writer(tmp_path / "run", structure, [declaration])

    with pytest.raises(ValueError, match="idvg"):
        writer.finish_sweep("idvg", "ok", None, read_results=[])
    writer.finish_sweep("idvg", "ok")
    writer.close("ok")

    (meta,) = load_run(tmp_path / "run").meta["sweeps"]
    assert "read" not in meta
    assert meta["contact"] == gate


# V_read 목록(read.at, run/target.md 식 T6): string3-read.yaml 셀 시작(−0.69·1.46 V) 사이의 엄격한 오름차순
AT = ["0.6 V", "0.7 V"]


def read3_at() -> Structure:
    data = yaml.safe_load(READ3.read_text(encoding="utf-8"))
    data["solve"][0]["read"]["at"] = AT
    return validate_structure(data, READ3.name)


def test_읽기_항목_선언에_at은_있을_때만_있다():
    plain, with_at = (runner._read_declaration(s.solve[0]) for s in (load_structure(READ3), read3_at()))
    entry = read3_at().solve[0]
    assert "at" not in plain["read"]
    assert with_at["read"] == {"cells": entry.read.cells, "start": entry.read.start, "at": entry.read.at}
    assert {k: v for k, v in with_at.items() if k != "read"} == {k: v for k, v in plain.items() if k != "read"}


def test_V_read_결과가_writer에서_reader로_왕복하고_iv_행은_그대로다(tmp_path):
    structure = read3_at()
    entry = structure.solve[0]
    failed = entry.read.cells[1]

    results = write_read_run(tmp_path / "at", structure, failed=frozenset({failed}))
    write_read_run(tmp_path / "plain", load_structure(READ3), failed=frozenset({failed}))

    run, plain = load_run(tmp_path / "at"), load_run(tmp_path / "plain")
    (meta,), (plain_meta,) = run.meta["sweeps"], plain.meta["sweeps"]
    assert meta["read"] == {"cells": entry.read.cells, "start": entry.read.start, "at": entry.read.at, "results": results}
    assert "at" not in plain_meta["read"] and all("at" not in r for r in plain_meta["read"]["results"])
    by_cell = {r["cell"]: r for r in meta["read"]["results"]}
    assert [a["status"] for a in by_cell[failed]["at"]] == [runner.SKIPPED] * len(AT)
    for cell, start in zip(entry.read.cells, entry.read.start, strict=True):
        if cell != failed:
            current = synthetic_current(start, by_cell[cell]["i_crit"])
            assert [(a["bias"], a["i_drain"]) for a in by_cell[cell]["at"]] == [(v, current(v)) for v in entry.read.at]
    # V_read는 iv 행·점 번호를 만들지 않는다: 행 수·n_converged가 at 없는 실행과 같다
    sweep, plain_sweep = run.sweeps[entry.name], plain.sweeps[entry.name]
    assert meta["n_converged"] == plain_meta["n_converged"]
    assert sweep.columns["point"].tolist() == plain_sweep.columns["point"].tolist()


class _Finished:
    """``_run_read``이 쓰는 writer 메서드만 가진 기록기(점은 버리고 항목 닫기만 남긴다)."""

    def __init__(self) -> None:
        self.calls: list[tuple] = []

    def add_point(self, *args) -> None:
        pass

    def finish_sweep(self, name: str, status: str, failure: dict | None = None, read_results: list[dict] | None = None) -> None:
        self.calls.append((name, status, failure, read_results))


def _cell(cell: str, status: str, at: list[float] | None = None, at_status: tuple[str, ...] = ()) -> dict:
    """가짜 ``_read_cell`` 결과(format.md "셀 읽기(read)" 꼴). at 항목은 at_status 차례."""
    out = {"cell": cell, "status": status, "i_crit": 1e-7, "points": None, "n_points": 0,
           "failure": None if status == "ok" else {"reason": status, "bias": 0.0}}
    if at is not None:
        out["at"] = [
            {"bias": v, "status": s, "i_drain": 1e-6 if s == "ok" else None,
             "failure": None if s in ("ok", runner.SKIPPED) else {"reason": s, "last_converged_bias": 0.0}}
            for v, s in zip(at, at_status, strict=True)
        ]
    return out


def run_read_with(monkeypatch, structure: Structure, cells: list[dict]) -> tuple[bool, bool, str, dict | None, list[dict]]:
    """가짜 ``_read_cell``(셀 결과 ``cells``)로 진짜 ``_run_read``를 돌린다(DEVSIM 없음).

    (이어 풀 수 있는지, 실행 failed, 항목 status, 항목 failure, 셀 결과)를 돌려준다.
    """
    run = runner._Run(None, structure, Path("."), "", mesh="base", role="primary", parallel={})
    run.info = SimpleNamespace(contacts=[c.name for c in structure.contacts], device="device")
    run.state = {}
    run.writer = _Finished()
    run._solve = lambda maximum_iterations: SolveOutcome(converged=True, iterations=1)
    run._record = lambda *args: None
    run._read_cell = lambda entry, k, first: cells[k]
    monkeypatch.setattr(runner, "set_bias", lambda *args: None)
    for name in ("restore_solution", "currents", "fields"):
        monkeypatch.setattr(runner.extract, name, lambda *args: {})
    proceed = run._run_read(structure.solve[0])
    ((_, status, failure, results),) = run.writer.calls
    return proceed, run.failed, status, failure, results


def test_V_read_실패만_있어도_항목이_실패하고_details에_at이_남는다(monkeypatch):
    structure = read3_at()
    entry = structure.solve[0]
    at, (c0, c1, c2) = entry.read.at, entry.read.cells
    cells = [_cell(c0, "ok", at, ("ok", "ok")), _cell(c1, "ok", at, ("ok", "min_step")), _cell(c2, "ok", at, ("max_retries", "ok"))]

    proceed, failed, status, failure, results = run_read_with(monkeypatch, structure, cells)

    assert (proceed, failed, status, results) == (True, True, "failed", cells)
    assert failure == {**runner._failure(runner.READ), "details": {"cells": [], "at": [{"cell": c1, "bias": at[1]}, {"cell": c2, "bias": at[0]}]}}


def test_skipped_V_read는_실패로_세지_않는다(monkeypatch):
    structure = read3_at()
    entry = structure.solve[0]
    at, (c0, c1, c2) = entry.read.at, entry.read.cells
    skipped = (runner.SKIPPED,) * len(at)
    cells = [_cell(c0, "solve_failed", at, skipped), _cell(c1, "ok", at, ("ok", "ok")), _cell(c2, "ok", at, ("ok", "ok"))]

    _, failed, status, failure, _ = run_read_with(monkeypatch, structure, cells)

    assert (failed, status) == (True, "failed")
    assert failure["details"] == {"cells": [c0]}

    ok = [_cell(c, "ok", at, ("ok", "ok")) for c in entry.read.cells]
    assert run_read_with(monkeypatch, structure, ok)[1:4] == (False, "ok", None)


def test_at이_없으면_실패_규칙과_details가_그대로다(monkeypatch):
    structure = load_structure(READ3)
    c0, c1, c2 = structure.solve[0].read.cells

    assert run_read_with(monkeypatch, structure, [_cell(c, "ok") for c in (c0, c1, c2)])[1:4] == (False, "ok", None)
    _, failed, status, failure, _ = run_read_with(monkeypatch, structure, [_cell(c0, "ok"), _cell(c1, "max_points"), _cell(c2, "ok")])
    assert (failed, status, failure) == (True, "failed", {**runner._failure(runner.READ), "details": {"cells": [c1]}})


@pytest.mark.slow
def test_WL1_읽기_자식을_sim_run으로_읽는다(tmp_path, capsys):
    rule = StringRule(n_wl=1, charges=(-1e19,), selected=0, read=(0,))
    source = tmp_path / "read1.yaml"
    source.write_text(string_yaml(MACARONI, rule), encoding="utf-8")
    structure = load_structure(source)
    entry = structure.solve[0]
    (cell,), (start,) = entry.read.cells, entry.read.start

    assert cli.main(["run", str(source), "--out", str(tmp_path / "out")]) == 0

    run = load_run(tmp_path / "out" / structure.name)
    (meta,) = run.meta["sweeps"]
    (result,) = meta["read"]["results"]
    n = result["n_points"]
    assert (run.meta["status"], meta["status"], meta["failure"]) == ("ok", "ok", None)
    assert (result["cell"], result["status"], result["failure"]) == (cell, "ok", None)
    assert result["points"] == [1, n]
    assert result["i_crit"] == critical_current(run.device["L"], run.device["W"])

    # iv 행 = 점 0 + 평가점. 필드는 점 0만이고, 평가점은 bias에서 그 셀만 평가 전압이다
    columns = run.sweeps[entry.name].columns
    assert columns["point"].tolist() == list(range(1 + n))
    assert (meta["n_converged"], meta["field_points"]) == (1 + n, [0])
    assert columns[f"V_{cell}"][1] == start
    drain = structure.device.drain
    assert set(columns[f"V_{drain}"][1:].tolist()) == {entry.bias[drain]}
    i_d = columns[f"I_{drain}"][1:]
    assert i_d.min() < result["i_crit"] <= i_d.max()  # ok면 평가점이 I_crit를 끼운다

    # solver_log: WL1은 통과 WL이 없어 @pass 행이 없고, 평가점마다 그 전압에서 수렴한 point 행이 하나씩 있다
    log = run.solver_log()
    totals = (log["region"] == "") & (log["sweep"] == entry.name)
    assert runner.PASS_CONTACT not in set(log["contact"].tolist())
    assert log["converged"][totals & (log["point"] == 0)].tolist() == [True]
    evaluated = totals & (log["point"] >= 1)
    assert log["point"][evaluated].tolist() == list(range(1, 1 + n))
    assert log["converged"][evaluated].all()
    assert set(log["contact"][evaluated].tolist()) == {cell}
    assert log["bias"][evaluated].tolist() == columns[f"V_{cell}"][1:].tolist()

    # 결과 소비(할 일 4): extract.json 셀 V_th = 평가점을 셀 전압 순으로 정렬한 정전류법, 카드·리포트·출력 줄
    run_dir = tmp_path / "out" / structure.name
    order = np.argsort(columns[f"V_{cell}"][1:])
    vth, _ = threshold_voltage(columns[f"V_{cell}"][1:][order], i_d[order], result["i_crit"])
    (read,) = json.loads((run_dir / "extract.json").read_text(encoding="utf-8"))["reads"][entry.name]["cells"]
    assert read["vth"]["value"] == vth
    cards = {c["id"]: c["passed"] for c in json.loads((run_dir / "verify.json").read_text(encoding="utf-8"))["cards"]}
    assert [cards[key] for key in ("S3-3", "S3-4", "SM1-2")] == [True, True, True]
    assert 'id="reads"' in (run_dir / "report.html").read_text(encoding="utf-8")
    assert f"읽기 {entry.name}: ok, 셀 1/1(평가 {n}점)" in capsys.readouterr().out
