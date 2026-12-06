"""동작 시퀀스 항목의 결과 쓰기와 기존 소비자 분기(멀티셀 M5 할 일 14, 정한 사양 S-4). DEVSIM 없음.

writer API(``sequence`` 선언 펼침, ``add_sequence_step``, ``add_checkpoint``, ``finish_sweep(checkpoints=, v0=)``)로 합성 sequence
실행 폴더를 만들고 reader가 읽는지, seq.csv가 없으면 ResultsError인지, extract·카드·리포트·``sim run`` 요약이 예외 없이 끝나고
S3 카드가 해당 없음 또는 통과인지 본다. sequence 없는 실행의 run.json 키·파일은 그대로다.
"""

from __future__ import annotations

import csv
import json
import math
from argparse import Namespace
from pathlib import Path

import numpy as np
import pytest
import yaml
from test_extract_read import _fill_run_meta
from test_runner_read import synthetic_points

from opentcad import cli, pipeline
from opentcad.physics.fn_tunneling import fn_coefficients
from opentcad.report import build_report
from opentcad.results import ResultsError, RunWriter, load_run
from opentcad.results.extraction import critical_current, write_extraction
from opentcad.results.writer import CHECKPOINT_ARRAYS, SEQUENCE_COLUMNS
from opentcad.structure import Structure
from opentcad.structure.geometry import cell_geometry
from opentcad.structure.validate import validate_structure
from opentcad.verify import run_cards, write_verify

FN_TINY = Path(__file__).resolve().parent / "data" / "multicell" / "fn-tiny.yaml"
REGION = "ch"
# 읽기 → program(체크포인트 없음) → 읽기: 읽기 체크포인트 둘(ops[0]과 ops[2])
OPS = [{"op": "read"}, {"op": "program", "gate": "10 V", "t": "2e-10 s", "checkpoints": "none"}, {"op": "read"}]
# 합성 걸음 시각(s): program op 하나의 두 걸음
STEP_TIMES = (1e-10, 2e-10)
# sequence 없는 실행의 run.json 최상위·스윕 항목 키(변경 전 writer._flush_meta·RunWriter.__init__가 쓰던 것)
TOP_KEYS = {"schema_version", "kind", "name", "solver", "role", "dimension", "device", "status", "units", "current_method",
            "precision", "solver_settings", "parallel", "temperature", "parameters", "structure", "mesh", "fields", "sweeps",
            "children", "diagnostics", "provenance"}
SWEEP_KEYS = {"name", "contact", "from", "to", "step", "n_requested", "bias", "segments", "field_points", "n_converged",
              "status", "failure", "iv", "fields_dir"}


def _structure(path: Path) -> Structure:
    """fn-tiny.yaml에 program op를 더한 사본을 path에 쓰고 검사한 구조를 돌려준다(``sim run`` 요약 시험이 파일을 읽는다)."""
    data = yaml.safe_load(FN_TINY.read_text(encoding="utf-8"))
    data["solve"][0]["sequence"]["ops"] = OPS
    path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return validate_structure(data, path.name)


def _region(structure: Structure, n: int = 5) -> dict[str, np.ndarray]:
    """구조 영역 전체(r·z 범위)를 덮는 직사각형 네 꼭짓점 + 가운데 점(단면 맵이 그릴 수 있는 삼각형 넷)."""
    x0, x1 = min(r.x[0] for r in structure.regions), max(r.x[1] for r in structure.regions)
    y0, y1 = min(r.y[0] for r in structure.regions), max(r.y[1] for r in structure.regions)
    coords = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1], [(x0 + x1) / 2, (y0 + y1) / 2]])
    edges = np.array([[0, 1], [1, 2], [2, 3], [3, 0], [0, 4], [1, 4], [2, 4], [3, 4]])
    return {
        "coords": coords, "edges": edges, "elements": np.array([[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]]),
        "NodeVolume": np.full(n, 1e-18), "EdgeCouple": np.ones(len(edges)),
        "EdgeLength": np.linalg.norm(coords[edges[:, 1]] - coords[edges[:, 0]], axis=1),
        "NetDoping": np.zeros(n), "Donors": np.zeros(n), "Acceptors": np.zeros(n),
    }


def _writer(path: Path, structure: Structure, sweeps: list[dict]) -> RunWriter:
    writer = RunWriter(path, {
        "name": structure.name, "solver": "devsim", "role": "primary", "dimension": 2,
        "units": {"length": "cm", "potential": "V", "concentration": "cm^-3",
                  "edge_current_density": "A/cm^2", "terminal_current": "A"},
        "current_method": "contact_current", "sweeps": sweeps,
    })
    writer.write_mesh({REGION: _region(structure)},
                      {c.name: {REGION: np.array([k])} for k, c in enumerate(structure.contacts)},
                      region_materials={REGION: "Si"}, contact_types={c.name: c.type for c in structure.contacts})
    return writer


def _declaration(structure: Structure) -> dict:
    """S-4 꼴 sequence 항목 선언(스윕 키 null + sequence). model A·B는 구조 tunneling에서 fn_coefficients(식 F2)로."""
    entry = structure.solve[0]
    spec = entry.sequence
    a, b = fn_coefficients(spec.tunneling.barrier, spec.tunneling.mass)
    return {
        **dict.fromkeys(("contact", "from", "to", "step", "n_requested", "segments")), "name": entry.name,
        "bias": dict(entry.bias),
        "sequence": {
            "cell": spec.cell, "start": spec.start, "ops": [op.model_dump(exclude_none=True) for op in spec.ops],
            "model": {"A": a, "B": b, "barrier": spec.tunneling.barrier, "mass": spec.tunneling.mass,
                      "dvth_max": spec.dvth_max, "integrator": "heun"},
        },
    }


def _snapshot_lambda(index: int) -> np.ndarray:
    """체크포인트 index의 합성 칸 전하 λ_j(C)."""
    return -np.arange(4) * 1e-19 * index


def _step_rows(structure: Structure) -> list[dict]:
    """program op(ops[1])의 합성 걸음 행. 값은 .17g 왕복을 보려고 유리수가 아닌 실수를 쓴다.

    i_end는 op 적분 Σ½(i_total + i_end)dt(식 F6)가 뒤 read 체크포인트(index 1)의 Σλ과 같게 정한다(SM5-2a 전하 항등식).
    """
    gate = structure.solve[0].sequence.ops[1].gate
    i_total = -math.e * 1e-9
    i_end = 2.0 * float(_snapshot_lambda(1).sum()) / STEP_TIMES[-1] - i_total
    rows, previous = [], 0.0
    for k, t in enumerate(STEP_TIMES):
        rows.append({"step": k, "op_index": 1, "op": "program", "t_op": t, "t_total": t, "dt": t - previous,
                     "v_gate": gate, "q_start": -math.pi * 1e-19 * k, "i_total": i_total, "i_end": i_end,
                     "e_center": 1e7 / 3.0, "e_max": 1e7 / 2.9, "iterations": 3})
        previous = t
    return rows


def write_sequence_run(path: Path, structure: Structure) -> dict:
    """합성 sequence 실행 폴더(점 0 + 읽기 둘의 평가점, 걸음 둘, 체크포인트 둘)를 쓰고 쓴 값을 돌려준다."""
    entry = structure.solve[0]
    spec, drain, source = entry.sequence, structure.device.drain, structure.device.source
    zero = {c.name: 0.0 for c in structure.contacts}
    writer = _writer(path, structure, [_declaration(structure)])

    def add(point: int, bias: dict[str, float], i_d: float, fields: dict) -> None:
        currents = {name: (0.0, 0.0, 0.0) for name in zero}
        currents[drain], currents[source] = (i_d, 0.0, i_d), (-i_d, 0.0, -i_d)
        writer.add_point(entry.name, point, bias, currents, fields)

    add(0, zero, 0.0, {REGION: {"Potential": np.zeros(5)}})
    g = cell_geometry(structure, spec.cell)
    i_crit = critical_current(g.L, g.W)
    rows = _step_rows(structure)
    snapshots = {}
    checkpoints, point = [], 1
    for index, (op_index, start) in enumerate(((0, spec.start), (2, spec.start + 0.25))):
        if op_index == 2:
            for row in rows:
                writer.add_sequence_step(entry.name, row)
        found = synthetic_points(start, i_crit)
        for k, (v, i_d) in enumerate(found.points):
            add(point + k, {**zero, **entry.bias, spec.cell: v}, i_d, {})
        n = len(found.points)
        z = np.linspace(0.0, g.L, 4)
        snapshots[index] = {"z": z, "lambda": _snapshot_lambda(index), "e_a": np.full(4, 1e6 * (index + 1))}
        writer.add_checkpoint(entry.name, index, snapshots[index])
        checkpoints.append({
            "index": index, "op_index": op_index, "t_op": None, "q_total": float(snapshots[index]["lambda"].sum()),
            "identity_rel": 0.0, "start": start, "tries": 1,
            "result": {"status": found.status, "points": [point, point + n - 1], "n_points": n, "failure": found.failure},
        })
        point += n
    v0 = [None, spec.ops[1].gate - rows[0]["e_center"] * 1e-6, None]
    writer.finish_sweep(entry.name, "ok", None, checkpoints=checkpoints, v0=v0)
    writer.close("ok")
    return {"rows": rows, "checkpoints": checkpoints, "snapshots": snapshots, "v0": v0, "n_points": point}


@pytest.fixture(scope="module")
def sequence_run(tmp_path_factory) -> tuple[Path, Structure, dict]:
    """합성 sequence 실행 폴더(device·structure를 채우고 extract·verify·report까지 쓴다), 구조, 쓴 값."""
    tmp = tmp_path_factory.mktemp("seq")
    structure = _structure(tmp / "fn-tiny-seq.yaml")
    run_dir = tmp / "run"
    written = write_sequence_run(run_dir, structure)
    _fill_run_meta(run_dir, structure)
    write_extraction(run_dir)
    write_verify(run_dir, run_cards(run_dir))
    build_report(run_dir)
    return run_dir, structure, written


def test_sequence_항목이_writer에서_reader로_왕복한다(sequence_run):
    run_dir, structure, written = sequence_run
    entry = structure.solve[0]
    run = load_run(run_dir)
    (meta,) = run.meta["sweeps"]

    assert [meta[key] for key in ("contact", "from", "to", "step", "n_requested", "segments")] == [None] * 6
    assert "read" not in meta
    sequence = meta["sequence"]
    assert list(sequence) == ["cell", "start", "ops", "model", "series", "checkpoints"]
    assert (sequence["cell"], sequence["start"], sequence["series"]) == (entry.sequence.cell, entry.sequence.start,
                                                                          f"{entry.name}.seq.csv")
    a, b = fn_coefficients(entry.sequence.tunneling.barrier, entry.sequence.tunneling.mass)
    assert (sequence["model"]["A"], sequence["model"]["B"], sequence["model"]["v0"]) == (a, b, written["v0"])
    assert sequence["checkpoints"] == written["checkpoints"]

    # iv.csv = 점 0 + 읽기 평가점(점 번호는 항목 안에서 이어 센다), n_converged 교차 검사를 지난다
    assert run.sweeps[entry.name].contact is None
    assert run.sweeps[entry.name].columns["point"].tolist() == list(range(written["n_points"]))
    assert meta["n_converged"] == written["n_points"]

    with (run_dir / sequence["series"]).open(encoding="utf-8", newline="") as fh:
        header, *body = list(csv.reader(fh))
    assert tuple(header) == SEQUENCE_COLUMNS
    assert len(body) == len(written["rows"])
    for line, row in zip(body, written["rows"], strict=True):
        for name, text in zip(SEQUENCE_COLUMNS, line, strict=True):
            assert (text if name == "op" else float(text)) == row[name]

    for index, arrays in written["snapshots"].items():
        with np.load(run_dir / f"{entry.name}.ckpt" / f"{index}.npz", allow_pickle=False) as npz:
            assert sorted(npz.files) == sorted(CHECKPOINT_ARRAYS)
            for key in CHECKPOINT_ARRAYS:
                assert np.array_equal(npz[key], arrays[key])


def test_seq_csv가_없으면_reader가_파일_이름과_함께_ResultsError를_낸다(sequence_run, tmp_path):
    run_dir, structure, _ = sequence_run
    series = f"{structure.solve[0].name}.seq.csv"
    copy = tmp_path / "run"
    copy.mkdir()
    for item in run_dir.iterdir():
        if item.is_file() and item.name != series:
            (copy / item.name).write_bytes(item.read_bytes())

    with pytest.raises(ResultsError, match=series.replace(".", r"\.")):
        load_run(copy)


def test_sequence_실행에서_카드는_해당_없음_또는_통과이고_S3_3은_점_0을_판정한다(sequence_run):
    run_dir, _, _ = sequence_run
    cards = {c["id"]: c for c in json.loads((run_dir / "verify.json").read_text(encoding="utf-8"))["cards"]}
    extract = json.loads((run_dir / "extract.json").read_text(encoding="utf-8"))

    assert all(card["passed"] in (None, True) for card in cards.values())
    assert cards["S3-3"]["passed"] is True
    assert (extract["sweeps"], extract["linear_sweep"], "reads" in extract) == ({}, None, False)


def test_sequence_실행의_리포트와_sim_run_요약이_sequence_항목을_적는다(sequence_run, monkeypatch, capsys):
    run_dir, structure, written = sequence_run
    entry = structure.solve[0]
    html = (run_dir / "report.html").read_text(encoding="utf-8")
    meta = load_run(run_dir).meta
    n_checkpoints = len(written["checkpoints"])

    assert f"시퀀스 {entry.sequence.cell} · read → program → read · 체크포인트 {n_checkpoints}" in html
    assert 'alt="|I_d|–V_g 로그 그래프"' not in html  # 곡선 그림 대신 한 줄(읽기 실행과 같다)

    monkeypatch.setattr(pipeline, "run_one", lambda *args, **kwargs: (meta, [], run_dir / "report.html"))
    yaml_path = run_dir.parent / "fn-tiny-seq.yaml"
    code = cli._run(Namespace(structure=str(yaml_path), out=str(run_dir.parent / "out"), mesh_check=False, threads=None))

    assert code == pipeline.exit_code("ok", [], False)
    counts = f"op {len(entry.sequence.ops)}개, 읽기 {n_checkpoints}/{n_checkpoints}"
    assert f"시퀀스 {entry.name}: ok, {counts}(평가 {written['n_points']}점)" in capsys.readouterr().out
    assert cli._sweep_points(meta["sweeps"][0]) == f"시퀀스 {counts}, {written['n_points']}점"


def test_sequence_없는_실행은_run_json_키와_파일이_그대로다(tmp_path):
    structure = _structure(tmp_path / "fn-tiny-seq.yaml")
    declaration = {"name": "idvg", "contact": structure.device.gate, "from": 0.0, "to": 0.1, "step": 0.1, "n_requested": 2}
    writer = _writer(tmp_path / "run", structure, [declaration])
    with pytest.raises(ValueError, match="idvg"):
        writer.add_sequence_step("idvg", {})
    with pytest.raises(ValueError, match="idvg"):
        writer.finish_sweep("idvg", "ok", checkpoints=[])
    writer.finish_sweep("idvg", "ok")
    writer.close("ok")

    doc = json.loads((tmp_path / "run" / "run.json").read_text(encoding="utf-8"))
    assert set(doc) == TOP_KEYS
    assert set(doc["sweeps"][0]) == SWEEP_KEYS
    assert sorted(p.name for p in (tmp_path / "run").iterdir()) == ["idvg.iv.csv", "mesh.npz", "run.json", "solver_log.csv"]


def test_writer는_틀린_걸음_행과_체크포인트를_거부한다(tmp_path):
    structure = _structure(tmp_path / "fn-tiny-seq.yaml")
    name = structure.solve[0].name
    writer = _writer(tmp_path / "run", structure, [_declaration(structure)])
    row = _step_rows(structure)[0]
    arrays = {"z": np.zeros(3), "lambda": np.zeros(3), "e_a": np.zeros(3)}

    with pytest.raises(ValueError, match="seq.csv"):
        writer.add_sequence_step(name, {k: v for k, v in row.items() if k != "dt"})
    with pytest.raises(ValueError, match="길이"):
        writer.add_checkpoint(name, 0, {**arrays, "e_a": np.zeros(2)})
    writer.add_checkpoint(name, 0, arrays)
    with pytest.raises(ValueError, match="이미"):
        writer.add_checkpoint(name, 0, arrays)
    with pytest.raises(ValueError, match="v0"):
        writer.finish_sweep(name, "ok", v0=[None])
    writer.finish_sweep(name, "ok")  # 걸음이 없어도 머리줄만 있는 seq.csv를 남긴다

    with (tmp_path / "run" / f"{name}.seq.csv").open(encoding="utf-8", newline="") as fh:
        assert [tuple(r) for r in csv.reader(fh)] == [SEQUENCE_COLUMNS]
