"""동작 시퀀스 항목의 결과 추출(멀티셀 M5 할 일 7, format.md "동작 시퀀스(sequence)"). DEVSIM 없음.

writer API로 만든 합성 sequence 실행 폴더에서 extract.json ``sequences``(체크포인트 V_th·window·retention_loss_ratio·fn_fit)를
입력에서 식으로 다시 계산해 대조하고, reader의 seq.csv·체크포인트 npz 읽기와 오류 문구를 본다. sequence 없는 실행의 extract.json에는
``sequences`` 키가 없다.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest
import yaml
from test_extract_read import _fill_run_meta
from test_runner_read import MARGIN, synthetic_points
from test_writer_sequence import FN_TINY, REGION, _declaration, _writer

from opentcad.results import ResultsError, load_run
from opentcad.results.extraction import (
    ExtractionError,
    critical_current,
    extract_run,
    fn_fit,
    threshold_voltage,
    write_extraction,
)
from opentcad.structure import Structure
from opentcad.structure.geometry import cell_geometry
from opentcad.structure.validate import validate_structure

# read(0) → program(1) → read(2) → retain(3) → read(4) → erase(5) → read(6)
OPS = [
    {"op": "read"},
    {"op": "program", "gate": "18 V", "t": "1e-4 s", "checkpoints": "none"},
    {"op": "read"},
    {"op": "retain", "gate": "0 V", "t": "1e4 s", "checkpoints": "none"},
    {"op": "read"},
    {"op": "erase", "gate": "-16 V", "t": "1e-3 s", "checkpoints": "none"},
    {"op": "read"},
]
READ_OPS = (0, 2, 4, 6)
# 읽기마다의 시작 전압(합성 곡선의 V_th = start + MARGIN)
STARTS = (-0.5, 1.0, 0.4, -0.6)
N_PROGRAM = 12
# 걸음의 전계 [V/cm]와 η: 줄어드는 전계(프로그램이 진행될수록 장벽이 쌓인다)와 걸음마다 조금씩 다른 η
E_CENTER = np.linspace(1.4e7, 0.9e7, N_PROGRAM)
ETA = 0.90 + 0.01 * np.arange(N_PROGRAM)
# 합성 Σλ(C): program 끝 = RETAIN_START, retain 끝 = ERASE_START
RETAIN_START, ERASE_START = -3.0e-18, -2.1e-18
RETAIN_LOSS = 1.0 - ERASE_START / RETAIN_START


def _structure(path: Path) -> Structure:
    data = yaml.safe_load(FN_TINY.read_text(encoding="utf-8"))
    data["solve"][0]["sequence"]["ops"] = OPS
    path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return validate_structure(data, path.name)


def _row(step: int, op_index: int, op: str, v_gate: float, q_start: float, i_total: float, e_center: float) -> dict:
    return {"step": step, "op_index": op_index, "op": op, "t_op": 1e-6 * step, "t_total": 1e-6 * (step + 10 * op_index),
            "dt": 1e-6, "v_gate": v_gate, "q_start": q_start, "i_total": i_total, "i_end": i_total, "e_center": e_center,
            "e_max": e_center * 1.1, "iterations": 4}


def _step_rows(structure: Structure, a: float, b: float, r_a: float, length: float) -> list[dict]:
    """program 걸음: i_total = −η·2π r_a L·A E² exp(−B/E)(식 F1). retain·erase 걸음은 Σλ만 정한 값이다."""
    rows = []
    for n in range(N_PROGRAM):
        i_total = -ETA[n] * 2.0 * math.pi * r_a * length * a * E_CENTER[n] ** 2 * math.exp(-b / E_CENTER[n])
        rows.append(_row(n, 1, "program", 18.0, RETAIN_START * n / N_PROGRAM, i_total, E_CENTER[n]))
    for n, q in enumerate((RETAIN_START, RETAIN_START * 0.95, RETAIN_START * 0.9)):
        rows.append(_row(n, 3, "retain", 0.0, q, 0.0, 1e5))
    for n, q in enumerate((ERASE_START, ERASE_START * 0.5, 0.0)):
        rows.append(_row(n, 5, "erase", -16.0, q, 1e-9, -1e7))
    return rows


def write_sequence_run(path: Path, structure: Structure) -> dict:
    """합성 sequence 실행 폴더(점 0, 읽기 넷의 평가점, 걸음, 체크포인트 넷)와 기대값 재료를 돌려준다."""
    entry = structure.solve[0]
    spec, drain, source = entry.sequence, structure.device.drain, structure.device.source
    zero = {c.name: 0.0 for c in structure.contacts}
    declaration = _declaration(structure)
    writer = _writer(path, structure, [declaration])

    def add(point: int, bias: dict, i_d: float, fields: dict) -> None:
        currents = {name: (0.0, 0.0, 0.0) for name in zero}
        currents[drain], currents[source] = (i_d, 0.0, i_d), (-i_d, 0.0, -i_d)
        writer.add_point(entry.name, point, bias, currents, fields)

    add(0, zero, 0.0, {REGION: {"Potential": np.zeros(5)}})
    g = cell_geometry(structure, spec.cell)
    i_crit = critical_current(g.L, g.W)
    model = declaration["sequence"]["model"]
    r_a = next(r.x[1] for r in structure.regions if r.name == "ch")
    rows = _step_rows(structure, model["A"], model["B"], r_a, g.L)
    for row in rows:
        writer.add_sequence_step(entry.name, row)
    q_total = {0: 0.0, 2: RETAIN_START, 4: ERASE_START, 6: 0.1 * ERASE_START}
    checkpoints, vth, point = [], {}, 1
    for index, (op_index, start) in enumerate(zip(READ_OPS, STARTS, strict=True)):
        found = synthetic_points(start, i_crit)
        for k, (v, i_d) in enumerate(found.points):
            add(point + k, {**zero, **entry.bias, spec.cell: v}, i_d, {})
        n = len(found.points)
        evaluated = sorted(found.points)
        vth[index] = threshold_voltage(np.array([p[0] for p in evaluated]), np.array([p[1] for p in evaluated]), i_crit)[0]
        z = np.linspace(0.0, g.L, 4)
        writer.add_checkpoint(entry.name, index, {"z": z, "lambda": np.full(4, q_total[op_index] / 4), "e_a": np.full(4, 1e6)})
        checkpoints.append({
            "index": index, "op_index": op_index, "t_op": None, "q_total": q_total[op_index], "identity_rel": 0.0,
            "start": start, "tries": 1,
            "result": {"cell": spec.cell, "i_crit": i_crit, "status": found.status, "points": [point, point + n - 1], "n_points": n,
                       "failure": found.failure},
        })
        point += n
    writer.finish_sweep(entry.name, "ok", None, checkpoints=checkpoints, v0=[None] * len(OPS))
    writer.close("ok")
    return {"rows": rows, "vth": vth, "i_crit": i_crit, "model": model, "r_a": r_a, "length": g.L, "q_total": q_total}


@pytest.fixture(scope="module")
def sequence_run(tmp_path_factory) -> tuple[Path, Structure, dict]:
    tmp = tmp_path_factory.mktemp("seqx")
    structure = _structure(tmp / "fn-tiny-seq.yaml")
    written = write_sequence_run(tmp / "run", structure)
    _fill_run_meta(tmp / "run", structure)
    write_extraction(tmp / "run")
    return tmp / "run", structure, written


def _sequence(run_dir: Path, structure: Structure) -> dict:
    return json.loads((run_dir / "extract.json").read_text(encoding="utf-8"))["sequences"][structure.solve[0].name]


def test_체크포인트_V_th와_window와_retention을_입력에서_다시_계산해_대조한다(sequence_run):
    run_dir, structure, written = sequence_run
    seq = _sequence(run_dir, structure)
    vth = written["vth"]

    assert (seq["cell"], seq["i_crit"], seq["v_d"]) == (structure.solve[0].sequence.cell, written["i_crit"],
                                                       structure.solve[0].bias["drain"])
    assert [(c["index"], c["op_index"], c["op"], c["q_total"]) for c in seq["checkpoints"]] == [
        (k, op, OPS[op]["op"], written["q_total"][op]) for k, op in enumerate(READ_OPS)]
    for k, checkpoint in enumerate(seq["checkpoints"]):
        assert checkpoint["vth"]["value"] == vth[k]
    assert seq["vth0"] == vth[0]
    assert seq["window"]["program"] == pytest.approx(vth[1] - vth[0], abs=1e-12)
    assert seq["window"]["erase"] == pytest.approx(vth[3] - vth[2], abs=1e-12)
    assert seq["retention_loss_ratio"] == pytest.approx(RETAIN_LOSS, abs=1e-12)


def test_fn_fit은_첫_program_op_걸음의_최소제곱과_η_범위다(sequence_run):
    run_dir, structure, written = sequence_run
    fit = _sequence(run_dir, structure)["fn_fit"]
    a, b = written["model"]["A"], written["model"]["B"]
    x = 1.0 / E_CENTER
    y = np.log(ETA * 2.0 * math.pi * written["r_a"] * written["length"] * a) - b * x  # ln(|I|/E²), 식 F1
    slope = np.sum((x - x.mean()) * (y - y.mean())) / np.sum((x - x.mean()) ** 2)

    assert fit["n"] == N_PROGRAM
    assert fit["slope"] == pytest.approx(slope, rel=1e-9)
    assert fit["slope_rel_error"] == pytest.approx(slope / -b - 1.0, rel=1e-9, abs=1e-12)
    assert fit["eta"] == pytest.approx([ETA.min(), ETA.max()], rel=1e-9)
    assert fit["e_range"] == pytest.approx([E_CENTER.min(), E_CENTER.max()], rel=1e-12)


def test_fn_fit은_걸음이_3개_미만이면_ExtractionError다():
    with pytest.raises(ExtractionError, match="3개 미만"):
        fn_fit([1e7, 1.1e7], [-1e-9, -2e-9], a=1e-6, b=2e8, r_a=2e-6, length=1e-5)


def test_reader가_seq_csv와_체크포인트를_읽는다(sequence_run):
    run_dir, structure, written = sequence_run
    name = structure.solve[0].name
    run = load_run(run_dir)
    series = run.sequence_series(name)

    assert series["op"].tolist() == [r["op"] for r in written["rows"]]
    assert series["op_index"].dtype == np.int64
    for key in ("q_start", "i_total", "e_center", "dt"):
        assert series[key].tolist() == [r[key] for r in written["rows"]]
    ckpt = run.checkpoint(name, 2)
    assert sorted(ckpt) == ["e_a", "lambda", "z"]
    assert ckpt["lambda"].sum() == pytest.approx(written["q_total"][4], rel=1e-12)


def test_seq_csv나_체크포인트가_없으면_ResultsError가_파일_이름을_적는다(sequence_run, tmp_path):
    run_dir, structure, _ = sequence_run
    name = structure.solve[0].name
    run = load_run(run_dir)
    (copy := tmp_path / "run").mkdir()
    for item in run_dir.iterdir():
        if item.is_file():
            (copy / item.name).write_bytes(item.read_bytes())

    with pytest.raises(ResultsError, match=rf"{name}\.ckpt.*99\.npz"):
        run.checkpoint(name, 99)
    (copy / f"{name}.seq.csv").unlink()
    with pytest.raises(ResultsError, match=rf"{name}\.seq\.csv.*가리키는 파일이 없다"):
        load_run(copy)


def test_sequence_없는_실행의_extract에는_sequences_키가_없다(tmp_path, sequence_run):
    structure = sequence_run[1]
    gate = structure.device.gate
    declaration = {"name": "idvg", "contact": gate, "from": 0.0, "to": 0.1, "step": 0.1, "n_requested": 2}
    writer = _writer(tmp_path / "run", structure, [declaration])
    writer.finish_sweep("idvg", "ok")
    writer.close("ok")
    _fill_run_meta(tmp_path / "run", structure)

    doc = extract_run(load_run(tmp_path / "run"))

    assert "sequences" not in doc
    assert list(doc["sweeps"]) == ["idvg"]
