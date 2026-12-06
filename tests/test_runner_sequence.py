"""동작 시퀀스 러너 루프(멀티셀 M5 할 일 5, 정한 사양 S-3·S-4).

기본 묶음(DEVSIM 없음): 칸 기하(``run/sequence.py``, fn_tunneling.md 식 F4·F5)를 합성 좌표로, 층 영역 찾기와 run.json
sequence 선언(model A·B = 식 F2)을 구조 입력으로 본다.
slow(``-k loop``): 읽기 없는 fn-tiny-loop을 프로세스 안(스레드 1)과 ``sim run --threads 4`` 하위 프로세스로 한 번씩 풀어
status ok, seq.csv 걸음 행, 전하 적분 항등식(식 F6), DEVSIM FixedCharge·Pappus 합 = Σλ(식 F5), 두 실행의 seq.csv 바이트를 본다.
slow(``-k read``): fn-tiny(읽기 둘 + decade 체크포인트)를 ``sim run``(프로세스 안, 스레드 1)으로 풀어 체크포인트 읽기·시작 전압 규칙·
점 번호를, 같은 구조의 read 항목과 초기 V_th를, ``_restart_ramped``를 실패하게 바꾼 실행으로 재시도·``skipped`` 규칙(S-3)을 본다.
"""

from __future__ import annotations

import csv
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad import cli
from opentcad.engine import load_devsim
from opentcad.physics import assemble, cylindrical, fn_tunneling, poisson
from opentcad.physics.fn_tunneling import CylStack, fn_coefficients
from opentcad.physics.params import CONSTANTS, MATERIAL_CLASS
from opentcad.results import extraction, load_run
from opentcad.run import run_structure, runner, sequence
from opentcad.run.device import structure_spec
from opentcad.structure import load_structure
from opentcad.structure.validate import validate_structure
from opentcad.verify.analytic import fn_stack_from_meta

REPO = Path(__file__).resolve().parent.parent
FN_TINY_LOOP = Path(__file__).resolve().parent / "data" / "multicell" / "fn-tiny-loop.yaml"
FN_TINY = FN_TINY_LOOP.with_name("fn-tiny.yaml")
SUBPROCESS_TIMEOUT_S = 600
Q = CONSTANTS["q"].value


# --- 기본 묶음: 칸 기하 -------------------------------------------------------------------------

# 합성 원통 스택(cm): 터널 산화막 r_a..r_c, 트랩층 r_c..r_n. 유전율은 칸 기하에 쓰이지 않는다.
STACK = CylStack(r_a=25e-7, r_c=30e-7, r_n=36e-7, r_g=44e-7, eps_tunnel=3.9, eps_trap=7.5, eps_block=3.9)
Z = np.array([0.0, 1e-6, 2.5e-6, 3e-6, 5e-6, 8e-6])  # 고르지 않은 계면 노드 z
GATE_Y = (1e-6, 5e-6)


def _grid(radii: list[float]) -> tuple[np.ndarray, np.ndarray]:
    """반지름 ``radii`` × z ``Z`` 텐서 노드(노드 차례를 섞어 정렬에 기대지 않게 한다)."""
    x, y = (a.ravel() for a in np.meshgrid(radii, Z, indexing="ij"))
    order = np.random.default_rng(5).permutation(len(x))
    return x[order], y[order]


@pytest.fixture(scope="module")
def synthetic():
    tox_x, tox_y = _grid([STACK.r_a, 27e-7, STACK.r_c])
    trap_x, trap_y = _grid([STACK.r_c, 33e-7, STACK.r_n])
    trap_volume = np.random.default_rng(7).uniform(1e-20, 3e-20, len(trap_x))
    cells = sequence.cells(tox_x, tox_y, trap_y, trap_volume, STACK, GATE_Y)
    return cells, tox_x, tox_y, trap_y, trap_volume


def test_칸은_계면_노드_z의_중점_상자다(synthetic):
    cells, tox_x, tox_y, _, _ = synthetic
    assert np.array_equal(cells.z, Z)
    bounds = np.concatenate([Z[:1], (Z[1:] + Z[:-1]) / 2, Z[-1:]])
    assert np.array_equal(cells.dz, np.diff(bounds))
    assert math.isclose(cells.dz.sum(), Z[-1] - Z[0], rel_tol=1e-15)
    for nodes, radius in ((cells.inner, STACK.r_a), (cells.outer, STACK.r_c)):
        assert np.all(tox_x[nodes] == radius)
        assert np.array_equal(tox_y[nodes], Z)
    centre = (GATE_Y[0] + GATE_Y[1]) / 2
    assert cells.center == int(np.argmin(np.abs(Z - centre)))


def test_트랩층_노드는_같은_z의_칸에_들고_칸_부피는_노드_부피_합이다(synthetic):
    cells, _, _, trap_y, trap_volume = synthetic
    assert np.array_equal(Z[cells.slab], trap_y)
    for j in range(len(Z)):
        assert math.isclose(cells.volume[j], trap_volume[trap_y == Z[j]].sum(), rel_tol=1e-15)


def test_칸_전하와_노드_농도가_식_F5로_왕복한다(synthetic):
    cells, _, _, trap_y, trap_volume = synthetic
    lam = -np.linspace(1.0, 3.0, len(Z)) * 1e-18
    conc = cells.node_conc(lam)
    for j in range(len(Z)):  # 칸 안에서 반경으로 균일하고 N = λ_j / (q·V_j)
        assert np.allclose(conc[trap_y == Z[j]], lam[j] / (Q * trap_volume[trap_y == Z[j]].sum()), rtol=1e-15, atol=0)
    assert np.allclose(cells.charge(conc), lam, rtol=1e-14, atol=0)
    assert math.isclose(Q * float(np.sum(conc * trap_volume)), float(lam.sum()), rel_tol=1e-14)


def _meta(structure) -> dict:
    """``fn_stack_from_meta``가 읽는 run.json 조각(구조 덤프·재료 파라미터), 러너 ``_meta``와 같은 꼴."""
    resolved = assemble.resolved_parameters(structure_spec(structure))
    return {
        "structure": structure.model_dump(mode="json", by_alias=True),
        "parameters": {m: {n: p.as_dict() for n, p in params.items()} for m, params in resolved.items()},
    }


def test_층_영역은_반도체_바깥면에_붙은_산화막과_그_바깥_전하_영역이다():
    structure = load_structure(FN_TINY_LOOP)
    tox, trap = sequence.layer_regions(structure, fn_stack_from_meta(_meta(structure)))
    regions = {r.name: r for r in structure.regions}
    semi = next(r for r in structure.regions if MATERIAL_CLASS[r.material] == "semiconductor")
    assert regions[tox].material == "SiO2" and regions[tox].x[0] == semi.x[1]
    assert regions[trap].x[0] == regions[tox].x[1]
    assert trap in {c.region for c in structure.charges}


def test_sequence_선언의_model_AB는_구조_tunneling에서_식_F2로_정한다():
    data = yaml.safe_load(FN_TINY_LOOP.read_text(encoding="utf-8"))
    data["solve"][0]["sequence"]["tunneling"] = {"barrier": "3.15 eV", "mass": 0.4}
    structure = validate_structure(data, FN_TINY_LOOP.name)
    entry = structure.solve[0]
    decl = runner._sequence_declaration(entry)

    assert [decl[k] for k in ("contact", "from", "to", "step", "n_requested", "segments")] == [None] * 6
    assert "read" not in decl and decl["bias"] == dict(entry.bias)
    a, b = fn_coefficients(3.15, 0.4)
    model = decl["sequence"]["model"]
    assert (model["A"], model["B"], model["barrier"], model["mass"]) == (a, b, 3.15, 0.4)
    assert (model["dvth_max"], model["integrator"]) == (entry.sequence.dvth_max, "heun")
    assert decl["sequence"]["ops"] == [{"op": "program", "gate": 18.0, "t": 1e-6, "checkpoints": "none"}]
    assert (decl["sequence"]["cell"], decl["sequence"]["start"]) == (entry.sequence.cell, entry.sequence.start)


def test_읽기_시작_전압은_V_th0에서_gate_구간_칸_전하_어림을_빼고_0_1_V_아래다():
    lam = -np.linspace(1.0, 6.0, len(Z)) * 1e-17
    k_lambda, vth0 = STACK.k_lambda, 0.4274
    inside = sum(lam[j] for j in range(len(Z)) if GATE_Y[0] <= Z[j] <= GATE_Y[1])  # 양끝 포함
    expected = round(vth0 - k_lambda * inside / (GATE_Y[1] - GATE_Y[0]) - sequence.READ_MARGIN, 2)
    assert sequence.read_start(vth0, lam, Z, GATE_Y, k_lambda) == expected
    assert sequence.read_start(vth0, np.zeros(len(Z)), Z, GATE_Y, k_lambda) == round(vth0 - sequence.READ_MARGIN, 2)


# --- slow: fn-tiny-loop 루프 ----------------------------------------------------------------------


def _seq_rows(run_dir: Path, name: str = "p") -> list[dict[str, str]]:
    with (run_dir / f"{name}.seq.csv").open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


@pytest.fixture(scope="module")
def loop_runs(tmp_path_factory) -> dict:
    """fn-tiny-loop을 프로세스 안(스레드 1, FixedCharge 넣기를 엿봄)과 ``sim run --threads 4``로 한 번씩 푼다."""
    tmp = tmp_path_factory.mktemp("loop")
    identity: list[float] = []
    original = runner._Sequence._set_charge

    def spy(self, lam):
        original(self, lam)
        ds, device = load_devsim(), self.run.info.device
        conc = np.asarray(ds.get_node_model_values(device=device, region=self.trap, name=poisson.FIXED_CHARGE))
        volume = np.asarray(ds.get_node_model_values(device=device, region=self.trap, name=cylindrical.NODE_VOLUME))
        identity.append(abs(Q * float(np.sum(conc * volume)) / float(np.sum(lam)) - 1.0))

    in_process = tmp / "threads1"
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(runner._Sequence, "_set_charge", spy)
        run_structure(load_structure(FN_TINY_LOOP), in_process, source_text=FN_TINY_LOOP.read_text(encoding="utf-8"),
                      threads=1)

    out = tmp / "threads4"
    cmd = [sys.executable, "-m", "opentcad.cli", "run", str(FN_TINY_LOOP), "--out", str(out), "--threads", "4"]
    env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
    proc = subprocess.run(cmd, cwd=REPO, env=env, stdin=subprocess.DEVNULL, capture_output=True,
                          timeout=SUBPROCESS_TIMEOUT_S)
    return {"threads1": in_process, "threads4": out / "fn-tiny-loop", "code": proc.returncode,
            "output": (proc.stdout + proc.stderr).decode("utf-8", errors="replace"), "identity": identity}


@pytest.mark.slow
def test_loop_읽기_없는_시퀀스가_걸음마다_seq_csv_행을_쓴다(loop_runs):
    run_dir = loop_runs["threads1"]
    meta = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    (entry,) = meta["sweeps"]
    assert meta["status"] == "ok" and entry["status"] == "ok", entry["failure"]
    assert entry["sequence"]["checkpoints"] == [] and entry["n_converged"] == 1
    (op,) = load_structure(FN_TINY_LOOP).solve[0].sequence.ops

    rows = _seq_rows(run_dir)
    assert rows and [int(r["step"]) for r in rows] == list(range(len(rows)))
    t_op, dt = (np.array([float(r[k]) for r in rows]) for k in ("t_op", "dt"))
    assert t_op[0] == 0.0 and np.allclose(t_op[1:], t_op[:-1] + dt[:-1], rtol=1e-12, atol=0)
    assert math.isclose(t_op[-1] + dt[-1], op.t, rel_tol=1e-12)
    assert all(float(r["v_gate"]) == op.gate and r["op"] == op.op for r in rows)

    # 걸음 하나 = 전위만 풀이 둘(예측·보정): solver_log의 @seq 총계 행 가운데 bias = gate, step = 그 걸음 Δt
    with (run_dir / "solver_log.csv").open(encoding="utf-8", newline="") as fh:
        log = [r for r in csv.DictReader(fh) if r["contact"] == runner.SEQUENCE_CONTACT and r["converged"]]
    dts = {r["dt"] for r in rows}
    assert sum(1 for r in log if float(r["bias"]) == op.gate and r["step"] in dts) == 2 * len(rows)
    assert all(r["point"] == "" for r in log)

    # 식 F6: 상태 변화 q_start[N−1] − q_start[0] = Σ_{n<N−1} ½(i_total_n + i_end_n)·dt_n
    q, i0, i1 = (np.array([float(r[k]) for r in rows]) for k in ("q_start", "i_total", "i_end"))
    flux = float(np.sum(0.5 * (i0[:-1] + i1[:-1]) * dt[:-1]))
    assert q[-1] < q[0]  # program: 전자가 쌓여 전하가 음으로 간다
    assert abs(flux / (q[-1] - q[0]) - 1.0) <= 1e-12


@pytest.mark.slow
def test_loop_DEVSIM_FixedCharge_Pappus_합이_칸_전하_합과_같다(loop_runs):
    assert loop_runs["identity"], "걸음에서 FixedCharge를 넣은 적이 없다"
    assert max(loop_runs["identity"]) <= 1e-12


@pytest.mark.slow
def test_loop_스레드_1과_4의_seq_csv가_바이트로_같다(loop_runs):
    assert loop_runs["code"] == 0, loop_runs["output"]
    a = (loop_runs["threads1"] / "p.seq.csv").read_bytes()
    b = (loop_runs["threads4"] / "p.seq.csv").read_bytes()
    assert a == b


# --- slow: fn-tiny 체크포인트 읽기 -------------------------------------------------------------------


def _sim_run(path: Path, out: Path) -> int:
    """``sim run <path> --out <out> --threads 1``을 프로세스 안에서(monkeypatch가 닿게) 부르고 종료 코드를 돌려준다."""
    return cli.main(["run", str(path), "--out", str(out), "--threads", "1"])


def _sequence_entry(run_dir: Path) -> tuple[dict, dict]:
    meta = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    (entry,) = meta["sweeps"]
    return meta, entry


def _failing_restart(mp: pytest.MonkeyPatch, fails) -> list[float]:
    """``_restart_ramped``의 n번째 부름(1부터)이 ``fails(n)``이면 풀지 않고 실패를 돌려주게 바꾼다. 부른 start 목록을 돌려준다."""
    original = runner._Run._restart_ramped
    calls: list[float] = []

    def restart(self, sweep, gate, value, passes):
        calls.append(value)
        return {"stage": "ramp"} if fails(len(calls)) else original(self, sweep, gate, value, passes)

    mp.setattr(runner._Run, "_restart_ramped", restart)
    return calls


@pytest.fixture(scope="module")
def read_run(tmp_path_factory) -> tuple[Path, int]:
    out = tmp_path_factory.mktemp("read")
    return out / "fn-tiny", _sim_run(FN_TINY, out)


@pytest.mark.slow
def test_read_체크포인트를_모두_읽고_점_번호를_이어_센다(read_run):
    run_dir, code = read_run
    assert code == 0
    meta, entry = _sequence_entry(run_dir)
    assert meta["status"] == "ok" and entry["status"] == "ok", entry["failure"]
    spec = load_structure(FN_TINY).solve[0].sequence
    checkpoints = entry["sequence"]["checkpoints"]
    program = spec.ops[1]
    expected = [(0, None)] + [(1, t) for t in fn_tunneling.read_times(program.t)] + [(2, None)]
    assert [(c["op_index"], c["t_op"]) for c in checkpoints] == expected
    assert all(c["result"]["status"] == "ok" and c["result"]["cell"] == spec.cell for c in checkpoints)
    # 스냅샷의 DEVSIM FixedCharge 합이 상태 Σλ와 같다(decade 읽기 뒤에 오는 read op 스냅샷도, 정한 사양 J SM5-2a)
    assert max(c["identity_rel"] for c in checkpoints) <= 1e-9

    # 평가점은 항목 안에서 점 1부터 이어 센다(iv.csv 점 = 0과 모든 평가점)
    spans = [c["result"]["points"] for c in checkpoints]
    assert spans[0][0] == 1 and all(b[0] == a[1] + 1 for a, b in zip(spans, spans[1:]))
    run = load_run(run_dir)
    assert sorted(run.sweeps["pe"].columns["point"].astype(int)) == list(range(spans[-1][1] + 1))

    # 시작 전압(S-3): ops[0]은 sequence.start, 나머지는 V_th0와 스냅샷 λ에서(재시도마다 +0.25 V)
    assert (checkpoints[0]["start"], checkpoints[0]["tries"]) == (spec.start, 1)
    vth = [extraction._cell_vth(run, entry, c["result"])["value"] for c in checkpoints]
    k_lambda = fn_stack_from_meta(meta).k_lambda
    gate = next(c for c in load_structure(FN_TINY).contacts if c.name == spec.cell)
    for c in checkpoints[1:]:
        snap = np.load(run_dir / f"pe.ckpt/{c['index']}.npz")
        inside = (snap["z"] >= gate.y[0]) & (snap["z"] <= gate.y[1])
        start = round(vth[0] - k_lambda * float(snap["lambda"][inside].sum()) / (gate.y[1] - gate.y[0]) - 0.1, 2)
        for _ in range(c["tries"] - 1):
            start = round(start + 0.25, 2)
        assert c["start"] == start
    assert vth[-1] > vth[0]  # program: 트랩층에 전자가 쌓여 V_th가 오른다


@pytest.mark.slow
def test_read_초기_읽기_V_th가_같은_구조_read_항목_V_th와_1e_5_V_안이다(read_run, tmp_path):
    run_dir, code = read_run
    assert code == 0
    _, entry = _sequence_entry(run_dir)
    vth0 = extraction._cell_vth(load_run(run_dir), entry, entry["sequence"]["checkpoints"][0]["result"])["value"]

    data = yaml.safe_load(FN_TINY.read_text(encoding="utf-8"))
    step = data["solve"][0]
    seq = step["sequence"]
    data["solve"] = [{"name": "rd", "bias": step["bias"], "read": {"cells": [seq["cell"]], "start": [seq["start"]]}}]
    path = tmp_path / "fn-tiny-read.yaml"
    path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
    assert _sim_run(path, tmp_path) == 0
    extract = json.loads((tmp_path / "fn-tiny" / "extract.json").read_text(encoding="utf-8"))
    (cell,) = extract["reads"]["rd"]["cells"]
    assert abs(vth0 - cell["vth"]["value"]) <= 1e-5  # 재시작 경로(계단 ramp 대 곧바로 열평형)만 다르다


@pytest.mark.slow
def test_read_재시작이_세_번_실패한_체크포인트는_equilibrium_at_gate로_남고_다음을_잇는다(tmp_path):
    with pytest.MonkeyPatch.context() as mp:
        calls = _failing_restart(mp, lambda n: 2 <= n <= 4)  # 체크포인트 1의 세 시도
        code = _sim_run(FN_TINY, tmp_path)
    assert code != 0
    run_dir = tmp_path / "fn-tiny"
    meta, entry = _sequence_entry(run_dir)
    checkpoints = entry["sequence"]["checkpoints"]
    failed = checkpoints[1]
    assert failed["result"]["status"] == runner.EQUILIBRIUM_AT_GATE and failed["tries"] == 3
    assert calls[2] == round(calls[1] + 0.25, 2) and calls[3] == round(calls[2] + 0.25, 2) == failed["start"]
    assert failed["result"]["n_points"] == 0 and failed["result"]["points"] is None
    assert all(c["result"]["status"] == "ok" for i, c in enumerate(checkpoints) if i != 1)
    assert checkpoints[2]["result"]["points"][0] == checkpoints[0]["result"]["points"][1] + 1
    assert meta["status"] == "failed" and entry["failure"]["reason"] == runner.SEQUENCE_READ
    assert entry["failure"]["details"] == {"checkpoints": [1]}
    assert _seq_rows(run_dir, "pe")  # 걸음은 그대로 간다


@pytest.mark.slow
def test_read_초기_읽기가_실패하면_나머지_읽기는_skipped다(tmp_path):
    with pytest.MonkeyPatch.context() as mp:
        calls = _failing_restart(mp, lambda n: True)
        code = _sim_run(FN_TINY, tmp_path)
    assert code != 0
    run_dir = tmp_path / "fn-tiny"
    spec = load_structure(FN_TINY).solve[0].sequence
    meta, entry = _sequence_entry(run_dir)
    first, *rest = entry["sequence"]["checkpoints"]
    assert calls == [spec.start, round(spec.start + 0.25, 2), round(round(spec.start + 0.25, 2) + 0.25, 2)]
    assert first["result"]["status"] == runner.EQUILIBRIUM_AT_GATE and first["tries"] == 3
    assert rest and all(c["result"]["status"] == runner.SKIPPED and (c["start"], c["tries"]) == (None, 0) for c in rest)
    assert entry["failure"]["reason"] == runner.SEQUENCE_READ
    assert entry["failure"]["details"] == {"checkpoints": [c["index"] for c in [first, *rest]]}
    assert _seq_rows(run_dir, "pe") and entry["n_converged"] == 1  # 걸음은 간다, iv는 점 0뿐


# --- slow: fn-tiny 스레드 1·4 쌍 판정(head 결정 2026-12-07) -------------------------------------------

THREADS_KEY = ("parallel", "threads")
# 실행마다 달라지는 벽시계 값(run.json provenance, 보고서 두 행). compare.py의 NORMALIZED·REPORT_ROWS와 같은 항목이다.
WALL_CLOCK_KEYS = {("provenance", "created"), ("provenance", "wall_time_s")}
WALL_CLOCK_REPORT_ROWS = ("생성 시각", "걸린 시간 (s)")


def _without_wall_clock_rows(path: Path) -> str:
    text = path.read_text(encoding="utf-8")
    for label in WALL_CLOCK_REPORT_ROWS:
        text = re.sub(rf'(<th scope="row">{re.escape(label)}</th><td>)[^<]*(</td>)', r"\1\2", text)
    return text


def _leaves(doc: dict, prefix: tuple[str, ...] = ()) -> dict[tuple[str, ...], str]:
    out: dict[tuple[str, ...], str] = {}
    for key, value in doc.items():
        if isinstance(value, dict):
            out.update(_leaves(value, prefix + (key,)))
        else:
            out[prefix + (key,)] = json.dumps(value, sort_keys=True)
    return out


def _threads_pair_problems(one: Path, other: Path) -> list[str]:
    """스레드 1·4 쌍 판정: 결과 파일은 모두 바이트가 같고, run.json은 벽시계 키를 뺀 뒤 parallel.threads만 다르다."""

    def names(folder: Path) -> set[str]:
        return {p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file()}

    if names(one) != names(other):
        return [f"파일 목록이 다르다: {sorted(names(one) ^ names(other))}"]
    problems = []
    for rel in sorted(names(one) - {"run.json"}):
        if rel == "report.html":
            same = _without_wall_clock_rows(one / rel) == _without_wall_clock_rows(other / rel)
        else:
            same = (one / rel).read_bytes() == (other / rel).read_bytes()
        if not same:
            problems.append(f"바이트가 다르다: {rel}")
    left, right = (_leaves(json.loads((d / "run.json").read_text(encoding="utf-8"))) for d in (one, other))
    changed = sorted(k for k in left.keys() | right.keys() if k not in WALL_CLOCK_KEYS and left.get(k) != right.get(k))
    if changed != [THREADS_KEY]:
        problems.append(f"run.json 차이(허용: parallel.threads 하나): {changed}")
    return problems


@pytest.fixture(scope="module")
def read_run_threads4(tmp_path_factory) -> tuple[Path, int, str]:
    """fn-tiny을 ``sim run --threads 4`` 하위 프로세스로 한 번 푼다(read_run의 스레드 1과 짝)."""
    out = tmp_path_factory.mktemp("read4")
    cmd = [sys.executable, "-m", "opentcad.cli", "run", str(FN_TINY), "--out", str(out), "--threads", "4"]
    env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
    proc = subprocess.run(cmd, cwd=REPO, env=env, stdin=subprocess.DEVNULL, capture_output=True,
                          timeout=SUBPROCESS_TIMEOUT_S)
    return out / "fn-tiny", proc.returncode, (proc.stdout + proc.stderr).decode("utf-8", errors="replace")


@pytest.mark.slow
def test_read_threads_1과_4_쌍은_결과_바이트가_같고_run_json은_parallel_threads만_다르다(read_run, read_run_threads4):
    run_one, code_one = read_run
    run_four, code_four, output = read_run_threads4
    assert code_one == 0 and code_four == 0, output
    assert _threads_pair_problems(run_one, run_four) == []
    threads = [json.loads((d / "run.json").read_text(encoding="utf-8"))["parallel"]["threads"] for d in (run_one, run_four)]
    assert threads == [1, 4]
