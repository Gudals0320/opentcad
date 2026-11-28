"""DEVSIM 실행 루프: 목표 격자, 스텝 반분 재시도 램프, 실제 DEVSIM 실행과 실패 기록.

램프 논리는 주입한 solve 함수로 DEVSIM 없이 시험한다. 실제 실행 시험은 examples/diode1d.yaml을 푼다
(extended 정밀도 37점, 수 초).
"""

from __future__ import annotations

import csv
import json
import types
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.engine import set_precision
from opentcad.physics import assemble
from opentcad.physics.contacts import set_bias
from opentcad.results import load_run
from opentcad.run import EQUILIBRIUM_MAX_ITERATIONS, SolveOutcome, extract, ramp, run_structure, runner, targets
from opentcad.run.device import build_device, structure_spec
from opentcad.run.sweep import grid, point_count
from opentcad.structure import load_structure, validate_structure

EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "diode1d.yaml"
UM = 1e-4


# 목표 격자 ----------------------------------------------------------------


def test_targets_forward_grid():
    grid = targets(0.0, 0.8, 0.05)
    assert len(grid) == 17
    assert grid[0] == 0.0
    assert grid[1] == 0.05
    assert grid[-1] == 0.8


def test_targets_reverse_grid():
    grid = targets(0.0, -2.0, 0.1)
    assert len(grid) == 21
    assert grid[3] == -0.3
    assert grid[-1] == -2.0


@pytest.mark.parametrize(
    ("start", "segments"),
    [
        (0.0, [(0.6, 0.01), (0.9, 0.005), (2.5, 0.01)]),  # 3단계 기준 구간
        (0.0, [(0.8, 0.05)]),  # 1D
        (0.0, [(-2.0, 0.1)]),  # 내림 스윕
        (0.0, [(0.5, 0.1), (0.2, 0.05), (0.2 - 0.3, 0.1)]),  # 방향이 섞인 구간 셋
        (0.0, [(1.0, 1 / 3)]),  # targets 반올림 경계
    ],
    ids=["3단계", "1D", "내림", "방향-섞임", "반올림-경계"],
)
def test_point_count_equals_grid_length(start, segments):
    assert point_count(start, segments) == len(grid(start, segments))


def test_grid_reference_device_segments():
    points = grid(0.0, [(0.6, 0.01), (0.9, 0.005), (2.5, 0.01)])
    assert len(points) == 281
    assert points[0] == 0.0 and points[-1] == 2.5
    assert sum(1 for p in points if p == 0.6) == 1 and sum(1 for p in points if p == 0.9) == 1
    for lo, hi in zip(points, points[1:]):
        expected = 0.01 if hi <= 0.6 or lo >= 0.9 else 0.005
        assert hi - lo == pytest.approx(expected, rel=1e-9)


def test_grid_single_segment_equals_targets():
    assert grid(0.0, [(0.8, 0.05)]) == targets(0.0, 0.8, 0.05)


def test_grid_single_segment_equals_targets_for_unrepresentable_start():
    start, stop = 0.125 + 2**-44, 0.375 + 2**-44  # 12자리 반올림이 start를 바꾸는 경우
    assert grid(start, [(stop, 0.125)]) == targets(start, stop, 0.125)


def test_grid_reverse_segments():
    points = grid(0.0, [(-0.2, 0.1), (-0.5, 0.05)])
    assert points == pytest.approx([0.0, -0.1, -0.2, -0.25, -0.3, -0.35, -0.4, -0.45, -0.5])
    assert points[-1] == -0.5


# 램프(solve 주입) ---------------------------------------------------------


class FakeSolver:
    """직전 수렴 바이어스에서 ``limit`` 넘게 뛰면 실패하는 solve. ``limit``이 None이면 항상 실패."""

    def __init__(self, limit: float | None):
        self.limit = limit
        self.bias = 0.0
        self.attempts: list[tuple[float, float, bool]] = []  # (바이어스, 점프 크기, 수렴 여부)

    def __call__(self, bias: float) -> SolveOutcome:
        jump = abs(bias - self.bias)
        ok = self.limit is not None and jump <= self.limit + 1e-9
        self.attempts.append((bias, jump, ok))
        if ok:
            self.bias = bias
        return SolveOutcome(ok, 1)


def run_ramp(fake: FakeSolver, grid: list[float], **kwargs):
    logged: list[dict] = []
    stored: list[tuple[int, float]] = []
    settings = {"min_step": 1e-4, "max_retries": 8, **kwargs}
    result = ramp(
        fake,
        grid[0],
        grid[1:],
        log=lambda **row: logged.append(row),
        on_point=lambda point, bias: stored.append((point, bias)),
        **settings,
    )
    return result, logged, stored


def test_ramp_halves_step_until_it_converges_and_keeps_all_points():
    grid = targets(0.0, 0.8, 0.05)
    result, logged, stored = run_ramp(FakeSolver(0.0125), grid)
    first = logged[:3]
    assert [(round(r["step"], 4), r["outcome"].converged) for r in first] == [(0.05, False), (0.025, False), (0.0125, True)]
    # 목표 자체를 겨냥한 첫 시도는 점 번호를 갖고, 반분한 중간 점은 요청 점이 아니다(번호 없음).
    assert [r["point"] for r in first] == [1, None, None]
    assert result.status == "ok" and result.failure is None
    assert len(result.points) == 16 and len(grid) == 17  # 점 0(열평형) + 16점
    assert stored == result.points
    assert [bias for _, bias in stored] == grid[1:]


def test_ramp_restores_nominal_step_after_each_target():
    grid = targets(0.0, 0.8, 0.05)
    _, logged, _ = run_ramp(FakeSolver(0.0125), grid)
    # 목표에 닿은 직후의 시도는 다시 명목 스텝 0.05 V다.
    reached = [i for i, r in enumerate(logged) if r["point"] is not None and r["outcome"].converged]
    for i in reached[:-1]:
        assert logged[i + 1]["step"] == pytest.approx(0.05)
        assert not logged[i + 1]["outcome"].converged


def test_ramp_gives_up_after_max_retries_on_first_target():
    fake = FakeSolver(None)
    result, logged, stored = run_ramp(fake, targets(0.0, 0.8, 0.05))
    assert len(logged) == 9  # 시도 1 + 재시도 max_retries(8)
    assert result.status == "failed"
    failure = result.failure
    assert failure["reason"] == "max_retries"
    assert failure["target_bias"] == 0.05 and failure["last_converged_bias"] == 0.0
    assert failure["attempts"] == 9
    assert stored == [] and result.points == []  # 이후 목표는 시도하지 않는다
    assert {b for b, _, _ in fake.attempts} <= {0.05, *(round(0.05 / 2**k, 12) for k in range(1, 9))}


def test_ramp_gives_up_when_step_falls_below_min_step():
    result, logged, _ = run_ramp(FakeSolver(None), targets(0.0, 0.8, 0.05), max_retries=20, min_step=1e-2)
    assert result.failure["reason"] == "min_step"
    assert [round(r["step"], 5) for r in logged] == [0.05, 0.025, 0.0125]


def test_ramp_failure_keeps_points_reached_before_it():
    class FailsAbove:
        bias = 0.0

        def __call__(self, bias):
            ok = bias <= 0.1 + 1e-12
            if ok:
                self.bias = bias
            return SolveOutcome(ok, 1)

    result, _, stored = run_ramp(FailsAbove(), targets(0.0, 0.8, 0.05), max_retries=2)
    assert [p for p, _ in stored] == [1, 2]
    assert result.status == "failed"
    assert result.failure["target_bias"] == 0.15 and result.failure["last_converged_bias"] == 0.1


def test_ramp_reverse_direction():
    grid = targets(0.0, -0.3, 0.1)
    fake = FakeSolver(0.05)
    result, _, stored = run_ramp(fake, grid)
    assert result.status == "ok"
    assert [bias for _, bias in stored] == grid[1:]
    assert all(bias <= 0.0 for bias, _, _ in fake.attempts)


def test_ramp_first_point_numbers_requested_points():
    grid_ = targets(0.0, 0.2, 0.05)
    result, logged, stored = run_ramp(FakeSolver(0.05), grid_, first_point=2)
    assert [p for p, _ in result.points] == [2, 3, 4, 5]
    assert stored == result.points
    assert [r["point"] for r in logged] == [2, 3, 4, 5]


# DEVSIM 실제 실행 -----------------------------------------------------------


def example_structure():
    return load_structure(EXAMPLE)


def test_extended_jump_fails_to_converge_and_keeps_solution(ds):
    """재시도의 전제: extended에서도 한 번에 0.8 V로 뛰어 풀리지 않으면 converged False이고 해가 이전 값으로 남는다."""
    structure = example_structure()
    spec = structure_spec(structure)
    set_precision(ds, True)
    info = build_device(ds, structure, spec)
    assemble.potential_only(ds, spec)
    assert extract.dc_solve(ds, absolute_error=1.0, relative_error=1e-12, maximum_iterations=EQUILIBRIUM_MAX_ITERATIONS).converged
    assemble.drift_diffusion(ds, spec)
    dd = {"absolute_error": 1e10, "relative_error": 1e-12}
    assert extract.dc_solve(ds, maximum_iterations=EQUILIBRIUM_MAX_ITERATIONS, **dd).converged
    before = extract.solution_values(ds, info)

    set_bias(ds, info.device, "anode", 0.8)
    outcome = extract.dc_solve(ds, maximum_iterations=1, **dd)
    assert outcome.converged is False
    after = extract.solution_values(ds, info)
    assert set(after) == set(before) == {"si"}
    for region, arrays in before.items():
        assert set(after[region]) == set(arrays) == {"Potential", "Electrons", "Holes"}
        for name, array in arrays.items():
            assert np.array_equal(after[region][name], array), (region, name)


def assembled_run(ds, tmp_path, *, drift_diffusion: bool = True) -> runner._Run:
    """1D 다이오드를 조립한 ``_Run``(전위만 풀어 둔 뒤 ``drift_diffusion``이면 열평형까지 푼다). 기록기는 쓰지 않는다."""
    structure = example_structure()
    run = runner._Run(ds, structure, tmp_path, "", mesh="base", role="primary", parallel={"threads": 1, "jobs": 1})
    set_precision(ds, True)
    run.info = build_device(ds, structure, run.spec)
    assemble.potential_only(ds, run.spec)
    if drift_diffusion:
        s = structure.solver
        potential = {"absolute_error": s.potential_absolute_error, "relative_error": s.relative_error}
        assert extract.dc_solve(ds, maximum_iterations=EQUILIBRIUM_MAX_ITERATIONS, **potential).converged
        assemble.drift_diffusion(ds, run.spec)
        assert run._solve(EQUILIBRIUM_MAX_ITERATIONS).converged
    return run


def poison_after_solve(ds, monkeypatch, device: str, name: str) -> None:
    """DEVSIM이 수렴이라고 하되 해가 NaN인 solve를 흉내 낸다(B-11): 실제 solve 뒤 ``name`` 노드 하나를 nan으로 바꾼다."""
    real_solve = ds.solve

    def solve(**kwargs):
        info = real_solve(**kwargs)
        values = ds.get_node_model_values(device=device, region="si", name=name)
        values[len(values) // 2] = float("nan")
        ds.set_node_values(device=device, region="si", name=name, values=values)
        return info

    monkeypatch.setattr(ds, "solve", solve)


def test_solution_finite_rejects_one_nan_node(ds, tmp_path):
    run = assembled_run(ds, tmp_path)
    assert extract.solution_finite(ds, run.info) is True
    values = ds.get_node_model_values(device=run.info.device, region="si", name="Electrons")
    values[3] = float("nan")
    ds.set_node_values(device=run.info.device, region="si", name="Electrons", values=values)
    assert extract.solution_finite(ds, run.info) is False


def test_solve_with_nan_solution_restores_previous_solution_and_reports_not_converged(ds, tmp_path, monkeypatch):
    """DEVSIM이 converged True로 돌려줘도 해가 NaN이면 solve 직전 해로 되돌리고 미수렴으로 돌려준다."""
    run = assembled_run(ds, tmp_path)
    before = extract.solution_values(ds, run.info)
    set_bias(ds, run.info.device, "anode", 0.05)
    poison_after_solve(ds, monkeypatch, run.info.device, "Electrons")
    outcome = run._solve(EQUILIBRIUM_MAX_ITERATIONS)
    assert outcome.converged is False and outcome.iterations >= 1
    after = extract.solution_values(ds, run.info)
    assert after.keys() == before.keys()
    for region, arrays in before.items():
        assert after[region].keys() == arrays.keys()
        for name, array in arrays.items():
            assert after[region][name].tobytes() == array.tobytes(), (region, name)


def test_equilibrate_rejects_nan_in_potential_only_solve(ds, tmp_path, monkeypatch):
    """전위만 푸는 첫 solve(Electrons·Holes 없음)도 NaN 해를 수렴으로 받지 않는다: 열평형 실패(None)."""
    run = assembled_run(ds, tmp_path, drift_diffusion=False)
    logged = []
    run.writer = types.SimpleNamespace(log_attempt=lambda **row: logged.append(row))
    poison_after_solve(ds, monkeypatch, run.info.device, "Potential")
    assert run._equilibrate() is None
    assert [row["converged"] for row in logged if "converged" in row] == [False]


@pytest.fixture(scope="module")
def example_run(tmp_path_factory):
    out = tmp_path_factory.mktemp("example") / "pn-diode-1d"
    run_structure(example_structure(), out, source_text=EXAMPLE.read_text(encoding="utf-8"), threads=1)
    return out


def read_log(path: Path) -> list[dict]:
    with (path / "solver_log.csv").open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def test_example_run_writes_forward_and_reverse(example_run):
    run = load_run(example_run)
    assert run.meta["status"] == "ok"
    assert run.meta["solver"] == "devsim" and run.meta["current_method"] == "contact_current"
    assert run.meta["precision"] == {"extended_solver": True, "extended_model": True, "extended_equation": True}
    forward, reverse = run.sweeps["forward"], run.sweeps["reverse"]
    assert forward.status == "ok" and len(forward.columns["point"]) == 17
    assert reverse.status == "ok" and len(reverse.columns["point"]) == 21
    assert forward.columns["point"].tolist() == list(range(17))
    assert forward.columns["V_anode"][0] == 0.0 and forward.columns["V_anode"][-1] == 0.8
    assert reverse.columns["V_anode"][-1] == -2.0
    assert np.all(forward.columns["V_cathode"] == 0.0)


def test_example_run_matches_reference_current(example_run):
    forward = load_run(example_run).sweeps["forward"]
    k = int(np.argmin(np.abs(forward.columns["V_anode"] - 0.6)))
    assert forward.columns["I_anode"][k] == pytest.approx(6.2211e-1, rel=1e-4)
    assert abs(forward.columns["I_anode"][0]) < 1e-8  # 열평형 점(점 0)


def test_example_run_mesh_and_doping(example_run):
    run = load_run(example_run)
    region = run.mesh.regions["si"]
    assert region.coords.shape == (257, 1)
    k = int(np.argmin(np.abs(region.coords[:, 0] - 0.5 * UM)))
    assert region.static["NetDoping"][k] == pytest.approx(1e17)  # 접합 노드는 donor(반열린 구간)
    assert region.static["NetDoping"][0] == pytest.approx(-1e17)


def test_example_run_parameters_carry_source(example_run):
    params = load_run(example_run).meta["parameters"]["Si"]
    assert params["taun"] == {"value": 1e-7, "unit": "s", "source": "input:physics.params"}
    assert params["n_i"]["source"].startswith("DEVSIM 2.12.0")


def test_example_run_logs_every_point_and_equilibrium(example_run):
    assert "Iteration:" in (example_run / "engine.log").read_text(encoding="utf-8")
    rows = read_log(example_run)
    assert {r["attempt"] for r in rows if r["sweep"] == "equilibrium" and not r["region"]} == {"1", "2"}
    for sweep, count in (("forward", 17), ("reverse", 21)):
        totals = [r for r in rows if r["sweep"] == sweep and r["point"] != "" and r["region"] == ""]
        assert sorted(int(r["point"]) for r in totals) == list(range(count))
        assert all(r["converged"] == "true" and int(r["iterations"]) >= 1 for r in totals)
    equations = {r["equation"] for r in rows if r["sweep"] == "forward" and r["region"] == "si"}
    assert equations == {"PotentialEquation", "ElectronContinuityEquation", "HoleContinuityEquation"}


def test_example_run_stores_fields_per_point(example_run):
    run = load_run(example_run)
    fields = run.fields("forward", 8)
    assert fields.meta["bias"] == {"anode": 0.4, "cathode": 0.0}
    assert set(fields.node["si"]) == {"Potential", "Electrons", "Holes", "USRH"}
    assert set(fields.edge["si"]) == {"ElectronCurrent", "HoleCurrent", "ElectricField"}


@pytest.mark.slow
def test_rerun_into_same_directory_replaces_stale_results(example_run, tmp_path):
    """같은 폴더에 다시 돌려도 이전 결과가 섞이지 않는다(점 수가 그대로)."""
    out = tmp_path / "again"
    structure = example_structure()
    text = EXAMPLE.read_text(encoding="utf-8")
    run_structure(structure, out, source_text=text, threads=1)
    stale = out / "fields" / "STALE.txt"
    stale.parent.mkdir(exist_ok=True)
    stale.write_text("이전 실행 잔재", encoding="utf-8")
    run_structure(structure, out, source_text=text, threads=1)
    assert not stale.exists()
    forward = load_run(out).sweeps["forward"]
    assert len(forward.columns["point"]) == 17


def test_run_sends_all_devsim_output_to_engine_log(tmp_path, capsys):
    """초기화(reset_devsim)와 반복 출력까지 stdout에는 나오지 않고 engine.log에만 남는다."""
    out = tmp_path / "quiet"
    run_structure(example_structure(), out, source_text=EXAMPLE.read_text(encoding="utf-8"), threads=1)
    captured = capsys.readouterr().out
    assert "Resetting DEVSIM" not in captured and "Iteration" not in captured
    log = (out / "engine.log").read_text(encoding="utf-8")
    assert "Resetting DEVSIM" in log and "Iteration" in log


def test_run_refuses_directory_with_foreign_files(tmp_path):
    out = tmp_path / "keep"
    out.mkdir()
    (out / "notes.txt").write_text("남겨 둔다", encoding="utf-8")
    with pytest.raises(FileExistsError):
        run_structure(example_structure(), out, source_text="")
    assert (out / "notes.txt").read_text(encoding="utf-8") == "남겨 둔다"


def test_run_leaves_global_precision_at_double(tmp_path, ds):
    """실행이 끝난 뒤 extended가 남지 않는다(reset_devsim이 파라미터를 지우는 것을 관찰했다: get_parameter가 오류)."""
    structure = structure_with_solver({"max_iterations": 1, "min_step": "0.05 V"})
    run_structure(structure, tmp_path / "precision", source_text="", threads=1)
    with pytest.raises(ds.error, match="Cannot find parameter"):
        ds.get_parameter(name="extended_solver")


# 실패 ---------------------------------------------------------------------


def structure_with_solver(solver: dict):
    data = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    data["solver"] = solver
    return validate_structure(data, "test")


def test_run_fail_records_failed_sweeps_and_status(tmp_path):
    """수렴할 수 없는 설정(반복 1회, 최소 스텝 0.05 V): 스윕은 min_step으로 실패하고 run.json도 failed."""
    structure = structure_with_solver({"max_iterations": 1, "min_step": "0.05 V"})
    out = run_structure(structure, tmp_path / "fail", source_text="", threads=1)
    run = load_run(out)
    assert run.meta["status"] == "failed"
    for name in ("forward", "reverse"):
        sweep = run.sweeps[name]
        assert sweep.status == "failed"
        assert sweep.failure["reason"] == "min_step"
        assert sweep.failure["last_converged_bias"] == 0.0
        assert sweep.columns["point"].tolist() == [0]  # 열평형 점만 남는다
    forward_failure = run.sweeps["forward"].failure
    assert forward_failure["target_bias"] == 0.05 and forward_failure["attempts"] == 1
    print("forward failure:", json.dumps(forward_failure, ensure_ascii=False))
    rows = [r for r in read_log(out) if r["sweep"] == "forward" and r["region"] == "" and r["point"] == "1"]
    assert [r["converged"] for r in rows] == ["false"]  # 실패한 시도도 solver_log에 남는다


def test_run_fail_exception_marks_run_failed_and_reraises(tmp_path, monkeypatch):
    def boom(*args, **kwargs):
        raise RuntimeError("boom")

    monkeypatch.setattr(extract, "dc_solve", boom)
    out = tmp_path / "exc"
    with pytest.raises(RuntimeError, match="boom"):
        run_structure(example_structure(), out, source_text="", threads=1)
    doc = json.loads((out / "run.json").read_text(encoding="utf-8"))
    assert doc["status"] == "failed"
    assert doc["diagnostics"]["failure"]["reason"] == "exception: boom"
    assert [s["status"] for s in doc["sweeps"]] == ["failed", "failed"]
    assert doc["sweeps"][0]["failure"]["reason"] == "exception: boom"
