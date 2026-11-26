"""DEVSIM 실행 루프: 열평형, 스윕마다 열평형에서 시작하는 바이어스 램프, 점별 기록.

순서: DEVSIM 초기화와 extended 정밀도 켜기 -> 소자 조립 -> 열평형(전위만 -> 드리프트-확산) -> 열평형 해 보관
-> 구조 파일의 solve 항목마다 (모든 전극 0 V로 열평형 해를 되돌려 0 V에서 한 번 풀어 점 0으로 저장 ->
``ramp``로 목표 바이어스를 따라가며 수렴한 요청 점마다 기록). 단자 전류는 ``get_contact_current``
(run.json current_method ``contact_current``)다. 모든 DEVSIM 출력은 ``engine.log``로 간다.
DEVSIM 전역 상태를 쓰므로 호출자 스레드 하나에서만 부른다.
"""

from __future__ import annotations

import contextlib
import json
import platform
import shutil
import types
from importlib import metadata
from pathlib import Path

from opentcad.engine import EXTENDED_PARAMETERS, engine_info, load_devsim, set_precision
from opentcad.physics import devsim_simple
from opentcad.physics.params import devsim_parameters, parse_overrides, resolve_material
from opentcad.results import RunWriter
from opentcad.results.writer import KIND
from opentcad.run import extract
from opentcad.run.device import DeviceInfo, build_device
from opentcad.run.sweep import SolveOutcome, ramp, targets
from opentcad.structure import Structure

# 두 열평형 solve와 0 V 복원 solve의 반복 상한. 전위만 푸는 단계가 11회 반복하므로(lib-check)
# 스윕용 ``solver.max_iterations``를 작게 줘도 열평형은 풀린다.
EQUILIBRIUM_MAX_ITERATIONS = 50
EQUILIBRIUM = "equilibrium"

UNITS = {
    "length": "cm",
    "potential": "V",
    "concentration": "cm^-3",
    "edge_current_density": "A/cm^2",
    "terminal_current": "A/cm^2",
}


def run_structure(structure: Structure, out_dir: Path, *, source_text: str) -> Path:
    """1D 구조를 풀어 ``out_dir``에 공통 형식 결과를 쓰고 그 경로를 돌려준다.

    ``out_dir``에 이전 실행 결과(run.json)가 있으면 지우고 새로 쓴다. 다른 내용이 든 폴더는 거부한다.
    스윕이 실패해도 예외 없이 run.json status failed로 돌아온다. 예외가 나면 run.json에 failed와 까닭을
    남기고 다시 던진다.
    """
    out_dir = Path(out_dir)
    _prepare_out_dir(out_dir)
    ds = load_devsim()
    with (out_dir / "engine.log").open("w", encoding="utf-8") as log, contextlib.redirect_stdout(log):
        try:
            ds.reset_devsim()
            set_precision(ds, True)
            _Run(ds, structure, out_dir, source_text).execute()
        finally:
            set_precision(ds, False)
            ds.reset_devsim()
    return out_dir


def _prepare_out_dir(out_dir: Path) -> None:
    if out_dir.exists() and any(out_dir.iterdir()):
        marker = out_dir / "run.json"
        if not marker.is_file() or json.loads(marker.read_text(encoding="utf-8")).get("kind") != KIND:
            raise FileExistsError(f"{out_dir}에 이전 실행 결과가 아닌 파일이 있어 덮어쓰지 않는다")
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)


def _failure(reason: str) -> dict:
    return {"target_bias": None, "last_converged_bias": None, "last_step": None, "attempts": 0, "reason": reason}


def _provenance(ds: types.ModuleType) -> dict:
    engine = engine_info(ds)
    versions = {"opentcad": metadata.version("opentcad"), "devsim": engine["version"], "python": platform.python_version()}
    versions.update({pkg: metadata.version(pkg) for pkg in ("numpy", "scipy", "matplotlib")})
    return {"host": platform.node(), "versions": versions, "engine": engine}


class _Run:
    """한 번의 실행. DEVSIM 호출은 모두 ``execute`` 안(``engine.log`` 리다이렉트 아래)에서 일어난다."""

    def __init__(self, ds: types.ModuleType, structure: Structure, out_dir: Path, source_text: str) -> None:
        self.ds = ds
        self.structure = structure
        self.out_dir = out_dir
        self.source_text = source_text
        self.solver = structure.solver
        region = structure.regions[0]
        overrides, _ = parse_overrides(structure.physics.params or {})
        self.resolved = resolve_material(
            region.material, overrides.get(region.material), models=structure.physics.models
        )
        self.params = devsim_parameters(region.material, self.resolved, structure.temperature)
        self.info: DeviceInfo
        self.state: dict | None = None
        self.writer: RunWriter
        self.failed = False
        self._finished: set[str] = set()
        self._attempts: dict[str, int] = {}

    # 실행 -----------------------------------------------------------------

    def execute(self) -> None:
        self.writer = RunWriter(self.out_dir, self._meta())
        try:
            self._execute()
        except Exception as e:
            reason = f"exception: {e}"
            for entry in self.structure.solve:
                if entry.name not in self._finished:
                    self._finish(entry.name, "failed", _failure(reason))
            self.writer.close("failed", diagnostics={"failure": {"reason": reason}})
            raise

    def _meta(self) -> dict:
        s = self.solver
        sweeps = [
            {
                "name": entry.name,
                "contact": entry.sweep.contact,
                "from": entry.sweep.start,
                "to": entry.sweep.stop,
                "step": entry.sweep.step,
                "n_requested": len(targets(entry.sweep.start, entry.sweep.stop, entry.sweep.step)),
            }
            for entry in self.structure.solve
        ]
        return {
            "name": self.structure.name,
            "solver": "devsim",
            "role": "primary",
            "dimension": self.structure.dimension,
            "units": UNITS,
            "current_method": "contact_current",
            "precision": {name: True for name in EXTENDED_PARAMETERS},
            "solver_settings": {
                "max_iterations": s.max_iterations,
                "relative_error": s.relative_error,
                "absolute_error": s.absolute_error,
                "potential_absolute_error": s.potential_absolute_error,
                "min_step": s.min_step,
                "max_retries": s.max_retries,
                "equilibrium_max_iterations": EQUILIBRIUM_MAX_ITERATIONS,
            },
            "temperature": self.structure.temperature,
            "parameters": {
                self.structure.regions[0].material: {name: p.as_dict() for name, p in self.resolved.items()}
            },
            "structure": self.structure.model_dump(mode="json", by_alias=True),
            "sweeps": sweeps,
            "provenance": _provenance(self.ds),
        }

    def _execute(self) -> None:
        region = self.structure.regions[0]
        self.writer.write_input(self.source_text)
        self.info = build_device(self.ds, self.structure, self.params)
        regions, contacts = extract.mesh_arrays(self.ds, self.info)
        self.writer.write_mesh(
            regions,
            contacts,
            region_materials={region.name: region.material},
            contact_types={c.name: c.type for c in self.structure.contacts},
        )
        self.state = self._equilibrate()
        usable = self.state is not None
        for entry in self.structure.solve:
            if usable:
                usable = self._run_sweep(entry)
            else:
                self._fail_sweep(entry.name, _failure(EQUILIBRIUM))
        diagnostics = None if usable else {"failure": {"reason": EQUILIBRIUM}}
        self.writer.close("failed" if self.failed else "ok", diagnostics=diagnostics)

    # 열평형 ---------------------------------------------------------------

    def _equilibrate(self) -> dict | None:
        """전위만 -> 드리프트-확산 순서로 열평형을 풀고 해를 돌려준다. 수렴하지 않으면 None."""
        s, info = self.solver, self.info
        devsim_simple.setup_potential_only(self.ds, info.device, info.region, info.contacts)
        outcome = extract.dc_solve(
            self.ds,
            absolute_error=s.potential_absolute_error,
            relative_error=s.relative_error,
            maximum_iterations=EQUILIBRIUM_MAX_ITERATIONS,
        )
        self._record(EQUILIBRIUM, None, None, 0.0, None, outcome)
        if not outcome.converged:
            return None
        devsim_simple.setup_drift_diffusion(self.ds, info.device, info.region, info.contacts)
        outcome = self._solve(EQUILIBRIUM_MAX_ITERATIONS)
        self._record(EQUILIBRIUM, None, None, 0.0, None, outcome)
        return extract.solution_values(self.ds, info) if outcome.converged else None

    def _rebuild(self) -> None:
        """소자를 새로 만들고 열평형을 다시 푼다(``self.state``가 None이면 실패)."""
        self.ds.reset_devsim()
        set_precision(self.ds, True)
        self.info = build_device(self.ds, self.structure, self.params)
        self.state = self._equilibrate()

    # 스윕 -----------------------------------------------------------------

    def _run_sweep(self, entry) -> bool:
        """스윕 하나. 이어서 다음 스윕을 풀 수 있으면(열평형이 살아 있으면) True."""
        sweep = entry.sweep
        grid = targets(sweep.start, sweep.stop, sweep.step)
        for contact in self.info.contacts:
            devsim_simple.set_bias(self.ds, self.info.device, contact, 0.0)
        extract.restore_solution(self.ds, self.info, self.state)
        outcome = self._solve(EQUILIBRIUM_MAX_ITERATIONS)
        self._record(entry.name, 0, sweep.contact, grid[0], 0.0, outcome)
        if not outcome.converged:
            self._rebuild()
            if self.state is None:
                self._fail_sweep(entry.name, _failure(EQUILIBRIUM))
                return False
        self._store_point(entry.name, 0, sweep.contact, grid[0])

        def solve_at(bias: float) -> SolveOutcome:
            devsim_simple.set_bias(self.ds, self.info.device, sweep.contact, bias)
            return self._solve(self.solver.max_iterations)

        def log(point: int | None, bias: float, step: float, outcome: SolveOutcome) -> None:
            self._record(entry.name, point, sweep.contact, bias, step, outcome)

        def on_point(point: int, bias: float) -> None:
            self._store_point(entry.name, point, sweep.contact, bias)

        result = ramp(
            solve_at,
            grid[0],
            grid[1:],
            min_step=self.solver.min_step,
            max_retries=self.solver.max_retries,
            log=log,
            on_point=on_point,
        )
        if result.status == "failed":
            self._fail_sweep(entry.name, result.failure)
        else:
            self._finish(entry.name, "ok", None)
        return True

    def _solve(self, maximum_iterations: int) -> SolveOutcome:
        return extract.dc_solve(
            self.ds,
            absolute_error=self.solver.absolute_error,
            relative_error=self.solver.relative_error,
            maximum_iterations=maximum_iterations,
        )

    # 기록 -----------------------------------------------------------------

    def _store_point(self, sweep: str, point: int, contact: str, bias: float) -> None:
        biases = {c: 0.0 for c in self.info.contacts}
        biases[contact] = bias
        self.writer.add_point(
            sweep, point, biases, extract.currents(self.ds, self.info), extract.fields(self.ds, self.info)
        )

    def _record(
        self, sweep: str, point: int | None, contact: str | None, bias: float, step: float | None, outcome: SolveOutcome
    ) -> None:
        """시도 하나를 solver_log에 쓴다: 총계 행 하나와 (영역, 방정식)마다 마지막 반복의 오차 행."""
        attempt = self._attempts[sweep] = self._attempts.get(sweep, 0) + 1
        base = {"sweep": sweep, "attempt": attempt, "point": point, "contact": contact, "bias": bias, "step": step}
        self.writer.log_attempt(**base, converged=outcome.converged, iterations=outcome.iterations)
        for region, equation, abs_error, rel_error in outcome.errors:
            self.writer.log_attempt(
                **base, region=region, equation=equation, abs_error=abs_error, rel_error=rel_error
            )

    def _finish(self, sweep: str, status: str, failure: dict | None) -> None:
        self.writer.finish_sweep(sweep, status, failure)
        self._finished.add(sweep)

    def _fail_sweep(self, sweep: str, failure: dict) -> None:
        self.failed = True
        self._finish(sweep, "failed", failure)
