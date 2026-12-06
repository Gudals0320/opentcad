"""DEVSIM 실행 루프: 열평형, 스윕마다 열평형에서 시작하는 바이어스 램프, 점별 기록.

순서: DEVSIM 초기화와 extended 정밀도 켜기 -> 모델 평가 스레드 수 설정과 MKL 스레드 1 고정(``configure_threads``, E-2) -> 소자 조립(메쉬, 도핑, 재료 파라미터) -> 열평형(``assemble.potential_only`` -> (켠 모델의 연속 단계, B-10) ->
``assemble.drift_diffusion``, 켠 모델은 구조 파일의 ``physics.models``) -> 열평형 해 보관
-> 구조 파일의 solve 항목마다 (모든 전극 0 V로 열평형 해를 되돌려 0 V에서 한 번 풀어 점 0으로 저장 ->
고정 바이어스(``bias``)가 있으면 선언 순서대로 전극마다 ``ramp``로 올려 점 1로 저장(D-9, D-10) ->
``ramp``로 스윕 격자를 따라가며 수렴한 요청 점마다 기록). 3D gate 스윕의 from이 음이면(H-10) 스윕 ``ramp``는
0 V(고정 바이어스를 건 해)에서 시작해 from에 닿는 점을 점 1로 저장하고, 그 사이 반분 중간 점은 solver_log에만 남긴다
(고정 바이어스 ramp의 시도도 모두 point 빈 칸, 점 번호는 ``leading_points``). 2D gate 스윕의 from ≠ 0(H-10b, 원통·전하 구조)은
점 0을 저장한 뒤 소자를 새로 조립해 열평형을 gate = from에서 다시 풀고(``_restart_at``) 거기서 고정 바이어스·스윕을 2D 규칙으로 잇는다.
고정 바이어스에 oxide 전극(스트링 통과 WL)이 있으면 그 재시작의 전위만 단계에서 그 전극들을 목표의 1/4씩 네 계단으로 올리고(B′)
뒤의 고정 바이어스 ramp는 나머지(ohmic) 전극만 올린다.
읽기 항목(solve의 ``read``, format.md "셀 읽기(read)")은 점 0 뒤 셀마다 소자를 새로 조립해 그 셀 = 시작 전압, 통과 WL = 목표에서
열평형을 다시 풀고(H-10b + B′) 나머지 고정 바이어스를 올린 다음, ``target.find_crossing``이 고르는 전압마다 풀어 평가점을 저장한다(``_run_read``).
동작 시퀀스 항목(solve의 ``sequence``, fn_tunneling.md 식 F3–F6)은 점 0 뒤 op마다 트랩층 칸 전하 상태로 소자를 새로 조립해(``_build``가
상태를 FixedCharge로 덮는다) 전위만 gate 0 V → op 전압 계단 ramp → Heun 걸음으로 풀고 걸음마다 ``<name>.seq.csv`` 행을, 읽기 자리마다
체크포인트 스냅샷을 쓴다(``_run_sequence``, ``_Sequence``). 모든 ohmic은 0 V이고 드리프트-확산 걸음은 풀지 않는다.
op가 끝나면 그 스냅샷을 차례로 읽기 항목과 같은 본문(``_read_one``)으로 읽되, 재시작은 전위만 gate 계단 ramp 뒤 드리프트-확산이다(``_restart_ramped``).
DEVSIM이 수렴이라 해도 해에 NaN이 있으면 직전 해로 되돌리고 미수렴으로 기록한다(``_Run._guarded``, B-11). 단자 전류는 ``get_contact_current``
(run.json current_method ``contact_current``)다. 모든 DEVSIM 출력은 ``engine.log``로 간다.
필드는 1D는 모든 점, 2D는 점 0·격자 마지막 점·선형 게이트 스윕의 k*만 저장한다(D-11).
3D는 2D와 같은 필드 점 규칙을 따른다. 3D(그리고 2D ``mesh.mesher: gmsh``)는 메쉬를 결과 폴더의 ``mesh.msh``로 쓰고 읽는다.
3D는 load_devsim 직후 MKL CBWR을 켜고 스레드 몫을 MKL에도 준다(``configure_threads(dimension=3)``).
DEVSIM 전역 상태를 쓰므로 호출자 스레드 하나에서만 부른다.
"""

from __future__ import annotations

import contextlib
import json
import math
import platform
import shutil
import types
from collections.abc import Callable
from dataclasses import replace
from importlib import metadata
from pathlib import Path

import numpy as np

from opentcad.engine import (
    EXTENDED_PARAMETERS,
    MAX_MODEL_THREADS,
    configure_threads,
    default_threads,
    engine_info,
    load_devsim,
    set_precision,
)
from opentcad.physics import assemble, cylindrical, poisson
from opentcad.physics.contacts import set_bias
from opentcad.physics.fn_tunneling import (
    fn_coefficients,
    heun_update,
    next_dt,
    read_times,
    shell_fields,
    slab_rates,
    step_times,
)
from opentcad.physics.params import CONSTANTS
from opentcad.results import RunWriter, extraction
from opentcad.results.writer import KIND
from opentcad.run import extract, sequence
from opentcad.run.device import DeviceInfo, build_device, structure_spec, uses_gmsh
from opentcad.run.sweep import SolveOutcome, grid, leading_points, ramp, targets
from opentcad.run.target import find_crossing, read_currents
from opentcad.structure import Structure, mosfet_geometry
from opentcad.structure.geometry import cell_geometry, word_lines
from opentcad.verify.analytic import fn_stack_from_meta, fn_v0

# 두 열평형 solve와 0 V 복원 solve의 반복 상한. 전위만 푸는 단계가 11회 반복하므로(lib-check)
# 스윕용 ``solver.max_iterations``를 작게 줘도 열평형은 풀린다.
EQUILIBRIUM_MAX_ITERATIONS = 50
EQUILIBRIUM = "equilibrium"

# D-12: 단자 전류는 1D가 단위 넓이당, 2D가 단위 폭당(W = 1 cm), 3D가 소자 전체(W = z 폭)다.
# 원통 2D는 축대칭 적분이 한 바퀴(2π) 전류를 주므로 A다(physics/cylindrical.md).
_TERMINAL_CURRENT = {1: "A/cm^2", 2: "A/cm", 3: "A"}
CYLINDRICAL_TERMINAL_CURRENT = "A"
MSH_FILE = "mesh.msh"
# H-10b: gate = from 열평형 재시작이 수렴하지 않은 스윕의 failure reason
EQUILIBRIUM_AT_GATE = "equilibrium-at-gate"
RESTART_HINT = "from을 V_th 쪽으로 옮겨 보라(gate = from이 떠 있는 몸체 쪽이면 열평형·고정 바이어스가 수렴하지 않는다)"
# B′: H-10b 재시작의 통과 WL 계단 수와 solver_log contact 칸(전극 이름은 영문자로 시작하므로 겹치지 않는다)
PASS_STEPS = 4
PASS_CONTACT = "@pass"
# 읽기 항목에 ok가 아닌 셀이 있을 때의 항목 failure reason(셀마다의 까닭은 run.json read.results)
READ = "read"
# 목표 풀이가 ok가 아닌 셀의 V_read 항목 status(run/target.md 식 T6)
SKIPPED = "skipped"
# 동작 시퀀스(S-3): 전위만 풀이의 solver_log contact 칸(point 빈 칸, bias = gate 전압), 항목 failure reason
SEQUENCE_CONTACT = "@seq"
SEQUENCE_RAMP = "sequence-ramp"
SEQUENCE_STEP = "sequence-step"
SEQUENCE_READ = "sequence-read"
INTEGRATOR = "heun"


class _PassStepFailed(Exception):
    """B′ 통과 WL 계단 하나가 수렴하지 않았다. ``fraction``은 그 계단의 목표 비율 k/4다."""

    def __init__(self, fraction: float) -> None:
        super().__init__(fraction)
        self.fraction = fraction


def run_structure(
    structure: Structure,
    out_dir: Path,
    *,
    source_text: str,
    mesh: str = "base",
    role: str = "primary",
    prepare: bool = True,
    threads: int | None = None,
    jobs: int = 1,
    thread_value=None,
) -> Path:
    """구조를 풀어 ``out_dir``에 공통 형식 결과를 쓰고 그 경로를 돌려준다.

    ``prepare``가 참이면 ``prepare_out_dir``로 폴더를 준비한다(거짓이면 호출자가 이미 준비했다).
    ``threads``는 DEVSIM 모델 평가 스레드 수(None이면 ``default_threads(jobs)``), ``jobs``는 이 실행이 속한 동시 실행 수로
    run.json ``parallel``에 남긴다(E-1·E-3). 스레드 수는 결과 바이트를 바꾸지 않는다(E-4).
    ``thread_value``(``.value``를 가진 공유 값, 배치 부모가 고친다)가 있으면 solve마다 직전에 읽어 스레드 수를 바꾸고
    바꾼 기록을 run.json ``parallel.thread_changes``에 남긴다(B-20). ``threads``는 그 시작 값이고 공유 값이 없으면 키도 없다.
    ``mesh``가 ``bisect``이면 2D 축 노드를 이분한 반분 메쉬로 푼다(D-22), ``role``은 run.json role이다.
    스윕이 실패해도 예외 없이 run.json status failed로 돌아온다. 예외가 나면 run.json에 failed와 까닭을
    남기고 다시 던진다.
    """
    out_dir = Path(out_dir)
    if prepare:
        prepare_out_dir(out_dir)
    if threads is None:
        threads = default_threads(jobs)
    ds = load_devsim()
    dimension = structure.dimension
    with (out_dir / "engine.log").open("w", encoding="utf-8") as log, contextlib.redirect_stdout(log):
        try:
            ds.reset_devsim()
            set_precision(ds, True)
            parallel = {**configure_threads(ds, threads, dimension=dimension), "jobs": jobs}
            if thread_value is not None:
                parallel["thread_changes"] = []
            _Run(
                ds, structure, out_dir, source_text, mesh=mesh, role=role, parallel=parallel, thread_value=thread_value
            ).execute()
        finally:
            set_precision(ds, False)
            ds.set_parameter(name="threads_available", value=1)
            ds.reset_devsim()
    return out_dir


class OutputDirExistsError(FileExistsError):
    """출력 폴더에 이전 결과가 아닌 내용이 있어 덮어쓰지 않는다. cli는 이것만 입력 오류(1)로 받는다(B-16)."""


def prepare_out_dir(out_dir: Path) -> None:
    """``out_dir``에 이전 실행 결과(run.json)가 있으면 지우고 새로 만든다. 다른 내용이 든 폴더는 ``OutputDirExistsError``로 거부한다."""
    if out_dir.exists() and any(out_dir.iterdir()):
        marker = out_dir / "run.json"
        if not marker.is_file() or json.loads(marker.read_text(encoding="utf-8")).get("kind") != KIND:
            raise OutputDirExistsError(f"{out_dir}에 이전 실행 결과가 아닌 파일이 있어 덮어쓰지 않는다")
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)


def _failure(reason: str) -> dict:
    return {"target_bias": None, "last_converged_bias": None, "last_step": None, "attempts": 0, "reason": reason}


def _provenance(ds: types.ModuleType) -> dict:
    engine = engine_info(ds)
    versions = {"opentcad": metadata.version("opentcad"), "devsim": engine["version"], "python": platform.python_version()}
    versions.update({pkg: metadata.version(pkg) for pkg in ("numpy", "scipy", "matplotlib")})
    return {"host": platform.node(), "versions": versions, "engine": engine}


def _segments(entry) -> list[dict] | None:
    """run.json 스윕 선언의 ``segments``(D-14): 구간 스윕이면 [{from, to, step}], 한 간격 스윕이면 None."""
    if entry.sweep.segments is None:
        return None
    out = []
    start = entry.sweep.start
    for to, step in entry.sweep.segment_list():
        out.append({"from": start, "to": to, "step": step})
        start = to
    return out


def _read_declaration(entry) -> dict:
    """run.json 읽기 항목 선언(format.md "셀 읽기(read)"): 스윕 키는 모두 null이고 ``read``에 셀과 시작 전압이 있다.

    V_read 목록(구조 파일 ``read.at``)이 있을 때만 ``read.at``을 더한다(없으면 바이트 그대로).
    """
    read = {"cells": list(entry.read.cells), "start": list(entry.read.start)}
    if entry.read.at is not None:
        read["at"] = list(entry.read.at)
    return {
        "name": entry.name,
        "contact": None,
        "from": None,
        "to": None,
        "step": None,
        "n_requested": None,
        "bias": dict(entry.bias) if entry.bias else None,
        "segments": None,
        "read": read,
    }


def _sequence_declaration(entry) -> dict:
    """run.json 동작 시퀀스 항목 선언(S-4): 스윕 키는 모두 null이고 ``sequence``에 셀·시작 전압·op·모델이 있다(``read`` 키 없음).

    model A·B는 구조 파일 ``tunneling``의 장벽·질량으로 fn_tunneling.md 식 F2에서 정한다. op는 적은 키만 쓴다.
    """
    spec = entry.sequence
    a, b = fn_coefficients(spec.tunneling.barrier, spec.tunneling.mass)
    return {
        "name": entry.name,
        "contact": None,
        "from": None,
        "to": None,
        "step": None,
        "n_requested": None,
        "bias": dict(entry.bias) if entry.bias else None,
        "segments": None,
        "sequence": {
            "cell": spec.cell,
            "start": spec.start,
            "ops": [op.model_dump(mode="json", exclude_none=True) for op in spec.ops],
            "model": {
                "A": a,
                "B": b,
                "barrier": spec.tunneling.barrier,
                "mass": spec.tunneling.mass,
                "dvth_max": spec.dvth_max,
                "integrator": INTEGRATOR,
            },
        },
    }


class _Run:
    """한 번의 실행. DEVSIM 호출은 모두 ``execute`` 안(``engine.log`` 리다이렉트 아래)에서 일어난다."""

    def __init__(
        self,
        ds: types.ModuleType,
        structure: Structure,
        out_dir: Path,
        source_text: str,
        *,
        mesh: str,
        role: str,
        parallel: dict,
        thread_value=None,
    ) -> None:
        self.ds = ds
        self.parallel = parallel
        self.thread_value = thread_value
        self.start_threads = self.threads = parallel.get("threads")  # 시작 값. ``threads``는 지금 DEVSIM에 적용한 값이다
        self.solves = 0
        self._unrecorded_change: list | None = None
        self.structure = structure
        self.out_dir = out_dir
        self.source_text = source_text
        self.mesh = mesh
        self.role = role
        self.solver = structure.solver
        self.spec = structure_spec(structure)
        self.resolved = assemble.resolved_parameters(self.spec)
        self.grids = {
            entry.name: grid(entry.sweep.start, entry.sweep.segment_list()) for entry in structure.solve if entry.sweep is not None
        }
        mosfet = structure.device is not None and structure.device.kind == "mosfet"
        self.geometry = mosfet_geometry(structure) if mosfet else None
        self.info: DeviceInfo
        self.geometry_check: dict | None = None  # build 뒤에 정해지고 run.json 닫기에서 쓴다(원통·전하 실행만)
        self.state: dict | None = None
        # 동작 시퀀스의 트랩층 상태(영역, 노드 FixedCharge 농도): None이 아니면 ``_build``가 소자를 조립할 때마다 덮는다
        self._charge_state: tuple[str, np.ndarray] | None = None
        self.meta: dict
        self.writer: RunWriter
        self.failed = False
        self.diagnostics: dict = {}
        self._finished: set[str] = set()
        self._attempts: dict[str, int] = {}

    # 실행 -----------------------------------------------------------------

    def execute(self) -> None:
        self.meta = self._meta()
        self.linear_sweep = extraction.linear_gate_sweep(self.meta) if self.structure.dimension >= 2 else None
        self.writer = RunWriter(self.out_dir, self.meta)
        try:
            self._execute()
        except Exception as e:
            reason = f"exception: {e}"
            for entry in self.structure.solve:
                if entry.name not in self._finished:
                    self._finish(entry.name, "failed", _failure(reason))
            self.writer.close(
                "failed", diagnostics={**self.diagnostics, "failure": {"reason": reason}}, geometry_check=self.geometry_check
            )
            raise

    def _device_meta(self) -> dict:
        """run.json ``device``(D-13). 1D는 다이오드, MOSFET은 역할·기하·C_ox.

        3D 상자 모드는 ``W``가 W_eff, ``roles.body``·``x_j``가 null이고 ``geometry: "box"``와 채널 가운데 ``center``(cm)를 더한다.
        새 두 키는 상자 모드에서만 쓴다(늘이기·1D·2D run.json은 바이트 그대로).
        2D 수직 gate 셀(``x_j`` None)은 ``C_ox``가 절연체 스택 직렬 용량/넓이(``_stack_c_ox``)이고, 원통이면 ``coordinates``를 더한다.
        """
        if self.geometry is None:
            return {"kind": "diode"}
        device, g = self.structure.device, self.geometry
        vertical = self.structure.dimension == 2 and g.x_j is None
        if vertical:
            c_ox = self._stack_c_ox()
        else:
            gate_material = next(r.material for r in self.structure.regions if r.name == g.gate_region)
            c_ox = self.resolved[gate_material]["eps_r"].value * CONSTANTS["eps_0"].value / g.t_ox
        meta = {
            "kind": "mosfet",
            "channel": device.channel,
            "roles": {role: getattr(device, role) for role in ("gate", "source", "drain", "body")},
            "L": g.L,
            "t_ox": g.t_ox,
            "W": g.W,
            "C_ox": c_ox,
            "x_j": g.x_j,
            "n_a": g.n_a,
            "n_d": g.n_d,
            "gate_region": g.gate_region,
            "semiconductor_region": g.semiconductor_region,
        }
        if self.structure.box3d:
            meta["geometry"] = "box"
            meta["center"] = list(g.center)
        if self.structure.coordinates == "cylindrical":
            meta["coordinates"] = "cylindrical"
        if g.cell is not None:  # 스트링만: 선택 WL과 WL 이름(y 아래끝 오름차순)
            contacts = {c.name: c for c in self.structure.contacts}
            meta["cell"] = g.cell
            meta["cells"] = sorted(word_lines(self.structure), key=lambda name: contacts[name].y[0])
        return meta

    def _stack_c_ox(self) -> float:
        """수직 gate 셀의 C_ox(F/cm^2): gate 선분 가운데 높이에서 반도체 바깥면(r_s)과 gate 사이 절연체 층의 직렬 용량/넓이.

        원통 1/(r_s Σ_k ln(r_{k+1}/r_k)/ε_k)(채널 표면 r_s 기준 넓이), 직교 1/Σ_k (t_k/ε_k). 한 층 직교면 ε/t_ox와 같다(format.md "device").
        층은 구조 검사(절연체 사슬)가 빈틈 없이 잇는다고 보장한 영역이다.
        """
        structure, g = self.structure, self.geometry
        gate = next(c for c in structure.contacts if c.name == structure.device.gate)
        radius = next(r.x[1] for r in structure.regions if r.name == g.semiconductor_region)
        z_mid = 0.5 * (gate.y[0] + gate.y[1])
        tol = 1e-9 * gate.x
        series = 0.0
        for r in structure.regions:
            if r.x[0] >= radius - tol and r.x[1] <= gate.x + tol and r.y[0] <= z_mid <= r.y[1]:
                eps = self.resolved[r.material]["eps_r"].value * CONSTANTS["eps_0"].value
                if structure.coordinates == "cylindrical":
                    series += radius * math.log(r.x[1] / r.x[0]) / eps
                else:
                    series += (r.x[1] - r.x[0]) / eps
        return 1.0 / series

    def _meta(self) -> dict:
        s = self.solver
        sweeps = []
        for entry in self.structure.solve:
            if entry.read is not None:
                sweeps.append(_read_declaration(entry))
                continue
            if entry.sequence is not None:
                sweeps.append(_sequence_declaration(entry))
                continue
            points = self.grids[entry.name]
            bias = dict(entry.bias) if entry.bias else None
            sweeps.append(
                {
                    "name": entry.name,
                    "contact": entry.sweep.contact,
                    "from": entry.sweep.start,
                    "to": points[-1],
                    "step": entry.sweep.step,
                    "n_requested": len(points) + leading_points(bias, points[0]),
                    "bias": bias,
                    "segments": _segments(entry),
                    **({} if entry.extract_vth_ss else {"extract_vth_ss": False}),  # 기본값(true)은 키를 쓰지 않는다
                }
            )
        solver_settings = {
            "max_iterations": s.max_iterations,
            "relative_error": s.relative_error,
            "absolute_error": s.absolute_error,
            "potential_absolute_error": s.potential_absolute_error,
            "min_step": s.min_step,
            "max_retries": s.max_retries,
            "equilibrium_max_iterations": EQUILIBRIUM_MAX_ITERATIONS,
        }
        if self.structure.dimension >= 2:
            solver_settings["mesh"] = self.mesh
        if uses_gmsh(self.structure):
            solver_settings["mesher"] = "gmsh"  # 2D devsim 메셔의 run.json에는 키가 없다
        # 이전 run.json과 같은 구조 덤프를 위해 새 키의 기본값만 생략한다.
        default_extraction = {i: {"extract_vth_ss"} for i, entry in enumerate(self.structure.solve) if entry.extract_vth_ss}
        return {
            "name": self.structure.name,
            "solver": "devsim",
            "role": self.role,
            "dimension": self.structure.dimension,
            "device": self._device_meta(),
            "units": {
                "length": "cm",
                "potential": "V",
                "concentration": "cm^-3",
                "edge_current_density": "A/cm^2",
                "terminal_current": CYLINDRICAL_TERMINAL_CURRENT
                if self.structure.coordinates == "cylindrical"
                else _TERMINAL_CURRENT[self.structure.dimension],
            },
            "current_method": "contact_current",
            "precision": {name: True for name in EXTENDED_PARAMETERS},
            "solver_settings": solver_settings,
            "parallel": self.parallel,
            "temperature": self.structure.temperature,
            "parameters": {
                material: {name: p.as_dict() for name, p in params.items()} for material, params in self.resolved.items()
            },
            "structure": self.structure.model_dump(mode="json", by_alias=True, exclude={"solve": default_extraction}),
            "sweeps": sweeps,
            "provenance": _provenance(self.ds),
        }

    def _execute(self) -> None:
        self.writer.write_input(self.source_text)
        self.info = self._build()
        regions, contacts = extract.mesh_arrays(self.ds, self.info)
        self.writer.write_mesh(
            regions,
            contacts,
            region_materials={r.name: r.material for r in self.structure.regions},
            contact_types=self.info.contact_types,
        )
        self.state = self._equilibrate()
        usable = self.state is not None
        for entry in self.structure.solve:
            if usable:
                if entry.read is not None:
                    usable = self._run_read(entry)
                elif entry.sequence is not None:
                    usable = self._run_sequence(entry)
                else:
                    usable = self._run_sweep(entry)
            else:
                self._fail_sweep(entry.name, _failure(EQUILIBRIUM))
        if not usable:
            self.diagnostics["failure"] = {"reason": EQUILIBRIUM}
        self.writer.close(
            "failed" if self.failed else "ok", diagnostics=self.diagnostics or None, geometry_check=self.geometry_check
        )

    # 열평형 ---------------------------------------------------------------

    def _equilibrate(
        self,
        sweep: str = EQUILIBRIUM,
        contact: str | None = None,
        bias: float = 0.0,
        passes: dict[str, float] | None = None,
    ) -> dict | None:
        """전위만 -> (켠 모델의 연속 단계) -> 드리프트-확산 순서로 열평형을 풀고 해를 돌려준다. 수렴하지 않으면 None.

        연속 단계(B-10, ``assemble.continuation``)가 있으면 전위 전용 solve 뒤 그 모델을 조립하고 단계마다 파라미터를 넣어 풀며
        solver_log에 `equilibrium` 행(contact = 단계 이름, bias = 인자)으로 남긴다. 한 단계라도 수렴하지 않으면 열평형 실패다.
        목록이 비면 이전과 같은 호출만 한다.
        ``contact``가 있으면(H-10b ``_restart_at``) 그 전극을 ``bias``에 두고 풀며 전위·드리프트-확산 행을 ``sweep`` 이름,
        점 번호 없이 contact = 그 전극, bias = 그 값으로 남긴다.
        ``passes``(B′, 통과 WL 전극 → 목표 V)가 있으면 그 전위만 solve 뒤 k = 1..4마다 모든 통과 WL을 목표·k/4에 두고 전위만 다시 풀며
        solver_log에 contact = ``@pass``, bias = k/4 행으로 남긴다. 한 계단이라도 수렴하지 않으면 ``_PassStepFailed``를 낸다.
        """
        assemble.potential_only(self.ds, self.spec)
        if contact is not None:
            set_bias(self.ds, self.info.device, contact, bias)
        outcome = self._potential(EQUILIBRIUM_MAX_ITERATIONS)
        self._record(sweep, None, contact, bias, None, outcome)
        if not outcome.converged:
            return None
        for k in range(1, PASS_STEPS + 1) if passes else ():
            fraction = k / PASS_STEPS
            for name, value in passes.items():
                set_bias(self.ds, self.info.device, name, value * fraction)
            outcome = self._potential(EQUILIBRIUM_MAX_ITERATIONS)
            self._record(sweep, None, PASS_CONTACT, fraction, None, outcome)
            if not outcome.converged:
                raise _PassStepFailed(fraction)
        steps = assemble.continuation(self.spec)
        if steps:
            assemble.quantum_potential_only(self.ds, self.spec)
            for step in steps:
                for region, values in step["parameters"].items():
                    for name, value in values.items():
                        self.ds.set_parameter(device=self.spec.device, region=region, name=name, value=value)
                outcome = self._solve(EQUILIBRIUM_MAX_ITERATIONS)
                self._record(sweep, None, step["label"], step["factor"], None, outcome)
                if not outcome.converged:
                    return None
        assemble.drift_diffusion(self.ds, self.spec)
        outcome = self._solve(EQUILIBRIUM_MAX_ITERATIONS)
        self._record(sweep, None, contact, bias, None, outcome)
        return extract.solution_values(self.ds, self.info) if outcome.converged else None

    def _rebuild(self) -> None:
        """소자를 새로 만들고 열평형을 다시 푼다(``self.state``가 None이면 실패)."""
        self._fresh_device()
        self.state = self._equilibrate()

    def _restart_at(self, sweep: str, gate: str, value: float, passes: dict[str, float] | None = None) -> dict | None:
        """H-10b: 소자를 새로 만들고 열평형을 gate = ``value``(다른 전극 0 V, B′면 통과 WL = ``passes``)에서 푼다.

        수렴하면 None, 아니면 failure ``details``에 더할 키(통과 WL 계단 실패면 ``stage``·``fraction``, 그 밖은 빈 dict)다.
        ``self.state``(0 V 열평형 해)는 바꾸지 않는다. 다음 스윕은 지금처럼 그 해로 점 0부터 푼다.
        """
        self._fresh_device()
        try:
            return None if self._equilibrate(sweep, gate, value, passes) is not None else {}
        except _PassStepFailed as failed:
            return {"stage": "pass-step", "fraction": failed.fraction}

    def _restart_passes(self, bias: dict[str, float]) -> dict[str, float]:
        """B′: 스트링(기하 ``cell``이 있다)의 고정 바이어스 가운데 oxide 전극(통과 WL)만. 전류가 없어 재시작 열평형에서 곧바로 목표에 둔다.

        스트링이 아니면 oxide 고정 바이어스 전극이 있어도 빈 dict다(재시작 뒤 다른 고정 바이어스와 함께 ramp).
        """
        if self.geometry.cell is None:
            return {}
        return {c: v for c, v in bias.items() if self.info.contact_types[c] == "oxide"}

    def _fresh_device(self) -> None:
        """DEVSIM을 초기화하고 실행 시작과 같은 정밀도·스레드 설정으로 소자를 다시 조립한다."""
        self.ds.reset_devsim()
        set_precision(self.ds, True)
        # MKL 스레드(3D)는 시작 값 그대로 두고 threads_available만 지금 값으로 돌린다(B-20).
        configure_threads(self.ds, self.start_threads, dimension=self.structure.dimension)
        self.ds.set_parameter(name="threads_available", value=self.threads)
        self.info = self._build()

    def _build(self) -> DeviceInfo:
        msh_path = self.out_dir / MSH_FILE if uses_gmsh(self.structure) else None
        info = build_device(self.ds, self.structure, self.spec, mesh=self.mesh, msh_path=msh_path)
        self.geometry_check = info.geometry_check
        if self._charge_state is not None:
            self._apply_charge_state(info)
        return info

    def _apply_charge_state(self, info: DeviceInfo) -> None:
        """동작 시퀀스 상태(``_charge_state``)를 트랩층 노드 해 FixedCharge에 넣는다(fn_tunneling.md 식 F5)."""
        region, conc = self._charge_state
        self.ds.set_node_values(device=info.device, region=region, name=poisson.FIXED_CHARGE, values=[float(v) for v in conc])

    # 스윕 -----------------------------------------------------------------

    def _run_sweep(self, entry) -> bool:
        """스윕 하나. 이어서 다음 스윕을 풀 수 있으면(열평형이 살아 있으면) True."""
        sweep = entry.sweep
        points = self.grids[entry.name]
        bias = dict(entry.bias) if entry.bias else {}
        offset = leading_points(bias, points[0])
        # H-10: from ≠ 0(3D gate)이면 점 0은 0 V 열평형이고, 스윕 ramp가 0 V에서 시작해 from에 닿는 시도가 점 1이다.
        # H-10b: 2D gate 스윕의 from ≠ 0(원통·전하 구조, 구조 검사가 보장)은 점 0 뒤 gate = from에서 열평형을 다시 푼다.
        restart = points[0] != 0 and self.structure.dimension == 2 and sweep.contact == self.structure.device.gate
        negative = points[0] != 0 and not restart
        zero = 0.0 if points[0] != 0 else points[0]
        fields = _FieldPoints(self, entry.name, points, offset, entry.extract_vth_ss)

        def store(point: int, value: float, fixed: bool) -> None:
            biases = {c: 0.0 for c in self.info.contacts}
            if fixed:
                biases.update(bias)
            biases[sweep.contact] = value
            fields.push(point, value, biases, extract.currents(self.ds, self.info))

        try:
            for contact in self.info.contacts:
                set_bias(self.ds, self.info.device, contact, 0.0)
            extract.restore_solution(self.ds, self.info, self.state)
            outcome = self._solve(EQUILIBRIUM_MAX_ITERATIONS)
            self._record(entry.name, 0, sweep.contact, zero, 0.0, outcome)
            if not outcome.converged:
                self._rebuild()
                if self.state is None:
                    self._fail_sweep(entry.name, _failure(EQUILIBRIUM))
                    return False
            store(0, zero, fixed=False)
            details = {"gate": sweep.contact, "from": points[0], "hint": RESTART_HINT}
            # B′: 재시작이 통과 WL을 목표에 두므로 뒤의 ramp는 나머지 전극만 올린다(passes가 비면 지금 경로 그대로)
            passes = self._restart_passes(bias) if restart else {}
            stage = self._restart_at(entry.name, sweep.contact, points[0], passes) if restart else None
            if stage is not None:
                details = {"gate": sweep.contact, "from": points[0], **stage, "hint": RESTART_HINT}
                failure = {**_failure(EQUILIBRIUM_AT_GATE), "target_bias": points[0], "details": details}
                self._fail_sweep(entry.name, failure)
                self._rebuild()  # 다음 스윕이 쓸 소자(0 V 열평형)를 되살린다
                return self.state is not None

            ramped = {c: v for c, v in bias.items() if c not in passes}
            result = self._ramp_bias(entry.name, ramped, labeled=not negative)
            if result is not None and restart:
                # 점 1에 닿기 전 고정 바이어스 ramp 실패: gate = from이 떠 있는 몸체 쪽이면 여기서 멈춘다(같은 안내)
                result.failure = {**result.failure, "details": details}
            if result is None:
                if not negative:
                    start, grid, first = points[0], points[1:], offset + 1
                    if offset:  # 고정 바이어스(D-9) 또는 H-10b 재시작: 점 1 = (from, 고정 바이어스)
                        store(1, points[0], fixed=True)
                else:  # H-10: 0 V에서 from까지의 반분 중간 점은 solver_log에만 남고, from이 점 1이다.
                    start, grid, first = 0.0, points, offset

                def solve_at(value: float) -> SolveOutcome:
                    set_bias(self.ds, self.info.device, sweep.contact, value)
                    return self._solve(self.solver.max_iterations)

                def log(point: int | None, bias: float, step: float, outcome: SolveOutcome) -> None:
                    self._record(entry.name, point, sweep.contact, bias, step, outcome)

                result = ramp(
                    solve_at,
                    start,
                    grid,
                    min_step=self.solver.min_step,
                    max_retries=self.solver.max_retries,
                    first_point=first,
                    log=log,
                    on_point=lambda point, value: store(point, value, fixed=True),
                )
            fields.finish()
        finally:
            fields.drop()  # 예외로 빠져나와도 쥐고 있던 필드 배열을 놓는다(이미 수렴한 점의 I-V 행은 이미 썼다)
        if result.status == "failed":
            self._fail_sweep(entry.name, result.failure)
        else:
            self._finish(entry.name, "ok", None)
        return True

    def _run_read(self, entry) -> bool:
        """읽기 항목 하나(format.md "셀 읽기(read)"). 이어서 다음 solve 항목을 풀 수 있으면 True.

        점 0은 스윕과 같이 모든 전극 0 V로 열평형 해를 되돌려 풀어 필드와 함께 저장한다. 그 뒤 셀마다 ``_read_cell``이 새 소자에서 읽고,
        평가점은 셀 차례로 점 1부터 이어 센다. 한 셀이 실패해도 나머지 셀을 읽고, ok가 아닌 셀이 있으면 항목이 failure reason ``read``로
        실패한다. V_read 항목(``at``)이 ok·skipped가 아니어도 항목이 같은 reason으로 실패하고 details에 ``at: [{cell, bias}]``을 더한다
        (run/target.md 식 T6). 셀마다 새 소자라 셀 결과는 읽는 차례와 무관하고, 벽시계·스레드 수는 입력이 아니다(run/target.md "셀마다 재시작").
        다음 solve 항목은 H-10b 재시작 뒤 스윕과 같이 보관한 0 V 열평형 해를 되돌려 점 0부터 푼다.
        """
        name = entry.name
        if not self._point_zero(name):
            return False
        results: list[dict] = []
        for k in range(len(entry.read.cells)):
            results.append(self._read_cell(entry, k, 1 + sum(r["n_points"] for r in results)))
        failed = [r["cell"] for r in results if r["status"] != "ok"]
        at_failed = [
            {"cell": r["cell"], "bias": a["bias"]} for r in results for a in r.get("at", ()) if a["status"] not in ("ok", SKIPPED)
        ]
        if failed or at_failed:
            details: dict = {"cells": failed}
            if at_failed:
                details["at"] = at_failed
            self._fail_sweep(name, {**_failure(READ), "details": details}, results)
        else:
            self._finish(name, "ok", None, results)
        if results[-1]["status"] == EQUILIBRIUM_AT_GATE:
            # 실패한 재시작은 소자를 전위만 조립한 채로 둘 수 있다: 다음 solve 항목이 쓸 소자(0 V 열평형)를 되살린다(_run_sweep과 같다)
            self._rebuild()
            return self.state is not None
        return True

    def _point_zero(self, name: str) -> bool:
        """읽기·동작 시퀀스 항목의 점 0: 모든 전극 0 V로 열평형 해를 되돌려 풀고 필드와 함께 저장한다.

        풀리지 않으면 소자를 새로 조립해 열평형을 다시 풀고, 그것도 실패하면 항목을 ``equilibrium``으로 닫고 False다.
        """
        for contact in self.info.contacts:
            set_bias(self.ds, self.info.device, contact, 0.0)
        extract.restore_solution(self.ds, self.info, self.state)
        outcome = self._solve(EQUILIBRIUM_MAX_ITERATIONS)
        self._record(name, 0, None, 0.0, 0.0, outcome)
        if not outcome.converged:
            self._rebuild()
            if self.state is None:
                self._fail_sweep(name, _failure(EQUILIBRIUM))
                return False
        zero = {c: 0.0 for c in self.info.contacts}
        self.writer.add_point(name, 0, zero, extract.currents(self.ds, self.info), extract.fields(self.ds, self.info))
        return True

    def _run_sequence(self, entry) -> bool:
        """동작 시퀀스 항목 하나(S-3). 점 0은 읽기 항목과 같고, 그 뒤 ``_Sequence``가 op를 차례로 푼다.

        실패 규칙: op 앞 gate ramp(0 V 풀이 포함)가 풀리지 않으면 ``sequence-ramp``, 걸음 풀이가 풀리지 않으면 ``sequence-step``
        (details op_index·t_op)으로 그 자리에서 멈춘다(아직 읽지 않은 체크포인트는 result null). 읽기는 체크포인트 result에 남고
        ok가 아닌 체크포인트가 있으면 항목이 ``sequence-read``로 실패한다(details checkpoints = 그 번호). 어떤 끝이든 상태 훅(``_charge_state``)을 None으로 돌린다.
        sequence는 구조 파일의 유일한 solve 항목이라(구조 검사) 뒤에 풀 항목이 없다.
        """
        name = entry.name
        if not self._point_zero(name):
            return False
        run = _Sequence(self, entry)
        try:
            failure = run.execute()
        finally:
            self._charge_state = None
        if failure is None:
            self._finish(name, "ok", None, checkpoints=run.checkpoints, v0=run.v0)
        else:
            self._fail_sweep(name, failure, checkpoints=run.checkpoints, v0=run.v0)
        return True

    def _read_cell(self, entry, k: int, first: int) -> dict:
        """읽기 셀 ``entry.read.cells[k]`` 하나를 읽고 run.json 셀 결과를 돌려준다. ``first``는 이 셀 첫 평가점의 점 번호다.

        재시작은 H-10b + B′(``_restart_at``)이고 읽기 본문은 ``_read_one``이다.
        """
        return self._read_one(
            entry.name, entry.read.cells[k], entry.read.start[k], dict(entry.bias), entry.read.at, first, self._restart_at
        )[0]

    def _read_one(
        self,
        name: str,
        cell: str,
        start: float,
        fixed: dict[str, float],
        at: list[float] | None,
        first: int,
        restart: Callable[[str, str, float, dict[str, float]], dict | None],
    ) -> tuple[dict, tuple[tuple[float, float], ...]]:
        """셀 ``cell`` 하나를 시작 전압 ``start``에서 읽고 (run.json 셀 결과, 목표 풀이의 평가점 (V, I_drain) 평가 차례)를 돌려준다.
        목표 풀이에 닿기 전에 멈추면 평가점은 비었다. ``first``는 첫 평가점의 점 번호,
        ``fixed``는 고정 바이어스, ``at``은 V_read 목록(없으면 None), ``restart``는 ``_restart_at``과 같은 꼴의 재시작이다.

        새 소자에서 그 셀 = start, 나머지 oxide 고정 바이어스 전극(통과 WL) = 목표로 열평형을 다시 풀고(``restart``)
        나머지 고정 바이어스(drain)를 올린 뒤 start에서 한 번 풀어 첫 평가점으로 삼는다. 그다음 ``find_crossing``(run/target.md 식 T1–T4)이
        고르는 전압마다 ``ramp``로 옮겨 drain 전류를 잰다. 평가점마다 iv 행(필드 없음)과 그 점 번호의 solver_log 행을 쓴다.
        점 번호는 그 평가점에 닿아 수렴한 시도에만 붙인다(닿지 못한 시도의 번호가 다음 셀의 첫 평가점 번호와 겹치지 않게).
        I_crit는 그 셀의 기하(``cell_geometry``)에서 정한다.
        V_read 목록(``read.at``)이 있으면 목표 풀이가 ok일 때만 같은 소자에서 마지막 평가 전압부터 at 차례로 옮겨 drain 전류를 잰다
        (run/target.md 식 T6, ``read_currents``). 그 시도는 solver_log에만 point 빈 칸으로 남고 iv 행·점 번호는 없다.
        목표 풀이가 ok가 아니면 모든 at 항목이 ``skipped``다.
        """
        types = self.info.contact_types
        g = cell_geometry(self.structure, cell)
        i_crit = extraction.critical_current(g.L, g.W)
        n_points = 0

        def result(
            status: str, failure: dict | None, currents: list[dict] | None = None, evaluated: tuple = ()
        ) -> tuple[dict, tuple[tuple[float, float], ...]]:
            points = [first, first + n_points - 1] if n_points else None
            out = {"cell": cell, "status": status, "i_crit": i_crit, "points": points, "n_points": n_points, "failure": failure}
            if at is not None:  # 식 T6: 목표 풀이가 ok가 아니면 V_read를 재지 않는다
                skipped = [{"bias": v, "status": SKIPPED, "i_drain": None, "failure": None} for v in at]
                out["at"] = skipped if currents is None else currents
            return out, evaluated

        passes = {c: v for c, v in fixed.items() if types[c] == "oxide" and c != cell}
        stage = restart(name, cell, start, passes)
        if stage is not None:
            return result(EQUILIBRIUM_AT_GATE, {"reason": EQUILIBRIUM_AT_GATE, "details": stage})
        ramped = self._ramp_bias(name, {c: v for c, v in fixed.items() if types[c] != "oxide"}, labeled=False)
        if ramped is not None:
            return result(ramped.failure["reason"], ramped.failure)
        outcome = self._solve(self.solver.max_iterations)
        self._record(name, first if outcome.converged else None, cell, start, 0.0, outcome)
        if not outcome.converged:  # 목표 풀이의 solve_failed와 같은 꼴(run/target.md "실패")
            return result("solve_failed", {"reason": "solve_failed", "bias": start})

        drain = self.structure.device.drain
        voltage = start
        ramp_failure: dict | None = None

        def store(value: float) -> float:
            """지금 풀린 평가점(셀 = ``value``)의 iv 행을 쓰고 drain 전류를 돌려준다."""
            nonlocal n_points
            currents = extract.currents(self.ds, self.info)
            biases = {**{c: 0.0 for c in self.info.contacts}, **fixed, cell: value}
            self.writer.add_point(name, first + n_points, biases, currents, {})
            n_points += 1
            return currents[drain][2]

        def solve_at(value: float) -> SolveOutcome:
            set_bias(self.ds, self.info.device, cell, value)
            return self._solve(self.solver.max_iterations)

        def log(point: int | None, bias: float, step: float, outcome: SolveOutcome) -> None:
            self._record(name, point if outcome.converged else None, cell, bias, step, outcome)

        def evaluate(target: float) -> float | None:
            nonlocal voltage, ramp_failure
            moved = ramp(
                solve_at,
                voltage,
                [target],
                min_step=self.solver.min_step,
                max_retries=self.solver.max_retries,
                first_point=first + n_points,
                log=log,
                on_point=lambda point, value: None,
            )
            if moved.status == "failed":
                ramp_failure = moved.failure
                return None
            voltage = target
            return store(target)

        found = find_crossing(evaluate, start, store(start), i_crit)
        failure = found.failure if ramp_failure is None else {**found.failure, "details": ramp_failure}
        if at is None or found.status != "ok":
            return result(found.status, failure, evaluated=found.points)

        def ramp_to(v_from: float, v: float):
            """식 T6의 한 걸음: 셀 전극을 v_from에서 v로 옮긴다(모든 시도 point 빈 칸). 닿으면 drain 전류도 돌려준다."""
            moved = ramp(
                solve_at,
                v_from,
                [v],
                min_step=self.solver.min_step,
                max_retries=self.solver.max_retries,
                first_point=0,
                log=lambda point, bias, step, outcome: self._record(name, None, cell, bias, step, outcome),
                on_point=lambda point, value: None,
            )
            return moved, extract.currents(self.ds, self.info)[drain][2] if moved.status == "ok" else None

        return result(found.status, failure, read_currents(ramp_to, voltage, at), found.points)

    def _gate_ramp(self, gate: str, value: float, log: Callable[[float, float | None, SolveOutcome], None]):
        """동작 시퀀스의 전위만 gate ramp(S-3): 새 소자(상태 훅이 트랩층 FixedCharge를 덮는다)를 전위만 조립해 gate 0 V에서 풀고
        (열평형 반복 상한) gate를 0 V → ``value``를 n = ceil(|value|) 계단으로 ``ramp``한다(``solver.max_iterations``·``min_step``·``max_retries``).
        풀이마다 ``log(bias, step, outcome)``을 부른다. 0 V 풀이가 실패하면 None, 아니면 ramp의 ``RampResult``다.
        """
        self._fresh_device()
        assemble.potential_only(self.ds, self.spec)
        outcome = self._potential(EQUILIBRIUM_MAX_ITERATIONS)
        log(0.0, None, outcome)
        if not outcome.converged:
            return None

        def solve_at(v: float) -> SolveOutcome:
            set_bias(self.ds, self.info.device, gate, v)
            return self._potential(self.solver.max_iterations)

        return ramp(
            solve_at,
            0.0,
            targets(0.0, value, abs(value) / math.ceil(abs(value)))[1:] if value != 0 else [],
            min_step=self.solver.min_step,
            max_retries=self.solver.max_retries,
            log=lambda point, bias, step, outcome: log(bias, step, outcome),
            on_point=lambda point, v: None,
        )

    def _restart_ramped(self, sweep: str, gate: str, value: float, passes: dict[str, float]) -> dict | None:
        """동작 시퀀스 체크포인트 읽기의 재시작(S-3, ``_restart_at``과 같은 꼴): ``_gate_ramp``로 전위만 gate 0 V → ``value`` 계단을
        풀고 드리프트-확산을 조립해 푼다(열평형 반복 상한). 큰 트랩 전하에서 gate = ``value`` 열평형을 곧바로 풀면 수렴하지 않는
        경우(fixed_charge.md 식 7)를 계단으로 피한다. 풀이는 solver_log에 contact = ``gate``, point 빈 칸으로 남는다.
        수렴하면 None, 아니면 failure ``details``(``stage``: ``ramp`` 또는 ``drift-diffusion``)다.
        ``passes``는 빈 dict다: sequence 구조에는 셀 밖의 oxide 전극이 없다(S-2).
        """
        ramped = self._gate_ramp(gate, value, lambda bias, step, outcome: self._record(sweep, None, gate, bias, step, outcome))
        if ramped is None or ramped.status == "failed":
            return {"stage": "ramp"}
        assemble.drift_diffusion(self.ds, self.spec)
        outcome = self._solve(EQUILIBRIUM_MAX_ITERATIONS)
        self._record(sweep, None, gate, value, None, outcome)
        return None if outcome.converged else {"stage": "drift-diffusion"}

    def _ramp_bias(self, sweep: str, bias: dict[str, float], labeled: bool = True):
        """D-10: 고정 바이어스를 선언 순서대로 전극마다 0 V에서 올린다. 모두 닿으면 None, 실패하면 그 ``RampResult``.

        solver_log의 point는 마지막 전극이 목표에 닿는 시도만 1이고, 앞 전극들의 시도는 빈 칸이다.
        ``labeled``가 False면(H-10, 스윕 전극이 아직 from에 없다) 모든 시도가 빈 칸이다.
        """
        contacts = list(bias)
        for k, contact in enumerate(contacts):
            last = k == len(contacts) - 1

            def solve_at(value: float, contact: str = contact) -> SolveOutcome:
                set_bias(self.ds, self.info.device, contact, value)
                return self._solve(self.solver.max_iterations)

            def log(point, bias, step, outcome, contact: str = contact, last: bool = last and labeled) -> None:
                self._record(sweep, point if last else None, contact, bias, step, outcome)

            result = ramp(
                solve_at,
                0.0,
                [bias[contact]],
                min_step=self.solver.min_step,
                max_retries=self.solver.max_retries,
                first_point=1,
                log=log,
                on_point=lambda point, value: None,
            )
            if result.status == "failed":
                return result
        return None

    def _guarded(self, solve: Callable[[], SolveOutcome]) -> SolveOutcome:
        """solve 하나를 NaN 해로부터 지킨다(B-11): 해를 보관하고 풀어, 수렴이라 했는데 해가 유한하지 않으면
        보관한 해로 되돌리고 미수렴으로 바꾼다(반복 수·오차는 DEVSIM 값 그대로). 보관·검사는 읽기뿐이다."""
        self._sync_threads()
        before = extract.solution_values(self.ds, self.info)
        outcome = solve()
        if outcome.converged and not extract.solution_finite(self.ds, self.info):
            extract.restore_solution(self.ds, self.info, before)
            return replace(outcome, converged=False)
        return outcome

    def _sync_threads(self) -> None:
        """solve 직전에 부모가 고친 공유 스레드 수를 읽어 달라졌으면 ``threads_available``만 바꾼다(B-20 (b)·(c)).

        MKL 스레드는 1 그대로다. 공유 값을 읽지 못하거나 1–``MAX_MODEL_THREADS`` 밖이면 시작 값을 쓴다(이미 바꿨다면 시작 값으로 돌아간다).
        바꾼 기록의 점 번호는 이 solve의 시도를 적는 ``_record``가 채운다.
        """
        self.solves += 1
        if self.thread_value is None:
            return
        value = self.start_threads
        try:
            shared = int(self.thread_value.value)
        except (OSError, ValueError):
            pass
        else:
            if 1 <= shared <= MAX_MODEL_THREADS:
                value = shared
        if value == self.threads:
            return
        self.ds.set_parameter(name="threads_available", value=value)
        self.threads = value
        self._unrecorded_change = [self.solves, None, value]
        self.parallel["thread_changes"].append(self._unrecorded_change)

    def _potential(self, maximum_iterations: int) -> SolveOutcome:
        """전위만 solve 하나(열평형 첫 단계와 같은 허용치: ``potential_absolute_error``·``relative_error``)."""
        return self._guarded(
            lambda: extract.dc_solve(
                self.ds,
                absolute_error=self.solver.potential_absolute_error,
                relative_error=self.solver.relative_error,
                maximum_iterations=maximum_iterations,
            )
        )

    def _solve(self, maximum_iterations: int) -> SolveOutcome:
        return self._guarded(
            lambda: extract.dc_solve(
                self.ds,
                absolute_error=self.solver.absolute_error,
                relative_error=self.solver.relative_error,
                maximum_iterations=maximum_iterations,
            )
        )

    # 기록 -----------------------------------------------------------------

    def _record(
        self, sweep: str, point: int | None, contact: str | None, bias: float, step: float | None, outcome: SolveOutcome
    ) -> None:
        """시도 하나를 solver_log에 쓴다: 총계 행 하나와 (영역, 방정식)마다 마지막 반복의 오차 행."""
        if self._unrecorded_change is not None:
            self._unrecorded_change[1] = point
            self._unrecorded_change = None
        attempt = self._attempts[sweep] = self._attempts.get(sweep, 0) + 1
        base = {"sweep": sweep, "attempt": attempt, "point": point, "contact": contact, "bias": bias, "step": step}
        self.writer.log_attempt(**base, converged=outcome.converged, iterations=outcome.iterations)
        for region, equation, abs_error, rel_error in outcome.errors:
            self.writer.log_attempt(
                **base, region=region, equation=equation, abs_error=abs_error, rel_error=rel_error
            )

    def _finish(
        self, sweep: str, status: str, failure: dict | None, read_results: list[dict] | None = None, **sequence
    ) -> None:
        """항목을 닫는다. ``sequence``(동작 시퀀스만)는 writer ``finish_sweep``의 ``checkpoints``·``v0``다."""
        self.writer.finish_sweep(sweep, status, failure, read_results, **sequence)
        self._finished.add(sweep)

    def _fail_sweep(self, sweep: str, failure: dict, read_results: list[dict] | None = None, **sequence) -> None:
        self.failed = True
        self._finish(sweep, "failed", failure, read_results, **sequence)


class _FieldPoints:
    """D-11: 필드를 저장할 점. 1D는 모든 점, 2D는 점 0·격자 마지막 점·선형 게이트 스윕의 k*.

    k*는 스윕 도중 지금까지의 (V_g, I_drain)으로 ``extraction.mobility_point``를 불러 처음 None이 아닌 격자 번호로 고정한다.
    고정 바이어스 행(점 ``offset``부터)만 쓴다. 정하지 못하거나 스윕이 k*에 닿기 전에 멈추면 run.json
    ``diagnostics.field_point``에 까닭을 남긴다. ``mobility``가 거짓(구조 파일 solve의 ``extract_vth_ss: false``, B-12)이면
    ``mobility_point``를 부르지 않아 k*를 정하지 않고 필드는 점 0·마지막 점만 남으며 ``field_point`` 까닭도 남기지 않는다.

    첫 I_crit 교차 점 c에서 k*가 정해질 때 k*는 c이거나 직전 점 c-1이다(V_th가 [V_(c-1), V_c]에 있어 V_th + 1 V에서
    더 가까운 점은 c-1 이상이다). 그래서 k*가 정해지기 전의 점은 I-V 행과 solver_log를 곧바로 쓰되(필드 없이)
    그 점의 필드 배열만 한 점 늦게까지 쥐고 있다가, 다음 점에서 k*가 그 점이면 ``add_fields``로 필드 npz를
    덧붙이고 아니면 버린다(2D 필드 한 벌만 쥔다). 어떤 끝(정상·실패·예외)이든 쥔 배열은 ``drop``으로 놓는다.
    """

    def __init__(self, run: _Run, sweep: str, points: list[float], offset: int, mobility: bool = True) -> None:
        self.run = run
        self.sweep = sweep
        self.points = points
        self.offset = offset
        self.every = run.structure.dimension == 1
        self.last = len(points) - 1 + offset
        self.watch = run.linear_sweep == sweep and mobility
        self.drain = run.structure.device.drain if self.watch else None
        self.i_crit = extraction.critical_current(run.geometry.L, run.geometry.W) if self.watch else None
        self.vg: list[float] = []
        self.i_d: list[float] = []
        self.k: int | None = None
        self.stored: set[int] = set()
        self.held: tuple[int, dict, dict] | None = None  # (점, 바이어스, 필드): 필드만 한 점 늦게까지 쥔 이미 쓴 점

    def push(
        self, point: int, value: float, biases: dict[str, float], currents: dict[str, tuple[float, float, float]]
    ) -> None:
        """수렴한 점 하나를 관찰하고 I-V 행을 곧바로 쓴다(필드는 선택한 점만)."""
        self._observe(point, value, currents)
        self._release_held()
        run = self.run
        if self.every or point in (0, self.last, self.k):
            self._write(point, biases, currents, extract.fields(run.ds, run.info))
        else:
            self._write(point, biases, currents, {})
            if self.watch and self.k is None:
                self.held = (point, biases, extract.fields(run.ds, run.info))

    def _release_held(self) -> None:
        """쥐고 있던 점의 필드를 놓는다. k*가 그 점이면 필드 npz를 덧붙여 쓴다."""
        if self.held is None:
            return
        point, biases, values = self.held
        self.held = None
        if point == self.k:
            self.run.writer.add_fields(self.sweep, point, biases, values)
            self.stored.add(point)

    def drop(self) -> None:
        """쥐고 있는 필드 배열을 쓰지 않고 놓는다."""
        self.held = None

    def _write(self, point: int, biases: dict, currents: dict, values: dict) -> None:
        self.run.writer.add_point(self.sweep, point, biases, currents, values)
        if values:
            self.stored.add(point)

    def _observe(self, point: int, value: float, currents: dict[str, tuple[float, float, float]]) -> None:
        if not self.watch or point < self.offset:
            return
        self.vg.append(value)
        self.i_d.append(currents[self.drain][2])
        if self.k is None:
            k = extraction.mobility_point(self.points, self.vg, self.i_d, self.i_crit)
            if k is not None:
                self.k = k + self.offset

    def finish(self) -> None:
        """스윕이 끝나면(멈춰도) k*의 필드가 없을 때 까닭을 남긴다."""
        if not self.watch:
            return
        if self.k is None:
            crossed = any(i >= self.i_crit for i in self.i_d)
            reason = "V_th를 구하지 못함(k* 없음)" if crossed else "I_crit 교차 없음(k* 없음)"
        elif self.k not in self.stored:
            reason = f"k* = 점 {self.k}의 필드를 저장하지 못했다(스윕이 그 점에 닿기 전에 멈췄다)"
        else:
            return
        self.run.diagnostics["field_point"] = {"sweep": self.sweep, "reason": reason}


class _Sequence:
    """동작 시퀀스 항목 하나의 준정적 루프(S-3, fn_tunneling.md 식 F3–F6). 점 0(열평형) 소자에서 만든다.

    상태는 트랩층 z 칸 전하 λ_j(C, ``run/sequence.py`` 칸)이고 처음 값은 트랩층 노드 초기 FixedCharge의 칸 합이다.
    op program·erase·retain마다 상태로 소자를 새로 조립하고 전위만 gate 0 V 풀이(열평형 반복 상한) 뒤 gate를 n = ceil(|V|) 계단으로
    ``ramp``(``solver.max_iterations``·``min_step``·``max_retries``)하고, 걸음 시각 격자를 따라 Heun 걸음(식 F6, 풀이 둘)을 간다.
    모든 풀이는 전위만이고 solver_log에 contact ``@seq``, point 빈 칸, bias = gate 전압(걸음은 step = Δt)으로 남는다.
    걸음마다 ``<name>.seq.csv`` 한 행(시각·전하·전류·전계는 걸음 시작 값, ``i_end``는 예측 상태의 Σf₁)을 쓴다.
    읽기 자리(read op, decade 체크포인트)는 스냅샷 npz(z, λ, E_a)와 체크포인트 항목을 남기고, op가 끝나면(read op는 곧바로)
    그 스냅샷 λ로 새 소자를 만들어 차례로 읽는다(``_read``). 평가점 번호는 항목 안에서 점 1부터 이어 센다.
    """

    def __init__(self, run: _Run, entry) -> None:
        self.run = run
        self.name = entry.name
        self.spec = entry.sequence
        self.fixed = dict(entry.bias)
        self.stack = fn_stack_from_meta(run.meta)
        self.tox, self.trap = sequence.layer_regions(run.structure, self.stack)
        gate = next(c for c in run.structure.contacts if c.name == self.spec.cell)
        self.gate_y = (gate.y[0], gate.y[1])
        self.l_gate = gate.y[1] - gate.y[0]
        g = cell_geometry(run.structure, self.spec.cell)
        self.i_crit = extraction.critical_current(g.L, g.W)
        self.cells = sequence.cells(
            self._values(self.tox, "x"),
            self._values(self.tox, "y"),
            self._values(self.trap, "y"),
            self._values(self.trap, cylindrical.NODE_VOLUME),
            self.stack,
            gate.y,
        )
        self.a, self.b = fn_coefficients(self.spec.tunneling.barrier, self.spec.tunneling.mass)
        self.lam = self.cells.charge(self._values(self.trap, poisson.FIXED_CHARGE))
        self.step = 0
        self.t_total = 0.0
        self.checkpoints: list[dict] = []
        self.v0: list[float | None] = [None] * len(self.spec.ops)
        self.pending: list[tuple[int, np.ndarray]] = []  # 아직 읽지 않은 (체크포인트 번호, 그 스냅샷 λ)
        self.vth0: float | None = None
        self.next_point = 1

    def _values(self, region: str, name: str) -> np.ndarray:
        run = self.run
        return np.asarray(run.ds.get_node_model_values(device=run.info.device, region=region, name=name), dtype=np.float64)

    def _rates(self) -> tuple[np.ndarray, np.ndarray]:
        """지금 해에서 칸마다 dλ_j/dt(C/s, 식 F3·F4)와 r_a 음극 전계 E_a(V/cm)."""
        psi = self._values(self.tox, "Potential")
        cells, stack = self.cells, self.stack
        e_a, e_c = shell_fields(psi[cells.inner], psi[cells.outer], stack.r_a, stack.r_c)
        return slab_rates(e_a, e_c, cells.dz, stack.r_a, stack.r_c, self.a, self.b), e_a

    def _set_charge(self, lam: np.ndarray) -> None:
        """칸 전하 ``lam``을 상태 훅과 지금 소자의 FixedCharge에 넣는다(식 F5)."""
        run = self.run
        run._charge_state = (self.trap, self.cells.node_conc(lam))
        run._apply_charge_state(run.info)

    def _record(self, bias: float, step: float | None, outcome: SolveOutcome) -> None:
        self.run._record(self.name, None, SEQUENCE_CONTACT, bias, step, outcome)

    def _snapshot(self, op_index: int, t_op: float | None) -> None:
        """읽기 자리 하나: 체크포인트 npz와 항목(``identity_rel`` = |qΣN_iV_i(DEVSIM) − Σλ| / Σ|λ|, Σ|λ| = 0이면 0)."""
        _, e_a = self._rates()
        q_total = float(self.lam.sum())
        scale = float(np.abs(self.lam).sum())
        devsim_total = float(self.cells.charge(self._values(self.trap, poisson.FIXED_CHARGE)).sum())
        index = len(self.checkpoints)
        self.run.writer.add_checkpoint(self.name, index, {"z": self.cells.z, "lambda": self.lam, "e_a": e_a})
        self.pending.append((index, self.lam))
        self.checkpoints.append(
            {
                "index": index,
                "op_index": op_index,
                "t_op": t_op,
                "q_total": q_total,
                "identity_rel": abs(devsim_total - q_total) / scale if scale else 0.0,
                "start": None,
                "tries": 0,
                "result": None,
            }
        )

    def execute(self) -> dict | None:
        """op를 차례로 풀고 op마다 끝난 뒤 그 스냅샷을 읽는다. 끝까지 가고 모든 읽기가 ok면 None, 아니면 항목 failure.

        op 바로 뒤가 read op면 그 read op의 스냅샷을 op가 끝난 소자(상태 λ)에서 먼저 찍고 나서 함께 읽는다. 읽기는 새 소자를
        만들므로 먼저 읽으면 read op 스냅샷의 FixedCharge·E_a가 마지막으로 읽은 체크포인트의 것이 된다. 읽는 차례는 체크포인트 번호 그대로다.
        """
        ops = self.spec.ops
        for k, op in enumerate(ops):
            if op.op == "read":
                self._snapshot(k, None)
            else:
                failure = self._op(k, op)
                if failure is not None:
                    return failure
                if k + 1 < len(ops) and ops[k + 1].op == "read":
                    continue
            for index, lam in self.pending:
                self.checkpoints[index].update(self._read(self.checkpoints[index], lam))
            self.pending.clear()
        unread = [c["index"] for c in self.checkpoints if c["result"]["status"] != "ok"]
        if unread:
            return {**_failure(SEQUENCE_READ), "details": {"checkpoints": unread}}
        return None

    def _read(self, checkpoint: dict, lam: np.ndarray) -> dict:
        """체크포인트 하나를 그 스냅샷 λ로 읽고 체크포인트의 ``start``·``tries``·``result``를 돌려준다(S-3).

        ops[0] read(초기 상태)는 ``sequence.start``에서 읽고 그 V_th가 V_th0다(읽기 항목 extract.json과 같은 정전류법:
        평가점을 셀 전압 오름차순으로 정렬한 ``threshold_voltage``). 나머지는 ``sequence.read_start``(V_th0와 gate 구간 칸 전하)에서 읽고,
        V_th0가 없으면 읽지 않고 result.status ``skipped``(start null, tries 0)다. 재시작(``_restart_ramped``)이 실패해
        ``equilibrium-at-gate``면 start를 ``READ_RETRY_STEP``씩 올려 모두 ``READ_TRIES``번까지 시도한다. ``start``는 마지막 시도의 값이다.
        """
        run, cell = self.run, self.spec.cell
        initial = checkpoint["op_index"] == 0
        if initial:
            start = self.spec.start
        elif self.vth0 is None:
            skipped = {"cell": cell, "status": SKIPPED, "i_crit": self.i_crit, "points": None, "n_points": 0, "failure": None}
            return {"start": None, "tries": 0, "result": skipped}
        else:
            start = sequence.read_start(self.vth0, lam, self.cells.z, self.gate_y, self.stack.k_lambda)
        run._charge_state = (self.trap, self.cells.node_conc(lam))
        for tries in range(1, sequence.READ_TRIES + 1):
            if tries > 1:
                start = round(start + sequence.READ_RETRY_STEP, 2)
            result, evaluated = run._read_one(self.name, cell, start, self.fixed, None, self.next_point, run._restart_ramped)
            if result["status"] != EQUILIBRIUM_AT_GATE:
                break
        self.next_point += result["n_points"]
        if initial and result["status"] == "ok":
            v, i = zip(*sorted(evaluated, key=lambda p: p[0]), strict=True)
            self.vth0, _ = extraction.threshold_voltage(v, i, result["i_crit"])
        return {"start": start, "tries": tries, "result": result}

    def _op(self, k: int, op) -> dict | None:
        """op program·erase·retain 하나. 끝까지 가면 None, 아니면 항목 failure."""
        run, v = self.run, op.gate
        run._charge_state = (self.trap, self.cells.node_conc(self.lam))
        ramped = run._gate_ramp(self.spec.cell, v, self._record)
        if ramped is None:
            return {**_failure(SEQUENCE_RAMP), "target_bias": 0.0, "attempts": 1, "details": {"op_index": k}}
        if ramped.status == "failed":
            cause = ramped.failure["reason"]
            return {**ramped.failure, "reason": SEQUENCE_RAMP, "details": {"op_index": k, "cause": cause}}

        reads = set(read_times(op.t)) if op.checkpoint_kind == "decade" else set()
        f0, e_a = self._rates()
        self.v0[k] = fn_v0(v, float(e_a[self.cells.center]), self.stack)
        t = 0.0
        for t_next in step_times(op.t):
            while t < t_next:
                q_start, i_total = float(self.lam.sum()), float(f0.sum())
                dt = next_dt(i_total, self.spec.dvth_max, self.stack.k_lambda, self.l_gate, t, t_next)
                self._set_charge(self.lam + f0 * dt)
                predicted = run._potential(run.solver.max_iterations)
                self._record(v, dt, predicted)
                if not predicted.converged:
                    return {**_failure(SEQUENCE_STEP), "details": {"op_index": k, "t_op": t}}
                f1, _ = self._rates()
                lam = heun_update(self.lam, f0, f1, dt)
                self._set_charge(lam)
                corrected = run._potential(run.solver.max_iterations)
                self._record(v, dt, corrected)
                if not corrected.converged:
                    return {**_failure(SEQUENCE_STEP), "details": {"op_index": k, "t_op": t}}
                run.writer.add_sequence_step(
                    self.name,
                    {
                        "step": self.step,
                        "op_index": k,
                        "op": op.op,
                        "t_op": t,
                        "t_total": self.t_total + t,
                        "dt": dt,
                        "v_gate": v,
                        "q_start": q_start,
                        "i_total": i_total,
                        "i_end": float(f1.sum()),
                        "e_center": float(e_a[self.cells.center]),
                        "e_max": float(e_a.max()),
                        "iterations": predicted.iterations + corrected.iterations,
                    },
                )
                self.step += 1
                self.lam = lam
                # 격자까지 간 걸음은 격자 리터럴에 맞춘다(반복 덧셈 반올림이 읽기 시각을 빗나가지 않게, 식 F6)
                t = t_next if dt == t_next - t else t + dt
                f0, e_a = self._rates()
            if t_next in reads:
                self._snapshot(k, t_next)
        self.t_total += op.t
        return None
