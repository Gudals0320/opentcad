"""배치 실행: (레이블, 구조, 원문) 자식 목록을 프로세스 풀로 풀고 배치 추출·카드·리포트까지 만든다(계획 E-6…E-8·E-14).

축 노드 수 산술은 ``structure.mesh``의 복제를 따른다(원본: DEVSIM 2.12.0, ``src/meshing/MeshUtil.cc``, Apache-2.0).

``run_batch``는 받은 자식을 나누지 않고 그대로 돌린다(나누기는 ``structure.batch.load_batch``의 일이다). 순서(E-8):
폴더 준비 -> batch.json running -> 작업 풀(spawn, ``multiprocessing.connection.wait``) -> 자식마다 거두기·검증·리포트
-> batch.json 마감(자식 status·까닭, 배치 status) -> batch-extract.json -> 배치 verify.json -> 배치 report.html
-> batch.json ``provenance.wall_time_s`` 갱신.

모델 비교 배치(``compare``·``reference``·``diagnostic``이 있는 목록, B-12)는 같은 순서에서 배치 추출을 ``extract_comparisons``(batch-extract.json
``model_compare``), 배치 카드를 S4-4·S4-5(``run_cards_compare``)로 바꾼다. 4a L 추출과 S4-1…S4-3은 만들지 않는다.
폭 비교 배치(``width_compare``가 있는 목록, 5단계)는 배치 추출을 ``write_width_extraction``(batch-extract.json ``width_compare``),
배치 카드를 S5-1…S5-4(``run_cards_width``)로 바꾼다.
나노 배치(``nano``가 있는 목록, 6단계)는 배치 추출을 ``write_nano_extraction``(batch-extract.json ``nano``),
배치 카드를 S6-1…S6-4(``run_cards_nano``)로 바꾼다.
갇힌 전하 배치(``trap``이 있는 목록, 멀티셀 M1)는 배치 추출을 ``write_trap_extraction``(batch-extract.json ``trap``),
배치 카드를 SM1(``verify.cards_multicell``의 ``run_cards_trap``)로 바꾼다.
스트링 간섭 배치(``interference``가 있는 목록, 멀티셀 M2)는 배치 추출을 ``write_interference_extraction``(batch-extract.json
``interference``), 배치 카드를 SM2(``run_cards_interference``)로 바꾼다.
셀 패턴·읽기 대조 배치(``pattern``·``read_check``가 있는 목록, 멀티셀 M3)는 배치 추출을 ``write_pattern_extraction``·
``write_read_check_extraction``(batch-extract.json ``pattern``·``read_check``)으로 바꾼다. 읽기(read) solve 자식은 이 두 배치에만 둔다.

자식 프로세스 본체는 ``sim run --mesh-check``의 반분과 같은 ``pipeline.child_main``이다(모듈 수준이라 spawn이 import한다).
작업은 큰 것부터 띄우고(LPT) ``threads``를 주지 않으면 돌고 있는 자식의 스레드 수를 띄울 때·끝날 때마다 공유 값으로 다시 나눠
준다(B-20, ``thread_distribution``). 결과 파일과 batch.json ``children``은 이 시작 순서와 상관없이 목록 순서다.
DEVSIM은 자식 프로세스에서만 부르고 부모는 결과 파일만 읽는다(스레드 금지). 자식 폴더는 보통 실행 그대로이고 배치 정보를
넣지 않는다. 출력 파일은 끝난 순서와 상관없이 목록 순서로 쓴다. 종료 코드는 ``exit_code``(E-14)가 정한다.
"""

from __future__ import annotations

import ctypes
import json
import math
import multiprocessing
import os
import platform
import shutil
import time
from collections.abc import Iterator, Mapping, Sequence
from ctypes import wintypes
from dataclasses import dataclass
from datetime import datetime, timezone
from importlib import metadata
from itertools import chain, pairwise
from multiprocessing.connection import wait
from multiprocessing.sharedctypes import Synchronized
from pathlib import Path

from pydantic import TypeAdapter, ValidationError

from opentcad import pipeline
from opentcad.engine import MAX_MODEL_THREADS, THREADS_RANGE, core_budget, default_threads
from opentcad.physics.params import MATERIAL_CLASS
from opentcad.pipeline import EXIT_CARD, EXIT_INTERNAL, EXIT_SWEEP, MESH_HALF
from opentcad.report import build_batch_report
from opentcad.results import (
    BATCH_KIND,
    ResultsError,
    load_run,
    write_batch_extraction,
    write_batch_meta,
    write_comparison_extraction,
)
from opentcad.results.batch import (
    LENGTH_RTOL,
    load_batch_meta,
    write_interference_extraction,
    write_nano_extraction,
    write_trap_extraction,
    write_width_extraction,
)
from opentcad.results.batch_pattern import write_pattern_extraction
from opentcad.results.batch_read_check import write_read_check_extraction
from opentcad.run.runner import OutputDirExistsError
from opentcad.structure import BatchChild, CompareEntry, ReferenceDir, Structure, mosfet_geometry
from opentcad.structure.batch import (
    _RESERVED_LABELS,
    INTERFERENCE_CONFLICT,
    PATTERN_CONFLICT,
    READ_CHECK_CONFLICT,
    READ_CHILD_REJECT,
    SEQUENCE_CHILD_REJECT,
    TRAP_CONFLICT,
    InterferenceEntry,
    NanoEntry,
    PatternEntry,
    ReadCheckEntry,
    TrapEntry,
    WidthEntry,
)
from opentcad.structure.geometry import region_node_counts
from opentcad.structure.mesh import TOLERANCE
from opentcad.structure.schema import MeshLine, RunName
from opentcad.verify import (
    Card,
    run_cards_batch,
    run_cards_compare,
    run_cards_nano,
    run_cards_width,
    write_verify_batch,
    write_verify_compare,
    write_verify_nano,
    write_verify_width,
)
from opentcad.verify.cards_compare import DG_DIODE_RANGE, II_DIODE_RANGE

NOT_REGISTERED = "기준 실패로 등록 안 함"

# 작업 메모리 어림(B-16 고침, ``task_memory_gib``). N = 반도체 영역 노드 수(반분 작업은 반분 메쉬).
# 1D·2D: M = MEMORY_BASE_GIB + (MEMORY_PER_KNODE_GIB + MEMORY_ELEMENT_PER_KNODE_GIB·[continuity.electron_element]) × N/1000.
#   바탕 1.55 GiB는 docs/experiments/devsim-parallel.md "모델 켠 자식의 메모리"의 실측(spawn 자식 프로세스 트리 private 최대,
#   1D 다이오드 약 1.54 GiB, 대부분 spawn 인터프리터 import)에서, 기울기 0.055 GiB/천 노드는 B-16(스레드 1, 12835·15385·42419
#   노드, 0.0548 GiB/천 노드)에서 왔다. element 전류(속도 포화 fulljac)는 L 0.5 µm에서 2.79–2.82 GiB라 0.05 GiB/천 노드를 더한다
#   (0.045면 VS 2.82 GiB 대비 여유가 0.5%뿐이라 0.05로 키웠다).
# 3D: M = MEMORY_BASE_GIB + MEMORY_3D_REF_GIB × (N / MEMORY_3D_REF_NODES) ** MEMORY_3D_EXPONENT. 꼴(지수 1.24, 7.4만 노드 기준)은
#   devsim-parallel "3D와 지표 추출"의 perf-3d이고, 계수는 계획 실측(Si 79,050 노드 7.74–8.39 GB, 약 42,000 노드
#   4.36 GiB(4.68 GB))에 맞췄다. 표의 모든 실측 행에서 어림 ≥ 실측이다(tests/test_batch_memory.py).
# 3D 상자 모드(6단계): N = 전체 노드(반도체 + 절연체, ``_semiconductor_nodes``)이고 같은 3D 꼴의 둘째 항에 모델 계수를 곱한다:
#   density gradient MEMORY_3D_DG_FACTOR, element 전류(continuity.electron_element, 정공 element는 이것을 requires) MEMORY_3D_ELEMENT_FACTOR.
#   근거는 계획 기록 m6-plan-measurements.md(프로세스 최대 private, extended, 스레드 6): 상자 Kuhn 시제품 gaa20 57,755 노드 5.04 GiB·
#   DG 7.03, fin20 74,145 5.39, gaa1000 66,689 5.57·DG 7.78, 1/4 gaa20 DG 15,435 2.14 GiB. DG/끔 비가 1.395·1.397이라 1.4로 둔다.
#   element 계수는 6a devsim_3dmos(element 전자·정공, Klaassen) cubit01 35,244 노드 6.51 GiB와 cubit02 68,845 노드
#   extended 13.23 GiB(double 8.19)가 어림 이하가 되는 가장 작은 둥근 값(필요 1.89·1.94) 2.0이다.
#   늘이기 3D(상자 모드가 아닌 3D)는 이 계수를 쓰지 않아 예전 어림 그대로다.
# 원통 좌표이거나 고정 전하(charges)가 있는 2D 구조(멀티셀 절연체 스택 셀)는 N = 모든 영역 노드 수의 합이다(``_semiconductor_nodes``):
#   core·터널·질화막·차단 절연체가 스택 노드의 큰 몹이라 반도체만 세면 모자란다. 계획 mc-m1 실측 cell-long 31,439 노드 최대
#   개인 메모리 1.17 GiB(.omo/records/mc-m1/README.md) 이상으로 어림한다(tests/test_batch_trap.py).
MEMORY_BASE_GIB = 1.55
MEMORY_PER_KNODE_GIB = 0.055
MEMORY_ELEMENT_PER_KNODE_GIB = 0.05
MEMORY_3D_REF_GIB = 6.57
MEMORY_3D_REF_NODES = 74_000
MEMORY_3D_EXPONENT = 1.24
MEMORY_3D_DG_FACTOR = 1.4
MEMORY_3D_ELEMENT_FACTOR = 2.0
ELEMENT_MODEL = "continuity.electron_element"
DG_MODEL = "density_gradient.electron"
# 4a 실측: 동시 12에서 private 합계 27.0 GB·가용 4.15 GB, 동시 6이 3723.2 s로 동시 12의 4663.0 s보다 빨랐다.
MEMORY_RESERVE_GIB = 4.0
MESH_CHECK_JOBS_CAP = 6

# B-20 배치 스케줄. (1) 시작 순서는 LPT(longest processing time first)다: 작업의 어림 비용 c = 반도체 영역 노드 수(반분 작업은 반분
# 메쉬)가 큰 것부터 띄워, 대기열이 빈 뒤 꼬리에 큰 자식이 혼자 남는 일을 피한다. (2) ``threads``를 주지 않으면 돌고 있는 자식 n개의
# 스레드를 자식을 띄울 때와 끝날 때마다 ``thread_distribution``으로 다시 나눠 준다. 근거(docs/experiments/devsim-parallel.md): ``threads_available``은
# 결과 바이트를 바꾸지 않고 1→6 스레드에서 약 1.6–1.75배에 포화하고(19행), 처리량은 프로세스 수가 스레드 수보다 우세하다(31행). 그래서 대기열이
# 차 있는 동안 빈 코어는 이득이 작고, 대기열이 비어 꼬리에 남은 자식(LPT에서는 큰 자식: DG L 2 µm 켬 4179 s, mesh-check 반분
# 2616 s)에게 몰아 줄 때 이득이 크다. 메모리 ``jobs`` 규칙(B-16)은 그대로고 ``jobs``는 바꾸지 않는다.


def thread_distribution(costs: Sequence[int], budget: int) -> list[int]:
    """돌고 있는 자식 n = ``len(costs)``개(n ≥ 1)의 스레드 수를 코어 예산 ``budget`` B에서 나눠 준다(B-20 (b)).

    기본 t = min(6, max(1, ⌊B / n⌋)), 남는 R = B − n·t > 0이고 t < 6이면 어림 비용 ``costs``가 큰 자식부터 R개에 +1
    (비용이 같으면 앞선 자식이 먼저)이다. n ≤ B이면 합 ≤ B이고 자식마다 1–6이며 하나가 남으면 min(6, B)다.
    n > B(명시 ``--jobs``가 코어 예산보다 클 때)는 모두 1이고, 합이 B를 넘는 유일한 경우다(예전 ``default_threads``와 같다).
    """
    n = len(costs)
    share = min(MAX_MODEL_THREADS, max(1, budget // n))
    shares = [share] * n
    spare = budget - n * share
    if spare > 0 and share < MAX_MODEL_THREADS:  # share = ⌊B / n⌋이므로 spare < n
        for i in sorted(range(n), key=lambda i: -costs[i])[:spare]:  # 안정 정렬: 비용이 같으면 앞선 자식이 먼저
            shares[i] += 1
    return shares


def task_memory_gib(nodes: int, dimension: int, models: Sequence[str], box: bool = False) -> float:
    """노드 수·차원·모델로 작업 하나의 메모리를 GiB로 어림한다(B-16 고침, 식과 근거는 위 상수 주석).

    ``box``면 3D 상자 모드라 ``nodes``는 전체 노드이고 DG·element 계수를 곱한다. 아니면 반도체 영역 노드다.
    """
    if dimension == 3:
        scale = 1.0
        if box:
            scale *= MEMORY_3D_DG_FACTOR if DG_MODEL in models else 1.0
            scale *= MEMORY_3D_ELEMENT_FACTOR if ELEMENT_MODEL in models else 1.0
        return MEMORY_BASE_GIB + scale * MEMORY_3D_REF_GIB * (nodes / MEMORY_3D_REF_NODES) ** MEMORY_3D_EXPONENT
    per_knode = MEMORY_PER_KNODE_GIB + (MEMORY_ELEMENT_PER_KNODE_GIB if ELEMENT_MODEL in models else 0.0)
    return MEMORY_BASE_GIB + per_knode * (nodes / 1000)


def _memory_status() -> tuple[int, int | None]:
    """(물리 가용 바이트, 커밋 여유 바이트 또는 None). 커밋 여유는 Windows에서만 읽는다(ullAvailPageFile)."""
    if os.name == "nt":
        class MemoryStatusEx(ctypes.Structure):
            _fields_ = [
                ("dwLength", wintypes.DWORD), ("dwMemoryLoad", wintypes.DWORD),
                ("ullTotalPhys", ctypes.c_uint64), ("ullAvailPhys", ctypes.c_uint64),
                ("ullTotalPageFile", ctypes.c_uint64), ("ullAvailPageFile", ctypes.c_uint64),
                ("ullTotalVirtual", ctypes.c_uint64), ("ullAvailVirtual", ctypes.c_uint64),
                ("ullAvailExtendedVirtual", ctypes.c_uint64),
            ]

        status = MemoryStatusEx()
        status.dwLength = ctypes.sizeof(status)
        get_status = ctypes.WinDLL("kernel32", use_last_error=True).GlobalMemoryStatusEx
        get_status.argtypes = [ctypes.POINTER(MemoryStatusEx)]
        get_status.restype = wintypes.BOOL
        if not get_status(ctypes.byref(status)):
            raise ctypes.WinError(ctypes.get_last_error())
        return status.ullAvailPhys, status.ullAvailPageFile
    return os.sysconf("SC_AVPHYS_PAGES") * os.sysconf("SC_PAGE_SIZE"), None


def available_memory_gib() -> float:
    """가용 메모리를 GiB로 읽는다: 물리 가용과 커밋 여유 가운데 작은 값(커밋 여유를 못 읽으면 물리 가용).

    커밋 여유 = 커밋 한도 − 커밋 사용(ullAvailPageFile). 물리 가용만 보면 커밋 한도가 먼저 닿는 Windows에서 bad_alloc을 못 막는다.
    """
    return min(b for b in _memory_status() if b is not None) / 2**30


def _axis_positions(lines: Sequence[MeshLine]) -> Iterator[float]:
    """검증된 축에서 structure.mesh의 식 (1)–(4)를 한 점씩 계산한다(좌표 배열 없음)."""
    yield lines[0].at
    for left, right in pairwise(lines):
        xl, xh, sl, sh = left.at, right.at, left.spacing, right.spacing
        variable = abs(sh - sl) / sh >= TOLERANCE
        if variable and xl + sl > xh - sh:
            yield xh
            continue
        ratio = (xh - xl - sl) / (xh - xl - sh) if variable else 1.0
        x, i = xl, 0
        while x < xh:
            next_x = x + sl * ratio**i
            if next_x > xh - TOLERANCE:
                if variable and x < xh - sh:
                    yield xh - sh
                yield xh
                break
            yield next_x
            x, i = next_x, i + 1


def _axis_region_nodes(lines: Sequence[MeshLine], span: tuple[float, float], mesh: str) -> int:
    nodes = _axis_positions(lines)
    if mesh == "bisect":
        # structure.mesh.bisect처럼 이웃 점 사이의 중점을 넣되 한 쌍씩만 본다.
        nodes = chain((x for a, b in pairwise(nodes) for x in (a, (a + b) / 2)), (lines[-1].at,))
    lo, hi = span
    lower = upper = (math.inf, 0)
    for i, x in enumerate(nodes):
        # D-5 스냅: 양 끝에 가장 가까운 노드 번호를 찾아 닫힌 구간으로 센다.
        lower = min(lower, (abs(x - lo), i))
        upper = min(upper, (abs(x - hi), i))
    return upper[1] - lower[1] + 1


def _semiconductor_nodes(structure: Structure, mesh: str) -> int:
    """1D·2D·3D 실행의 반도체 영역 노드 수를 축별로 센다. 3D는 x–y 단면 노드 × z 노드 층(``n_layers`` + 1)이다.
    원통이거나 charges가 있는 2D 구조는 모든 영역 노드 수의 합이다(절연체 스택 셀, 메모리 상수 주석).

    3D 상자 모드는 box_mesh 영역 노드 수의 합(반도체 + 절연체, 계면 노드는 영역마다 센다)이다. 상자 구조는
    산화막이 채널을 두르고 절연체 노드가 적지 않아 반도체만 세면 모자라므로, 메모리 어림(``task_memory_gib``)은 전체 노드로 잰다.
    """
    if structure.box3d:
        return sum(region_node_counts(structure)[0].values())
    if structure.dimension == 1:
        # 1D 조립은 첫째·마지막 메쉬 선을 영역의 양 끝으로 쓴다.
        return sum(1 for _ in _axis_positions(structure.mesh.x))
    if structure.coordinates == "cylindrical" or structure.charges:
        # 절연체 스택 셀: 모든 영역 노드(계면 노드는 영역마다)를 센다(위 상수 주석).
        return sum(
            _axis_region_nodes(structure.mesh.x, r.x, mesh) * _axis_region_nodes(structure.mesh.y, r.y, mesh)
            for r in structure.regions
        )
    region = next(r for r in structure.regions if MATERIAL_CLASS.get(r.material) == "semiconductor")
    nodes = _axis_region_nodes(structure.mesh.x, region.x, mesh) * _axis_region_nodes(structure.mesh.y, region.y, mesh)
    return nodes * (structure.z.n_layers + 1) if structure.dimension == 3 else nodes


@dataclass(frozen=True)
class BatchResult:
    """끝난 배치: 배치 폴더, batch.json 내용, 배치 카드(S4-1…S4-3, 모델 비교 배치는 S4-4·S4-5), 배치 리포트 경로(못 만들었으면 None), 종료 코드."""

    dir: Path
    meta: dict
    cards: list[Card]
    report: Path | None
    exit_code: int


@dataclass
class _Task:
    """풀의 작업 하나: 기준 메쉬 자식 또는 그 자식의 mesh-half."""

    label: str
    source_text: str
    structure: Structure
    out_dir: Path
    mesh: str
    role: str
    error_file: Path
    nodes: int = 0  # 어림 비용: 반도체 영역 노드 수(메모리 어림·LPT·스레드 배분이 같이 쓴다)
    exitcode: int | None = None
    shared: Synchronized | None = None  # 동적 스레드 배분의 공유 값(풀이 띄울 때 만든다)


def memory_jobs(tasks: Sequence[_Task], mesh_check: bool) -> dict:
    """시작 전 가용 메모리와 큰 작업부터의 합계로 메모리 한도를 정한다(B-16)."""
    available = available_memory_gib()
    estimates = [
        task_memory_gib(task.nodes, task.structure.dimension, task.structure.physics.models, bool(task.structure.box3d))
        for task in tasks
    ]
    used, fits = 0.0, 0
    for estimate in sorted(estimates, reverse=True):
        used += estimate
        if used > available - MEMORY_RESERVE_GIB:
            break
        fits += 1
    return {
        "available_gib": available, "reserve_gib": MEMORY_RESERVE_GIB, "task_estimates_gib": estimates,
        "jobs_mem": max(1, fits), "cap": MESH_CHECK_JOBS_CAP if mesh_check else None,
    }


def is_mosfet(child: BatchChild) -> bool:
    return child.structure.device is not None and child.structure.device.kind == "mosfet"


def exit_code(batch_meta: dict, cards: Sequence[Card]) -> int:
    """batch.json(자식 status·exit_code·mesh_half·report_error, diagnostics)과 배치 카드에서 종료 코드를 정한다(E-14).

    5 내부 오류(자식 수거·리포트 예외, 배치 단계 예외) > 3 기준 메쉬 자식 실패 > 4 카드 실패(배치 S4 카드 또는 자식
    exit_code 4) 또는 기준 자식이 모두 ok인데 mesh-half 실패 > 0. 경고 등급 카드는 실패해도 넣지 않는다.
    진단 자식(``diagnostic``, B-12)은 모든 단계에서 뺀다. 그 실패는 batch.json ``diagnostics_children``과 리포트에만 남는다.
    """
    children = [child for child in batch_meta["children"] if not child.get("diagnostic")]
    if batch_meta.get("diagnostics") or any(child.get("report_error") for child in children):
        return EXIT_INTERNAL
    if any(child["status"] != "ok" for child in children):
        return EXIT_SWEEP
    if any(
        child["exit_code"] == EXIT_CARD or (child["mesh_half"] or {}).get("status") == "failed" for child in children
    ):
        return EXIT_CARD
    return pipeline.exit_code("ok", list(cards))


def _check_children(children: Sequence[BatchChild], name: str) -> None:
    """API 경계 검사(E-6·E-8): 배치 이름 규칙, 자식 하나 이상, 레이블 겹침·예약 이름. 어기면 ValueError(까닭 모두)."""
    problems = []
    try:
        TypeAdapter(RunName).validate_python(name)
    except ValidationError as e:
        problems.append(f"name: {e.errors()[0]['msg']}")
    if not children:
        problems.append("children: 자식이 하나 이상 있어야 한다")
    seen: set[str] = set()
    for i, child in enumerate(children):
        if child.label in _RESERVED_LABELS or child.label.endswith(".error.txt"):
            problems.append(f"children.{i}: 자식 이름이 배치 출력 파일 이름과 부딪치는 예약 이름이다: {child.label}")
        if child.label in seen:
            problems.append(f"children.{i}: 자식 이름이 겹친다: {child.label}")
        seen.add(child.label)
    if problems:
        raise ValueError("; ".join(problems))


def _check_parallel(jobs: int, threads: int | None) -> None:
    if isinstance(jobs, bool) or not isinstance(jobs, int) or jobs < 1:
        raise ValueError(f"jobs는 1 이상 정수여야 한다: {jobs!r}")
    if threads is None:  # 동적 배분
        return
    low, high = THREADS_RANGE
    if isinstance(threads, bool) or not isinstance(threads, int) or not low <= threads <= high:
        raise ValueError(f"threads는 {low}-{high} 정수여야 한다: {threads!r}")


def mesh_targets(children: Sequence[BatchChild]) -> list[str]:
    """``--mesh-check`` 대상: L이 가장 짧은(상대 1e-9로 같은) dimension 2 MOSFET 자식들의 레이블(목록 순서).

    3D 자식은 반분 메쉬가 메모리 한도를 넘어, 원통 좌표 자식은 반분 비교를 검증하지 않아 대상에서 뺀다.
    직교 dimension 2 MOSFET이 없으면 빈 목록.
    """
    lengths = {
        child.label: mosfet_geometry(child.structure).L
        for child in children
        if is_mosfet(child) and child.structure.dimension == 2 and child.structure.coordinates == "cartesian"
    }
    if not lengths:
        return []
    shortest = min(lengths.values())
    return [label for label, length in lengths.items() if math.isclose(length, shortest, rel_tol=LENGTH_RTOL)]


def prepare_batch_dir(batch_dir: Path) -> None:
    """배치 폴더를 준비한다. 이전 배치 결과(batch.json kind 일치)면 폴더째 지우고, 다른 내용이 있으면 OutputDirExistsError(FileExistsError)다."""
    if batch_dir.exists() and any(batch_dir.iterdir()):
        try:
            load_batch_meta(batch_dir)
        except ResultsError:
            raise OutputDirExistsError(f"{batch_dir}에 이전 배치 결과가 아닌 파일이 있어 덮어쓰지 않는다") from None
        shutil.rmtree(batch_dir)
    batch_dir.mkdir(parents=True, exist_ok=True)


def _provenance() -> dict:
    versions = {pkg: metadata.version(pkg) for pkg in ("opentcad", "devsim")}
    versions["python"] = platform.python_version()
    return {
        "created": datetime.now(timezone.utc).isoformat(),
        "wall_time_s": None,
        "host": platform.node(),
        "versions": versions,
    }


def _entry(child: BatchChild, mesh_half: bool, diagnostic: bool = False) -> dict:
    solve = child.structure.solve[0].name
    return {
        "label": child.label,
        "path": child.label,
        # 자식에는 원래 구조 파일 경로가 없어 레이블에서 solve 이름을 뗀 원래 구조 name을 적는다
        "structure": child.label.removesuffix(f".{solve}"),
        "solve": solve,
        "status": "pending",
        "exit_code": None,
        "reason": None,
        "mesh_half": {"path": f"{child.label}/{MESH_HALF}", "status": "pending", "reason": None} if mesh_half else None,
        **({"diagnostic": True} if diagnostic else {}),  # 진단 자식 표시(B-12)는 있을 때만 쓴다
    }


def _share_threads(context, group: Sequence[_Task]) -> None:
    """돌고 있는 자식과 곧 띄울 자식(``group``, 띄운 순서)의 스레드 몫을 다시 정해 공유 값에 쓴다. 새 자식의 값은 여기서 만든다."""
    shares = thread_distribution([task.nodes for task in group], core_budget())
    for task, share in zip(group, shares, strict=True):
        if task.shared is None:
            task.shared = context.Value("i", share)
        elif task.shared.value != share:
            task.shared.value = share


def _run_pool(tasks: list[_Task], jobs: int, threads: int | None) -> None:
    """작업을 주어진 순서로 최대 ``jobs``개씩 spawn 프로세스로 돌린다. 빈자리는 ``connection.wait``로 기다린다(폴링 없음).

    끝난 작업의 ``exitcode``를 채운다. 예외(KeyboardInterrupt 포함)가 나면 살아 있는 프로세스를 terminate·join하고 다시 던진다.
    ``threads``가 정수면 모든 자식이 그 값이고(고정), None이면 매 반복에서 자식을 띄우기 전과 자식이 끝난 뒤에
    ``_share_threads``로 공유 값을 다시 나눠 준다(동적, B-20). 한 번에 띄우는 자식들은 모두 넣어 한 번에 정해서,
    하나씩 띄우며 앞선 자식의 값을 다시 낮추지 않는다.
    """
    context = multiprocessing.get_context("spawn")
    pending = list(tasks)
    running: dict[int, tuple[multiprocessing.Process, _Task]] = {}
    try:
        while pending or running:
            starting = []
            while pending and len(running) + len(starting) < jobs:
                starting.append(pending.pop(0))
            if threads is None:
                _share_threads(context, [task for _, task in running.values()] + starting)
            for task in starting:
                process = context.Process(
                    target=pipeline.child_main,
                    args=(task.source_text, task.out_dir),
                    kwargs={
                        "mesh": task.mesh,
                        "role": task.role,
                        "threads": task.shared.value if threads is None else threads,
                        "jobs": jobs,
                        "error_file": task.error_file,
                        "thread_value": task.shared,
                    },
                )
                process.start()
                running[process.sentinel] = (process, task)
            for sentinel in wait(list(running)):
                process, task = running.pop(sentinel)
                process.join()
                task.exitcode = process.exitcode
                process.close()
    except BaseException:
        for process, _ in running.values():
            process.terminate()
        for process, _ in running.values():
            process.join()
        raise


def _error_text(path: Path) -> str | None:
    return path.read_text(encoding="utf-8").strip() if path.is_file() else None


def _half_state(child_dir: Path, exitcode: int | None) -> tuple[str, str | None]:
    """기준 결과를 못 읽은 자식의 mesh-half 상태: 성공했어도 등록하지 않는다(E-8 "기준 실패로 등록 안 함")."""
    reason = _error_text(child_dir / f"{MESH_HALF}.error.txt")
    if exitcode == 0 and reason is None:
        return "ok", NOT_REGISTERED
    return "failed", reason or f"exit code {exitcode}"


def collect_child(batch_dir: Path, entry: dict, exitcode: int | None, half_exitcode: int | None) -> dict:
    """끝난 자식 하나를 거둬 batch.json 자식 항목을 마감한 새 dict를 돌려준다(E-8 부모 처리). 예외를 밖으로 내지 않는다.

    (1) 기준 결과 확인: ``load_run``이 안 되면 failed와 까닭(``<label>.error.txt`` 또는 ResultsError 문구)이고 mesh-half는
    상태만 적는다. (2) mesh-half 거두기(``pipeline.collect_mesh_half``, 성공이면 부모 run.json children에 등록)와
    (3) ``pipeline.verify_and_report``는 기준 결과가 읽힐 때만 하고, 예외면 까닭과 ``report_error: true``, exit_code 5다.
    """
    entry = {**entry, "mesh_half": None if entry["mesh_half"] is None else dict(entry["mesh_half"])}
    label, half = entry["label"], entry["mesh_half"]
    child_dir = batch_dir / entry["path"]
    error_file = batch_dir / f"{label}.error.txt"
    if exitcode != 0 and not error_file.is_file():
        error_file.write_text(f"exit code {exitcode}\n", encoding="utf-8")
    reason = _error_text(error_file)
    try:
        status = "ok" if load_run(child_dir).meta["status"] == "ok" and reason is None else "failed"
    except ResultsError as exc:
        entry.update(status="failed", exit_code=EXIT_SWEEP, reason=reason or exc.reason)
        if half is not None:
            half["status"], half["reason"] = _half_state(child_dir, half_exitcode)
        return entry
    entry.update(status=status, reason=reason)
    try:
        half_reason = None
        if half is not None:
            half_reason = pipeline.collect_mesh_half(child_dir, half_exitcode)
            half["status"], half["reason"] = ("ok", None) if half_reason is None else ("failed", half_reason)
        meta, cards, _ = pipeline.verify_and_report(child_dir)
        entry["exit_code"] = pipeline.exit_code(meta["status"], cards, half_reason is not None)
    except Exception as exc:
        failure = f"{type(exc).__name__}: {' '.join(str(exc).split())}"
        entry.update(reason=failure if reason is None else f"{reason}; {failure}", report_error=True, exit_code=EXIT_INTERNAL)
    return entry


def _status(children: list[dict]) -> str:
    required = [c for c in children if not c.get("diagnostic")]  # 진단 자식(B-12)의 실패는 배치 status에 넣지 않는다
    ok = all(c["status"] == "ok" and (c["mesh_half"] is None or c["mesh_half"]["status"] == "ok") for c in required)
    return "ok" if ok else "failed"


def diagnostics_children(batch_dir: Path, children: Sequence[dict]) -> list[dict]:
    """진단 자식의 결과 요약(B-12, batch.json ``diagnostics_children``): 레이블, status, 수렴 점 수, 마지막 수렴 바이어스, 까닭.

    스윕 수렴 정보는 자식 run.json에서 읽고 읽을 수 없으면 null이다. 마지막 수렴 바이어스는 스윕이 실패했을 때의 ``failure``에서 온다.
    """
    rows = []
    for child in children:
        if not child.get("diagnostic"):
            continue
        row = {"label": child["label"], "status": child["status"], "n_converged": None, "n_requested": None,
               "last_converged_bias": None, "reason": child["reason"]}
        try:
            sweep = json.loads((batch_dir / child["path"] / "run.json").read_text(encoding="utf-8"))["sweeps"][0]
            row.update(n_converged=sweep["n_converged"], n_requested=sweep["n_requested"],
                       last_converged_bias=(sweep["failure"] or {}).get("last_converged_bias"))
        except (OSError, ValueError, KeyError, IndexError, TypeError):
            pass
        rows.append(row)
    return rows


def _trap_cards(batch_dir: Path) -> list[Card]:
    """갇힌 전하 배치 카드(SM1)를 만들고 verify.json을 쓴다. 카드 모듈은 계획 mc-m1 할 일 9가 채우므로 여기서 가져온다."""
    from opentcad.verify.cards_multicell import run_cards_trap, write_verify_trap

    cards = run_cards_trap(batch_dir)
    write_verify_trap(batch_dir, cards)
    return cards


def _interference_cards(batch_dir: Path) -> list[Card]:
    """스트링 간섭 배치 카드(SM2)를 만들고 verify.json을 쓴다(``_trap_cards``와 같은 꼴)."""
    from opentcad.verify.cards_multicell import run_cards_interference, write_verify_interference

    cards = run_cards_interference(batch_dir)
    write_verify_interference(batch_dir, cards)
    return cards


def _pattern_cards(batch_dir: Path) -> list[Card]:
    """셀 패턴 배치 카드(SM3-2)를 만들고 verify.json을 쓴다(``_trap_cards``와 같은 꼴)."""
    from opentcad.verify.cards_pattern import run_cards_pattern, write_verify_pattern

    cards = run_cards_pattern(batch_dir)
    write_verify_pattern(batch_dir, cards)
    return cards


def _read_check_cards(batch_dir: Path) -> list[Card]:
    """읽기 대조 배치 카드(SM3-1a·SM3-1b)를 만들고 verify.json을 쓴다(``_trap_cards``와 같은 꼴)."""
    from opentcad.verify.cards_pattern import run_cards_read_check, write_verify_read_check

    cards = run_cards_read_check(batch_dir)
    write_verify_read_check(batch_dir, cards)
    return cards


def run_batch(
    children: Sequence[BatchChild],
    out_dir: str | Path,
    *,
    name: str,
    jobs: int | None = None,
    threads: int | None = None,
    mesh_check: bool = False,
    source_text: str | None = None,
    compare: Sequence[CompareEntry] = (),
    reference: Mapping[str, ReferenceDir] | None = None,
    diagnostic: Sequence[str] = (),
    width_compare: Sequence[WidthEntry] = (),
    nano: NanoEntry | None = None,
    trap: TrapEntry | None = None,
    interference: InterferenceEntry | None = None,
    pattern: PatternEntry | None = None,
    read_check: ReadCheckEntry | None = None,
) -> BatchResult:
    """자식 목록을 ``<out_dir>/<name>``에 풀고 배치 추출·카드·리포트까지 만든다(E-7·E-8).

    ``jobs``가 None이면 작업 수·코어 예산·메모리 한도·mesh-check 상한 중 최솟값이다(E-1, B-16). 명시한 ``jobs``는 유지하고
    메모리 예산을 넘으면 경고만 낸다. ``threads``가 None이면 자식 스레드를 동적으로 나누고(``thread_distribution``, B-20)
    batch.json ``parallel.threads``는 ``default_threads(jobs)``다(남는 코어의 +1 몫은 자식의 배분값에만 쓴다, B-20 (d)). 작업은 어림 비용이 큰 것부터 띄운다(LPT).
    ``mesh_check``이면 L이 가장 짧은 dimension 2 MOSFET 자식마다 mesh-half를 먼저 돌린다. ``source_text``는 목록 파일 원문이고
    있으면 ``input.yaml``로 남긴다. 자식 실패는 다른 자식을 멈추지 않고 batch.json과 종료 코드에 남는다.
    ``compare``·``reference``·``diagnostic``(``BatchSpec``의 같은 이름 필드, 기본은 4a 호출)가 하나라도 있으면 모델 비교 배치다:
    batch.json에 세 값을 남기고(``reference``는 목록에 쓴 경로 ``path``와 풀어 쓴 절대 경로 ``path_abs``, 검토 r10 B2) 배치 추출·카드는
    비교 쪽(``extract_comparisons``, S4-4·S4-5)이다. 진단 자식은 종료 코드와 batch.json ``status``에서 빠진다.
    ``width_compare``(``BatchSpec``의 같은 이름 필드)가 있으면 폭 비교 배치다: batch.json에 ``width_compare: [{"3d", "2d"}]``를 남기고
    배치 추출·카드는 폭 비교 쪽(``write_width_extraction``, S5-1…S5-4)이다. 종료 코드 규칙은 같다(경고 카드 S5-4는 넣지 않는다).
    모델 비교 키와 함께 주면 ValueError다.
    ``nano``(``BatchSpec``의 같은 이름 필드)가 있으면 나노 배치다: batch.json에 ``nano: {long: {off, dg} | null, short: [{lin, sat}]}``를 남기고
    배치 추출·카드는 나노 쪽(``write_nano_extraction``, S6-1…S6-4)이다. 종료 코드 규칙은 같다(경고 카드 S6-4는 넣지 않는다).
    모델 비교·폭 비교 키와 함께 주면 ValueError다.
    ``trap``(``BatchSpec``의 같은 이름 필드)이 있으면 갇힌 전하 배치다: batch.json에 ``trap: {pairs: [{reference, charged}], planar_limit}``을 남기고
    배치 추출·카드는 trap 쪽(``write_trap_extraction``, SM1 카드)이다. 다른 비교 키와 함께 주면 ValueError다.
    ``interference``(``BatchSpec``의 같은 이름 필드)가 있으면 스트링 간섭 배치다: batch.json에
    ``interference: {pairs: [{reference, charged}], single, mirror, symmetric}``를 남기고 배치 추출·카드는
    interference 쪽(``write_interference_extraction``, SM2 카드)이다. 다른 비교 키(trap 포함)와 함께 주면 ValueError다.
    ``pattern``·``read_check``(``BatchSpec``의 같은 이름 필드)가 있으면 셀 패턴·읽기 대조 배치다: batch.json에
    ``pattern: {states, judge}``·``read_check: {sweep: [{read, sweep}], order: [[a, b]]}``를 남기고 배치 추출은
    ``write_pattern_extraction``·``write_read_check_extraction``, 카드는 SM3-2·SM3-1a·SM3-1b(``verify.cards_pattern``)다. 다른 비교 키나 서로와 함께 주면 ValueError다.
    읽기(read) solve 자식이 있는데 둘 다 없으면 ValueError다(모든 자식을 돌린 뒤 추출에서 실패하지 않게).
    동작 시퀀스(sequence) solve 자식은 어느 배치에도 두지 않는다(ValueError).
    이름·레이블·병렬 설정·mesh-check 대상이 틀리면 ValueError, 출력 폴더 거부는 OutputDirExistsError(FileExistsError)다(폴더를 건드리기 전).
    """
    _check_children(children, name)
    reference = dict(reference or {})
    comparing = bool(compare or reference or diagnostic)
    if comparing and width_compare:
        raise ValueError("width_compare는 compare·reference·diagnostic과 함께 쓸 수 없다")
    if nano is not None and (comparing or width_compare):
        raise ValueError("nano는 compare·reference·diagnostic·width_compare와 함께 쓸 수 없다")
    if trap is not None and (comparing or width_compare or nano is not None):
        raise ValueError(TRAP_CONFLICT)
    if interference is not None and (comparing or width_compare or nano is not None or trap is not None):
        raise ValueError(INTERFERENCE_CONFLICT)
    others = comparing or width_compare or nano is not None or trap is not None or interference is not None
    if pattern is not None and (others or read_check is not None):
        raise ValueError(PATTERN_CONFLICT)
    if read_check is not None and others:
        raise ValueError(READ_CHECK_CONFLICT)
    sequences = [f"children.{i}: {SEQUENCE_CHILD_REJECT}" for i, child in enumerate(children) if child.structure.solve[0].sequence is not None]
    if sequences:
        raise ValueError("; ".join(sequences))
    reads = [f"children.{i}: {READ_CHILD_REJECT}" for i, child in enumerate(children) if child.structure.solve[0].read is not None]
    if reads and pattern is None and read_check is None:
        raise ValueError("; ".join(reads))
    targets = mesh_targets(children) if mesh_check else []
    if mesh_check and not targets:
        raise ValueError("mesh_check는 dimension 2 MOSFET 자식이 있어야 한다")
    batch_dir = (Path(out_dir) / name).resolve()
    tasks = [  # mesh-half가 가장 길어 먼저 띄운다(E-8)
        _Task(child.label, child.source_text, child.structure, batch_dir / child.label / MESH_HALF, "bisect", MESH_HALF,
              batch_dir / child.label / f"{MESH_HALF}.error.txt", _semiconductor_nodes(child.structure, "bisect"))
        for child in children
        if child.label in targets
    ]
    tasks += [
        _Task(child.label, child.source_text, child.structure, batch_dir / child.label, "base", "primary",
              batch_dir / f"{child.label}.error.txt", _semiconductor_nodes(child.structure, "base"))
        for child in children
    ]
    cores = core_budget()
    memory = memory_jobs(tasks, mesh_check)
    schedule = sorted(tasks, key=lambda task: -task.nodes)  # LPT: 안정 정렬이라 같은 비용은 지금 순서(mesh-half 먼저, 목록 순서)
    explicit_jobs = jobs is not None
    if jobs is None:
        jobs = min(len(tasks), cores, memory["jobs_mem"])
        if memory["cap"] is not None:
            jobs = min(jobs, memory["cap"])
    _check_parallel(jobs, threads)
    dynamic = threads is None
    if dynamic:
        threads = default_threads(jobs)

    start = time.monotonic()
    prepare_batch_dir(batch_dir)
    if explicit_jobs:
        estimate = sum(sorted(memory["task_estimates_gib"], reverse=True)[:jobs])
        budget = memory["available_gib"] - memory["reserve_gib"]
        if estimate > budget:
            print(f"경고: jobs={jobs}의 메모리 어림 {estimate:.2f} GiB가 예산 {budget:.2f} GiB를 넘는다")
    memory["chosen"] = jobs
    if source_text is not None:
        (batch_dir / "input.yaml").write_text(source_text, encoding="utf-8")
    for child in children:  # child_main은 prepare=False라서 폴더 만들기는 프로세스를 띄우는 쪽의 일이다
        (batch_dir / child.label).mkdir()
        if child.label in targets:
            (batch_dir / child.label / MESH_HALF).mkdir()
    meta = {
        "schema_version": 1,
        "kind": BATCH_KIND,
        "batch_version": 1,
        "name": name,
        "status": "running",
        "mesh_check": mesh_check,
        "parallel": {
            "jobs": jobs, "threads": threads, "threads_policy": "dynamic" if dynamic else "fixed",
            "core_budget": cores, "memory_jobs": memory,
        },
        "children": [_entry(child, child.label in targets, child.label in diagnostic) for child in children],
        "provenance": _provenance(),
    }
    if comparing:
        meta["compare"] = [{"model": e.model, "off": e.off, "on": e.on, "invariant": e.invariant} for e in compare]
        meta["reference"] = {label: {"path": ref.path, "path_abs": str(ref.resolved)} for label, ref in reference.items()}
        meta["diagnostic"] = list(diagnostic)
    if width_compare:
        meta["width_compare"] = [{"3d": e.three_d, "2d": e.two_d} for e in width_compare]
    if nano is not None:
        meta["nano"] = {"long": None if nano.long is None else dict(zip(("off", "dg"), nano.long, strict=True)),
                        "short": [{"lin": lin, "sat": sat} for lin, sat in nano.short]}
    if trap is not None:
        meta["trap"] = {"pairs": [{"reference": ref, "charged": charged} for ref, charged in trap.pairs],
                        "planar_limit": trap.planar_limit}
    if interference is not None:
        meta["interference"] = {
            "pairs": [{"reference": ref, "charged": charged} for ref, charged in interference.pairs],
            "single": interference.single, "mirror": [list(m) for m in interference.mirror],
            "symmetric": list(interference.symmetric),
        }
    if pattern is not None:
        meta["pattern"] = {"states": list(pattern.states), "judge": pattern.judge}
    if read_check is not None:
        meta["read_check"] = {"sweep": [{"read": a, "sweep": b} for a, b in read_check.sweep],
                              "order": [[a, b] for a, b in read_check.order]}
    write_batch_meta(batch_dir, meta)
    try:
        _run_pool(schedule, jobs, None if dynamic else threads)
    except BaseException as exc:
        meta.update(status="failed", diagnostics=[f"배치 실행 중단: {type(exc).__name__}: {exc}"])
        write_batch_meta(batch_dir, meta)
        raise

    exits = {(task.label, task.role): task.exitcode for task in tasks}
    meta["children"] = [
        collect_child(batch_dir, entry, exits[(entry["label"], "primary")], exits.get((entry["label"], MESH_HALF)))
        for entry in meta["children"]
    ]
    meta["status"] = _status(meta["children"])
    if comparing:
        meta["diagnostics_children"] = diagnostics_children(batch_dir, meta["children"])
    write_batch_meta(batch_dir, meta)  # 추출·카드·리포트는 이 디스크 상태만 읽는다

    cards: list[Card] = []
    report = None
    try:
        if comparing:
            write_comparison_extraction(batch_dir, ii_diode_range=II_DIODE_RANGE, dg_diode_range=DG_DIODE_RANGE)
            cards = run_cards_compare(batch_dir)
            write_verify_compare(batch_dir, cards)
        elif width_compare:
            write_width_extraction(batch_dir)
            cards = run_cards_width(batch_dir)
            write_verify_width(batch_dir, cards)
        elif nano is not None:
            write_nano_extraction(batch_dir)
            cards = run_cards_nano(batch_dir)
            write_verify_nano(batch_dir, cards)
        elif trap is not None:
            write_trap_extraction(batch_dir)
            cards = _trap_cards(batch_dir)
        elif interference is not None:
            write_interference_extraction(batch_dir)
            cards = _interference_cards(batch_dir)
        elif pattern is not None:
            write_pattern_extraction(batch_dir)
            cards = _pattern_cards(batch_dir)
        elif read_check is not None:
            write_read_check_extraction(batch_dir)
            cards = _read_check_cards(batch_dir)
        else:
            write_batch_extraction(batch_dir)
            cards = run_cards_batch(batch_dir)
            write_verify_batch(batch_dir, cards)
        report = build_batch_report(batch_dir)
    except Exception as exc:
        meta["diagnostics"] = [f"배치 추출·카드·리포트 실패: {type(exc).__name__}: {' '.join(str(exc).split())}"]
    meta["provenance"]["wall_time_s"] = round(time.monotonic() - start, 3)
    write_batch_meta(batch_dir, meta)
    return BatchResult(batch_dir, meta, cards, report, exit_code(meta, cards))
