"""배치 실행: (레이블, 구조, 원문) 자식 목록을 프로세스 풀로 풀고 배치 추출·카드·리포트까지 만든다(계획 E-6…E-8·E-14).

``run_batch``는 받은 자식을 나누지 않고 그대로 돌린다(나누기는 ``structure.batch.load_batch``의 일이다). 순서(E-8):
폴더 준비 -> batch.json running -> 작업 풀(spawn, ``multiprocessing.connection.wait``) -> 자식마다 거두기·검증·리포트
-> batch.json 마감(자식 status·까닭, 배치 status) -> batch-extract.json -> 배치 verify.json -> 배치 report.html
-> batch.json ``provenance.wall_time_s`` 갱신.

자식 프로세스 본체는 ``sim run --mesh-check``의 반분과 같은 ``pipeline.child_main``이다(모듈 수준이라 spawn이 import한다).
DEVSIM은 자식 프로세스에서만 부르고 부모는 결과 파일만 읽는다(스레드 금지). 자식 폴더는 보통 실행 그대로이고 배치 정보를
넣지 않는다. 출력 파일은 끝난 순서와 상관없이 목록 순서로 쓴다. 종료 코드는 ``exit_code``(E-14)가 정한다.
"""

from __future__ import annotations

import math
import multiprocessing
import platform
import shutil
import time
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
from importlib import metadata
from multiprocessing.connection import wait
from pathlib import Path

from pydantic import TypeAdapter, ValidationError

from opentcad import pipeline
from opentcad.engine import THREADS_RANGE, core_budget, default_threads
from opentcad.pipeline import EXIT_CARD, EXIT_INTERNAL, EXIT_SWEEP, MESH_HALF
from opentcad.report import build_batch_report
from opentcad.results import BATCH_KIND, ResultsError, load_run, write_batch_extraction, write_batch_meta
from opentcad.results.batch import LENGTH_RTOL, load_batch_meta
from opentcad.structure import BatchChild, mosfet_geometry
from opentcad.structure.batch import _RESERVED_LABELS
from opentcad.structure.schema import RunName
from opentcad.verify import Card, run_cards_batch, write_verify_batch

NOT_REGISTERED = "기준 실패로 등록 안 함"


@dataclass(frozen=True)
class BatchResult:
    """끝난 배치: 배치 폴더, batch.json 내용, 배치 카드 S4-1…S4-3, 배치 리포트 경로(못 만들었으면 None), 종료 코드."""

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
    out_dir: Path
    mesh: str
    role: str
    error_file: Path
    exitcode: int | None = None


def is_mosfet(child: BatchChild) -> bool:
    return child.structure.device is not None and child.structure.device.kind == "mosfet"


def exit_code(batch_meta: dict, cards: Sequence[Card]) -> int:
    """batch.json(자식 status·exit_code·mesh_half·report_error, diagnostics)과 배치 카드에서 종료 코드를 정한다(E-14).

    5 내부 오류(자식 수거·리포트 예외, 배치 단계 예외) > 3 기준 메쉬 자식 실패 > 4 카드 실패(배치 S4 카드 또는 자식
    exit_code 4) 또는 기준 자식이 모두 ok인데 mesh-half 실패 > 0. 경고 등급 카드는 실패해도 넣지 않는다.
    """
    children = batch_meta["children"]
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


def _check_parallel(jobs: int, threads: int) -> None:
    if isinstance(jobs, bool) or not isinstance(jobs, int) or jobs < 1:
        raise ValueError(f"jobs는 1 이상 정수여야 한다: {jobs!r}")
    low, high = THREADS_RANGE
    if isinstance(threads, bool) or not isinstance(threads, int) or not low <= threads <= high:
        raise ValueError(f"threads는 {low}-{high} 정수여야 한다: {threads!r}")


def mesh_targets(children: Sequence[BatchChild]) -> list[str]:
    """``--mesh-check`` 대상: L이 가장 짧은(상대 1e-9로 같은) MOSFET 자식들의 레이블(목록 순서). MOSFET이 없으면 빈 목록."""
    lengths = {child.label: mosfet_geometry(child.structure).L for child in children if is_mosfet(child)}
    if not lengths:
        return []
    shortest = min(lengths.values())
    return [label for label, length in lengths.items() if math.isclose(length, shortest, rel_tol=LENGTH_RTOL)]


def prepare_batch_dir(batch_dir: Path) -> None:
    """배치 폴더를 준비한다. 이전 배치 결과(batch.json kind 일치)면 폴더째 지우고, 다른 내용이 있으면 FileExistsError다."""
    if batch_dir.exists() and any(batch_dir.iterdir()):
        try:
            load_batch_meta(batch_dir)
        except ResultsError:
            raise FileExistsError(f"{batch_dir}에 이전 배치 결과가 아닌 파일이 있어 덮어쓰지 않는다") from None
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


def _entry(child: BatchChild, mesh_half: bool) -> dict:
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
    }


def _run_pool(tasks: list[_Task], jobs: int, threads: int) -> None:
    """작업을 목록 순서로 최대 ``jobs``개씩 spawn 프로세스로 돌린다. 빈자리는 ``connection.wait``로 기다린다(폴링 없음).

    끝난 작업의 ``exitcode``를 채운다. 예외(KeyboardInterrupt 포함)가 나면 살아 있는 프로세스를 terminate·join하고 다시 던진다.
    """
    context = multiprocessing.get_context("spawn")
    pending = list(tasks)
    running: dict[int, tuple[multiprocessing.Process, _Task]] = {}
    try:
        while pending or running:
            while pending and len(running) < jobs:
                task = pending.pop(0)
                process = context.Process(
                    target=pipeline.child_main,
                    args=(task.source_text, task.out_dir),
                    kwargs={
                        "mesh": task.mesh,
                        "role": task.role,
                        "threads": threads,
                        "jobs": jobs,
                        "error_file": task.error_file,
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
    ok = all(c["status"] == "ok" and (c["mesh_half"] is None or c["mesh_half"]["status"] == "ok") for c in children)
    return "ok" if ok else "failed"


def run_batch(
    children: Sequence[BatchChild],
    out_dir: str | Path,
    *,
    name: str,
    jobs: int | None = None,
    threads: int | None = None,
    mesh_check: bool = False,
    source_text: str | None = None,
) -> BatchResult:
    """자식 목록을 ``<out_dir>/<name>``에 풀고 배치 추출·카드·리포트까지 만든다(E-7·E-8).

    ``jobs``가 None이면 ``min(작업 수, core_budget())``, ``threads``가 None이면 ``default_threads(jobs)``다(E-1).
    ``mesh_check``이면 L이 가장 짧은 MOSFET 자식마다 mesh-half를 먼저 돌린다. ``source_text``는 목록 파일 원문이고
    있으면 ``input.yaml``로 남긴다. 자식 실패는 다른 자식을 멈추지 않고 batch.json과 종료 코드에 남는다.
    이름·레이블·병렬 설정·mesh-check 대상이 틀리면 ValueError, 출력 폴더 거부는 FileExistsError다(폴더를 건드리기 전).
    """
    _check_children(children, name)
    targets = mesh_targets(children) if mesh_check else []
    if mesh_check and not targets:
        raise ValueError("mesh_check는 MOSFET 자식이 있어야 한다")
    batch_dir = (Path(out_dir) / name).resolve()
    tasks = [  # mesh-half가 가장 길어 먼저 띄운다(E-8)
        _Task(child.label, child.source_text, batch_dir / child.label / MESH_HALF, "bisect", MESH_HALF,
              batch_dir / child.label / f"{MESH_HALF}.error.txt")
        for child in children
        if child.label in targets
    ]
    tasks += [
        _Task(child.label, child.source_text, batch_dir / child.label, "base", "primary",
              batch_dir / f"{child.label}.error.txt")
        for child in children
    ]
    if jobs is None:
        jobs = min(len(tasks), core_budget())
    if threads is None:
        threads = default_threads(jobs)
    _check_parallel(jobs, threads)

    start = time.monotonic()
    prepare_batch_dir(batch_dir)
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
        "parallel": {"jobs": jobs, "threads": threads, "core_budget": core_budget()},
        "children": [_entry(child, child.label in targets) for child in children],
        "provenance": _provenance(),
    }
    write_batch_meta(batch_dir, meta)
    try:
        _run_pool(tasks, jobs, threads)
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
    write_batch_meta(batch_dir, meta)  # 추출·카드·리포트는 이 디스크 상태만 읽는다

    cards: list[Card] = []
    report = None
    try:
        write_batch_extraction(batch_dir)
        cards = run_cards_batch(batch_dir)
        write_verify_batch(batch_dir, cards)
        report = build_batch_report(batch_dir)
    except Exception as exc:
        meta["diagnostics"] = [f"배치 추출·카드·리포트 실패: {type(exc).__name__}: {' '.join(str(exc).split())}"]
    meta["provenance"]["wall_time_s"] = round(time.monotonic() - start, 3)
    write_batch_meta(batch_dir, meta)
    return BatchResult(batch_dir, meta, cards, report, exit_code(meta, cards))
