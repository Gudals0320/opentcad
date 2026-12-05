"""단일 실행 사슬: 준비 -> (``--mesh-check`` 하위 프로세스) -> 풀기 -> 소자별 검증 -> 리포트(E-9).

``sim run``과 ``sim batch``가 같은 사슬을 쓴다. 이 모듈은 인자 해석도 출력도 하지 않는다(그것은 ``cli``의 일이다).
종료 코드 상수와 ``exit_code``도 여기에 둔다.

``--mesh-check``(MOSFET): 기준 메쉬 실행과 간격을 반으로 줄인 ``mesh-half`` 하위 실행을 별도 프로세스(spawn)에서
동시에 돌려 S3-5 메쉬 수렴을 판정한다. DEVSIM은 프로세스 하나에서 한 번에 하나만 부른다(스레드 금지).
스레드 수는 실행마다 정하며(E-1) 결과 바이트를 바꾸지 않는다(E-4).
"""

from __future__ import annotations

import multiprocessing
import sys
from pathlib import Path

import yaml

from opentcad.engine import default_threads
from opentcad.report import build_report
from opentcad.results import load_run
from opentcad.results.extraction import write_extraction
from opentcad.results.writer import register_child
from opentcad.run import run_structure
from opentcad.run.runner import READ, prepare_out_dir
from opentcad.structure import Structure, validate_structure
from opentcad.verify import Card, run_cards, run_reference, write_verify

EXIT_OK, EXIT_INPUT, EXIT_USAGE, EXIT_SWEEP, EXIT_CARD, EXIT_INTERNAL = range(6)

MESH_HALF = "mesh-half"


def exit_code(run_status: str, cards: list[Card], mesh_half_failed: bool = False) -> int:
    """실행 상태(run.json status)·카드 목록·반분 실패 여부에서 종료 코드를 정한다. 스윕 실패(3)가 카드 실패(4)보다 앞선다.

    등급이 경고(severity warning)인 카드는 실패해도 무시한다(D-18). 기준 실행이 ok인데 요청한 반분이 실패했으면
    카드가 해당 없음이어도 4다(E-14: S3-5가 P1·P5로 해당 없음이 되어도 반분 실패가 숨지 않는다).
    """
    if run_status != "ok":
        return EXIT_SWEEP
    if mesh_half_failed or any(card.passed is False and card.severity != "warning" for card in cards):
        return EXIT_CARD
    return EXIT_OK


def failure_reason(sweep: dict) -> str | None:
    """스윕 선언(run.json sweeps 항목)의 실패 까닭 한 마디. 읽기 항목은 `read(<실패 셀, ...>)`이고 닿지 못한 V_read가 있으면
    `<셀>@<V> V`를 이어 적는다(`read(wl1@0.69 V)`). 실패가 없으면 None."""
    failure = sweep["failure"] or {}
    if failure.get("reason") == READ:
        details = failure["details"]
        items = [*details["cells"], *(f"{a['cell']}@{a['bias']:g} V" for a in details.get("at", ()))]
        return f"{READ}({', '.join(items)})"
    return failure.get("reason")


def child_main(
    source_text: str,
    out_dir: Path,
    *,
    mesh: str,
    role: str,
    threads: int,
    jobs: int,
    error_file: Path,
    thread_value=None,
) -> None:
    """하위 프로세스 본체(spawn이 import하므로 모듈 수준). ``source_text``를 읽어 ``out_dir``에 풀고 폴더는 만들지 않는다.

    ``out_dir``는 호출자가 미리 만든 빈 폴더다(``prepare=False``). 실패하면 까닭 한 줄을 ``error_file``에 쓰고 exit code 1로
    끝난다(DEVSIM 예외가 pickle되지 않아도 까닭이 남는다). 스윕 미수렴은 예외 없이 run.json status failed로 닫히므로
    그것도 같은 파일에 쓴다(D-23). ``thread_value``는 배치 부모가 스레드를 동적으로 나눌 때 넘기는 공유 값(``multiprocessing.Value``)이고
    ``threads``는 그 시작 값이다(B-20). 직접 실행은 None이다.
    """
    out_dir = Path(out_dir)
    try:
        structure = validate_structure(yaml.safe_load(source_text), out_dir.name)
        run_structure(
            structure, out_dir, source_text=source_text, prepare=False, mesh=mesh, role=role, threads=threads, jobs=jobs,
            thread_value=thread_value,
        )
        meta = load_run(out_dir).meta
    except Exception as e:
        Path(error_file).write_text(f"{type(e).__name__}: {' '.join(str(e).split())}\n", encoding="utf-8")
        sys.exit(1)
    if meta["status"] != "ok":
        reasons = "; ".join(
            f"{sweep['name']}: {failure_reason(sweep) or sweep['status']}"
            for sweep in meta["sweeps"]
            if sweep["status"] != "ok"
        )
        Path(error_file).write_text(f"run status failed: {reasons}\n", encoding="utf-8")
        sys.exit(1)


def collect_mesh_half(out_dir: Path, exitcode: int | None) -> str | None:
    """끝난 하위 프로세스의 결과를 거둔다. 성공이면 부모 run.json children에 올리고 None, 실패면 까닭(오류 파일 내용)."""
    error_file = out_dir / f"{MESH_HALF}.error.txt"
    if exitcode == 0 and not error_file.is_file():
        register_child(out_dir, MESH_HALF, MESH_HALF, MESH_HALF)
        return None
    if not error_file.is_file():
        error_file.write_text(f"exit code {exitcode}\n", encoding="utf-8")
    reason = error_file.read_text(encoding="utf-8").strip()
    print(f"sim run: mesh-half 실행 실패: {reason}", file=sys.stderr)
    return reason


def verify_and_report(out_dir: Path) -> tuple[dict, list[Card], Path]:
    """끝난 실행 폴더에서 소자별 검증 사슬(D-19)을 돌려 verify.json·report.html을 쓴다. (run.json, 카드, 리포트 경로)."""
    run = load_run(out_dir)
    if run.device["kind"] == "mosfet":
        write_extraction(out_dir)
        if any(child["label"] == MESH_HALF for child in run.meta["children"]):
            write_extraction(out_dir / MESH_HALF)
    else:
        run_reference(out_dir)
    cards = run_cards(out_dir)
    write_verify(out_dir, cards)
    return load_run(out_dir).meta, cards, build_report(out_dir)


def _start_child(source_text: str, out_dir: Path, *, threads: int, jobs: int) -> multiprocessing.Process:
    """``<out_dir>/mesh-half``를 푸는 하위 프로세스(spawn)를 시작해 돌려준다. 시험이 같은 프로세스 실행으로 바꾸는 주입점이다."""
    child = multiprocessing.get_context("spawn").Process(
        target=child_main,
        args=(source_text, out_dir / MESH_HALF),
        kwargs={
            "mesh": "bisect",
            "role": MESH_HALF,
            "threads": threads,
            "jobs": jobs,
            "error_file": out_dir / f"{MESH_HALF}.error.txt",
        },
    )
    child.start()
    return child


def run_one(
    structure: Structure, out_dir: Path, *, source_text: str, mesh_check: bool, threads: int | None
) -> tuple[dict, list[Card], Path]:
    """한 구조를 ``out_dir``에 풀고 검증·리포트까지 만든다. (run.json, 카드, 리포트 경로).

    ``mesh_check``이면 반분 하위 프로세스를 함께 돌리고(동시 2개, E-1) 끝난 뒤 거둔다. ``threads``가 None이면
    ``default_threads(동시 수)``다. 출력 폴더 거부는 ``FileExistsError``로 올라간다.
    """
    jobs = 2 if mesh_check else 1
    if threads is None:
        threads = default_threads(jobs)
    out_dir = Path(out_dir)
    prepare_out_dir(out_dir)
    child = None
    if mesh_check:
        (out_dir / MESH_HALF).mkdir()  # child_main은 prepare=False라서 폴더 만들기는 시작하는 쪽의 일이다
        child = _start_child(source_text, out_dir.resolve(), threads=threads, jobs=jobs)
    try:
        run_structure(structure, out_dir, source_text=source_text, prepare=False, threads=threads, jobs=jobs)
    except BaseException:
        if child is not None:
            child.terminate()
            child.join()
            (out_dir / f"{MESH_HALF}.error.txt").write_text("기준 실행 실패로 중단\n", encoding="utf-8")
        raise
    if child is not None:
        if child.is_alive():
            print(f"mesh-half 진행: {out_dir / MESH_HALF / 'engine.log'}", file=sys.stderr)
        child.join()
        collect_mesh_half(out_dir, child.exitcode)
    return verify_and_report(out_dir)
