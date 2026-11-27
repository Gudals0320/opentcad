"""``sim`` 명령: ``check``(검사만)와 ``run``(풀고 검증하고 리포트까지).

종료 코드: 0 성공(통과 못 한 카드 없음, 해당 없음(null) 카드는 실패가 아니다), 1 입력 오류(구조 검사 실패,
출력 폴더 거부), 2 사용법 오류(MOSFET이 아닌 구조의 ``--mesh-check`` 포함), 3 스윕 실패(리포트는 만든다),
4 카드 실패(리포트는 만든다), 5 내부·엔진 오류(예외). 우선순위는 5 > 3 > 4다. 등급이 경고(severity warning)인 카드는
실패해도 종료 코드에 넣지 않는다(CLI 줄과 리포트에는 "경고"로 보인다). ``check``는 0·1·2만 내고 devsim을 불러오지 않는다.

``run --mesh-check``(MOSFET): 기준 메쉬 실행과 간격을 반으로 줄인 ``mesh-half`` 하위 실행을 별도 프로세스(spawn)에서
동시에 돌려 S3-5 메쉬 수렴을 판정한다. DEVSIM은 프로세스 하나에서 한 번에 하나만 부른다(스레드 금지).
"""

from __future__ import annotations

import argparse
import multiprocessing
import sys
import traceback
from pathlib import Path

from opentcad import __version__
from opentcad.physics.params import MATERIALS, parse_overrides
from opentcad.report import build_report
from opentcad.results import load_run
from opentcad.results.extraction import write_extraction
from opentcad.results.writer import register_child
from opentcad.run import run_structure
from opentcad.run.runner import prepare_out_dir
from opentcad.run.sweep import point_count
from opentcad.structure import Structure, StructureError, axis_nodes, interfaces, load_structure, mosfet_geometry
from opentcad.structure.geometry import LENGTH_REL_TOL
from opentcad.structure.mesh import axis_stats, snap
from opentcad.units import format_length
from opentcad.verify import Card, run_cards, run_reference, write_verify

EXIT_OK, EXIT_INPUT, EXIT_USAGE, EXIT_SWEEP, EXIT_CARD, EXIT_INTERNAL = range(6)

CARD_LABEL = {True: "통과", False: "실패", None: "해당 없음"}
MESH_HALF = "mesh-half"


def exit_code(run_status: str, cards: list[Card]) -> int:
    """실행 상태(run.json status)와 카드 목록에서 종료 코드를 정한다. 스윕 실패(3)가 카드 실패(4)보다 앞선다.

    등급이 경고(severity warning)인 카드는 실패해도 무시한다(D-18).
    """
    if run_status != "ok":
        return EXIT_SWEEP
    if any(card.passed is False and card.severity != "warning" for card in cards):
        return EXIT_CARD
    return EXIT_OK


def _span(interval: tuple[float, float]) -> str:
    return f"[{format_length(interval[0])}, {format_length(interval[1])}]"


def _length_nm(cm: float) -> str:
    return f"{cm * 1e7:.6g} nm"


def _position(structure_axis: str, value: float | tuple[float, float]) -> str:
    if isinstance(value, tuple):
        return f"{structure_axis} {_span(value)}"
    return f"{structure_axis} = {format_length(value)}"


def _sweep_line(entry) -> str:
    """스윕 한 줄. 점 수는 요청 점 수(n_requested): 격자 점 수에 고정 바이어스를 올리는 점이 더해진다(D-9)."""
    s = entry.sweep
    points = point_count(s.start, s.segment_list()) + (1 if entry.bias else 0)
    if s.segments is None and not entry.bias:
        return f"  {entry.name}: 전극 {s.contact}, {s.start:g} V -> {s.stop:g} V, step {s.step:g} V, {points}점"
    parts = [f"  {entry.name}: 전극 {s.contact}, {s.start:g} V -> {s.segment_list()[-1][0]:g} V"]
    parts.append("구간 " + ", ".join(f"{to:g} V(step {step:g} V)" for to, step in s.segment_list()))
    if entry.bias:
        parts.append("고정 " + ", ".join(f"{name} {v:g} V" for name, v in entry.bias.items()))
    return ", ".join(parts) + f", {points}점"


def _summary_2d(structure: Structure) -> list[str]:
    device = structure.device
    geometry = mosfet_geometry(structure)
    nodes = axis_nodes(structure)
    semiconductor = next(r for r in structure.regions if r.name == geometry.semiconductor_region)
    # 반도체 범위 경계는 검증(D-5)과 같은 허용치로 복제 노드에 맞춘 뒤 닫힌 범위로 센다.
    # 허용치는 검증과 같이 영역 범위 기준 소자 크기에 비례한다(마지막 메쉬 노드 기준이 아니다).
    tol = LENGTH_REL_TOL * max(
        max(getattr(r, axis)[1] for r in structure.regions) - min(getattr(r, axis)[0] for r in structure.regions)
        for axis in ("x", "y")
    )
    mesh = []
    for axis in ("x", "y"):
        lo, hi = (snap(v, nodes[axis], tol) for v in getattr(semiconductor, axis))
        stats = axis_stats(nodes[axis], lo, hi)
        mesh.append(
            f"메쉬 {axis}: 선 {len(getattr(structure.mesh, axis))}개, 노드 {len(nodes[axis])}개, "
            f"최소 간격 {stats.min_spacing * 1e7:.4g} nm, 최대 이웃비 {stats.max_ratio:.4g}"
        )
    return [
        "영역:",
        *(f"  {r.name}: 재료 {r.material}, x {_span(r.x)}, y {_span(r.y)}" for r in structure.regions),
        "도핑:",
        *(f"  {d.region}: {d.species} {d.profile} {d.conc:.4g} cm^-3, x {_span(d.x)}, y {_span(d.y)}" for d in structure.doping),
        f"소자: {device.kind} {device.channel}채널, gate {device.gate}, source {device.source}, drain {device.drain}, body {device.body}",
        f"  L = {format_length(geometry.L)}, t_ox = {_length_nm(geometry.t_ox)}, W = {geometry.W:g} cm",
        *mesh,
        "계면: " + ", ".join(f"{name}({semi}\u2013{insulator})" for name, semi, insulator in interfaces(structure)),
        "전극:",
        *(f"  {c.name}: {c.type}, {_position('x', c.x)}, {_position('y', c.y)}" for c in structure.contacts),
    ]


def _summary(structure: Structure) -> str:
    lines = [
        f"{structure.name}: 구조 검사 통과",
        f"차원: {structure.dimension}D",
        f"온도: {structure.temperature:g} K",
    ]
    if structure.dimension == 2:
        lines.extend(_summary_2d(structure))
    else:
        lines.extend(
            [
                "영역:",
                *(f"  {r.name}: 재료 {r.material}, x {_span(r.x)}" for r in structure.regions),
                "도핑:",
                *(f"  {d.region}: {d.species} {d.profile} {d.conc:.4g} cm^-3, x {_span(d.x)}" for d in structure.doping),
                f"메쉬 선: x {len(structure.mesh.x)}개",
                "전극:",
                *(f"  {c.name}: {c.type}, x = {format_length(c.x)}" for c in structure.contacts),
            ]
        )
    lines.append("스윕:")
    lines.extend(_sweep_line(entry) for entry in structure.solve)
    overrides, _ = parse_overrides(structure.physics.params or {})
    changed = [
        f"{material}.{name} = {value:.4g} {MATERIALS[material][name].display_unit}"
        for material, table in overrides.items()
        for name, value in table.items()
    ]
    lines.append("덮어쓴 파라미터: " + (", ".join(changed) if changed else "없음"))
    return "\n".join(lines)


def _load(path: str) -> Structure | None:
    """구조 파일을 검사한다. 거부하면 줄마다 stderr에 쓰고 None."""
    try:
        return load_structure(path)
    except StructureError as e:
        for issue in e.issues:
            print(f"{e.source}: {issue.loc}: {issue.message}", file=sys.stderr)
        return None


def _check(args: argparse.Namespace) -> int:
    structure = _load(args.structure)
    if structure is None:
        return EXIT_INPUT
    print(_summary(structure))
    return EXIT_OK


def _card_line(card: Card) -> str:
    value = "-" if card.value is None else f"{card.value:.3e}"
    label = "경고" if card.passed is False and card.severity == "warning" else CARD_LABEL[card.passed]
    line = f"{card.id}  {label}  값 {value}  허용 {card.limit:.3e} {card.unit}  {card.title}"
    reason = card.details.get("reason")
    return f"{line}  ({reason})" if reason else line


def _mesh_half_child(structure_path: str, out_dir: str) -> None:
    """``--mesh-check`` 하위 프로세스 본체(spawn이 import하므로 모듈 수준). 반분 메쉬로 ``<out_dir>/mesh-half``를 푼다.

    실패하면 까닭 한 줄을 ``<out_dir>/mesh-half.error.txt``에 쓰고 exit code 1로 끝난다(DEVSIM 예외가 pickle되지
    않아도 까닭이 남는다). 스윕 미수렴은 예외 없이 run.json status failed로 닫히므로 그것도 같은 파일에 쓴다(D-23).
    """
    out_dir = Path(out_dir)
    error_file = out_dir / f"{MESH_HALF}.error.txt"
    try:
        structure = load_structure(structure_path)
        source_text = Path(structure_path).read_text(encoding="utf-8")
        run_structure(structure, out_dir / MESH_HALF, source_text=source_text, mesh="bisect", role=MESH_HALF)
        meta = load_run(out_dir / MESH_HALF).meta
    except Exception as e:
        error_file.write_text(f"{type(e).__name__}: {' '.join(str(e).split())}\n", encoding="utf-8")
        sys.exit(1)
    if meta["status"] != "ok":
        reasons = "; ".join(
            f"{sweep['name']}: {(sweep['failure'] or {}).get('reason', sweep['status'])}"
            for sweep in meta["sweeps"]
            if sweep["status"] != "ok"
        )
        error_file.write_text(f"run status failed: {reasons}\n", encoding="utf-8")
        sys.exit(1)


def _collect_mesh_half(out_dir: Path, exitcode: int | None) -> str | None:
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


def _verify_and_report(out_dir: Path) -> tuple[dict, list[Card], Path]:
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


def _run(args: argparse.Namespace) -> int:
    structure = _load(args.structure)
    if structure is None:
        return EXIT_INPUT
    if args.mesh_check and not (structure.device is not None and structure.device.kind == "mosfet"):
        print("sim run: --mesh-check는 MOSFET(dimension 2)에만 쓴다", file=sys.stderr)
        return EXIT_USAGE
    out_dir = Path(args.out) / structure.name
    child = None
    try:
        source_text = Path(args.structure).read_text(encoding="utf-8")
        try:
            prepare_out_dir(out_dir)
        except FileExistsError as e:
            print(f"sim run: {e}", file=sys.stderr)
            return EXIT_INPUT
        if args.mesh_check:
            child = multiprocessing.get_context("spawn").Process(
                target=_mesh_half_child, args=(str(Path(args.structure).resolve()), str(out_dir.resolve()))
            )
            child.start()
        try:
            run_structure(structure, out_dir, source_text=source_text, prepare=False)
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
            _collect_mesh_half(out_dir, child.exitcode)
        meta, cards, report = _verify_and_report(out_dir)
    except Exception as e:
        print(f"sim run: 내부 오류: {type(e).__name__}: {e}", file=sys.stderr)
        traceback.print_exc()
        return EXIT_INTERNAL

    print(f"{structure.name}: 실행 {meta['status']} -> {out_dir}")
    for sweep in meta["sweeps"]:
        reason = (sweep["failure"] or {}).get("reason")
        line = f"스윕 {sweep['name']}: {sweep['status']}, {sweep['n_converged']}/{sweep['n_requested']}점"
        print(f"{line}  ({reason})" if reason else line)
    for card in cards:
        print(_card_line(card))
    print(f"리포트: {report}")
    return exit_code(meta["status"], cards)


def main(argv: list[str] | None = None) -> int:
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(prog="sim", description="opentcad 소자 시뮬레이터")
    parser.add_argument("--version", action="version", version=f"opentcad {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("run", help="구조 파일을 풀고 결과와 리포트를 만든다")
    run.add_argument("structure", help="구조 YAML 파일")
    run.add_argument("--out", default="runs", help="결과를 쓸 폴더(기본 runs, 현재 작업 폴더 기준). 결과는 <폴더>/<name>에 쓴다")
    run.add_argument(
        "--mesh-check",
        action="store_true",
        help="MOSFET: 모든 메쉬 간격을 반으로 줄인 하위 실행으로 S3-5 메쉬 수렴을 판정(별도 프로세스에서 동시에)",
    )
    run.set_defaults(handler=_run)
    check = sub.add_parser("check", help="구조 파일을 검사만 한다")
    check.add_argument("structure", help="구조 YAML 파일")
    check.set_defaults(handler=_check)
    args = parser.parse_args(argv)
    return args.handler(args)


if __name__ == "__main__":
    raise SystemExit(main())
