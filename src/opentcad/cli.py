"""``sim`` 명령: ``check``(검사만)와 ``run``(풀고 검증하고 리포트까지).

종료 코드: 0 성공(통과 못 한 카드 없음, 해당 없음(null) 카드는 실패가 아니다), 1 입력 오류(구조 검사 실패,
출력 폴더 거부), 2 사용법 오류, 3 스윕 실패(리포트는 만든다), 4 카드 실패(리포트는 만든다),
5 내부·엔진 오류(예외). 우선순위는 5 > 3 > 4다. ``check``는 0·1·2만 내고 devsim을 불러오지 않는다.
"""

from __future__ import annotations

import argparse
import sys
import traceback
from pathlib import Path

from opentcad import __version__
from opentcad.physics.params import MATERIALS, parse_overrides
from opentcad.report import build_report
from opentcad.results import load_run
from opentcad.run import run_structure, targets
from opentcad.structure import Structure, StructureError, load_structure
from opentcad.units import INTERNAL_UNIT, format_length
from opentcad.verify import Card, run_cards, run_reference, write_verify

EXIT_OK, EXIT_INPUT, EXIT_USAGE, EXIT_SWEEP, EXIT_CARD, EXIT_INTERNAL = range(6)

CARD_LABEL = {True: "통과", False: "실패", None: "해당 없음"}


def exit_code(run_status: str, cards: list[Card]) -> int:
    """실행 상태(run.json status)와 카드 목록에서 종료 코드를 정한다. 스윕 실패(3)가 카드 실패(4)보다 앞선다."""
    if run_status != "ok":
        return EXIT_SWEEP
    if any(card.passed is False for card in cards):
        return EXIT_CARD
    return EXIT_OK


def _span(interval: tuple[float, float]) -> str:
    return f"[{format_length(interval[0])}, {format_length(interval[1])}]"


def _summary(structure: Structure) -> str:
    lines = [
        f"{structure.name}: 구조 검사 통과",
        f"차원: {structure.dimension}D",
        f"온도: {structure.temperature:g} K",
        "영역:",
        *(f"  {r.name}: 재료 {r.material}, x {_span(r.x)}" for r in structure.regions),
        "도핑:",
        *(
            f"  {d.region}: {d.species} {d.profile} {d.conc:.4g} cm^-3, x {_span(d.x)}"
            for d in structure.doping
        ),
        f"메쉬 선: x {len(structure.mesh.x)}개",
        "전극:",
        *(f"  {c.name}: {c.type}, x = {format_length(c.x)}" for c in structure.contacts),
        "스윕:",
    ]
    for entry in structure.solve:
        s = entry.sweep
        lines.append(
            f"  {entry.name}: 전극 {s.contact}, {s.start:g} V -> {s.stop:g} V, step {s.step:g} V, "
            f"{len(targets(s.start, s.stop, s.step))}점"
        )
    overrides, _ = parse_overrides(structure.physics.params or {})
    changed = [
        f"{material}.{name} = {value:.4g} {INTERNAL_UNIT[MATERIALS[material][name].kind]}"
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
    line = f"{card.id}  {CARD_LABEL[card.passed]}  값 {value}  허용 {card.limit:.3e} {card.unit}  {card.title}"
    reason = card.details.get("reason")
    return f"{line}  ({reason})" if reason else line


def _run(args: argparse.Namespace) -> int:
    structure = _load(args.structure)
    if structure is None:
        return EXIT_INPUT
    out_dir = Path(args.out) / structure.name
    try:
        source_text = Path(args.structure).read_text(encoding="utf-8")
        try:
            run_structure(structure, out_dir, source_text=source_text)
        except FileExistsError as e:
            print(f"sim run: {e}", file=sys.stderr)
            return EXIT_INPUT
        run_reference(out_dir)
        cards = run_cards(out_dir)
        write_verify(out_dir, cards)
        report = build_report(out_dir)
        meta = load_run(out_dir).meta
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
    run.set_defaults(handler=_run)
    check = sub.add_parser("check", help="구조 파일을 검사만 한다")
    check.add_argument("structure", help="구조 YAML 파일")
    check.set_defaults(handler=_check)
    args = parser.parse_args(argv)
    return args.handler(args)


if __name__ == "__main__":
    raise SystemExit(main())
