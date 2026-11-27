"""``sim`` 명령: ``check``(검사만)와 ``run``(풀고 검증하고 리포트까지).

종료 코드: 0 성공(통과 못 한 카드 없음, 해당 없음(null) 카드는 실패가 아니다), 1 입력 오류(구조 검사 실패,
출력 폴더 거부), 2 사용법 오류(MOSFET이 아닌 구조의 ``--mesh-check`` 포함), 3 스윕 실패(리포트는 만든다),
4 카드 실패(리포트는 만든다), 5 내부·엔진 오류(예외). 우선순위는 5 > 3 > 4다. 등급이 경고(severity warning)인 카드는
실패해도 종료 코드에 넣지 않는다(CLI 줄과 리포트에는 "경고"로 보인다). ``check``는 0·1·2만 내고 devsim을 불러오지 않는다.

``run --mesh-check``(MOSFET): 기준 메쉬 실행과 간격을 반으로 줄인 ``mesh-half`` 하위 실행을 별도 프로세스(spawn)에서
동시에 돌려 S3-5 메쉬 수렴을 판정한다. DEVSIM은 프로세스 하나에서 한 번에 하나만 부른다(스레드 금지).
각 실행의 모델 평가 스레드 수는 ``--threads``(1–64, 기본은 동시 실행 수가 코어 예산을 나눈 값, 최대 6)이고 결과 바이트를 바꾸지 않는다.
실행 사슬 본체는 ``opentcad.pipeline``에 있고 이 모듈은 인자 해석과 출력만 한다.
"""

from __future__ import annotations

import argparse
import sys
import traceback
from pathlib import Path

from opentcad import __version__, pipeline
from opentcad.physics.params import MATERIALS, parse_overrides
from opentcad.pipeline import EXIT_INPUT, EXIT_INTERNAL, EXIT_OK, EXIT_USAGE, MESH_HALF
from opentcad.run.sweep import point_count
from opentcad.structure import Structure, StructureError, axis_nodes, interfaces, load_structure, mosfet_geometry
from opentcad.structure.geometry import LENGTH_REL_TOL
from opentcad.structure.mesh import axis_stats, snap
from opentcad.units import format_length
from opentcad.verify import Card

CARD_LABEL = {True: "통과", False: "실패", None: "해당 없음"}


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


def _run(args: argparse.Namespace) -> int:
    structure = _load(args.structure)
    if structure is None:
        return EXIT_INPUT
    if args.mesh_check and not (structure.device is not None and structure.device.kind == "mosfet"):
        print("sim run: --mesh-check는 MOSFET(dimension 2)에만 쓴다", file=sys.stderr)
        return EXIT_USAGE
    out_dir = Path(args.out) / structure.name
    try:
        source_text = Path(args.structure).read_text(encoding="utf-8")
        try:
            meta, cards, report = pipeline.run_one(
                structure, out_dir, source_text=source_text, mesh_check=args.mesh_check, threads=args.threads
            )
        except FileExistsError as e:
            print(f"sim run: {e}", file=sys.stderr)
            return EXIT_INPUT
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
    mesh_half_failed = args.mesh_check and all(child["label"] != MESH_HALF for child in meta["children"])
    return pipeline.exit_code(meta["status"], cards, mesh_half_failed)


def _threads(text: str) -> int:
    """``--threads`` 값: 1–64 정수만 받는다(E-1)."""
    try:
        value = int(text)
    except ValueError:
        value = 0
    if not 1 <= value <= 64:
        raise argparse.ArgumentTypeError("--threads는 1–64 정수다")
    return value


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
    run.add_argument(
        "--threads", type=_threads, default=None, help="실행마다 DEVSIM 모델 평가 스레드 수(1–64, 기본은 코어 예산을 동시 실행 수로 나눈 값, 최대 6)"
    )
    run.set_defaults(handler=_run)
    check = sub.add_parser("check", help="구조 파일을 검사만 한다")
    check.add_argument("structure", help="구조 YAML 파일")
    check.set_defaults(handler=_check)
    args = parser.parse_args(argv)
    return args.handler(args)


if __name__ == "__main__":
    raise SystemExit(main())
