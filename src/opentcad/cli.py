"""``sim`` 명령: ``check``(검사만), ``run``(풀고 검증하고 리포트까지), ``batch``(목록 파일의 자식을 프로세스 풀로),
``tool``(도구를 JSON 입력으로 부른다, 에이전트·스크립트용).

``check``는 목록 파일(최상위에 ``batch_version``)이면 목록과 모든 자식을 검사해 자식마다 한 줄을 보인다.
``batch``의 종료 코드는 ``run``과 같은 표이고(E-14) ``opentcad.batch.exit_code``가 정한다.

종료 코드: 0 성공(통과 못 한 카드 없음, 해당 없음(null) 카드는 실패가 아니다), 1 입력 오류(구조 검사 실패,
출력 폴더 거부), 2 사용법 오류(dimension 2 MOSFET이 아닌 구조의 ``--mesh-check`` 포함), 3 스윕 실패(리포트는 만든다),
4 카드 실패(리포트는 만든다), 5 내부·엔진 오류(예외). ``tool``의 종료 코드는 봉투의 ``exit_code``(0 ok, 1 입력 오류, 3 읽기 실패, 4 자식 카드 실패, 5 내부 오류)이고 사용법 오류는 2다.
우선순위는 5 > 3 > 4다. 등급이 경고(severity warning)인 카드는
실패해도 종료 코드에 넣지 않는다(CLI 줄과 리포트에는 "경고"로 보인다). ``check``는 0·1·2만 내고 devsim을 불러오지 않는다.

``run --mesh-check``(MOSFET): 기준 메쉬 실행과 간격을 반으로 줄인 ``mesh-half`` 하위 실행을 별도 프로세스(spawn)에서
동시에 돌려 S3-5 메쉬 수렴을 판정한다. DEVSIM은 프로세스 하나에서 한 번에 하나만 부른다(스레드 금지).
각 실행의 모델 평가 스레드 수는 ``--threads``(1–64, 기본은 동시 실행 수가 코어 예산을 나눈 값, 최대 6)이고 결과 바이트를 바꾸지 않는다.
실행 사슬 본체는 ``opentcad.pipeline``에 있고 이 모듈은 인자 해석과 출력만 한다.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import sys
import time
import traceback
from pathlib import Path

from opentcad import __version__, batch, pipeline
from opentcad.physics.params import MATERIALS, parse_overrides
from opentcad.pipeline import EXIT_INPUT, EXIT_INTERNAL, EXIT_OK, EXIT_USAGE, MESH_HALF
from opentcad.run.runner import OutputDirExistsError
from opentcad.run.sweep import leading_points, point_count
from opentcad.structure import (
    BatchChild,
    BatchSpec,
    Structure,
    StructureError,
    axis_nodes,
    interfaces,
    is_batch_file,
    load_batch,
    load_structure,
    mosfet_geometry,
)
from opentcad.structure.charge import charge_totals
from opentcad.structure.geometry import (
    LENGTH_REL_TOL,
    contact_faces,
    insulator_interfaces,
    region_boxes,
    region_node_counts,
    word_lines,
)
from opentcad.structure.mesh import AxisStats, axis_stats, snap
from opentcad.structure.mesh import axis_nodes as line_nodes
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


def _requested_points(entry) -> int | None:
    """요청 점 수(n_requested): 격자 점 수에 격자 앞 점(고정 바이어스 D-9, from ≠ 0 H-10)이 더해진다(runner와 같은 규칙).
    읽기 항목(read)과 동작 시퀀스(sequence)는 정해진 격자가 없어 None."""
    if entry.sweep is None:
        return None
    return point_count(entry.sweep.start, entry.sweep.segment_list()) + leading_points(entry.bias, entry.sweep.start)


def _sweep_line(entry) -> str:
    """스윕 한 줄. 점 수는 요청 점 수(``_requested_points``). 읽기 항목은 셀·시작 전압·bias, 동작 시퀀스는 셀·op 수·시작 전압·bias."""
    if entry.sequence is not None:
        q = entry.sequence
        bias = ", ".join(f"{name} {v:g} V" for name, v in (entry.bias or {}).items())
        return f"  {entry.name}: sequence: 셀 {q.cell}, op {len(q.ops)}개({', '.join(op.op for op in q.ops)}), 시작 {q.start:g} V, bias {bias}"
    if entry.read is not None:
        r = entry.read
        bias = ", ".join(f"{name} {v:g} V" for name, v in (entry.bias or {}).items())
        starts = ", ".join(f"{v:g}" for v in r.start)
        return f"  {entry.name}: 읽기 {', '.join(r.cells)}(시작 {starts} V), bias {bias}"
    s = entry.sweep
    points = _requested_points(entry)
    if s.segments is None and not entry.bias:
        return f"  {entry.name}: 전극 {s.contact}, {s.start:g} V -> {s.stop:g} V, step {s.step:g} V, {points}점"
    parts = [f"  {entry.name}: 전극 {s.contact}, {s.start:g} V -> {s.segment_list()[-1][0]:g} V"]
    parts.append("구간 " + ", ".join(f"{to:g} V(step {step:g} V)" for to, step in s.segment_list()))
    if entry.bias:
        parts.append("고정 " + ", ".join(f"{name} {v:g} V" for name, v in entry.bias.items()))
    return ", ".join(parts) + f", {points}점"


def _semiconductor_stats(structure: Structure) -> dict[str, AxisStats]:
    """MOSFET 반도체 영역 안 노드의 축별 통계(x, y). 3D 상자 모드는 z도 있고 반도체 상자(검증 R4로 하나)를 본다."""
    geometry = mosfet_geometry(structure)
    nodes = axis_nodes(structure)
    if structure.box3d:
        owned = region_boxes(structure)
    else:
        owned = [(k, (r.x, r.y)) for k, r in enumerate(structure.regions)]
    k = next(k for k, r in enumerate(structure.regions) if r.name == geometry.semiconductor_region)
    semiconductor = next(box for owner, box in owned if owner == k)
    # 반도체 범위 경계는 검증(D-5)과 같은 허용치로 복제 노드에 맞춘 뒤 닫힌 범위로 센다.
    # 허용치는 검증과 같이 영역 범위 기준 소자 크기에 비례한다(마지막 메쉬 노드 기준이 아니다).
    tol = LENGTH_REL_TOL * max(
        max(box[a][1] for _, box in owned) - min(box[a][0] for _, box in owned) for a in range(len(nodes))
    )
    found = {}
    for a, axis in enumerate(nodes):
        lo, hi = (snap(v, nodes[axis], tol) for v in semiconductor[a])
        found[axis] = axis_stats(nodes[axis], lo, hi)
    return found


def _summary_box(structure: Structure) -> list[str]:
    """3D 상자 모드 요약: 영역 상자·도핑·전극 면, 축별 노드·최소 간격, 영역별 노드 수(box_mesh 칸 분류), 총 3D 노드.

    소자 줄 아래에 상자 모드 소자 기하(``mosfet_geometry``)의 L·t_ox·W_eff를 쓴다.
    """
    device = structure.device
    geometry = mosfet_geometry(structure)
    nodes = axis_nodes(structure)
    counts, total = region_node_counts(structure)
    owned = region_boxes(structure)

    def box_text(box) -> str:
        return ", ".join(f"{axis} {_span(span)}" for axis, span in zip("xyz", box))

    def face_text(face) -> str:
        axis, value, rect = face
        return ", ".join([f"{'xyz'[axis]} = {format_length(value)}", *(f"{'xyz'[o]} {_span(rect[o])}" for o in range(3) if o != axis)])

    regions = []
    for k, r in enumerate(structure.regions):
        mine = [box for owner, box in owned if owner == k]
        regions.append(f"  {r.name}: 재료 {r.material}, 상자 {len(mine)}개: " + "; ".join(box_text(b) for b in mine))
    mesh = []
    for axis in ("x", "y", "z"):
        found = axis_stats(nodes[axis])
        mesh.append(
            f"메쉬 {axis}: 선 {len(getattr(structure.mesh, axis))}개, 노드 {found.n_nodes}개, "
            f"최소 간격 {found.min_spacing * 1e7:.4g} nm, 최대 이웃비 {found.max_ratio:.4g}"
        )
    return [
        "3D 모드: 상자",
        "영역:",
        *regions,
        "도핑:",
        *(f"  {d.region}: {d.species} {d.profile} {d.conc:.4g} cm^-3, {box_text((d.x, d.y, d.z))}" for d in structure.doping),
        f"소자: {device.kind} {device.channel}채널, gate {device.gate}, source {device.source}, drain {device.drain}, "
        f"body {device.body or '없음'}",
        f"  L = {format_length(geometry.L)}, t_ox = {_length_nm(geometry.t_ox)}, W_eff = {format_length(geometry.W)}",
        *mesh,
        "메셔: gmsh",
        "영역 노드: " + ", ".join(f"{name} {n}개" for name, n in counts.items()),
        f"3D 노드: {total}개",
        "계면: " + ", ".join(f"{name}({semi}\u2013{insulator})" for name, semi, insulator in interfaces(structure)),
        "전극:",
        *(
            f"  {c.name}: {c.type}, 면 {len(faces)}개: " + "; ".join(face_text(f) for f in faces)
            for c in structure.contacts
            for faces in [contact_faces(c)]
        ),
    ]


def _summary_2d(structure: Structure) -> list[str]:
    """2D·3D MOSFET 요약. 3D는 x·y 단면 줄에 z 메쉬·메셔·3D 노드 수를 더하고 W는 z 폭이다.

    3D 상자 모드는 ``_summary_box``다. 원통은 첫 줄에 좌표를, 수직 gate 셀(x_j 없음)은 body 없음과(원통이면) W_eff를,
    절연체-절연체 계면과 고정 전하 상자는 있을 때만 보인다(직교·수평 gate·전하 없는 구조의 출력은 그대로).
    """
    if structure.box3d:
        return _summary_box(structure)
    device = structure.device
    geometry = mosfet_geometry(structure)
    nodes = axis_nodes(structure)
    stats = _semiconductor_stats(structure)
    mesh = []
    for axis, found in stats.items():
        mesh.append(
            f"메쉬 {axis}: 선 {len(getattr(structure.mesh, axis))}개, 노드 {len(nodes[axis])}개, "
            f"최소 간격 {found.min_spacing * 1e7:.4g} nm, 최대 이웃비 {found.max_ratio:.4g}"
        )
    cylindrical = structure.coordinates == "cylindrical"
    vertical = geometry.x_j is None
    width = f"{geometry.W:g} cm"
    if structure.dimension == 3:
        layers = structure.z.n_layers
        width = format_length(structure.z.width)
        mesh.append(f"메쉬 z: 폭 {width}, 층 {layers}, 노드 {layers + 1}개")
    if structure.dimension == 3 or structure.mesh.mesher == "gmsh":
        mesh.append("메셔: gmsh")
    if structure.dimension == 3:
        mesh.append(f"3D 노드: {stats['x'].n_nodes * stats['y'].n_nodes * (layers + 1)}개")
    width_text = f"W_eff = 2π·r = {format_length(geometry.W)}" if cylindrical else f"W = {width}"
    lines = word_lines(structure) if geometry.cell else []
    charges = []
    if structure.charges:
        totals, unit = charge_totals(structure), "C" if cylindrical else "C/cm"
        charges = [
            "고정 전하:",
            *(
                f"  {c.region}: {c.conc:.4g} cm^-3, x {_span(c.x)}, y {_span(c.y)}, 총 {totals[f'charges.{i}']:.4g} {unit}"
                for i, c in enumerate(structure.charges)
            ),
        ]
    return [
        *(["좌표: 원통(축 x = 0, x = r, y = z)"] if cylindrical else []),
        "영역:",
        *(f"  {r.name}: 재료 {r.material}, x {_span(r.x)}, y {_span(r.y)}" for r in structure.regions),
        "도핑:",
        *(f"  {d.region}: {d.species} {d.profile} {d.conc:.4g} cm^-3, x {_span(d.x)}, y {_span(d.y)}" for d in structure.doping),
        *charges,
        f"소자: {device.kind} {device.channel}채널, gate {device.gate}, source {device.source}, drain {device.drain}, "
        f"body {device.body or ('없음' if vertical else '-')}",
        f"  L = {format_length(geometry.L)}, t_ox = {_length_nm(geometry.t_ox)}, {width_text}",
        *([f"  셀: {geometry.cell} (WL {len(lines)}개: {', '.join(lines)})"] if geometry.cell else []),
        *mesh,
        "계면: "
        + ", ".join(
            f"{name}({a}\u2013{b})" for name, a, b in (*interfaces(structure), *insulator_interfaces(structure))
        ),
        "전극:",
        *(f"  {c.name}: {c.type}, {_position('x', c.x)}, {_position('y', c.y)}" for c in structure.contacts),
    ]


def _summary(structure: Structure) -> str:
    lines = [
        f"{structure.name}: 구조 검사 통과",
        f"차원: {structure.dimension}D",
        f"온도: {structure.temperature:g} K",
    ]
    if structure.dimension in (2, 3):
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


def _child_line(child: BatchChild) -> str:
    """목록 검사의 자식 한 줄(E-14). MOSFET: 레이블, L, drain 바이어스, Si 노드 x×y(3D 상자 모드는 x×y×z), 요청 점 수.
    다이오드(1D): 레이블, 스윕 전극, 1D 노드 수, 요청 점 수."""
    structure = child.structure
    entry = structure.solve[0]
    if entry.sequence is not None:
        points = f"sequence op {len(entry.sequence.ops)}개"
    elif entry.read is not None:
        points = f"읽기 {len(entry.read.cells)}셀"
    else:
        points = f"{_requested_points(entry)}점"
    if batch.is_mosfet(child):
        drain = structure.device.drain
        if entry.sweep is not None and entry.sweep.contact == drain:
            bias = "drain 스윕"
        else:
            bias = f"drain {(entry.bias or {}).get(drain, 0.0):g} V"
        stats = _semiconductor_stats(structure)
        return (f"  {child.label}: L = {format_length(mosfet_geometry(structure).L)}, {bias}, "
                f"Si 노드 {' × '.join(str(s.n_nodes) for s in stats.values())}, {points}")
    nodes = line_nodes([(line.at, line.spacing) for line in structure.mesh.x])
    return f"  {child.label}: 스윕 전극 {entry.sweep.contact}, 1D 노드 {len(nodes)}, {points}"


def _load_batch(path: str) -> BatchSpec | None:
    """목록 파일을 검사한다. 거부하면 줄마다 stderr에 쓰고 None."""
    try:
        return load_batch(path)
    except StructureError as e:
        for issue in e.issues:
            print(f"{e.source}: {issue.loc}: {issue.message}", file=sys.stderr)
        return None


def _check(args: argparse.Namespace) -> int:
    if is_batch_file(args.structure):
        spec = _load_batch(args.structure)
        if spec is None:
            return EXIT_INPUT
        print(f"{spec.name}: 목록 검사 통과, 자식 {len(spec.children)}개")
        for child in spec.children:
            print(_child_line(child))
        for entry in spec.compare:
            print(f"  compare: {entry.model} off {entry.off} on {entry.on}")
        for pair in spec.width_compare:
            print(f"  width_compare: 3d {pair.three_d} 2d {pair.two_d}")
        if spec.nano is not None:
            if spec.nano.long is not None:
                print(f"  nano.long: off {spec.nano.long[0]} dg {spec.nano.long[1]}")
            for lin, sat in spec.nano.short:
                print(f"  nano.short: lin {lin} sat {sat}")
        if spec.trap is not None:
            for reference, charged in spec.trap.pairs:
                print(f"  trap: reference {reference} charged {charged}")
            if spec.trap.planar_limit:
                print("  trap.planar_limit: true")
        if spec.interference is not None:
            for reference, charged in spec.interference.pairs:
                print(f"  interference: reference {reference} charged {charged}")
            if spec.interference.single is not None:
                print(f"  interference.single: {spec.interference.single}")
            for a, b in spec.interference.mirror:
                print(f"  interference.mirror: {a} {b}")
            for label in spec.interference.symmetric:
                print(f"  interference.symmetric: {label}")
        if spec.pattern is not None:
            states = ", ".join(f"{s:g}" for s in spec.pattern.states)
            line = f"  pattern: 상태 {len(spec.pattern.states)}({states}), 읽기 자식 {len(spec.children)}"
            print(line + (", judge" if spec.pattern.judge else ""))
        if spec.read_check is not None:
            print(f"  read_check: 스윕 대조 {len(spec.read_check.sweep)}, 차례 대조 {len(spec.read_check.order)}")
        return EXIT_OK
    structure = _load(args.structure)
    if structure is None:
        return EXIT_INPUT
    print(_summary(structure))
    return EXIT_OK


def _card_line(card: Card) -> str:
    value = "-" if card.value is None else f"{card.value:.3e}"
    label = "경고" if card.passed is False and card.severity == "warning" else CARD_LABEL[card.passed]
    limit = "-" if card.limit is None else f"{card.limit:.3e}"  # 진단 카드(S5-4)는 허용치가 없다
    line = f"{card.id}  {label}  값 {value}  허용 {limit} {card.unit}  {card.title}"
    reason = card.details.get("reason")
    return f"{line}  ({reason})" if reason else line


def _run(args: argparse.Namespace) -> int:
    structure = _load(args.structure)
    if structure is None:
        return EXIT_INPUT
    if args.mesh_check and not (structure.dimension == 2 and structure.device is not None and structure.device.kind == "mosfet"):
        print("sim run: --mesh-check는 dimension 2 MOSFET에만 쓴다", file=sys.stderr)
        return EXIT_USAGE
    if args.mesh_check and structure.coordinates == "cylindrical":
        print("sim run: --mesh-check는 원통 좌표 구조에 쓰지 않는다(직교 2D MOSFET에만)", file=sys.stderr)
        return EXIT_USAGE
    out_dir = Path(args.out) / structure.name
    try:
        source_text = Path(args.structure).read_text(encoding="utf-8")
        try:
            meta, cards, report = pipeline.run_one(
                structure, out_dir, source_text=source_text, mesh_check=args.mesh_check, threads=args.threads
            )
        except OutputDirExistsError as e:
            print(f"sim run: {e}", file=sys.stderr)
            return EXIT_INPUT
    except Exception as e:
        print(f"sim run: 내부 오류: {type(e).__name__}: {e}", file=sys.stderr)
        traceback.print_exc()
        return EXIT_INTERNAL

    print(f"{structure.name}: 실행 {meta['status']} -> {out_dir}")
    for sweep in meta["sweeps"]:
        reason = pipeline.failure_reason(sweep)
        if "read" in sweep:  # 읽기 항목(format.md "셀 읽기(read)"): 셀 결과 수와 평가점 수
            results = sweep["read"]["results"]
            n_ok = sum(1 for r in results if r["status"] == "ok")
            n_points = sum(r["n_points"] for r in results)
            line = (f"읽기 {sweep['name']}: {sweep['status']}, 셀 {n_ok}/{len(sweep['read']['cells'])}"
                    f"(평가 {n_points}점)")
            if "at" in sweep["read"]:  # V_read 전류: 닿은 (셀, V_read) 수 / 셀 수 × V_read 수
                n_at = sum(1 for r in results for a in r["at"] if a["status"] == "ok")
                line += f", V_read {n_at}/{len(results) * len(sweep['read']['at'])}"
        elif "sequence" in sweep:  # 동작 시퀀스 항목: op 수와 읽은 체크포인트 수
            line = f"시퀀스 {sweep['name']}: {sweep['status']}, {_sequence_counts(sweep)}(평가 {sweep['n_converged']}점)"
        else:
            line = f"스윕 {sweep['name']}: {sweep['status']}, {sweep['n_converged']}/{sweep['n_requested']}점"
        print(f"{line}  ({reason})" if reason else line)
    for card in cards:
        print(_card_line(card))
    print(f"리포트: {report}")
    mesh_half_failed = args.mesh_check and all(child["label"] != MESH_HALF for child in meta["children"])
    return pipeline.exit_code(meta["status"], cards, mesh_half_failed)


def _sequence_counts(sweep: dict) -> str:
    """동작 시퀀스 항목의 `op <op 수>개, 읽기 <ok 체크포인트>/<체크포인트 수>`(아직 읽지 않은 체크포인트는 result가 null)."""
    sequence = sweep["sequence"]
    n_ok = sum(1 for c in sequence["checkpoints"] if (c["result"] or {}).get("status") == "ok")
    return f"op {len(sequence['ops'])}개, 읽기 {n_ok}/{len(sequence['checkpoints'])}"


def _sweep_points(sweep: dict) -> str:
    """스윕은 `<수렴>/<요청>점`, 읽기 항목(n_requested null)은 `읽기 <ok 셀>/<셀 수>셀, <저장 점>점`,
    동작 시퀀스 항목(n_requested null)은 `시퀀스 op <op 수>개, 읽기 <ok>/<체크포인트 수>, <저장 점>점`."""
    if "sequence" in sweep:
        return f"시퀀스 {_sequence_counts(sweep)}, {sweep['n_converged']}점"
    if sweep["n_requested"] is None:
        read = sweep["read"]
        n_ok = sum(1 for r in read["results"] if r["status"] == "ok")
        return f"읽기 {n_ok}/{len(read['cells'])}셀, {sweep['n_converged']}점"
    return f"{sweep['n_converged']}/{sweep['n_requested']}점"


def _batch_child_line(batch_dir: Path, child: dict) -> str:
    """배치 자식 한 줄: 레이블, 상태, 수렴 점(읽기 항목은 셀 수와 저장 점), 까닭(있으면). run.json을 못 읽으면 수렴 점은 -다."""
    try:
        sweeps = json.loads((batch_dir / child["path"] / "run.json").read_text(encoding="utf-8"))["sweeps"]
        points = ", ".join(_sweep_points(s) for s in sweeps)
    except (OSError, ValueError, KeyError, TypeError):
        points = "-"
    line = f"  {child['label']}: {child['status']}, {points}"
    half = child["mesh_half"]
    if half is not None:
        line += f", mesh-half {half['status']}" + (f"({half['reason']})" if half["reason"] else "")
    return f"{line}  ({child['reason']})" if child["reason"] else line


def _batch(args: argparse.Namespace) -> int:
    spec = _load_batch(args.list)
    if spec is None:
        return EXIT_INPUT
    if args.mesh_check and not batch.mesh_targets(spec.children):
        print("sim batch: --mesh-check는 dimension 2 MOSFET 자식이 있는 목록에만 쓴다", file=sys.stderr)
        return EXIT_USAGE
    start = time.monotonic()
    try:
        try:
            result = batch.run_batch(
                spec.children, Path(args.out), name=spec.name, jobs=args.jobs, threads=args.threads,
                mesh_check=args.mesh_check, source_text=spec.source_text,
                compare=spec.compare, reference=spec.reference, diagnostic=spec.diagnostic,
                width_compare=spec.width_compare, nano=spec.nano, trap=spec.trap,
                interference=spec.interference, pattern=spec.pattern, read_check=spec.read_check,
            )
        except OutputDirExistsError as e:
            print(f"sim batch: {e}", file=sys.stderr)
            return EXIT_INPUT
    except Exception as e:
        print(f"sim batch: 내부 오류: {type(e).__name__}: {e}", file=sys.stderr)
        traceback.print_exc()
        return EXIT_INTERNAL

    meta = result.meta
    print(f"{spec.name}: 배치 {meta['status']} -> {result.dir}")
    for child in meta["children"]:
        print(_batch_child_line(result.dir, child))
    for card in result.cards:
        print(_card_line(card))
    for problem in meta.get("diagnostics", []):
        print(f"sim batch: {problem}", file=sys.stderr)
    print(f"배치 리포트: {result.report if result.report is not None else '없음'}")
    parallel = meta["parallel"]
    print(f"벽시계 {time.monotonic() - start:.1f} s, jobs {parallel['jobs']}, threads {parallel['threads']}")
    return result.exit_code


def _tool(args: argparse.Namespace) -> int:
    """``tool``: stdout은 JSON 한 줄(``--list``는 schema.json 바이트)뿐이고 진행·경고·cache hit은 stderr다(노트 tools.md)."""
    from opentcad import tools  # 지연 import: 다른 하위 명령은 도구 모듈을 부르지 않는다
    from opentcad.tools.evaluate import dumps, envelope

    if args.list:
        if args.name is not None or args.json is not None:
            args.tool_parser.error("--list는 도구 이름·--json과 함께 쓰지 않는다")
        # 체크아웃의 autocrlf와 무관하게 커밋된 LF 바이트를 낸다(tools --check와 같은 정규화)
        sys.stdout.buffer.write((Path(tools.__file__).parent / "schema.json").read_bytes().replace(b"\r\n", b"\n"))
        sys.stdout.buffer.flush()
        return EXIT_OK
    if args.name is None or args.json is None:
        args.tool_parser.error("도구 이름과 --json이 모두 필요하다(--list는 이름 없이)")
    try:
        text = sys.stdin.buffer.read().decode("utf-8") if args.json == "-" else args.json
        payload = json.loads(text)
        if not isinstance(payload, dict):
            raise ValueError("최상위가 object가 아니다")
    except (ValueError, RecursionError) as exc:  # UnicodeDecodeError·JSONDecodeError는 ValueError
        env = envelope(args.name, "invalid_input", errors=[{"field": None, "code": "bad_json", "reason": f"--json이 JSON object가 아니다: {exc}"}])
    else:
        try:
            with contextlib.redirect_stdout(sys.stderr):
                env = tools.call(args.name, payload, out=args.out, jobs=args.jobs)
        except Exception as exc:
            traceback.print_exc()
            env = envelope(args.name, "error", errors=[{"field": None, "code": "internal", "reason": f"{type(exc).__name__}: {exc}"}])
    sys.stdout.buffer.write(dumps(env))
    sys.stdout.buffer.flush()
    return env["exit_code"]


def _tool_names() -> list[str]:
    from opentcad.tools import TOOLS

    return list(TOOLS)


def _jobs(text: str) -> int:
    """``--jobs`` 값: 1 이상 정수만 받는다(E-1)."""
    try:
        value = int(text)
    except ValueError:
        value = 0
    if value < 1:
        raise argparse.ArgumentTypeError("--jobs는 1 이상 정수다")
    return value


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
    check = sub.add_parser("check", help="구조 파일 또는 목록 파일을 검사만 한다")
    check.add_argument("structure", help="구조 YAML 파일 또는 목록 파일(최상위에 batch_version)")
    check.set_defaults(handler=_check)
    batch_cmd = sub.add_parser("batch", help="목록 파일의 자식(구조 파일 × solve)을 프로세스 풀로 풀고 배치 검증·리포트까지 만든다")
    batch_cmd.add_argument("list", help="목록 파일(batch_version, name, children)")
    batch_cmd.add_argument("--out", default="runs", help="결과를 쓸 폴더(기본 runs). 결과는 <폴더>/<목록 name>에 쓴다")
    batch_cmd.add_argument("--jobs", type=_jobs, default=None, help="동시에 돌릴 자식 프로세스 수(1 이상, 기본은 작업 수와 코어 예산 중 작은 값)")
    batch_cmd.add_argument(
        "--threads", type=_threads, default=None, help="자식마다 DEVSIM 모델 평가 스레드 수(1–64, 기본은 돌고 있는 자식끼리 코어 예산을 나눠 띄울 때·끝날 때마다 다시 정하는 동적 배분, 자식마다 1–6)"
    )
    batch_cmd.add_argument(
        "--mesh-check", action="store_true", help="L이 가장 짧은 dimension 2 MOSFET 자식마다 메쉬 간격을 반으로 줄인 하위 실행을 더해 S4-3을 판정"
    )
    batch_cmd.set_defaults(handler=_batch)
    tool = sub.add_parser("tool", help="도구를 JSON 입력으로 부른다(에이전트·스크립트용)")
    tool.add_argument("name", nargs="?", choices=_tool_names(), help="도구 이름")
    tool.add_argument("--list", action="store_true", help="도구 정의(schema.json)를 stdout에 쓴다")
    tool.add_argument("--json", default=None, help="도구 입력 JSON object(-이면 stdin 전부)")
    tool.add_argument("--out", default="runs", help="캐시를 쓸 폴더(기본 runs). 캐시는 <폴더>/_tools")
    tool.add_argument("--jobs", type=_jobs, default=None, help="동시에 돌릴 자식 프로세스 수(1 이상, 기본은 자식 수)")
    tool.set_defaults(handler=_tool, tool_parser=tool)
    args = parser.parse_args(argv)
    return args.handler(args)


if __name__ == "__main__":
    raise SystemExit(main())
