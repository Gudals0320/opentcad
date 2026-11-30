"""배치 실행 API·프로세스 풀·``sim batch``·목록 ``sim check``(계획 할 일 14, E-6…E-8·E-14).

배치 스모크(tests/data/stage4/batch.yaml, 자식 4개)는 세션 fixture ``batch_smoke``(jobs 4, threads 1)가 한 번만 돌린다.
다른 설정·실패 주입이 필요한 시험은 ``run_batch``를 ``tmp_path``에 따로 돌린다. 명령 시험은 subprocess로 실제 종료 코드를 본다.

시험 예산(head 결정 2026-11-28): 배치 스모크에서 DEVSIM을 돌리는 시험((a)·(b)·(c)·(f) 재실행·(g)·(i)·(k)·(l))은 slow다
(`uv run pytest -m slow -n 0`). 기본 묶음에는 작은 L 배치 스모크(tests/data/stage4/tiny-batch.yaml, 자식 2개, 10 s 안)와
1D 모델 비교 스모크(tests/data/stage4b/tiny-compare.yaml, 자식 3개, 8 s 안)를 둔다(threads 1, jobs는 앞 것 2·뒤 것 3: 한 묶음에 띄워 프로세스 시작 비용을 한 번만 낸다).
목록 해석·형식·카드·리포트의 합성 자료 시험도 기본 묶음에 둔다.
"""

from __future__ import annotations

import dataclasses
import html
import json
import multiprocessing
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml
from _batch_synth import write_child_run

from opentcad import batch, pipeline
from opentcad.batch import run_batch
from opentcad.report import build_batch_report
from opentcad.results import load_batch_meta, write_comparison_extraction
from opentcad.structure import BatchChild, StructureError, load_batch, split_by_solve, validate_structure
from opentcad.structure.mesh import axis_nodes, bisect, snap
from opentcad.verify import Card, run_cards_compare, write_verify_compare
from opentcad.verify.cards_compare import DG_DIODE_RANGE, II_DIODE_RANGE

TESTS = Path(__file__).resolve().parent
STAGE4 = TESTS / "data" / "stage4"
SMOKE = STAGE4 / "batch.yaml"
TINY_BATCH = STAGE4 / "tiny-batch.yaml"
TINY = TESTS / "data" / "stage3" / "mosfet2d_tiny.yaml"
EXAMPLE = TESTS.parent / "examples" / "diode1d.yaml"
MOSFET3D = TESTS.parent / "examples" / "mosfet3d" / "mosfet3d.yaml"
LABELS = ["smoke-L0p50.idvg", "smoke-L0p50.idvg-sat", "smoke-L0p35.idvg", "smoke-L0p35.idvg-sat"]
SHORT = ["smoke-L0p35.idvg", "smoke-L0p35.idvg-sat"]
SRH = "[poisson, continuity, srh, mobility.constant]"
NO_DEVSIM = "import sys; from opentcad import cli; code = cli.main(['check', sys.argv[1]]); print('devsim' in sys.modules, code)"


def sim(args: list[str], cwd: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "opentcad.cli", *args], cwd=cwd, env={**os.environ, "PYTHONIOENCODING": "utf-8"},
        capture_output=True, encoding="utf-8", check=False, stdin=subprocess.DEVNULL,
    )


def check_without_devsim(path: Path, cwd: Path) -> subprocess.CompletedProcess:
    """``sim check``를 하위 프로세스에서 돌리고 마지막 줄에 devsim import 여부와 종료 코드를 찍는다."""
    return subprocess.run(
        [sys.executable, "-c", NO_DEVSIM, str(path)], cwd=cwd, env={**os.environ, "PYTHONIOENCODING": "utf-8"},
        capture_output=True, encoding="utf-8", check=False, stdin=subprocess.DEVNULL,
    )


def smoke_children(prefix: str = "") -> list[BatchChild]:
    return [child for child in load_batch(SMOKE).children if child.label.startswith(prefix)]


def failing_tiny_child() -> BatchChild:
    """tiny 구조에 반복 1회·재시도 없음을 더해 스윕이 반드시 실패하는 자식(원문을 시험 안에서 만든다)."""
    text = TINY.read_text(encoding="utf-8") + "\nsolver: {max_iterations: 1, max_retries: 0}\n"
    raw = yaml.safe_load(text)
    [child] = split_by_solve(validate_structure(raw, "tiny-fail"), raw, "tiny-fail")
    return child


def e4_files(run_dir: Path) -> list[str]:
    """E-4 바이트 불변 대상인 자식 파일(상대 경로, 정렬)."""
    found = [*run_dir.glob("*.iv.csv"), *run_dir.glob("fields/**/*.npz")]
    found += [run_dir / name for name in ("mesh.npz", "solver_log.csv", "extract.json") if (run_dir / name).is_file()]
    return sorted(p.relative_to(run_dir).as_posix() for p in found)


def report_header(batch_dir: Path) -> tuple[str, str]:
    """배치 report.html 머리의 (배치 상태, 자식 성공) 칸."""
    page = (batch_dir / "report.html").read_text(encoding="utf-8")
    status, ok = (re.search(rf"<b>([^<]*)</b><span>{label}</span>", page).group(1) for label in ("배치 상태", "자식 성공"))
    return html.unescape(status), html.unescape(ok)


def expected_header(meta: dict) -> tuple[str, str]:
    ok = sum(child["status"] == "ok" for child in meta["children"])
    return {"ok": "완료", "failed": "실패"}[meta["status"]], f"{ok} / {len(meta['children'])}"


def cards_of(run_dir: Path) -> dict[str, dict]:
    return {c["id"]: c for c in json.loads((run_dir / "verify.json").read_text(encoding="utf-8"))["cards"]}


# 작은 배치 스모크(기본 묶음) -----------------------------------------------------------------


def test_tiny_batch_runs_two_children_through_process_pool(tmp_path):
    spec = load_batch(TINY_BATCH)
    result = run_batch(spec.children, tmp_path, name=spec.name, jobs=2, threads=1, source_text=spec.source_text)
    assert result.exit_code == 0
    meta = load_batch_meta(result.dir)
    assert meta == result.meta and meta["status"] == "ok" and meta["parallel"]["jobs"] == 2
    assert (meta["parallel"]["threads"], meta["parallel"]["threads_policy"]) == (1, "fixed")  # threads를 줬으니 고정(B-20)
    assert [c["label"] for c in meta["children"]] == ["tiny-L0p50.idvg", "tiny-L0p35.idvg"]  # 목록 순서(LPT 시작 순서와 무관)
    for entry in meta["children"]:
        assert (entry["status"], entry["exit_code"], entry["reason"]) == ("ok", 0, None)
        assert (result.dir / entry["path"] / "run.json").is_file()
    for name in ("batch-extract.json", "verify.json", "report.html"):
        assert (result.dir / name).is_file(), name
    assert multiprocessing.active_children() == []  # 풀의 자식 프로세스가 남지 않는다


# 배치 메모리 예산(B-16) -------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("fits", "mesh_check", "cores", "requested", "jobs_mem", "chosen", "warns"),
    [
        (7, True, 12, None, 7, 6, False),
        (0, True, 12, None, 1, 1, False),
        (7, True, 4, None, 7, 4, False),
        (7, True, 12, 7, 7, 7, False),
        (7, True, 12, 64, 7, 64, True),
        (0, True, 12, 1, 1, 1, True),
        (7, False, 12, None, 7, 7, False),
    ],
)
def test_batch_memory_jobs(tmp_path, monkeypatch, capsys, fits, mesh_check, cores, requested, jobs_mem, chosen, warns):
    long, short = load_batch(TINY_BATCH).children
    children = [dataclasses.replace(long if i < 8 else short, label=f"mem-{i}.idvg") for i in range(10)]
    models = long.structure.physics.models
    assert batch.ELEMENT_MODEL not in models and long.structure.dimension == 2  # 2D, element 없는 식을 쓴다

    def estimate(n):  # 1D·2D 어림 식(element 없음)을 상수에서 다시 계산한다
        return batch.MEMORY_BASE_GIB + batch.MEMORY_PER_KNODE_GIB * n / 1000

    big, small = estimate(42_000), estimate(15_000)
    estimates = [big] * 2 + [small] * 10 if mesh_check else [small] * 8 + [big] * 2
    # 가용량: 큰 작업부터 fits개가 예약 4 GiB를 뺀 예산 안에 들고 다음 하나는 넘치게(반 개 여유) 만든다
    ordered = sorted(estimates, reverse=True)
    available = batch.MEMORY_RESERVE_GIB + sum(ordered[:fits]) + ordered[fits] / 2
    monkeypatch.setattr(batch, "available_memory_gib", lambda: available, raising=False)

    def nodes(structure, mesh):
        # 일반 배치에서는 큰 작업을 목록 뒤에 두어 내림차순으로 합산하는지 가린다.
        return 42_000 if mesh == "bisect" or (not mesh_check and structure is short.structure) else 15_000

    monkeypatch.setattr(batch, "_semiconductor_nodes", nodes, raising=False)
    monkeypatch.setattr(batch, "core_budget", lambda: cores)
    pool_jobs = []

    def fake_pool(tasks, jobs, threads):
        pool_jobs.append(jobs)
        for task in tasks:
            task.exitcode = 1  # 이 시험은 자식 계산 결과를 만들지 않는다

    monkeypatch.setattr(batch, "_run_pool", fake_pool)
    result = run_batch(children, tmp_path, name="memory", jobs=requested, threads=1, mesh_check=mesh_check)
    parallel = load_batch_meta(result.dir)["parallel"]
    assert pool_jobs == [chosen] and parallel["jobs"] == chosen
    assert parallel["memory_jobs"] == {
        "available_gib": available, "reserve_gib": 4.0, "task_estimates_gib": pytest.approx(estimates),
        "jobs_mem": jobs_mem, "cap": 6 if mesh_check else None, "chosen": chosen,
    }
    captured = capsys.readouterr()
    assert captured.err == ""
    lines = captured.out.splitlines()
    assert len(lines) == int(warns)
    if warns:
        assert lines[0].startswith("경고:") and f"jobs={requested}" in lines[0]


@pytest.mark.parametrize(("path", "mesh"), [(EXAMPLE, "base"), (TINY_BATCH, "base"), (TINY_BATCH, "bisect")])
def test_batch_memory_nodes_match_semiconductor_mesh(path, mesh, tmp_path):
    listing = diode_list(tmp_path) if path == EXAMPLE else path
    structure = load_batch(listing).children[0].structure
    silicon = next(region for region in structure.regions if region.material == "Si")
    count = 1
    for axis in ("x", "y")[:structure.dimension]:
        nodes = axis_nodes([(line.at, line.spacing) for line in getattr(structure.mesh, axis)])
        if mesh == "bisect":
            nodes = bisect(nodes)
        lo, hi = (snap(value, nodes, 1e-12) for value in getattr(silicon, axis))
        count *= sum(lo <= node <= hi for node in nodes)
    assert batch._semiconductor_nodes(structure, mesh) == count


def test_mesh_check_targets_only_two_dimensional_mosfets(tmp_path):
    # 3D 자식은 mesh-check 대상이 아니다: 3D만 있으면 API는 ValueError, 명령은 종료 2다.
    shutil.copy(MOSFET3D, tmp_path / "mosfet3d.yaml")
    listing = tmp_path / "three-d.yaml"
    listing.write_text("batch_version: 1\nname: three-d\nchildren:\n  - mosfet3d.yaml\n", encoding="utf-8")
    three_d = load_batch(listing).children
    assert {child.structure.dimension for child in three_d} == {3}
    assert batch.mesh_targets(three_d) == []
    two_d = load_batch(TINY_BATCH).children
    assert batch.mesh_targets([*three_d, *two_d]) == batch.mesh_targets(two_d) != []
    with pytest.raises(ValueError, match="dimension 2 MOSFET"):
        run_batch(three_d, tmp_path, name="three-d", mesh_check=True)
    assert not (tmp_path / "three-d").exists()
    done = sim(["batch", str(listing), "--mesh-check", "--out", str(tmp_path / "runs")], tmp_path)
    assert done.returncode == 2 and "dimension 2 MOSFET" in done.stderr
    assert not (tmp_path / "runs").exists()


# (a) 배치 스모크 ----------------------------------------------------------------------------


@pytest.mark.slow  # 배치 스모크 DEVSIM 시험(head 결정 2026-11-28, 시험 예산)
def test_batch_smoke_four_children_ok_in_e7_layout(batch_smoke):
    assert batch_smoke.exit_code == 0
    d = batch_smoke.path
    meta = load_batch_meta(d)
    assert meta["status"] == "ok" and meta["mesh_check"] is False and meta["parallel"]["jobs"] == 4
    assert [c["label"] for c in meta["children"]] == LABELS  # 목록 순서
    for child in meta["children"]:
        assert (child["status"], child["exit_code"], child["reason"], child["mesh_half"]) == ("ok", 0, None, None)
    assert sorted(p.name for p in d.iterdir()) == sorted(
        ["input.yaml", "batch.json", "batch-extract.json", "verify.json", "report.html", *LABELS])
    assert (d / "input.yaml").read_text(encoding="utf-8") == SMOKE.read_text(encoding="utf-8")
    for label in LABELS:
        run_dir = d / label
        for name in ("input.yaml", "run.json", "extract.json", "verify.json", "report.html"):
            assert (run_dir / name).is_file(), f"{label}/{name}"
        run = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
        # 자식 폴더는 보통 실행 그대로다(배치 정보 없음, role primary, 하위 실행 없음)
        assert run["name"] == label and run["role"] == "primary" and run["children"] == []
        assert (run["parallel"]["threads"], run["parallel"]["jobs"]) == (1, 4)
    extract = json.loads((d / "batch-extract.json").read_text(encoding="utf-8"))
    assert [row["L"] for row in extract["table"]] == pytest.approx([0.5e-4, 0.35e-4])
    cards = cards_of(d)
    assert list(cards) == ["S4-1", "S4-2", "S4-3"]
    for card in cards.values():  # L 집합(2 µm 기준 없음)·--mesh-check 없음으로 해당 없음, 까닭이 있다
        assert card["passed"] is None and card["details"]["reason"]
    assert report_header(d) == expected_header(meta) == ("완료", "4 / 4")


# (b) 스레드·동시 수 불변 -----------------------------------------------------------------------


@pytest.mark.slow  # head 결정 2026-11-28: slow 시험으로서 한도는 실측 × 1.5(약 75 s, 계획 M5 40.2 s)
def test_batch_result_bytes_do_not_depend_on_jobs_or_threads(request, tmp_path):
    spec = load_batch(SMOKE)
    result = run_batch(spec.children, tmp_path, name=spec.name, jobs=1, threads=4, source_text=spec.source_text)
    assert result.exit_code == 0
    # 공유 스모크는 이 배치 뒤에 얻는다: xdist에서 다른 워커의 build와 이 배치가 격쳐 돈다
    batch_smoke = request.getfixturevalue("batch_smoke")
    for label in LABELS:
        a, b = batch_smoke.path / label, result.dir / label
        files = e4_files(a)
        assert "mesh.npz" in files and "extract.json" in files and any(f.startswith("fields/") for f in files)
        assert e4_files(b) == files
        for rel in files:
            assert (a / rel).read_bytes() == (b / rel).read_bytes(), f"{label}/{rel}"
        pa, pb = (json.loads((p / "run.json").read_text(encoding="utf-8"))["parallel"] for p in (a, b))
        assert pa != pb and (pb["threads"], pb["jobs"]) == (4, 1)
    for name in ("batch-extract.json", "verify.json"):
        assert (batch_smoke.path / name).read_bytes() == (result.dir / name).read_bytes(), name


# (c) 실패 격리 -------------------------------------------------------------------------------


@pytest.mark.slow  # 배치 스모크 DEVSIM 시험(head 결정 2026-11-28, 시험 예산)
def test_failed_child_is_recorded_and_does_not_stop_others(tmp_path):
    short = smoke_children("smoke-L0p35.")
    failing = failing_tiny_child()
    result = run_batch([short[0], failing, short[1]], tmp_path, name="isolate", jobs=3, threads=1)
    assert result.exit_code == 3
    meta = load_batch_meta(result.dir)
    assert meta == result.meta and meta["status"] == "failed"
    by_label = {c["label"]: c for c in meta["children"]}
    failed = by_label[failing.label]
    assert failed["status"] == "failed" and failed["exit_code"] == 3
    assert failed["reason"].startswith("run status failed: ")
    assert (result.dir / f"{failing.label}.error.txt").read_text(encoding="utf-8").strip() == failed["reason"]
    for child in short:
        assert by_label[child.label]["status"] == "ok"
        assert (result.dir / child.label / "report.html").is_file()
    # 스윕 실패 자식도 `sim run`처럼 run.json·리포트를 남긴다
    assert (result.dir / failing.label / "run.json").is_file() and (result.dir / failing.label / "report.html").is_file()
    page = (result.dir / "report.html").read_text(encoding="utf-8")
    assert html.escape(failed["reason"], quote=True) in page
    assert report_header(result.dir) == expected_header(meta) == ("실패", "2 / 3")


# (d) 목록 sim check --------------------------------------------------------------------------


def test_check_batch_list_one_line_per_child_without_devsim(tmp_path):
    result = check_without_devsim(SMOKE, tmp_path)
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    assert lines[-1] == "False 0"
    assert lines[0] == "smoke-L: 목록 검사 통과, 자식 4개"
    child_lines = [line for line in lines if line.startswith("  ")]
    assert [line.split(":")[0].strip() for line in child_lines] == LABELS
    assert "  smoke-L0p35.idvg-sat: L = 0.35 um, drain 1.5 V, Si 노드 28 × 31, 26점" in child_lines
    assert "  smoke-L0p50.idvg: L = 0.5 um, drain 0.05 V, Si 노드 31 × 31, 26점" in child_lines


def test_check_batch_list_rejects_with_location(tmp_path):
    bad = tmp_path / "bad.yaml"
    bad.write_text("batch_version: 1\nname: bad\nchildren:\n  - missing.yaml\n", encoding="utf-8")
    result = sim(["check", str(bad)], tmp_path)
    assert result.returncode == 1 and result.stdout == ""
    assert f"{bad}: children.0: missing.yaml: " in result.stderr


# (e) 사용법 오류 ------------------------------------------------------------------------------


def diode_list(tmp_path: Path) -> Path:
    shutil.copy(EXAMPLE, tmp_path / "diode1d.yaml")
    path = tmp_path / "diode-batch.yaml"
    path.write_text("batch_version: 1\nname: diode-batch\nchildren:\n  - diode1d.yaml\n", encoding="utf-8")
    return path


@pytest.mark.parametrize("extra", [["--jobs", "0"], ["--threads", "0"], ["--threads", "65"]])
def test_batch_parallel_range_is_usage_error(tmp_path, extra):
    result = sim(["batch", str(SMOKE), "--out", str(tmp_path / "out"), *extra], tmp_path)
    assert result.returncode == 2
    assert not (tmp_path / "out").exists()


def test_batch_mesh_check_without_mosfet_child_is_usage_error(tmp_path):
    result = sim(["batch", str(diode_list(tmp_path)), "--mesh-check", "--out", str(tmp_path / "out")], tmp_path)
    assert result.returncode == 2 and "--mesh-check" in result.stderr
    assert not (tmp_path / "out").exists()


# (f) 출력 폴더 규칙 ---------------------------------------------------------------------------


def test_batch_refuses_folder_with_foreign_files(tmp_path):
    batch_dir = tmp_path / "out" / "smoke-L"
    batch_dir.mkdir(parents=True)
    (batch_dir / "notes.txt").write_text("남의 파일\n", encoding="utf-8")
    result = sim(["batch", str(SMOKE), "--out", str(tmp_path / "out")], tmp_path)
    assert result.returncode == 1 and "덮어쓰지 않는다" in result.stderr
    assert [p.name for p in batch_dir.iterdir()] == ["notes.txt"]


@pytest.mark.slow  # 배치 DEVSIM 시험(head 결정 2026-11-28, 시험 예산)
def test_batch_rerun_replaces_previous_batch_folder(tmp_path):
    shutil.copy(TINY, tmp_path / "tiny.yaml")
    listing = tmp_path / "rerun.yaml"
    listing.write_text("batch_version: 1\nname: rerun\nchildren:\n  - tiny.yaml\n", encoding="utf-8")
    label = "mosfet-2d-tiny.idvg"
    batch_dir = tmp_path / "out" / "rerun"
    # 예전 배치 결과(batch.json kind 일치)와 그 실패 자식의 오류 파일·폴더
    (batch_dir / "old-child").mkdir(parents=True)
    (batch_dir / "old-child" / "run.json").write_text("{}\n", encoding="utf-8")
    (batch_dir / "old-child.error.txt").write_text("run status failed: idvg: min_step\n", encoding="utf-8")
    (batch_dir / "batch.json").write_text(json.dumps(
        {"schema_version": 1, "kind": "opentcad.batch", "name": "rerun", "status": "failed", "children": []}), encoding="utf-8")

    result = sim(["batch", str(listing), "--out", str(tmp_path / "out"), "--jobs", "1", "--threads", "1"], tmp_path)
    assert result.returncode not in (1, 3, 5), result.stderr
    meta = load_batch_meta(batch_dir)
    assert [c["label"] for c in meta["children"]] == [label] and meta["children"][0]["status"] == "ok"
    assert sorted(p.name for p in batch_dir.iterdir()) == sorted(
        ["input.yaml", "batch.json", "batch-extract.json", "verify.json", "report.html", label])


# (h) 예약 레이블과 API 경계 --------------------------------------------------------------------


def test_load_batch_rejects_reserved_label(tmp_path):
    text = TINY.read_text(encoding="utf-8").replace("name: mosfet-2d-tiny", "name: verify").replace("- name: idvg", "- name: json")
    (tmp_path / "reserved.yaml").write_text(text, encoding="utf-8")
    listing = tmp_path / "list.yaml"
    listing.write_text("batch_version: 1\nname: reserved\nchildren:\n  - reserved.yaml\n", encoding="utf-8")
    with pytest.raises(StructureError) as err:
        load_batch(listing)
    assert any(issue.loc == "children.0" and "verify.json" in issue.message for issue in err.value.issues)


def test_run_batch_rechecks_names_at_api_boundary(tmp_path):
    child = smoke_children()[0]
    cases = [
        ([child, child], "app", "children.1: 자식 이름이 겹친다"),
        ([dataclasses.replace(child, label="verify.json")], "app", "children.0: .*예약 이름"),
        ([dataclasses.replace(child, label="other.error.txt")], "app", "children.0: .*예약 이름"),
        ([child], "bad name", "^name: "),
        ([], "app", "children: 자식이 하나 이상"),
    ]
    for children, name, message in cases:
        with pytest.raises(ValueError, match=message):
            run_batch(children, tmp_path, name=name)
    diode = load_batch(diode_list(tmp_path)).children
    with pytest.raises(ValueError, match="mesh_check"):
        run_batch(diode, tmp_path / "out", name="diode-batch", mesh_check=True)
    for jobs, threads in ((0, 1), (1, 0), (1, 65)):
        with pytest.raises(ValueError):
            run_batch([child], tmp_path / "out", name="app", jobs=jobs, threads=threads)
    assert not (tmp_path / "out").exists() and not (tmp_path / "app").exists()


# (i) 기준 결과 없는 자식 ---------------------------------------------------------------------


@pytest.mark.slow  # 배치 스모크 DEVSIM 시험(head 결정 2026-11-28, 시험 예산)
def test_child_without_base_result_is_failed_and_others_finish(tmp_path):
    children = smoke_children()
    k = LABELS.index("smoke-L0p35.idvg")
    children[k] = dataclasses.replace(children[k], source_text="{")  # child_main 검증에서 run.json 없이 실패한다
    result = run_batch(children, tmp_path, name="no-base", mesh_check=True)
    assert result.exit_code == 3
    meta = load_batch_meta(result.dir)
    by_label = {c["label"]: c for c in meta["children"]}
    broken = by_label["smoke-L0p35.idvg"]
    assert broken["status"] == "failed" and broken["exit_code"] == 3 and broken["reason"]
    assert broken["reason"] == (result.dir / "smoke-L0p35.idvg.error.txt").read_text(encoding="utf-8").strip()
    assert not (result.dir / "smoke-L0p35.idvg" / "run.json").exists()
    assert broken["mesh_half"]["status"] == "failed" and broken["mesh_half"]["reason"]
    for label in LABELS:
        if label != "smoke-L0p35.idvg":
            assert by_label[label]["status"] == "ok" and (result.dir / label / "report.html").is_file()
    assert by_label["smoke-L0p35.idvg-sat"]["mesh_half"]["status"] == "ok"
    assert (result.dir / "report.html").is_file() and meta["status"] == "failed"


def test_collect_child_without_base_result_does_not_register_finished_half(tmp_path):
    label = "smoke-L0p35.idvg"
    child_dir = tmp_path / label
    child_dir.mkdir()
    # 완료된(합성) mesh-half 폴더, 기준 run.json은 없다
    write_child_run(child_dir / "mesh-half", "mesh-half", "mesh-half", {"L": 0.35e-4, "v_d": 0.05, "vth": 0.9})
    entry = {"label": label, "path": label, "structure": "smoke-L0p35", "solve": "idvg", "status": "pending",
             "exit_code": None, "reason": None, "mesh_half": {"path": f"{label}/mesh-half", "status": "pending", "reason": None}}
    got = batch.collect_child(tmp_path, entry, 1, 0)
    assert got["status"] == "failed" and got["exit_code"] == 3 and got["reason"] == "exit code 1"
    assert got["mesh_half"] == {"path": f"{label}/mesh-half", "status": "ok", "reason": "기준 실패로 등록 안 함"}
    assert not (child_dir / "run.json").exists()
    assert entry["mesh_half"]["status"] == "pending"  # 받은 항목은 고치지 않는다


# (l) 자식 리포트 오류 격리 --------------------------------------------------------------------


@pytest.mark.slow  # 배치 스모크 DEVSIM 시험(head 결정 2026-11-28, 시험 예산)
def test_child_report_error_is_isolated(tmp_path, monkeypatch):
    short = smoke_children("smoke-L0p35.")
    original = pipeline.verify_and_report

    def broken(out_dir):
        if Path(out_dir).name == short[0].label:
            raise RuntimeError("리포트 주입 오류")
        return original(out_dir)

    monkeypatch.setattr(pipeline, "verify_and_report", broken)  # 부모 프로세스에서 도는 단계라 닿는다
    result = run_batch(short, tmp_path, name="report-error", jobs=2, threads=1)
    assert result.exit_code == 5
    meta = load_batch_meta(result.dir)
    first, second = meta["children"]
    assert first["status"] == "ok" and first["report_error"] is True and first["exit_code"] == 5
    assert first["reason"] == "RuntimeError: 리포트 주입 오류"
    assert "report_error" not in second and second["exit_code"] == 0
    assert (result.dir / second["path"] / "verify.json").is_file() and (result.dir / second["path"] / "report.html").is_file()
    assert (result.dir / "report.html").is_file() and (result.dir / "verify.json").is_file()


# (k) 다이오드 배치 ----------------------------------------------------------------------------


@pytest.mark.slow  # 배치 DEVSIM 시험(head 결정 2026-11-28, 시험 예산)
def test_diode_batch_check_then_run(tmp_path):
    shutil.copy(EXAMPLE, tmp_path / "diode1d.yaml")
    text = EXAMPLE.read_text(encoding="utf-8")
    assert SRH in text and "name: pn-diode-1d\n" in text
    no_srh = text.replace(SRH, "[poisson, continuity, mobility.constant]").replace("name: pn-diode-1d\n", "name: pn-diode-nosrh\n")
    (tmp_path / "diode-nosrh.yaml").write_text(no_srh, encoding="utf-8")
    listing = tmp_path / "diodes.yaml"
    listing.write_text("batch_version: 1\nname: diodes\nchildren:\n  - diode1d.yaml\n  - diode-nosrh.yaml\n", encoding="utf-8")

    checked = check_without_devsim(listing, tmp_path)
    assert checked.returncode == 0, checked.stderr
    lines = checked.stdout.splitlines()
    assert lines[-1] == "False 0"
    child_lines = [line for line in lines if line.startswith("  ")]
    labels = ["pn-diode-1d.forward", "pn-diode-1d.reverse", "pn-diode-nosrh.forward", "pn-diode-nosrh.reverse"]
    assert [line.split(":")[0].strip() for line in child_lines] == labels
    for line in child_lines:
        assert re.fullmatch(r"  [\w.-]+: 스윕 전극 anode, 1D 노드 257, \d+점", line), line

    result = sim(["batch", str(listing), "--out", str(tmp_path / "out"), "--threads", "1"], tmp_path)
    d = tmp_path / "out" / "diodes"
    meta = load_batch_meta(d)
    assert [c["label"] for c in meta["children"]] == labels and meta["status"] == "ok"
    for label in labels:
        run_dir = d / label
        for name in ("run.json", "verify.json", "report.html"):
            assert (run_dir / name).is_file(), f"{label}/{name}"
        assert not (run_dir / "extract.json").exists()
        cards = cards_of(run_dir)
        assert list(cards) == [f"S1-{n}" for n in range(1, 9)]
        if label.startswith("pn-diode-1d."):
            assert (run_dir / "ref").is_dir() and (run_dir / "ref-fine").is_dir()
        else:  # srh가 없으면 참조 솔버를 돌리지 않는다(`sim run`과 같은 동작)
            assert not (run_dir / "ref").exists() and not (run_dir / "ref-fine").exists()
            assert all(cards[f"S1-{n}"]["passed"] is None for n in (1, 3, 4, 6, 7, 8))
    batch_cards = cards_of(d)
    assert list(batch_cards) == ["S4-1", "S4-2", "S4-3"]
    assert all(c["passed"] is None and "Q1" in c["details"]["reason"] for c in batch_cards.values())
    extract = json.loads((d / "batch-extract.json").read_text(encoding="utf-8"))
    assert extract["children"] == [] and extract["table"] == [] and extract["errors"]
    assert result.returncode == batch.exit_code(meta, [Card(**c) for c in batch_cards.values()]), result.stderr


# (j) 종료 코드 표 ----------------------------------------------------------------------------


def child(status="ok", exit_code=0, half=None, **extra) -> dict:
    return {"status": status, "exit_code": exit_code, "mesh_half": None if half is None else {"status": half}, **extra}


def card(passed, severity="error") -> Card:
    return Card("S4-x", "시험 카드", passed, None, 1.0, "", severity=severity)


@pytest.mark.parametrize(
    ("children", "passed", "expected"),
    [
        ([child(), child()], [True, None], 0),
        ([child(), child("failed", 3)], [True], 3),  # 기준 자식 실패
        ([child(half="ok"), child(half="failed")], [None, None], 4),  # 반분 실패는 카드가 해당 없음이어도 4
        ([child(), child()], [True, False], 4),  # 배치 카드 실패
        ([child(), child(exit_code=4)], [True], 4),  # 자식 카드 실패
        ([child(), child()], [card(False, "warning")], 0),  # 경고 카드는 넣지 않는다
        ([child("failed", 3), child(half="failed")], [False], 3),  # 3과 4가 겹치면 3
        ([child(exit_code=5, report_error=True), child("failed", 3)], [True], 5),  # 내부 오류가 가장 앞선다
    ],
)
def test_batch_exit_code_table(children, passed, expected):
    cards = [p if isinstance(p, Card) else card(p) for p in passed]
    assert batch.exit_code({"children": children}, cards) == expected


def test_batch_exit_code_diagnostics_is_internal_error():
    assert batch.exit_code({"children": [child()], "diagnostics": ["리포트 실패"]}, []) == 5


def test_batch_exit_code_and_status_ignore_diagnostic_children():
    """진단 자식(B-12 diagnostic)은 실패해도 종료 코드·batch.json status에 넣지 않는다. 진단이 아닌 자식 실패는 그대로 3이다."""
    diagnostic_failed = [child(), child("failed", 3, diagnostic=True)]
    assert batch.exit_code({"children": diagnostic_failed}, [card(True)]) == 0
    assert batch._status(diagnostic_failed) == "ok"
    assert batch.exit_code({"children": [child(), child(exit_code=4, diagnostic=True)]}, [card(True)]) == 0
    assert batch.exit_code({"children": [child(), child("failed", 3)]}, [card(True)]) == 3
    assert batch._status([child(), child("failed", 3)]) == "failed"
    assert batch.exit_code({"children": diagnostic_failed}, [card(False)]) == 4  # 카드 실패는 진단 자식과 상관없이 4
    assert batch._status([child(), child(half="failed")]) == "failed"  # 4a 상태 규칙은 그대로다


def test_diagnostics_children_records_status_last_converged_point_and_reason(tmp_path):
    ok = write_child_run(tmp_path / "ok", "ok", "primary", {"L": 0.5e-4, "v_d": 1.5, "vth": 0.9})
    failed = write_child_run(tmp_path / "failed", "failed", "primary", {"L": 0.5e-4, "v_d": 1.5, "vth": 0.9}, failed=True)
    children = [
        {"label": "plain", "path": "ok", "status": "ok", "reason": None},
        {"label": "d-ok", "path": ok.name, "status": "ok", "reason": None, "diagnostic": True},
        {"label": "d-failed", "path": failed.name, "status": "failed", "reason": "수렴 실패(합성)", "diagnostic": True},
    ]
    rows = batch.diagnostics_children(tmp_path, children)
    assert [row["label"] for row in rows] == ["d-ok", "d-failed"]
    assert rows[0]["status"] == "ok" and rows[0]["reason"] is None
    assert rows[1]["status"] == "failed" and rows[1]["reason"] == "수렴 실패(합성)"
    assert rows[1]["last_converged_bias"] == 0.0 and rows[1]["n_converged"] == 1 and rows[1]["n_requested"] > 1
    assert batch.diagnostics_children(tmp_path, children[:1]) == []


# (g) --mesh-check 스모크 ----------------------------------------------------------------------


@pytest.mark.slow  # 깨끗한 상태 47 s로 한도 45 s를 넘어 slow로 옮겼다(할 일 14 Acceptance, task-14-durations.txt)
def test_mesh_check_smoke_registers_halves_for_shortest_l(tmp_path):
    spec = load_batch(SMOKE)
    result = run_batch(spec.children, tmp_path, name=spec.name, jobs=6, threads=1, mesh_check=True,
                       source_text=spec.source_text)
    assert result.exit_code == 0
    meta = load_batch_meta(result.dir)
    assert meta["mesh_check"] is True and meta["status"] == "ok"
    for entry in meta["children"]:
        run_dir = result.dir / entry["path"]
        registered = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))["children"]
        if entry["label"] in SHORT:
            assert entry["mesh_half"] == {"path": f"{entry['label']}/mesh-half", "status": "ok", "reason": None}
            assert (run_dir / "mesh-half" / "run.json").is_file()
            assert registered == [{"label": "mesh-half", "path": "mesh-half", "role": "mesh-half"}]
            assert cards_of(run_dir)["S3-5"]["passed"] is None  # 0.35 µm lin은 P1, 1.5 V는 P5
        else:
            assert entry["mesh_half"] is None and registered == [] and not (run_dir / "mesh-half").exists()
    s43 = cards_of(result.dir)["S4-3"]
    assert s43["passed"] is None and "L = 2 µm" in s43["details"]["reason"]


# 모델 비교 배치(B-12·B-14) -------------------------------------------------------------------------

EXAMPLES = TESTS.parent / "examples" / "models"
BASELINE = TESTS / "data" / "stage4b_baseline"
BGN = "bandgap_narrowing.slotboom"


def tiny_compare_list(root: Path) -> Path:
    """tiny-compare.yaml과 그 자식 구조의 사본을 root에 만든다. 스윕 간격만 0.05 V에서 0.1 V로 키워 점 수를 줄인다(S4-5 판정 점 0.5 V는 격자 위에 있다)."""
    root.mkdir(parents=True)
    listing = TESTS / "data" / "stage4b" / "tiny-compare.yaml"
    text = listing.read_text(encoding="utf-8").replace("../../../examples/models/", "")
    for name in re.findall(r"^\s+- (\S+\.yaml)$", text, re.M):
        source = (EXAMPLES / name).read_text(encoding="utf-8")
        assert "step: 0.05 V" in source, name
        (root / name).write_text(source.replace("step: 0.05 V", "step: 0.1 V"), encoding="utf-8")
    (root / listing.name).write_text(text, encoding="utf-8")
    return root / listing.name


def test_tiny_compare_batch_runs_model_cards_without_reference(tmp_path):
    spec = load_batch(tiny_compare_list(tmp_path / "lists"))
    result = run_batch(spec.children, tmp_path, name=spec.name, jobs=3, threads=1, source_text=spec.source_text,
                       compare=spec.compare, reference=spec.reference)
    assert result.exit_code == 0, result.cards
    cards = cards_of(result.dir)
    assert list(cards) == ["S4-4", f"S4-5:{BGN}", "S4-5:statistics.fermi_dirac"]
    assert cards["S4-4"]["passed"] is None and "reference" in cards["S4-4"]["details"]["reason"]
    for card in list(cards.values())[1:]:
        assert card["passed"] is True and card["value"] is not None, card


def compare_list(root: Path) -> Path:
    """tmp 목록 폴더에 diode-n20 끔·밴드갭 축소 켬 구조, 고정본 사본, 비교 목록(reference 상대 경로)을 만든다."""
    root.mkdir()
    off = (EXAMPLES / "diode-n20-off.yaml").read_text(encoding="utf-8")
    assert SRH in off
    (root / "diode-n20-off.yaml").write_text(off, encoding="utf-8")
    on = off.replace(SRH, SRH[:-1] + f", {BGN}]").replace("name: diode-n20-off\n", "name: diode-n20-bgn\n")
    (root / "diode-n20-bgn.yaml").write_text(on, encoding="utf-8")
    shutil.copytree(BASELINE / "diode-n20-off.forward", root / "ref" / "diode-n20-off.forward")
    listing = root / "compare.yaml"
    listing.write_text(
        "batch_version: 1\nname: models-compare\nchildren:\n  - diode-n20-off.yaml\n  - diode-n20-bgn.yaml\n"
        f"compare:\n  - {{model: {BGN}, \"off\": diode-n20-off.forward, \"on\": diode-n20-bgn.forward}}\n"  # off·on은 YAML 1.1 불리언이라 따옴표
        "reference:\n  diode-n20-off.forward: ref/diode-n20-off.forward\n", encoding="utf-8")
    return listing


@pytest.fixture(scope="module")
def compare_run(tmp_path_factory):
    """비교 목록 배치를 한 번만 돌린다(1D 다이오드 자식 둘, jobs 2·threads 1). (그 루트 폴더, BatchResult)."""
    root = tmp_path_factory.mktemp("compare")
    listing = compare_list(root / "lists")
    elsewhere = root / "elsewhere"
    elsewhere.mkdir()
    with pytest.MonkeyPatch.context() as patch:
        patch.chdir(elsewhere)  # 목록 폴더 밖에서 읽고 돌린다(검토 r10 B2)
        spec = load_batch(listing)
        result = run_batch(spec.children, root / "out", name=spec.name, jobs=2, threads=1, source_text=spec.source_text,
                           compare=spec.compare, reference=spec.reference, diagnostic=spec.diagnostic)
    return root, result


@pytest.mark.slow  # 배치 DEVSIM 시험(위 모듈 머리 설명의 시험 예산): 1D 다이오드 자식 둘
def test_compare_batch_judges_s4_4_against_baseline_from_any_working_directory(compare_run):
    tmp_path, result = compare_run
    meta = load_batch_meta(result.dir)
    assert meta["status"] == "ok" and [c["label"] for c in meta["children"]] == ["diode-n20-off.forward", "diode-n20-bgn.forward"]
    assert meta["compare"] == [{"model": BGN, "off": "diode-n20-off.forward", "on": "diode-n20-bgn.forward", "invariant": False}]
    ref = meta["reference"]["diode-n20-off.forward"]
    assert ref["path"] == "ref/diode-n20-off.forward" and Path(ref["path_abs"]) == (tmp_path / "lists" / "ref" / "diode-n20-off.forward").resolve()
    assert meta["diagnostic"] == []
    cards = cards_of(result.dir)
    assert list(cards) == ["S4-4", f"S4-5:{BGN}"]
    assert cards["S4-4"]["passed"] is True and cards["S4-4"]["value"] == 0.0  # 끈 자식이 고정본과 같다
    extract = json.loads((result.dir / "batch-extract.json").read_text(encoding="utf-8"))
    assert extract["kind"] == "model_compare" and [r["quantity"] for r in extract["comparisons"]] == ["i_fwd_rel"]
    assert "Q1" not in (result.dir / "verify.json").read_text(encoding="utf-8")


def repost(batch_dir: Path) -> list[Card]:
    """배치 후처리(``run_batch``가 자식을 거둔 뒤 하는 비교 추출·카드·리포트)만 batch.json이 가리키는 디스크 상태에서 다시 한다."""
    write_comparison_extraction(batch_dir, ii_diode_range=II_DIODE_RANGE, dg_diode_range=DG_DIODE_RANGE)
    cards = run_cards_compare(batch_dir)
    write_verify_compare(batch_dir, cards)
    build_batch_report(batch_dir)
    return cards


@pytest.mark.slow  # compare_run과 같은 배치 DEVSIM 시험
def test_compare_batch_exit_code_is_0_when_sound_and_4_when_the_off_child_loses_its_last_point(compare_run, tmp_path):
    _, result = compare_run
    assert result.exit_code == 0 and result.report == result.dir / "report.html"
    page = result.report.read_text(encoding="utf-8")  # 실제 자식 결과로 만든 비교 리포트: 모델 절과 점별 Newton 반복 그림
    assert 'id="model-bandgap-narrowing-slotboom"' in page and 'id="lengths"' not in page
    assert "그림 없음" not in page and page.count("<img ") == 2
    copy = Path(shutil.copytree(result.dir, tmp_path / "copy"))
    off = copy / "diode-n20-off.forward"
    fields = off / json.loads((off / "run.json").read_text(encoding="utf-8"))["sweeps"][0]["fields_dir"]
    sorted(fields.glob("*.npz"))[-1].unlink()  # 끔 자식의 마지막 점 필드
    cards = repost(copy)
    s4_4 = next(card for card in cards if card.id == "S4-4")
    assert s4_4.passed is False and "필드" in s4_4.details["reason"]  # 판정하지 못하면 통과가 아니라 실패다
    assert batch.exit_code(load_batch_meta(copy), cards) == pipeline.EXIT_CARD == 4
    assert (copy / "report.html").is_file() and "실패" in (copy / "report.html").read_text(encoding="utf-8")


@pytest.mark.slow
def test_compare_batch_diagnostic_child_failure_keeps_batch_status_ok(tmp_path):
    ok = next(child for child in load_batch(TINY_BATCH).children if child.label == "tiny-L0p50.idvg")
    bad = failing_tiny_child()
    result = run_batch([ok, bad], tmp_path, name="diag", jobs=2, threads=1, diagnostic=(bad.label,))
    meta = load_batch_meta(result.dir)
    flags = {c["label"]: c.get("diagnostic", False) for c in meta["children"]}
    assert flags == {ok.label: False, bad.label: True}
    assert meta["children"][1]["status"] == "failed" and meta["status"] == "ok"
    (row,) = meta["diagnostics_children"]
    assert row["label"] == bad.label and row["status"] == "failed" and row["reason"]
    assert meta["diagnostic"] == [bad.label] and meta["compare"] == [] and meta["reference"] == {}
