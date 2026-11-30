"""폭 비교 배치(`sim batch`, 목록의 width_compare): S5 카드 연결, 배치 리포트 폭 비교 절, jobs 1·2 바이트 같음(계획 할 일 11).

기본 묶음(실행 중 결정 2a): tests/data/stage5/tiny3d.yaml·tiny2d-gmsh.yaml의 짧은 스윕 사본(tests/test_run_3d.py `_short_copy`)으로
목록을 만들고 jobs 1과 jobs 2 `sim batch`를 동시에 띄운다. 짧은 스윕은 SS 구간 점이 모자라 S5-2와 자식 S3-2를 구하지 못하므로
기본 묶음은 S5-1·S5-3만 판정하고, 종료 코드는 batch·자식 verify.json이 기존 규칙으로 정하는 값이다.
xdist 워커마다 배치를 다시 돌지 않게 기본 묶음의 DEVSIM 검사는 시험 하나에 모은다. 결과 바이트는 스레드 수와 무관하므로(E-4)
벽시계를 줄이려고 자식마다 스레드 2를 준다.
slow: tests/data/stage5/tiny-compare.yaml 전체 스윕(3D 자식 약 66 s)으로 S5-2까지 판정한다.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml
from test_run_3d import REL_TOL, TINY2D, TINY3D, _short_copy

from opentcad.batch import run_batch
from opentcad.pipeline import EXIT_CARD, EXIT_OK
from opentcad.structure import CompareEntry, load_batch

ROOT = Path(__file__).resolve().parents[1]
TINY_COMPARE = ROOT / "tests" / "data" / "stage5" / "tiny-compare.yaml"
PAIR = {"3d": "mosfet-3d-tiny.lin", "2d": "mosfet-2d-gmsh-tiny.lin"}
CARD_IDS = ["S5-1", "S5-2", "S5-3", "S5-4"]
CHILD_ALLOWED = {"S3-2"}  # tiny 소자에서 k*가 스윕 마지막 점이라 mu_ext를 구하지 못한다(결정 2a)
# 짧은 스윕은 SS 구간 점이 모자라 자식 S3-1(SS)과 배치 S5-2를 구하지 못한다(같은 까닭)
SHORT_CHILD_ALLOWED = CHILD_ALLOWED | {"S3-1"}
TIMEOUT_S = 180


def _short_listing(directory: Path) -> Path:
    """짧은 스윕 사본 둘과 tiny-compare.yaml과 같은 목록을 directory에 쓴다."""
    directory.mkdir()
    for source in (TINY3D, TINY2D):
        _short_copy(source, directory)
    listing = directory / TINY_COMPARE.name
    listing.write_text(TINY_COMPARE.read_text(encoding="utf-8"), encoding="utf-8")
    return listing


def _start(listing: Path, out: Path, jobs: int) -> subprocess.Popen:
    env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
    return subprocess.Popen(
        [sys.executable, "-m", "opentcad.cli", "batch", str(listing), "--out", str(out), "--jobs", str(jobs), "--threads", "2"],
        cwd=ROOT, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, encoding="utf-8", stdin=subprocess.DEVNULL,
    )


def _finish(process: subprocess.Popen) -> subprocess.CompletedProcess:
    try:
        stdout, stderr = process.communicate(timeout=TIMEOUT_S)
    except subprocess.TimeoutExpired:
        process.kill()
        process.communicate()
        raise
    return subprocess.CompletedProcess(process.args, process.returncode, stdout, stderr)


def _json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _failed(cards: list[dict]) -> list[dict]:
    return [c for c in cards if c["passed"] is False and c.get("severity", "error") != "warning"]


def _check_exit(result: subprocess.CompletedProcess, batch_dir: Path, batch_allowed: set[str],
                child_allowed: set[str]) -> dict[str, dict]:
    """종료 코드는 batch·자식 verify.json이 기존 규칙(E-14)으로 정하는 값이다. 실패 카드는 값을 구하지 못한 허용 카드뿐이다.

    돌려주는 값은 배치 카드(id -> 카드)다.
    """
    output = result.stdout + result.stderr
    meta = _json(batch_dir / "batch.json")
    assert meta["status"] == "ok" and "diagnostics" not in meta, output
    cards = _json(batch_dir / "verify.json")["cards"]
    batch_failed = _failed(cards)
    assert {c["id"] for c in batch_failed} <= batch_allowed and all(c["value"] is None for c in batch_failed), batch_failed
    any_child_failed = False
    for child in meta["children"]:
        failed = _failed(_json(batch_dir / child["path"] / "verify.json")["cards"])
        assert {c["id"] for c in failed} <= child_allowed and all(c["value"] is None for c in failed), (child["label"], failed)
        assert child["exit_code"] == (EXIT_CARD if failed else EXIT_OK), child
        any_child_failed |= bool(failed)
    assert result.returncode == (EXIT_CARD if batch_failed or any_child_failed else EXIT_OK), output
    return {c["id"]: c for c in cards}


def _check_width_cards(cards: dict[str, dict]) -> None:
    assert list(cards) == CARD_IDS
    s5_1 = cards["S5-1"]
    assert s5_1["passed"] is True and s5_1["value"] is not None and s5_1["value"] <= REL_TOL, s5_1
    contacts = s5_1["details"]["pairs"][f"{PAIR['3d']}|{PAIR['2d']}"]["contacts"]
    assert set(contacts) == {"source", "drain", "body"}
    assert cards["S5-3"]["passed"] is True, cards["S5-3"]
    assert cards["S5-4"]["severity"] == "warning" and cards["S5-4"]["passed"] is True


def _check_report(batch_dir: Path) -> None:
    text = (batch_dir / "report.html").read_text(encoding="utf-8")
    start = text.index('<section id="width-0">')
    section = text[start:text.index("</section>", start)]
    assert PAIR["3d"] in section and PAIR["2d"] in section
    assert section.count('src="data:image/svg+xml;base64,') == 2
    assert "그림 없음" not in section
    for heading in ("전극별 S5-1", "V_th·SS", "z 균일성(S5-4, 진단)"):
        assert f"<h3>{heading}</h3>" in section
    assert "전류 단위 A." in section


def test_short_width_batch_judges_s5_1_and_s5_3_with_jobs_2(tmp_path):
    listing = _short_listing(tmp_path / "lists")
    name = yaml.safe_load(listing.read_text(encoding="utf-8"))["name"]
    result = _finish(_start(listing, tmp_path / "jobs2", 2))
    batch_dir = tmp_path / "jobs2" / name
    cards = _check_exit(result, batch_dir, {"S5-2"}, SHORT_CHILD_ALLOWED)
    _check_width_cards(cards)
    assert _json(batch_dir / "batch.json")["width_compare"] == [PAIR]
    _check_report(batch_dir)


@pytest.mark.slow  # 짧은 스윕 배치 둘을 동시에 돌린다(결정 11a)
def test_short_width_batch_has_same_bytes_for_jobs_1_and_2(tmp_path):
    listing = _short_listing(tmp_path / "lists")
    name = yaml.safe_load(listing.read_text(encoding="utf-8"))["name"]
    processes = {jobs: _start(listing, tmp_path / f"jobs{jobs}", jobs) for jobs in (1, 2)}
    results = {jobs: _finish(process) for jobs, process in processes.items()}
    dirs = {jobs: tmp_path / f"jobs{jobs}" / name for jobs in results}
    for jobs, result in results.items():
        cards = _check_exit(result, dirs[jobs], {"S5-2"}, SHORT_CHILD_ALLOWED)
        _check_width_cards(cards)
        assert _json(dirs[jobs] / "batch.json")["width_compare"] == [PAIR]
    for file in ("batch-extract.json", "verify.json"):
        assert (dirs[1] / file).read_bytes() == (dirs[2] / file).read_bytes(), file


def test_run_batch_refuses_width_compare_with_model_compare_before_touching_the_folder(tmp_path):
    spec = load_batch(TINY_COMPARE)
    entry = CompareEntry("statistics.fermi_dirac", PAIR["2d"], PAIR["3d"])
    with pytest.raises(ValueError, match="width_compare는 compare"):
        run_batch(spec.children, tmp_path, name=spec.name, compare=(entry,), width_compare=spec.width_compare)
    assert not (tmp_path / spec.name).exists()


@pytest.mark.slow  # 전체 스윕 3D 자식 약 66 s(결정 2a)
def test_tiny_compare_full_sweep_judges_s5_1_to_s5_3(tmp_path):
    result = _finish(_start(TINY_COMPARE, tmp_path, 2))
    batch_dir = tmp_path / yaml.safe_load(TINY_COMPARE.read_text(encoding="utf-8"))["name"]
    cards = _check_exit(result, batch_dir, set(), CHILD_ALLOWED)
    _check_width_cards(cards)
    s5_2 = cards["S5-2"]
    assert s5_2["passed"] is True and s5_2["value"] <= 1.0, s5_2
    [row] = s5_2["details"]["pairs"].values()
    assert row["sweep"] == "lin" and row["v_d"] == pytest.approx(0.05)
    _check_report(batch_dir)
