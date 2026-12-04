"""멀티셀 M2 SM2-4 생성 동치(slow): 생성기가 M1 템플릿으로 쓴 ``cell-short-q0``가 손 YAML과 같은 결과 바이트를 낸다.

생성기 인자는 기본 묶음 시험 ``tests/test_multicell_string.py::test_m1_reproduction``(구조 덤프 동치)과 같고,
값(전하, 스윕, 이름)은 ``examples/multicell/cell-short-q0.yaml``에서 읽는다. 같은 세션에서 두 YAML을 하위 프로세스
``sim run``으로 차례로 돌려 iv.csv·mesh.npz·fields/**·extract.json·solver_log.csv를 바이트로, run.json을
실행마다 달라지는 provenance 두 키만 빼고(구조 덤프 포함) 비교한다. input.yaml 사본은 머리 주석이 달라 비교하지 않는다.
실행 하나 약 2–3분.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from opentcad.multicell import string as s
from opentcad.pipeline import EXIT_OK
from opentcad.structure import load_structure

pytestmark = pytest.mark.slow

REPO = Path(__file__).resolve().parents[2]
HAND = REPO / "examples" / "multicell" / "cell-short-q0.yaml"
# 하위 프로세스 한도: 실행 하나 약 2–3분의 2배 넘게.
RUN_TIMEOUT_S = 600
# 실행마다 달라지는 run.json 키(provenance 아래).
VOLATILE = ("created", "wall_time_s")


def _generated_yaml() -> str:
    ref = load_structure(HAND)
    sweep = ref.solve[0].sweep
    t = s.CellTemplate(end_length=40, junction="edge", z_mesh=s.ZMesh(style="m1"))
    r = s.StringRule(1, (ref.charges[0].conc,), 0, sweep=(sweep.start, sweep.stop, sweep.step), name=ref.name,
                     wl_names=("gate",))
    return s.string_yaml(t, r)


def _sim_run(structure: Path, out: Path) -> Path:
    cmd = [sys.executable, "-m", "opentcad.cli", "run", str(structure), "--out", str(out)]
    proc = subprocess.run(
        cmd, cwd=REPO, env={**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"},
        stdin=subprocess.DEVNULL, capture_output=True, encoding="utf-8", timeout=RUN_TIMEOUT_S,
    )
    assert proc.returncode == EXIT_OK, proc.stdout[-3000:] + proc.stderr[-3000:]
    return out / load_structure(structure).name


@pytest.fixture(scope="module")
def runs(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, Path]:
    """(손 YAML 실행 폴더, 생성 YAML 실행 폴더)."""
    root = tmp_path_factory.mktemp("sm2-4")
    generated = root / "generated.yaml"
    generated.write_text(_generated_yaml(), encoding="utf-8")
    return _sim_run(HAND, root / "hand"), _sim_run(generated, root / "gen")


def _files(run_dir: Path) -> set[str]:
    return {p.relative_to(run_dir).as_posix() for p in run_dir.rglob("*") if p.is_file()}


def _run_json(run_dir: Path) -> dict:
    doc = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    for key in VOLATILE:
        del doc["provenance"][key]
    return doc


def test_SM2_4_result_bytes_equal(runs):
    hand, gen = runs
    files = _files(hand)
    assert _files(gen) == files
    compared = sorted(
        rel for rel in files
        if rel.endswith(".iv.csv") or rel.startswith("fields/")
        or rel in ("mesh.npz", "extract.json", "solver_log.csv")
    )
    assert any(rel.endswith(".iv.csv") for rel in compared) and any(rel.startswith("fields/") for rel in compared)
    assert {"mesh.npz", "extract.json", "solver_log.csv"} <= set(compared)
    differ = [rel for rel in compared if (hand / rel).read_bytes() != (gen / rel).read_bytes()]
    assert differ == []


def test_SM2_4_run_json_equal_without_provenance_times(runs):
    hand, gen = runs
    hand_doc, gen_doc = _run_json(hand), _run_json(gen)
    assert hand_doc["status"] == "ok"
    assert gen_doc["structure"] == hand_doc["structure"]
    assert gen_doc == hand_doc
