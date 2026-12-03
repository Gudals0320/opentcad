"""원통 수직 gate 셀 스모크: 값 0 고정 전하 상자는 결과 바이트를 바꾸지 않는다(멀티셀 M1 SM1-4(a)).

tiny-cyl(전하 입력 없음)과 tiny-cyl-q0(질화막 게이트 구간 conc 0 상자, 그 밖은 같음)을 각각 세션 fixture로 한 번씩
돌려 수치 결과 파일을 바이트로 대조한다: ``*.iv.csv``·``mesh.npz``·``fields/**/*.npz``·``extract.json``·``solver_log.csv``.

run.json·report.html·verify.json은 대조에서 뺀다. run.json에는 structure dump(name, ``structure.charges``)와
``geometry_check.charge_total``·provenance(시각, 벽시계)가 들어 있어 두 입력에서 다를 수밖에 없고, report.html은 그
run.json을 그린다. verify.json은 지금은 같지만 run.json의 이름·구조를 따라갈 수 있는 파일이라 SM1-4 대상에서 뺀다.
대조가 동어반복(전하 상자를 아예 읽지 않음)이 아님은 q0 run.json의 ``charge_total``에 상자가 0으로 적힌 것으로 확인한다.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from _shared import shared_dir

from opentcad.results import load_run
from opentcad.results.extraction import write_extraction
from opentcad.run.runner import run_structure
from opentcad.structure import load_structure

DATA = Path(__file__).resolve().parent / "data" / "multicell"
COMPARED = ("*.iv.csv", "mesh.npz", "fields/**/*.npz", "extract.json", "solver_log.csv")


def _run(tmp_path_factory: pytest.TempPathFactory, worker_id: str, name: str) -> Path:
    source = DATA / f"{name}.yaml"

    def build(out: Path) -> None:
        run_dir = out / name
        run_structure(load_structure(source), run_dir, source_text=source.read_text(encoding="utf-8"), threads=1)
        write_extraction(run_dir)

    return shared_dir(tmp_path_factory, worker_id, name, build) / name


@pytest.fixture(scope="session")
def tiny_cyl_run(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> Path:
    return _run(tmp_path_factory, worker_id, "tiny-cyl")


@pytest.fixture(scope="session")
def tiny_cyl_q0_run(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> Path:
    return _run(tmp_path_factory, worker_id, "tiny-cyl-q0")


def _compared_files(run_dir: Path) -> dict[str, bytes]:
    return {
        path.relative_to(run_dir).as_posix(): path.read_bytes()
        for pattern in COMPARED
        for path in sorted(run_dir.glob(pattern))
    }


def test_값_0_전하_상자는_결과_바이트를_바꾸지_않는다(tiny_cyl_run, tiny_cyl_q0_run):
    plain = load_run(tiny_cyl_run)
    zero = load_run(tiny_cyl_q0_run)
    assert plain.meta["status"] == "ok" and zero.meta["status"] == "ok"
    assert "charge_total" not in plain.meta["geometry_check"]
    assert zero.meta["geometry_check"]["charge_total"] == {"charges.0": 0.0}

    expected = _compared_files(tiny_cyl_run)
    actual = _compared_files(tiny_cyl_q0_run)
    assert {"mesh.npz", "extract.json", "solver_log.csv"} <= expected.keys()
    assert any(name.endswith(".iv.csv") for name in expected)
    assert any(name.startswith("fields/") for name in expected)
    assert actual.keys() == expected.keys()
    differing = sorted(name for name in expected if actual[name] != expected[name])
    assert differing == []
