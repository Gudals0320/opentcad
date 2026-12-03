"""원통 수직 gate 셀 스모크: 값 0 고정 전하 상자는 결과 바이트를 바꾸지 않는다(멀티셀 M1 SM1-4(a)).

tiny-cyl(전하 입력 없음)과 tiny-cyl-q0(질화막 게이트 구간 conc 0 상자, 그 밖은 같음)을 세션 fixture 하나로 두 실행을 동시에(자식 프로세스 둘)
돌려(gate 스윕은 50 mV 걸음으로 성기게 잡아 값싸다, 멀티셀 M1 head 결정 A) 수치 결과 파일을 바이트로 대조한다: ``*.iv.csv``·``mesh.npz``·``fields/**/*.npz``·``extract.json``·``solver_log.csv``.

run.json·report.html·verify.json은 대조에서 뺀다. run.json에는 structure dump(name, ``structure.charges``)와
``geometry_check.charge_total``·provenance(시각, 벽시계)가 들어 있어 두 입력에서 다를 수밖에 없고, report.html은 그
run.json을 그린다. verify.json은 지금은 같지만 run.json의 이름·구조를 따라갈 수 있는 파일이라 SM1-4 대상에서 뺀다.
기본 묶음 예산(R4, 잠금 아래 base/new 번갈아 3회 중앙값)을 넘어 slow로 둔다: 50 mV·동시 실행으로 줄인 뒤에도 기준 60.63 s,
새 커밋 68.77 s로 +8.14 s(한도 +5 s)였다(budget-r3).
대조가 동어반복(전하 상자를 아예 읽지 않음)이 아님은 q0 run.json의 ``charge_total``에 상자가 0으로 적힌 것으로 확인한다.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest
from _shared import shared_dir

from opentcad.results import load_run

pytestmark = pytest.mark.slow

DATA = Path(__file__).resolve().parent / "data" / "multicell"
COMPARED = ("*.iv.csv", "mesh.npz", "fields/**/*.npz", "extract.json", "solver_log.csv")
NAMES = ("tiny-cyl", "tiny-cyl-q0")
RUN_TIMEOUT_S = 300
# 한 입력의 실행(run_structure + 추출)을 자식 프로세스에서 돈다: 두 실행을 겹쳐 돌리려고 프로세스를 나눈다.
CHILD = (
    "import sys; from pathlib import Path\n"
    "from opentcad.results.extraction import write_extraction\n"
    "from opentcad.run.runner import run_structure\n"
    "from opentcad.structure import load_structure\n"
    "source, run_dir = Path(sys.argv[1]), Path(sys.argv[2])\n"
    "run_structure(load_structure(source), run_dir, source_text=source.read_text(encoding='utf-8'), threads=1)\n"
    "write_extraction(run_dir)\n"
)


def _run_both(out: Path) -> None:
    children = [
        subprocess.Popen(
            [sys.executable, "-c", CHILD, str(DATA / f"{name}.yaml"), str(out / name)],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
        )
        for name in NAMES
    ]
    failures = []
    for name, child in zip(NAMES, children, strict=True):
        try:
            output, _ = child.communicate(timeout=RUN_TIMEOUT_S)
        except subprocess.TimeoutExpired:
            child.kill()
            output, _ = child.communicate()
            failures.append(f"{name}: {RUN_TIMEOUT_S} s 안에 끝나지 않음\n{output}")
            continue
        if child.returncode != 0:
            failures.append(f"{name}: exit {child.returncode}\n{output}")
    assert not failures, "\n".join(failures)


@pytest.fixture(scope="session")
def smoke_runs(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> Path:
    return shared_dir(tmp_path_factory, worker_id, "tiny-cyl-smoke", _run_both)


def _compared_files(run_dir: Path) -> dict[str, bytes]:
    return {
        path.relative_to(run_dir).as_posix(): path.read_bytes()
        for pattern in COMPARED
        for path in sorted(run_dir.glob(pattern))
    }


def test_값_0_전하_상자는_결과_바이트를_바꾸지_않는다(smoke_runs):
    tiny_cyl_run, tiny_cyl_q0_run = (smoke_runs / name for name in NAMES)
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
