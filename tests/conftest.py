"""tests 공통 fixture.

``ds``: DEVSIM 모듈. 시작과 끝에 ``reset_devsim()``을 부르고, 끝에서는 정밀도 파라미터도 먼저 꺼
같은 프로세스의 뒤 시험이 double로 돈다. tests/libs는 정밀도를 다루지 않는 자기 ``ds``(tests/libs/conftest.py)를 쓴다.

``stage1_run``: 기준 소자 examples/diode1d.yaml을 ``sim run``과 같은 경로(``cli.main``)로 한 번만 풀어
S1 시험 여럿이 같은 결과를 읽는다. run_structure가 시작과 끝에 스스로 ``reset_devsim()``을 부르므로
tests/libs의 ``ds`` fixture와 엉키지 않는다(tests/libs는 자기 conftest를 쓴다).

``stage3_smoke_run``: 3단계 스모크 소자 tests/data/stage3/mosfet2d_smoke.yaml을 ``run_structure``로 한 번만 풀어
2D 실행 시험 여럿이 같은 결과를 읽는다(extended, 약 15 s).
"""

from __future__ import annotations

from pathlib import Path
from typing import NamedTuple

import pytest

from opentcad import cli
from opentcad.engine import load_devsim, set_precision
from opentcad.run import run_structure
from opentcad.structure import load_structure

EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "diode1d.yaml"
STAGE3_SMOKE = Path(__file__).resolve().parent / "data" / "stage3" / "mosfet2d_smoke.yaml"


@pytest.fixture
def ds():
    devsim = load_devsim()
    devsim.reset_devsim()
    yield devsim
    set_precision(devsim, False)
    devsim.reset_devsim()


class Stage1Run(NamedTuple):
    exit_code: int
    path: Path  # <tmp>/pn-diode-1d


@pytest.fixture(scope="session")
def stage1_run(tmp_path_factory: pytest.TempPathFactory) -> Stage1Run:
    out = tmp_path_factory.mktemp("stage1")
    code = cli.main(["run", str(EXAMPLE), "--out", str(out)])
    return Stage1Run(code, out / "pn-diode-1d")


@pytest.fixture(scope="session")
def stage3_smoke_run(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """스모크 2D 실행 결과 폴더(<tmp>/mosfet-2d-smoke)."""
    out = tmp_path_factory.mktemp("stage3") / "mosfet-2d-smoke"
    return run_structure(
        load_structure(STAGE3_SMOKE), out, source_text=STAGE3_SMOKE.read_text(encoding="utf-8")
    )
