"""tests 공통 fixture.

``stage1_run``: 기준 소자 examples/diode1d.yaml을 ``sim run``과 같은 경로(``cli.main``)로 한 번만 풀어
S1 시험 여럿이 같은 결과를 읽는다. run_structure가 시작과 끝에 스스로 ``reset_devsim()``을 부르므로
tests/libs의 ``ds`` fixture와 엉키지 않는다(tests/libs는 자기 conftest를 쓴다).
"""

from __future__ import annotations

from pathlib import Path
from typing import NamedTuple

import pytest

from opentcad import cli

EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "diode1d.yaml"


class Stage1Run(NamedTuple):
    exit_code: int
    path: Path  # <tmp>/pn-diode-1d


@pytest.fixture(scope="session")
def stage1_run(tmp_path_factory: pytest.TempPathFactory) -> Stage1Run:
    out = tmp_path_factory.mktemp("stage1")
    code = cli.main(["run", str(EXAMPLE), "--out", str(out)])
    return Stage1Run(code, out / "pn-diode-1d")
