"""tests/libs 공통 fixture.

이 폴더의 시험은 opentcad 기능이 아니라 스펙이 기대는 라이브러리(DEVSIM 2.12.0, Gmsh 4.15.2) 능력을
확인한다. 라이브러리 버전을 바꿀 때 먼저 돌린다.

- 기본 실행(``uv run pytest``)은 빠른 시험만 돈다.
- 느린 시험(3D 메쉬, DEVSIM 원본 예제 실행, MKL 스레드 비교)은 ``slow`` 표시가 있고
  ``uv run pytest -m slow``로 돌린다. 전부는 ``uv run pytest -m "slow or not slow"``.

DEVSIM은 프로세스 하나에 전역 상태가 하나라서 시험마다 ``reset_devsim()``으로 비운다.
"""

from __future__ import annotations

import pytest

from opentcad.engine import configure_threads, load_devsim


@pytest.fixture
def ds():
    devsim = load_devsim()
    devsim.reset_devsim()
    configure_threads(devsim, 1)
    yield devsim
    devsim.reset_devsim()
