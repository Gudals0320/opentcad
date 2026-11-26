"""엔진 레이어: DEVSIM 불러오기와 고정 버전 확인.

DEVSIM은 BLAS/LAPACK을 실행 중에 불러온다. Windows에서는 pip ``mkl`` 패키지가 없으면
``import devsim``이 실패한다.
"""

from __future__ import annotations

import types
from importlib import metadata

DEVSIM_VERSION = "2.12.0"


class EngineError(RuntimeError):
    """DEVSIM을 쓸 수 없는 상태."""


def load_devsim() -> types.ModuleType:
    """고정 버전의 devsim 모듈을 돌려준다."""
    try:
        installed = metadata.version("devsim")
    except metadata.PackageNotFoundError as e:
        raise EngineError("devsim이 설치되어 있지 않다. 'uv sync'를 실행한다.") from e
    if installed != DEVSIM_VERSION:
        raise EngineError(
            f"devsim {DEVSIM_VERSION}이 필요한데 {installed}가 설치되어 있다."
        )
    try:
        import devsim
    except RuntimeError as e:
        raise EngineError(
            "devsim 초기화 실패: BLAS/LAPACK을 찾지 못했다. "
            "Windows에서는 'mkl' 패키지가 설치되어 있는지 확인한다('uv sync')."
        ) from e
    return devsim
