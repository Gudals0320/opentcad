"""엔진 레이어: DEVSIM 불러오기와 고정 버전 확인.

DEVSIM은 BLAS/LAPACK을 실행 중에 불러온다. Windows에서는 pip ``mkl`` 패키지가 없으면
``import devsim``이 실패한다.
"""

from __future__ import annotations

import types
from importlib import metadata

DEVSIM_VERSION = "2.12.0"

# extended 정밀도를 켜는 DEVSIM 전역 파라미터(solve·모델 평가·방정식 조립 각각).
EXTENDED_PARAMETERS = ("extended_solver", "extended_model", "extended_equation")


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


def set_precision(ds: types.ModuleType, extended: bool) -> None:
    """extended(80비트) 정밀도를 전역으로 켜거나 끈다.

    DEVSIM 전역 상태이므로 실행이 끝나면 ``set_precision(ds, False)`` 뒤 ``reset_devsim()``으로 되돌린다.
    """
    for name in EXTENDED_PARAMETERS:
        ds.set_parameter(name=name, value=extended)


def engine_info(ds: types.ModuleType) -> dict:
    """결과 파일 provenance에 남길 엔진 정보(JSON으로 쓸 수 있는 값만).

    ``extended_precision``은 이 DEVSIM 빌드가 extended를 지원하는지(항상 참)이지 지금 켜져 있는지가 아니다.
    켜짐 여부는 ``set_precision``이 설정하는 전역 파라미터 ``EXTENDED_PARAMETERS``에서 읽는다.
    """
    info = ds.get_parameter(name="info")
    return {
        "version": str(info["version"]),
        "direct_solver": str(info["direct_solver"]),
        "math_libraries": [str(m) for m in info["math_libraries"]],
        "extended_precision": bool(info["extended_precision"]),
    }
