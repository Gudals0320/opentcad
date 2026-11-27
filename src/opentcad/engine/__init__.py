"""엔진 레이어: DEVSIM 불러오기와 고정 버전 확인.

DEVSIM은 BLAS/LAPACK을 실행 중에 불러온다. Windows에서는 pip ``mkl`` 패키지가 없으면
``import devsim``이 실패한다.
"""

from __future__ import annotations

import ctypes
import os
import types
from importlib import metadata

DEVSIM_VERSION = "2.12.0"

# 모델 평가 스레드 상한. 4-6 스레드에서 포화한다(docs/experiments/devsim-parallel.md: 6 스레드 1.61배, 12 스레드 1.75배).
MAX_MODEL_THREADS = 6
# ``configure_threads``가 받는 스레드 수의 범위.
THREADS_RANGE = (1, 64)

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


def core_budget() -> int:
    """이 PC에서 계산에 쓸 코어 수: 논리 코어의 절반(SMT 두 배를 가정, 남는 코어는 사람 몫)."""
    return max(1, (os.cpu_count() or 2) // 2)


def default_threads(jobs: int) -> int:
    """동시에 도는 실행 ``jobs``개가 코어 예산을 나눠 쓸 때 실행마다의 모델 평가 스레드 수(1..``MAX_MODEL_THREADS``)."""
    return min(MAX_MODEL_THREADS, max(1, core_budget() // max(1, jobs)))


def configure_threads(ds: types.ModuleType, threads: int) -> dict:
    """모델 평가 스레드 수를 정하고 MKL 스레드를 1로 맞춘다. ``{threads, mkl_num_threads}``를 돌려준다.

    ``threads``는 ``THREADS_RANGE`` 안의 정수여야 하며, 어기면 ``ds``를 건드리기 전에 ValueError다.
    MKL을 1로 두는 이유: 환경 변수가 4여도 extended 정밀도 풀이는 빨라지지 않고 마지막 자리가 바뀐다
    (docs/experiments/devsim-parallel.md). ``load_devsim()``에서 하지 않고 실행 레이어가 ``reset_devsim()`` 뒤마다
    부른다(tests/libs가 ``load_devsim()`` 직후의 MKL 환경 변수 효과를 비교하기 때문이다).
    MKL이 아니거나 기호가 없으면 ``mkl_num_threads``는 None이다.
    """
    low, high = THREADS_RANGE
    if isinstance(threads, bool) or not isinstance(threads, int) or not low <= threads <= high:
        raise ValueError(f"threads는 {low}-{high} 정수여야 한다: {threads!r}")
    ds.set_parameter(name="threads_available", value=threads)
    return {"threads": threads, "mkl_num_threads": _set_mkl_threads(ds, 1)}


def _set_mkl_threads(ds: types.ModuleType, count: int) -> int | None:
    """DEVSIM이 쓰는 MKL의 스레드 수를 ``count``로 정하고 읽은 값을 돌려준다. MKL이 아니면 None."""
    for name in ds.get_parameter(name="info")["math_libraries"]:
        if "mkl" not in str(name).lower():
            continue
        try:
            lib = ctypes.CDLL(str(name))
            setter, getter = lib.MKL_Set_Num_Threads, lib.MKL_Get_Max_Threads
        except (OSError, AttributeError):
            continue
        setter.argtypes = [ctypes.c_int]
        getter.restype = ctypes.c_int
        setter(count)
        return int(getter())
    return None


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
