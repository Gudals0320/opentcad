"""xdist 워커 사이에 한 번만 만드는 세션 fixture용 공유 폴더(계획 E-16).

``shared_dir``는 워커 여럿이 같은 이름의 결과를 필요로 할 때 build를 한 워커에서만 돌리고 나머지는 끝나기를 기다렸다가
같은 폴더를 읽게 한다. 워커가 아니면(``worker_id == "master"``, `-n 0`) 지금처럼 임시 폴더에 build한다.

- 공용 폴더: 워커의 ``getbasetemp()``는 세션 basetemp 아래 ``<gwN>``이므로 그 부모가 워커 사이에 공유되는 폴더다.
- 이름마다 따로인 잠금 ``<name>.lock``(배타) 아래에서 ``<name>.done`` 표식이 없을 때만 build하고 표식을 쓴다.
  이름이 다른 build는 서로 기다리지 않고 겹쳐 돈다.
- 잠금은 Windows ``LockFileEx``(ctypes), POSIX ``fcntl.flock``이다. 대기는 운영체제의 막는 잠금이라 폴링·sleep이 없다.
- build가 예외를 내면 표식을 쓰지 않고 그대로 다시 던진다. 뒤이어 잠금을 얻는 워커가 같은 build를 다시 돌려 같은 오류를 보고한다.
- build마다 폴더에 ``build.log``로 워커 id 한 줄을 덧붙인다(build 횟수 확인용).
"""

from __future__ import annotations

import contextlib
import shutil
import sys
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import IO

import pytest

if sys.platform == "win32":
    import ctypes
    import msvcrt
    from ctypes import wintypes

    _LOCKFILE_EXCLUSIVE_LOCK = 0x2

    class _Overlapped(ctypes.Structure):
        _fields_ = [
            ("Internal", wintypes.WPARAM),
            ("InternalHigh", wintypes.WPARAM),
            ("Offset", wintypes.DWORD),
            ("OffsetHigh", wintypes.DWORD),
            ("hEvent", wintypes.HANDLE),
        ]

    _kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    _kernel32.LockFileEx.argtypes = [
        wintypes.HANDLE, wintypes.DWORD, wintypes.DWORD, wintypes.DWORD, wintypes.DWORD, ctypes.POINTER(_Overlapped)
    ]
    _kernel32.LockFileEx.restype = wintypes.BOOL
    _kernel32.UnlockFileEx.argtypes = [
        wintypes.HANDLE, wintypes.DWORD, wintypes.DWORD, wintypes.DWORD, ctypes.POINTER(_Overlapped)
    ]
    _kernel32.UnlockFileEx.restype = wintypes.BOOL

    def _lock(handle: IO[bytes]) -> None:
        if not _kernel32.LockFileEx(
            msvcrt.get_osfhandle(handle.fileno()), _LOCKFILE_EXCLUSIVE_LOCK, 0, 1, 0, ctypes.byref(_Overlapped())
        ):
            raise ctypes.WinError(ctypes.get_last_error())

    def _unlock(handle: IO[bytes]) -> None:
        if not _kernel32.UnlockFileEx(msvcrt.get_osfhandle(handle.fileno()), 0, 1, 0, ctypes.byref(_Overlapped())):
            raise ctypes.WinError(ctypes.get_last_error())

else:
    import fcntl

    def _lock(handle: IO[bytes]) -> None:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)

    def _unlock(handle: IO[bytes]) -> None:
        fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


@contextlib.contextmanager
def _exclusive(path: Path) -> Iterator[None]:
    """``path`` 잠금 파일에 배타 잠금을 건다(다른 프로세스가 쥐고 있으면 풀릴 때까지 막힌다)."""
    with path.open("ab") as handle:
        _lock(handle)
        try:
            yield
        finally:
            _unlock(handle)


def shared_dir(
    tmp_path_factory: pytest.TempPathFactory, worker_id: str, name: str, build: Callable[[Path], None]
) -> Path:
    """``build(폴더)``를 세션에서 한 번만 돌려 만든 폴더를 준다(워커 사이에서도)."""
    if worker_id == "master":
        out = tmp_path_factory.mktemp(name)
        build(out)
        _log_build(out, worker_id)
        return out
    root = tmp_path_factory.getbasetemp().parent
    out = root / name
    with _exclusive(root / f"{name}.lock"):
        done = root / f"{name}.done"
        if not done.exists():
            shutil.rmtree(out, ignore_errors=True)  # 앞선 build가 예외로 남긴 절반짜리 폴더
            out.mkdir()
            build(out)
            _log_build(out, worker_id)
            done.write_text(worker_id, encoding="utf-8")
    return out


def _log_build(out: Path, worker_id: str) -> None:
    with (out / "build.log").open("a", encoding="utf-8") as fh:
        fh.write(f"{worker_id}\n")
