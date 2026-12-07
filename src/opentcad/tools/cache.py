"""도구 캐시(노트 tools.md 6절): 입력 정규화(식 TL-1), 정규 JSON, 캐시 키(식 TL-2), 키 폴더 잠금, result.json 원자적 쓰기.

devsim을 import하지 않는다.
"""

from __future__ import annotations

import ctypes
import hashlib
import json
import os
import shutil
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from ctypes import wintypes
from pathlib import Path

from pydantic import BaseModel

CACHE_VERSION = 1
LOCK = ".lock"
RESULT = "result.json"
_STILL_ACTIVE = 259
_QUERY_LIMITED = 0x1000  # PROCESS_QUERY_LIMITED_INFORMATION
_ACCESS_DENIED = 5


class Busy(Exception):
    """키 폴더를 다른 살아 있는 프로세스가 잠갔다."""


def normalized(model: BaseModel) -> dict:
    """검사를 통과한 입력 모델 → 정규화 입력(식 TL-1). 키 차례는 모델 필드 차례다."""
    data = model.model_dump()
    if "spacing_nm" in data:
        data["spacing_nm"] = round(2 * data["spacing_nm"]) / 2
    for key in ("n_wl", "cell"):
        if key in data:
            data[key] = int(data[key])
    if "v_read" in data:
        data["v_read"] = [float(f"{v:g}") for v in data["v_read"]]  # 생성기가 V_read를 {v:g}로 쓴다
    return data


def canonical(obj: object) -> bytes:
    """정규 JSON(키 정렬, 공백 없음, NaN 없음) UTF-8 바이트(식 TL-1)."""
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode("utf-8")


def cache_key(tool: str, input: dict, child_texts: Sequence[str]) -> str:
    """캐시 키(식 TL-2): sha256 hex. child_texts는 돌리는 차례의 자식 구조 원문(``BatchChild.source_text``)."""
    structures = [hashlib.sha256(text.encode("utf-8")).hexdigest() for text in child_texts]
    doc = {"cache_version": CACHE_VERSION, "tool": tool, "input": input, "structures": structures}
    return hashlib.sha256(canonical(doc)).hexdigest()


def pid_alive(pid: int) -> bool:
    """pid 프로세스가 살아 있는지. Windows는 OpenProcess + GetExitCodeProcess(os.kill(pid, 0)은 Windows에서 프로세스를 끝낸다)."""
    if os.name != "nt":
        try:
            os.kill(pid, 0)
        except (ProcessLookupError, OverflowError):  # OverflowError: pid_t 범위 밖 pid는 있을 수 없다
            return False
        except PermissionError:
            return True
        return True
    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel32.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
    kernel32.OpenProcess.restype = wintypes.HANDLE
    kernel32.GetExitCodeProcess.argtypes = [wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD)]
    kernel32.GetExitCodeProcess.restype = wintypes.BOOL
    kernel32.CloseHandle.argtypes = [wintypes.HANDLE]
    handle = kernel32.OpenProcess(_QUERY_LIMITED, False, pid)
    if not handle:
        return ctypes.get_last_error() == _ACCESS_DENIED  # 볼 권한이 없으면 살아 있다
    try:
        code = wintypes.DWORD()
        return bool(kernel32.GetExitCodeProcess(handle, ctypes.byref(code))) and code.value == _STILL_ACTIVE
    finally:
        kernel32.CloseHandle(handle)


def _holder(path: Path) -> int | None:
    try:
        return int(path.read_text(encoding="ascii").strip())
    except (OSError, ValueError):
        return None


@contextmanager
def key_lock(key_dir: Path) -> Iterator[None]:
    """키 폴더 잠금 ``<key_dir>/.lock``(배타 생성, pid 기록, 끝나면 지움). 살아 있는 pid가 잡고 있으면 Busy, 죽은 pid면 가져간다."""
    path = key_dir / LOCK
    key_dir.mkdir(parents=True, exist_ok=True)
    for _ in range(2):
        try:
            fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            pid = _holder(path)
            if pid is not None and pid_alive(pid):
                raise Busy(path) from None
            path.unlink(missing_ok=True)  # 죽은 프로세스의 잠금
            continue
        break
    else:
        raise Busy(path)  # 지운 사이에 다른 프로세스가 잡았다
    try:
        os.write(fd, str(os.getpid()).encode("ascii"))
    finally:
        os.close(fd)
    try:
        yield
    finally:
        path.unlink(missing_ok=True)


def clear_partial(key_dir: Path) -> None:
    """잠금을 잡은 뒤 result.json 없이 남은 부분 폴더 내용을 지운다(잠금 파일만 남긴다)."""
    for p in key_dir.iterdir():
        if p.name == LOCK:
            continue
        if p.is_dir():
            shutil.rmtree(p)
        else:
            p.unlink()


def read_result(key_dir: Path) -> bytes | None:
    """캐시된 result.json 바이트(없으면 None)."""
    path = key_dir / RESULT
    return path.read_bytes() if path.is_file() else None


def write_result(key_dir: Path, data: bytes) -> Path:
    """result.json을 바이너리로 쓴다(텍스트 모드면 Windows에서 CRLF가 붙는다). 임시 파일 뒤 ``os.replace``."""
    path = key_dir / RESULT
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_bytes(data)
    os.replace(tmp, path)
    return path
