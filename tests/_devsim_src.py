"""DEVSIM 원본 저장소 받기: tests/stage2(MOS 예제 메쉬)와 tests/libs(원본 예제 실행)가 함께 쓴다.

찾는 순서: 환경 변수(OPENTCAD_DEVSIM_SRC, OPENTCAD_DEVSIM_DG_SRC, OPENTCAD_DEVSIM_3DMOS_SRC) → 임시 폴더에 받아 둔 것 → 그 폴더에 새로 받기
(git, 네트워크 필요). 받지 못하면 None을 돌려주고, 부르는 쪽이 실패·건너뛰기를 정한다.
한쪽이 받아 두면 다른 쪽이 같은 폴더를 쓴다. 이 모듈은 표준 라이브러리만 import한다(stage2 하위 프로세스도 불러온다).
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from collections.abc import Callable
from pathlib import Path

DEVSIM_REPO = "https://github.com/devsim/devsim.git"
DEVSIM_TAG = "v2.12.0rc2"
DG_REPO = "https://github.com/devsim/devsim_density_gradient.git"
DG_COMMIT = "58bc1bb471826cba97e8102adb2d3e5350bfabd3"
DMOS_REPO = "https://github.com/devsim/devsim_3dmos.git"
DMOS_COMMIT = "405b05806c7f8843e21589eccb59024334367cab"


def _git(*args: str, cwd: Path | None = None) -> None:
    subprocess.run(
        ["git", *args], cwd=cwd, check=True, capture_output=True, text=True, timeout=600, stdin=subprocess.DEVNULL
    )


def _checkout(env_var: str, folder: str, fetch: Callable[[Path], None]) -> Path | None:
    given = os.environ.get(env_var)
    if given:
        return Path(given)
    dst = Path(tempfile.gettempdir()) / folder
    if (dst / ".git").exists():
        return dst
    shutil.rmtree(dst, ignore_errors=True)
    try:
        fetch(dst)
    except (OSError, subprocess.SubprocessError):
        shutil.rmtree(dst, ignore_errors=True)
        return None
    return dst


def devsim_src() -> Path | None:
    """DEVSIM v2.12.0rc2 저장소(%TEMP%/opentcad-devsim-v2.12.0rc2, git clone --depth 1 --branch v2.12.0rc2)."""

    def fetch(dst: Path) -> None:
        _git("clone", "--depth", "1", "--branch", DEVSIM_TAG, DEVSIM_REPO, str(dst))

    return _checkout("OPENTCAD_DEVSIM_SRC", f"opentcad-devsim-{DEVSIM_TAG}", fetch)


def _commit_fetch(repo: str, commit: str) -> Callable[[Path], None]:
    """커밋 하나를 깊이 1로 받는 fetch(버전 태그가 없는 저장소용)."""

    def fetch(dst: Path) -> None:
        dst.mkdir(parents=True)
        _git("init", "-q", cwd=dst)
        _git("fetch", "--depth", "1", repo, commit, cwd=dst)
        _git("checkout", "-q", "FETCH_HEAD", cwd=dst)

    return fetch


def dg_src() -> Path | None:
    """density gradient 저장소(버전 태그 없음, 커밋 DG_COMMIT 고정. %TEMP%/opentcad-devsim-dg-58bc1bb)."""
    return _checkout("OPENTCAD_DEVSIM_DG_SRC", f"opentcad-devsim-dg-{DG_COMMIT[:7]}", _commit_fetch(DG_REPO, DG_COMMIT))


def dmos_src() -> Path | None:
    """devsim_3dmos 저장소(커밋 DMOS_COMMIT 고정. %TEMP%/opentcad-devsim-3dmos-405b058, 약 184 MB)."""
    return _checkout("OPENTCAD_DEVSIM_3DMOS_SRC", f"opentcad-devsim-3dmos-{DMOS_COMMIT[:7]}", _commit_fetch(DMOS_REPO, DMOS_COMMIT))
