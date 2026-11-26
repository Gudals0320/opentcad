"""DEVSIM 원본 예제: 위치 확인과 이 환경에서의 실행.

DEVSIM 저장소에는 v2.12.0 태그가 없다. PyPI devsim 2.12.0(2026-11-16)은 GitHub 릴리스 v2.12.0rc2
(커밋 ed66f03)에서 나왔고, 그 태그의 lib/devsim/python_packages가 설치된 파일과 같다(아래 시험).
density gradient와 3D MOSFET 예제는 이 저장소에 없고 별도 저장소에 있다(버전 태그 없음):
  - devsim/devsim_density_gradient (커밋 58bc1bb): test_1d.py, test_2d.py, moscap2d.msh
  - devsim/devsim_3dmos (커밋 405b058): ieee/mos90.py 등, Cubit 메쉬(msh 2.2)와 pandas 필요
필요한 곳: 2단계(원본 예제와 상대 1e-6 일치), 3단계(2D MOS), 5단계(Gmsh 3D), 6단계(density gradient, 3D MOSFET).

저장소를 저장소 밖 임시 폴더에 받는다(git, 네트워크 필요. tests/_devsim_src.py). 이미 받은 폴더가 있으면
OPENTCAD_DEVSIM_SRC, OPENTCAD_DEVSIM_DG_SRC 환경 변수로 알려 준다. 받을 수 없으면 건너뛴다.
예제는 tmp 폴더에 복사해서 돌린다(원본 폴더에 결과 파일을 남기지 않는다).
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import _devsim_src
import pytest

pytestmark = pytest.mark.slow

EXAMPLES = {
    # 이름: (저장소 안 폴더, 스크립트, 실행 뒤 생겨야 할 파일)
    "diode_1d": ("examples/diode", "diode_1d.py", "diode_1d.dat"),
    "diode_2d": ("examples/diode", "diode_2d.py", None),
    "mos_2d": ("testing", "mos_2d.py", "mos_2d_dd.msh"),
    "gmsh_mos2d": ("examples/mobility", "gmsh_mos2d.py", "gmsh_mos2d_dd.dat"),
    "gmsh_diode3d": ("examples/diode", "gmsh_diode3d.py", "gmsh_diode3d_dd.msh"),
}


@pytest.fixture(scope="module")
def devsim_src() -> Path:
    src = _devsim_src.devsim_src()
    if src is None:
        pytest.skip("저장소를 받을 수 없다: DEVSIM v2.12.0rc2(OPENTCAD_DEVSIM_SRC)")
    return src


@pytest.fixture(scope="module")
def dg_src() -> Path:
    src = _devsim_src.dg_src()
    if src is None:
        pytest.skip("저장소를 받을 수 없다: density gradient(OPENTCAD_DEVSIM_DG_SRC)")
    return src


def _run(script: str, cwd: Path, *args: str, timeout: int = 900) -> subprocess.CompletedProcess:
    env = dict(os.environ, MPLBACKEND="Agg")
    return subprocess.run([sys.executable, script, *args], cwd=cwd, env=env, capture_output=True, text=True, timeout=timeout,
                          stdin=subprocess.DEVNULL)


def test_python_packages_match_installed(devsim_src):
    """v2.12.0rc2 태그의 python_packages가 설치된 devsim 2.12.0의 것과 같다(줄바꿈 차이만 무시).

    2단계에서 "원본"으로 삼을 코드가 설치본과 같음을 보장한다.
    """
    import devsim

    installed = Path(devsim.__file__).parent / "python_packages"
    source = devsim_src / "lib" / "devsim" / "python_packages"
    names = sorted(p.name for p in installed.glob("*.py"))
    assert names == sorted(p.name for p in source.glob("*.py"))
    for name in names:
        a = (installed / name).read_bytes().replace(b"\r\n", b"\n")
        b = (source / name).read_bytes().replace(b"\r\n", b"\n")
        assert a == b, name


def test_example_locations(devsim_src, dg_src):
    """1D 다이오드, 2D MOS, 3D(Gmsh 다이오드·3D MOS geo), density gradient 예제가 있는 자리."""
    for sub, script, _ in EXAMPLES.values():
        assert (devsim_src / sub / script).is_file(), script
    assert (devsim_src / "testing" / "mos_2d_create.py").is_file()
    assert (devsim_src / "examples" / "mobility" / "gmsh_mos2d_create.py").is_file()
    assert (devsim_src / "testing" / "gmsh_mos3d.geo").is_file()  # 3D MOS 형상(Gmsh geo)
    for name in ("test_1d.py", "test_2d.py", "dg_physics.py", "moscap2d.msh"):
        assert (dg_src / name).is_file(), name


@pytest.mark.parametrize("name", sorted(EXAMPLES))
def test_run_devsim_example(devsim_src, tmp_path, name):
    """원본 예제가 이 환경(devsim 2.12.0 + mkl, Windows)에서 오류 없이 끝나고 결과 파일을 쓴다."""
    sub, script, product = EXAMPLES[name]
    work = tmp_path / name
    shutil.copytree(devsim_src / sub, work)
    p = _run(script, work)
    assert p.returncode == 0, (p.stdout + p.stderr)[-3000:]
    if product:
        assert (work / product).stat().st_size > 0
    if name == "diode_1d":
        top = [line.split("\t") for line in p.stdout.splitlines() if line.startswith("top\t")]
        assert float(top[-1][1]) == pytest.approx(0.5) and float(top[-1][4]) > 0


def test_run_density_gradient_1d(dg_src, tmp_path):
    """density gradient 1D 예제(MOS 커패시터, 1.5 nm 산화막, 전자)가 이 환경에서 끝나고 PDF 그림을 쓴다."""
    work = tmp_path / "dg"
    shutil.copytree(dg_src, work, ignore=shutil.ignore_patterns(".git"))
    p = _run("test_1d.py", work, "1.5", "Electrons", "out.pdf")
    assert p.returncode == 0, (p.stdout + p.stderr)[-3000:]
    assert (work / "out.pdf").stat().st_size > 0
