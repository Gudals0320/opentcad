import subprocess
import sys

from opentcad.engine import load_devsim


def test_devsim_loads_pinned_version():
    devsim = load_devsim()
    assert hasattr(devsim, "solve")


def test_refsolver_does_not_import_devsim():
    code = (
        "import sys, opentcad.refsolver; "
        "assert 'devsim' not in sys.modules, 'refsolver가 devsim을 불러왔다'"
    )
    subprocess.run([sys.executable, "-c", code], check=True)
