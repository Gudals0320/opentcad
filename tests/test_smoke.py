import subprocess
import sys

from opentcad.engine import load_devsim


def test_devsim_loads_pinned_version():
    devsim = load_devsim()
    assert hasattr(devsim, "solve")


def test_refsolver_imports_only_numpy_scipy():
    code = (
        "import importlib, pkgutil, sys, opentcad.refsolver as r\n"
        "for m in pkgutil.walk_packages(r.__path__, 'opentcad.refsolver.'):\n"
        "    importlib.import_module(m.name)\n"
        "assert 'devsim' not in sys.modules, 'refsolver가 devsim을 불러왔다'\n"
        "bad = [k for k in sys.modules if k.startswith('opentcad') "
        "and k != 'opentcad' and not k.startswith('opentcad.refsolver')]\n"
        "assert not bad, f'refsolver가 다른 opentcad 모듈을 불러왔다: {bad}'\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def test_data_layers_do_not_import_devsim():
    code = (
        "import sys, opentcad.results, opentcad.verify, opentcad.report, "
        "opentcad.structure, opentcad.physics.params, opentcad.physics.models, "
        "opentcad.units\n"
        "assert 'devsim' not in sys.modules, '데이터 레이어가 devsim을 불러왔다'\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True)
