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
    subprocess.run([sys.executable, "-c", code], check=True, stdin=subprocess.DEVNULL)


def test_paosah_imports_only_numpy_scipy():
    code = (
        "import importlib, pkgutil, sys, opentcad.paosah as r\n"
        "for m in pkgutil.walk_packages(r.__path__, 'opentcad.paosah.'):\n"
        "    importlib.import_module(m.name)\n"
        "assert 'devsim' not in sys.modules, 'paosah가 devsim을 불러왔다'\n"
        "bad = [k for k in sys.modules if k.startswith('opentcad') "
        "and k != 'opentcad' and not k.startswith('opentcad.paosah')]\n"
        "assert not bad, f'paosah가 다른 opentcad 모듈을 불러왔다: {bad}'\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True, stdin=subprocess.DEVNULL)


def test_data_layers_do_not_import_devsim():
    code = (
        "import sys, opentcad.results, opentcad.verify, opentcad.report, "
        "opentcad.structure, opentcad.physics.params, opentcad.physics.models, "
        "opentcad.physics.assemble, opentcad.physics.model_create, opentcad.physics.poisson, "
        "opentcad.physics.continuity, opentcad.physics.srh, opentcad.physics.mobility_constant, "
        "opentcad.physics.klaassen, opentcad.physics.current_direction, opentcad.physics.philips_surface, "
        "opentcad.physics.velocity_saturation, opentcad.physics.element_continuity, "
        "opentcad.physics.contacts, opentcad.physics.interfaces, "
        "opentcad.structure.box_mesh, opentcad.units, opentcad.verify.cards_nano\n"
        "assert 'devsim' not in sys.modules, '데이터 레이어가 devsim을 불러왔다'\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True, stdin=subprocess.DEVNULL)


def test_opentcad_never_imports_python_packages():
    """devsim을 불러온 뒤 opentcad의 모든 모듈을 import해도 devsim.python_packages는 불러오지 않는다(IS-1)."""
    code = (
        "import importlib, pkgutil, sys\n"
        "from opentcad.engine import load_devsim\n"
        "load_devsim()\n"
        "import opentcad\n"
        "names = [m.name for m in pkgutil.walk_packages(opentcad.__path__, 'opentcad.')]\n"
        "assert names, 'opentcad 모듈을 찾지 못했다'\n"
        "for name in names:\n"
        "    importlib.import_module(name)\n"
        "bad = sorted(k for k in sys.modules if k.startswith('devsim.python_packages'))\n"
        "assert not bad, f'opentcad가 devsim.python_packages를 불러왔다: {bad}'\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True, stdin=subprocess.DEVNULL)
