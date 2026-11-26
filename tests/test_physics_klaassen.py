"""physics/klaassen.py 등가 시험: 원본 Klaassen_Mobility와 옮긴 create_klaassen이 같은 상태를 만든다.

소자 o에는 원본을, 소자 n에는 옮긴 함수를 부르고 `_equiv.snapshot`을 비트 단위로 비교한다.
공통 선행 상태(해·Donors·Acceptors·SetSiliconParameters)는 `_equiv.seed`가 두 소자에 같은 값으로 깐다.
"""

from __future__ import annotations

import subprocess
import sys

import numpy as np
import pytest
from _equiv import assert_same, devices_1d, seed, snapshot

from opentcad.engine import load_devsim, set_precision
from opentcad.physics import klaassen, params

DEVICES = ("o", "n")
DOPING_FLOOR = 1e5  # cm^-3. Klaassen은 Donors·Acceptors가 0이면 Z_D·Z_A에서 0으로 나눈다(klaassen.md 가정 절)
MODELS = ("mobility.klaassen", "mobility.philips_surface", "velocity_saturation.philips")


@pytest.fixture
def ds():
    """시작과 끝에 reset. 끝에서는 정밀도 파라미터도 먼저 꺼 같은 프로세스의 뒤 시험이 double로 돈다."""
    devsim = load_devsim()
    devsim.reset_devsim()
    yield devsim
    set_precision(devsim, False)
    devsim.reset_devsim()


@pytest.fixture
def old(ds):
    """원본 모듈(소자 o에 쓴다). 원본은 모듈 수준에서 devsim 함수를 가져오므로 devsim을 불러온 뒤에 가져온다."""
    from devsim.python_packages import Klaassen

    return Klaassen


def _setup(ds):
    """1D 소자 둘. seed의 0 도핑은 하한 DOPING_FLOOR로 올린다(원본 Klaassen_Mobility는 0 도핑을 계산하지 못한다)."""
    devices_1d(ds)
    for device in DEVICES:
        seed(ds, device, "r")
        for name in ("Donors", "Acceptors"):
            values = np.maximum(ds.get_node_model_values(device=device, region="r", name=name), DOPING_FLOOR)
            ds.set_node_values(device=device, region="r", name=name, values=values.tolist())


def _same(ds):
    assert_same(snapshot(ds, "o"), snapshot(ds, "n"))


def test_equiv_klaassen_with_original_parameters(ds, old):
    """양쪽에 원본 Set_Mobility_Parameters를 넣고 o에 Klaassen_Mobility, n에 create_klaassen을 부른다."""
    _setup(ds)
    for device in DEVICES:
        old.Set_Mobility_Parameters(device, "r")
    old.Klaassen_Mobility("o", "r")
    klaassen.create_klaassen(ds, "n", "r")
    snap = snapshot(ds, "n")
    for key in (
        "region/r/node/mu_bulk_e_Node",
        "region/r/node/mu_bulk_h_Node:Holes",
        "region/r/node/N_e_sc_eff:Electrons",
        "region/r/edge/mu_bulk_e",
        "region/r/edge/mu_bulk_e:Electrons@n0",
        "region/r/edge/mu_bulk_h:Holes@n1",
    ):
        assert key in snap
    assert klaassen.ELECTRON == "mu_bulk_e"
    assert klaassen.HOLE == "mu_bulk_h"
    _same(ds)


def test_bulk_mobility_between_limits_at_doped_nodes(ds):
    """도핑 1e17 노드의 mu_bulk_e_Node는 mu_min_e와 mu_max_e 사이, mu_bulk_h_Node는 mu_min_h와 mu_max_h 사이다."""
    _setup(ds)
    resolved = params.resolve_material("Si", models=MODELS)
    for name, value in params.devsim_parameters("Si", resolved, 300).items():
        ds.set_parameter(device="n", region="r", name=name, value=value)
    klaassen.create_klaassen(ds, "n", "r")
    donors = np.asarray(ds.get_node_model_values(device="n", region="r", name="Donors"))
    mu_e = np.asarray(ds.get_node_model_values(device="n", region="r", name="mu_bulk_e_Node"))
    mu_h = np.asarray(ds.get_node_model_values(device="n", region="r", name="mu_bulk_h_Node"))
    doped = donors == 1e17
    assert doped.any()
    assert np.all((mu_e[doped] > resolved["mu_min_e"].value) & (mu_e[doped] < resolved["mu_max_e"].value))
    acceptors = np.asarray(ds.get_node_model_values(device="n", region="r", name="Acceptors"))
    doped_p = acceptors == 1e17
    assert doped_p.any()
    assert np.all((mu_h[doped_p] > resolved["mu_min_h"].value) & (mu_h[doped_p] < resolved["mu_max_h"].value))


def test_equiv_klaassen_with_params_table(ds, old):
    """n에는 원본 Set_Mobility_Parameters 대신 params.devsim_parameters의 모델 값 49개를 set_parameter로 넣는다."""
    _setup(ds)
    old.Set_Mobility_Parameters("o", "r")
    resolved = params.resolve_material("Si", models=MODELS)
    table = params.devsim_parameters("Si", resolved, 300)
    specs = params.MATERIALS["Si"]
    model_values = {name: value for name, value in table.items() if name in specs and specs[name].model is not None}
    assert len(model_values) == 49
    for name, value in model_values.items():
        ds.set_parameter(device="n", region="r", name=name, value=value)
    old.Klaassen_Mobility("o", "r")
    klaassen.create_klaassen(ds, "n", "r")
    _same(ds)


def test_import_does_not_load_devsim():
    """`opentcad.physics.klaassen`을 새 프로세스에서 가져와도 devsim이 로드되지 않는다."""
    code = "import sys, opentcad.physics.klaassen; assert 'devsim' not in sys.modules"
    result = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr
