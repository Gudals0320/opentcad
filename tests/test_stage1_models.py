"""1D 실행의 모델 토글: srh 끄기, Klaassen 이동도, 파라미터 덮어쓰기가 ``sim run`` 경로(run_structure)로 돈다.

기준은 examples/diode1d.yaml과 같은 구조(1 um, 접합 0.5 um, 양쪽 1e17 cm^-3)이고, 순방향 스윕만 0-0.6 V(0.1 V 간격)로
줄였다. 켠 srh·상수 이동도 기준 전류는 고정본 tests/data/stage1_baseline/forward.iv.csv에서 읽는다.

Klaassen 실행은 background 도핑을 더한다: 각 쪽에 반대 종류를 1e5 cm^-3(acceptor는 [0.5 um, 1 um],
donor는 [0 um, 0.5 um])로 깔아 어느 노드의 donor·acceptor도 0이 아니게 한다. 원본 식(Klaassen.py)이 한 종류가 0인
노드에서 0으로 나누므로(klaassen.md), 구조 검사가 도핑이 영역을 덮지 않는 구조를 거부한다. 이 값은 run/·physics/가
아니라 시험 구조에만 있다.
"""

from __future__ import annotations

import copy
import csv
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.engine import load_devsim, set_precision
from opentcad.physics import assemble
from opentcad.results import load_run
from opentcad.run import run_structure
from opentcad.run.device import build_device, structure_spec
from opentcad.structure import validate_structure

ROOT = Path(__file__).resolve().parent.parent
EXAMPLE = ROOT / "examples" / "diode1d.yaml"
BASELINE = ROOT / "tests" / "data" / "stage1_baseline" / "forward.iv.csv"

# Klaassen 실행에 더하는 background 도핑(모듈 docstring 참고).
BACKGROUND = [
    {"region": "si", "species": "acceptor", "profile": "uniform", "conc": 1e5, "x": ["0.5 um", "1 um"]},
    {"region": "si", "species": "donor", "profile": "uniform", "conc": 1e5, "x": ["0 um", "0.5 um"]},
]


@pytest.fixture
def ds():
    devsim = load_devsim()
    devsim.reset_devsim()
    yield devsim
    set_precision(devsim, False)
    devsim.reset_devsim()


def baseline_current(voltage: float) -> float:
    """고정본 순방향 스윕에서 anode 전체 전류(A/cm^2)."""
    with BASELINE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            if abs(float(row["V_anode"]) - voltage) < 1e-9:
                return float(row["I_anode"])
    raise AssertionError(f"고정본에 {voltage} V 점이 없다")


def make_structure(*, models: list[str], params: dict | None = None, background: bool = False):
    data = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    data["physics"]["models"] = models
    if params is not None:
        data["physics"]["params"] = params
    if background:
        data["doping"] = data["doping"] + copy.deepcopy(BACKGROUND)
    data["solve"] = [{"name": "forward", "sweep": {"contact": "anode", "from": "0 V", "to": "0.6 V", "step": "0.1 V"}}]
    return validate_structure(data, "test")


def solve(structure, out: Path) -> Path:
    run_structure(structure, out, source_text="")
    return out


def anode_current(run, voltage: float) -> float:
    forward = run.sweeps["forward"]
    k = int(np.argmin(np.abs(forward.columns["V_anode"] - voltage)))
    assert forward.columns["V_anode"][k] == pytest.approx(voltage, abs=1e-9)
    return float(forward.columns["I_anode"][k])


KLAASSEN_MODELS = ["poisson", "continuity", "srh", "mobility.klaassen"]
SI_PARAMS = {"taun": "1e-7 s", "taup": "1e-7 s"}


@pytest.fixture(scope="module")
def no_srh_run(tmp_path_factory):
    structure = make_structure(models=["poisson", "continuity", "mobility.constant"])
    return load_run(solve(structure, tmp_path_factory.mktemp("nosrh") / "run"))


@pytest.fixture(scope="module")
def klaassen_run(tmp_path_factory):
    structure = make_structure(models=KLAASSEN_MODELS, params=copy.deepcopy({"Si": SI_PARAMS}), background=True)
    return load_run(solve(structure, tmp_path_factory.mktemp("klaassen") / "run"))


@pytest.fixture(scope="module")
def override_run(tmp_path_factory):
    structure = make_structure(
        models=KLAASSEN_MODELS, params={"Si": {**SI_PARAMS, "mu_max_e": 1000}}, background=True
    )
    return load_run(solve(structure, tmp_path_factory.mktemp("override") / "run"))


def test_srh_off_run_is_ok_and_current_differs(no_srh_run):
    """(a) srh를 끈 실행도 모든 스윕이 ok이고, 0.2 V 전류가 srh를 켠 고정본과 상대 1% 넘게 다르다."""
    assert no_srh_run.meta["status"] == "ok"
    assert all(sweep.status == "ok" for sweep in no_srh_run.sweeps.values())
    current, base = anode_current(no_srh_run, 0.2), baseline_current(0.2)
    print(f"srh 끔 I_anode(0.2 V) = {current:.6e}, srh 켬(고정본) = {base:.6e}, 상대차 = {abs(current / base - 1):.3e}")
    assert abs(current / base - 1) > 0.01


def test_srh_off_generation_is_zero_in_assembly(ds):
    """(a') 같은 명세를 프로세스 안에서 조립하면 ElectronGeneration·HoleGeneration 값이 모두 0이다."""
    structure = make_structure(models=["poisson", "continuity", "mobility.constant"])
    spec = structure_spec(structure)
    build_device(ds, structure, spec)
    assemble.potential_only(ds, spec)
    assemble.drift_diffusion(ds, spec)
    # 평형 초기값은 n*p = n_i^2라 SRH U도 0이므로, 전자 농도를 키워 srh를 켠 조립이면 0이 아니게 만든 뒤 본다.
    electrons = np.asarray(ds.get_node_model_values(device=spec.device, region="si", name="Electrons"))
    ds.set_node_values(device=spec.device, region="si", name="Electrons", values=(2.0 * electrons).tolist())
    for name in ("ElectronGeneration", "HoleGeneration"):
        values = np.asarray(ds.get_node_model_values(device=spec.device, region="si", name=name))
        assert values.size and not values.any(), name
    assert "ElectronGeneration:Electrons" in ds.get_node_model_list(device=spec.device, region="si")


def test_srh_off_usrh_field_is_zero_at_every_point(no_srh_run):
    """(d) srh를 끈 결과 파일의 모든 점에서 USRH 필드가 0이다."""
    points = no_srh_run.sweeps["forward"].columns["point"].tolist()
    assert points == list(range(7))
    for point in points:
        usrh = no_srh_run.fields("forward", point).node["si"]["USRH"]
        assert usrh.size and not np.any(usrh), point


def test_klaassen_run_records_parameters_and_changes_current(klaassen_run, no_srh_run):
    """(b) Klaassen 실행: 모든 스위프 ok, run.json에 Klaassen 31개(출처 Klaassen.py)와 mu_n·mu_p(값은 상수 이동도 실행과 같다), 0.6 V 전류가 상수 이동도와 다르다."""
    assert klaassen_run.meta["status"] == "ok"
    assert all(sweep.status == "ok" for sweep in klaassen_run.sweeps.values())
    params = klaassen_run.meta["parameters"]["Si"]
    klaassen = {name for name, p in params.items() if "Klaassen.py:" in p["source"]}
    assert len(klaassen) == 31
    assert {"mu_n", "mu_p"} <= set(params)
    constant = no_srh_run.meta["parameters"]["Si"]
    for name in ("mu_n", "mu_p"):
        assert params[name]["value"] == constant[name]["value"] > 0, name
    current, base = anode_current(klaassen_run, 0.6), baseline_current(0.6)
    print(f"Klaassen I_anode(0.6 V) = {current:.6e}, 상수 이동도(고정본) = {base:.6e}")
    assert current != base and abs(current / base - 1) > 1e-6


def test_klaassen_parameter_override_is_recorded_and_changes_current(klaassen_run, override_run):
    """(c) Klaassen에서 mu_max_e를 덮어쓰면 출처가 input:physics.params이고 전류가 (b)와 다르다."""
    param = override_run.meta["parameters"]["Si"]["mu_max_e"]
    assert param["value"] == 1000.0 and param["source"] == "input:physics.params"
    assert klaassen_run.meta["parameters"]["Si"]["mu_max_e"]["source"].startswith("DEVSIM 2.12.0")
    current, base = anode_current(override_run, 0.6), anode_current(klaassen_run, 0.6)
    print(f"mu_max_e = 1000: I_anode(0.6 V) = {current:.6e}, 기본 {base:.6e}")
    assert current != base
