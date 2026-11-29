"""2D 실행: 명시 메쉬 선·공기 두르기·조립, 빈 전극 검사(D-7), 고정 바이어스 램프(D-9, D-10), 2D 필드 점 선택(D-11).

스모크 소자(tests/data/stage3/mosfet2d_smoke.yaml, 세션 fixture ``stage3_smoke_run``, 약 15 s)와
아주 작은 소자(mosfet2d_tiny.yaml, 약 1 s)를 실제 DEVSIM으로 푼다. 반분 메쉬 실행은 할 일 11 시험이 덮는다.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.results import extraction, load_run
from opentcad.run import run_structure, runner
from opentcad.run.device import build_device, structure_spec
from opentcad.structure import axis_nodes, load_structure, validate_structure

DATA = Path(__file__).resolve().parent / "data" / "stage3"
SMOKE = DATA / "mosfet2d_smoke.yaml"
TINY = DATA / "mosfet2d_tiny.yaml"
CONTACTS = ("gate", "source", "drain", "body")


def expected_contact_nodes(structure) -> dict[str, int]:
    """전극 구간 안의 축 노드 수(복제 예측)."""
    nodes = axis_nodes(structure)
    out = {}
    for c in structure.contacts:
        axis = "x" if isinstance(c.x, tuple) else "y"
        lo, hi = getattr(c, axis)
        tol = 1e-9 * 3e-4
        out[c.name] = int(np.count_nonzero((nodes[axis] >= lo - tol) & (nodes[axis] <= hi + tol)))
    return out


def read_log(path: Path) -> list[dict]:
    with (path / "solver_log.csv").open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


@pytest.fixture(scope="module")
def tiny_run(tmp_path_factory) -> Path:
    out = tmp_path_factory.mktemp("tiny") / "mosfet-2d-tiny"
    return run_structure(load_structure(TINY), out, source_text=TINY.read_text(encoding="utf-8"), threads=1)


@pytest.fixture(scope="module")
def two_bias_run(tmp_path_factory) -> Path:
    data = yaml.safe_load(TINY.read_text(encoding="utf-8"))
    data["solve"][0]["bias"] = {"drain": "0.05 V", "body": "-0.1 V"}
    out = tmp_path_factory.mktemp("two-bias") / "mosfet-2d-tiny"
    return run_structure(validate_structure(data, "two-bias"), out, source_text="", threads=1)


# 메쉬 ---------------------------------------------------------------------


def check_mesh(path: Path, yaml_path: Path, n_si: int) -> None:
    run = load_run(path)
    structure = load_structure(yaml_path)
    assert set(run.mesh.regions) == {"si", "ox"}  # 공기 영역은 결과에 쓰지 않는다
    nodes = axis_nodes(structure)
    for name, region in run.mesh.regions.items():
        assert region.coords.shape[1] == 2
        assert region.elements.ndim == 2 and region.elements.shape[1] == 3
        assert region.elements.max() < len(region.coords)
    assert len(run.mesh.regions["si"].coords) == n_si == len(nodes["x"]) * int(np.count_nonzero(nodes["y"] >= 0.0))
    assert np.all(run.mesh.regions["ox"].static["NetDoping"] == 0.0)
    n_nodes = {c["name"]: c["n_nodes"] for c in run.meta["mesh"]["contacts"]}
    assert n_nodes == expected_contact_nodes(structure)
    assert [c["type"] for c in run.meta["mesh"]["contacts"]] == ["oxide", "ohmic", "ohmic", "ohmic"]


def test_smoke_mesh_regions_contacts_and_no_air(stage3_smoke_run):
    check_mesh(stage3_smoke_run, SMOKE, 61 * 31)


def test_tiny_mesh_regions_contacts_and_no_air(tiny_run):
    check_mesh(tiny_run, TINY, 33 * 14)


# I-V·점 번호 ----------------------------------------------------------------


def test_iv_columns_points_and_gate_current(stage3_smoke_run):
    run = load_run(stage3_smoke_run)
    with (stage3_smoke_run / "idvg.iv.csv").open(encoding="utf-8", newline="") as fh:
        header = next(csv.reader(fh))
    assert header[:8] == ["point", "V_gate", "V_source", "V_drain", "V_body", "In_gate", "Ip_gate", "I_gate"]
    cols = run.sweeps["idvg"].columns
    assert cols["point"].tolist() == list(range(15))
    assert all(np.all(cols[f"{k}_gate"] == 0.0) for k in ("In", "Ip", "I"))  # D-8: 산화막 전극 전류는 정확히 0
    assert all(cols[f"V_{c}"][0] == 0.0 for c in CONTACTS)  # 점 0은 모든 전극 0 V
    assert cols["V_drain"][1] == 0.05 and cols["V_gate"][1] == 0.0  # 점 1: 고정 바이어스 + 스윕 전극 = from
    assert np.all(cols["V_drain"][1:] == 0.05)
    decl = run.meta["sweeps"][0]
    assert decl["n_requested"] == 15 and decl["n_converged"] == 15
    assert decl["bias"] == {"drain": 0.05} and decl["step"] is None and decl["to"] == 2.55
    assert [s["to"] for s in decl["segments"]] == [0.7, 0.9, 2.55]


def test_field_points_are_zero_kstar_and_last(stage3_smoke_run):
    run = load_run(stage3_smoke_run)
    cols = run.sweeps["idvg"].columns
    rows = cols["point"] >= 1
    vg, i_d = cols["V_gate"][rows], cols["I_drain"][rows]
    k = extraction.mobility_point(vg, vg, i_d, extraction.critical_current(run.device["L"]))
    assert k is not None
    k_star = k + 1  # 격자 번호 -> point 번호(고정 바이어스가 있어 +1)
    assert run.meta["sweeps"][0]["field_points"] == [0, k_star, 14]
    assert sorted(p.name for p in (stage3_smoke_run / "fields" / "idvg").iterdir()) == [
        f"{p:04d}.npz" for p in (0, k_star, 14)
    ]
    assert run.meta["diagnostics"] is None
    fields = run.fields("idvg", 0)
    assert set(fields.node["si"]) == {"Potential", "Electrons", "Holes", "USRH"}
    assert set(fields.node["ox"]) == {"Potential"} and set(fields.edge["ox"]) == {"ElectricField"}


def test_equilibrium_and_kcl(stage3_smoke_run):
    cols = load_run(stage3_smoke_run).sweeps["idvg"].columns
    assert max(abs(cols[f"I_{c}"][0]) for c in CONTACTS) <= 5e-10
    total = sum(cols[f"I_{c}"] for c in CONTACTS)
    mask = np.abs(cols["I_drain"]) >= 1e-12
    assert mask.sum() >= 10
    assert np.max(np.abs(total[mask]) / np.abs(cols["I_drain"][mask])) <= 1e-3


def test_meta_units_device_parameters(stage3_smoke_run):
    meta = load_run(stage3_smoke_run).meta
    assert meta["units"]["terminal_current"] == "A/cm"
    assert meta["units"]["edge_current_density"] == "A/cm^2"
    assert meta["device"]["kind"] == "mosfet"
    assert meta["device"]["L"] == pytest.approx(2e-4, rel=1e-12)
    assert meta["device"]["t_ox"] == pytest.approx(1e-6, rel=1e-12)
    assert meta["device"]["C_ox"] == pytest.approx(3.4515e-7, rel=1e-12)
    assert set(meta["parameters"]) == {"Si", "SiO2"}
    assert meta["solver_settings"]["mesh"] == "base" and meta["role"] == "primary"


def test_solver_log_records_drain_ramp_as_point_1(stage3_smoke_run):
    rows = [r for r in read_log(stage3_smoke_run) if r["sweep"] == "idvg" and r["region"] == ""]
    point1 = [r for r in rows if r["point"] == "1"]
    assert [(r["contact"], r["bias"], r["converged"]) for r in point1] == [("drain", "0.050000000000000003", "true")]


# 고정 바이어스 둘 ---------------------------------------------------------------


def test_two_fixed_biases_ramp_in_order(two_bias_run):
    run = load_run(two_bias_run)
    cols = run.sweeps["idvg"].columns
    assert run.meta["status"] == "ok"
    assert cols["point"].tolist() == [0, 1, 2, 3]
    assert cols["V_drain"][1] == 0.05 and cols["V_body"][1] == -0.1 and cols["V_gate"][1] == 0.0
    assert np.all(cols["V_body"][1:] == -0.1)
    rows = [r for r in read_log(two_bias_run) if r["sweep"] == "idvg" and r["region"] == ""]
    point1 = [r for r in rows if r["point"] == "1"]
    assert [(r["contact"], r["bias"], r["converged"]) for r in point1] == [("body", "-0.10000000000000001", "true")]
    drain = [r for r in rows if r["contact"] == "drain"]
    assert drain and all(r["point"] == "" for r in drain)  # 앞 전극 램프는 point가 빈 칸
    assert run.meta["sweeps"][0]["n_requested"] == 4


def test_tiny_without_crossing_leaves_field_point_diagnostic(tiny_run):
    meta = load_run(tiny_run).meta
    assert meta["status"] == "ok"
    assert meta["sweeps"][0]["field_points"] == [0, 3]
    assert meta["diagnostics"]["field_point"]["sweep"] == "idvg"
    assert "I_crit 교차 없음" in meta["diagnostics"]["field_point"]["reason"]


def test_kstar_one_point_before_crossing_is_stored(tmp_path):
    """성긴 게이트 간격: 처음 I_crit 교차는 점 3이고 k*는 직전 점 2라, 점 2의 필드를 한 점 늦게 써야 한다(D-11)."""
    data = yaml.safe_load(TINY.read_text(encoding="utf-8"))
    data["solve"][0]["sweep"] = {
        "contact": "gate",
        "from": "0 V",
        "segments": [{"to": "0.9 V", "step": "0.9 V"}, {"to": "4.5 V", "step": "3.6 V"}],
    }
    out = run_structure(validate_structure(data, "late-kstar"), tmp_path / "late", source_text="", threads=1)
    run = load_run(out)
    cols = run.sweeps["idvg"].columns
    rows = cols["point"] >= 1
    vg, i_d = cols["V_gate"][rows], cols["I_drain"][rows]
    k = extraction.mobility_point(vg, vg, i_d, extraction.critical_current(run.device["L"]))
    assert run.meta["status"] == "ok" and cols["point"].tolist() == [0, 1, 2, 3]
    assert i_d.tolist().index(next(i for i in i_d if i >= extraction.critical_current(run.device["L"]))) == 2  # 교차는 점 3
    assert k == 1  # 격자 번호 1 = 점 2(0.9 V)
    assert run.meta["sweeps"][0]["field_points"] == [0, 2, 3]
    assert sorted(p.name for p in (out / "fields" / "idvg").iterdir()) == ["0000.npz", "0002.npz", "0003.npz"]
    assert run.meta["diagnostics"] is None


def test_gate_solve_exception_keeps_converged_fixed_bias_point(tmp_path, monkeypatch):
    """첫 게이트 solve가 예외를 던져도 이미 수렴한 고정 바이어스 점 1의 I-V 행은 남는다(D-9, D-10)."""
    original = runner.ramp

    def gate_error(solve_at, start, targets, **kw):
        if kw["first_point"] == 2:

            def fail(_value):
                raise RuntimeError("QA: gate solve after converged drain")

            solve_at = fail
        return original(solve_at, start, targets, **kw)

    monkeypatch.setattr(runner, "ramp", gate_error)
    out = tmp_path / "gate-error"
    with pytest.raises(RuntimeError, match="QA: gate solve after converged drain"):
        run_structure(load_structure(TINY), out, source_text=TINY.read_text(encoding="utf-8"), threads=1)
    run = load_run(out)
    assert run.meta["status"] == "failed"
    assert run.meta["sweeps"][0]["status"] == "failed"
    assert run.meta["sweeps"][0]["n_converged"] == 2
    assert run.sweeps["idvg"].columns["point"].tolist() == [0, 1]
    assert run.meta["sweeps"][0]["field_points"] == [0]
    drain = [r for r in read_log(out) if r["contact"] == "drain" and r["point"] == "1" and r["region"] == ""]
    assert [r["converged"] for r in drain] == ["true"]


# 빈 전극 검사(D-7) ------------------------------------------------------------


class _SourceWithoutNodes:
    """devsim 모듈을 감싼 대리 객체: source 전극의 요소 목록만 비운다(DEVSIM이 전극을 만들지 못한 경우를 흉내)."""

    def __init__(self, ds):
        self._ds = ds

    def __getattr__(self, name):
        return getattr(self._ds, name)

    def get_element_node_list(self, **kwargs):
        if kwargs.get("contact") == "source":
            return []
        return self._ds.get_element_node_list(**kwargs)


def test_empty_contact_raises_after_device_is_built(ds):
    structure = load_structure(SMOKE)
    with pytest.raises(RuntimeError) as excinfo:
        build_device(_SourceWithoutNodes(ds), structure, structure_spec(structure))
    message = str(excinfo.value)
    print("RuntimeError:", message)
    assert "source" in message and "메쉬 노드를 잡지 못했다" in message
    assert "device" in ds.get_device_list()  # 소자를 만든 뒤의 검사다


def test_unwrapped_smoke_build_passes_node_checks(ds):
    structure = load_structure(SMOKE)
    info = build_device(ds, structure, structure_spec(structure))
    assert info.regions == ["si", "ox"] and info.semiconductors == ["si"]
    assert info.contact_regions == {"gate": "ox", "source": "si", "drain": "si", "body": "si"}


def test_build_rejects_reserved_air_region_and_1d_bisect(ds):
    structure = load_structure(SMOKE)
    renamed = structure.model_copy(
        update={"regions": [structure.regions[0].model_copy(update={"name": "air"}), structure.regions[1]]}
    )
    with pytest.raises(ValueError, match="air"):
        build_device(ds, renamed, structure_spec(structure))
    diode = load_structure(Path(__file__).resolve().parent.parent / "examples" / "diode1d.yaml")
    with pytest.raises(ValueError, match="1D"):
        build_device(ds, diode, structure_spec(diode), mesh="bisect")


# V_th·SS 생략(B-12, extract_vth_ss: false) ---------------------------------


@pytest.fixture(scope="module")
def coarse_off_run(tmp_path_factory) -> Path:
    """TINY의 게이트 스윕을 0.5 V 간격 0 -> 2.5 V로 거칠게 하고 extract_vth_ss를 끈다."""
    data = yaml.safe_load(TINY.read_text(encoding="utf-8"))
    data["solve"][0]["sweep"].update({"to": "2.5 V", "step": "0.5 V"})
    data["solve"][0]["extract_vth_ss"] = False
    out = tmp_path_factory.mktemp("coarse-off") / "mosfet-2d-tiny"
    return run_structure(validate_structure(data, "coarse-off"), out, source_text="", threads=1)


def test_extract_vth_ss_false_stores_only_first_and_last_fields(coarse_off_run):
    run = load_run(coarse_off_run)
    decl = run.meta["sweeps"][0]
    assert decl["extract_vth_ss"] is False and decl["n_converged"] == 7
    assert run.meta["structure"]["solve"][0]["extract_vth_ss"] is False
    # 기본값이면 k*의 필드가 점 0·마지막 점 사이에 하나 더 남는 스윕이다(runner `_FieldPoints`의 규칙)
    cols = run.sweeps["idvg"].columns
    rows = cols["point"] >= 1
    k = extraction.mobility_point(cols["V_gate"][rows], cols["V_gate"][rows], cols["I_drain"][rows],
                                  extraction.critical_current(run.device["L"]))
    assert k is not None and 0 < k + 1 < 6
    assert decl["field_points"] == [0, 6]
    assert sorted(p.name for p in (coarse_off_run / "fields" / "idvg").iterdir()) == ["0000.npz", "0006.npz"]
    assert run.meta["diagnostics"] is None
    sweep = extraction.extract_run(run)["sweeps"]["idvg"]
    for name in ("vth", "ss", "mu_ext", "vth_max_gm"):
        assert set(sweep[name]) == {"error"} and "extract_vth_ss" in sweep[name]["error"], name
