"""공통 결과 형식(opentcad.results) 시험: 합성 1D 실행을 쓰고 읽는다. devsim 불필요."""

import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from opentcad.results import ResultsError, RunWriter, load_run, register_child
from opentcad.results.writer import register_children

N_NODES, N_EDGES = 5, 4
I_ODD = -6.2211074361033013e-1
BIASES = {0: 0.0, 1: 0.1 + 0.2, 3: 1e-300}  # 점 2는 빠진다(수렴 실패 등)


def _region_arrays() -> dict[str, np.ndarray]:
    x = np.linspace(0.0, 1e-4, N_NODES)
    edges = np.stack([np.arange(N_EDGES), np.arange(1, N_NODES)], axis=1)
    return {
        "coords": x[:, None],
        "edges": edges,
        "elements": edges.copy(),
        "NodeVolume": np.full(N_NODES, 2.5e-5),
        "EdgeCouple": np.ones(N_EDGES),
        "EdgeLength": np.full(N_EDGES, 2.5e-5),
        "NetDoping": np.array([-1e17, -1e17, 0.0, 1e17, 1e17]),
        "Donors": np.array([0.0, 0.0, 0.0, 1e17, 1e17]),
        "Acceptors": np.array([1e17, 1e17, 0.0, 0.0, 0.0]),
    }


def _fields(seed: int) -> dict[str, dict[str, np.ndarray]]:
    rng = np.random.default_rng(seed)
    return {"si": {"Potential": rng.normal(size=N_NODES), "Electrons": rng.uniform(1, 2, N_NODES),
                   "ElectronCurrent": rng.normal(size=N_EDGES)}}


def _meta(**over) -> dict:
    meta = {
        "name": "synthetic", "solver": "devsim", "role": "primary", "dimension": 1,
        "units": {"length": "cm", "potential": "V", "concentration": "cm^-3",
                  "edge_current_density": "A/cm^2", "terminal_current": "A/cm^2"},
        "current_method": "contact_current",
        "temperature": 300.0,
        "sweeps": [{"name": "forward", "contact": "anode", "from": 0.0, "to": 0.3, "step": 0.1, "n_requested": 4}],
    }
    meta.update(over)
    return meta


def _write_mesh(w: RunWriter) -> None:
    w.write_mesh({"si": _region_arrays()},
                 {"anode": {"si": np.array([0])}, "cathode": {"si": np.array([N_NODES - 1])}},
                 region_materials={"si": "Si"}, contact_types={"anode": "ohmic", "cathode": "ohmic"})


def _make_run(path: Path, *, close: bool = True) -> RunWriter:
    w = RunWriter(path, _meta())
    w.write_input("name: synthetic  # 한글 주석\n")
    _write_mesh(w)
    for k, v in BIASES.items():
        w.add_point("forward", k, {"anode": v, "cathode": 0.0},
                    {"anode": (I_ODD, 1e-9 * k, I_ODD + 1e-9 * k), "cathode": (0.0, 0.0, -I_ODD)}, _fields(k))
    w.log_attempt(sweep="equilibrium", attempt=0, converged=True, iterations=12)
    w.log_attempt(sweep="forward", attempt=1, point=1, contact="anode", bias=0.1 + 0.2, step=0.1,
                  converged=False, iterations=30, region="si", equation="PotentialEquation",
                  abs_error=1.5e-3, rel_error=float("inf"))
    w.finish_sweep("forward", "failed",
                   {"target_bias": 0.2, "last_converged_bias": 0.1 + 0.2, "last_step": 1e-5,
                    "attempts": 9, "reason": "min_step"})
    if close:
        w.close("failed", diagnostics={"note": "합성"})
    return w


def test_round_trip_bit_identical(tmp_path):
    _make_run(tmp_path / "run")
    run = load_run(tmp_path / "run")
    ref = _region_arrays()
    region = run.mesh.regions["si"]
    assert region.material == "Si"
    assert np.array_equal(region.coords, ref["coords"])
    assert region.edges.dtype == np.int64 and np.array_equal(region.edges, ref["edges"])
    assert np.array_equal(region.edge_couple, ref["EdgeCouple"])
    assert np.array_equal(region.node_volume, ref["NodeVolume"])
    assert np.array_equal(region.edge_length, ref["EdgeLength"])
    for key in ("NetDoping", "Donors", "Acceptors"):
        assert np.array_equal(region.static[key], ref[key])
    assert np.array_equal(run.mesh.contacts["cathode"]["si"], [N_NODES - 1])
    assert run.meta["schema_version"] == 1 and run.meta["status"] == "failed"
    assert run.meta["fields"] == {"node": ["Potential", "Electrons"], "edge": ["ElectronCurrent"]}
    assert run.meta["mesh"]["contacts"][0] == {"name": "anode", "type": "ohmic", "regions": ["si"], "n_nodes": 1}
    assert run.meta["diagnostics"] == {"note": "합성"}
    assert run.meta["provenance"]["wall_time_s"] >= 0.0
    for k in BIASES:
        f = run.fields("forward", k)
        want = _fields(k)["si"]
        assert f.meta == {"sweep": "forward", "point": k, "bias": {"anode": BIASES[k], "cathode": 0.0}}
        assert np.array_equal(f.node["si"]["Potential"], want["Potential"])
        assert np.array_equal(f.node["si"]["Electrons"], want["Electrons"])
        assert np.array_equal(f.edge["si"]["ElectronCurrent"], want["ElectronCurrent"])
    assert (tmp_path / "run" / "input.yaml").read_text(encoding="utf-8").startswith("name: synthetic  # 한글")


def test_npz_readable_without_pickle_and_meta_is_0d_unicode(tmp_path):
    _make_run(tmp_path / "run")
    with np.load(tmp_path / "run" / "mesh.npz", allow_pickle=False) as npz:
        assert "region/si/coords" in npz.files and "contact/anode/si/nodes" in npz.files
    with np.load(tmp_path / "run" / "fields" / "forward" / "0001.npz", allow_pickle=False) as npz:
        assert npz["meta"].ndim == 0 and npz["meta"].dtype.kind == "U"
        assert "region/si/Potential" in npz.files


def test_iv_csv_dot17g_round_trip(tmp_path):
    _make_run(tmp_path / "run")
    path = tmp_path / "run" / "forward.iv.csv"
    with path.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == ["point", "V_anode", "V_cathode", "In_anode", "Ip_anode", "I_anode",
                       "In_cathode", "Ip_cathode", "I_cathode"]
    assert rows[1][1] == "0" and rows[2][1] == format(0.1 + 0.2, ".17g") and rows[3][1] == format(1e-300, ".17g")
    assert rows[2][3] == format(I_ODD, ".17g") and float(rows[2][3]) == I_ODD
    cols = load_run(tmp_path / "run").sweeps["forward"].columns
    assert cols["V_anode"][1] == 0.1 + 0.2 and cols["V_anode"][2] == 1e-300
    assert cols["In_anode"].tolist() == [I_ODD] * 3
    assert cols["I_anode"][2] == I_ODD + 1e-9 * 3


def test_missing_point_numbers_preserved(tmp_path):
    _make_run(tmp_path / "run")
    sweep = load_run(tmp_path / "run").sweeps["forward"]
    assert sweep.columns["point"].tolist() == [0, 1, 3]
    assert not (tmp_path / "run" / "fields" / "forward" / "0002.npz").exists()


def test_failure_dict_preserved(tmp_path):
    _make_run(tmp_path / "run")
    sweep = load_run(tmp_path / "run").sweeps["forward"]
    assert sweep.status == "failed"
    assert sweep.failure == {"target_bias": 0.2, "last_converged_bias": 0.1 + 0.2, "last_step": 1e-5,
                             "attempts": 9, "reason": "min_step"}


def test_solver_log_long_format(tmp_path):
    _make_run(tmp_path / "run")
    with (tmp_path / "run" / "solver_log.csv").open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert list(rows[0]) == ["sweep", "attempt", "point", "contact", "bias", "step", "converged",
                             "iterations", "region", "equation", "abs_error", "rel_error"]
    assert rows[0]["sweep"] == "equilibrium" and rows[0]["point"] == "" and rows[0]["converged"] == "true"
    assert rows[1]["bias"] == format(0.1 + 0.2, ".17g") and rows[1]["rel_error"] == "inf"
    assert rows[1]["equation"] == "PotentialEquation" and rows[1]["converged"] == "false"


def test_solver_log_reader_typed_columns(tmp_path):
    # 오차 행은 러너처럼 converged·iterations·bias가 빈 칸이다
    _make_run(tmp_path / "run").log_attempt(sweep="forward", attempt=2, point=2, region="si", equation="E",
                                          abs_error=1.0, rel_error=2.0)
    log = load_run(tmp_path / "run").solver_log()
    assert log["sweep"].tolist() == ["equilibrium", "forward", "forward"]
    assert log["point"].dtype == np.int64 and log["point"].tolist() == [-1, 1, 2]  # 빈 칸 -> -1
    assert log["iterations"].tolist() == [12, 30, -1] and log["attempt"].tolist() == [0, 1, 2]
    assert log["converged"].dtype == np.bool_ and log["converged"].tolist() == [True, False, False]
    assert np.isnan(log["bias"][2]) and np.isnan(log["step"][2])
    assert np.isnan(log["bias"][0]) and log["bias"][1] == 0.1 + 0.2  # .17g 왜복
    assert np.isposinf(log["rel_error"][1]) and log["abs_error"][1] == 1.5e-3
    assert log["region"].tolist() == ["", "si", "si"] and log["equation"][1] == "PotentialEquation"


def test_solver_log_reader_rejects_bad_files(tmp_path):
    _make_run(tmp_path / "run")
    run = load_run(tmp_path / "run")
    log_path = tmp_path / "run" / "solver_log.csv"
    good = log_path.read_text(encoding="utf-8")
    log_path.write_text(good.replace(",true,12,", ",yes,12,"), encoding="utf-8")
    with pytest.raises(ResultsError, match="converged"):
        run.solver_log()
    log_path.write_text(good.splitlines()[0] + "\nforward,1\n", encoding="utf-8")
    with pytest.raises(ResultsError, match="배열 길이 불일치"):
        run.solver_log()
    log_path.unlink()
    with pytest.raises(ResultsError, match="solver_log.csv"):
        run.solver_log()


def test_running_status_readable_then_replaced_atomically(tmp_path):
    w = _make_run(tmp_path / "run", close=False)
    assert load_run(tmp_path / "run").meta["status"] == "running"
    assert not (tmp_path / "run" / "run.json.tmp").exists()
    w.close("ok")
    assert load_run(tmp_path / "run").meta["status"] == "ok"
    assert not (tmp_path / "run" / "run.json.tmp").exists()


def test_run_json_utf8_and_no_nan(tmp_path):
    w = RunWriter(tmp_path / "run", _meta(solver_settings={"비고": "한글"}))
    assert "한글" in (tmp_path / "run" / "run.json").read_text(encoding="utf-8")
    with pytest.raises(ValueError):
        w.close("ok", diagnostics={"bad": float("nan")})


def test_children_load(tmp_path):
    w = _make_run(tmp_path / "run", close=False)
    _make_run(tmp_path / "run" / "ref")
    w.add_child("ref", "ref", "reference-same-nodes")
    w.close("ok")
    run = load_run(tmp_path / "run")
    assert run.meta["children"] == [{"label": "ref", "path": "ref", "role": "reference-same-nodes"}]
    assert run.child("ref").meta["name"] == "synthetic"
    with pytest.raises(ResultsError, match="하위 실행"):
        run.child("nope")


def test_reject_schema_version(tmp_path):
    _make_run(tmp_path / "run")
    bad = tmp_path / "bad"
    shutil.copytree(tmp_path / "run", bad)
    doc = json.loads((bad / "run.json").read_text(encoding="utf-8"))
    doc["schema_version"] = 2
    (bad / "run.json").write_text(json.dumps(doc), encoding="utf-8")
    with pytest.raises(ResultsError, match="schema_version") as exc:
        load_run(bad)
    assert exc.value.path == bad


def test_reject_missing_iv_file(tmp_path):
    _make_run(tmp_path / "run")
    (tmp_path / "run" / "forward.iv.csv").unlink()
    with pytest.raises(ResultsError, match="forward.iv.csv"):
        load_run(tmp_path / "run")


def test_reject_missing_mesh_file_and_run_json(tmp_path):
    _make_run(tmp_path / "run")
    (tmp_path / "run" / "mesh.npz").unlink()
    with pytest.raises(ResultsError, match="mesh.npz") as exc:
        load_run(tmp_path / "run")
    assert exc.value.path == tmp_path / "run" / "mesh.npz"
    with pytest.raises(ResultsError, match="run.json이 없다"):
        load_run(tmp_path / "empty")


def test_reject_corrupt_mesh_npz(tmp_path):
    _make_run(tmp_path / "run")
    mesh = tmp_path / "run" / "mesh.npz"
    mesh.write_bytes(b"not a zip")
    with pytest.raises(ResultsError, match="손상") as exc:
        load_run(tmp_path / "run")
    assert exc.value.path == mesh


def test_reject_corrupt_field_npz(tmp_path):
    _make_run(tmp_path / "run")
    fpath = tmp_path / "run" / "fields" / "forward" / "0001.npz"
    fpath.write_bytes(b"not a zip")
    run = load_run(tmp_path / "run")
    with pytest.raises(ResultsError, match="손상") as exc:
        run.fields("forward", 1)
    assert exc.value.path == fpath


def test_reject_bad_field_key(tmp_path):
    _make_run(tmp_path / "run")
    fpath = tmp_path / "run" / "fields" / "forward" / "0001.npz"
    with np.load(fpath, allow_pickle=False) as npz:
        arrays = {k: npz[k] for k in npz.files}
    arrays["bad"] = np.zeros(N_NODES)
    np.savez(fpath, **arrays)
    run = load_run(tmp_path / "run")
    with pytest.raises(ResultsError, match="필드 키 형식") as exc:
        run.fields("forward", 1)
    assert exc.value.path == fpath


def test_reject_field_npz_without_meta(tmp_path):
    _make_run(tmp_path / "run")
    fpath = tmp_path / "run" / "fields" / "forward" / "0001.npz"
    with np.load(fpath, allow_pickle=False) as npz:
        arrays = {k: npz[k] for k in npz.files if k != "meta"}
    np.savez(fpath, **arrays)
    run = load_run(tmp_path / "run")
    with pytest.raises(ResultsError, match="meta가 없다") as exc:
        run.fields("forward", 1)
    assert exc.value.path == fpath


def test_reject_length_mismatch_in_iv(tmp_path):
    _make_run(tmp_path / "run")
    iv = tmp_path / "run" / "forward.iv.csv"
    lines = iv.read_text(encoding="utf-8").splitlines()
    lines[2] = ",".join(lines[2].split(",")[:-1])
    iv.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with pytest.raises(ResultsError, match="배열 길이 불일치"):
        load_run(tmp_path / "run")


def test_reject_row_count_vs_run_json(tmp_path):
    _make_run(tmp_path / "run")
    iv = tmp_path / "run" / "forward.iv.csv"
    lines = iv.read_text(encoding="utf-8").splitlines()
    iv.write_text("\n".join(lines[:-1]) + "\n", encoding="utf-8")
    with pytest.raises(ResultsError, match="n_converged"):
        load_run(tmp_path / "run")


def test_reject_length_mismatch_in_mesh_and_fields(tmp_path):
    _make_run(tmp_path / "run")
    mesh = tmp_path / "run" / "mesh.npz"
    with np.load(mesh, allow_pickle=False) as npz:
        arrays = {k: npz[k] for k in npz.files}
    arrays["region/si/EdgeCouple"] = arrays["region/si/EdgeCouple"][:-1]
    np.savez(mesh, **arrays)
    with pytest.raises(ResultsError, match="배열 길이 불일치.*EdgeCouple"):
        load_run(tmp_path / "run")

    _make_run(tmp_path / "run2")
    fpath = tmp_path / "run2" / "fields" / "forward" / "0001.npz"
    with np.load(fpath, allow_pickle=False) as npz:
        arrays = {k: npz[k] for k in npz.files}
    arrays["region/si/Potential"] = arrays["region/si/Potential"][:-1]
    np.savez(fpath, **arrays)
    run = load_run(tmp_path / "run2")
    with pytest.raises(ResultsError, match="배열 길이 불일치.*Potential"):
        run.fields("forward", 1)
    with pytest.raises(ResultsError, match="필드 파일이 없다"):
        run.fields("forward", 2)


def test_writer_rejects_bad_input(tmp_path):
    with pytest.raises(ValueError, match="필요한 키"):
        RunWriter(tmp_path / "a", {"name": "x"})
    with pytest.raises(ValueError, match="role"):
        RunWriter(tmp_path / "b", _meta(role="other"))
    with pytest.raises(ValueError, match="이름"):
        RunWriter(tmp_path / "c", _meta(name="../x"))
    w = RunWriter(tmp_path / "d", _meta())
    with pytest.raises(ValueError, match="write_mesh"):
        w.add_point("forward", 0, {}, {}, {})
    _write_mesh(w)
    ok = {"anode": (0.0, 0.0, 0.0), "cathode": (0.0, 0.0, 0.0)}
    with pytest.raises(ValueError, match="선언하지 않은"):
        w.add_point("nope", 0, {"anode": 0.0, "cathode": 0.0}, ok, {})
    with pytest.raises(ValueError, match="전극"):
        w.add_point("forward", 0, {"anode": 0.0}, ok, {})
    with pytest.raises(ValueError, match="모양"):
        w.add_point("forward", 0, {"anode": 0.0, "cathode": 0.0}, ok, {"si": {"Potential": np.zeros(3)}})
    w.add_point("forward", 0, {"anode": 0.0, "cathode": 0.0}, ok, {})
    with pytest.raises(ValueError, match="이미 쓰였다"):
        w.add_point("forward", 0, {"anode": 0.0, "cathode": 0.0}, ok, {})
    with pytest.raises(ValueError, match="solver_log"):
        w.log_attempt(bogus=1)


# 2D 합성 실행: 반도체 정사각형 하나(삼각형 둘) 위에 산화막 정사각형 하나. 산화막 필드는 Potential만.


def _region_2d(y0: float, doping: float) -> dict[str, np.ndarray]:
    coords = np.array([[0.0, y0], [1e-6, y0], [1e-6, y0 + 1e-6], [0.0, y0 + 1e-6]])
    elements = np.array([[0, 1, 2], [0, 2, 3]])
    edges = np.array([[0, 1], [1, 2], [0, 2], [2, 3], [0, 3]])
    return {
        "coords": coords, "edges": edges, "elements": elements,
        "NodeVolume": np.full(4, 1e-13), "EdgeCouple": np.ones(5), "EdgeLength": np.full(5, 1e-6),
        "NetDoping": np.full(4, doping), "Donors": np.full(4, max(doping, 0.0)),
        "Acceptors": np.full(4, max(-doping, 0.0)),
    }


DEVICE_2D = {"kind": "mosfet", "channel": "n", "L": 2.0e-4, "t_ox": 1.0e-6, "W": 1.0, "C_ox": 3.4515e-7}
BIAS_2D = {"source": 0.0, "drain": 0.05, "body": 0.0}
SEGMENTS_2D = [{"from": 0.0, "to": 0.2, "step": 0.1}, {"from": 0.2, "to": 0.4, "step": 0.2}]
CONTACTS_2D = {"gate": {"ox": np.array([2, 3])}, "source": {"si": np.array([0])},
               "drain": {"si": np.array([1])}, "body": {"si": np.array([3, 0])}}
TYPES_2D = {"gate": "oxide", "source": "ohmic", "drain": "ohmic", "body": "ohmic"}


def _fields_2d(seed: int, *, ox_len: int = 4, ox_edge: bool = False) -> dict[str, dict[str, np.ndarray]]:
    """산화막은 기본으로 Potential만(체크박스 7), ox_edge면 ElectricField도 쓴다."""
    rng = np.random.default_rng(seed)
    fields = {
        "si": {"Potential": rng.normal(size=4), "Electrons": rng.uniform(1, 2, 4), "Holes": rng.uniform(1, 2, 4),
               "ElectricField": rng.normal(size=5)},
        "ox": {"Potential": rng.normal(size=ox_len)},
    }
    if ox_edge:
        fields["ox"]["ElectricField"] = rng.normal(size=5)
    return fields


def _make_run_2d(path: Path, *, ox_len: int = 4, ox_edge: bool = False, **meta_over) -> RunWriter:
    sweep = {"name": "idvg", "contact": "gate", "from": 0.0, "to": 0.4, "step": None, "n_requested": 5,
             "bias": BIAS_2D, "segments": SEGMENTS_2D}
    meta = _meta(dimension=2, device=DEVICE_2D, sweeps=[sweep], **meta_over)
    meta["units"] = {**meta["units"], "terminal_current": "A/cm"}
    w = RunWriter(path, meta)
    w.write_mesh({"si": _region_2d(0.0, 1e17), "ox": _region_2d(1e-6, 0.0)}, CONTACTS_2D,
                 region_materials={"si": "Si", "ox": "SiO2"}, contact_types=TYPES_2D)
    zero = (0.0, 0.0, 0.0)
    for k in (0, 1, 3, 4):  # 점 2는 빠진다. 점 1은 필드가 없다(field_points에 오르지 않는다)
        w.add_point("idvg", k, {c: 0.1 * k for c in CONTACTS_2D}, {c: zero for c in CONTACTS_2D},
                    {} if k == 1 else _fields_2d(k, ox_len=ox_len, ox_edge=ox_edge))
    w.finish_sweep("idvg", "ok")
    w.close("ok")
    return w


def test_2d_round_trip_bit_identical(tmp_path):
    _make_run_2d(tmp_path / "run")
    run = load_run(tmp_path / "run")
    si, ox = run.mesh.regions["si"], run.mesh.regions["ox"]
    ref_ox = _region_2d(1e-6, 0.0)
    assert si.coords.shape == (4, 2) and ox.coords.shape == (4, 2)
    assert si.elements.shape == (2, 3) and si.elements.dtype == np.int64
    assert np.array_equal(si.elements, _region_2d(0.0, 1e17)["elements"])
    assert np.array_equal(ox.coords, ref_ox["coords"])
    assert not ox.static["NetDoping"].any() and not ox.static["Donors"].any() and not ox.static["Acceptors"].any()
    assert np.array_equal(si.static["NetDoping"], np.full(4, 1e17))
    f, want = run.fields("idvg", 3), _fields_2d(3)
    assert set(f.node["ox"]) == {"Potential"} and "ox" not in f.edge
    assert set(f.node["si"]) == {"Potential", "Electrons", "Holes"} and set(f.edge["si"]) == {"ElectricField"}
    for rname in ("si", "ox"):
        for q, arr in want[rname].items():
            got = (f.node if q != "ElectricField" else f.edge)[rname][q]
            assert np.array_equal(got, arr)
    assert run.meta["units"]["terminal_current"] == "A/cm"


def test_2d_oxide_edge_quantity_round_trip(tmp_path):
    _make_run_2d(tmp_path / "run", ox_edge=True)
    f, want = load_run(tmp_path / "run").fields("idvg", 3), _fields_2d(3, ox_edge=True)
    assert set(f.edge["ox"]) == {"ElectricField"}
    assert np.array_equal(f.edge["ox"]["ElectricField"], want["ox"]["ElectricField"])


def _region_3d() -> dict[str, np.ndarray]:
    """벽돌 하나(노드 8개)를 주 대각선 0→7을 공유하는 Kuhn 사면체 6개로 나눈 합성 3D 영역."""
    corners = [(i, j, k) for k in (0, 1) for j in (0, 1) for i in (0, 1)]
    coords = np.array(corners, dtype=float) * np.array([1e-6, 2e-6, 0.5e-6])
    index = {c: n for n, c in enumerate(corners)}
    elements = []
    for order in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
        path, point = [index[(0, 0, 0)]], [0, 0, 0]
        for axis in order:
            point[axis] = 1
            path.append(index[tuple(point)])
        elements.append(path)
    elements = np.array(elements, dtype=np.int64)
    edges = np.array(sorted({tuple(sorted((int(a), int(b)))) for t in elements for a in t for b in t if a != b}))
    n, e = len(coords), len(edges)
    return {
        "coords": coords, "edges": edges, "elements": elements,
        "NodeVolume": np.full(n, 1e-18 / 8), "EdgeCouple": np.linspace(0.0, 1e-12, e), "EdgeLength": np.full(e, 1e-6),
        "NetDoping": np.full(n, -1e17), "Donors": np.zeros(n), "Acceptors": np.full(n, 1e17),
    }


def test_3d_round_trip_bit_identical(tmp_path):
    ref = _region_3d()
    sweep = {"name": "idvg", "contact": "gate", "from": 0.0, "to": 0.1, "step": 0.1, "n_requested": 2,
             "bias": None, "segments": None}
    meta = _meta(dimension=3, device={**DEVICE_2D, "W": 0.2e-4}, sweeps=[sweep])
    meta["units"] = {**meta["units"], "terminal_current": "A"}
    w = RunWriter(tmp_path / "run", meta)
    contacts = {"source": {"si": np.array([0, 2, 4, 6])}, "drain": {"si": np.array([1, 3, 5, 7])}}
    w.write_mesh({"si": ref}, contacts, region_materials={"si": "Si"},
                 contact_types={"source": "ohmic", "drain": "ohmic"})
    rng = np.random.default_rng(3)
    values = {"si": {"Potential": rng.normal(size=8), "ElectronCurrent": rng.normal(size=len(ref["edges"]))}}
    w.add_point("idvg", 0, {"source": 0.0, "drain": 0.0}, {"source": (1e-12, 2e-13, 1.2e-12), "drain": (0.0, 0.0, -1.2e-12)},
                values)
    w.finish_sweep("idvg", "ok")
    w.close("ok")

    run = load_run(tmp_path / "run")
    si = run.mesh.regions["si"]
    assert si.coords.shape == (8, 3) and si.elements.shape == (6, 4) and si.elements.dtype == np.int64
    assert np.array_equal(si.coords, ref["coords"]) and np.array_equal(si.elements, ref["elements"])
    assert np.array_equal(si.edges, ref["edges"]) and np.array_equal(si.edge_couple, ref["EdgeCouple"])
    assert np.array_equal(si.node_volume, ref["NodeVolume"]) and np.array_equal(si.static["Acceptors"], ref["Acceptors"])
    assert np.array_equal(run.mesh.contacts["drain"]["si"], [1, 3, 5, 7])
    f = run.fields("idvg", 0)
    assert np.array_equal(f.node["si"]["Potential"], values["si"]["Potential"])
    assert np.array_equal(f.edge["si"]["ElectronCurrent"], values["si"]["ElectronCurrent"])
    assert run.sweeps["idvg"].columns["I_source"][0] == 1.2e-12
    assert run.meta["dimension"] == 3 and run.meta["units"]["terminal_current"] == "A" and run.device["W"] == 0.2e-4


def test_2d_device_bias_segments_field_points_n_nodes(tmp_path):
    _make_run_2d(tmp_path / "run")
    run = load_run(tmp_path / "run")
    assert run.device == DEVICE_2D and run.meta["device"] == DEVICE_2D
    decl = run.meta["sweeps"][0]
    assert decl["bias"] == BIAS_2D and decl["segments"] == SEGMENTS_2D
    assert decl["step"] is None and decl["n_requested"] == 5
    assert decl["field_points"] == [0, 3, 4] and decl["n_converged"] == 4
    assert run.sweeps["idvg"].columns["point"].tolist() == [0, 1, 3, 4]
    n_nodes = {c["name"]: c["n_nodes"] for c in run.meta["mesh"]["contacts"]}
    assert n_nodes == {"gate": 2, "source": 1, "drain": 1, "body": 2}
    assert [c["type"] for c in run.meta["mesh"]["contacts"]][0] == "oxide"


def test_sweep_declaration_without_bias_segments_is_null(tmp_path):
    _make_run(tmp_path / "run")
    decl = load_run(tmp_path / "run").meta["sweeps"][0]
    assert decl["bias"] is None and decl["segments"] is None
    assert decl["field_points"] == [0, 1, 3]


def test_legacy_run_json_without_device_is_diode(tmp_path):
    _make_run(tmp_path / "run")
    run_json = tmp_path / "run" / "run.json"
    doc = json.loads(run_json.read_text(encoding="utf-8"))
    assert doc["device"] is None
    assert load_run(tmp_path / "run").device == {"kind": "diode"}
    del doc["device"]
    run_json.write_text(json.dumps(doc), encoding="utf-8")
    assert load_run(tmp_path / "run").device == {"kind": "diode"}


def test_reject_2d_oxide_field_length_mismatch(tmp_path):
    _make_run_2d(tmp_path / "run")
    fpath = tmp_path / "run" / "fields" / "idvg" / "0003.npz"
    with np.load(fpath, allow_pickle=False) as npz:
        arrays = {k: npz[k] for k in npz.files}
    arrays["region/ox/Potential"] = arrays["region/ox/Potential"][:-1]
    np.savez(fpath, **arrays)
    run = load_run(tmp_path / "run")
    with pytest.raises(ResultsError, match="배열 길이 불일치.*ox/Potential") as exc:
        run.fields("idvg", 3)
    assert exc.value.path == fpath


def test_writer_rejects_2d_oxide_field_length_mismatch(tmp_path):
    with pytest.raises(ValueError, match="모양"):
        _make_run_2d(tmp_path / "run", ox_len=3)


def test_mesh_half_role_allowed_unknown_role_rejected(tmp_path):
    w = RunWriter(tmp_path / "half", _meta(role="mesh-half"))
    w.close("ok")
    assert json.loads((tmp_path / "half" / "run.json").read_text(encoding="utf-8"))["role"] == "mesh-half"
    with pytest.raises(ValueError, match="role"):
        RunWriter(tmp_path / "bad", _meta(role="mesh-quarter"))
    parent = _make_run(tmp_path / "run")
    with pytest.raises(ValueError, match="role"):
        parent.add_child("x", "x", "mesh-quarter")
    with pytest.raises(ValueError, match="role"):
        register_child(tmp_path / "run", "x", "x", "mesh-quarter")
    assert load_run(tmp_path / "run").meta["children"] == []


def test_register_child_replaces_same_label_and_leaves_no_tmp(tmp_path):
    _make_run(tmp_path / "run")
    _make_run(tmp_path / "run" / "ref")
    _make_run(tmp_path / "run" / "mesh-half")
    register_child(tmp_path / "run", "ref", "ref", "reference-same-nodes")
    register_child(tmp_path / "run", "mesh-half", "mesh-half", "mesh-half")
    register_child(tmp_path / "run", "ref", Path("ref"), "reference-fine")  # 같은 label 교체
    run = load_run(tmp_path / "run")
    assert run.meta["children"] == [{"label": "mesh-half", "path": "mesh-half", "role": "mesh-half"},
                                    {"label": "ref", "path": "ref", "role": "reference-fine"}]
    assert run.child("mesh-half").meta["name"] == "synthetic"
    assert not (tmp_path / "run" / "run.json.tmp").exists()


def test_register_children_is_one_replace_and_failure_leaves_parent_unchanged(tmp_path, monkeypatch):
    _make_run(tmp_path / "run")
    run_json = tmp_path / "run" / "run.json"
    before = run_json.read_bytes()
    pair = [("ref", "ref", "reference-same-nodes"), ("ref-fine", "ref-fine", "reference-fine")]
    real_replace, replaces = os.replace, []

    def failing_replace(src, dst):
        replaces.append(Path(dst).name)
        raise OSError("injected")

    monkeypatch.setattr("opentcad.results.writer.os.replace", failing_replace)
    with pytest.raises(OSError, match="injected"):
        register_children(tmp_path / "run", pair)
    assert replaces == ["run.json"] and run_json.read_bytes() == before

    replaces.clear()
    monkeypatch.setattr("opentcad.results.writer.os.replace", lambda src, dst: (replaces.append(Path(dst).name), real_replace(src, dst)))
    register_children(tmp_path / "run", pair)
    assert replaces == ["run.json"]  # 두 자식을 한 번의 os.replace로 올린다
    assert [c["label"] for c in load_run(tmp_path / "run").meta["children"]] == ["ref", "ref-fine"]


def test_run_reference_fine_write_failure_leaves_parent_run_json_unchanged(tmp_path, monkeypatch):
    from test_verify_cards import _make_primary
    from opentcad.verify import reference

    primary = tmp_path / "run"
    _make_primary(primary)
    run_json = primary / "run.json"
    before = run_json.read_bytes()
    original = reference._write_run

    def write_run(out, **kwargs):
        if out.name == "ref-fine":
            raise OSError("injected ref-fine write")
        return original(out, **kwargs)

    monkeypatch.setattr(reference, "_write_run", write_run)
    with pytest.raises(OSError, match="injected ref-fine"):
        reference.run_reference(primary)
    assert run_json.read_bytes() == before and not (primary / "run.json.tmp").exists()
    assert load_run(primary).meta["children"] == []


def test_results_import_does_not_load_devsim():
    code = "import sys, opentcad.results; assert 'devsim' not in sys.modules, 'devsim loaded'"
    done = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, encoding="utf-8", stdin=subprocess.DEVNULL
    )
    assert done.returncode == 0, done.stderr


def test_add_point_iv_append_failure_leaves_no_field_npz(tmp_path, monkeypatch):
    w = RunWriter(tmp_path / "run", _meta())
    w.write_input("name: synthetic\n")
    _write_mesh(w)
    fdir = tmp_path / "run" / "fields" / "forward"
    bias = {"anode": 0.0, "cathode": 0.0}
    currents = {"anode": (I_ODD, 0.0, I_ODD), "cathode": (0.0, 0.0, -I_ODD)}
    real_iv_path = RunWriter._iv_path

    class FailingAppend:
        def __init__(self, path):
            self._path = path

        def open(self, mode="r", *args, **kwargs):
            if mode == "a":
                raise OSError("injected iv append")
            return self._path.open(mode, *args, **kwargs)

    monkeypatch.setattr(RunWriter, "_iv_path", lambda self, sweep: FailingAppend(real_iv_path(self, sweep)))
    with pytest.raises(OSError, match="injected iv append"):
        w.add_point("forward", 0, bias, currents, _fields(0))
    assert list(fdir.glob("*")) == []
    assert w._sweeps["forward"]["field_points"] == [] and w._sweeps["forward"]["n_converged"] == 0

    monkeypatch.setattr(RunWriter, "_iv_path", real_iv_path)
    w.add_point("forward", 0, bias, currents, _fields(0))  # 실패한 점을 다시 쓸 수 있다
    assert [p.name for p in fdir.glob("*")] == ["0000.npz"]
    assert w._sweeps["forward"]["field_points"] == [0] and w._sweeps["forward"]["n_converged"] == 1
