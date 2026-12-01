"""3D 상자 모드 실행 기반: box_mesh msh 쓰기, DEVSIM 읽기, ``_check_box`` 기하 검사, 도핑 3축(gmsh_mesh.md 식 (3)–(5)).

DEVSIM 3D는 MKL CBWR을 MKL 계산 전에 켜야 해서 사례마다 새 하위 프로세스(``python -c _DRIVER``)에서 소자를 만들고 푼다
(tests/test_run_3d.py와 같은 이유). 드라이버는 runner와 같은 순서(``build_device`` → 전위만 → 드리프트-확산 → 바이어스)로
풀고 결과를 JSON으로 돌려준다.

- sim run tiny-box-gaa(하위 프로세스 ``python -m opentcad.cli run``): run.json device(W = W_eff를 식 2(T + W)에서 다시 계산,
  geometry "box", center, body·x_j null), 카드(S3-1·2·6·7 P6 해당 없음, S3-5 해당 없음, S3-3 I_min = 1e-10/L × W_eff),
  report.html의 y–z 단면 맵. 상자 모드 기하(W_eff FinFET T + 2H)와 sim check 요약 줄은 DEVSIM 없이 본다.

- tiny-box-gaa: 열평형 전류 사실상 0, 짧은 스윕(구조 파일 solve 그대로) 수렴·키르히호프, Si 표면 노드 도핑(닫힌 끝 = 영역 상자 끝).
- tiny-box-fin: source 면과 Si/BOX 계면이 노드를 공유해도 열평형 전류 사실상 0·키르히호프, 볼록하지 않은 ox 영역의 노드별
  NodeVolume = 이웃 칸 부피 1/8 합(식 (5)), 대각선 edge EdgeCouple 0(식 (4) 외심 = 칸 가운데).
- 실패 대조: box_mesh 기대 부피를 1% 바꾸면, 전극·계면 삼각형 대각선 하나를 뒤집은 msh를 읽으면 ``_check_box``가 RuntimeError.
- slow: tests/data/stage5/tiny3d.yaml(늘이기)과 그 상자 모드 쌍둥이의 사면체 집합과 단자 전류가 같다(5단계 검증 경로에 묶는다).
"""

from __future__ import annotations

import base64
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad import cli
from opentcad.report.figures_mosfet import MOSFET_FIGURES, mosfet_figures
from opentcad.structure import axis_nodes, load_structure, mosfet_geometry
from opentcad.structure.geometry import region_boxes
from opentcad.structure.gmsh_mesh import box_mesh_of
from opentcad.units import parse_quantity
from test_gmsh_mesh import read_msh
from test_run_3d import SHORT_SOLVE, TINY3D

ROOT = Path(__file__).resolve().parents[1]
STAGE6 = ROOT / "tests" / "data" / "stage6"
GAA = STAGE6 / "tiny-box-gaa.yaml"
FIN = STAGE6 / "tiny-box-fin.yaml"
EQUILIBRIUM_REL = 1e-9  # 열평형 |I| ≤ 이 값 × 같은 소자의 바이어스 점 최대 |I_drain|
KIRCHHOFF_REL = 1e-6  # 점마다 |Σ I| ≤ 이 값 × 그 점의 최대 |I|(tests/test_run_3d.py REL_TOL과 같은 크기)
GEOMETRY_REL = 1e-9  # device.GEOMETRY_REL_TOL과 같은 크기
TWIN_REL = 1e-12  # 늘이기 대 상자 쌍둥이의 단자 전류(계획 할 일 6)

_DRIVER = r'''
import json, sys
from dataclasses import replace
from pathlib import Path
import numpy as np
import yaml
from opentcad.engine import configure_threads, enable_cbwr, load_devsim, set_precision
from opentcad.physics import assemble
from opentcad.physics.contacts import set_bias
from opentcad.run import device, extract
from opentcad.structure import Structure, gmsh_mesh, load_structure

case = json.loads(sys.argv[1])
ds = load_devsim()
enable_cbwr(ds)


def fresh():
    ds.reset_devsim()
    set_precision(ds, True)
    configure_threads(ds, 1, dimension=3)


def flip_first_quad(source, target, name):
    """물리 이름 name의 첫 칸 면 삼각형 둘 (a,b,d)·(a,c,d)를 다른 대각선 (a,b,c)·(b,d,c)로 바꿔 쓴다."""
    lines = source.read_text(encoding="ascii").splitlines()
    start = lines.index("$PhysicalNames")
    tag = next(row.split()[1] for row in lines[start + 2 : start + 2 + int(lines[start + 1])] if row.split()[2] == f'"{name}"')
    rows = [n for n in range(lines.index("$Elements") + 2, lines.index("$EndElements")) if lines[n].split()[3] == tag][:2]
    (head0, (a, b, d)), (head1, (_, c, _)) = ((lines[n].split()[:5], lines[n].split()[5:]) for n in rows)
    lines[rows[0]] = " ".join([*head0, a, b, c])
    lines[rows[1]] = " ".join([*head1, b, d, c])
    target.write_text("\n".join(lines) + "\n", encoding="ascii")


fresh()
path = Path(case["yaml"])
if case.get("schema_only"):
    structure = Structure.model_validate(yaml.safe_load(path.read_text(encoding="utf-8")))
else:
    structure = load_structure(path)
spec = device.structure_spec(structure)
msh = Path(case["msh"])
info = device.build_device(ds, structure, spec, msh_path=msh)
out = {}


def node(region, name):
    return np.asarray(ds.get_node_model_values(device=info.device, region=region, name=name)).tolist()


if case.get("dump"):
    regions = {}
    for region in info.regions:
        d = {name: node(region, name) for name in ("x", "y", "z", "NodeVolume")}
        if region in info.semiconductors:
            d["Donors"], d["Acceptors"] = node(region, "Donors"), node(region, "Acceptors")
        ds.edge_from_node_model(device=info.device, region=region, node_model="node_index")
        d["edges"] = [
            np.asarray(ds.get_edge_model_values(device=info.device, region=region, name=f"node_index@{e}")).astype(int).tolist()
            for e in ("n0", "n1")
        ]
        d["EdgeCouple"] = list(ds.get_edge_model_values(device=info.device, region=region, name="EdgeCouple"))
        d["contacts"] = {
            c: sorted({n for t in ds.get_element_node_list(device=info.device, region=region, contact=c) for n in t})
            for c in info.contacts if info.contact_regions[c] == region
        }
        d["interfaces"] = {
            i: sorted({n for t in ds.get_element_node_list(device=info.device, region=region, interface=i) for n in t})
            for i in ds.get_interface_list(device=info.device)
        }
        regions[region] = d
    out["regions"] = regions

if case.get("biases") is not None:
    s = structure.solver

    def point(bias, converged):
        currents = {c: v[2] for c, v in extract.currents(ds, info).items()}
        return {"bias": dict(bias), "converged": converged, "currents": currents}

    assemble.potential_only(ds, spec)
    ok = extract.dc_solve(ds, absolute_error=s.potential_absolute_error, relative_error=s.relative_error, maximum_iterations=50).converged
    assemble.drift_diffusion(ds, spec)
    ok = ok and extract.dc_solve(ds, absolute_error=s.absolute_error, relative_error=s.relative_error, maximum_iterations=50).converged
    bias = {}
    points = [point(bias, ok)]
    for contact, value in case["biases"]:
        set_bias(ds, info.device, contact, value)
        bias[contact] = value
        converged = extract.dc_solve(
            ds, absolute_error=s.absolute_error, relative_error=s.relative_error, maximum_iterations=s.max_iterations
        ).converged
        points.append(point(bias, converged))
    out["points"] = points

if case.get("fail_checks"):
    grid = device._Grid(structure, "base")
    box = gmsh_mesh.box_mesh_of(structure, grid.nodes)
    contact_regions = {c.name: c.region for c in spec.contacts}
    errors = {}
    device._check_box(ds, structure, grid, box, contact_regions)  # 고치지 않은 기대값은 통과한다
    bad = replace(box, region_volume={**box.region_volume, 0: box.region_volume[0] * 1.01})
    try:
        device._check_box(ds, structure, grid, bad, contact_regions)
        errors["volume"] = None
    except RuntimeError as e:
        errors["volume"] = str(e)
    for kind, name in (("contact", case["flip_contact"]), ("interface", case["flip_interface"])):
        flipped = msh.with_name(f"flip-{kind}.msh")
        flip_first_quad(msh, flipped, name)
        fresh()
        device._read_gmsh(ds, structure, flipped, contact_regions)
        try:
            device._check_box(ds, structure, grid, box, contact_regions)
            errors[kind] = None
        except RuntimeError as e:
            errors[kind] = str(e)
    out["errors"] = errors

print("RESULT " + json.dumps(out))
'''


def _start(case: dict) -> subprocess.Popen:
    env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
    return subprocess.Popen(
        [sys.executable, "-c", _DRIVER, json.dumps(case)],
        cwd=ROOT, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, encoding="utf-8", stdin=subprocess.DEVNULL,
    )


def _collect(process: subprocess.Popen, timeout: float = 300) -> dict:
    try:
        stdout, stderr = process.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        process.kill()
        process.communicate()
        raise
    assert process.returncode == 0, stdout + stderr
    line = next(row for row in stdout.splitlines() if row.startswith("RESULT "))
    return json.loads(line[len("RESULT "):])


def _sweep_biases(entry) -> list[tuple[str, float]]:
    """구조 파일 solve 항목의 바이어스 순서: 고정 바이어스(선언 순서) → 스윕 격자 점(runner와 같은 차례)."""
    biases = list((entry.bias or {}).items())
    start, (stop, step) = entry.sweep.start, entry.sweep.segment_list()[0]
    count = round((stop - start) / step)
    return biases + [(entry.sweep.contact, start + k * step) for k in range(count + 1)]


@pytest.fixture(scope="module")
def runs(tmp_path_factory) -> dict[str, dict]:
    """기본 묶음 사례를 동시에 띄운 뒤 차례로 거둔다(5단계 결정 8a 꼴)."""
    work = tmp_path_factory.mktemp("box3d")
    gaa = load_structure(GAA)
    cases = {
        "gaa": {"yaml": str(GAA), "msh": str(work / "gaa.msh"), "dump": True, "biases": _sweep_biases(gaa.solve[0])},
        "fin": {"yaml": str(FIN), "msh": str(work / "fin.msh"), "dump": True, "biases": [("drain", 0.05)]},
        "fail": {"yaml": str(GAA), "msh": str(work / "fail.msh"), "fail_checks": True,
                 "flip_contact": "source", "flip_interface": "si_ox"},
    }
    started = {key: _start(case) for key, case in cases.items()}
    return {key: _collect(process) for key, process in started.items()}


def _check_currents(points: list[dict]) -> None:
    """모든 점 수렴, 열평형(점 0) |I| 사실상 0, 점마다 키르히호프.

    열평형 한도(``EQUILIBRIUM_REL`` × 최대 |I_drain|)는 잡음 바닥이기도 하다: 키르히호프 합은 그 점의 최대 |I|에 대한 상대
    한도에 이 바닥을 더해 본다(열평형 전류 ~1e-38 A는 서로 상쇄되지 않는 반올림이다).
    """
    assert all(p["converged"] for p in points), [p["bias"] for p in points if not p["converged"]]
    scale = max(abs(p["currents"]["drain"]) for p in points[1:])
    assert scale > 0
    floor = EQUILIBRIUM_REL * scale
    assert max(abs(i) for i in points[0]["currents"].values()) <= floor, points[0]
    for p in points:
        currents = list(p["currents"].values())
        assert abs(sum(currents)) <= KIRCHHOFF_REL * max(abs(i) for i in currents) + floor, p


@pytest.mark.slow
def test_gaa_equilibrium_sweep_and_kirchhoff(runs):
    points = runs["gaa"]["points"]
    assert len(points) == 1 + len(_sweep_biases(load_structure(GAA).solve[0]))
    _check_currents(points)


@pytest.mark.slow
def test_gaa_surface_nodes_get_source_doping(runs):
    """Si 상자 안 source donor 상자([0, 10) nm × Si y·z 전 구간)의 노드는 표면(y·z = Si 상자 끝)까지 Donors = 도핑 농도다."""
    structure = load_structure(GAA)
    si = runs["gaa"]["regions"]["si"]
    x, y, z, donors = (np.asarray(si[k]) for k in ("x", "y", "z", "Donors"))
    (_, (sx, sy, sz)) = next((k, box) for k, box in region_boxes(structure) if structure.regions[k].name == "si")
    source = next(d for d in structure.doping if d.species == "donor" and d.x[0] == sx[0])
    tol = 1e-9 * (sx[1] - sx[0])
    inside = x < source.x[1] - tol
    surface = inside & ((np.abs(y - sy[1]) <= tol) | (np.abs(y - sy[0]) <= tol) | (np.abs(z - sz[1]) <= tol) | (np.abs(z - sz[0]) <= tol))
    assert surface.sum() > 0 and np.any(np.abs(y - sy[1]) <= tol)
    np.testing.assert_array_equal(donors[inside], source.conc)
    channel = (x > source.x[1] + tol) & (x < min(d.x[0] for d in structure.doping if d.species == "donor" and d is not source) - tol)
    np.testing.assert_array_equal(donors[channel], 0.0)


@pytest.mark.slow
def test_fin_contact_interface_corner_equilibrium_and_kirchhoff(runs):
    si = runs["fin"]["regions"]["si"]
    corner = set(si["contacts"]["source"]) & set(si["interfaces"]["si_ox"])
    assert corner, "source 면과 Si/BOX 계면이 공유하는 노드가 없다"
    _check_currents(runs["fin"]["points"])


def _lattice(coords: np.ndarray, nodes: dict[str, np.ndarray]) -> np.ndarray:
    return np.stack([np.argmin(np.abs(coords[:, a][:, None] - nodes[axis][None, :]), axis=1) for a, axis in enumerate("xyz")], 1)


@pytest.mark.slow
def test_fin_nonconvex_node_volume_and_diagonal_couple(runs):
    """볼록하지 않은 ox(BOX + 옆·윗 산화막): 노드마다 NodeVolume = 그 노드에 닿은 ox 칸 부피의 1/8 합(식 (5)),
    두 축 이상이 바뀌는 edge(칸 면·몸 대각선)의 EdgeCouple = 0(식 (4))."""
    structure = load_structure(FIN)
    nodes = axis_nodes(structure)
    box = box_mesh_of(structure, nodes)
    k = next(k for k, r in enumerate(structure.regions) if r.name == "ox")
    ox = runs["fin"]["regions"]["ox"]
    ijk = _lattice(np.stack([ox[a] for a in "xyz"], 1), nodes)
    dv = np.diff(nodes["x"])[:, None, None] * np.diff(nodes["y"])[None, :, None] * np.diff(nodes["z"])[None, None, :]
    owned = np.pad(np.where(box.cells == k, dv, 0.0), 1)  # 칸 (i, j, k) → owned[i+1, j+1, k+1]
    expected = sum(owned[ijk[:, 0] + di, ijk[:, 1] + dj, ijk[:, 2] + dk] for di in (0, 1) for dj in (0, 1) for dk in (0, 1)) / 8
    np.testing.assert_allclose(ox["NodeVolume"], expected, rtol=GEOMETRY_REL, atol=0)
    n0, n1 = (np.asarray(e) for e in ox["edges"])
    diagonal = np.count_nonzero(ijk[n0] != ijk[n1], axis=1) > 1
    couple = np.asarray(ox["EdgeCouple"])
    assert diagonal.sum() > 0
    assert np.max(np.abs(couple[diagonal])) <= GEOMETRY_REL * np.max(couple)
    assert len(ox["NodeVolume"]) == box.region_nodes[k]


@pytest.mark.slow
def test_check_box_rejects_volume_and_flipped_faces(runs):
    """기대 부피 1% 대조 → 영역 box 부피 오류, 전극 삼각형 대각선 뒤집기 → 전극 측도 오류, 계면 → 삼각형 수 오류."""
    errors = runs["fail"]["errors"]
    assert errors["volume"] is not None and "영역 'si'의 box 부피 합" in errors["volume"]
    assert errors["contact"] is not None and "전극 'source'의 ContactSurfaceArea 합" in errors["contact"]
    assert errors["interface"] is not None and "계면 'si_ox'" in errors["interface"]


# ---- sim run: run.json device·카드·리포트(할 일 8) ----

BOX_OK = STAGE6 / "box-gaa-ok.yaml"
BOX_FIN_OK = STAGE6 / "box-fin-ok.yaml"
I_MIN_COEFF = 1e-10  # S3-3 I_min = 1e-10/L × W(docs/testing.md 3단계 표), 허용치 = 1e-3 × I_min
I_MIN_FRACTION = 1e-3
P6_CARDS = ("S3-1", "S3-2", "S3-6", "S3-7")
CROSS_MAPS = ("map_potential_cross_kstar", "map_electrons_cross_kstar")


def _box_by_name(structure, name: str):
    return [box for k, box in region_boxes(structure) if structure.regions[k].name == name]


def _expected_device(structure) -> dict:
    """구조 파일에서 L·t_ox·W_eff를 다시 구한다: GAA는 Si 상자(T × W)를 산화막이 네 면에서 두르므로 W_eff = 2(T + W)."""
    (si,) = _box_by_name(structure, "si")
    donors = sorted((d for d in structure.doping if d.species == "donor"), key=lambda d: d.x[0])
    thickness, width = si[1][1] - si[1][0], si[2][1] - si[2][0]
    ox_below = next(box for box in _box_by_name(structure, "ox") if box[1][1] == si[1][0])
    return {"L": donors[1].x[0] - donors[0].x[1], "t_ox": ox_below[1][1] - ox_below[1][0], "W": 2 * (thickness + width),
            "center": [0.5 * (donors[0].x[1] + donors[1].x[0]), 0.5 * (si[1][0] + si[1][1]), 0.5 * (si[2][0] + si[2][1])]}


# tiny-box-gaa의 gate 스윕(0 → 0.4 V)은 I_crit = 1e-7 W/L에 닿지 않아 k*가 없고 k* 단면 맵(y–z 포함)이 비므로,
# sim run 시험은 gate 스윕만 KSTAR_SWEEP로 늘인 사본을 푼다(구조·기하는 그대로).
KSTAR_SWEEP = {"contact": "gate", "from": "0 V", "to": "0.6 V", "step": "0.1 V"}


@pytest.fixture(scope="module")
def box_run(tmp_path_factory) -> Path:
    out = tmp_path_factory.mktemp("box-run")
    data = yaml.safe_load(GAA.read_text(encoding="utf-8"))
    data["solve"][0]["sweep"] = KSTAR_SWEEP
    source = out / GAA.name
    source.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
    env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
    result = subprocess.run(
        [sys.executable, "-m", "opentcad.cli", "run", str(source), "--out", str(out / "runs")],
        cwd=ROOT, env=env, capture_output=True, encoding="utf-8", stdin=subprocess.DEVNULL, timeout=300,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    return out / "runs" / data["name"]


def test_box_run_smoke_default_sweep(tmp_path):
    """기본 묶음의 상자 3D 스모크: 구조 파일에서 바이어스 점만 줄인 복사본(solve 스윕 한 걸음)으로 sim run 한 번(하위 프로세스 하나).
    종료 0, 3차원 상자 소자, W = W_eff. 전체 스윕은 slow 시험이 본다."""
    raw = yaml.safe_load(GAA.read_text(encoding="utf-8"))
    sweep = raw["solve"][0]["sweep"]
    sweep["to"] = sweep["step"]  # from = 0 V에서 한 걸음만: 점 둘
    raw["solve"] = raw["solve"][:1]
    small = tmp_path / GAA.name
    small.write_text(yaml.safe_dump(raw, allow_unicode=True, sort_keys=False), encoding="utf-8")
    env = {**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"}
    result = subprocess.run(
        [sys.executable, "-m", "opentcad.cli", "run", str(small), "--out", str(tmp_path / "out")],
        cwd=ROOT, env=env, capture_output=True, encoding="utf-8", stdin=subprocess.DEVNULL, timeout=300,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    meta = json.loads((tmp_path / "out" / load_structure(small).name / "run.json").read_text(encoding="utf-8"))
    assert meta["dimension"] == 3 and meta["device"]["geometry"] == "box"
    assert meta["device"]["W"] == pytest.approx(_expected_device(load_structure(small))["W"], rel=GEOMETRY_REL)


@pytest.mark.slow
def test_box_run_json_device_uses_w_eff(box_run):
    structure = load_structure(GAA)
    meta = json.loads((box_run / "run.json").read_text(encoding="utf-8"))
    device, expected = meta["device"], _expected_device(structure)
    assert meta["dimension"] == 3 and meta["parallel"]["mkl_cbwr"] == "AUTO,STRICT" and (box_run / "mesh.msh").is_file()
    assert device["kind"] == "mosfet" and device["geometry"] == "box" and device["x_j"] is None
    assert device["roles"] == {"gate": "gate", "source": "source", "drain": "drain", "body": None}
    for key in ("L", "t_ox", "W"):
        assert device[key] == pytest.approx(expected[key], rel=GEOMETRY_REL), key
    assert device["center"] == pytest.approx(expected["center"], rel=GEOMETRY_REL)
    assert meta["units"]["terminal_current"] == "A"


@pytest.mark.slow
def test_box_run_cards_p6_and_s3_3_with_w_eff(box_run):
    meta = json.loads((box_run / "run.json").read_text(encoding="utf-8"))
    verify = json.loads((box_run / "verify.json").read_text(encoding="utf-8"))
    cards = {c["id"]: c for c in verify["cards"]}
    assert set(verify["diagnostics"]["premises"]) == {"P6"}
    for card_id in P6_CARDS:
        assert cards[card_id]["passed"] is None and "P6" in cards[card_id]["details"]["reason"], card_id
    assert cards["S3-5"]["passed"] is None and "--mesh-check" in cards["S3-5"]["details"]["reason"]
    i_min = I_MIN_COEFF / meta["device"]["L"] * meta["device"]["W"]
    s3_3 = cards["S3-3"]
    assert s3_3["details"]["i_min"] == pytest.approx(i_min, rel=1e-12)
    assert s3_3["limit"] == pytest.approx(I_MIN_FRACTION * i_min, rel=1e-12) and s3_3["unit"] == "A"
    assert s3_3["passed"] is (s3_3["value"] <= s3_3["limit"]) and s3_3["passed"] is True
    assert cards["S3-4"]["passed"] is not False


@pytest.mark.slow
def test_box_run_report_has_cross_section_maps(box_run):
    html = (box_run / "report.html").read_text(encoding="utf-8")
    figures, _ = mosfet_figures(3)
    svgs = [base64.b64decode(p).decode("utf-8") for p in re.findall(r'src="data:image/svg\+xml;base64,([^"]+)"', html)]
    assert len(svgs) == len(figures) == len(MOSFET_FIGURES) + 2 and "그림 없음:" not in html
    for name in CROSS_MAPS:
        k = [f.__name__ for f in figures].index(name)
        assert "<image" in svgs[k], name  # y–z 단면 맵은 래스터 그림이 있다(no data가 아니다)


def test_box_geometry_fin_w_eff_and_check_summary(capsys):
    """FinFET W_eff = T + 2H(윗면 + 옆면 둘), GAA 2(T + W). sim check 요약에 L·t_ox·W_eff 줄."""
    fin = load_structure(BOX_FIN_OK)
    (si,) = _box_by_name(fin, "si")
    g = mosfet_geometry(fin)
    assert g.W == pytest.approx((si[2][1] - si[2][0]) + 2 * (si[1][1] - si[1][0]), rel=GEOMETRY_REL)
    assert g.x_j is None and g.center == pytest.approx([0.5 * (a + b) for a, b in ((20e-7, 40e-7), si[1], si[2])])
    gaa = load_structure(BOX_OK)
    expected = _expected_device(gaa)
    assert cli.main(["check", str(BOX_OK)]) == 0
    line = next(row for row in capsys.readouterr().out.splitlines() if "W_eff" in row)
    assert line == (f"  L = {expected['L'] * 1e4:.6g} um, t_ox = {expected['t_ox'] * 1e7:.6g} nm, "
                    f"W_eff = {expected['W'] * 1e4:.6g} um")


# ---- slow: 늘이기 대 상자 쌍둥이 ----

# tiny3d의 x 끝 3 um는 복제 노드 3.0000000000000003e-4 cm가 msh의 µm × ScalingFactor 왕복에서 3.000000000000001e-4로
# 바뀌어 늘이기 도핑의 정확 비교(닫힌 끝 coord ≤ end)가 그 열의 도핑을 빠뜨린다(상자 모드는 허용치로 비교한다,
# doping.py). 늘이기 결과는 이 할 일에서 바꾸지 않으므로(계획 할 일 6 Must NOT) 쌍둥이는 왕복에서 값이 그대로인 x 끝을 쓴다.
TWIN_X_END = ("3 um", "2.9 um")


def _stretch_twin(source: Path, directory: Path) -> Path:
    """늘이기 구조에서 x 끝만 ``TWIN_X_END``대로 옮긴 사본(영역·도핑·전극 구간 끝과 마지막 x 메쉬 선)."""
    old, new = TWIN_X_END
    data = yaml.safe_load(source.read_text(encoding="utf-8"))
    assert data["mesh"]["x"][-1]["at"] == old
    data["mesh"]["x"][-1]["at"] = new
    for section in ("regions", "doping", "contacts"):
        for item in data[section]:
            if isinstance(item["x"], list) and item["x"][1] == old:
                item["x"][1] = new
    path = directory / f"{source.stem}-x.yaml"
    path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return path


def _box_twin(source: Path, directory: Path) -> Path:
    """늘이기 구조의 상자 모드 쌍둥이: 모든 영역·도핑·전극에 z [0, width], mesh.z에 width/layers 간격 선 둘.

    상자 모드 검증은 source·drain을 x에 수직인 면으로 요구하므로(평면 MOSFET의 윗면 전극은 거부된다) 스키마만 읽는다.
    """
    data = yaml.safe_load(source.read_text(encoding="utf-8"))
    z = data.pop("z")
    width = parse_quantity(z["width"], "length")
    spacing = f"{width / z['layers']!r} cm"
    span = ["0 cm", f"{width!r} cm"]
    data["name"] += "-box"
    data["mesh"]["z"] = [{"at": span[0], "spacing": spacing}, {"at": span[1], "spacing": spacing}]
    for section in ("regions", "doping", "contacts"):
        for item in data[section]:
            item["z"] = span
    path = directory / f"{source.stem}-box.yaml"
    path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return path


def _short_biases() -> list[tuple[str, float]]:
    entry = SHORT_SOLVE[0]
    biases = [(c, parse_quantity(v, "voltage")) for c, v in entry["bias"].items()]
    sweep = entry["sweep"]
    start, stop, step = (parse_quantity(sweep[k], "voltage") for k in ("from", "to", "step"))
    return biases + [(sweep["contact"], start + k * step) for k in range(round((stop - start) / step) + 1)]


@pytest.fixture(scope="module")
def twins(tmp_path_factory) -> dict[str, tuple[dict, Path]]:
    work = tmp_path_factory.mktemp("box3d-twin")
    stretch = _stretch_twin(TINY3D, work)
    cases = {
        "stretch": {"yaml": str(stretch), "msh": str(work / "stretch.msh"), "biases": _short_biases(), "dump": True},
        "box": {"yaml": str(_box_twin(stretch, work)), "schema_only": True, "msh": str(work / "box.msh"),
                "biases": _short_biases(), "dump": True},
    }
    started = {key: _start(case) for key, case in cases.items()}
    return {key: (_collect(process), Path(cases[key]["msh"])) for key, process in started.items()}


@pytest.mark.slow
def test_stretch_and_box_twin_same_tets_and_currents(twins):
    stretch, box = (read_msh(twins[key][1]) for key in ("stretch", "box"))
    scale = np.max(np.abs(stretch["coords"]))
    np.testing.assert_allclose(box["coords"], stretch["coords"], rtol=0, atol=1e-12 * scale)
    for region in ("si", "ox"):
        a, b = (sorted(tuple(sorted(t)) for t in m["groups"][region][1]) for m in (stretch, box))
        assert a == b, region
    for name in ("gate", "source", "drain", "body", "si_ox"):
        a, b = (sorted(tuple(sorted(t)) for t in m["groups"][name][1]) for m in (stretch, box))
        assert a == b, name
    for region in ("si", "ox"):
        a, b = (twins[key][0]["regions"][region] for key in ("stretch", "box"))
        for name in ("x", "y", "z", "NodeVolume", "Donors", "Acceptors"):
            assert a.get(name) == b.get(name), (region, name)
        couple_a, couple_b = ({tuple(sorted(e)): c for e, c in zip(zip(*d["edges"]), d["EdgeCouple"])} for d in (a, b))
        assert couple_a == couple_b, region
    p_stretch, p_box = twins["stretch"][0]["points"], twins["box"][0]["points"]
    assert len(p_stretch) == len(p_box) and all(p["converged"] for p in p_stretch + p_box)
    for contact in p_stretch[0]["currents"]:
        a = np.array([p["currents"][contact] for p in p_stretch])
        b = np.array([p["currents"][contact] for p in p_box])
        scale = np.max(np.abs(a))
        assert np.max(np.abs(a - b)) <= TWIN_REL * scale, (contact, a, b)
