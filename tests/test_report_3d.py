"""3D MOSFET report.html 시험(devsim 불필요).

RunWriter로 합성 3D 결과를 쓴다: 텐서 격자의 칸마다 사면체 6개(Kuhn 분할)인 Si와 그 위 산화막, 선형 게이트 스윕 5점,
필드는 점 0·k*(= 2)·마지막 점. extract.json과 verify.json은 손으로 쓴 시험용 값이고 추출·판정 계산은 이 시험의 대상이 아니다.
기대값은 격자 크기(NX·NY·NZ)와 좌표에서 구한다. 글리프 경고(UserWarning)는 실패로 본다.
"""

import base64
import itertools
import json
import re
import shutil
from pathlib import Path

import numpy as np
import pytest
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from opentcad.report import build_report
from opentcad.report.figures_mosfet import (
    MOSFET_CAPTIONS,
    MOSFET_FIGURES,
    NOT_TETRAHEDRAL,
    MosfetFigureData,
    cross_section,
    mosfet_figures,
    section_triangles,
    z_section,
)
from opentcad.results import RunWriter, load_run

pytestmark = pytest.mark.filterwarnings("error::UserWarning")

DATA_URI = "data:image/svg+xml;base64,"
UM = 1e-4  # cm
XS = np.arange(7) * 0.5 * UM  # Si x 층
YS = np.array([0.0, 0.1, 0.2, 1.0]) * UM  # Si y 층
OX_XS = XS[2:5]  # 산화막 x 구간 [1, 2] um, 가운데 1.5 um은 노드 층이다
OX_YS = np.array([-0.01, 0.0]) * UM
WIDTH = 0.2 * UM
X_J = 0.1 * UM
K_STAR = 2
POINTS = range(5)
FIELD_POINTS = (0, K_STAR, 4)
CONTACTS = ("gate", "source", "drain", "body")
MAPS = range(3, 9)  # 11개 중 단면 맵 6개(x–y 넷 + y–z 둘)
ALL_MAPS = {"map_potential_eq", "map_potential_kstar", "map_electrons_eq", "map_electrons_kstar",
            "map_potential_cross_kstar", "map_electrons_cross_kstar"}


def _zs(n_layers: int) -> np.ndarray:
    return np.linspace(0.0, WIDTH, n_layers + 1)


def _kuhn_region(xs: np.ndarray, ys: np.ndarray, zs: np.ndarray, doping: float) -> dict[str, np.ndarray]:
    """텐서 격자 칸마다 사면체 6개: 꼭짓점 (0,0,0)에서 (1,1,1)로 축을 하나씩 더해 가는 길 여섯."""
    nx, ny, nz = len(xs), len(ys), len(zs)
    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
    coords = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)
    index = np.arange(nx * ny * nz).reshape(nx, ny, nz)
    tets = []
    for i, j, k in itertools.product(range(nx - 1), range(ny - 1), range(nz - 1)):
        for order in itertools.permutations(range(3)):
            corner = [i, j, k]
            path = [index[tuple(corner)]]
            for axis in order:
                corner[axis] += 1
                path.append(index[tuple(corner)])
            tets.append(path)
    elements = np.array(tets)
    pairs = np.concatenate([elements[:, [a, b]] for a, b in itertools.combinations(range(4), 2)])
    edges = np.unique(np.sort(pairs, axis=1), axis=0)
    n, e = len(coords), len(edges)
    return {
        "coords": coords, "edges": edges, "elements": elements,
        "NodeVolume": np.full(n, 1e-15), "EdgeCouple": np.ones(e), "EdgeLength": np.full(e, 1e-5),
        "NetDoping": np.full(n, doping), "Donors": np.full(n, max(doping, 0.0)), "Acceptors": np.full(n, max(-doping, 0.0)),
    }


def _fields(regions: dict[str, dict[str, np.ndarray]], vg: float) -> dict[str, dict[str, np.ndarray]]:
    """좌표의 매끄러운 함수(세 축 모두에 기울기가 있다). 산화막은 Potential만."""
    out = {}
    for name, region in regions.items():
        x, y, z = region["coords"].T
        out[name] = {"Potential": vg * np.exp(-y / X_J) + 0.1 * x / XS[-1] + 0.05 * z / WIDTH}
    y = regions["si"]["coords"][:, 1]
    out["si"]["Electrons"] = 1e3 + 1e18 * vg * np.exp(-y / (0.2 * X_J))
    out["si"]["Holes"] = np.full(len(y), 1e17)
    return out


def _make_run(path: Path, *, z_layers: int = 2, device_update: dict | None = None) -> Path:
    """``device_update``는 run.json device에 덮어쓸 키(3D 상자 모드의 ``x_j: None``·``geometry``·``center`` 등)다."""
    zs = _zs(z_layers)
    regions = {"si": _kuhn_region(XS, YS, zs, -1e17), "ox": _kuhn_region(OX_XS, OX_YS, zs, 0.0)}
    device = {
        "kind": "mosfet", "channel": "n", "roles": {c: c for c in CONTACTS}, "L": float(OX_XS[-1] - OX_XS[0]),
        "t_ox": float(-OX_YS[0]), "W": WIDTH, "C_ox": 3.4515e-7, "x_j": X_J, "n_a": 1e17, "n_d": 1e20,
        "gate_region": "ox", "semiconductor_region": "si",
        **(device_update or {}),
    }
    sweep = {"name": "lin", "contact": "gate", "from": 0.0, "to": 0.4, "step": 0.1, "n_requested": len(POINTS),
             "bias": {"source": 0.0, "drain": 0.05, "body": 0.0}}
    meta = {
        "name": "synthetic-3d", "solver": "devsim", "role": "primary", "dimension": 3,
        "units": {"length": "cm", "potential": "V", "concentration": "cm^-3", "edge_current_density": "A/cm^2",
                  "terminal_current": "A"},
        "current_method": "contact_current", "temperature": 300.0, "device": device, "sweeps": [sweep],
    }
    w = RunWriter(path, meta)

    def nodes(name: str, mask) -> np.ndarray:
        x, y, _ = regions[name]["coords"].T
        return np.flatnonzero(mask(x, y))

    contacts = {
        "gate": {"ox": nodes("ox", lambda x, y: y == OX_YS[0])},
        "source": {"si": nodes("si", lambda x, y: (y == 0.0) & (x < OX_XS[0]))},
        "drain": {"si": nodes("si", lambda x, y: (y == 0.0) & (x > OX_XS[-1]))},
        "body": {"si": nodes("si", lambda x, y: y == YS[-1])},
    }
    w.write_mesh(regions, contacts, region_materials={"si": "Si", "ox": "SiO2"},
                 contact_types={"gate": "oxide", "source": "ohmic", "drain": "ohmic", "body": "ohmic"})
    for k in POINTS:
        vg = 0.1 * k
        i_d = 1e-12 * 10.0**k
        bias = {"gate": vg, "source": 0.0, "drain": 0.05, "body": 0.0}
        currents = {"gate": (0.0, 0.0, 0.0), "source": (-i_d, 0.0, -i_d), "drain": (i_d, 0.0, i_d), "body": (0.0, 0.0, 0.0)}
        w.add_point("lin", k, bias, currents, _fields(regions, vg) if k in FIELD_POINTS else {})
        w.log_attempt(sweep="lin", attempt=k, point=k, contact="gate", bias=vg, step=0.1, converged=True,
                      iterations=3 + k, region="si", equation="PotentialEquation", abs_error=1e-12, rel_error=1e-9)
    w.finish_sweep("lin", "ok")
    w.close("ok")

    points = list(POINTS)
    extract = {
        "schema_version": 1, "kind": "opentcad.extraction",
        "device": {k: device[k] for k in ("kind", "channel", "L", "t_ox", "W", "C_ox")},
        "i_crit": 1e-7 * device["W"] / device["L"], "i_floor": 1e-16, "i_leak": 1e-12, "linear_sweep": "lin",
        "sweeps": {"lin": {
            "v_d": 0.05, "points": points,
            "vth": {"value": 0.25, "points": [2, 3]},
            "ss": {"value": 100.0, "points": [0, 1, 2], "n_points": 3},
            "mu_ext": {"value": 400.0, "gm": 1e-9, "point": K_STAR, "points": [1, 3], "vg": 0.1 * K_STAR},
            "vth_max_gm": {"value": 0.2, "points": [2, 3, 4]},
        }},
    }
    card = {"id": "S3-3", "title": "열평형 전류", "passed": True, "value": 1e-18, "limit": 1e-15, "unit": "A",
            "details": {}, "severity": "error"}
    verify = {"schema_version": 1, "cards": [card], "noise_floor": {"devsim": 1e-16}, "diagnostics": {}}
    for name, doc in (("extract.json", extract), ("verify.json", verify)):
        (path / name).write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    return path


@pytest.fixture(scope="module")
def run_dir(tmp_path_factory) -> Path:
    path = _make_run(tmp_path_factory.mktemp("report-3d") / "run")
    build_report(path)
    return path


@pytest.fixture(scope="module")
def html_text(run_dir) -> str:
    return (run_dir / "report.html").read_text(encoding="utf-8")


def _svgs(html: str) -> list[str]:
    return [base64.b64decode(p).decode("utf-8") for p in re.findall(r'src="data:image/svg\+xml;base64,([^"]+)"', html)]


def _copy(run_dir: Path, tmp_path: Path) -> Path:
    out = tmp_path / "run"
    shutil.copytree(run_dir, out, ignore=shutil.ignore_patterns("report.html"))
    return out


def test_report_has_two_more_figures_than_2d_and_six_raster_maps(html_text):
    figures, captions = mosfet_figures(3)
    assert len(figures) == len(captions) == len(MOSFET_FIGURES) + 2
    assert html_text.count(DATA_URI) == len(MOSFET_FIGURES) + 2 and "그림 없음:" not in html_text
    assert [f.__name__ for f in figures[7:9]] == ["map_potential_cross_kstar", "map_electrons_cross_kstar"]
    assert figures[:7] == MOSFET_FIGURES[:7] and figures[9:] == MOSFET_FIGURES[7:]  # 새 그림은 기존 맵 바로 뒤
    svgs = _svgs(html_text)
    assert [("<image" in svg) for svg in svgs] == [k in MAPS for k in range(len(svgs))]
    assert "<script" not in html_text and "http://" not in html_text and "https://" not in html_text


def test_2d_and_1d_keep_the_nine_figures():
    for dimension in (1, 2):
        figures, captions = mosfet_figures(dimension)
        assert figures is MOSFET_FIGURES and captions is MOSFET_CAPTIONS


def test_same_input_builds_the_same_bytes(run_dir):
    first = (run_dir / "report.html").read_bytes()
    assert build_report(run_dir).read_bytes() == first


def test_figure_text_is_ascii(run_dir, html_text, monkeypatch):
    """그림에 써 넣은 글자(제목·축 이름·범례·컨러바·본문 글)는 ASCII다. 눈금 숫자는 matplotlib이 만든다(빼기 기호 U+2212)."""
    written: list[str] = []
    original = Figure.savefig

    def spy(self, *args, **kwargs):
        for ax in self.axes:
            written.extend([ax.get_title(), ax.get_xlabel(), ax.get_ylabel(), *(t.get_text() for t in ax.texts)])
            if ax.get_legend() is not None:
                written.extend(t.get_text() for t in ax.get_legend().get_texts())
        return original(self, *args, **kwargs)

    monkeypatch.setattr(Figure, "savefig", spy)
    data = MosfetFigureData.from_run(load_run(run_dir))
    figures, _ = mosfet_figures(3)
    for fig in figures:
        fig(data)
    written = [text for text in written if text]
    assert len(written) >= 3 * len(figures) and all(text.isascii() for text in written), written
    assert any("z = " in text for text in written) and any("x = " in text for text in written)
    for k, svg in enumerate(_svgs(html_text)):
        assert "<text" not in svg and not re.search("[\u1100-\u11ff\u3130-\u318f\uac00-\ud7a3]", svg), k  # 글자는 path, 한글 없음


def test_section_triangle_counts_follow_the_section_grid(run_dir):
    run = load_run(run_dir)
    zs = _zs(2)
    mid, cross = z_section(run), cross_section(run)
    assert (mid.axis, mid.value, mid.n_layers) == (2, zs[1], len(zs))  # W/2는 가운데 노드 층
    assert (cross.axis, cross.value, cross.n_layers) == (0, 0.5 * (OX_XS[0] + OX_XS[-1]), len(XS))
    for name, xs, ys in (("si", XS, YS), ("ox", OX_XS, OX_YS)):
        region = run.mesh.regions[name]
        assert len(mid.triangles[name]) == 2 * (len(xs) - 1) * (len(ys) - 1)
        assert len(cross.triangles[name]) == 2 * (len(ys) - 1) * (len(zs) - 1)
        for section in (mid, cross):
            tri = section.triangles[name]
            assert np.all(region.coords[tri, section.axis] == section.value)  # 세 노드가 모두 그 층에 있다
            assert np.all(tri[:, 0] < tri[:, 1]) and np.all(tri[:, 1] < tri[:, 2])
            assert len(np.unique(tri, axis=0)) == len(tri)
            assert [tuple(row) for row in tri] == sorted(tuple(row) for row in tri)
    assert len(section_triangles(run.mesh.regions["si"], 2, 0.5 * (zs[0] + zs[1]))) == 0  # 노드 층이 아닌 자리


def test_z_layer_tie_takes_the_smaller_one(tmp_path):
    run = load_run(_make_run(tmp_path / "run", z_layers=1))  # 층이 z = 0과 W뿐이라 W/2에서 거리가 같다
    section = z_section(run)
    assert section.value == 0.0 and section.n_layers == 2
    assert len(section.triangles["si"]) == 2 * (len(XS) - 1) * (len(YS) - 1)
    assert "그림 없음:" not in build_report(run.path).read_text(encoding="utf-8")


def test_titles_name_the_section_and_cross_maps_use_z_axis(run_dir, monkeypatch):
    titles, xlabels, xlims = [], [], []
    monkeypatch.setattr(Axes, "set_title", lambda self, text, *a, **kw: titles.append(text))
    original_xlabel, original_xlim = Axes.set_xlabel, Axes.set_xlim
    monkeypatch.setattr(Axes, "set_xlabel", lambda self, text, *a, **kw: (xlabels.append(text), original_xlabel(self, text, *a, **kw))[1])
    monkeypatch.setattr(Axes, "set_xlim", lambda self, *a, **kw: (xlims.append(a), original_xlim(self, *a, **kw))[1])
    data = MosfetFigureData.from_run(load_run(run_dir))
    figures, _ = mosfet_figures(3)
    for fig in figures[3:9]:
        fig(data)
    z_um, x_um = 0.5 * WIDTH / UM, 0.5 * (OX_XS[0] + OX_XS[-1]) / UM
    assert all(t.endswith(f"\nz = {z_um:.3g} um") for t in titles[:4]) and all(t.isascii() for t in titles)
    assert all(t.endswith(f"\nx = {x_um:.3g} um") for t in titles[4:]) and len(titles) == 6
    maps_x = [label for label in xlabels if "mu" in label]
    assert maps_x == ["$x$ ($\\mu$m)"] * 4 + ["$z$ ($\\mu$m)"] * 2
    # 맵 함수가 건 범위만 고른다(float 둘). matplotlib 안쪽의 호출은 배열 하나나 정수 (0, 1)이다
    own = [a for a in xlims if len(a) == 2 and all(type(v) is float for v in a)]
    assert own[:4] == [(0.0, pytest.approx(XS[-1] / UM))] * 4 and own[4:] == [(0.0, pytest.approx(WIDTH / UM))] * 2


def test_summary_and_extraction_show_dimension_width_layer_and_ampere(html_text):
    sub = re.search(r'<p class="sub">(.*?)</p>', html_text).group(1)
    assert "· 3D ·" in sub and f"W = {WIDTH / UM:.4g} µm" in sub
    assert f"z 노드 층 {len(_zs(2))}개 중 z = {0.5 * WIDTH / UM:.4g} µm 층" in sub
    section = re.search(r'<section id="extraction">.*?</section>', html_text, re.DOTALL).group(0)
    assert "W = z 폭: 3D 전류는 A" in section and "A/cm" not in section and "W = 1 cm" not in section
    for label in ("I_crit", "I_floor"):
        row = re.search(rf'<tr><th scope="row">{label}</th>.*?</tr>', section).group(0)
        assert "<td>A</td>" in row, row


def test_gm_axis_unit_follows_terminal_current_unit(run_dir, monkeypatch):
    labels = []
    original = Axes.set_ylabel
    monkeypatch.setattr(Axes, "set_ylabel", lambda self, text, *a, **kw: (labels.append(text), original(self, text, *a, **kw))[1])
    data = MosfetFigureData.from_run(load_run(run_dir))
    for fig in MOSFET_FIGURES[:3]:
        fig(data)
    assert labels == ["$|I_d|$ (A)", "$I_d$ (A)", "$g_m$ (S)"]


def test_run_without_field_files_gives_six_empty_maps_with_reasons(run_dir, tmp_path):
    out = _copy(run_dir, tmp_path)
    for path in (out / "fields" / "lin").glob("*.npz"):
        path.unlink()
    data = MosfetFigureData.from_run(load_run(out))
    assert set(data.notes) == ALL_MAPS and data.fields0 is None and data.fields_k is None
    html = build_report(out).read_text(encoding="utf-8")  # 예외 없이 리포트가 나온다
    svgs = _svgs(html)
    assert len(svgs) == len(MOSFET_FIGURES) + 2 and all("<image" not in svg for svg in svgs)
    assert html.count("그림 없음:") == 6
    assert html.count("점 0의 필드를 읽을 수 없다: 필드 파일이 없다") == 2
    assert html.count(f"점 {K_STAR}의 필드를 읽을 수 없다: 필드 파일이 없다") == 4


def test_missing_kstar_field_empties_the_four_kstar_maps_only(run_dir, tmp_path):
    out = _copy(run_dir, tmp_path)
    (out / "fields" / "lin" / f"{K_STAR:04d}.npz").unlink()
    data = MosfetFigureData.from_run(load_run(out))
    assert set(data.notes) == ALL_MAPS - {"map_potential_eq", "map_electrons_eq"}
    svgs = _svgs(build_report(out).read_text(encoding="utf-8"))
    assert [k for k in MAPS if "<image" in svgs[k]] == [3, 5]


@pytest.mark.parametrize("gate_region", [None, "nope"], ids=["missing", "not-in-mesh"])
def test_dimension_3_run_without_usable_gate_region_empties_only_the_two_cross_maps(run_dir, tmp_path, gate_region):
    reason = "3D 채널 가로 단면에는 메쉬에 있는 run.json device.gate_region이 필요하다"
    out = _copy(run_dir, tmp_path)
    doc = json.loads((out / "run.json").read_text(encoding="utf-8"))
    if gate_region is None:
        del doc["device"]["gate_region"]
    else:
        doc["device"]["gate_region"] = gate_region
    (out / "run.json").write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    data = MosfetFigureData.from_run(load_run(out))  # KeyError 없이 만들어진다
    assert data.section_z is not None and data.section_x is None
    assert data.notes == {"map_potential_cross_kstar": reason, "map_electrons_cross_kstar": reason}
    html = build_report(out).read_text(encoding="utf-8")
    svgs = _svgs(html)
    assert len(svgs) == len(MOSFET_FIGURES) + 2  # 그림 수는 그대로
    assert [("<image" in svg) for svg in svgs] == [k in MAPS and k not in (7, 8) for k in range(len(svgs))]
    assert html.count("그림 없음:") == 2 and html.count(reason) == 2


def test_dimension_3_run_with_triangle_mesh_gives_reason_instead_of_exception(run_dir, tmp_path):
    out = _copy(run_dir, tmp_path)
    with np.load(out / "mesh.npz") as npz:
        arrays = {key: npz[key] for key in npz.files}
    arrays["region/si/elements"] = arrays["region/si/elements"][:, :3]  # 사면체가 아니라 삼각형
    np.savez(out / "mesh.npz", **arrays)
    data = MosfetFigureData.from_run(load_run(out))
    assert data.section_z is None and data.section_x is None
    assert set(data.notes) == ALL_MAPS and set(data.notes.values()) == {NOT_TETRAHEDRAL}
    html = build_report(out).read_text(encoding="utf-8")
    assert html.count("그림 없음:") == 6 and "z 노드 층" not in html and f"W = {WIDTH / UM:.4g} µm" in html


def test_box_mode_sections_follow_center_and_maps_use_region_range(tmp_path, monkeypatch):
    """3D 상자 모드(device.geometry "box", x_j null): x–y 단면은 center의 z, y–z 단면은 center의 x 층에서 자르고,
    맵의 y 범위는 [−t_ox, 2 x_j] 대신 그린 영역의 y 범위다. center는 W/2·산화막 가운데와 다른 노드 층으로 둔다."""
    zs = _zs(4)
    center = [float(XS[1]), float(0.5 * (YS[0] + YS[-1])), float(zs[1])]
    run = load_run(_make_run(tmp_path / "run", z_layers=4,
                             device_update={"x_j": None, "geometry": "box", "center": center,
                                            "roles": {**{c: c for c in CONTACTS}, "body": None}}))
    mid, cross = z_section(run), cross_section(run)
    assert (mid.axis, mid.value) == (2, zs[1]) and (cross.axis, cross.value) == (0, XS[1])
    assert len(cross.triangles["si"]) == 2 * (len(YS) - 1) * (len(zs) - 1) and len(cross.triangles["ox"]) == 0
    ylims = []
    original = Axes.set_ylim
    monkeypatch.setattr(Axes, "set_ylim", lambda self, *a, **kw: (ylims.append(a), original(self, *a, **kw))[1])
    data = MosfetFigureData.from_run(run)
    assert not set(data.notes) & ALL_MAPS
    figures, _ = mosfet_figures(3)
    for fig in figures[3:9]:
        fig(data)
    own = [a for a in ylims if len(a) == 2 and all(type(v) is float for v in a)]
    # y는 아래로 증가. x–y 전위 맵 둘은 Si와 산화막(위 끝이 산화막 바깥), 전자 맵 둘(Si에만 Electrons)과
    # y–z 맵 둘(단면에 놓인 영역은 Si뿐)은 Si의 y 범위다.
    with_ox, si_only = (pytest.approx(YS[-1] / UM), pytest.approx(OX_YS[0] / UM)), (pytest.approx(YS[-1] / UM), 0.0)
    assert own == [with_ox] * 2 + [si_only] * 4
    html = build_report(run.path).read_text(encoding="utf-8")
    assert "그림 없음:" not in html
    svgs = _svgs(html)
    assert [("<image" in svg) for svg in svgs] == [k in MAPS for k in range(len(svgs))]
