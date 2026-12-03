"""3D 구조 YAML(최상위 z, mesh.mesher) 스키마·검증·``sim check`` 요약 시험(devsim 없이).

기준 입력은 examples/mosfet3d/mosfet3d.yaml(3D)과 examples/mosfet2d.yaml(2D)이다. 거부 사례는 기준 YAML을 dict로
읽어 한 곳만 바꾸고, 기대하는 위치와 까닭(문구 그대로)을 단언한다.
"""

from __future__ import annotations

import math
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from opentcad import cli
from opentcad.structure import axis_nodes, load_structure, validate_structure
from opentcad.structure import validate as validate_module
from opentcad.structure.geometry import LENGTH_REL_TOL
from test_structure import DEL, apply_edits, base, base2d, issues_of

ROOT = Path(__file__).resolve().parent.parent
EXAMPLE_3D = ROOT / "examples" / "mosfet3d" / "mosfet3d.yaml"
EXAMPLE_2D_GMSH = ROOT / "examples" / "mosfet3d" / "mosfet2d-gmsh.yaml"
STAGE5 = Path(__file__).resolve().parent / "data" / "stage5"
TINY_3D = STAGE5 / "tiny3d.yaml"
TINY_2D_GMSH = STAGE5 / "tiny2d-gmsh.yaml"
STAGE6 = Path(__file__).resolve().parent / "data" / "stage6"
TINY_3D_DG = STAGE6 / "tiny3d-dg.yaml"
TINY_2D_DG = STAGE6 / "tiny2d-dg.yaml"
UM = 1e-4


def base3d() -> dict:
    return yaml.safe_load(EXAMPLE_3D.read_text(encoding="utf-8"))


B3 = base3d()

# (id, 기준 이름, 수정, 기대 (위치, 까닭))
Z_REJECTIONS = [
    ("z없음", "3d", {"z": DEL}, ("z", "dimension 3에는 z(width와 layers 또는 spacing)가 필요하다")),
    ("2D에z", "2d", {"z": {"width": "1 um", "layers": 2}}, ("z", "z는 dimension 3에서만 쓴다")),
    ("1D에z", "1d", {"z": {"width": "1 um", "layers": 2}}, ("z", "z는 dimension 3에서만 쓴다")),
    ("width0", "3d", {"z.width": "0 um"}, ("z.width", "0보다 커야 한다")),
    ("width음수", "3d", {"z.width": "-1 um"}, ("z.width", "0보다 커야 한다")),
    ("layers0", "3d", {"z.layers": 0}, ("z.layers", "1 이상의 정수여야 한다")),
    ("layers실수", "3d", {"z.layers": 2.5}, ("z.layers", "1 이상의 정수여야 한다")),
    ("layers문자열", "3d", {"z.layers": "3"}, ("z.layers", "1 이상의 정수여야 한다")),
    ("layers참거짓", "3d", {"z.layers": True}, ("z.layers", "1 이상의 정수여야 한다")),
    ("layers와spacing둘다", "3d", {"z.spacing": "0.1 um"}, ("z", "layers와 spacing 중 하나만 쓴다")),
    ("layers와spacing둘다없음", "3d", {"z.layers": DEL}, ("z", "layers와 spacing 중 하나만 쓴다")),
    ("spacing0", "3d", {"z.layers": DEL, "z.spacing": "0 um"}, ("z.spacing", "0보다 크고 width 이하여야 한다")),
    ("spacing폭초과", "3d", {"z.layers": DEL, "z.spacing": "0.6 um"}, ("z.spacing", "0보다 크고 width 이하여야 한다")),
    ("층너무많음", "3d", {"z.layers": 10**9}, ("z.layers", f"메쉬 노드가 너무 많다({10**9 + 1})")),
    ("spacing층너무많음", "3d", {"z.layers": DEL, "z.spacing": "3e-8 um"}, ("z.layers", f"메쉬 노드가 너무 많다({math.ceil(0.5 / 3e-8) + 1})")),
    ("3D에devsim", "3d", {"mesh.mesher": "devsim"}, ("mesh.mesher", "dimension 3은 gmsh만 쓴다")),
    ("1D에mesher", "1d", {"mesh.mesher": "gmsh"}, ("mesh.mesher", "dimension 1에는 쓸 수 없다")),
    ("1D에mesher_devsim", "1d", {"mesh.mesher": "devsim"}, ("mesh.mesher", "dimension 1에는 쓸 수 없다")),
]
BASES = {"1d": base, "2d": base2d, "3d": base3d}


@pytest.mark.parametrize("kind, edits, expected", [pytest.param(k, e, x, id=i) for i, k, e, x in Z_REJECTIONS])
def test_z_mesher_거부_문구와_위치(kind, edits, expected):
    issues = issues_of(apply_edits(BASES[kind](), edits))
    assert expected in [(i.loc, i.message) for i in issues], issues


@pytest.mark.parametrize(
    "edits, loc",
    [({"z.width": "0.5"}, "z.width"), ({"z.layers": DEL, "z.spacing": "0.1"}, "z.spacing"), ({"z.width": "0.5 V"}, "z.width")],
)
def test_z_단위_오류는_필드_위치로_나온다(edits, loc):
    issues = issues_of(apply_edits(B3, edits))
    assert [i.loc for i in issues] == [loc], issues


def test_모르는_mesher와_z의_모르는_키는_스키마가_거부():
    issues = issues_of(apply_edits(B3, {"mesh.mesher": "tetgen", "z.depth": "1 um"}))
    assert {i.loc for i in issues} == {"mesh.mesher", "z.depth"}, issues


def test_z_층_상한은_배열_없이_거부(monkeypatch):
    data = apply_edits(B3, {"z.layers": 10**9})
    real_nodes = validate_module.mesh_nodes
    calls = []

    def counted_nodes(lines):
        calls.append(lines)
        return real_nodes(lines)

    def no_array(*args, **kwargs):
        raise AssertionError("z 층 상한 거부가 배열을 만들었다")

    monkeypatch.setattr(validate_module, "mesh_nodes", counted_nodes)
    monkeypatch.setattr(validate_module, "classify_cells", no_array)
    monkeypatch.setattr(validate_module, "z_layers", no_array)  # layers가 주어지면 spacing 환산도 부르지 않는다
    issues = issues_of(data)
    assert len(calls) == 2  # 단면 축 x·y만 복제한다(z 축은 복제하지 않는다)
    assert [(i.loc, i.message) for i in issues] == [("z.layers", f"메쉬 노드가 너무 많다({10**9 + 1})")]


def test_z_층_상한_경계():
    validate_structure(apply_edits(B3, {"z.layers": 99_999}), "t.yaml")  # 노드 100000개는 통과
    issues = issues_of(apply_edits(B3, {"z.layers": 100_000}))
    assert [(i.loc, i.message) for i in issues] == [("z.layers", "메쉬 노드가 너무 많다(100001)")]


@pytest.mark.parametrize("path", [EXAMPLE_3D, EXAMPLE_2D_GMSH, TINY_3D, TINY_2D_GMSH, TINY_3D_DG, TINY_2D_DG], ids=lambda p: p.name)
def test_예제와_tiny_구조는_통과(path):
    structure = load_structure(path)
    assert structure.dimension in (2, 3)
    if structure.dimension == 3:
        assert structure.z is not None and structure.mesh.mesher is None
    else:
        assert structure.z is None and structure.mesh.mesher == "gmsh"


@pytest.mark.parametrize(
    "z, layers",
    [
        ({"width": "0.5 um", "layers": 5}, 5),
        ({"width": "0.5 um", "spacing": "0.1 um"}, 5),
        ({"width": "0.5 um", "spacing": "0.3 um"}, math.ceil(0.5 / 0.3)),
        ({"width": "0.3 um", "spacing": "0.1 um"}, 3),  # 0.3/0.1 = 2.9999999999999996: 1e-9 여유로 3층
        ({"width": "0.5 um", "spacing": "0.5 um"}, 1),
    ],
)
def test_z_층_수(z, layers):
    structure = validate_structure(apply_edits(B3, {"z": z}), "t.yaml")
    assert structure.z.n_layers == layers
    assert structure.z.width == pytest.approx(float(z["width"].split()[0]) * UM, rel=1e-15)


@pytest.mark.parametrize(
    "model, message",
    [
        ("bandgap_narrowing.slotboom", "'bandgap_narrowing.slotboom'는 1D·2D에서만 쓴다"),
        ("statistics.fermi_dirac", "'statistics.fermi_dirac'는 1D·2D에서만 쓴다"),
        ("mobility.philips_surface", "'mobility.philips_surface'는 2D에서만 쓴다"),
    ],
)
def test_3D에서_2D전용_확장_모델은_R7로_거부(model, message):
    issues = issues_of(apply_edits(B3, {"physics.models": [*B3["physics"]["models"], model]}))
    assert [(i.loc, i.message) for i in issues] == [("physics.models.4", message)]


def test_3D에서_klaassen과_요소_전자·정공_연속은_통과():
    models = ["poisson", "continuity", "srh", "mobility.klaassen", "continuity.electron_element", "continuity.hole_element"]
    for chosen in (models, models[:4]):  # 6a 묶음, klaassen만
        structure = validate_structure(apply_edits(B3, {"physics.models": chosen}), "t.yaml")
        assert list(structure.physics.models) == chosen


def test_3D에서_density_gradient는_통과하고_요소_전자_연속과_함께면_R8로_거부():
    dg = "density_gradient.electron"
    chosen = [*B3["physics"]["models"], dg]
    assert list(validate_structure(apply_edits(B3, {"physics.models": chosen}), "t.yaml").physics.models) == chosen
    issues = issues_of(apply_edits(B3, {"physics.models": [*B3["physics"]["models"], "continuity.electron_element", dg]}))
    assert [(i.loc, i.message) for i in issues] == [
        ("physics.models.5", f"'{dg}'는 'continuity.electron_element'(요소 전자 전류)와 함께 쓸 수 없다(4b는 edge 전류만 고친다)")
    ]


def test_3D에서_정공_요소_연속만_켜면_requires로_거부():
    issues = issues_of(apply_edits(B3, {"physics.models": ["poisson", "continuity", "srh", "mobility.klaassen", "continuity.hole_element"]}))
    assert [(i.loc, i.message) for i in issues] == [
        ("physics.models.4", "'continuity.hole_element'는 'continuity.electron_element'가 필요하다")
    ]


def test_3D_단면은_2D_규칙으로_검사한다():
    issues = issues_of(apply_edits(B3, {"mesh.y": DEL, "device": DEL, "doping.1.x": ["0 um", "0.51 um"], "regions.0.z": ["0 um", "1 um"]}))
    found = [(i.loc, i.message) for i in issues]
    assert ("mesh.y", "dimension 3에는 mesh.y(메쉬 선 목록)가 필요하다") in found
    assert ("device", "dimension 3은 device.kind: mosfet이 필수다") in found
    assert any(loc == "regions.0.z" and "최상위 z" in m for loc, m in found)
    assert not any("2D" in m for _, m in found)


def test_2D_gmsh는_air_예약_이름을_검사하지_않는다():
    edits = {"regions.1.name": "air", "doping": base2d()["doping"]}
    reserved = [i for i in issues_of(apply_edits(base2d(), {**edits, "foo": 1})) if "예약" in i.message]
    assert reserved  # devsim(생략) 2D는 그대로 거부
    issues = issues_of(apply_edits(base2d(), {**edits, "mesh.mesher": "gmsh", "foo": 1}))
    assert not any("예약" in i.message for i in issues)


def test_기본값_키는_dump에서_빠진다():
    two = load_structure(ROOT / "examples" / "mosfet2d.yaml").model_dump(mode="json", by_alias=True)
    assert "z" not in two and "mesher" not in two["mesh"]
    three = load_structure(EXAMPLE_3D).model_dump(mode="json", by_alias=True)
    assert three["z"] == {"width": pytest.approx(0.5 * UM, rel=1e-15), "layers": 5} and "mesher" not in three["mesh"]
    gmsh = load_structure(EXAMPLE_2D_GMSH).model_dump(mode="json", by_alias=True)
    assert gmsh["mesh"]["mesher"] == "gmsh"


def _check_lines(path: Path, capsys) -> list[str]:
    assert cli.main(["check", str(path)]) == 0
    return capsys.readouterr().out.splitlines()


@pytest.mark.parametrize("path", [EXAMPLE_3D, TINY_3D], ids=lambda p: p.name)
def test_sim_check_3D_요약의_노드_수는_축_노드에서_다시_센_값과_같다(path, capsys):
    structure = load_structure(path)
    lines = _check_lines(path, capsys)
    nodes = axis_nodes(structure)
    si = next(r for r in structure.regions if r.material == "Si")
    eps = LENGTH_REL_TOL * max(
        max(getattr(r, a)[1] for r in structure.regions) - min(getattr(r, a)[0] for r in structure.regions) for a in ("x", "y")
    )
    counts = {a: int(((nodes[a] >= getattr(si, a)[0] - eps) & (nodes[a] <= getattr(si, a)[1] + eps)).sum()) for a in ("x", "y")}
    layers = structure.z.layers
    assert "차원: 3D" in lines
    assert f"3D 노드: {counts['x'] * counts['y'] * (layers + 1)}개" in lines
    width = f"{structure.z.width / UM:g} um"
    assert f"메쉬 z: 폭 {width}, 층 {layers}, 노드 {layers + 1}개" in lines
    assert "메셔: gmsh" in lines
    assert any(line.startswith("  L = ") and line.endswith(f"W = {width}") for line in lines)


def test_sim_check_2D_gmsh_요약은_devsim_요약에_메셔_한_줄만_더한다(tmp_path, capsys):
    devsim = tmp_path / "devsim.yaml"
    devsim.write_text(TINY_2D_GMSH.read_text(encoding="utf-8").replace("  mesher: gmsh\n", ""), encoding="utf-8")
    plain = _check_lines(devsim, capsys)
    gmsh = _check_lines(TINY_2D_GMSH, capsys)
    assert [line for line in gmsh if line != "메셔: gmsh"] == plain
    assert gmsh.count("메셔: gmsh") == 1
    explicit = tmp_path / "explicit.yaml"
    explicit.write_text(TINY_2D_GMSH.read_text(encoding="utf-8").replace("mesher: gmsh", "mesher: devsim"), encoding="utf-8")
    assert _check_lines(explicit, capsys) == plain


def test_sim_run_mesh_check은_3D에서_사용법_오류(tmp_path, capsys):
    assert cli.main(["run", str(TINY_3D), "--mesh-check", "--out", str(tmp_path / "out")]) == 2
    assert "sim run: --mesh-check는 dimension 2 MOSFET에만 쓴다" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_sim_check_3D는_devsim을_불러오지_않는다(tmp_path):
    code = "import sys; from opentcad import cli; code = cli.main(['check', sys.argv[1]]); print('devsim' in sys.modules, code)"
    result = subprocess.run([sys.executable, "-c", code, str(EXAMPLE_3D)], cwd=tmp_path, capture_output=True,
                            encoding="utf-8", env={**os.environ, "PYTHONIOENCODING": "utf-8"}, check=False,
                            stdin=subprocess.DEVNULL)
    assert result.returncode == 0, result.stderr
    assert result.stdout.splitlines()[-1] == "False 0"
    assert re.search(r"^3D 노드: \d+개$", result.stdout, re.M)
