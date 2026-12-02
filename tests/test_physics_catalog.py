"""모델 카탈로그(physics/models.py) 시험: 표, 진입 함수, 파라미터 이름, 조합 규칙 R1–R9(devsim 없이)."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from opentcad.physics import models
from opentcad.physics.models import (
    CONTACT_TYPES,
    INTERFACE_TYPES,
    MODELS,
    ModelSpec,
    check,
    entry,
    parameters,
)

PHYSICS_DIR = Path(models.__file__).parent
N20_SMALL = Path(__file__).resolve().parent / "data" / "stage4b" / "n20-small.yaml"

# (이름, requires, group, dimensions, note)
TABLE = [
    ("poisson", (), None, {1, 2, 3}, "poisson.md"),
    ("continuity", ("poisson",), None, {1, 2, 3}, "continuity.md"),
    ("srh", ("continuity",), None, {1, 2, 3}, "srh.md"),
    ("mobility.constant", ("continuity",), "mobility.bulk", {1, 2, 3}, "mobility_constant.md"),
    ("mobility.klaassen", ("continuity",), "mobility.bulk", {1, 2, 3}, "klaassen.md"),
    ("continuity.electron_element", ("continuity",), None, {2, 3}, "element_continuity.md"),
    (
        "mobility.philips_surface",
        ("mobility.klaassen", "continuity.electron_element"),
        None,
        {2},
        "philips_surface.md",
    ),
    ("velocity_saturation.philips", ("continuity.electron_element",), None, {2}, "velocity_saturation.md"),
    ("bandgap_narrowing.slotboom", ("continuity",), None, {1, 2}, "bandgap_narrowing.md"),
    ("statistics.fermi_dirac", ("continuity",), None, {1, 2}, "fermi_dirac.md"),
    ("velocity_saturation.philips_fulljac", ("continuity.electron_element",), None, {2}, "velocity_saturation.md"),
    ("impact_ionization.vanoverstraeten", ("continuity",), None, {1, 2}, "impact_ionization.md"),
    ("density_gradient.electron", ("continuity",), None, {1, 2, 3}, "density_gradient.md"),
    ("continuity.hole_element", ("continuity.electron_element",), None, {2, 3}, "element_continuity.md"),
]

KLA_2D = [
    "poisson",
    "continuity",
    "srh",
    "mobility.klaassen",
    "continuity.electron_element",
    "mobility.philips_surface",
    "velocity_saturation.philips",
]


def test_모델_표의_이름_순서_의존_배타_차원이_같다():
    assert list(MODELS) == [row[0] for row in TABLE]
    for name, requires, group, dimensions, note in TABLE:
        spec = MODELS[name]
        assert isinstance(spec, ModelSpec) and spec.name == name
        assert (spec.requires, spec.group, spec.dimensions, spec.note) == (
            requires,
            group,
            frozenset(dimensions),
            note,
        ), name
        assert spec.description


def test_모든_entry가_callable로_풀리고_상수_이동도만_없다():
    for name, spec in MODELS.items():
        function = entry(name)
        if name == "mobility.constant":
            assert spec.entry is None and function is None
        else:
            assert callable(function), name
            assert spec.entry == f"{function.__module__}:{function.__name__}"


def test_note_파일이_있다():
    for spec in MODELS.values():
        assert (PHYSICS_DIR / spec.note).is_file(), spec.note


def test_접촉_계면_종류도_진입_함수로_풀린다():
    import importlib

    assert list(CONTACT_TYPES) == ["ohmic", "oxide"]
    assert list(INTERFACE_TYPES) == ["semiconductor_insulator", "semiconductor_semiconductor"]
    for target in (*CONTACT_TYPES.values(), *INTERFACE_TYPES.values()):
        module, function = target.split(":")
        assert callable(getattr(importlib.import_module(module), function)), target


def test_모델별_파라미터_이름_개수():
    assert len(parameters("mobility.klaassen")) == 31
    assert len(parameters("mobility.philips_surface")) == 16
    assert len(parameters("velocity_saturation.philips")) == 2
    assert parameters("bandgap_narrowing.slotboom") == ("bgn_V0", "bgn_N0", "bgn_C")
    assert parameters("statistics.fermi_dirac") == ("N_c", "N_v")
    assert parameters("impact_ionization.vanoverstraeten") == (
        "ii_an", "ii_bn", "ii_ap_lo", "ii_bp_lo", "ii_ap_hi", "ii_bp_hi", "ii_E0"
    )
    assert parameters("density_gradient.electron") == (
        "dg_gamma_n", "dg_gamma_nox", "dg_m_n", "dg_m_nox", "dg_m_tunnel", "dg_barrier_n"
    )
    assert "r5" in parameters("mobility.klaassen") and "vsat_e" in parameters("velocity_saturation.philips")
    assert parameters("poisson") == parameters("mobility.constant") == ()
    assert parameters("velocity_saturation.philips_fulljac") == ()  # 파라미터는 philips 행을 쓴다(PARAMETER_OWNER)
    assert parameters("mobility.klaassen", "SiO2") == ()


# (모델 목록, 차원, 기대하는 (위치 접미사, 까닭 조각) 전부). 같은 문제는 한 번만 말한다.
REJECTIONS = [
    pytest.param(
        ["poisson", "continuity", "mobility.constant", "mobility.magic"],
        1,
        [("3", "모르는 모델 'mobility.magic'")],
        id="R1-모르는이름",
    ),
    pytest.param(
        ["poisson", "continuity", "mobility.constant", "poisson"],
        1,
        [("3", "모델 'poisson'이 중복이다")],
        id="R2-중복",
    ),
    pytest.param(
        ["continuity", "mobility.constant"],
        1,
        [("", "poisson은 뺄 수 없다(전위 방정식)")],
        id="R3-poisson없음",
    ),
    pytest.param(["poisson", "srh"], 1, [("1", "'srh'는 'continuity'가 필요하다")], id="R4-requires빠짐"),
    pytest.param(
        ["poisson", "continuity", "mobility.constant", "mobility.klaassen"],
        1,
        [("", "이동도 bulk 모델은 하나만 켠다: mobility.constant, mobility.klaassen")],
        id="R5-같은group둘",
    ),
    pytest.param(
        ["poisson", "continuity"],
        1,
        [("", "continuity는 이동도 bulk 모델 하나가 필요하다(mobility.constant 또는 mobility.klaassen)")],
        id="R6-이동도없음",
    ),
    pytest.param(
        ["poisson", "continuity", "mobility.constant", "velocity_saturation.philips"],
        1,
        [("3", "'velocity_saturation.philips'는 2D에서만 쓴다")],
        id="R7-1D에서2D전용",
    ),
    pytest.param(
        ["poisson", "continuity", "mobility.constant", "velocity_saturation.philips_fulljac"],
        1,
        [("3", "'velocity_saturation.philips_fulljac'는 2D에서만 쓴다")],
        id="R7-fulljac-1D",
    ),
    pytest.param(
        ["poisson", "continuity", "mobility.constant", "velocity_saturation.philips_fulljac"],
        2,
        [("3", "'velocity_saturation.philips_fulljac'는 'continuity.electron_element'가 필요하다")],
        id="R4-fulljac-요소전류없음",
    ),
    pytest.param(
        ["poisson", "continuity", "mobility.constant", "continuity.electron_element", "velocity_saturation.philips",
         "velocity_saturation.philips_fulljac"],
        2,
        [("5", "'velocity_saturation.philips_fulljac'는 'velocity_saturation.philips'와 함께 쓸 수 없다(같은 모델의 두 Jacobian)")],
        id="배타-두Jacobian",
    ),
    pytest.param(
        ["poisson", "continuity", "mobility.constant", "continuity.electron_element", "velocity_saturation.philips_fulljac",
         "velocity_saturation.philips"],
        2,
        [("5", "'velocity_saturation.philips_fulljac'는 'velocity_saturation.philips'와 함께 쓸 수 없다(같은 모델의 두 Jacobian)")],
        id="배타-두Jacobian-순서바꿈",
    ),
    pytest.param(
        ["poisson", "continuity", "mobility.klaassen", "continuity.hole_element"],
        3,
        [("3", "'continuity.hole_element'는 'continuity.electron_element'가 필요하다")],
        id="R4-정공요소-전자요소없음-3D",
    ),
    pytest.param(
        ["poisson", "continuity", "mobility.constant", "continuity.electron_element", "continuity.hole_element"],
        1,
        [
            ("3", "'continuity.electron_element'는 2D·3D에서만 쓴다"),
            ("4", "'continuity.hole_element'는 2D·3D에서만 쓴다"),
        ],
        id="R7-요소연속-1D",
    ),
    pytest.param(
        ["poisson", "continuity", "mobility.klaassen", "continuity.electron_element", "mobility.philips_surface"],
        3,
        [("4", "'mobility.philips_surface'는 2D에서만 쓴다")],
        id="R7-표면이동도-3D",
    ),
    pytest.param(
        ["poisson", "continuity", "mobility.constant", "continuity.electron_element", "velocity_saturation.philips"],
        3,
        [("4", "'velocity_saturation.philips'는 2D에서만 쓴다")],
        id="R7-속도포화-3D",
    ),
    pytest.param(
        ["poisson", "continuity", "mobility.klaassen", "continuity.electron_element", "continuity.hole_element",
         "impact_ionization.vanoverstraeten"],
        2,
        [
            ("5", "'impact_ionization.vanoverstraeten'는 'continuity.electron_element'(요소 전자 전류)와 함께 쓸 수 없다"),
            ("5", "'impact_ionization.vanoverstraeten'는 'continuity.hole_element'(요소 정공 전류)와 함께 쓸 수 없다"),
        ],
        id="R8-정공요소도-edge전용과배타",
    ),
]


@pytest.mark.parametrize("names, dimension, expected", REJECTIONS)
def test_조합_규칙_거부(names, dimension, expected):
    issues = check(names, dimension)
    assert len(issues) == len(expected), issues
    for (suffix, fragment), (loc, message) in zip(expected, issues):
        assert loc == suffix and fragment in message, (loc, message)


@pytest.mark.parametrize(
    "names, dimension",
    [
        (["poisson", "continuity", "srh", "mobility.constant"], 1),
        (["poisson", "continuity", "mobility.constant"], 1),
        (["poisson", "continuity", "srh", "mobility.klaassen"], 1),
        (KLA_2D, 2),
        ([*KLA_2D[:-1], "velocity_saturation.philips_fulljac"], 2),
        (["poisson", "continuity", "srh", "mobility.klaassen", "continuity.electron_element", "continuity.hole_element"], 3),
        ([*KLA_2D, "continuity.hole_element"], 2),
    ],
    ids=["기준4모델-1D", "srh끔-1D", "klaassen-1D", "kla7모델-2D", "kla7모델-fulljac-2D", "6a-bulk-3D", "kla7+정공요소-2D"],
)
def test_조합_통과(names, dimension):
    assert check(names, dimension) == []


def test_2D에서는_2D_전용_모델이_통과한다():
    assert check([*KLA_2D[:2], "mobility.constant", "continuity.electron_element"], 2) == []


def test_카탈로그를_import해도_devsim은_불려오지_않는다():
    code = (
        "import sys\n"
        "from opentcad.physics import models\n"
        "for name in models.MODELS:\n"
        "    models.entry(name)\n"
        "assert 'devsim' not in sys.modules, 'devsim을 import했다'\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True, stdin=subprocess.DEVNULL)

def _fake_rows(monkeypatch):
    """규칙 논리만 보는 가짜 모델 행(카탈로그 표는 실제 행을 건드리지 않는다)."""
    rows = {
        "fake.edge_only": ModelSpec("fake.edge_only", "가짜 edge 전용", "x.md", None, requires=("continuity",)),
        "fake.boltzmann_only": ModelSpec("fake.boltzmann_only", "가짜 Boltzmann 전용", "x.md", None, requires=("continuity",)),
        models.DENSITY_GRADIENT: ModelSpec(models.DENSITY_GRADIENT, "가짜 DG", "x.md", None, requires=("continuity",)),
    }
    for name, spec in rows.items():
        monkeypatch.setitem(MODELS, name, spec)
    monkeypatch.setattr(models, "EDGE_ONLY", frozenset({"fake.edge_only"}))
    monkeypatch.setattr(models, "BOLTZMANN_ONLY", frozenset({"fake.boltzmann_only"}))


BASE_2D = ["poisson", "continuity", "mobility.constant"]


def test_R8_edge_전용_모델은_요소_전류와_함께_거부된다(monkeypatch):
    _fake_rows(monkeypatch)
    issues = check([*BASE_2D, "continuity.electron_element", "fake.edge_only"], 2)
    assert issues == [
        ("4", "'fake.edge_only'는 'continuity.electron_element'(요소 전자 전류)와 함께 쓸 수 없다(4b는 edge 전류만 고친다)")
    ]
    # 위치는 뒤에 나온 모델의 번호다
    assert [loc for loc, _ in check([*BASE_2D, "fake.edge_only", "continuity.electron_element"], 2)] == ["4"]


def test_R8_요소_전류가_없거나_1D면_통과하고_R7만_말한다(monkeypatch):
    _fake_rows(monkeypatch)
    assert check([*BASE_2D, "fake.edge_only"], 2) == []
    assert check([*BASE_2D, "fake.edge_only"], 1) == []
    issues = check([*BASE_2D, "continuity.electron_element", "fake.edge_only"], 1)
    assert [m for _, m in issues] == ["'continuity.electron_element'는 2D·3D에서만 쓴다"]


def test_R9_density_gradient는_Boltzmann_전용_상대와_함께_거부된다(monkeypatch):
    _fake_rows(monkeypatch)
    issues = check([*BASE_2D, models.DENSITY_GRADIENT, "fake.boltzmann_only"], 1)
    assert issues == [("4", "'density_gradient.electron'는 'fake.boltzmann_only'과 함께 쓸 수 없다(Λ 식이 Boltzmann·n_i 기준이다)")]
    assert check([*BASE_2D, "fake.boltzmann_only"], 1) == []  # DG가 없으면 통과
    assert check([*BASE_2D, models.DENSITY_GRADIENT, "fake.edge_only"], 2) == []  # 허용 조합


def test_R8_R9_이름_표와_확장_모델():
    assert models.EDGE_ONLY == frozenset(
        {"bandgap_narrowing.slotboom", "statistics.fermi_dirac", "impact_ionization.vanoverstraeten", "density_gradient.electron"}
    )
    assert models.BOLTZMANN_ONLY == frozenset({"statistics.fermi_dirac", "bandgap_narrowing.slotboom"})
    assert models.EXTENDED == (
        "velocity_saturation.philips", "bandgap_narrowing.slotboom", "statistics.fermi_dirac", "velocity_saturation.philips_fulljac",
        "impact_ionization.vanoverstraeten", "density_gradient.electron",
    )
    assert models.VS_FULLJAC not in models.EDGE_ONLY  # 요소 전류 위의 모델이라 R8 대상이 아니다


def test_R8_실제_이름_FD는_요소_전류와_함께_거부되고_BGN_조합은_통과한다():
    fd, bgn = models.FERMI_DIRAC, models.BANDGAP_NARROWING
    assert check([*BASE_2D, fd, "continuity.electron_element"], 2) == [
        ("4", f"'{fd}'는 'continuity.electron_element'(요소 전자 전류)와 함께 쓸 수 없다(4b는 edge 전류만 고친다)")
    ]
    assert check([*BASE_2D, bgn, fd], 2) == [] and check([*BASE_2D[:2], "srh", "mobility.constant", fd], 1) == []


def test_R8_실제_이름_BGN은_요소_전류와_함께_거부되고_1D_edge_전류와는_통과한다():
    bgn = models.BANDGAP_NARROWING
    assert check([*BASE_2D, "continuity.electron_element", bgn], 2) == [
        ("4", f"'{bgn}'는 'continuity.electron_element'(요소 전자 전류)와 함께 쓸 수 없다(4b는 edge 전류만 고친다)")
    ]
    assert check([*BASE_2D, bgn], 2) == [] and check([*BASE_2D[:2], "srh", "mobility.constant", bgn], 1) == []


def test_R8_실제_이름_II는_요소_전류와_함께_거부되고_edge_전류와_BGN_FD_조합은_통과한다():
    ii = models.IMPACT_IONIZATION
    expected = [
        ("4", f"'{ii}'는 'continuity.electron_element'(요소 전자 전류)와 함께 쓸 수 없다(4b는 edge 전류만 고친다)")
    ]
    assert check([*BASE_2D, "continuity.electron_element", ii], 2) == expected
    assert check([*BASE_2D, ii, "continuity.electron_element"], 2) == expected  # 위치는 뒤에 나온 모델의 번호
    for names, dimension in (([*BASE_2D, ii], 2), ([*BASE_2D[:2], "srh", "mobility.constant", ii], 1),
                             ([*BASE_2D, models.BANDGAP_NARROWING, ii], 1), ([*BASE_2D, models.FERMI_DIRAC, ii], 1),
                             ([*BASE_2D, models.BANDGAP_NARROWING, models.FERMI_DIRAC, ii], 2)):
        assert check(names, dimension) == [], names


def test_R8_R9_실제_이름_DG는_요소_전류_FD_BGN과_함께_거부되고_II와는_통과한다():
    dg = models.DENSITY_GRADIENT
    assert check([*BASE_2D, "continuity.electron_element", dg], 2) == [
        ("4", f"'{dg}'는 'continuity.electron_element'(요소 전자 전류)와 함께 쓸 수 없다(4b는 edge 전류만 고친다)")
    ]
    for partner in (models.FERMI_DIRAC, models.BANDGAP_NARROWING):
        message = f"'{dg}'는 '{partner}'과 함께 쓸 수 없다(Λ 식이 Boltzmann·n_i 기준이다)"
        assert check([*BASE_2D, "srh", partner, dg], 1) == [("5", message)]
        assert check([*BASE_2D, "srh", dg, partner], 1) == [("5", message)]  # 위치는 뒤에 나온 모델의 번호
    for names, dimension in (([*BASE_2D, dg], 1), ([*BASE_2D, "srh", dg], 2), ([*BASE_2D, models.IMPACT_IONIZATION, dg], 1),
                             ([*BASE_2D, dg, models.IMPACT_IONIZATION], 1)):  # 2D 이상은 R11이 거부한다
        assert check(names, dimension) == [], names


DG_II_2D = Path(__file__).resolve().parent / "data" / "stage6" / "dg-ii-2d.yaml"
DG_II_REJECT = "density_gradient.electron과 impact_ionization.*은 함께 쓸 수 없다(edge 부피 모델 파라미터를 나눠 써 DG 항이 바뀐다)"


def test_R11_2D에서_density_gradient와_충돌_이온화는_함께_거부되고_1D와_단독은_통과한다(capsys):
    """두 조립이 영역 파라미터 edge_node0·1_volume_model 하나를 나눠 써, 나중의 충돌 이온화가 DG edge 부피(0.5·EC·EL)를
    2D 내장 계수 0.25로 되돌린다(density_gradient.md 식 2·알려진 한계, impact_ionization.md 식 4). 1D는 두 계수가 0.5로 같다."""
    from opentcad import cli
    from opentcad.structure import StructureError, load_structure

    dg, ii = models.DENSITY_GRADIENT, models.IMPACT_IONIZATION
    assert check([*BASE_2D, dg, ii], 2) == [("4", DG_II_REJECT)]
    assert check([*BASE_2D, ii, "srh", dg], 2) == [("5", DG_II_REJECT)]  # 위치는 뒤에 나온 모델의 번호
    for names, dimension in (([*BASE_2D, dg, ii], 1), ([*BASE_2D, ii, dg], 1), ([*BASE_2D, dg], 2), ([*BASE_2D, ii], 2)):
        assert check(names, dimension) == [], (names, dimension)
    assert check([*BASE_2D, dg, ii], 3) == [("4", f"'{ii}'는 1D·2D에서만 쓴다")]  # 3D에서 못 쓰는 II는 R7만 말한다

    with pytest.raises(StructureError) as exc:
        load_structure(DG_II_2D)
    assert [(i.loc, i.message) for i in exc.value.issues] == [("physics.models.5", DG_II_REJECT)]
    assert cli.main(["check", str(DG_II_2D)]) == 1
    assert DG_II_REJECT in capsys.readouterr().err


def test_R10_실제_이름_BGN은_도핑이_없는_구간을_거부한다():
    from opentcad.structure import StructureError, validate_structure

    data = yaml.safe_load(N20_SMALL.read_text(encoding="utf-8"))
    assert validate_structure(data, "t.yaml").physics.models[-1] == models.BANDGAP_NARROWING
    data["doping"] = data["doping"][:1]  # acceptor만 남기면 [0.5 um, 1 um]에 도핑이 없다
    with pytest.raises(StructureError) as exc:
        validate_structure(data, "t.yaml")
    assert [(i.loc, "ln N" in i.message and "[0.5 um, 1 um]" in i.message) for i in exc.value.issues] == [("doping", True)]


def test_parameter_models는_fulljac에_philips_행을_더하고_나머지는_그대로_둔다():
    assert models.parameter_models(("poisson", models.VS_FULLJAC)) == ("poisson", models.VS_FULLJAC, models.VELOCITY_SATURATION)
    assert models.parameter_models(("poisson", models.VELOCITY_SATURATION)) == ("poisson", models.VELOCITY_SATURATION)
    assert models.parameter_models(()) == ()


def test_R8_fulljac과_edge_전용_모델은_함께_거부되고_fulljac_자체는_통과한다(monkeypatch):
    _fake_rows(monkeypatch)
    fulljac = [*BASE_2D, "continuity.electron_element", models.VS_FULLJAC]
    assert check(fulljac, 2) == []
    issues = check([*fulljac, "fake.edge_only"], 2)
    assert [(loc, "fake.edge_only" in message) for loc, message in issues] == [("5", True)]


def test_R8_R9_거부_순서는_카탈로그_순서이고_해시_시드와_무관하다():
    """집합 순회 순서에 기대면 PYTHONHASHSEED마다 문구 순서가 달라진다. 하위 프로세스 둘이 같은 순서를 내고 그 순서가 MODELS 순서다."""
    code = (
        "import json\n"
        "from opentcad.physics import models\n"
        "edge = [name for name in models.MODELS if name in models.EDGE_ONLY]\n"
        "base = ['poisson', 'continuity', 'mobility.constant']\n"
        "print(json.dumps([models.check([*base, 'continuity.electron_element', *edge], 2), models.check([*base, *edge], 2)]))\n"
    )
    outputs = []
    for seed in ("1", "2"):
        done = subprocess.run([sys.executable, "-c", code], check=True, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                              env={**os.environ, "PYTHONHASHSEED": seed})
        outputs.append(json.loads(done.stdout))
    assert outputs[0] == outputs[1]
    r8, r9 = outputs[0][0], outputs[0][1]
    catalog = list(models.MODELS)
    edge = [name for name in catalog if name in models.EDGE_ONLY]
    assert [m.split("'")[1] for _, m in r8 if "continuity.electron_element" in m] == edge  # R8: 요소 전류와 함께 쓸 수 없는 모델이 카탈로그 순서로
    partners = [name for name in catalog if name in models.BOLTZMANN_ONLY]
    r11 = [m for _, m in r9 if m == models.DG_EDGE_VOLUME_REJECT]  # 2D의 DG·II는 R11도 한 번 말한다
    assert r11 == [models.DG_EDGE_VOLUME_REJECT]
    assert [m.split("'")[3] for _, m in r9 if m not in r11] == partners  # R9: density_gradient와 함께 쓸 수 없는 상대가 카탈로그 순서로
