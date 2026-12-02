"""구조 YAML 스키마·검증 시험(devsim 없이).

기준 입력은 examples/diode1d.yaml(1D)과 examples/mosfet2d.yaml(2D)이다. 거부 사례는 기준 YAML을 dict로
읽어 한 곳만 바꾸고, 기대하는 위치(점으로 이은 loc)와 메시지 조각을 단언한다.
"""

from __future__ import annotations

import copy
import re
import subprocess
import sys
import threading
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.structure import (
    Issue,
    StructureError,
    load_structure,
    net_doping,
    validate_structure,
)

EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "diode1d.yaml"
EXAMPLE_2D = Path(__file__).resolve().parent.parent / "examples" / "mosfet2d.yaml"
UM = 1e-4
DEL = object()  # edits에서 키를 지우는 표지


def base() -> dict:
    return yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))


def base2d() -> dict:
    return yaml.safe_load(EXAMPLE_2D.read_text(encoding="utf-8"))


def apply_edits(data: dict, edits: dict[str, object]) -> dict:
    """``"contacts.1.x"`` 같은 점 경로에 값을 넣거나(DEL이면 지운다) 한 뒤 돌려준다."""
    data = copy.deepcopy(data)
    for path, value in edits.items():
        *parents, last = path.split(".")
        cur = data
        for p in parents:
            cur = cur[int(p)] if isinstance(cur, list) else cur[p]
        key = int(last) if isinstance(cur, list) else last
        if value is DEL:
            del cur[key]
        else:
            cur[key] = copy.deepcopy(value)
    return data


def issues_of(data: dict) -> list[Issue]:
    with pytest.raises(StructureError) as exc:
        validate_structure(data, "t.yaml")
    return exc.value.issues


SI_HALF = {"name": "si", "material": "Si", "x": ["0 um", "0.5 um"]}
SI2_HALF = {"name": "si2", "material": "Si", "x": ["0.5 um", "1 um"]}

# (id, 수정, [(기대 loc, 기대 메시지 조각), ...])
REJECTIONS = [
    # (1) 단위 누락: 길이·전압·시간·온도
    ("01a-단위누락-길이", {"mesh.x.0.at": 0}, [("mesh.x.0.at", "단위가 없다")]),
    ("01b-단위누락-전압", {"solve.0.sweep.to": 0.8}, [("solve.0.sweep.to", "단위가 없다")]),
    ("01c-단위누락-시간", {"physics.params.Si.taun": "1e-7"}, [("physics.params.Si.taun", "단위가 없다")]),
    ("01d-단위누락-온도", {"temperature": 300}, [("temperature", "단위가 없다")]),
    # (2) 모르는 단위
    ("02-모르는단위", {"mesh.x.0.at": "0 furlong"}, [("mesh.x.0.at", "쓸 수 없는 단위")]),
    # (3) dimension 2·3
    ("03a-dimension2", {"dimension": 2}, [("mesh.y", "mesh.y"), ("device", "mosfet")]),
    ("03b-dimension3", {"dimension": 3}, [("z", "dimension 3에는 z"), ("mesh.y", "dimension 3에는 mesh.y"), ("device", "mosfet")]),
    # (4) 메쉬 축 없음, 선 2개 미만
    ("04a-메쉬축없음", {"mesh.x": DEL}, [("mesh.x", "필요")]),
    ("04b-메쉬선1개", {"mesh.x": [{"at": "0 um", "spacing": "10 nm"}]}, [("mesh.x", "2개 이상")]),
    # (5) 메쉬 선이 엄격히 증가하지 않음
    ("05-메쉬증가아님", {"mesh.x.1.at": "0 um"}, [("mesh.x.1.at", "엄격히 증가")]),
    # (6) 메쉬 선이 소자 밖 / 양끝과 다름
    ("06a-메쉬선밖", {"mesh.x.1.at": "2 um"}, [("mesh.x.1.at", "밖")]),
    ("06b-첫선시작아님", {"mesh.x.0.at": "0.1 um"}, [("mesh.x.0.at", "소자 시작")]),
    ("06c-끝선끝아님", {"mesh.x.2.at": "0.9 um"}, [("mesh.x.2.at", "소자 끝")]),
    # (7) 길이 0이거나 거꾸로 된 영역
    ("07a-영역거꾸로", {"regions.0.x": ["1 um", "0 um"]}, [("regions.0.x", "끝이 시작보다 커야")]),
    ("07b-영역길이0", {"regions.0.x": ["1 um", "1 um"]}, [("regions.0.x", "끝이 시작보다 커야")]),
    # (8) 겹치는 영역(겹침 줄과 다중 영역 줄을 모두 낸다)
    (
        "08-영역겹침",
        {"regions": [{"name": "si", "material": "Si", "x": ["0 um", "0.6 um"]}, {"name": "si2", "material": "Si", "x": ["0.4 um", "1 um"]}]},
        [("regions.1.x", "겹친다"), ("regions", "다중 영역은 아직 지원하지 않음")],
    ),
    # (9) 1D 다중 영역
    ("09-다중영역", {"regions": [SI_HALF, SI2_HALF]}, [("regions", "1D 다중 영역은 아직 지원하지 않음")]),
    # (10) 모르는 재료
    ("10-모르는재료", {"regions.0.material": "GaAs"}, [("regions.0.material", "모르는 재료")]),
    # (11) 도핑이 없는 영역을 가리킴
    ("11-도핑영역없음", {"doping.0.region": "nowhere"}, [("doping.0.region", "없는 영역")]),
    # (12) 도핑 구간이 영역 밖으로 나감
    ("12-도핑영역밖", {"doping.1.x": ["0.5 um", "1.5 um"]}, [("doping.1.x", "영역")]),
    # (13) 전극이 소자 밖
    ("13-전극소자밖", {"contacts.1.x": "2 um"}, [("contacts.1.x", "밖이다")]),
    # (14) 1D 전극: 양끝이 아닌 자리, 수 ≠ 2, 같은 끝에 두 전극
    ("14a-전극중간", {"contacts.1.x": "0.7 um"}, [("contacts.1.x", "양끝")]),
    (
        "14b-전극3개",
        {"contacts": [{"name": "anode", "type": "ohmic", "x": "0 um"}, {"name": "gate", "type": "ohmic", "x": "0.5 um"}, {"name": "cathode", "type": "ohmic", "x": "1 um"}]},
        [("contacts", "정확히 2개")],
    ),
    ("14c-같은끝", {"contacts.1.x": "0 um"}, [("contacts.1.x", "같은 끝")]),
    # (15) 이름 중복
    ("15a-전극이름중복", {"contacts.1.name": "anode"}, [("contacts.1.name", "중복")]),
    ("15b-스윕이름중복", {"solve.1.name": "forward"}, [("solve.1.name", "중복")]),
    (
        "15c-영역이름중복",
        {"regions": [SI_HALF, {"name": "si", "material": "Si", "x": ["0.5 um", "1 um"]}]},
        [("regions.1.name", "중복")],
    ),
    # (16) 모델 카탈로그 규칙: 모르는 이름, 연속 방정식·이동도·차원·꺼진 모델 파라미터, Klaassen 도핑
    (
        "16a-모르는모델",
        {"physics.models": ["poisson", "continuity", "srh", "mobility.magic"]},
        [("physics.models.3", "모르는 모델")],
    ),
    ("16b-continuity없음", {"physics.models": ["poisson"]}, [("physics.models", "continuity가 필요")]),
    (
        "16c-이동도bulk없음",
        {"physics.models": ["poisson", "continuity"]},
        [("physics.models", "이동도 bulk 모델 하나가 필요")],
    ),
    (
        "16d-1D에서2D전용",
        {"physics.models": ["poisson", "continuity", "mobility.constant", "velocity_saturation.philips"]},
        [("physics.models.3", "2D에서만")],
    ),
    (
        "16e-이동도bulk둘",
        {"physics.models": ["poisson", "continuity", "mobility.constant", "mobility.klaassen"]},
        [("physics.models", "하나만")],
    ),
    (
        "16f-꺼진모델파라미터",
        {"physics.params.Si.mu_max_e": 1400},
        [("physics.params.Si.mu_max_e", "꺼져 있어")],
    ),
    ("16g-SiO2단독", {"regions.0.material": "SiO2"}, [("regions.0.material", "반도체 영역 하나만")]),
    (
        "16h-klaassen도핑없음",
        {"physics.models": ["poisson", "continuity", "srh", "mobility.klaassen"]},
        [
            ("physics.models.3", "donor·acceptor가 영역 전체에서 양수여야 한다"),
            ("physics.models.3", "donor 도핑이 없는 구간 [0 um, 0.5 um]"),
            ("physics.models.3", "acceptor 도핑이 없는 구간 [0.5 um, 1 um]"),
        ],
    ),
    # (17) physics.params: 모르는 재료·파라미터·양수 아님
    ("17a-params모르는재료", {"physics.params": {"GaAs": {"taun": "1 s"}}}, [("physics.params.GaAs", "모르는 재료")]),
    ("17b-params모르는이름", {"physics.params.Si.tau": "1 s"}, [("physics.params.Si.tau", "없는 파라미터")]),
    ("17c-params양수아님", {"physics.params.Si.taun": "0 s"}, [("physics.params.Si.taun", "양수")]),
    # (18) 스윕이 없는 전극을 가리킴
    ("18-스윕전극없음", {"solve.0.sweep.contact": "gate"}, [("solve.0.sweep.contact", "없는 전극")]),
    # (19) step ≤ 0, from = to
    ("19a-step0", {"solve.0.sweep.step": "0 V"}, [("solve.0.sweep.step", "양수")]),
    ("19b-from=to", {"solve.0.sweep.to": "0 V"}, [("solve.0.sweep.to", "같다")]),
    # (20) 모르는 키
    ("20a-최상위모르는키", {"foo": 1}, [("foo", "모르는 키")]),
    ("20b-중첩모르는키", {"mesh.x.0.extra": 1}, [("mesh.x.0.extra", "모르는 키")]),
    # (23) 스윕 from ≠ 0 V
    ("23-from0아님", {"solve.0.sweep.from": "0.1 V"}, [("solve.0.sweep.from", "0 V만")]),
    # (24) (to − from)/step이 정수가 아님
    ("24-점수정수아님", {"solve.0.sweep.to": "0.82 V"}, [("solve.0.sweep.step", "정수")]),
    # (25) 결과 폴더 이름
    ("25a-name경로", {"name": "../x"}, [("name", "폴더 이름")]),
    ("25b-name하이픈시작", {"name": "-x"}, [("name", "폴더 이름")]),
    # (27) 단위 종류가 틀림
    ("27-단위종류", {"physics.params.Si.taun": "1e-7 V"}, [("physics.params.Si.taun", "쓸 수 없는 단위")]),
    # (28) 농도·온도·spacing ≤ 0
    ("28a-농도0", {"doping.0.conc": 0}, [("doping.0.conc", "양수")]),
    ("28b-온도0", {"temperature": "0 K"}, [("temperature", "양수")]),
    ("28c-spacing0", {"mesh.x.0.spacing": "0 nm"}, [("mesh.x.0.spacing", "양수")]),
    # (29) 모르는 전극 type
    ("29-전극type", {"contacts.0.type": "schottky"}, [("contacts.0.type", "허용")]),
    # (30~33) 스키마가 2D 문법(bias·segments·device·oxide 전극)을 받게 된 데 따른 1D 거부
    ("30-1D고정바이어스", {"solve.0.bias": {"cathode": "0.05 V"}}, [("solve.0.bias", "1D에서는 bias")]),
    (
        "31-1D구간스윙",
        {"solve.0.sweep": {"contact": "anode", "from": "0 V", "segments": [{"to": "0.4 V", "step": "0.05 V"}, {"to": "0.8 V", "step": "0.1 V"}]}},
        [("solve.0.sweep.segments", "1D에서는 segments")],
    ),
    ("32-1D전극oxide", {"contacts.0.type": "oxide"}, [("contacts.0.type", "1D 전극은 ohmic")]),
    (
        "33-1Dmosfet",
        {"device": {"kind": "mosfet", "channel": "n", "gate": "anode", "source": "anode", "drain": "cathode", "body": "cathode"}},
        [("device.kind", "1D는 diode")],
    ),
]


@pytest.mark.parametrize(
    "edits, expected",
    [pytest.param(e, x, id=i) for i, e, x in REJECTIONS],
)
def test_거부_사례(edits, expected):
    issues = issues_of(apply_edits(base(), edits))
    for loc, fragment in expected:
        assert any(i.loc == loc and fragment in i.message for i in issues), (loc, fragment, issues)
    # 영문 pydantic 문구가 그대로 나오지 않는다: 모든 까닭에 한글이 있다.
    for issue in issues:
        assert re.search("[가-힣]", issue.message), issue


def kla_edits(*extra: dict) -> dict:
    """diode1d에 Klaassen을 켜고 도핑 항목을 더한 수정(기준 도핑은 donor·acceptor가 반쪽씩이다)."""
    doping = base()["doping"] + list(extra)
    return {"physics.models": ["poisson", "continuity", "srh", "mobility.klaassen"], "doping": doping}


def doped(species: str, x: list[str]) -> dict:
    return {"region": "si", "species": species, "profile": "uniform", "conc": 1e10, "x": x}


def test_klaassen은_두_종류_도핑이_영역_전체를_덮으면_통과한다():
    # 반쪽씩인 기준 도핑에 반대쪽 반쪽을 더하면 합집합이 영역 전체다(구간 둘의 합집합도 덮는다).
    edits = kla_edits(doped("donor", ["0 um", "0.2 um"]), doped("donor", ["0.2 um", "0.5 um"]), doped("acceptor", ["0.5 um", "1 um"]))
    s = validate_structure(apply_edits(base(), edits), "t.yaml")
    assert s.physics.models[-1] == "mobility.klaassen"


def test_klaassen_도핑_빈틈은_빈_구간을_위치와_함께_말한다():
    edits = kla_edits(doped("donor", ["0 um", "0.3 um"]), doped("donor", ["0.4 um", "0.5 um"]), doped("acceptor", ["0.5 um", "1 um"]))
    issues = issues_of(apply_edits(base(), edits))
    assert [(i.loc, "donor 도핑이 없는 구간 [0.3 um, 0.4 um]" in i.message) for i in issues] == [("physics.models.3", True)]


def test_R10_BGN은_도핑이_없는_반도체_구간을_거부한다(monkeypatch):
    from opentcad.physics.models import BANDGAP_NARROWING, MODELS, ModelSpec

    # 가짜 행: 규칙 논리만 본다(실제 모델 행은 밴드갭 축소 할 일이 더한다).
    monkeypatch.setitem(MODELS, BANDGAP_NARROWING, ModelSpec(BANDGAP_NARROWING, "가짜 BGN", "x.md", None, requires=("continuity",)))
    models = ["poisson", "continuity", "mobility.constant", BANDGAP_NARROWING]
    # 기준 도핑(반쪽씩)은 영역 전체를 덮는다.
    assert validate_structure(apply_edits(base(), {"physics.models": models}), "t.yaml").physics.models == models
    half = {"physics.models": models, "doping": [doped("donor", ["0 um", "0.5 um"])]}
    issues = issues_of(apply_edits(base(), half))
    assert [(i.loc, BANDGAP_NARROWING in i.message and "ln N" in i.message and "[0.5 um, 1 um]" in i.message) for i in issues] == [("doping", True)]
    # 끄면 같은 구조가 통과한다
    off = {**half, "physics.models": models[:3]}
    validate_structure(apply_edits(base(), off), "t.yaml")


def test_srh를_끈_조합은_통과한다():
    edits = {"physics.models": ["poisson", "continuity", "mobility.constant"]}
    assert validate_structure(apply_edits(base(), edits), "t.yaml").physics.models == ["poisson", "continuity", "mobility.constant"]


# (21) YAML 문법 오류·최상위가 표 아님, (22) 파일 없음, (26) 중복 키: 텍스트나 파일 단계의 거부.
def test_거부_21a_yaml문법오류_줄열(tmp_path):
    path = tmp_path / "bad.yaml"
    path.write_text("name: x\nmesh: [1, 2\nregions: 3\n", encoding="utf-8")
    with pytest.raises(StructureError) as exc:
        load_structure(path)
    (issue,) = exc.value.issues
    assert re.fullmatch(r"\d+:\d+", issue.loc), issue
    assert "YAML 문법 오류" in issue.message
    assert str(exc.value).startswith(f"{path}: {issue.loc}: ")


def test_거부_21b_최상위가표아님(tmp_path):
    path = tmp_path / "list.yaml"
    path.write_text("- 1\n- 2\n", encoding="utf-8")
    with pytest.raises(StructureError) as exc:
        load_structure(path)
    (issue,) = exc.value.issues
    assert issue.loc == "(최상위)" and "표" in issue.message


def test_거부_22_파일없음(tmp_path):
    with pytest.raises(StructureError) as exc:
        load_structure(tmp_path / "none.yaml")
    (issue,) = exc.value.issues
    assert issue.loc == "(파일)" and "찾을 수 없다" in issue.message


@pytest.mark.parametrize(
    "text, loc_line",
    [
        ("name: a\nname: b\n", 2),
        ("name: a\nmesh:\n  x: []\n  x: []\n", 4),
    ],
    ids=["26a-최상위중복키", "26b-중첩중복키"],
)
def test_거부_26_중복키(tmp_path, text, loc_line):
    path = tmp_path / "dup.yaml"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(StructureError) as exc:
        load_structure(path)
    (issue,) = exc.value.issues
    assert issue.loc.startswith(f"{loc_line}:") and "중복된 키" in issue.message


# ---- 통과·보고 방식 ----


def test_기준소자_통과():
    s = load_structure(EXAMPLE)
    assert (s.name, s.dimension) == ("pn-diode-1d", 1)
    assert s.temperature == 300.0
    assert [line.at for line in s.mesh.x] == pytest.approx([0.0, 0.5 * UM, 1.0 * UM])
    assert s.mesh.x[1].spacing == pytest.approx(1e-7)
    assert s.regions[0].x == pytest.approx((0.0, 1.0 * UM))
    assert [c.name for c in s.contacts] == ["anode", "cathode"]
    forward = s.solve[0].sweep
    assert (forward.start, forward.stop, forward.step) == (0.0, 0.8, 0.05)
    assert s.solve[1].sweep.stop == -2.0


def test_solver_기본값():
    s = load_structure(EXAMPLE).solver
    assert (s.max_iterations, s.relative_error, s.absolute_error) == (30, 1e-12, 1e10)
    assert (s.potential_absolute_error, s.min_step, s.max_retries) == (1.0, 1e-4, 8)


@pytest.mark.parametrize("flag", [None, True, False])
def test_run_structure_덤프는_extract_vth_ss의_true만_생략한다(tmp_path, monkeypatch, flag):
    from opentcad.run import runner

    raw = base()
    if flag is not None:
        raw["solve"][0]["extract_vth_ss"] = flag
    structure = validate_structure(raw, "t.yaml")
    assert [entry.extract_vth_ss for entry in structure.solve] == [flag is not False, True]

    dump_options = {"mode": "json", "by_alias": True}
    expected = structure.model_dump(exclude={"solve": {"__all__": {"extract_vth_ss"}}}, **dump_options)
    if flag is False:
        expected["solve"][0]["extract_vth_ss"] = False
    monkeypatch.setattr(runner, "_provenance", lambda ds: {})
    run = runner._Run(None, structure, tmp_path, "", mesh="base", role="primary", parallel={})
    assert run._meta()["structure"] == expected


def test_독립된_오류_둘은_두_줄로_보고한다():
    data = apply_edits(base(), {"mesh.x.0.at": 0, "contacts.1.x": "2 um"})
    with pytest.raises(StructureError) as exc:
        validate_structure(data, "t.yaml")
    assert sorted(i.loc for i in exc.value.issues) == ["contacts.1.x", "mesh.x.0.at"]
    lines = str(exc.value).splitlines()
    assert len(lines) == 2
    assert all(re.match(r"t\.yaml: [\w.]+: ", line) for line in lines)


def test_겹침_줄이_다중영역_줄보다_먼저_나온다():
    edits = next(e for i, e, _ in REJECTIONS if i == "08-영역겹침")
    locs = [(i.loc, i.message) for i in issues_of(apply_edits(base(), edits))]
    overlap = next(n for n, (loc, m) in enumerate(locs) if "겹친다" in m)
    multi = next(n for n, (loc, m) in enumerate(locs) if "다중 영역" in m)
    assert overlap < multi


def test_3D_다이오드는_스키마를_통과한_뒤_z와_mosfet_규칙으로_거부():
    data = base()
    data["dimension"] = 3
    data["mesh"]["y"] = [{"at": "0 um", "spacing": "10 nm"}, {"at": "1 um", "spacing": "10 nm"}]
    data["regions"][0]["y"] = ["0 um", "1 um"]
    for d in data["doping"]:
        d["y"] = ["0 um", "1 um"]
    issues = issues_of(data)
    assert ("z", "dimension 3에는 z(width와 layers 또는 spacing)가 필요하다") in [(i.loc, i.message) for i in issues]
    assert any(i.loc == "device" and "dimension 3은 device.kind: mosfet" in i.message for i in issues)
    assert not any("모르는 키" in i.message or "아직 지원하지 않음" in i.message for i in issues)


def test_1D에서_y축을_쓰면_거부():
    issues = issues_of(apply_edits(base(), {"regions.0.y": ["0 um", "1 um"]}))
    assert any(i.loc == "regions.0.y" and "1D" in i.message for i in issues)


def test_1D_영역에_x가_없으면_거부():
    issues = issues_of(apply_edits(base(), {"regions.0.x": DEL}))
    assert any(i.loc == "regions.0.x" and "필요" in i.message for i in issues)


def test_모든_거부_이슈는_원본_위치를_점으로_잇는다():
    issues = issues_of(apply_edits(base(), {"doping.1.x": ["0.5 um", "1.5 um"], "solve.1.sweep.contact": "gate"}))
    assert {i.loc for i in issues} == {"doping.1.x", "solve.1.sweep.contact"}


def test_구조_모듈은_devsim을_부르지_않는다():
    code = "import sys, opentcad.structure, opentcad.physics.params; assert 'devsim' not in sys.modules"
    subprocess.run([sys.executable, "-c", code], check=True, stdin=subprocess.DEVNULL)


# ---- 도핑 ----


def test_도핑은_반열린_구간이고_끝점만_닫힌다():
    s = load_structure(EXAMPLE)
    x = np.array([0.0, 0.25, 0.5, 0.75, 1.0]) * UM
    donors, acceptors = net_doping(s, "si", x)
    assert donors.tolist() == [0.0, 0.0, 1e17, 1e17, 1e17]
    assert acceptors.tolist() == [1e17, 1e17, 0.0, 0.0, 0.0]


def test_도핑_0_5um_노드는_donor():
    s = load_structure(EXAMPLE)
    donors, acceptors = net_doping(s, "si", np.array([0.5 * UM]))
    assert (donors[0], acceptors[0]) == (1e17, 0.0)


def test_같은_종류_도핑은_더한다():
    data = base()
    data["doping"].append({"region": "si", "species": "donor", "profile": "uniform", "conc": 5e16, "x": ["0.5 um", "1 um"]})
    donors, _ = net_doping(validate_structure(data, "t.yaml"), "si", np.array([0.75 * UM]))
    assert donors[0] == pytest.approx(1.5e17)


def test_도핑은_다른_영역의_항목을_쓰지_않는다():
    s = load_structure(EXAMPLE)
    donors, acceptors = net_doping(s, "other", np.array([0.25 * UM, 0.75 * UM]))
    assert donors.tolist() == [0.0, 0.0] and acceptors.tolist() == [0.0, 0.0]


# ---- 2D(examples/mosfet2d.yaml) ----

B2 = base2d()
OX_TOP = {"region": "ox", "species": "donor", "profile": "uniform", "conc": 1e20, "x": ["0.4 um", "2.6 um"], "y": ["-10 nm", "0 nm"]}


def without(items: list, *drop: int) -> list:
    return [item for k, item in enumerate(items) if k not in drop]


# (id, 수정, [(기대 loc, 기대 메시지 조각), ...]): 계획 "2D 거부 규칙 표" R2D-1…R2D-38
REJECTIONS_2D = [
    ("R2D-01-영역넓이겹침", {"regions.1.y": ["-10 nm", "0.1 um"]}, [("regions.1", "겹친다")]),
    ("R2D-02-빈틈", {"regions.1.y": ["-10 nm", "-1 nm"]}, [("regions.1", "맞닿지 않는다(빈틈)")]),
    (
        "R2D-03-반도체둘",
        {
            "regions": [
                {"name": "si", "material": "Si", "x": ["0 um", "1.5 um"], "y": ["0 um", "1 um"]},
                {"name": "si2", "material": "Si", "x": ["1.5 um", "3 um"], "y": ["0 um", "1 um"]},
                B2["regions"][1],
            ]
        },
        [("regions", "반도체 영역은 하나")],
    ),
    ("R2D-04-도핑영역밖", {"doping.2.x": ["2.5 um", "3.2 um"]}, [("doping.2.x", "영역 'si' 밖")]),
    ("R2D-05-절연체도핑", {"doping": B2["doping"] + [OX_TOP]}, [("doping.3.region", "절연체 영역에는 도핑을 두지 않는다")]),
    ("R2D-06-전극영역안쪽", {"contacts.1.y": "0.5 um"}, [("contacts.1", "어느 영역 경계에도 없다")]),
    ("R2D-07-전극계면위", {"contacts.1.x": ["0 um", "1 um"]}, [("contacts.1", "다른 영역과 맞닿은 계면 위")]),
    ("R2D-08-게이트ohmic", {"contacts.0.type": "ohmic"}, [("contacts.0.type", "ohmic은 반도체")]),
    ("R2D-09-소스oxide", {"contacts.1.type": "oxide"}, [("contacts.1.type", "oxide는 절연체")]),
    ("R2D-10-전극둘다구간", {"contacts.0.y": ["-10 nm", "-1 nm"]}, [("contacts.0", "선분(한 축은 값)")]),
    ("R2D-11-mesh.y첫선", {"mesh.y.0.at": "-20 nm"}, [("mesh.y.0.at", "소자 시작")]),
    ("R2D-12-mesh.x선밖", {"mesh.x.4.at": "3.5 um"}, [("mesh.x.4.at", "밖")]),
    (
        "R2D-13-간격조각",
        {"mesh.y": [{"at": "-10 nm", "spacing": "2 nm"}, *B2["mesh"]["y"][2:]]},
        [("mesh.y", "간격 조각(1e-9 cm 미만)")],
    ),
    ("R2D-14-도핑경계노드아님", {"doping.1.x": ["0 um", "0.505 um"]}, [("doping.1.x", "메쉬 노드에 없다")]),
    ("R2D-15-mesh.y없음", {"mesh.y": DEL}, [("mesh.y", "dimension 2에는 mesh.y")]),
    ("R2D-16-device없음", {"device": DEL}, [("device", "dimension 2는 device.kind: mosfet")]),
    ("R2D-17-p채널", {"device.channel": "p"}, [("device.channel", "p채널은 아직 지원하지 않음")]),
    ("R2D-18-drain없는전극", {"device.drain": "nothing"}, [("device.drain", "없는 전극")]),
    ("R2D-19-역할중복", {"device.gate": "source"}, [("device", "역할마다 다른 전극")]),
    ("R2D-20-게이트가ohmic", {"contacts.0.type": "ohmic"}, [("device.gate", "oxide 전극")]),
    ("R2D-21-소스n+상자없음", {"doping": without(B2["doping"], 1)}, [("device.source", "n+ 상자를 하나로 정할 수 없다")]),
    ("R2D-22-bias에스윕전극", {"solve.0.bias": {"gate": "1 V"}}, [("solve.0.bias.gate", "스윕 전극")]),
    ("R2D-23-bias없는전극", {"solve.0.bias": {"nothing": "1 V"}}, [("solve.0.bias.nothing", "없는 전극")]),
    ("R2D-24-segments와to", {"solve.0.sweep.to": "2.5 V", "solve.0.sweep.step": "10 mV"}, [("solve.0.sweep", "segments와 to·step을 함께 쓸 수 없다")]),
    ("R2D-25-segments방향", {"solve.0.sweep.segments.1.to": "0.5 V"}, [("solve.0.sweep.segments.1.to", "같은 방향")]),
    ("R2D-26-segments정수", {"solve.0.sweep.segments.1.step": "7 mV"}, [("solve.0.sweep.segments.1.step", "정수가 아니다")]),
    ("R2D-27-dimension3", {"dimension": 3}, [("z", "dimension 3에는 z")]),
    (
        "R2D-28-요소모델없이vsat",
        {"physics.models": [*B2["physics"]["models"], "velocity_saturation.philips"]},
        [("physics.models.4", "필요하다")],
    ),
    ("R2D-29-air예약", {"regions.1.name": "air", "doping": B2["doping"] + [{**OX_TOP, "region": "air"}]}, [("regions.1.name", "예약")]),
    ("R2D-30-body소자밖", {"contacts.3.y": "1.5 um"}, [("contacts.3", "어느 영역 경계에도 없다")]),
    ("R2D-31-continuity없음", {"physics.models": ["poisson"]}, [("physics.models", "continuity가 필요")]),
    ("R2D-32-L0", {"doping.1.x": ["0 um", "2.5 um"]}, [("device", "채널 길이 L이 0 이하")]),
    (
        "R2D-33-전극노드공유",
        {"contacts.3": {"name": "body", "type": "ohmic", "x": ["0 um", "0.4 um"], "y": "0 um"}},
        [("contacts.3", "전극 'source'와 메쉬 노드를 공유")],
    ),
    (
        "R2D-34-body산화막옆면",
        {"contacts.3": {"name": "body", "type": "oxide", "x": "0.4 um", "y": ["-9 nm", "-2 nm"]}},
        [("device.body", "ohmic 전극")],
    ),
    ("R2D-35-device가diode", {"device": {"kind": "diode"}}, [("device.kind", "dimension 2는 device.kind: mosfet")]),
    ("R2D-36-solve없음", {"solve": DEL}, [("solve", "2D는 스윕이 하나 이상 필요")]),
    ("R2D-37-solve빈목록", {"solve": []}, [("solve", "2D는 스윕이 하나 이상 필요")]),
    (
        "R2D-38-게이트산화막옆면",
        {"contacts.0": {"name": "gate", "type": "oxide", "x": "0.4 um", "y": ["-9 nm", "-2 nm"]}},
        [("device.gate", "채널을 덮는 산화막 윗면")],
    ),
    (
        "R2D-39-body가산화막위ohmic",
        {"contacts.3": {"name": "body", "type": "ohmic", "x": "0.4 um", "y": ["-9 nm", "-2 nm"]}},
        [("contacts.3.type", "ohmic은 반도체"), ("device.body", "ohmic 전극")],
    ),
    (
        "R2D-40-source가산화막위ohmic",
        {"contacts.1": {"name": "source", "type": "ohmic", "x": "0.4 um", "y": ["-9 nm", "-2 nm"]}},
        [("contacts.1.type", "ohmic은 반도체"), ("device.source", "ohmic 전극")],
    ),
]


@pytest.mark.parametrize(
    "edits, expected",
    [pytest.param(e, x, id=i) for i, e, x in REJECTIONS_2D],
)
def test_거부_2D_사례(edits, expected):
    issues = issues_of(apply_edits(B2, edits))
    for loc, fragment in expected:
        assert any(i.loc == loc and fragment in i.message for i in issues), (loc, fragment, issues)
    for issue in issues:
        assert re.search("[가-힣]", issue.message), issue


VSAT_MODELS = [*B2["physics"]["models"], "continuity.electron_element"]


@pytest.mark.parametrize("vsat", ["velocity_saturation.philips", "velocity_saturation.philips_fulljac"])
def test_포화_속도_덮어쓰기는_philips와_fulljac_어느_쪽이든_받는다(vsat):
    # fulljac은 같은 모델의 완전 Jacobian 판이라 파라미터 소유자가 philips다(models.parameter_models).
    edits = {"physics.models": [*VSAT_MODELS, vsat], "physics.params": {"Si": {"vsat_e": "1e7 cm/s"}}}
    assert validate_structure(apply_edits(B2, edits), "t.yaml").physics.models[-1] == vsat


def test_포화_속도_덮어쓰기는_philips도_fulljac도_꺼져_있으면_거부한다():
    edits = {"physics.models": VSAT_MODELS, "physics.params": {"Si": {"vsat_e": "1e7 cm/s"}}}
    issues = issues_of(apply_edits(B2, edits))
    assert [(i.loc, "모델 'velocity_saturation.philips'이 꺼져 있어 쓰이지 않는다" in i.message) for i in issues] == [("physics.params.Si.vsat_e", True)]


def test_2D_기준소자를_dimension_3으로_바꾸면_z_필요_한_줄만():
    issues = issues_of(apply_edits(B2, {"dimension": 3}))
    assert [(i.loc, i.message) for i in issues] == [("z", "dimension 3에는 z(width와 layers 또는 spacing)가 필요하다")]
    validate_structure(apply_edits(B2, {"dimension": 3, "z": {"width": "1 um", "layers": 2}}), "t.yaml")


def test_2D_기준소자는_통과하고_기하가_정의_그대로다():
    from opentcad.structure import axis_nodes, interfaces, mosfet_geometry
    from opentcad.structure.geometry import contact_region

    s = load_structure(EXAMPLE_2D)
    assert (s.name, s.dimension, s.device.kind, s.device.channel) == ("mosfet-2d", 2, "mosfet", "n")
    assert (s.device.gate, s.device.source, s.device.drain, s.device.body) == ("gate", "source", "drain", "body")
    g = mosfet_geometry(s)
    assert g.L == pytest.approx(2e-4, rel=1e-12)
    assert g.t_ox == pytest.approx(1e-6, rel=1e-12)
    assert g.x_j == pytest.approx(1e-5, rel=1e-12)
    assert (g.W, g.n_a, g.n_d) == (1.0, 1e17, 1e20)
    assert (g.gate_region, g.semiconductor_region) == ("ox", "si")
    assert interfaces(s) == [("si_ox", "si", "ox")]
    assert {c.name: contact_region(s, c) for c in s.contacts} == {"gate": "ox", "source": "si", "drain": "si", "body": "si"}
    assert len(axis_nodes(s)["x"]) == 181


def test_스윕_구간_목록():
    s = load_structure(EXAMPLE_2D)
    sweep = s.solve[0].sweep
    assert sweep.segment_list() == [(0.6, 0.01), (0.9, 0.005), (2.5, 0.01)]
    assert s.solve[0].bias == {"drain": 0.05}
    assert load_structure(EXAMPLE).solve[0].sweep.segment_list() == [(0.8, 0.05)]


def test_2D_도핑():
    from opentcad.structure import axis_nodes

    s = load_structure(EXAMPLE_2D)
    nodes = axis_nodes(s)

    def at(x_um: float, y_um: float) -> tuple[float, float]:
        x = nodes["x"][np.argmin(np.abs(nodes["x"] - x_um * UM))]
        y = nodes["y"][np.argmin(np.abs(nodes["y"] - y_um * UM))]
        d, a = net_doping(s, "si", np.array([x]), np.array([y]))
        return float(d[0]), float(a[0])

    assert at(0.5, 0.05) == (0.0, 1e17)  # 반열린 끝: 소스 n+ 상자 밖
    assert at(2.5, 0.05) == (1e20, 1e17)  # 드레인 n+ 상자 시작
    assert at(0.25, 0.1) == (0.0, 1e17)  # 깊이 끝(0.1 um)은 n+ 상자 밖
    assert at(3.0, 1.0) == (0.0, 1e17)  # 소자 끝점은 닫힌 끝
    assert at(0.45, 0.05) == (1e20, 1e17)


def kla2d_edits(*extra: dict) -> dict:
    return {"physics.models": ["poisson", "continuity", "srh", "mobility.klaassen"], "doping": B2["doping"] + list(extra)}


def test_klaassen_2D_덮음_거부와_통과():
    issues = issues_of(apply_edits(B2, kla2d_edits()))
    assert any(i.loc == "physics.models.3" and "donor 도핑이 없는 구간 x [" in i.message for i in issues), issues
    assert not any("acceptor 도핑이 없는" in i.message for i in issues)
    # 소스·드레인 n+ 상자 둘 말고 후보가 되지 않게(전극 y = 0을 포함하지 않게) 나머지를 약한 donor 상자 둘로 덮는다.
    deep = {"region": "si", "species": "donor", "profile": "uniform", "conc": 1e5, "x": ["0 um", "3 um"], "y": ["0.1 um", "1 um"]}
    channel = {"region": "si", "species": "donor", "profile": "uniform", "conc": 1e5, "x": ["0.5 um", "2.5 um"], "y": ["0 um", "0.1 um"]}
    assert validate_structure(apply_edits(B2, kla2d_edits(deep, channel)), "t.yaml").physics.models[-1] == "mobility.klaassen"


# ---- 검증에서 찾은 결함의 회귀 시험 ----


def test_스윕_start_stop_별칭도_from_to와_같은_검사를_받는다():
    """스키마가 필드 이름으로도 읽으므로(1D 기존 동작) 별칭이 0 V 시작 검사를 건너뛰면 안 된다."""
    for data in (B2, base()):
        edits = {"solve.0.sweep.from": DEL, "solve.0.sweep.start": "0.1 V"}
        assert any(i.loc == "solve.0.sweep.from" and "0 V만" in i.message for i in issues_of(apply_edits(data, edits)))
    # 0 V 시작의 별칭은 1D에서 기존처럼 받는다.
    edits = {"solve.0.sweep.from": DEL, "solve.0.sweep.to": DEL, "solve.0.sweep.start": "0 V", "solve.0.sweep.stop": "0.8 V"}
    assert validate_structure(apply_edits(base(), edits), "t.yaml").solve[0].sweep.stop == 0.8


def test_스윕_점이_너무_많으면_목록을_만들기_전에_거부한다():
    # 2D 단일 to·step의 유한한 극소 step(1e-15 V)도, 구간마다는 작지만 합이 상한을 넘는 구간 목록도 located Issue다.
    # (1D 단일 스윕은 기준 9b3566e처럼 정수 등분만 보므로 이 상한을 받지 않는다.)
    single = {"solve.0.sweep.segments": DEL, "solve.0.sweep.to": "2.5 V", "solve.0.sweep.step": "1e-15 V"}
    issues = issues_of(apply_edits(B2, single))
    assert any(i.loc == "solve.0.sweep.step" and "스윕 점이 너무 많다(" in i.message for i in issues), issues
    assert validate_structure(apply_edits(base(), {"solve.0.sweep.step": "1e-15 V"}), "t.yaml").solve[0].sweep.step == 1e-15
    issues = issues_of(apply_edits(B2, {"solve.0.sweep.segments.0.step": "1e-15 V"}))
    assert any(i.loc == "solve.0.sweep.segments.0.step" and "스윕 점이 너무 많다(" in i.message for i in issues), issues
    segments = [{"to": "0.1 V", "step": "1e-4 mV"}, {"to": "1.1 V", "step": "1e-4 mV"}]
    issues = issues_of(apply_edits(B2, {"solve.0.sweep.segments": segments}))
    assert [i.loc for i in issues if "너무 많다" in i.message] == ["solve.0.sweep.segments.1.step"], issues


def test_구간_점_수_상한은_첫_구간_격자를_만들지_않고_거부한다():
    import tracemalloc

    segments = [{"to": "0.6 V", "step": "1e-7 V"}, {"to": "1.2 V", "step": "1e-7 V"}]
    data = apply_edits(B2, {"solve.0.sweep.segments": segments})
    tracemalloc.start()
    try:
        issues = issues_of(data)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert [i.loc for i in issues if "너무 많다" in i.message] == ["solve.0.sweep.segments.1.step"], issues
    assert peak < 20 * 2**20, peak


def test_유한한_극소_step은_정수_오류로_거부한다():
    for data, loc, key in ((B2, "solve.0.sweep.segments.0.step", None), (base(), "solve.0.sweep.step", None)):
        issues = issues_of(apply_edits(data, {loc: "1e-310 V"}))
        assert any(i.loc == loc and "정수가 아니다" in i.message for i in issues), issues


def test_2D_소자끝_허용오차_안_메쉬선도_끝_노드의_도핑을_닫는다():
    from opentcad.structure import axis_nodes

    s = validate_structure(apply_edits(B2, {"mesh.x.9.at": "3.000000001 um", "mesh.y.6.at": "1.000000001 um"}), "t.yaml")
    nodes = axis_nodes(s)
    donors, acceptors = net_doping(s, "si", np.array([nodes["x"][-1]]), np.array([nodes["y"][-1]]))
    assert (donors[0], acceptors[0]) == (0.0, 1e17)


def test_2D_도핑_구간_비교는_길이_허용치를_둔다():
    from opentcad.structure import axis_nodes

    s = load_structure(EXAMPLE_2D)
    nodes = axis_nodes(s)

    def node(axis: str, um: float) -> float:
        return float(nodes[axis][np.argmin(np.abs(nodes[axis] - um * UM))])

    def donors_at(x: float, y: float) -> float:
        return float(net_doping(s, "si", np.array([x]), np.array([y]))[0][0])

    y = node("y", 0.05)
    end = nodes["x"][-1]
    over = np.nextafter(np.nextafter(end, np.inf), np.inf)
    assert donors_at(over, y) == 1e20  # (a) 닫힌 끝: 소자 끝 + 2 ulp도 구간에 든다
    open_end = node("x", 0.5)
    assert donors_at(np.nextafter(open_end, -np.inf), y) == 0.0  # (b) 열린 끝 - 1 ulp는 끝값과 같게 보아 빠진다
    start = node("x", 2.5)
    assert donors_at(np.nextafter(start, -np.inf), y) == 1e20  # (c) 시작 - 1 ulp는 구간에 든다


def test_1D_동작은_2D_규칙에_끌려_바뀌지_않는다():
    # air는 2D 실행이 더하는 공기 영역의 이름이라 2D에서만 예약이다.
    data = apply_edits(base(), {"regions.0.name": "air", "doping.0.region": "air", "doping.1.region": "air"})
    assert validate_structure(data, "t.yaml").regions[0].name == "air"
    # 1D 첫 메쉬 선이 소자 밖이면 기존 문구다("소자 시작" 문구는 2D 몫).
    issues = issues_of(apply_edits(base(), {"mesh.x.0.at": "-10 nm"}))
    assert any(i.loc == "mesh.x.0.at" and "밖이다" in i.message for i in issues), issues


def test_2D_메쉬_spacing이_조각_하한_밑이면_메쉬를_만들기_전에_거부한다():
    edits = {"mesh.x.1.spacing": "1e-25 cm", "mesh.x.2.spacing": "1e-25 cm"}
    issues = issues_of(apply_edits(B2, edits))
    assert any(i.loc in ("mesh.x.1.spacing", "mesh.x.2.spacing") and "spacing" in i.message for i in issues), issues


def test_2D_메쉬_노드_수가_상한을_넘으면_좌표_배열을_만들기_전에_거부한다():
    # 간격 0.02 nm(조각 하한 위)로 3 um를 채우면 노드가 15만 개를 넘는다. 검사는 수만 센다.
    lines = [{**line, "spacing": "0.02 nm"} for line in B2["mesh"]["x"]]
    issues = issues_of(apply_edits(B2, {"mesh.x": lines}))
    assert any(i.loc == "mesh.x" and "메쉬 노드가 너무 많다(" in i.message for i in issues), issues


_UNIT_CM = {"nm": 1e-7, "um": 1e-4, "cm": 1.0}


def _shift_x(data: dict, shift_cm: float) -> dict:
    """모든 x 좌표(영역·도핑·전극·메쉬 선)를 shift_cm만큼 옮긴 사본."""

    def move(value):
        if isinstance(value, list):
            return [move(v) for v in value]
        number, unit = value.split()
        return f"{float(number) * _UNIT_CM[unit] + shift_cm!r} cm"

    data = copy.deepcopy(data)
    for section in ("regions", "doping", "contacts"):
        for item in data[section]:
            item["x"] = move(item["x"])
    for line in data["mesh"]["x"]:
        line["at"] = move(line["at"])
    return data


def test_2D_좌표에_비해_작은_spacing은_복제를_부르기_전에_거부한다():
    # x + spacing == x인 선 쌍은 복제를 무진행으로 돌린다. 검사는 돌지 않고 위치가 있는 Issue를 돌려줘야 한다(60 s 보초).
    data = _shift_x(B2, 2e7)
    for k in (0, 1):
        data["mesh"]["x"][k]["spacing"] = "1e-9 cm"
    found: list[list[Issue]] = []
    worker = threading.Thread(target=lambda: found.append(issues_of(data)), daemon=True)
    worker.start()
    worker.join(60)
    assert not worker.is_alive(), "검증이 60초 안에 끝나지 않는다(무진행 반복)"
    spacing = [i for i in found[0] if i.loc.endswith(".spacing")]
    assert [i.loc for i in spacing] == ["mesh.x.0.spacing", "mesh.x.1.spacing"], found[0]
    assert all("너무 작다" in i.message for i in spacing)


def test_스윕_격자_점이_겹치는_극소_step은_위치와_함께_거부한다():
    # [0, 0, 2e-13]처럼 12자리 반올림이 이웃 점을 같게 하는 step을 통과시켜 점 수가 실제 격자와 달라지면 안 된다(2D 단일 스윕·segments).
    # 1D 단일 스윕은 같은 입력을 기준 9b3566e처럼 받는다(회귀 시험: test_cli의 극소 step 사례).
    edits = {"solve.0.sweep.segments": DEL, "solve.0.sweep.to": "2e-13 V", "solve.0.sweep.step": "1e-13 V"}
    issues = issues_of(apply_edits(B2, edits))
    assert any(i.loc == "solve.0.sweep.step" and "격자 점이 겹친다" in i.message for i in issues), issues
    assert validate_structure(apply_edits(base(), {"solve.0.sweep.to": "2e-13 V", "solve.0.sweep.step": "1e-13 V"}), "t.yaml")
    segments = [{"to": "2e-13 V", "step": "1e-13 V"}]
    issues = issues_of(apply_edits(B2, {"solve.0.sweep.segments": segments}))
    assert any(i.loc == "solve.0.sweep.segments.0.step" and "격자 점이 겹친다" in i.message for i in issues), issues
    # 받는 step의 실제 격자는 엄격히 단조이고 점 수가 (to − from)/step + 1이다.
    from opentcad.run.sweep import grid

    s = validate_structure(apply_edits(base(), {"solve.0.sweep.to": "5e-11 V", "solve.0.sweep.step": "5e-12 V"}), "t.yaml")
    points = grid(s.solve[0].sweep.start, s.solve[0].sweep.segment_list())
    assert len(points) == 11 and all(b > a for a, b in zip(points, points[1:])), points


def test_1D_중복이_없는_극소_step_스윕은_기존처럼_통과한다():
    # 기준 커밋(9b3566e)이 3점으로 받던 입력: 실제 격자 [0, 2e-12, 4e-12]는 엄격히 단조이므로 절대 하한으로 막지 않는다.
    from opentcad.run.sweep import grid

    s = validate_structure(apply_edits(base(), {"solve.0.sweep.to": "4e-12 V", "solve.0.sweep.step": "2e-12 V"}), "t.yaml")
    assert grid(s.solve[0].sweep.start, s.solve[0].sweep.segment_list()) == [0.0, 2e-12, 4e-12]


def test_1D_유한한_입력은_스윕_점_수가_많아도_기존처럼_통과한다():
    # 기준 커밋(9b3566e)이 100002점으로 요약하던 입력. 상한은 오버플로·거대 할당만 막는다.
    s = validate_structure(apply_edits(base(), {"solve.0.sweep.to": "1.00001 V", "solve.0.sweep.step": "0.01 mV"}), "t.yaml")
    assert s.solve[0].sweep.stop == pytest.approx(1.00001)
