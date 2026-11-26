"""구조 YAML 스키마·검증 시험(devsim 없이).

기준 입력은 examples/diode1d.yaml이다. 거부 사례는 기준 YAML을 dict로 읽어 한 곳만 바꾸고,
기대하는 위치(점으로 이은 loc)와 메시지 조각을 단언한다.
"""

from __future__ import annotations

import copy
import re
import subprocess
import sys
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
UM = 1e-4
DEL = object()  # edits에서 키를 지우는 표지


def base() -> dict:
    return yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))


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
    ("03a-dimension2", {"dimension": 2}, [("dimension", "아직 지원하지 않음")]),
    ("03b-dimension3", {"dimension": 3}, [("dimension", "아직 지원하지 않음")]),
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


def test_2D_구조는_스키마를_통과한_뒤_아직_지원하지_않음_한_줄로만_거부():
    data = base()
    data["dimension"] = 2
    data["mesh"]["y"] = [{"at": "0 um", "spacing": "10 nm"}, {"at": "1 um", "spacing": "10 nm"}]
    data["regions"][0]["y"] = ["0 um", "1 um"]
    for d in data["doping"]:
        d["y"] = ["0 um", "1 um"]
    issues = issues_of(data)
    assert [(i.loc, "아직 지원하지 않음" in i.message) for i in issues] == [("dimension", True)]
    assert not any("모르는 키" in i.message for i in issues)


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
