"""스트링 자식 구조 예제와 판정 목록 파일을 만든다: `uv run python examples/multicell/make_strings.py`.

템플릿은 MACARONI(간격만 바꾼 dataclasses.replace), 선택 셀은 P(-1e19), 스윕은 식 S6(sweep_window).
M3 읽기 자식(식 S9)과 목록 셋(read_check, pattern 판정·부분)도 같이 만든다(multicell.patterns).
V_read 자식(식 S11)과 목록 둘(WL 3 SEQ V_read, WL 6 × 상태 2 64패턴)도 만든다. V_read 값과 근거는 string.md 표 V-1.
FN 동작 시퀀스 짧은 셀 fn-cell-short.yaml(render_fn)도 만든다.
`--check`는 쓰지 않고, 커밋된 파일과 바이트가 다르면 종료 1(줄바꿈은 LF로 맞춰 비교: Windows autocrlf 체크아웃 대비).
유도: src/opentcad/multicell/string.md.
"""

from __future__ import annotations

import argparse
import sys
import tempfile
from dataclasses import replace
from pathlib import Path

import yaml

from opentcad.multicell.patterns import codes, pattern_rule, write_pattern_batch, write_read_check_batch
from opentcad.multicell.string import MACARONI, StringRule, rule_name, string_raw, string_yaml

HERE = Path(__file__).parent
P = -1e19
SPACINGS = (20, 30, 60, 120, 240)
from opentcad.multicell.patterns import STATES  # 판정 패턴 상태 0–3(0 = 기준 지움, 3 = P)
SEQ = ("000", "100", "200", "300", "010", "020", "030", "001", "002", "003",
       "111", "222", "333", "123", "321", "213")  # 부분 목록: 모든 위치×상태, 모두 E·P3, p_k에 닫힘


def _rule(name: str, pattern: str, selected: int) -> tuple[str, float, StringRule]:
    """pattern의 'p'는 P(-1e19), 'e'는 지움(0)이다."""
    charges = tuple(P if c == "p" else 0.0 for c in pattern)
    return name, 30.0, StringRule(n_wl=len(pattern), charges=charges, selected=selected, name=name)


def specs() -> list[tuple[str, float, StringRule]]:
    specs = [_rule("string1-p", "p", 0)]
    for s in SPACINGS:
        for pattern in ("epe", "ppe"):
            name, _, r = _rule(f"string3-s{s}-{pattern}", pattern, 1)
            specs.append((name, float(s), r))
    specs += [_rule(f"string3-s30-{p}", p, 1) for p in ("epp", "ppp")]
    specs += [
        _rule("string5-c2-eepee", "eepee", 2),
        _rule("string5-c2-eppee", "eppee", 2),
        _rule("string5-c2-eeppe", "eeppe", 2),
        _rule("string5-c0-peeee", "peeee", 0),
        _rule("string5-c0-ppeee", "ppeee", 0),
        _rule("string5-c4-eeeep", "eeeep", 4),
        _rule("string5-c4-eeepp", "eeepp", 4),
    ]
    specs += [_rule(f"string8-c{k}", "e" * k + "p" + "e" * (7 - k), k) for k in range(8)]
    return specs


def render() -> dict[str, str]:
    """자식 이름 -> YAML 문자열."""
    out = {}
    for name, spacing, r in specs():
        t = replace(MACARONI, spacing=spacing)
        assert rule_name(t, r) == name
        out[name] = string_yaml(t, r)
    return out


CHILDREN: list[str] = [name for name, _, _ in specs()]  # 렌더는 main()에서(import 비용 R14)


def _read_rule(
    pattern: str, spacing: float, order: tuple[int, ...] | None = None, name: str | None = None
) -> tuple[float, StringRule]:
    """읽기 대조 자식: pattern의 'p'는 P3(상태 3), 'e'는 지움(상태 0). 이름은 생성기 기본이거나 name."""
    code = "".join("3" if c == "p" else "0" for c in pattern)
    t = replace(MACARONI, spacing=spacing)
    rule = pattern_rule(t, code, STATES, order=order, name=name or f"string{len(code)}-s{spacing:g}-read-{pattern}")
    return spacing, rule


READ_SPECS: dict[str, tuple[float, StringRule]] = {
    r.name: (s, r) for s, r in (
        _read_rule("p", 30), _read_rule("epe", 30), _read_rule("ppe", 30), _read_rule("ppe", 20),
        _read_rule("eepee", 30), _read_rule("ppeee", 30),
        _read_rule("eepee", 30, order=(4, 3, 2, 1, 0), name="string5-s30-read-eepee-rev"),
    )
}


PATTERN_CODES: list[str] = codes(3, len(STATES))  # 판정 목록 64 자식(코드 사전순)
PATTERN_CHILDREN: list[str] = [f"string3-s30-read-{c}" for c in PATTERN_CODES]
READ_CHILDREN: list[str] = [*READ_SPECS, *PATTERN_CHILDREN]  # 읽기 자식 전부(대조 7 + 판정 64)

# V_read 상수(값과 근거는 string.md 표 V-1)
STATES2 = (0.0, -1e19)  # WL 6 목록 상태 0(지움)·1(P)
VREAD_WL1 = (1.70, 1.85, 2.00)
VREAD_SEQ = (-0.0786, 0.6343, 1.3474)
VREAD_WL6 = (0.59, 0.69, 0.79)
WL6_CODES: list[str] = codes(6, len(STATES2))
VREAD_WL1_CHILD = "string1-s30-vread-p"
VREAD_SEQ_CHILDREN: list[str] = [f"string3-s30-vread-{c}" for c in SEQ]
VREAD_WL6_CHILDREN: list[str] = [f"string6-s30-vread-{c}" for c in WL6_CODES]
VREAD_CHILDREN: list[str] = [VREAD_WL1_CHILD, *VREAD_SEQ_CHILDREN, *VREAD_WL6_CHILDREN]  # V_read 자식 전부(1 + 16 + 64)


def render_reads() -> dict[str, str]:
    """읽기 자식 이름 -> YAML 문자열(대조 7 + 판정 64)."""
    out = {name: string_yaml(replace(MACARONI, spacing=s), r) for name, (s, r) in READ_SPECS.items()}
    for code in PATTERN_CODES:
        rule = pattern_rule(MACARONI, code, STATES)
        out[rule_name(MACARONI, rule)] = string_yaml(MACARONI, rule)
    assert list(out)[len(READ_SPECS):] == PATTERN_CHILDREN
    return out


def render_vreads() -> dict[str, str]:
    """V_read 자식 이름 -> YAML 문자열(WL1 1 + SEQ 16 + WL6 64, 식 S11)."""
    wl1 = pattern_rule(MACARONI, "3", STATES, name=VREAD_WL1_CHILD, at=VREAD_WL1)
    out = {VREAD_WL1_CHILD: string_yaml(MACARONI, wl1)}
    for states, code_list, at in ((STATES, SEQ, VREAD_SEQ), (STATES2, WL6_CODES, VREAD_WL6)):
        for code in code_list:
            rule = pattern_rule(MACARONI, code, states, at=at)
            out[rule_name(MACARONI, rule)] = string_yaml(MACARONI, rule)
    assert list(out) == VREAD_CHILDREN
    return out


FN_OPS = [
    {"op": "read"},
    {"op": "program", "gate": "18 V", "t": "1e-4 s"},
    {"op": "read"},
    {"op": "retain", "gate": "0 V", "t": "3.15e8 s", "checkpoints": "none"},
    {"op": "read"},
    {"op": "erase", "gate": "-16 V", "t": "1e-3 s"},
    {"op": "read"},
]


def render_fn() -> str:
    """fn-cell-short.yaml: WL 1 단일 셀(string_raw)의 solve를 S-1 동작 시퀀스로 바꾼다. start -0.59 V는 S-1 예시 값."""
    raw = string_raw(MACARONI, StringRule(n_wl=1, charges=(0.0,), selected=0))
    raw["name"] = "fn-cell-short"
    raw["solve"] = [{"name": "pe", "bias": {"drain": "0.05 V"},
                     "sequence": {"cell": raw["device"]["gate"], "start": "-0.59 V", "ops": FN_OPS,
                                  "tunneling": {"barrier": "3.1 eV", "mass": 0.42}, "dvth_max": "50 mV"}}]
    head = ("# FN 동작 시퀀스 짧은 셀 예제(make_strings.py render_fn 생성): WL 1, 질화막 전하 0, 템플릿 MACARONI.\n"
            "# solve는 S-1 시퀀스: start -0.59 V(S-1 예시 값), 읽기 - program 18 V 1e-4 s - 읽기 - retain 0 V 3.15e8 s - 읽기 - erase -16 V 1e-3 s - 읽기, drain 0.05 V.\n")
    return head + yaml.safe_dump(raw, allow_unicode=True, sort_keys=False)


def _label(child: str) -> str:
    return f"{child}.idvg"


def _spacing_list() -> tuple[str, dict]:
    """SM2-1a·SM2-1b·SM2-2·SM2-2s·SM2-3 간격 목록: 간격마다 (epe → ppe), s30 (epe → epp)·(epe → ppp), 단일 셀 string1-p."""
    children = ["string1-p", *(f"string3-s{s}-epe" for s in SPACINGS), *(f"string3-s{s}-ppe" for s in SPACINGS),
                "string3-s30-epp", "string3-s30-ppp"]
    pairs = [{"reference": _label(f"string3-s{s}-epe"), "charged": _label(f"string3-s{s}-ppe")} for s in SPACINGS]
    pairs += [{"reference": _label("string3-s30-epe"), "charged": _label(f"string3-s30-{p}")} for p in ("epp", "ppp")]
    interference = {"pairs": pairs, "single": _label("string1-p"),
                    "mirror": [[_label("string3-s30-ppe"), _label("string3-s30-epp")]],
                    "symmetric": [_label("string3-s30-ppp")]}
    head = "# 스트링 간섭 판정 목록(SM2-1a·SM2-1b·SM2-2·SM2-2s·SM2-3, make_strings.py 생성). 실행은 tests/multicell/test_sm2.py.\n"
    return head, {"batch_version": 1, "name": "string-spacing", "children": [f"{c}.yaml" for c in children],
                  "interference": interference}


def _wl5_list() -> tuple[str, dict]:
    """SM2-2·SM2-2s WL5 목록: 가운데 셀(c2) 거울 (eppee, eeppe)과 끝 셀 거울 (c0 ppeee, c4 eeepp), 대칭 c2 eepee. 간격 묶음·single 없음."""
    children = [f"string5-{c}" for c in ("c2-eepee", "c2-eppee", "c2-eeppe", "c0-peeee", "c0-ppeee", "c4-eeeep", "c4-eeepp")]
    pairs = [{"reference": _label(f"string5-{ref}"), "charged": _label(f"string5-{charged}")}
             for ref, charged in (("c2-eepee", "c2-eppee"), ("c2-eepee", "c2-eeppe"), ("c0-peeee", "c0-ppeee"),
                                  ("c4-eeeep", "c4-eeepp"))]
    interference = {"pairs": pairs,
                    "mirror": [[_label("string5-c2-eppee"), _label("string5-c2-eeppe")],
                               [_label("string5-c0-ppeee"), _label("string5-c4-eeepp")]],
                    "symmetric": [_label("string5-c2-eepee")]}
    head = "# 스트링 간섭 판정 WL5 목록(SM2-2 가운데·끝 선택 거울, SM2-2s 대칭, make_strings.py 생성). 실행은 tests/multicell/test_sm2.py.\n"
    return head, {"batch_version": 1, "name": "string-wl5", "children": [f"{c}.yaml" for c in children],
                  "interference": interference}


def _wl8_list() -> tuple[str, dict]:
    """WL8 셀별 V_th 진단 목록: 선택 셀 c0…c7(선택 셀만 P). interference 키 없음(일반 배치 추출의 자식별 V_th 표)."""
    head = "# WL8 셀별 V_th 진단 목록(일반 배치, make_strings.py 생성). 결과는 src/opentcad/multicell/string.md \"WL8 셀별 V_th\" 절.\n"
    return head, {"batch_version": 1, "name": "string-wl8-cells",
                  "children": [f"string8-c{k}.yaml" for k in range(8)]}


def _written(write) -> str:
    """multicell.patterns의 쓰기 함수를 임시 폴더에 돌려 목록 파일 텍스트를 얻는다(자식 파일은 render_*가 만든다)."""
    with tempfile.TemporaryDirectory() as tmp:
        return write(Path(tmp)).read_text(encoding="utf-8")


def _read_check_list() -> tuple[str, str]:
    """읽기 대 스윕 V_th(SM3-1a)와 읽는 차례(SM3-1b) 대조 목록: 스윕 자식 6 + 읽기 7."""
    pairs = ("string1-p", "string1-s30-read-p"), ("string3-s30-epe", "string3-s30-read-epe"), \
        ("string3-s30-ppe", "string3-s30-read-ppe"), ("string3-s20-ppe", "string3-s20-read-ppe"), \
        ("string5-c2-eepee", "string5-s30-read-eepee"), ("string5-c0-ppeee", "string5-s30-read-ppeee")
    by_name = {name: (replace(MACARONI, spacing=spacing), rule) for name, spacing, rule in specs()}
    children = [by_name[sweep] for sweep, _ in pairs]
    children += [(replace(MACARONI, spacing=s), r) for s, r in READ_SPECS.values()]
    sweep = [(f"{read}.read", f"{sweep}.idvg") for sweep, read in pairs]
    order = [("string5-s30-read-eepee.read", "string5-s30-read-eepee-rev.read")]
    head = ("# 읽기 대 스윕 대조 목록(SM3-1a 읽기 대 스윕 V_th, SM3-1b 읽는 차례 불변, make_strings.py 생성). "
            "실행은 tests/multicell/test_sm3.py.\n")
    text = _written(lambda d: write_read_check_batch(d, children, name="string-read-check", sweep=sweep, order=order))
    return head, text


def render_lists() -> dict[str, str]:
    """목록 이름 -> YAML 문자열(자식은 모두 render()·render_reads()·판정 읽기 자식에 있다)."""
    out = {}
    for head, doc in (_spacing_list(), _wl5_list(), _wl8_list()):
        assert all(c.removesuffix(".yaml") in CHILDREN for c in doc["children"])
        out[doc["name"]] = head + yaml.safe_dump(doc, allow_unicode=True, sort_keys=False)
    head, text = _read_check_list()
    out["string-read-check"] = head + text
    for name, code_list, states, at, judge, head in (
        ("string-patterns", PATTERN_CODES, STATES, None, True,
         "# 패턴 판정 목록(SM3-2 판정 64패턴 = WL 3 × 상태 4, make_strings.py 생성). 실행은 tests/multicell/test_sm3.py.\n"),
        ("string-patterns-seq", list(SEQ), STATES, None, False,
         "# 패턴 부분 목록(SM3-3 병렬 = 순차 대조용 16패턴, 판정 목록과 같은 자식 파일, make_strings.py 생성). "
         "실행은 tests/multicell/test_sm3.py.\n"),
        ("string-patterns-seq-vread", list(SEQ), STATES, VREAD_SEQ, False,
         "# 패턴 부분 목록 V_read판(WL 3 SEQ 16패턴, 읽기 자식마다 V_read 전류 at, 판정 없음, make_strings.py 생성). "
         "V_read 값은 string.md 표 V-1.\n"),
        ("string6-patterns", WL6_CODES, STATES2, VREAD_WL6, False,
         "# 패턴 목록 WL 6 × 상태 2(0, -1e19) 64패턴(읽기 자식마다 V_read 전류 at, 판정 없음, make_strings.py 생성). "
         "V_read 값은 string.md 표 V-1.\n"),
    ):
        out[name] = head + _written(
            lambda d, n=name, c=code_list, st=states, a=at, j=judge: write_pattern_batch(
                d, MACARONI, c, st, name=n, judge=j, at=a))
    return out


LISTS: list[str] = ["string-spacing", "string-wl5", "string-wl8-cells", "string-read-check", "string-patterns",
                    "string-patterns-seq", "string-patterns-seq-vread", "string6-patterns"]  # 목록 파일 이름(자식이 아님)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="쓰지 않고 커밋된 파일과 비교, 다르면 종료 1")
    args = parser.parse_args()
    stale = []
    lists = render_lists()
    assert list(lists) == LISTS
    for name, text in {**render(), **render_reads(), **render_vreads(), **lists, "fn-cell-short": render_fn()}.items():
        path = HERE / f"{name}.yaml"
        data = text.encode("utf-8")
        if args.check:
            if not path.is_file() or path.read_bytes().replace(b"\r\n", b"\n") != data:
                stale.append(path.name)
        else:
            path.write_bytes(data)
    if stale:
        print("커밋된 예제가 생성기 출력과 다르다:", ", ".join(stale), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
