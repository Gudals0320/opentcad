"""스트링 자식 구조 예제를 만든다: `uv run python examples/multicell/make_strings.py`.

템플릿은 MACARONI(간격만 바꾼 dataclasses.replace), 선택 셀은 P(-1e19), 스윕은 식 S6(sweep_window).
`--check`는 쓰지 않고, 커밋된 파일과 바이트가 다르면 종료 1(줄바꿈은 LF로 맞춰 비교: Windows autocrlf 체크아웃 대비).
유도: src/opentcad/multicell/string.md.
"""

from __future__ import annotations

import argparse
import sys
from dataclasses import replace
from pathlib import Path

from opentcad.multicell.string import MACARONI, StringRule, rule_name, string_yaml

HERE = Path(__file__).parent
P = -1e19
LISTS: tuple[str, ...] = ()  # 목록 파일 이름(자식이 아님), 할 일 10–12가 채운다


def _rule(name: str, pattern: str, selected: int) -> tuple[str, float, StringRule]:
    """pattern의 'p'는 P(-1e19), 'e'는 지움(0)이다."""
    charges = tuple(P if c == "p" else 0.0 for c in pattern)
    return name, 30.0, StringRule(n_wl=len(pattern), charges=charges, selected=selected, name=name)


def specs() -> list[tuple[str, float, StringRule]]:
    specs = [_rule("string1-p", "p", 0)]
    for s in (20, 30, 60, 120, 240):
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


CHILDREN: list[str] = list(render())


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="쓰지 않고 커밋된 파일과 비교, 다르면 종료 1")
    args = parser.parse_args()
    stale = []
    for name, text in render().items():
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
