"""도구 스키마 파일: `uv run python -m opentcad.tools --write-schema`(schema.json을 쓴다) 또는 `--check`.

`--check`는 쓰지 않고, 커밋된 schema.json이 ``render_schema()``와 바이트가 다르면 종료 1(줄바꿈은 LF로 맞춰 비교:
Windows autocrlf 체크아웃 대비). 파일은 바이너리로 쓴다(텍스트 모드면 Windows에서 CRLF가 붙는다).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from opentcad.tools import render_schema

SCHEMA = Path(__file__).with_name("schema.json")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m opentcad.tools", description=__doc__.splitlines()[0])
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write-schema", action="store_true", help="schema.json을 다시 쓴다")
    group.add_argument("--check", action="store_true", help="쓰지 않고 커밋된 파일과 비교, 다르면 종료 1")
    args = parser.parse_args(argv)
    data = render_schema().encode("utf-8")
    if args.check:
        if not SCHEMA.is_file() or SCHEMA.read_bytes().replace(b"\r\n", b"\n") != data:
            print(f"커밋된 {SCHEMA.name}이 모델 출력과 다르다(--write-schema로 다시 쓴다)", file=sys.stderr)
            return 1
        return 0
    SCHEMA.write_bytes(data)
    return 0


if __name__ == "__main__":
    sys.exit(main())
