"""``sim`` 명령."""

from __future__ import annotations

import argparse
import sys

from opentcad import __version__


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="sim", description="opentcad 소자 시뮬레이터")
    parser.add_argument("--version", action="version", version=f"opentcad {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("run", help="구조 파일을 풀고 결과와 리포트를 만든다")
    run.add_argument("structure", help="구조 YAML 파일")
    check = sub.add_parser("check", help="구조 파일을 검사만 한다")
    check.add_argument("structure", help="구조 YAML 파일")
    args = parser.parse_args(argv)
    print(f"sim {args.command}: 아직 구현되지 않았다", file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
