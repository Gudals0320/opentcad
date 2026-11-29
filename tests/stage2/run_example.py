"""2단계 O/N 하위 프로세스 진입점: 예제 하나를 한쪽 백엔드로 돌려 결과 파일을 쓴다.

    python run_example.py --example diode_1d --backend O|N --out <파일 머리> [--src <DEVSIM 저장소>]
                          [--assemble-only] [--stop-after po|eq|top|ext|gate|drain]

`<파일 머리>.json`과 `.npz`를 쓴다(부모는 이 파일만 읽는다). `--assemble-only`면 풀지 않고 메쉬·도핑·두 단계 조립만 한 뒤
`tests/_equiv.py`의 `snapshot`(소자의 모든 모델·방정식 상태)을 쓴다. DEVSIM 출력은 stdout으로 나간다.
예외가 나면 exit 1, 수렴 실패는 기록만 하고 exit 0이다. 끝낼 때 N은 devsim.python_packages를, O는 opentcad.physics를
부르지 않았음을 단언한다(어기면 exit 1). 환경 변수(MKL_NUM_THREADS 등)는 부모가 정한다.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # tests/: _equiv

import _equiv  # noqa: E402
import s2_drivers  # noqa: E402
from opentcad.engine import configure_threads, load_devsim  # noqa: E402
from s2_harness import Recorder, set_extended, write_payload, write_side  # noqa: E402

FORBIDDEN_PREFIX = {"N": "devsim.python_packages", "O": "opentcad.physics"}


def assert_backend_is_pure(backend: str) -> None:
    prefix = FORBIDDEN_PREFIX[backend]
    leaked = sorted(m for m in sys.modules if m == prefix or m.startswith(prefix + "."))
    if leaked:
        raise AssertionError(f"백엔드 {backend}가 {prefix}를 불러왔다: {leaked}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--example", required=True, choices=sorted(s2_drivers.DRIVERS))
    parser.add_argument("--backend", required=True, choices=sorted(s2_drivers.BACKENDS))
    parser.add_argument("--out", required=True, help="결과 파일 머리(.json·.npz를 붙여 쓴다)")
    parser.add_argument("--src", type=Path, default=None, help="DEVSIM v2.12.0rc2 저장소(MOS 예제가 msh를 읽는다. 다이오드는 쓰지 않는다)")
    parser.add_argument("--assemble-only", action="store_true")
    parser.add_argument("--stop-after", choices=s2_drivers.PHASES, default=None)
    args = parser.parse_args(argv)

    ds = load_devsim()
    ds.reset_devsim()
    configure_threads(ds, 1)
    set_extended(ds)
    setup = s2_drivers.SETUPS[args.example]
    backend = s2_drivers.BACKENDS[args.backend]()
    rec = Recorder(ds, setup.device, [list(g) for g in setup.groups])
    s2_drivers.DRIVERS[args.example](
        ds, backend, rec, args.src, assemble_only=args.assemble_only, stop_after=args.stop_after
    )
    assert_backend_is_pure(args.backend)
    if args.assemble_only:
        write_payload(args.out, _equiv.snapshot(ds, setup.device))
    else:
        rec.side["threads_available"] = ds.get_parameter(name="threads_available")  # B-16: 조립 전에 정한 값
        write_side(args.out, rec.side)
    return 0


if __name__ == "__main__":
    sys.exit(main())
