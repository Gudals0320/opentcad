"""6단계 a O/N 하위 프로세스 진입점: devsim_3dmos cubit01 MOSFET을 한쪽 백엔드로 돌려 결과 파일을 쓴다.

    python run_6a.py --backend O|N --out <파일 머리> [--path full|short] [--src <devsim_3dmos 저장소>]

`<파일 머리>.json`과 `.npz`(`s2_harness.write_side` 꼴)를 쓴다. Side에 더하는 키: `structure`(DD 조립 직후 `_equiv.snapshot`의
영역·접촉·계면별 방정식 이름 목록, O·N 대응 확인용), `doping`(bulk Donors·Acceptors 배열), `path`, `backend`, `parallel`.
3D 규칙: extended, `configure_threads(ds, 6, dimension=3)`(MKL CBWR AUTO,STRICT + 스레드 6). 2단계(MKL 1)와 다르다.
`--src`가 없으면 `tests/_devsim_src.dmos_src()`를 쓴다. 예외가 나면 exit 1, 수렴 실패는 기록만 하고 exit 0이다.
끝낼 때 O는 opentcad.physics를, N은 newmodels·devsim.python_packages를 부르지 않았음을 단언한다(어기면 exit 1).

출처: devsim_3dmos 405b05806c7f8843e21589eccb59024334367cab ieee/mos90.py(23-208, 357-383)·ieee/sweeps.py(54-133)의 흐름을
`s6a_drivers`가 그대로 부른다(진입점 자체는 원본 코드를 옮기지 않는다), Copyright 2021 Devsim LLC, Apache-2.0.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stage2"))  # s2_harness
sys.path.insert(0, str(HERE.parent))  # _equiv, _devsim_src

import _equiv  # noqa: E402
import numpy as np  # noqa: E402
import s6a_drivers  # noqa: E402
from _devsim_src import dmos_src  # noqa: E402
from opentcad.engine import configure_threads, load_devsim  # noqa: E402
from s2_harness import Recorder, set_extended, write_side  # noqa: E402

THREADS = 6
FORBIDDEN_PREFIXES = {"N": ("newmodels", "devsim.python_packages"), "O": ("opentcad.physics",)}


def assert_backend_is_pure(backend: str) -> None:
    for prefix in FORBIDDEN_PREFIXES[backend]:
        leaked = sorted(m for m in sys.modules if m == prefix or m.startswith(prefix + "."))
        if leaked:
            raise AssertionError(f"백엔드 {backend}가 {prefix}를 불러왔다: {leaked}")


def structure_names(snapshot: dict) -> dict[str, list[str]]:
    """스냅샷 키에서 "region|contact|interface/<이름>/equation/<방정식>"만 골라 이름 목록으로 만든다."""
    names: dict[str, list[str]] = {}
    for key in snapshot:
        parts = key.split("/")
        if len(parts) == 4 and parts[0] in ("region", "contact", "interface") and parts[2] == "equation":
            names.setdefault(f"{parts[0]}/{parts[1]}", []).append(parts[3])
    return {k: sorted(v) for k, v in sorted(names.items())}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--backend", required=True, choices=sorted(s6a_drivers.BACKENDS))
    parser.add_argument("--out", required=True, help="결과 파일 머리(.json·.npz를 붙여 쓴다)")
    parser.add_argument("--path", choices=sorted(s6a_drivers.PATHS), default="full")
    parser.add_argument("--src", type=Path, default=None, help="devsim_3dmos 405b058 저장소(없으면 dmos_src())")
    args = parser.parse_args(argv)

    src = args.src if args.src is not None else dmos_src()
    if src is None or not s6a_drivers.mesh_file(src).exists():
        raise SystemExit(f"devsim_3dmos 원본 소스가 없다: {src}")

    ds = load_devsim()
    ds.reset_devsim()
    parallel = configure_threads(ds, THREADS, dimension=3)
    set_extended(ds)
    backend = s6a_drivers.BACKENDS[args.backend](src)
    lds = s6a_drivers.assemble(ds, backend, src)
    rec = Recorder(lds, s6a_drivers.DEVICE, [list(g) for g in s6a_drivers.GROUPS])
    rec.side["doping"] = {
        name: np.asarray(ds.get_node_model_values(device=s6a_drivers.DEVICE, region="bulk", name=name))
        for name in ("Donors", "Acceptors")
    }

    def after_dd(ds_) -> None:
        rec.side["structure"] = structure_names(_equiv.snapshot(ds_, s6a_drivers.DEVICE))

    s6a_drivers.run(ds, backend, rec, src, args.path, after_dd=after_dd)
    assert_backend_is_pure(args.backend)
    rec.side.update({"path": args.path, "backend": args.backend, "parallel": parallel})
    write_side(args.out, rec.side)
    return 0


if __name__ == "__main__":
    sys.exit(main())
