"""6단계 a 충실도 고정본 만들기(D-8): devsim_3dmos 원본 스크립트 흐름(mos_create·mos90, pandas 도핑)을 그대로 부르고 solve만 감싼다.

    uv run --frozen --with pandas python tests/data/stage6a_baseline/make_baseline.py --src <devsim_3dmos> --out <폴더>

(Windows에서는 `DEVSIM_MATH_LIBS=<저장소>/.venv/Library/bin/mkl_rt.3.dll`과 PATH 앞에 `<저장소>/.venv/Library/bin`을 준다. README.md)

sweeps.py(54-133, --model bulk --no-hfs) 흐름을 짧은 경로(vd 0.1 V, vg −0.1 → 0.1 V, `s6a_drivers.PATHS["short"]`)로 돌린다.
감싼 solve는 relative_error를 1e-12로 바꾸고 `s2_harness.Recorder`로 기록하며(label 규칙과 단계 이름은 `s6a_drivers`와 같다),
수렴하지 못하면 원본처럼 "Convergence failure" 예외를 낸다(newmodels.ramp.rampbias가 걸음을 반으로 줄인다).
3D 규칙은 하네스와 같다: extended, `configure_threads(ds, 6, dimension=3)`.
원본 흐름에 없는 것 하나: Recorder가 모든 접촉의 바이어스를 읽으므로 source_ox_bias·drain_ox_bias = 0을 둔다(어느 식도 읽지 않는다).

쓰는 파일: `baseline.json`(점별 단계·바이어스·전극별 [전자, 정공] 전류, 모든 시도), `doping.npz`(bulk Donors·Acceptors).
이 스크립트는 고정본을 다시 만들 때만 돈다. 시험은 pandas 없이 이 두 파일만 읽는다.

출처: devsim_3dmos 405b05806c7f8843e21589eccb59024334367cab ieee/sweeps.py(54-133)의 호출 순서, Copyright 2021 Devsim LLC, Apache-2.0.
계획 기록 m6a_orig.py(solve 감싸기)의 꼴을 따랐다.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = HERE.parents[1]
sys.path.insert(0, str(TESTS / "stage2"))
sys.path.insert(0, str(TESTS / "stage6a"))

import numpy as np  # noqa: E402
import s6a_drivers as drv  # noqa: E402
from opentcad.engine import configure_threads, load_devsim, set_precision  # noqa: E402
from s2_harness import Recorder  # noqa: E402

PATH = "short"


class _Direct:
    """Recorder가 쓰는 ds: 감싸기 전의 solve를 부르고 나머지는 devsim으로 넘긴다."""

    def __init__(self, ds, solve) -> None:
        self._ds = ds
        self.solve = solve

    def __getattr__(self, name: str):
        return getattr(self._ds, name)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--src", required=True, type=Path, help="devsim_3dmos 405b058 저장소")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args(argv)
    src, out = args.src.resolve(), args.out.resolve()

    ds = load_devsim()
    parallel = configure_threads(ds, 6, dimension=3)
    set_precision(ds, True)

    state: dict = {"phase": None, "contact": None}
    rec = Recorder(_Direct(ds, ds.solve), drv.DEVICE, [list(g) for g in drv.GROUPS])

    def wrapped_solve(**kw):
        label = state["phase"] if state["contact"] is None else None
        if not rec.solve(
            state["phase"], kw["absolute_error"], drv.REL_ERROR, kw["maximum_iterations"], contact=state["contact"], label=label
        ):
            raise ds.error("Convergence failure!")

    def step(phase: str, contact: str | None = None) -> None:
        state["phase"], state["contact"] = phase, contact

    ds.solve = wrapped_solve
    ieee = src / "ieee"
    os.chdir(ieee)  # mos_create는 doping/*.doping을 상대 경로로 읽는다
    sys.path.insert(0, str(ieee))
    import mos90
    import mos_create
    from newmodels.ramp import rampbias
    from newmodels.simple_physics import GetContactBiasName

    device = mos90.device
    mos_create.create(device, drv.MESH_FILE[-1], None)
    doping = {n: np.asarray(ds.get_node_model_values(device=device, region="bulk", name=n)) for n in ("Donors", "Acceptors")}
    mos90.create_potential()
    for contact, _ in drv.FIXPOT_CONTACTS:
        ds.set_parameter(device=device, name=GetContactBiasName(contact), value=0.0)

    step(drv.PHASE_PO)
    ds.solve(type="dc", absolute_error=1.0e-13, relative_error=1e-12, maximum_iterations=30)
    mos90.setup_low_field_dd()
    for r in mos90.silicon_regions:
        ds.set_parameter(device=device, region=r, name="jemin", value=0)
        ds.set_parameter(device=device, region=r, name="jhmin", value=0)
    mos90.setup_eeb_dd(model="bulk", hfs=False)
    step(drv.PHASE_EQ)
    ds.solve(type="dc", absolute_error=1.0e30, relative_error=1e-8, maximum_iterations=100)
    mos90.printAllCurrents(device)
    step(drv.PHASE_EQ2)
    ds.solve(type="dc", absolute_error=1.0e30, relative_error=1e-8, maximum_iterations=100)

    vgrange = drv.VGRANGE
    gatebias = ds.get_parameter(device=device, name=GetContactBiasName("gate"))
    vgstart = vgrange[0]
    step(drv.PHASE_VG_START, "gate")
    rampbias(device, "gate", vgstart, (vgstart - gatebias) / 4.0, 0.001, 25, 1e-8, 1e30, mos90.printAllCurrents)
    vgstep = (vgrange[1] - vgrange[0]) / (vgrange[2] - 1) / 4.0
    vgmax = drv.PATHS[PATH]["vgmax"]
    backup = None
    for vd in drv.PATHS[PATH]["vd"]:
        if backup:
            mos90.restore_backup(backup)
            step(drv.phase_restore(vd))
            ds.solve(type="dc", absolute_error=1.0e30, relative_error=1e-4, maximum_iterations=100)
            backup = None
        drainbias = ds.get_parameter(device=device, name=GetContactBiasName("drain"))
        step(drv.PHASE_DRAIN, "drain")
        rampbias(device, "drain", vd, (vd - drainbias) / 4.0, 0.01, 25, 1e-4, 1e30, mos90.printAllCurrents)
        backup = mos90.save_backup()
        step(drv.phase_gate(vd), "gate")
        try:
            rampbias(device, "gate", vgmax, vgstep, 0.01, 25, 1e-4, 1e30, mos90.printAllCurrents)
        except Exception as e:  # 원본 sweeps.py와 같게 다음 drain으로 간다
            print("gate 스윕 실패:", e)

    commit = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=src, capture_output=True, text=True, stdin=subprocess.DEVNULL, check=True
    ).stdout.strip()
    points = {
        label: {"phase": p["phase"], "biases": p["biases"], "currents": p["currents"]} for label, p in rec.side["points"].items()
    }
    baseline = {
        "source": {"repo": "devsim_3dmos", "commit": commit, "mesh": f"ieee/{drv.MESH_FILE[-1]}"},
        "path": PATH,
        "precision": "extended",
        "relative_error": drv.REL_ERROR,
        "parallel": parallel,
        "groups": rec.side["groups"],
        "attempts": rec.side["attempts"],
        "points": points,
    }
    out.mkdir(parents=True, exist_ok=True)
    (out / "baseline.json").write_text(json.dumps(baseline, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    np.savez_compressed(out / "doping.npz", **doping)
    return 0


if __name__ == "__main__":
    sys.exit(main())
