"""멀티셀 SM3-5: 읽기 실행의 V_read 전류(run/target.md 식 T6)가 같은 소자의 gate 스윕 점 전류와 같다.

examples/multicell/string1-s30-vread-p.yaml(읽기 + V_read 1.70·1.85·2.00 V), string1-p.yaml(같은 구조의 wl0 스윕
1.66–2.26 V, 10 mV), string1-s30-read-p.yaml(V_read 없는 같은 읽기)을 tmp 폴더에서 ``sim run``으로 한 번씩 돌린다.

- 세 실행 종료 0, V_read 실행 셀의 ``at`` 3개가 모두 ok.
- V_read마다 run.json ``at`` 항목 ``i_drain``과 스윕 iv.csv에서 ``V_wl0``가 그 전압인 유일한 행(스윕 전압은 12자리 반올림,
  run/sweep.py)의 drain 전류의 상대 차가 ``VREAD_REL_LIMIT`` 이하.
- V_read가 셀 V_th와 iv 행을 바꾸지 않는다(results/format.md "셀 읽기(read)" 순서 5): V_read 실행과 읽기 실행의 셀 V_th(extract.json)는
  비트 같고 iv 행 수가 같다.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from opentcad import cli
from opentcad.pipeline import EXIT_OK
from opentcad.results.reader import load_run
from opentcad.structure import load_structure

pytestmark = pytest.mark.slow

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "multicell"
VREAD, SWEEP, READ = (EXAMPLES / f"{name}.yaml" for name in ("string1-s30-vread-p", "string1-p", "string1-s30-read-p"))
# SM3-5 한도: V_read 전류와 같은 전압 스윕 점 전류의 상대 차. V_read는 스윕과 같은 반분 재시도로 같은 소자를 그 전압에 옮겨 풀므로
# 차는 Newton 수렴 오차 수준이어야 한다. 계획 단계 시제품 실측 상대 차는 0이었다.
VREAD_REL_LIMIT = 1e-9


def _run(example: Path, out: Path) -> tuple[int, Path]:
    code = cli.main(["run", str(example), "--out", str(out), "--threads", "1"])
    return code, out / load_structure(example).name


@pytest.fixture(scope="module")
def runs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, tuple[int, Path]]:
    """예제 이름 → (종료 코드, 실행 폴더)."""
    out = tmp_path_factory.mktemp("vread")
    return {example.stem: _run(example, out) for example in (VREAD, SWEEP, READ)}


def _read_entry(run_dir: Path) -> dict:
    (entry,) = (s for s in load_run(run_dir).meta["sweeps"] if s.get("read") is not None)
    return entry


def vread_vs_sweep(vread_run: Path, sweep_run: Path) -> list[tuple[float, float, float, float]]:
    """V_read마다 (V, V_read i_drain, 같은 전압 스윕 행 drain 전류, 상대 차)를 셀 at 차례로 돌려준다.

    스윕 행은 ``V_<셀>``가 그 전압(abs 1e-12, 스윕 전압은 12자리 반올림)인 유일한 행이다. 셀은 읽기 셀 하나다.
    """
    entry = _read_entry(vread_run)
    (result,) = entry["read"]["results"]
    sweep_meta = load_run(sweep_run)
    (sweep,) = sweep_meta.sweeps.values()
    drain = sweep_meta.device["roles"]["drain"]
    volts, currents = sweep.columns[f"V_{result['cell']}"].tolist(), sweep.columns[f"I_{drain}"].tolist()
    rows = []
    for at in result["at"]:
        v, i_read = at["bias"], at["i_drain"]
        (k,) = (k for k, u in enumerate(volts) if math.isclose(u, v, rel_tol=0, abs_tol=1e-12))
        rows.append((v, i_read, currents[k], abs(i_read - currents[k]) / abs(currents[k])))
    return rows


def _cell_vth(run_dir: Path) -> float:
    extract = json.loads((run_dir / "extract.json").read_text(encoding="utf-8"))
    (read,) = extract["reads"].values()
    (cell,) = read["cells"]
    return cell["vth"]["value"]


def _n_iv_rows(run_dir: Path) -> int:
    (sweep,) = load_run(run_dir).sweeps.values()
    return len(sweep.columns["point"])


def test_SM3_5_V_read_전류는_스윕_점_전류와_같다(runs):
    assert {name: code for name, (code, _) in runs.items()} == {name: EXIT_OK for name in runs}
    vread_run, sweep_run = runs[VREAD.stem][1], runs[SWEEP.stem][1]
    (result,) = _read_entry(vread_run)["read"]["results"]
    assert [a["status"] for a in result["at"]] == ["ok"] * len(load_structure(VREAD).solve[0].read.at)

    rows = vread_vs_sweep(vread_run, sweep_run)
    assert [v for v, *_ in rows] == load_structure(VREAD).solve[0].read.at
    assert all(rel <= VREAD_REL_LIMIT for *_, rel in rows), rows


def test_SM3_5_V_read는_셀_V_th와_iv_행을_바꾸지_않는다(runs):
    vread_run, read_run = runs[VREAD.stem][1], runs[READ.stem][1]
    assert _cell_vth(vread_run) == _cell_vth(read_run)
    assert _n_iv_rows(vread_run) == _n_iv_rows(read_run)
