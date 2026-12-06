"""멀티셀 M5 판정(계획 mc-m5 할 일 11): FN 동작 시퀀스 예제 둘에서 SM5-1·SM5-2a·SM5-2b·SM5-3을 본다.

- fn-cell-long(긴 게이트 L 0.5 µm, 읽기 - program 18 V 1e-4 s - 읽기): SM5-1·SM5-2a·SM5-2b·SM5-3 통과.
- fn-cell-short(현실 셀 WL 30 nm, S-1 ops): SM5-2a·SM5-2b 통과, SM5-1·SM5-3은 Q1 위반이라 해당 없음.
- 둘 다: 종료 코드 0, 실행·시퀀스 항목 ok, 체크포인트 읽기 전부 ok.

모듈 fixture가 세션에서 한 번(tests/_shared.py ``shared_dir``) ``sim run fn-cell-long.yaml``과 ``sim run fn-cell-short.yaml``을
하위 프로세스 둘로 동시에(ThreadPoolExecutor(2), MKL 1) 띄운다(계획 S-6, 배치는 쓰지 않는다). 종료 코드·출력 꼬리·벽시계는
``sm5-proc.json``에 남긴다(tests/multicell/conftest.py 꼴). 카드 값은 verify.json에서 읽고 같은 폴더에 ``run_cards``를 다시
불러 얻은 값과 견준다. 허용치는 ``CARDS_SM5``에서 읽는다.

실측(2026-12, 두 셀 동시): ``uv run pytest -m slow -n 0 tests/multicell/test_sm5.py`` 한 번 1005.3 s(하위 프로세스 벽시계
fn-cell-long 902.0 s, fn-cell-short 1003.8 s), 프로세스 트리 최대 PeakPagedMemorySize64 2.05 GiB.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest
from _shared import shared_dir

from opentcad.pipeline import EXIT_OK
from opentcad.verify.cards import run_cards
from opentcad.verify.cards_sequence import CARDS_SM5

pytestmark = pytest.mark.slow

REPO = Path(__file__).resolve().parents[2]
EXAMPLES = REPO / "examples" / "multicell"
CELLS = ("fn-cell-long", "fn-cell-short")
# 하위 프로세스 하나의 한도(s). 처음 3600 s로 두고 한 번 돌린 실측 벽시계 최대(fn-cell-short 1003.8 s) × 1.5의 올림으로 바꿨다.
SIM_TIMEOUT_S = 1506
PROC_FILE = "sm5-proc.json"
JUDGED_LONG = ("SM5-1", "SM5-2a", "SM5-2b", "SM5-3")
JUDGED_SHORT = ("SM5-2a", "SM5-2b")


def _sim_run(stem: str, out: Path) -> dict:
    cmd = [sys.executable, "-m", "opentcad.cli", "run", str(EXAMPLES / f"{stem}.yaml"), "--out", str(out)]
    start = time.monotonic()
    proc = subprocess.run(
        cmd, cwd=REPO, env={**os.environ, "MKL_NUM_THREADS": "1", "PYTHONIOENCODING": "utf-8"},
        stdin=subprocess.DEVNULL, capture_output=True, encoding="utf-8", timeout=SIM_TIMEOUT_S,
    )
    return {"returncode": proc.returncode, "wall_s": round(time.monotonic() - start, 1),
            "stdout": proc.stdout[-3000:], "stderr": proc.stderr[-3000:]}


def _build(out: Path) -> None:
    with ThreadPoolExecutor(2) as pool:
        futures = {stem: pool.submit(_sim_run, stem, out) for stem in CELLS}
        record = {stem: future.result() for stem, future in futures.items()}
    (out / PROC_FILE).write_text(json.dumps(record, ensure_ascii=False, indent=1), encoding="utf-8")


@pytest.fixture(scope="module")
def fn_cells(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> tuple[Path, dict]:
    """(sim run 출력 폴더, sm5-proc.json 내용). 셀마다 ``<폴더>/<stem>/``에 결과가 있다."""
    out = shared_dir(tmp_path_factory, worker_id, "multicell-fn-cells", _build)
    return out, json.loads((out / PROC_FILE).read_text(encoding="utf-8"))


def _json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _cards(run_dir: Path) -> dict[str, dict]:
    return {card["id"]: card for card in _json(run_dir / "verify.json")["cards"]}


@pytest.mark.parametrize("stem", CELLS)
def test_실행이_ok이고_체크포인트_읽기가_모두_ok다(fn_cells, stem):
    out, proc = fn_cells
    record = proc[stem]
    output = record["stdout"] + record["stderr"]
    meta = _json(out / stem / "run.json")
    (entry,) = meta["sweeps"]
    assert meta["status"] == "ok" and entry["status"] == "ok", (entry.get("failure"), output)
    checkpoints = entry["sequence"]["checkpoints"]
    reads = sum(op["op"] == "read" for op in entry["sequence"]["ops"])
    assert len(checkpoints) >= reads > 0, checkpoints
    assert all(c["result"]["status"] == "ok" for c in checkpoints), [(c["index"], c["result"]["status"]) for c in checkpoints]
    assert record["returncode"] == EXIT_OK, output


@pytest.mark.parametrize(("stem", "judged"), [("fn-cell-long", JUDGED_LONG), ("fn-cell-short", JUDGED_SHORT)])
def test_판정_카드가_통과하고_run_cards를_다시_불러도_같다(fn_cells, stem, judged):
    out, _ = fn_cells
    run_dir = out / stem
    cards = _cards(run_dir)
    again = {card.id: card for card in run_cards(run_dir)}
    for card_id in judged:
        card = cards[card_id]
        assert card["passed"] is True and card["limit"] == CARDS_SM5[card_id][1], card
        assert card["value"] <= CARDS_SM5[card_id][1], card
        assert again[card_id].passed is True and again[card_id].value == pytest.approx(card["value"], rel=1e-12), card_id


def test_현실_셀은_SM5_1과_SM5_3이_Q1로_해당_없음이다(fn_cells):
    out, _ = fn_cells
    cards = _cards(out / "fn-cell-short")
    for card_id in ("SM5-1", "SM5-3"):
        card = cards[card_id]
        assert card["passed"] is None and card["value"] is None, card
        assert "Q1" in card["details"]["reason"], card
