"""원통 수직 gate 셀 실행의 run.json·점 번호(멀티셀 M1 할 일 5, format.md "device"·"단자 전류 단위"·"점 번호와 고정 바이어스").

tiny-cyl-qm1e19(원통, 수직 gate, body 없음, 질화막 고정 전하, gate from ≠ 0) 실행 하나를 세션 fixture로 공유한다.
기본 묶음 예산(할 일 13a)으로 gate 스윕만 50 mV인 시험 전용 사본 tiny-cyl-qm1e19-50mv.yaml을 돈다.
(a) 단위 A·coordinates·W = 2π·r·geometry_check, (b) H-10b 재조립 시작의 점 번호(점 0 = 0 V, 점 1 = from)와 V_th,
(c) 수직 gate 셀 body null과 스택 직렬 C_ox, (d) 카드 단계가 x_j 없는 소자에서 예외 없이 해석식 카드를 해당 없음으로 둔다.
기대값은 구조 파일과 run.json parameters에서 format.md의 식으로 다시 계산한다.
"""

from __future__ import annotations

import math
from pathlib import Path

import pytest
from _shared import shared_dir

from opentcad.physics.params import CONSTANTS
from opentcad.results import load_run
from opentcad.results.extraction import load_extraction, write_extraction
from opentcad.run.runner import run_structure
from opentcad.structure import load_structure
from opentcad.verify.cards_mosfet import run_cards_mosfet

QM1E19 = Path(__file__).resolve().parent / "data" / "multicell" / "tiny-cyl-qm1e19-50mv.yaml"

pytestmark = pytest.mark.slow  # 예산(head 결정 C, 2026-12-04)


@pytest.fixture(scope="session")
def cyl_run(tmp_path_factory: pytest.TempPathFactory, worker_id: str) -> Path:
    def build(out: Path) -> None:
        run_dir = out / "tiny-cyl-qm1e19"
        run_structure(load_structure(QM1E19), run_dir, source_text=QM1E19.read_text(encoding="utf-8"), threads=1)
        write_extraction(run_dir)

    return shared_dir(tmp_path_factory, worker_id, "tiny-cyl-qm1e19", build) / "tiny-cyl-qm1e19"


def _semiconductor(structure):
    return next(r for r in structure.regions if r.material == "Si")


def test_원통_단위_A와_W_eff_geometry_check(cyl_run):
    run = load_run(cyl_run)
    structure = load_structure(QM1E19)
    assert run.meta["status"] == "ok"
    assert run.meta["units"]["terminal_current"] == "A"
    assert run.device["coordinates"] == "cylindrical"
    assert abs(run.device["W"] / (2 * math.pi * _semiconductor(structure).x[1]) - 1) <= 1e-12
    assert run.meta["geometry_check"]["max_rel"] <= 1e-12


def test_gate_from_재조립_시작의_점_번호와_vth(cyl_run):
    run = load_run(cyl_run)
    entry = load_structure(QM1E19).solve[0]
    columns = run.sweeps[entry.name].columns
    rows = {int(p): i for i, p in enumerate(columns["point"])}
    gate = f"V_{entry.sweep.contact}"
    assert columns[gate][rows[0]] == 0.0
    assert columns[gate][rows[1]] == entry.sweep.start
    decl = next(s for s in run.meta["sweeps"] if s["name"] == entry.name)
    assert decl["status"] == "ok" and decl["n_converged"] == decl["n_requested"]
    vth = load_extraction(cyl_run)["sweeps"][entry.name]["vth"]
    assert isinstance(vth["value"], float)


def test_수직_gate_셀_body_null과_스택_직렬_C_ox(cyl_run):
    run = load_run(cyl_run)
    structure = load_structure(QM1E19)
    gate = next(c for c in structure.contacts if c.name == structure.device.gate)
    radius = _semiconductor(structure).x[1]
    z_mid = 0.5 * (gate.y[0] + gate.y[1])
    stack = sorted(
        (r for r in structure.regions if r.x[0] >= radius and r.x[1] <= gate.x and r.y[0] <= z_mid <= r.y[1]),
        key=lambda r: r.x[0],
    )
    eps_0 = CONSTANTS["eps_0"].value
    # 원통 직렬 용량/넓이(채널 표면 r_s 기준): 1/(r_s Σ_k ln(r_{k+1}/r_k)/ε_k)
    series = sum(math.log(r.x[1] / r.x[0]) / (run.meta["parameters"][r.material]["eps_r"]["value"] * eps_0) for r in stack)
    assert stack[0].x[0] == radius and stack[-1].x[1] == gate.x
    assert run.device["roles"]["body"] is None
    assert abs(run.device["C_ox"] * radius * series - 1) <= 1e-12


def test_카드_단계가_x_j_없는_수직_셀에서_해석식_카드를_해당_없음으로(cyl_run):
    cards = {card.id: card for card in run_cards_mosfet(cyl_run)}
    for card_id in ("S3-1", "S3-2", "S3-6", "S3-7"):
        assert cards[card_id].passed is None
        assert "x_j 없음(수직 gate 셀)" in cards[card_id].details["reason"]
