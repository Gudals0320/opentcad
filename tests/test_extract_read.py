"""읽기 실행의 결과 소비(멀티셀 M3 할 일 4, format.md "셀 읽기(read)"·"extract.json"). DEVSIM 없음.

할 일 3의 합성 읽기 실행 폴더(``test_runner_read.write_read_run``)에 runner와 같은 run.json ``device``·``structure``를 채워
extract.json ``reads``(셀 V_th·실패 셀 error), 단일 실행 카드(S3-3·S3-4 판정, 나머지 해당 없음), report.html의 셀 읽기 표,
실패 문구 ``read(<셀>)``를 본다. 스윕만 있는 실행의 extract.json에는 ``reads`` 키가 없다.
"""

from __future__ import annotations

import json
import re
import warnings
from pathlib import Path

import numpy as np
import pytest
import test_runner_read
from test_runner_read import AT, N_NODES, READ3, _writer, read3_at, synthetic_current, synthetic_points, write_read_run

from opentcad import pipeline
from opentcad.report import build_report
from opentcad.results import load_run
from opentcad.results.extraction import extract_run, threshold_voltage, write_extraction
from opentcad.run import runner
from opentcad.structure import load_structure
from opentcad.verify import run_cards, write_verify

JUDGED = ("S3-3", "S3-4")
# 리포트 단면 맵이 그릴 수 있는 삼각형 영역(직사각형 네 꼭짓점 + 가운데 점 = N_NODES 노드)
TRIANGLES = np.array([[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]])
EDGES = np.array([[0, 1], [1, 2], [2, 3], [3, 0], [0, 4], [1, 4], [2, 4], [3, 4]])


def _triangle_region() -> dict[str, np.ndarray]:
    """READ3 구조 영역 전체(r·z 범위)를 덮는 직사각형. 실제 메쉬처럼 WL 전극 구간이 메쉬 안에 있어야 단면 맵의 WL 선분이
    축 밖으로 뻗지 않는다(축 밖 선분은 constrained layout의 축을 0 크기로 무너뜨린다)."""
    regions = [r for r in load_structure(READ3).regions if r.x is not None and r.y is not None]
    x0, x1 = min(r.x[0] for r in regions), max(r.x[1] for r in regions)
    y0, y1 = min(r.y[0] for r in regions), max(r.y[1] for r in regions)
    coords = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1], [(x0 + x1) / 2, (y0 + y1) / 2]])
    return {
        "coords": coords,
        "edges": EDGES,
        "elements": TRIANGLES,
        "NodeVolume": np.full(N_NODES, 1e-18),
        "EdgeCouple": np.ones(len(EDGES)),
        "EdgeLength": np.linalg.norm(coords[EDGES[:, 1]] - coords[EDGES[:, 0]], axis=1),
        "NetDoping": np.zeros(N_NODES),
        "Donors": np.zeros(N_NODES),
        "Acceptors": np.zeros(N_NODES),
    }


def _fill_run_meta(run_dir: Path, structure) -> None:
    """합성 run.json에 runner가 쓰는 device·structure를 넣는다(카드 전제 P7·리포트가 읽는다)."""
    run = runner._Run(None, structure, Path("."), "", mesh="base", role="primary", parallel={})
    path = run_dir / "run.json"
    meta = json.loads(path.read_text(encoding="utf-8"))
    meta["device"] = run._device_meta()
    meta["structure"] = structure.model_dump(mode="json", by_alias=True)
    path.write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")


def _make_run(run_dir: Path, structure, failed: str) -> list[dict]:
    """가운데 셀(`failed`)이 재시작 실패인 합성 읽기 실행 폴더를 쓰고 셀 결과를 돌려준다. extract·verify·report까지 쓴다."""
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(test_runner_read, "_region", _triangle_region)
        results = write_read_run(run_dir, structure, failed=frozenset({failed}))
    _fill_run_meta(run_dir, structure)
    write_extraction(run_dir)
    write_verify(run_dir, run_cards(run_dir))
    build_report(run_dir)
    return results


@pytest.fixture(scope="module")
def read_run(tmp_path_factory) -> tuple[Path, list[dict], str]:
    """셀 셋 중 가운데 셀이 재시작 실패인 읽기 실행 폴더와 셀 결과, 실패 셀 이름."""
    structure = load_structure(READ3)
    failed = structure.solve[0].read.cells[1]
    run_dir = tmp_path_factory.mktemp("read") / "run"
    return run_dir, _make_run(run_dir, structure, failed), failed


@pytest.fixture(scope="module")
def read_at_run(tmp_path_factory) -> tuple[Path, list[dict], str, str]:
    """V_read 목록(`read.at`)이 있는 읽기 실행. 가운데 셀은 재시작 실패(at 전부 skipped), 첫 셀의 둘째 V_read는 max_retries로 바꾼
    사본(스윕 failure도 같은 꼴)이다. extract·verify·report까지 다시 쓴다. (실행 폴더, 셀 결과, 재시작 실패 셀, at 실패 셀)."""
    structure = read3_at()
    first, failed = structure.solve[0].read.cells[:2]
    run_dir = tmp_path_factory.mktemp("read-at") / "run"
    _make_run(run_dir, structure, failed)
    path = run_dir / "run.json"
    meta = json.loads(path.read_text(encoding="utf-8"))
    sweep = meta["sweeps"][0]
    entry = next(r for r in sweep["read"]["results"] if r["cell"] == first)["at"][1]
    entry |= {"status": "max_retries", "i_drain": None, "failure": {"reason": "max_retries", "last_converged_bias": 0.0}}
    sweep["failure"]["details"]["at"] = [{"cell": first, "bias": entry["bias"]}]
    path.write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    write_extraction(run_dir)
    write_verify(run_dir, run_cards(run_dir))
    build_report(run_dir)
    return run_dir, sweep["read"]["results"], failed, first


def _extract(run_dir: Path) -> dict:
    return json.loads((run_dir / "extract.json").read_text(encoding="utf-8"))


def test_셀_V_th는_평가점을_셀_전압_순으로_정렬한_threshold_voltage다(read_run):
    run_dir, results, failed = read_run
    entry = load_structure(READ3).solve[0]
    doc = _extract(run_dir)

    assert (doc["sweeps"], doc["linear_sweep"]) == ({}, None)
    read = doc["reads"][entry.name]
    assert read["v_d"] == entry.bias[load_run(run_dir).device["roles"]["drain"]]
    assert [c["cell"] for c in read["cells"]] == entry.read.cells
    for cell, result, start in zip(read["cells"], results, entry.read.start, strict=True):
        assert cell["i_crit"] == result["i_crit"]
        if cell["cell"] == failed:
            assert cell["points"] == []
            assert cell["vth"] == {"error": f"{result['status']}: {result['failure']['reason']}"}
            continue
        # 기대값은 입력(합성 곡선의 평가점)에서: 셀 전압 오름차순으로 정렬한 행의 정전류법
        evaluated = sorted(synthetic_points(start, result["i_crit"]).points)
        v, i_d = np.array([p[0] for p in evaluated]), np.array([p[1] for p in evaluated])
        value, (k0, k1) = threshold_voltage(v, i_d, result["i_crit"])
        first, last = result["points"]
        assert cell["points"] == list(range(first, last + 1))
        assert cell["vth"]["value"] == value
        # 점 번호를 iv point로 되돌린 두 점이 그 전압을 가리킨다
        columns = load_run(run_dir).sweeps[entry.name].columns
        rows = [int(np.flatnonzero(columns["point"] == p)[0]) for p in cell["vth"]["points"]]
        assert columns[f"V_{cell['cell']}"][rows].tolist() == [v[k0], v[k1]]


def test_스윕_실행의_extract에는_reads_키가_없다(tmp_path):
    structure = load_structure(READ3)
    gate = structure.device.gate
    declaration = {"name": "idvg", "contact": gate, "from": 0.0, "to": 0.1, "step": 0.1, "n_requested": 2}
    writer = _writer(tmp_path / "run", structure, [declaration])
    writer.finish_sweep("idvg", "ok")
    writer.close("ok")
    _fill_run_meta(tmp_path / "run", structure)

    doc = extract_run(load_run(tmp_path / "run"))

    assert "reads" not in doc
    assert list(doc["sweeps"]) == ["idvg"]


def test_읽기_실행_카드는_S3_3과_S3_4만_판정하고_S3_4가_셀_V_th_점을_본다(read_run):
    run_dir, _, _ = read_run
    name = load_structure(READ3).solve[0].name
    cards = {c["id"]: c for c in json.loads((run_dir / "verify.json").read_text(encoding="utf-8"))["cards"]}
    used = [p for cell in _extract(run_dir)["reads"][name]["cells"] if "error" not in cell["vth"] for p in cell["vth"]["points"]]

    assert {key: cards[key]["passed"] for key in JUDGED} == {"S3-3": True, "S3-4": True}
    assert all(card["passed"] is None for key, card in cards.items() if key not in JUDGED)
    assert sorted(cards["S3-4"]["details"]["per_point"]) == sorted(f"{name}#{p}" for p in used)


def test_리포트에_셀_읽기_표가_셀마다_한_행이다(read_run):
    run_dir, results, failed = read_run
    html = (run_dir / "report.html").read_text(encoding="utf-8")

    section = re.search(r'<section id="reads">(.*?)</section>', html, re.S)
    assert section is not None
    body = re.search(r"<tbody>(.*?)</tbody>", section.group(1), re.S).group(1)
    assert body.count("<tr") == len(results)
    assert body.count('class="fail"') == 1 and failed in body
    assert 'alt="|I_d|–V_g 로그 그래프"' not in html  # 곡선 그림 대신 한 줄


def test_합성_읽기_실행_리포트는_경고_없이_그려진다(read_run):
    run_dir, _, _ = read_run

    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)  # 축이 0 크기로 무너지면 matplotlib이 UserWarning을 낸다
        build_report(run_dir)


def test_읽기_실패_문구는_실패_셀을_적는다(read_run):
    run_dir, _, failed = read_run
    (sweep,) = load_run(run_dir).meta["sweeps"]

    assert pipeline.failure_reason(sweep) == f"{runner.READ}({failed})"


def _header_count(run_dir: Path) -> int:
    html = (run_dir / "report.html").read_text(encoding="utf-8")
    section = re.search(r'<section id="reads">(.*?)</section>', html, re.S).group(1)
    return re.search(r"<thead>(.*?)</thead>", section, re.S).group(1).count("<th>")


def test_at가_있는_셀_읽기는_extract에_V_read_전류와_까닭을_적는다(read_at_run):
    run_dir, results, failed, first = read_at_run
    entry = read3_at().solve[0]
    cells = _extract(run_dir)["reads"][entry.name]["cells"]
    by_cell = {c["cell"]: c for c in cells}
    start = dict(zip(entry.read.cells, entry.read.start, strict=True))

    current = synthetic_current(start[first], next(r["i_crit"] for r in results if r["cell"] == first))
    assert by_cell[first]["at"][0] == {"bias": entry.read.at[0], "i_drain": current(entry.read.at[0])}
    assert by_cell[first]["at"][1] == {"bias": entry.read.at[1], "error": "max_retries"}
    assert by_cell[failed]["at"] == [{"bias": v, "error": "skipped"} for v in entry.read.at]
    assert all(len(c["at"]) == len(entry.read.at) for c in cells)


def test_at가_없는_실행의_extract_셀에는_at_키가_없다(read_run):
    run_dir, _, _ = read_run

    assert all("at" not in c for read in _extract(run_dir)["reads"].values() for c in read["cells"])


def test_리포트_셀_읽기_표는_V_read마다_칸_하나를_더하고_까닭을_적는다(read_run, read_at_run):
    plain_dir, _, _ = read_run
    at_dir, _, _, first = read_at_run
    html = (at_dir / "report.html").read_text(encoding="utf-8")

    assert _header_count(at_dir) == _header_count(plain_dir) + len(AT)
    for v in read3_at().solve[0].read.at:
        assert f"I_d @ {v:g} V" in html
    row = re.search(rf'<tr[^>]*><th scope="row">{first}.*?</tr>', html, re.S).group(0)
    assert "max_retries" in row and row.count('<td class="num">') == 3 + len(AT)


def test_읽기_실패_문구는_닿지_못한_V_read를_셀과_함께_적는다(read_at_run):
    run_dir, _, failed, first = read_at_run
    (sweep,) = load_run(run_dir).meta["sweeps"]
    bias = read3_at().solve[0].read.at[1]

    assert pipeline.failure_reason(sweep) == f"{runner.READ}({failed}, {first}@{bias:g} V)"
