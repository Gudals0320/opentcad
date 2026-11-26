"""report.html 시험. devsim 없이 돈다.

합성 실행은 test_verify_cards.py와 같은 방식이다: 참조 솔버로 기준 소자(examples/diode1d.yaml)를 풀어 RunWriter로 쓴
"가짜 primary"(solver를 devsim으로 표시, I_c = -I_a)에 run_reference·run_cards·write_verify를 돌린다.
글리프 경고(UserWarning)는 실패로 본다.
"""

import base64
import json
import re
import shutil
from pathlib import Path

import numpy as np
import pytest

from opentcad.physics.params import parse_overrides, resolve_material
from opentcad.refsolver import Device1D, Parameters, solve_equilibrium, solve_sweep
from opentcad.report import build_report
from opentcad.report.figures import FIGURES, FigureData
from opentcad.results import RunWriter, load_run
from opentcad.structure import load_structure, net_doping
from opentcad.verify import run_cards, run_reference, write_verify

pytestmark = pytest.mark.filterwarnings("error::UserWarning")

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "diode1d.yaml"
UNITS = {"length": "cm", "potential": "V", "concentration": "cm^-3",
         "edge_current_density": "A/cm^2", "terminal_current": "A/cm^2"}
DATA_URI = "data:image/svg+xml;base64,"


def _graded_nodes() -> np.ndarray:
    """간격이 0 -> 0.5 um에서 10 nm -> 1 nm, 0.5 -> 1 um에서 1 -> 10 nm로 선형 변하는 노드(접합 노드 정확히 0.5 um)."""

    def half(a: float, b: float, s_a: float, s_b: float) -> np.ndarray:
        xs = np.linspace(a, b, 200001)
        density = 1.0 / (s_a + (s_b - s_a) * (xs - a) / (b - a))
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (density[1:] + density[:-1]) * np.diff(xs))])
        out = np.interp(np.linspace(0.0, cum[-1], int(round(cum[-1])) + 1), cum, xs)
        out[0], out[-1] = a, b
        return out

    return np.concatenate([half(0.0, 0.5e-4, 1e-6, 1e-7), half(0.5e-4, 1e-4, 1e-7, 1e-6)[1:]])


def _make_primary(path: Path) -> None:
    structure = load_structure(EXAMPLE)
    x = _graded_nodes()
    donors, acceptors = net_doping(structure, "si", x)
    device = Device1D(x, donors - acceptors, Parameters(taun=1e-7, taup=1e-7), ("anode", "cathode"))  # 입력의 τ
    resolved = resolve_material("Si", parse_overrides(structure.physics.params)[0]["Si"])
    sweeps = []
    for step in structure.solve:
        sw = step.sweep
        n = int(round(abs(sw.stop - sw.start) / sw.step)) + 1
        sign = 1.0 if sw.stop > sw.start else -1.0
        sweeps.append({"name": step.name, "contact": sw.contact, "from": sw.start, "to": sw.stop, "step": sw.step,
                       "n_requested": n, "biases": [round(sw.start + k * sign * sw.step, 12) for k in range(n)]})
    writer = RunWriter(path, {
        "name": structure.name, "solver": "devsim", "role": "primary", "dimension": 1, "units": UNITS,
        "current_method": "contact_current", "temperature": structure.temperature,
        "precision": {"extended_solver": True, "extended_model": True, "extended_equation": True},
        "provenance": {"host": "test-host", "versions": {"opentcad": "0.0.0", "devsim": None, "python": "3"},
                       "engine": None},
        "parameters": {"Si": {name: p.as_dict() for name, p in resolved.items()}},
        "sweeps": [{k: v for k, v in s.items() if k != "biases"} for s in sweeps],
    })
    writer.write_input(EXAMPLE.read_text(encoding="utf-8"))
    n_nodes = len(x)
    h = np.diff(x)
    edges = np.stack([np.arange(n_nodes - 1), np.arange(1, n_nodes)], axis=1)
    writer.write_mesh(
        {"si": {"coords": x[:, None], "edges": edges, "elements": edges.copy(), "NodeVolume": device.node_volume,
                "EdgeCouple": 1.0 / h, "EdgeLength": h, "NetDoping": device.net_doping,
                "Donors": donors, "Acceptors": acceptors}},
        {"anode": {"si": np.array([0])}, "cathode": {"si": np.array([n_nodes - 1])}},
        region_materials={"si": "Si"}, contact_types={"anode": "ohmic", "cathode": "ohmic"})
    equilibrium = solve_equilibrium(device)
    writer.log_attempt(sweep="equilibrium", attempt=0, converged=True, iterations=equilibrium.iterations)
    for s in sweeps:
        for k, sol in enumerate(solve_sweep(device, s["contact"], s["biases"], equilibrium)):
            writer.add_point(s["name"], k, sol.bias, {"anode": sol.currents.anode, "cathode": sol.currents.cathode},
                             {"si": {"Potential": sol.psi, "Electrons": sol.n, "Holes": sol.p}})
            base = {"sweep": s["name"], "attempt": k + 1, "point": k, "contact": s["contact"], "bias": sol.bias[s["contact"]],
                    "step": s["step"]}
            writer.log_attempt(**base, converged=True, iterations=sol.iterations)
            writer.log_attempt(**base, region="si", equation="PotentialEquation", abs_error=1e-14,
                               rel_error=10.0 ** -(9 + k % 3))
        writer.finish_sweep(s["name"], "ok")
    writer.close("ok")


@pytest.fixture(scope="module")
def report_dir(tmp_path_factory) -> Path:
    path = tmp_path_factory.mktemp("report") / "run"
    _make_primary(path)
    run_reference(path)
    write_verify(path, run_cards(path))
    build_report(path)
    return path


@pytest.fixture(scope="module")
def html_text(report_dir) -> str:
    return (report_dir / "report.html").read_text(encoding="utf-8")


def _row(html: str, card_id: str) -> str:
    return re.search(rf'<tr id="card-{card_id}".*?</tr>', html, re.DOTALL).group(0)


def test_report_is_offline_and_static(html_text):
    assert "http://" not in html_text and "https://" not in html_text
    assert "<script" not in html_text and "<link" not in html_text
    assert not re.search(r'(?:src|href)\s*=\s*"(?!data:image/svg\+xml;base64,)', html_text)


def test_report_has_seven_inline_svg_images(html_text):
    assert html_text.count(DATA_URI) == 7
    images = re.findall(r"<img [^>]*>", html_text)
    assert len(images) == 7
    for tag in images:
        assert 'width="384"' in tag and 'height="288"' in tag and "alt=" in tag
    for payload in re.findall(r'src="data:image/svg\+xml;base64,([^"]+)"', html_text):
        svg = base64.b64decode(payload).decode("utf-8")
        assert svg.lstrip().startswith("<?xml") and "<svg" in svg


def test_report_has_all_cards_viewport_and_charset(html_text):
    for k in range(1, 9):
        assert f'id="card-S1-{k}"' in html_text
    assert '<meta name="viewport" content="width=device-width, initial-scale=1">' in html_text
    assert '<meta charset="utf-8">' in html_text
    assert "통과" in _row(html_text, "S1-3") and "실패" not in _row(html_text, "S1-3")
    assert re.search(r"S1-3.*?\d\.\d{3}e[+-]\d{2}", _row(html_text, "S1-3"), re.DOTALL)  # 유효숫자 4자리 지수 표기


def test_report_shows_sections_parameters_and_environment(html_text):
    for heading in ("검증 카드", "그림", "스윕 상태", "파라미터", "실행 환경"):
        assert f"<h2>{heading}</h2>" in html_text
    assert "<th scope=\"row\">Si</th><td>n_i</td>" in html_text  # 파라미터 표의 재료·이름 열
    assert "test-host" in html_text and "extended_solver: True" in html_text


def test_failed_not_applicable_and_escaped_card(report_dir, tmp_path):
    run_dir = tmp_path / "run"
    shutil.copytree(report_dir, run_dir)
    doc = json.loads((run_dir / "verify.json").read_text(encoding="utf-8"))
    cards = {c["id"]: c for c in doc["cards"]}
    cards["S1-3"]["passed"] = False
    cards["S1-3"]["details"]["reason"] = "<b>잡음</b>"
    cards["S1-7"]["passed"] = None
    (run_dir / "verify.json").write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
    html = build_report(run_dir).read_text(encoding="utf-8")
    assert "실패" in _row(html, "S1-3") and 'class="fail"' in _row(html, "S1-3")
    assert "&lt;b&gt;" in _row(html, "S1-3") and "<b>잡음" not in html
    assert "해당 없음" in _row(html, "S1-7")
    assert "통과" in _row(html, "S1-1")


def test_sweep_failure_reason_is_shown(report_dir, tmp_path):
    run_dir = tmp_path / "run"
    shutil.copytree(report_dir, run_dir)
    meta = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    meta["status"] = "failed"
    meta["sweeps"][0]["status"] = "failed"
    meta["sweeps"][0]["failure"] = {"target_bias": 0.9, "last_converged_bias": 0.8, "last_step": 1e-5,
                                    "attempts": 7, "reason": "min_step"}
    (run_dir / "run.json").write_text(json.dumps(meta, ensure_ascii=False), encoding="utf-8")
    html = build_report(run_dir).read_text(encoding="utf-8")
    assert "min_step" in html and "마지막 수렴 0.8 V" in html and "시도 7회" in html


def test_figures_are_byte_identical_for_the_same_input(report_dir):
    data = FigureData.from_run(load_run(report_dir))
    assert data.ref is not None and data.fine is not None and len(FIGURES) == 7
    for figure in FIGURES:
        first = figure(data)
        assert first == figure(data), figure.__name__
        assert first.startswith(b"<?xml") and b"<dc:date>" not in first  # 날짜 메타데이터 없음


def test_figures_render_without_reference_runs(report_dir):
    primary = load_run(report_dir)
    data = FigureData(primary, None, None)
    for figure in FIGURES:
        assert b"<svg" in figure(data), figure.__name__
