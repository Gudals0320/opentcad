"""스트링 생성기(opentcad.multicell.string, 노트 string.md 식 S1–S6). DEVSIM 없음.

기대값은 노트의 식과 입력에서 다시 계산한다. 여러 WL 스트링의 ``validate_structure``는 할 일 4가 본다.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
import yaml

from opentcad.multicell import string as s
from opentcad.physics.params import CONSTANTS, MATERIALS
from opentcad.structure import Structure, axis_nodes, load_structure, net_doping
from opentcad.structure.mesh import slivers, snap
from opentcad.verify.analytic import dvth_cylindrical

NM = 1e-7
EXAMPLES = Path(__file__).resolve().parent.parent / "examples" / "multicell"


def _y_nodes(t: s.CellTemplate, r: s.StringRule) -> tuple[Structure, np.ndarray]:
    # string_raw의 길이는 YAML에 찍히는 12자리 문자열 그대로다(YAML 왕복이 같은 값임은 test_yaml_round_trip).
    structure = Structure.model_validate(s.string_raw(t, r))
    return structure, axis_nodes(structure)["y"]


def _window(t: s.CellTemplate, r: s.StringRule, y: np.ndarray) -> np.ndarray:
    """선택 WL 아래끝 기준 오프셋(nm): [아래끝 − fine_w, 위끝 + fine_w]를 노드로 잡은 창 안의 노드."""
    a, b = s.z_layout(t, r)["wls"][r.selected]
    w, tol = t.z_mesh.fine_w, 1e-9 * NM
    lo, hi = snap((a - w) * NM, y, tol), snap((b + w) * NM, y, tol)
    return y[(y >= lo) & (y <= hi)] / NM - a


@pytest.mark.parametrize("end", [40.0, 100.0])
def test_ladder_mesh_mirror_slivers_local(end: float) -> None:
    """(a) 식 S2: y 노드 거울, 자투리 없음, 선택 WL 끝 ±fine_w 노드가 단일 셀과 같다."""
    single_t = s.CellTemplate(end_length=end)
    single = _window(single_t, s.StringRule(1, (0.0,), 0), _y_nodes(single_t, s.StringRule(1, (0.0,), 0))[1])
    for spacing in (1, 2.5, 7, 20, 30, 45.5, 60, 120, 240, 300):
        t = s.CellTemplate(spacing=spacing, end_length=end)
        for n in (1, 3, 5, 8):
            r = s.StringRule(n, (0.0,) * n, n // 2)
            structure, y = _y_nodes(t, r)
            total = y[-1]
            assert np.max(np.abs(y + y[::-1] - total)) <= 1e-12 * total, (spacing, n)
            assert slivers([(line.at, line.spacing) for line in structure.mesh.y], y) == [], (spacing, n)
            local = _window(t, r, y)
            assert local.shape == single.shape and np.max(np.abs(local - single)) <= 1e-9, (spacing, n)


@pytest.mark.parametrize(("junction", "mirrored"), [("sym", True), ("edge", False)])
def test_junction_doping_mirror(junction: str, mirrored: bool) -> None:
    """(b) 식 S3: 채널 가운데 r의 노드 순 도핑이 대칭 접합이면 거울 같고, edge면 다르다."""
    t = s.CellTemplate(junction=junction)
    structure, y = _y_nodes(t, s.StringRule(3, (0.0,) * 3, 1))
    ch = t.layer(t.channel)
    x = np.full_like(y, 0.5 * (ch.r_in + ch.r_out) * NM)
    donors, acceptors = net_doping(structure, ch.name, x, y)
    net = donors - acceptors
    assert bool(np.array_equal(net, net[::-1])) is mirrored


def test_decay_length() -> None:
    """(c) 식 S4: 두 배 격자와 1e-3 안, 균질 얇은 막(반경 ≫ d)은 2d/π와 1% 안."""
    lam = s.decay_length(s.MACARONI)
    assert abs(lam - s.decay_length(s.MACARONI, cells=2 * s.DECAY_CELLS)) <= 1e-3 * lam
    d, r0 = 10.0, 1e5
    film = s.CellTemplate(layers=(s.Layer("ch", "Si", 0.0, r0), s.Layer("ox", "SiO2", r0, r0 + d)))
    assert abs(s.decay_length(film) / (2 * d / math.pi) - 1) <= 0.01


@pytest.mark.parametrize(("charges", "selected"), [((-1e19, 0.0, 0.0), 1), ((0.0,) * 5, 0), ((-1e19,), 0)])
def test_vth_estimate_and_window(charges: tuple[float, ...], selected: int) -> None:
    """(d) 식 S5·S6을 식 조각(dvth_cylindrical, decay_length)으로 다시 계산한다."""
    t, r = s.MACARONI, s.StringRule(len(charges), charges, selected)
    eps = {m: MATERIALS[m]["eps_r"].default * CONSTANTS["eps_0"].value for m in ("SiO2", "Si3N4")}
    stack = [(layer.r_in * NM, layer.r_out * NM, eps[layer.material]) for layer in t.layers[2:]]
    own = dvth_cylindrical(charges[selected], 30 * NM, 36 * NM, stack, 44 * NM)
    neighbours = sum(1 for j in (selected - 1, selected + 1) if 0 <= j < len(charges))
    expected = t.vth0 + own - t.pass_coupling * neighbours * r.pass_bias * math.exp(-t.spacing / s.decay_length(t))
    assert s.vth_estimate(t, r) == pytest.approx(expected, rel=1e-12)
    start = round(expected - 0.3, 2)
    assert s.sweep_window(t, r) == (start, round(start + 0.6, 2), 0.01)


@pytest.mark.parametrize("example", ["cell-short-q0.yaml", "cell-short-qm1e19.yaml"])
def test_m1_reproduction(example: str) -> None:
    """(e) style m1·edge 접합 WL 하나가 M1 cell-short 예제와 같은 구조를 만든다."""
    ref = load_structure(EXAMPLES / example)
    sweep = ref.solve[0].sweep
    t = s.CellTemplate(end_length=40, junction="edge", z_mesh=s.ZMesh(style="m1"))
    r = s.StringRule(1, (ref.charges[0].conc,), 0, sweep=(sweep.start, sweep.stop, sweep.step), name=ref.name,
                     wl_names=("gate",))
    assert Structure.model_validate(s.string_raw(t, r)).model_dump() == ref.model_dump()


def test_yaml_round_trip() -> None:
    """(f) string_yaml을 읽으면 string_raw와 같다."""
    t, r = s.CellTemplate(spacing=45.5), s.StringRule(3, (-1e19, 0.0, -1e19), 1)
    assert yaml.safe_load(s.string_yaml(t, r)) == s.string_raw(t, r)


@pytest.mark.parametrize(
    ("template", "rule"),
    [
        (s.CellTemplate(spacing=30.25), s.StringRule(3, (0.0,) * 3, 1)),
        (s.CellTemplate(z_mesh=s.ZMesh(style="m1")), s.StringRule(3, (0.0,) * 3, 1)),
    ],
)
def test_rejects_bad_input(template: s.CellTemplate, rule: s.StringRule) -> None:
    """(g) fine_p 정수배가 아닌 간격, m1에 WL 셋은 ValueError."""
    with pytest.raises(ValueError):
        s.string_raw(template, rule)


@pytest.mark.parametrize(
    ("rule", "message"),
    [
        (s.StringRule(3, (0.0,) * 3, 0, read=(0, 3)), "서로 다른 WL 번호"),
        (s.StringRule(3, (0.0,) * 3, 0, read=(0, 0)), "서로 다른 WL 번호"),
        (s.StringRule(3, (0.0,) * 3, 0, read=()), "서로 다른 WL 번호"),
        (s.StringRule(3, (0.0,) * 3, 1, read=(0, 1)), "selected는 read\\[0\\]"),
        (s.StringRule(3, (0.0,) * 3, 0, read=(0,), sweep=(0.0, 0.6, 0.01)), "sweep"),
    ],
)
def test_rejects_bad_read(rule: s.StringRule, message: str) -> None:
    """(i) 식 S9 읽기 규칙: 범위 밖·겹침·빈 read, selected ≠ read[0], sweep과 함께는 ValueError."""
    with pytest.raises(ValueError, match=message):
        s.string_raw(s.MACARONI, rule)


@pytest.mark.parametrize("interference", [None, {"pairs": [["a", "b"]]}])
def test_write_string_batch(tmp_path: Path, interference: dict | None) -> None:
    """(h) 자식 파일과 목록 파일을 쓰고 목록 키가 기대와 같다."""
    rules = [s.StringRule(3, (0.0, -1e19, 0.0), 1), s.StringRule(3, (-1e19, -1e19, 0.0), 1)]
    path = s.write_string_batch(tmp_path, s.MACARONI, rules, name="pair", interference=interference)
    batch = yaml.safe_load(path.read_text(encoding="utf-8"))
    expected = {"batch_version", "name", "children"} | ({"interference"} if interference else set())
    assert path == tmp_path / "pair.yaml" and set(batch) == expected
    assert batch["children"] == ["string3-s30-c1-epe.yaml", "string3-s30-c1-ppe.yaml"]
    assert all((tmp_path / child).is_file() for child in batch["children"])
    assert batch.get("interference") == interference


@pytest.mark.parametrize("at", [(0.69, 0.59), (0.5, 0.5), ()])
def test_read_at_must_ascend(at: tuple[float, ...]) -> None:
    """식 S11: at은 엄격히 오름차순(빈 목록 포함해 어기면 ValueError)."""
    rule = s.StringRule(3, (0.0, -1e19, 0.0), 1, read=(1,), at=at)
    with pytest.raises(ValueError, match="오름차순"):
        s.string_raw(s.MACARONI, rule)


def test_at_only_on_read_rule() -> None:
    rule = s.StringRule(3, (0.0, -1e19, 0.0), 1, at=(0.5, 0.6))
    with pytest.raises(ValueError, match="read 규칙"):
        s.string_raw(s.MACARONI, rule)


def test_read_at_name_and_solve() -> None:
    rule = s.StringRule(3, (0.0, -1e19, 0.0), 1, read=(1,), at=(0.5, 0.6))
    assert s.rule_name(s.MACARONI, rule) == "string3-s30-vread-epe"
    assert s.string_raw(s.MACARONI, rule)["solve"][0]["read"]["at"] == ["0.5 V", "0.6 V"]
