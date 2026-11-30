"""폭 비교 카드 S5-1…S5-4(docs/testing.md 5단계) 시험. devsim 불필요.

합성 배치 폴더: 3D 자식 `d3`(텐서 격자 칸마다 사면체 6개, 필드는 점 0·k*·마지막 점)과 2D 자식 `d2`를 RunWriter로 쓰고,
batch.json·batch-extract.json(kind width_compare)·3D 자식 verify.json·extract.json은 손으로 쓴다.
전류(2D, A/cm): 점 0은 열평형(drain·source ±floor), 점 k ≥ 1은 V_g = 0.1(k − 1) V, I_d = I0 · 10^(k−1),
I_body = −0.1 I_d, I_source = −(I_d + I_body). 3D 전류는 그 W배(곱할 점별 배수를 줄 수 있다).
필드: s = (z/W)(1 + x/x_max)(1 + y/y_max), ψ = 0.1 y/y_max + DPSI · s, n = N0 (1 + DN · s) → 열마다 z 변화의 최댓값은
(x_max, y_max) 열 하나에서 Δψ = 4·DPSI, Δn/max n = 4·DN/(1 + 4·DN). 마지막 저장 점은 DPSI를 3배로 써서 k*와 구별한다.
"""

import itertools
import json
from pathlib import Path

import numpy as np
import pytest

from opentcad.results import RunWriter, write_batch_meta
from opentcad.verify import run_cards_width, write_verify_width
from opentcad.verify.cards_mosfet import CARDS_S3
from opentcad.verify.cards_width import S5_1_LIMIT, S5_2_SS_LIMIT, S5_2_VTH_LIMIT

UM = 1e-4
WIDTH = 0.5e-4  # cm
LENGTH = 1.0e-4
XS = np.array([0.0, 1.0, 2.0]) * UM
YS = np.array([0.0, 0.5]) * UM
ZS = np.linspace(0.0, WIDTH, 4)
GRID = np.round(np.arange(11) * 0.1, 12)  # V_g
N_REQUESTED = len(GRID) + 1  # 점 0(열평형) + 게이트 격자
I0 = 1e-12
BODY_FRACTION = 0.1
K_STAR = 4
FIELD_POINTS = (0, K_STAR, N_REQUESTED - 1)
DPSI = 0.02
DN = 0.05
N0 = 1e10
CONTACTS = ("gate", "source", "drain", "body")
CONTACT_TYPES = {"gate": "oxide", "source": "ohmic", "drain": "ohmic", "body": "ohmic"}
FACTOR = {"drain": 1.0, "source": 1.0 - BODY_FRACTION, "body": BODY_FRACTION}  # |I_c| / I_d


def _drain(k: int) -> float:
    return I0 * 10.0 ** (k - 1)


def _currents(k: int, floor: float, body_fraction: float = BODY_FRACTION) -> dict[str, float]:
    if k == 0:
        return {"gate": 0.0, "source": -floor, "drain": floor, "body": 0.0}
    i_d = _drain(k)
    body = -body_fraction * i_d
    return {"gate": 0.0, "source": -(i_d + body), "drain": i_d, "body": body}


def _kuhn(xs, ys, zs) -> dict[str, np.ndarray]:
    """텐서 격자 칸마다 사면체 6개(꼭짓점 (0,0,0)에서 (1,1,1)로 축을 하나씩 더해 가는 길)."""
    nx, ny, nz = len(xs), len(ys), len(zs)
    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
    coords = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)
    index = np.arange(nx * ny * nz).reshape(nx, ny, nz)
    tets = []
    for i, j, k in itertools.product(range(nx - 1), range(ny - 1), range(nz - 1)):
        for order in itertools.permutations(range(3)):
            corner = [i, j, k]
            path = [index[tuple(corner)]]
            for axis in order:
                corner[axis] += 1
                path.append(index[tuple(corner)])
            tets.append(path)
    elements = np.array(tets)
    pairs = np.concatenate([elements[:, [a, b]] for a, b in itertools.combinations(range(4), 2)])
    edges = np.unique(np.sort(pairs, axis=1), axis=0)
    n, e = len(coords), len(edges)
    return {"coords": coords, "edges": edges, "elements": elements, "NodeVolume": np.ones(n), "EdgeCouple": np.ones(e),
            "EdgeLength": np.ones(e), "NetDoping": np.full(n, -1e17), "Donors": np.zeros(n), "Acceptors": np.full(n, 1e17)}


def _triangle() -> dict[str, np.ndarray]:
    return {"coords": np.array([[0.0, 0.0], [1e-6, 0.0], [0.0, 1e-6]]), "edges": np.array([[0, 1], [1, 2], [0, 2]]),
            "elements": np.array([[0, 1, 2]]), "NodeVolume": np.ones(3), "EdgeCouple": np.ones(3), "EdgeLength": np.ones(3),
            "NetDoping": np.zeros(3), "Donors": np.zeros(3), "Acceptors": np.zeros(3)}


def _fields(coords: np.ndarray, dpsi: float) -> dict[str, dict[str, np.ndarray]]:
    x, y, z = coords.T
    shape = (z / WIDTH) * (1.0 + x / XS[-1]) * (1.0 + y / YS[-1])
    return {"si": {"Potential": 0.1 * y / YS[-1] + dpsi * shape, "Electrons": N0 * (1.0 + DN * shape)}}


def _write_child(path: Path, dimension: int, *, floor: float, scale: float, factors: dict[int, float],
                 body_fraction: float = BODY_FRACTION) -> Path:
    decl = {"name": "idvg", "contact": "gate", "from": 0.0, "to": float(GRID[-1]), "step": 0.1, "bias": {"drain": 0.05},
            "segments": None, "n_requested": N_REQUESTED}
    meta = {
        "name": path.name, "solver": "devsim", "role": "primary", "dimension": dimension,
        "device": {"kind": "mosfet", "channel": "n", "roles": {c: c for c in CONTACTS}, "L": LENGTH,
                   "W": WIDTH if dimension == 3 else 1.0, "semiconductor_region": "si"},
        "units": {"length": "cm", "potential": "V", "concentration": "cm^-3", "edge_current_density": "A/cm^2",
                  "terminal_current": "A" if dimension == 3 else "A/cm"},
        "current_method": "contact_current", "temperature": 300.0, "sweeps": [decl],
    }
    writer = RunWriter(path, meta)
    region = _kuhn(XS, YS, ZS) if dimension == 3 else _triangle()
    writer.write_mesh({"si": region}, {c: {"si": np.array([j])} for j, c in enumerate(CONTACTS)},
                      region_materials={"si": "Si"}, contact_types=CONTACT_TYPES)
    for k in range(N_REQUESTED):
        bias = {"gate": 0.0 if k == 0 else float(GRID[k - 1]), "source": 0.0, "drain": 0.0 if k == 0 else 0.05, "body": 0.0}
        total = {c: scale * factors.get(k, 1.0) * i for c, i in _currents(k, floor, body_fraction).items()}
        fields = {}
        if dimension == 3 and k in FIELD_POINTS:
            fields = _fields(region["coords"], DPSI if k != FIELD_POINTS[-1] else 3.0 * DPSI)
        writer.add_point("idvg", k, bias, {c: (i, 0.0, i) for c, i in total.items()}, fields)
    writer.finish_sweep("idvg", "ok")
    writer.close("ok")
    return path


def _child_verify(s3_3_passed: bool) -> dict:
    limit_3 = 1e-3 * 1e-10 / LENGTH * WIDTH  # S3-3 허용치 = 1e-3 × I_min, I_min = 1e-10/L × W
    cards = [
        {"id": "S3-3", "title": "열평형 전류", "passed": s3_3_passed, "value": (0.1 if s3_3_passed else 2.0) * limit_3,
         "limit": limit_3, "unit": "A", "details": {}, "severity": "error"},
        {"id": "S3-4", "title": "키르히호프 전류 합", "passed": True, "value": 2e-4, "limit": 1e-3, "unit": "상대",
         "details": {}, "severity": "error"},
    ]
    return {"schema_version": 1, "cards": cards, "diagnostics": {}}


def _json(path: Path, doc: dict) -> None:
    path.write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False), encoding="utf-8")


def make_width_batch(tmp: Path, *, floor: float = 1e-18, factors: dict[int, float] | None = None, dvth: float | None = 0.0,
                     ss_rel: float | None = 0.0, s3_3_passed: bool = True, child_verify: bool = True,
                     kstar: bool = True, width_compare: bool = True, body_fraction: float = BODY_FRACTION) -> Path:
    """합성 폭 비교 배치 폴더. factors: 3D 자식에서 전극 전류를 모두 곱할 점별 배수. body_fraction: |I_body| / I_d."""
    batch_dir = Path(tmp) / "width-batch"
    batch_dir.mkdir(parents=True)
    _write_child(batch_dir / "d3", 3, floor=floor, scale=WIDTH, factors=factors or {}, body_fraction=body_fraction)
    _write_child(batch_dir / "d2", 2, floor=floor, scale=1.0, factors={}, body_fraction=body_fraction)
    if kstar:
        _json(batch_dir / "d3" / "extract.json", {"sweeps": {"idvg": {"mu_ext": {"point": K_STAR}}}})
    if child_verify:
        _json(batch_dir / "d3" / "verify.json", _child_verify(s3_3_passed))
    children = [{"label": label, "path": label, "structure": f"{label}.yaml", "solve": "idvg", "status": "ok"}
                for label in ("d3", "d2")]
    meta = {"schema_version": 1, "kind": "opentcad.batch", "name": "width-batch", "children": children}
    if width_compare:
        meta["width_compare"] = [{"3d": "d3", "2d": "d2"}]
    write_batch_meta(batch_dir, meta)
    pair = {"3d": "d3", "2d": "d2", "sweep": "idvg", "v_d": 0.05, "width": WIDTH,
            "vth_3d": None if dvth is None else 0.5 + dvth, "vth_2d": 0.5, "dvth": dvth,
            "ss_3d": None if ss_rel is None else 80.0 * (1.0 + ss_rel), "ss_2d": 80.0, "ss_rel": ss_rel,
            "points": {"3d": [3, 4], "2d": [3, 4]}, "reason": "V_th 교차 없음" if dvth is None else None}
    _json(batch_dir / "batch-extract.json", {"schema_version": 1, "kind": "width_compare", "pairs": [pair]})
    return batch_dir


def _cards(batch_dir: Path) -> dict:
    return {card.id: card for card in run_cards_width(batch_dir)}


def test_identical_scaled_currents_pass_every_card(tmp_path):
    cards = _cards(make_width_batch(tmp_path))
    assert list(cards) == ["S5-1", "S5-2", "S5-3", "S5-4"]
    s5_1 = cards["S5-1"]
    assert s5_1.passed is True and s5_1.value == pytest.approx(0.0, abs=1e-15) and s5_1.limit == S5_1_LIMIT
    contacts = s5_1.details["pairs"]["d3|d2"]["contacts"]
    assert sorted(contacts) == ["body", "drain", "source"]  # 반도체 전극(ohmic)만, gate(oxide)는 뺀다
    assert all(c["status"] == "ok" and c["sweeps"]["idvg"]["coverage"] == 1.0 for c in contacts.values())
    assert s5_1.details["pairs"]["d3|d2"]["width"] == WIDTH
    assert cards["S5-2"].passed is True and cards["S5-2"].value == 0.0
    assert cards["S5-3"].passed is True
    limit_3 = 1e-3 * 1e-10 / LENGTH * WIDTH
    assert cards["S5-3"].details["children"]["d3"]["S3-3"]["value"] == pytest.approx(0.1 * limit_3)
    assert cards["S5-3"].value == pytest.approx(max(0.1, 2e-4 / 1e-3))
    assert cards["S5-4"].passed is True


def test_s5_1_fails_when_one_point_is_off_by_2_5_percent(tmp_path):
    point = 6
    cards = _cards(make_width_batch(tmp_path, factors={point: 1.025}))
    s5_1 = cards["S5-1"]
    assert s5_1.passed is False
    assert s5_1.value == pytest.approx(0.025, rel=1e-9)
    for contact in ("drain", "source", "body"):
        assert s5_1.details["pairs"]["d3|d2"]["contacts"][contact]["e_max"] == pytest.approx(0.025, rel=1e-9)


def test_s5_1_coverage_shortfall_is_noise_failure(tmp_path):
    floor = 2e-11  # 문턱 1000 × W × floor 아래의 점이 빠진다
    cards = _cards(make_width_batch(tmp_path, floor=floor))
    s5_1 = cards["S5-1"]
    assert s5_1.passed is False
    threshold = 1000.0 * WIDTH * floor
    for contact, factor in FACTOR.items():
        entry = s5_1.details["pairs"]["d3|d2"]["contacts"][contact]
        expected = sum(factor * WIDTH * _drain(k) >= threshold for k in range(1, N_REQUESTED)) / (N_REQUESTED - 1)
        assert expected < 0.8
        assert entry["sweeps"]["idvg"]["coverage"] == pytest.approx(expected)
        assert entry["status"] == "비교 불가(잡음)"
    assert "비교 불가(잡음)" in s5_1.details["reason"]


def _threshold(pair_row: dict, contact: str) -> float:
    """§0.4 제외 문턱 = 1000 × max(I_floor,3D, W·I_floor,2D)(카드가 남긴 바닥 값에서)."""
    entry = pair_row["contacts"][contact]
    return 1000.0 * max(entry["floor_3d"], entry["floor_2d_scaled"])


def test_s5_1_excludes_a_contact_below_the_noise_floor_everywhere(tmp_path):
    body_fraction = 1e-14  # 3D |I_body| 최대 = 1e-14 · W · I_d,max, 문턱 1000·W·floor보다 10배 작다
    s5_1 = _cards(make_width_batch(tmp_path, body_fraction=body_fraction))["S5-1"]
    row = s5_1.details["pairs"]["d3|d2"]
    body = row["contacts"]["body"]
    i_max = body_fraction * WIDTH * _drain(N_REQUESTED - 1)
    assert i_max < _threshold(row, "body")
    assert body["status"] == "비교 불가(잡음)" and body["sweeps"]["idvg"]["n_compared"] == 0
    assert body["excluded"] == "잡음 바닥 아래(판정 제외)"
    assert body["threshold"] == pytest.approx(_threshold(row, "body"))
    assert body["i_abs_max"] == pytest.approx(i_max, rel=1e-12)
    assert s5_1.passed is True and row["passed"] is True
    assert all("excluded" not in row["contacts"][c] for c in ("drain", "source"))
    assert s5_1.value == max(row["contacts"][c]["e_max"] for c in ("drain", "source"))


def test_s5_1_fails_when_every_contact_is_below_the_noise_floor(tmp_path):
    floor = 1e-4  # 문턱 1000·W·floor가 3D |I_d| 최대 W · 1e-2 A/cm보다 크다
    s5_1 = _cards(make_width_batch(tmp_path, floor=floor))["S5-1"]
    row = s5_1.details["pairs"]["d3|d2"]
    assert all(c["excluded"] == "잡음 바닥 아래(판정 제외)" for c in row["contacts"].values())
    assert s5_1.passed is False and s5_1.value is None and row["passed"] is False
    assert "판정 못 함" in s5_1.details["reason"] and "d3|d2" in s5_1.details["reason"]


def test_s5_1_partial_noise_contact_still_fails(tmp_path):
    body_fraction = 3e-8  # body는 V_g가 높은 점에서만 문턱을 넘는다(덮개 약 50%)
    s5_1 = _cards(make_width_batch(tmp_path, body_fraction=body_fraction))["S5-1"]
    row = s5_1.details["pairs"]["d3|d2"]
    body = row["contacts"]["body"]
    threshold = _threshold(row, "body")
    expected = sum(body_fraction * WIDTH * _drain(k) >= threshold for k in range(1, N_REQUESTED)) / (N_REQUESTED - 1)
    assert 0.0 < expected < 0.8
    assert body["sweeps"]["idvg"]["coverage"] == pytest.approx(expected)
    assert body["status"] == "비교 불가(잡음)" and "excluded" not in body
    assert s5_1.passed is False and row["passed"] is False
    assert "d3|d2/body: 비교 불가(잡음)" in s5_1.details["reason"]


def test_s5_2_fails_on_3_mv_vth_difference(tmp_path):
    card = _cards(make_width_batch(tmp_path, dvth=3e-3))["S5-2"]
    assert card.passed is False
    assert card.value == pytest.approx(3e-3 / S5_2_VTH_LIMIT)


def test_s5_2_fails_on_2_5_percent_ss_difference(tmp_path):
    card = _cards(make_width_batch(tmp_path, ss_rel=0.025))["S5-2"]
    assert card.passed is False
    assert card.value == pytest.approx(0.025 / S5_2_SS_LIMIT)


def test_s5_2_null_value_is_unjudged_with_reason(tmp_path):
    card = _cards(make_width_batch(tmp_path, dvth=None))["S5-2"]
    assert card.passed is False and card.value is None
    assert "V_th 교차 없음" in card.details["reason"]


def test_s5_3_propagates_child_s3_3_failure(tmp_path):
    card = _cards(make_width_batch(tmp_path, s3_3_passed=False))["S5-3"]
    assert card.passed is False
    assert card.value == pytest.approx(2.0)
    assert "d3 S3-3" in card.details["reason"]


def test_s5_3_without_child_verify_is_unjudged(tmp_path):
    card = _cards(make_width_batch(tmp_path, child_verify=False))["S5-3"]
    assert card.passed is False and card.value is None
    assert "verify.json" in card.details["reason"]


def test_s5_4_reports_the_synthetic_z_variation_at_kstar(tmp_path):
    card = _cards(make_width_batch(tmp_path))["S5-4"]
    assert card.severity == CARDS_S3["S3-6"][3]
    assert card.passed is True
    row = card.details["children"]["d3"]
    assert row["point"] == K_STAR
    assert card.value == pytest.approx(4.0 * DPSI, rel=1e-12)
    assert row["dpsi_at"]["xy"] == [XS[-1], YS[-1]]
    assert row["dn_rel_max"] == pytest.approx(4.0 * DN / (1.0 + 4.0 * DN), rel=1e-12)
    assert row["dn_at"]["xy"] == [XS[-1], YS[-1]]


def test_s5_4_without_kstar_uses_the_last_stored_point(tmp_path):
    card = _cards(make_width_batch(tmp_path, kstar=False))["S5-4"]
    assert card.details["children"]["d3"]["point"] == FIELD_POINTS[-1]
    assert card.value == pytest.approx(4.0 * 3.0 * DPSI, rel=1e-12)


def test_batch_without_width_compare_is_not_applicable(tmp_path):
    cards = run_cards_width(make_width_batch(tmp_path, width_compare=False))
    assert [c.passed for c in cards] == [None] * 4


def test_write_verify_width_has_the_batch_verify_shape(tmp_path):
    batch_dir = make_width_batch(tmp_path)
    path = write_verify_width(batch_dir, run_cards_width(batch_dir))
    doc = json.loads(path.read_text(encoding="utf-8"))
    assert path == batch_dir / "verify.json"
    assert doc["schema_version"] == 1 and doc["diagnostics"] == {"extraction": "batch-extract.json"}
    assert [c["id"] for c in doc["cards"]] == ["S5-1", "S5-2", "S5-3", "S5-4"]
    assert str(batch_dir.absolute()) not in path.read_text(encoding="utf-8")
