"""모델 비교 배치 카드 S4-4(모델 끔)와 S4-5(모델 켬)(계획 B-14, docs/testing.md 4단계 표). devsim을 import하지 않는다.

값은 배치 폴더의 batch.json(`compare`·`reference`·자식 목록), batch-extract.json(`results.batch.extract_comparisons`의 비교 행), 자식 run 폴더,
`reference` 기준 폴더에서만 읽고 S4-5 어림은 각 모델 모듈의 순수 함수(`ESTIMATES`)가 자식 `input.yaml`의 구조에서 계산한다.

S4-4(카드 하나): batch.json `reference` 맵의 레이블마다 그 기준 폴더(`<sweep>.iv.csv`, `fields.npz`, `mesh.npz`, 할 일 2 꼴)와 자식 결과를
S2-1…S2-3 방법으로 비교한다(`tests/stage2/s2_compare.py`와 같은 허용 1e-6): S2-1 단자 전류 `In`·`Ip`의 점별 상대차(|I_O| < 1e6 × I_floor인 값은
§0.4 제외; 반도체 접촉이 모두 같은 전압인 점은 비교 대상이 아니고, 남은 점 중 값이 하나 이상 비교된 점이 80% 이상이어야 한다),
S2-2 모든 영역 전위의 절대차(V), S2-3 반도체 영역 n·p의 상대차. 기준 폴더는 절대 경로 `path_abs`로 찾는다.
S4-5(모델마다 카드 하나, id `S4-5:<모델>`): 켰을 때 칸의 부호, 비 = delta/어림이 0.3–3, 바뀌지 않을 곳이 한도 안.

판정하지 못하면(자식 실패, 필드·행 없음, 값 null, 어림 함수 없음) passed False와 까닭이다(검토 r4 B1). passed None(해당 없음)은
S4-4에서 목록에 `reference`가 없을 때뿐이다. 카드 세부에는 절대 경로를 쓰지 않는다(배치 verify.json은 바이트 불변 대상).
"""

from __future__ import annotations

import csv
import json
import math
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from opentcad.physics.bandgap_narrowing import estimate_forward_increase
from opentcad.physics.density_gradient import estimate_vth_shift
from opentcad.physics.fermi_dirac import estimate_vbi_shift
from opentcad.physics.impact_ionization import estimate_body_current, ii_parameters
from opentcad.physics.models import parameter_models
from opentcad.physics.params import MATERIAL_CLASS, parse_overrides, resolve_material
from opentcad.physics.velocity_saturation import estimate_ion_change
from opentcad.results import ResultsError, load_run
from opentcad.results.batch import MODEL_COMPARE_KIND, load_batch_meta
from opentcad.structure import Structure, load_structure, mosfet_geometry
from opentcad.verify.card import SCHEMA_VERSION, Card

VS = "velocity_saturation.philips"
VS_FULLJAC = "velocity_saturation.philips_fulljac"  # 같은 식·같은 어림·같은 판정(velocity_saturation.md 7.4)
BGN = "bandgap_narrowing.slotboom"
FD = "statistics.fermi_dirac"
II = "impact_ionization.vanoverstraeten"
DG = "density_gradient.electron"

# 다이오드 "바뀌지 않을 곳" 범위(V). 비교 추출(`write_comparison_extraction`)이 호출자에게서 받는다(B-13).
II_DIODE_RANGE = (0.0, 0.6)  # 충돌 이온화: 1단계 다이오드 0–0.6 V
DG_DIODE_RANGE = (0.3, 0.6)  # density gradient: 순방향 0.3–0.6 V(head 결정 Q-dg)

# 속도 포화·충돌 이온화 어림에 드는 L = 0.5 µm, V_d = 0.05 V의 V_th [V]. 0.1 V 격자에서는 추출하지 않으므로 고정 입력이다
# (docs/research/testing-basis.md "4단계 실측" 표 L = 0.5 µm 행, 4a 기준 배치 값, velocity_saturation.md 식 2).
VTH_L0P50_LIN = 0.91356
DG_DIODE_LIMIT = 0.01  # density gradient 다이오드 순방향 0.3–0.6 V 최대 오차(testing 4단계 표 1%, head 결정 Q-dg, density_gradient.md 식 9)
ION_GATE_VOLTAGE = 1.5  # B-13 `ion_rel`의 V_g
BGN_BIAS = 0.5  # B-13 `i_fwd_rel`의 anode 전압
II_DIODE_LIMIT = 0.01  # 충돌 이온화 다이오드 0–0.6 V에서 바뀔 수 있는 최대 오차(testing 4단계 표 1%, impact_ionization.md 식 6)

TOL_S4_4 = 1e-6  # S2-1(상대)·S2-2(V)·S2-3(상대)와 같다
THRESHOLD_FACTOR = 1e6  # §0.4: |I_O| < 1e6 × I_floor인 전류는 비교하지 않는다
COVERAGE_MIN = 0.8  # S2-1(`tests/stage2/s2_compare.py` COVERAGE_MIN): 비교 대상 점 중 전류 값이 하나 이상 비교된 점의 비율
RATIO_RANGE = (0.3, 3.0)  # S4-5: 어림의 0.3–3배

S4_4 = ("S4-4", "모델 끔: 이전 결과와 같음(S2-1…S2-3)", 1.0, "허용 대비")
S4_5_TITLE = "모델 켬: 부호·어림 비·바뀌지 않을 곳"
S4_5_LIMIT = RATIO_RANGE[1]
S4_5_UNIT = "어림 대비 비(0.3–3)"


class _Unjudged(Exception):
    """판정하지 못했다(카드는 passed False와 까닭)."""


# S4-5 어림 ------------------------------------------------------------------------------------


def _vs_estimate(off: Structure, on: Structure) -> float:
    """Ion 변화 어림(velocity_saturation.md 식 2). μ·v_sat는 켠 자식의 해석된 파라미터, V_th는 고정 입력이다."""
    material = next(r.material for r in on.regions if MATERIAL_CLASS.get(r.material) == "semiconductor")
    overrides = parse_overrides(on.physics.params or {})[0].get(material)
    p = resolve_material(material, overrides, models=parameter_models(on.physics.models))
    return estimate_ion_change(mosfet_geometry(off).L, ION_GATE_VOLTAGE - VTH_L0P50_LIN, p["mu_n"].value, p["vsat_e"].value)


# 모델 -> 어림 함수(끈 구조, 켠 구조). 어림하는 칸은 `_CHECKS`의 "ratio" 판정 하나다.
ESTIMATES: dict[str, Callable[[Structure, Structure], float]] = {
    VS: _vs_estimate,
    VS_FULLJAC: _vs_estimate,
    BGN: lambda off, on: estimate_forward_increase(off, BGN_BIAS),
    FD: lambda off, on: estimate_vbi_shift(off),
    DG: lambda off, on: estimate_vth_shift(on),  # 문턱 전압 이동(density_gradient.md 식 7), Γ·질량은 켠 구조의 값
}


def _ii_estimate(off: Structure, on: Structure, off_run: Path, solve: str) -> float:
    """`ib_rel` 어림: 끈 자식의 판정점 필드로 계산한 섭동 어림 I_b,est를 같은 점 I_d,off로 나눈다(impact_ionization.md 식 5). 파라미터는 켠 구조의 값이다."""
    estimate = estimate_body_current(off_run, solve, ii_parameters(on))
    return estimate.body / estimate.drain


# 끈 자식의 결과 폴더에서 필드를 읽는 어림(끈 구조, 켠 구조, 끈 자식 run 폴더, 끈 자식 solve 이름).
RUN_ESTIMATES: dict[str, Callable[[Structure, Structure, Path, str], float]] = {II: _ii_estimate}


@dataclass(frozen=True)
class _Check:
    """비교 행 하나의 판정. "ratio"는 부호(`sign`)와 delta/어림 비, "sign"은 부호만, "unchanged"는 |delta| ≤ `limit`,
    "below"는 delta < `limit`(on/off 비가 줄었는가, `n_interface_ratio`)이다."""

    quantity: str
    kind: str
    sign: int = 0
    limit: float = 0.0


# testing 4단계 표의 "켰을 때"·"바뀌지 않을 곳" 칸(양 이름은 B-13).
_CHECKS: dict[str, tuple[_Check, ...]] = {
    VS: (_Check("ion_rel", "ratio", sign=-1), _Check("id_lin_rel", "unchanged", limit=0.05)),  # Ion 감소, V_d 0.05 V I_d ≤ 5%
    BGN: (_Check("i_fwd_rel", "ratio", sign=1),),  # 순방향 전류 증가
    FD: (_Check("vbi_shift", "ratio", sign=1), _Check("psi_p_neutral", "unchanged", limit=1e-3)),  # V_bi 증가, 1e17 영역 ψ ≤ 1 mV
    II: (  # body 전류 증가(어림 비), I_d 증가(부호만), 1단계 다이오드 0–0.6 V ≤ 1%
        _Check("ib_rel", "ratio", sign=1),
        _Check("id_rel", "sign", sign=1),
        _Check("diode_max_rel", "unchanged", limit=II_DIODE_LIMIT),
    ),
    DG: (  # V_th 증가(어림 비), 계면 n 감소(on/off < 1, 부호만), 1단계 다이오드 순방향 0.3–0.6 V ≤ 1%
        _Check("vth_shift", "ratio", sign=1),
        _Check("n_interface_ratio", "below", limit=1.0),
        _Check("diode_max_rel", "unchanged", limit=DG_DIODE_LIMIT),
    ),
}
_CHECKS[VS_FULLJAC] = _CHECKS[VS]  # philips 행과 같은 내용


# 읽기 -----------------------------------------------------------------------------------------


def _json(path: Path) -> dict:
    try:
        doc = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise _Unjudged(f"{path.name}을 읽을 수 없다: {type(exc).__name__}") from None
    if not isinstance(doc, dict):
        raise _Unjudged(f"{path.name} 최상위가 객체가 아니다")
    return doc


def _scrub(text: str, batch_dir: Path) -> str:
    for root in {str(batch_dir.absolute()), batch_dir.absolute().as_posix()}:
        text = text.replace(root, ".")
    return text


def _read_iv(path: Path) -> dict[str, np.ndarray]:
    try:
        with path.open(encoding="utf-8", newline="") as fh:
            rows = list(csv.reader(fh))
        header, body = rows[0], rows[1:]
        return {name: np.array([float(row[j]) for row in body]) for j, name in enumerate(header)}
    except (OSError, ValueError, IndexError) as exc:
        raise _Unjudged(f"기준 {path.name}을 읽을 수 없다: {type(exc).__name__}") from None


def _noise_floor(columns: dict[str, np.ndarray]) -> float:
    """I_floor(§0.3, `results.extraction.noise_floor`와 같은 정의): 모든 전극 0 V인 점의 max_c|I_c|와 모든 점의 |Σ_c I_c| 중 큰 값."""
    contacts = [name[2:] for name in columns if name.startswith("V_")]
    volts = np.stack([columns[f"V_{c}"] for c in contacts])
    currents = np.stack([columns[f"I_{c}"] for c in contacts])
    zero = np.all(volts == 0.0, axis=0)
    zero_level = float(np.max(np.abs(currents[:, zero]))) if zero.any() else 0.0
    return max(zero_level, float(np.max(np.abs(np.sum(currents, axis=0)), initial=0.0)))


# S4-4 ---------------------------------------------------------------------------------------


def compare_currents(ref: dict[str, np.ndarray], new: dict[str, np.ndarray], semiconductor_contacts: set[str]) -> dict:
    """S2-1(`tests/stage2/s2_compare.py` `s2_1`과 같은 규칙, tests를 import하지 않고 다시 쓴다).

    점·전극마다 전자·정공 전류 상대차 e_k의 최댓값(문턱 아래와 기준이 0인 값은 뺀다). 반도체 접촉이 모두 같은 전압인 점은 전류가 이론상 0이라
    비교 대상이 아니다. 덮개 `coverage` = (남은 점 중 값이 하나 이상 비교된 점) / (남은 점), `covered`는 `coverage` ≥ 0.8이다.
    """
    if ref.keys() != new.keys():
        raise _Unjudged("I–V 열이 기준과 다르다")
    if not (np.array_equal(ref["point"], new["point"]) and all(
            np.allclose(ref[name], new[name], rtol=0.0, atol=1e-9) for name in ref if name.startswith("V_"))):
        raise _Unjudged("I–V 점 번호 또는 바이어스가 기준과 다르다")
    if not all(np.all(np.isfinite(column)) for column in (*ref.values(), *new.values())):
        raise _Unjudged("I–V에 유한하지 않은 값이 있다")
    threshold = THRESHOLD_FACTOR * max(_noise_floor(ref), _noise_floor(new))
    contacts = [name[2:] for name in ref if name.startswith("V_")]
    semiconductor = [c for c in contacts if c in semiconductor_contacts]
    volts = np.stack([ref[f"V_{c}"] for c in semiconductor]) if semiconductor else np.zeros((0, len(ref["point"])))
    kept = np.any(volts != volts[:1], axis=0) if semiconductor else np.zeros(len(ref["point"]), dtype=bool)
    comparable = np.zeros_like(kept)
    e_max, where, n_compared = 0.0, None, 0
    for contact in contacts:
        for carrier in ("In", "Ip"):
            old, now = ref[f"{carrier}_{contact}"], new[f"{carrier}_{contact}"]
            used = kept & (np.abs(old) >= threshold) & (old != 0.0)
            comparable |= used
            n_compared += int(used.sum())
            if used.any():
                error = np.abs(now[used] - old[used]) / np.abs(old[used])
                k = int(np.argmax(error))
                if error[k] > e_max or where is None:
                    e_max, where = float(error[k]), {"point": int(ref["point"][used][k]), "contact": contact, "carrier": carrier}
    if n_compared == 0:
        raise _Unjudged("비교한 전류 값이 없다(반도체 접촉이 모두 같은 전압이거나 모두 문턱 1e6 × I_floor 아래)")
    n_points = int(kept.sum())
    n_points_compared = int(comparable.sum())
    coverage = n_points_compared / n_points
    return {"e_max": e_max, "where": where, "n_compared": n_compared, "threshold": threshold, "n_points": n_points,
            "n_points_excluded": int(len(kept) - n_points), "n_points_compared": n_points_compared, "coverage": coverage,
            "coverage_min": COVERAGE_MIN, "covered": coverage >= COVERAGE_MIN}


def _compare_fields(ref_dir: Path, run, solve: str) -> dict:
    """S2-2(모든 영역 Potential 절대차 V)와 S2-3(Electrons·Holes 상대차). 영역 목록이나 메쉬 좌표가 다르면 판정 못 함이다."""
    try:
        with np.load(ref_dir / "mesh.npz", allow_pickle=False) as npz:
            coords = {key.split("/")[1]: npz[key] for key in npz.files if key.endswith("/coords")}
        with np.load(ref_dir / "fields.npz", allow_pickle=False) as npz:
            ref_fields = {key: npz[key] for key in npz.files}
    except (OSError, ValueError) as exc:
        raise _Unjudged(f"기준 mesh.npz·fields.npz를 읽을 수 없다: {type(exc).__name__}") from None
    if set(coords) != set(run.mesh.regions):
        raise _Unjudged(f"메쉬 영역이 기준과 다르다(기준 {sorted(coords)}, 결과 {sorted(run.mesh.regions)})")
    for region, array in coords.items():
        if not np.array_equal(array, run.mesh.regions[region].coords):
            raise _Unjudged(f"메쉬 좌표가 기준과 다르다(영역 {region})")
    points = sorted({int(key.split("/")[0]) for key in ref_fields})
    if not points:
        raise _Unjudged("기준 필드가 없다")
    psi_max, psi_where, rel_max, rel_where, n_compared = 0.0, None, 0.0, None, 0
    for point in points:
        have = {key.split("/")[2] for key in ref_fields if key.startswith(f"{point}/") and key.endswith("/Potential")}
        if have != set(coords):
            raise _Unjudged(f"기준 점 {point}의 Potential 영역이 메쉬 영역과 다르다")
        try:
            new = run.fields(solve, point).node
        except ResultsError as exc:
            raise _Unjudged(f"점 {point} 필드를 읽을 수 없다: {exc.reason}") from None
        for key, old in ref_fields.items():
            if not key.startswith(f"{point}/"):
                continue
            _, _, region, quantity = key.split("/")
            now = new.get(region, {}).get(quantity)
            if now is None or now.shape != old.shape:
                raise _Unjudged(f"점 {point} {region}/{quantity} 필드가 없거나 모양이 기준과 다르다")
            if not (np.all(np.isfinite(old)) and np.all(np.isfinite(now))):
                raise _Unjudged(f"점 {point} {region}/{quantity}에 유한하지 않은 값이 있다")
            n_compared += 1
            if quantity == "Potential":
                diff = np.abs(now - old)
                k = int(np.argmax(diff))
                if diff[k] > psi_max or psi_where is None:
                    psi_max, psi_where = float(diff[k]), {"point": point, "region": region, "node": k}
            elif quantity in ("Electrons", "Holes"):
                rel = np.abs(now - old) / np.abs(old)
                k = int(np.argmax(rel))
                if rel[k] > rel_max or rel_where is None:
                    rel_max, rel_where = float(rel[k]), {"point": point, "region": region, "quantity": quantity, "node": k}
    return {"psi_max_v": psi_max, "psi_where": psi_where, "carrier_rel_max": rel_max, "carrier_where": rel_where,
            "n_compared": n_compared}


def _s4_4_label(batch_dir: Path, meta: dict, label: str, reference: dict) -> dict:
    child = next((c for c in meta["children"] if c.get("label") == label), None)
    if child is None:
        raise _Unjudged("batch.json에 그 자식이 없다")
    if child.get("status") != "ok":
        raise _Unjudged(f"자식 실행 실패(status {child.get('status')})")
    solve = child["solve"]
    try:
        run = load_run(batch_dir / child["path"])
    except ResultsError as exc:
        raise _Unjudged(_scrub(exc.reason, batch_dir)) from None
    if run.meta["status"] != "ok" or solve not in run.sweeps or run.sweeps[solve].status != "ok":
        raise _Unjudged("자식 실행 또는 스윕이 ok가 아니다")
    try:
        ref_dir = Path(reference["path_abs"])
    except (KeyError, TypeError):
        raise _Unjudged("batch.json reference에 path_abs가 없다") from None
    semiconductor = {name for name, per_region in run.mesh.contacts.items()
                     if any(MATERIAL_CLASS.get(run.mesh.regions[region].material) == "semiconductor" for region in per_region)}
    currents = compare_currents(_read_iv(ref_dir / f"{solve}.iv.csv"), run.sweeps[solve].columns, semiconductor)
    fields = _compare_fields(ref_dir, run, solve)
    worst = max(currents["e_max"] / TOL_S4_4, fields["psi_max_v"] / TOL_S4_4, fields["carrier_rel_max"] / TOL_S4_4)
    label = {"passed": worst <= 1.0 and currents["covered"], "value": worst, "path": reference.get("path"), "s2_1": currents,
             "s2_2_s2_3": fields}
    if not currents["covered"]:
        label["reason"] = (f"S2-1 비교 덮개 부족: 비교 대상 {currents['n_points']}점 중 {currents['n_points_compared']}점만 비교됨"
                           f"({currents['coverage']:.1%} < {COVERAGE_MIN:.0%})")
    return label


def _unjudged(card_id: str, title: str, limit: float, unit: str, reason: str) -> Card:
    return Card(card_id, title, False, None, limit, unit, {"reason": reason})


def _card_s4_4(batch_dir: Path, meta: dict) -> Card:
    card_id, title, limit, unit = S4_4
    references = meta.get("reference")
    if not references:
        return Card(card_id, title, None, None, limit, unit, {"reason": "목록에 reference가 없다"})
    labels: dict[str, dict] = {}
    unjudged: dict[str, str] = {}
    for label, reference in references.items():
        try:
            labels[label] = _s4_4_label(batch_dir, meta, label, reference)
        except _Unjudged as exc:
            labels[label] = {"passed": False, "reason": str(exc)}
            unjudged[label] = str(exc)
    details: dict = {"tolerance": TOL_S4_4, "threshold_factor": THRESHOLD_FACTOR, "coverage_min": COVERAGE_MIN, "labels": labels}
    if unjudged:
        details["reason"] = "판정 못 함: " + "; ".join(f"{label}: {reason}" for label, reason in unjudged.items())
        return Card(card_id, title, False, None, limit, unit, details)
    return Card(card_id, title, all(r["passed"] for r in labels.values()), max(r["value"] for r in labels.values()), limit, unit,
                 details)


# S4-5 ---------------------------------------------------------------------------------------


def _finite(value: object) -> float | None:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        return None
    return float(value)


def _relative_error(batch_dir: Path, meta: dict, label: str) -> float | None:
    """그 자식 run.json solver_settings의 relative_error(카드 세부에 적는다). 읽을 수 없으면 None이다."""
    child = next((c for c in meta["children"] if c.get("label") == label), None)
    try:
        doc = json.loads((batch_dir / child["path"] / "run.json").read_text(encoding="utf-8"))
        return _finite(doc["solver_settings"]["relative_error"])
    except (OSError, ValueError, KeyError, TypeError):
        return None


def _child(meta: dict, label: str) -> dict:
    child = next((c for c in meta["children"] if c.get("label") == label), None)
    if child is None:
        raise _Unjudged(f"batch.json에 자식 {label}이 없다")
    return child


def _structure(batch_dir: Path, meta: dict, label: str) -> Structure:
    child = _child(meta, label)
    try:
        return load_structure(batch_dir / child["path"] / "input.yaml")
    except Exception as exc:  # StructureError·OSError: 구조를 못 읽으면 어림도 못 한다
        raise _Unjudged(f"어림에 쓸 {label}/input.yaml을 읽을 수 없다: {type(exc).__name__}") from None


def _s4_5_check(batch_dir: Path, meta: dict, model: str, spec: _Check, row: dict) -> dict:
    check = {"quantity": spec.quantity, "kind": spec.kind, "off": row.get("off"), "on": row.get("on"),
             "off_value": row.get("off_value"), "on_value": row.get("on_value"), "delta": row.get("delta"),
             "relative_error": {"off": _relative_error(batch_dir, meta, row.get("off")),
                                "on": _relative_error(batch_dir, meta, row.get("on"))},
             "passed": False}
    delta = _finite(row.get("delta"))
    if delta is None:
        check["reason"] = row.get("reason") or "비교 값이 없다"
        return check
    if spec.kind == "unchanged":
        check.update(limit=spec.limit, passed=abs(delta) <= spec.limit)
        return check
    if spec.kind == "below":
        check.update(limit=spec.limit, passed=delta < spec.limit)
        return check
    check["sign"] = spec.sign
    check["sign_ok"] = delta * spec.sign > 0.0
    if spec.kind == "sign":
        check["passed"] = check["sign_ok"]
        return check
    try:
        off, on = _structure(batch_dir, meta, row["off"]), _structure(batch_dir, meta, row["on"])
        if model in RUN_ESTIMATES:
            child = _child(meta, row["off"])
            estimate = RUN_ESTIMATES[model](off, on, batch_dir / child["path"], child["solve"])
        else:
            estimate = ESTIMATES[model](off, on)
    except _Unjudged as exc:
        check["reason"] = str(exc)
        return check
    except Exception as exc:  # 어림 입력(구조)이 어림의 전제를 어긴 경우
        check["reason"] = f"어림을 계산할 수 없다: {type(exc).__name__}: {exc}"
        return check
    ratio = delta / estimate
    check.update(estimate=estimate, ratio=ratio, ratio_range=list(RATIO_RANGE),
                 passed=bool(check["sign_ok"] and RATIO_RANGE[0] <= ratio <= RATIO_RANGE[1]))
    return check


def _card_s4_5(batch_dir: Path, meta: dict, model: str, rows: list[dict] | None, extraction_error: str | None) -> Card:
    card_id = f"S4-5:{model}"
    if model not in _CHECKS or not (model in ESTIMATES or model in RUN_ESTIMATES):
        return _unjudged(card_id, S4_5_TITLE, S4_5_LIMIT, S4_5_UNIT, "어림 함수 없음")
    if rows is None:
        return _unjudged(card_id, S4_5_TITLE, S4_5_LIMIT, S4_5_UNIT, f"판정 못 함: {extraction_error}")
    checks = []
    for spec in _CHECKS[model]:
        found = [row for row in rows if row.get("model") == model and row.get("quantity") == spec.quantity]
        if not found:
            checks.append({"quantity": spec.quantity, "kind": spec.kind, "passed": False,
                           "reason": "batch-extract.json에 이 양의 비교 행이 없다"})
        checks += [_s4_5_check(batch_dir, meta, model, spec, row) for row in found]
    details: dict = {"checks": checks}
    ratio_check = next((c for c in checks if c["kind"] == "ratio"), None)
    if ratio_check is not None and "relative_error" in ratio_check:
        details["relative_error"] = ratio_check["relative_error"]
    reasons = [f"{c['quantity']}: {c['reason']}" for c in checks if c.get("reason")]
    if reasons:
        details["reason"] = "판정 못 함: " + "; ".join(reasons)
    value = None if ratio_check is None else ratio_check.get("ratio")
    return Card(card_id, S4_5_TITLE, all(c["passed"] for c in checks), value, S4_5_LIMIT, S4_5_UNIT, details)


# 실행·기록 ----------------------------------------------------------------------------------


def run_cards_compare(batch_dir: str | Path) -> list[Card]:
    """모델 비교 배치 폴더를 읽어 S4-4와 compare에 나온 모델마다 S4-5를 만든다(S4-4가 먼저, 모델은 처음 나온 순서)."""
    batch_dir = Path(batch_dir)
    try:
        meta = load_batch_meta(batch_dir)
    except ResultsError as exc:
        return [_unjudged(*S4_4, f"batch.json을 읽을 수 없다: {_scrub(exc.reason, batch_dir)}")]
    cards = [_card_s4_4(batch_dir, meta)]
    compare = meta.get("compare")
    models = list(dict.fromkeys(e["model"] for e in compare if isinstance(e, dict) and "model" in e)) if isinstance(compare, list) else []
    rows, error = None, None
    try:
        doc = _json(batch_dir / "batch-extract.json")
        if doc.get("kind") != MODEL_COMPARE_KIND or not isinstance(doc.get("comparisons"), list):
            raise _Unjudged(f"batch-extract.json이 {MODEL_COMPARE_KIND} 형식이 아니다")
        rows = [row for row in doc["comparisons"] if isinstance(row, dict)]
    except _Unjudged as exc:
        error = str(exc)
    cards += [_card_s4_5(batch_dir, meta, model, rows, error) for model in models]
    return cards


def write_verify_compare(batch_dir: str | Path, cards: list[Card]) -> Path:
    """batch_dir/verify.json을 쓴다(4a `write_verify_batch`와 같은 꼴, UTF-8, NaN 없음, schema_version 1).

    4a 전제 Q1…Q4는 L별 배치의 전제라 쓰지 않는다(`premises()`를 부르지 않는다, 검토 r12 B3).
    """
    batch_dir = Path(batch_dir)
    doc = {"schema_version": SCHEMA_VERSION, "cards": [vars(c) for c in cards], "diagnostics": {"extraction": "batch-extract.json"}}
    path = batch_dir / "verify.json"
    path.write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8")
    return path
