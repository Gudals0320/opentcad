"""배치 결과 형식: `batch.json`과 L별·모델 비교·폭 비교·나노·갇힌 전하·스트링 간섭 `batch-extract.json`
(format.md "배치"·"모델 비교"·"폭 비교"·"나노"·"갇힌 전하(trap)"·"간섭(interference)").

L별 추출은 자식 `extract.json`과 I–V를 읽는다. 모델 비교는 `load_run`으로 읽은 자식 결과와 호출자가 넘긴
다이오드 범위를 쓴다. devsim·report는 가져오지 않는다. verify는 갇힌 전하 추출이 해석식 모듈 `verify.analytic`(순수 수식)만
함수 안에서 가져온다(verify 패키지가 results를 가져오므로 모듈 머리에서 가져오면 순환이다).

batch-extract.json에는 시각·호스트·절대 경로를 넣지 않는다(같은 입력이면 폴더 위치와 병렬 설정이 달라도 바이트가 같다, E-4).
전압 V, 길이 cm, DIBL mV/V, 전류 A/cm(내부 단위)다.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path

import numpy as np

from opentcad.physics.params import CONSTANTS
from opentcad.results.extraction import (
    BIAS_TOLERANCE,
    LINEAR_DRAIN_VOLTAGE,
    ExtractionError,
    critical_current,
    dibl,
    fixed_bias_rows,
    load_extraction,
    noise_floor,
    on_off,
    sweep_curve,
    threshold_voltage,
)
from opentcad.results.reader import Fields, ResultsError, Run, Sweep, load_run
from opentcad.structure.batch import wl_concs

BATCH_SCHEMA_VERSION = 1
BATCH_KIND = "opentcad.batch"
BATCH_EXTRACT_KIND = "opentcad.batch-extraction"
MODEL_COMPARE_KIND = "model_compare"
WIDTH_COMPARE_KIND = "width_compare"
NANO_KIND = "nano"
TRAP_KIND = "trap"
INTERFERENCE_KIND = "interference"

# 기준 길이 2 µm(testing 4단계 ΔV_th(L) = V_th(L) − V_th(2 µm))와 L을 같은 값으로 묶는 상대 허용치
REFERENCE_LENGTH = 2.0e-4
LENGTH_RTOL = 1e-9


def _write_json(path: Path, doc: dict) -> Path:
    """임시 파일에 쓴 뒤 `os.replace`로 바꿔 읽는 쪽이 반쯤 쓴 파일을 보지 않게 한다."""
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, allow_nan=False, indent=2)
        fh.write("\n")
    os.replace(tmp, path)
    return path


def write_batch_meta(batch_dir: str | Path, doc: dict) -> Path:
    """batch_dir/batch.json을 쓴다(UTF-8, NaN 없음, 임시 파일 뒤 `os.replace`)."""
    return _write_json(Path(batch_dir) / "batch.json", doc)


def load_batch_meta(batch_dir: str | Path) -> dict:
    """batch_dir/batch.json을 읽는다. 없거나 kind·schema_version이 다르면 `ResultsError`다."""
    path = Path(batch_dir) / "batch.json"
    if not path.is_file():
        raise ResultsError(batch_dir, "batch.json이 없다")
    try:
        doc = json.loads(path.read_text(encoding="utf-8"))
    except ValueError as exc:  # JSONDecodeError·UnicodeDecodeError
        raise ResultsError(path, f"batch.json을 읽을 수 없다: {exc}") from None
    if not isinstance(doc, dict) or doc.get("kind") != BATCH_KIND:
        raise ResultsError(path, f"batch.json kind가 {BATCH_KIND}가 아니다")
    if doc.get("schema_version") != BATCH_SCHEMA_VERSION:
        raise ResultsError(
            path, f"지원하지 않는 schema_version {doc.get('schema_version')!r}(지원: {BATCH_SCHEMA_VERSION})")
    if not isinstance(doc.get("children"), list):
        raise ResultsError(path, "batch.json children이 목록이 아니다")
    return doc


# 자식 행 ---------------------------------------------------------------------------------


def _declared_run(run_dir: Path) -> dict:
    """자식 run.json. 없거나 읽을 수 없으면 빈 dict다."""
    try:
        doc = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return doc if isinstance(doc, dict) else {}


def _declared_device(run: dict) -> dict:
    """run.json의 `device`. 없으면 빈 dict다(소자 종류를 모른다)."""
    device = run.get("device")
    return device if isinstance(device, dict) else {}


def _declared_drain_bias(run: dict, device: dict) -> float | None:
    """실패한 자식의 V_d. 게이트 스윕이 하나이고 그 drain 바이어스(생략하면 0 V)를 읽을 수 있을 때만 값이다."""
    try:
        (decl,) = run["sweeps"]
        return float((decl.get("bias") or {}).get(device["roles"]["drain"], 0.0))
    except (KeyError, TypeError, ValueError, AttributeError):
        return None


def _declared_length(device: dict) -> float | None:
    """extract.json이 없는 자식의 L. device.L을 읽을 수 있을 때만 값이다."""
    try:
        return float(device["L"])
    except (KeyError, TypeError, ValueError):
        return None


def _point_current(vg: np.ndarray, i_d: np.ndarray, target: float) -> float:
    rows = np.flatnonzero(np.abs(vg - target) <= BIAS_TOLERANCE)
    if rows.size == 0:
        raise ExtractionError(f"V_g = {target:g} V 고정 바이어스 점이 없다")
    return float(i_d[rows[0]])


def _on_off_row(run_dir: Path, sweep: str, v_dd: float, i_floor: float) -> dict:
    """Ion = I_d(V_g = V_DD), Ioff = I_d(V_g = 0), 둘 다 그 스윕의 고정 바이어스 행에서 읽는다."""
    try:
        run = load_run(run_dir)
        decl = next(d for d in run.meta["sweeps"] if d["name"] == sweep)
        _, vg, i_d = sweep_curve(run, decl)
        return on_off(_point_current(vg, i_d, v_dd), _point_current(vg, i_d, 0.0), i_floor)
    except ResultsError as exc:
        return {"error": f"자식 실행을 읽을 수 없다: {exc.reason}"}
    except (ExtractionError, StopIteration) as exc:
        return {"error": str(exc) or "스윕 선언이 run.json에 없다"}


def _child_row(batch_dir: Path, child: dict, device: dict) -> dict:
    """자식 하나의 행 {label, L, v_d, vth, i_floor}(+ V_d = V_DD 자식은 on_off). 못 읽으면 vth가 {"error"}다."""
    label = child["label"]
    run_dir = batch_dir / child["path"]
    row: dict = {"label": label, "L": _declared_length(device), "v_d": None, "vth": None, "i_floor": None}
    if child["status"] != "ok":
        # batch.json의 자유 문구(reason)에는 출력 폴더 절대 경로가 들 수 있어 레이블과 status만으로 까닭을 만든다(E-4)
        row["vth"] = {"error": f"자식 실행 실패(status {child['status']})"}
        return row
    extract_path = run_dir / "extract.json"
    if not extract_path.is_file():
        row["vth"] = {"error": "extract.json이 없다"}
        return row
    try:
        doc = load_extraction(run_dir)
    except ExtractionError as exc:
        # 메시지 앞의 절대 경로는 뺀다(바이트 불변, E-4)
        row["vth"] = {"error": str(exc).removeprefix(f"{extract_path}: ")}
        return row
    try:
        row["L"] = float(doc["device"]["L"])
        row["i_floor"] = float(doc["i_floor"])
        sweeps = doc["sweeps"]
        if len(sweeps) != 1:
            row["vth"] = {"error": f"게이트 스윕이 {len(sweeps)}개다(1개여야 한다)"}
            return row
        name, sweep = next(iter(sweeps.items()))
        row["v_d"] = float(sweep["v_d"])
        vth = sweep["vth"]
        value = vth.get("value")
        if isinstance(value, (int, float)) and math.isfinite(value):
            row["vth"] = {"value": float(value)}
        else:
            row["vth"] = {"error": vth.get("error") or f"V_th 값이 유한한 수가 아니다: {value!r}"}
    except (KeyError, TypeError, ValueError, AttributeError) as exc:
        row["vth"] = {"error": f"extract.json 형식 오류: {type(exc).__name__}: {exc}"}
        return row
    if abs(row["v_d"] - LINEAR_DRAIN_VOLTAGE) > BIAS_TOLERANCE:
        row["on_off"] = _on_off_row(run_dir, name, row["v_d"], row["i_floor"])
    return row


# L 표 ------------------------------------------------------------------------------------


def _distinct(values: list[float]) -> list[float]:
    """오름차순으로 정렬해 허용치(BIAS_TOLERANCE) 안의 값은 첫 값으로 묶는다."""
    out: list[float] = []
    for v in sorted(values):
        if not out or v - out[-1] > BIAS_TOLERANCE:
            out.append(v)
    return out


def _vth(row: dict | None) -> float | None:
    return None if row is None else row["vth"].get("value")


def _table(rows: list[dict], errors: list[str],
           declared_v_d: dict[str, float | None]) -> tuple[float | None, float | None, list[dict]]:
    """(v_dd, l_ref, L 행 목록). V_DD가 하나로 정해지지 않으면 표가 비고 까닭을 errors에 더한다.

    declared_v_d: 실패한 자식이 run.json에 선언한 V_d. 실패한 자식도 자기 L의 행에 남기려는 값이고 V_DD를 정하는 데는 쓰지 않는다.
    기준 길이(2 µm) 자식이 실패해도 표의 기준은 그 L이다(E-10). 그 자식이 ok인데 V_th만 없는 경우는 예전처럼 dvth_lin만 null이고 실패 문구는 없다.
    """

    def bias(row: dict) -> float | None:
        return declared_v_d.get(row["label"]) if row["v_d"] is None else row["v_d"]

    v_dds = _distinct([r["v_d"] for r in rows
                       if r["v_d"] is not None and abs(r["v_d"] - LINEAR_DRAIN_VOLTAGE) > BIAS_TOLERANCE])
    if not v_dds:
        errors.append("V_d = V_DD 자식이 없어 표를 만들 수 없다")
        return None, None, []
    if len(v_dds) > 1:
        errors.append("V_DD가 둘 이상이라 표를 만들 수 없다: " + ", ".join(f"{v:g} V" for v in v_dds))
        return None, None, []
    v_dd = v_dds[0]

    groups: list[tuple[float, list[dict]]] = []
    for row in sorted((r for r in rows if r["L"] is not None and bias(r) is not None), key=lambda r: -r["L"]):
        if groups and math.isclose(row["L"], groups[-1][0], rel_tol=LENGTH_RTOL):
            groups[-1][1].append(row)
        else:
            groups.append((row["L"], [row]))

    table = []
    for length, members in groups:
        picked: dict[str, dict | None] = {}
        for kind, v_d in (("lin", LINEAR_DRAIN_VOLTAGE), ("sat", v_dd)):
            found = [r for r in members if abs(bias(r) - v_d) <= BIAS_TOLERANCE]
            if len(found) > 1:
                errors.append(f"L = {length:g} cm: V_d = {v_d:g} V 자식이 둘 이상이다: "
                              + ", ".join(r["label"] for r in found))
            elif not found:
                errors.append(f"L = {length:g} cm: V_d = {v_d:g} V 값을 읽은 자식이 없다")
            picked[kind] = found[0] if len(found) == 1 else None
        lin, sat = picked["lin"], picked["sat"]
        vth_lin, vth_sat = _vth(lin), _vth(sat)
        on = {} if sat is None else sat.get("on_off", {})  # {"error"} 행은 키가 없어 값이 null이다
        table.append({
            "L": length,
            "labels": {"lin": None if lin is None else lin["label"], "sat": None if sat is None else sat["label"]},
            "vth_lin": vth_lin,
            "vth_sat": vth_sat,
            "dvth_lin": None,
            "dibl": None if vth_lin is None or vth_sat is None else dibl(vth_lin, vth_sat, v_dd, LINEAR_DRAIN_VOLTAGE),
            **{key: on.get(key) for key in ("ion", "ioff", "ioff_below_floor", "ratio", "ratio_is_lower_bound")},
        })

    if not table:
        return v_dd, None, []
    ref = next((t for t in table if math.isclose(t["L"], REFERENCE_LENGTH, rel_tol=LENGTH_RTOL)), table[0])
    ref_failed = ref["labels"]["lin"] in declared_v_d  # status가 ok가 아닌 자식만 declared_v_d에 든다
    if ref_failed and ref["vth_lin"] is None and any(t["vth_lin"] is not None for t in table):
        errors.append(f"L = {ref['L']:g} cm 기준 길이 자식의 V_d = {LINEAR_DRAIN_VOLTAGE:g} V V_th가 없어 dvth_lin을 낼 수 없다"
                      "(기준 길이 자식 실패)")
    for entry in table:
        if entry["vth_lin"] is not None and ref["vth_lin"] is not None:
            entry["dvth_lin"] = entry["vth_lin"] - ref["vth_lin"]
    return v_dd, ref["L"], table


def extract_batch(batch_dir: str | Path) -> dict:
    """배치 폴더에서 batch-extract.json 내용(E-10)을 만든다. 자식 하나를 못 읽어도 예외 없이 그 행의 error로 남는다."""
    batch_dir = Path(batch_dir)
    meta = load_batch_meta(batch_dir)
    declared = []
    for child in meta["children"]:
        run = _declared_run(batch_dir / child["path"])
        declared.append((child, run, _declared_device(run)))
    # MOSFET 자식만 쓴다. run.json이 없어 종류를 모르는 자식은 실패 기록을 남기도록 행으로 둔다
    mosfets = [(child, run, device) for child, run, device in declared if device.get("kind", "mosfet") == "mosfet"]
    rows = [_child_row(batch_dir, child, device) for child, _, device in mosfets]
    declared_v_d = {child["label"]: _declared_drain_bias(run, device)
                    for child, run, device in mosfets if child["status"] != "ok"}
    errors = [f"{r['label']}: vth: {r['vth']['error']}" for r in rows if "error" in r["vth"]]
    errors += [f"{r['label']}: on_off: {r['on_off']['error']}" for r in rows if "error" in r.get("on_off", {})]
    if rows:
        v_dd, l_ref, table = _table(rows, errors, declared_v_d)
    else:
        v_dd, l_ref, table = None, None, []
        errors.append("MOSFET 자식이 없어 표를 만들 수 없다")
    return {
        "schema_version": BATCH_SCHEMA_VERSION,
        "kind": BATCH_EXTRACT_KIND,
        "v_dd": v_dd,
        "v_d_lin": LINEAR_DRAIN_VOLTAGE,
        "l_ref": l_ref,
        "children": rows,
        "table": table,
        "errors": errors,
    }


def write_batch_extraction(batch_dir: str | Path) -> Path:
    """batch_dir/batch-extract.json을 쓴다(UTF-8, NaN 없음, 임시 파일 뒤 `os.replace`)."""
    return _write_json(Path(batch_dir) / "batch-extract.json", extract_batch(batch_dir))


# 모델 비교(B-12·B-13) ---------------------------------------------------------------------

_II = "impact_ionization.vanoverstraeten"
_DG = "density_gradient.electron"
_COMPARISON_QUANTITIES = {
    ("velocity_saturation.philips", False): ("ion_rel",),
    ("velocity_saturation.philips", True): ("id_lin_rel",),
    ("velocity_saturation.philips_fulljac", False): ("ion_rel",),
    ("velocity_saturation.philips_fulljac", True): ("id_lin_rel",),
    ("bandgap_narrowing.slotboom", False): ("i_fwd_rel",),
    ("statistics.fermi_dirac", False): ("vbi_shift", "psi_p_neutral"),
    (_II, False): ("ib_rel", "id_rel"),
    (_II, True): ("diode_max_rel",),
    (_DG, False): ("vth_shift", "n_interface_ratio"),
    (_DG, True): ("diode_max_rel",),
}
_VOLTAGE_QUANTITIES = {"vbi_shift", "psi_p_neutral", "vth_shift"}
_ComparisonRun = tuple[Run, Sweep, dict]
_ComparisonValues = tuple[float, float, float, tuple[list[int], list[int]]]


def _comparison_child(batch_dir: Path, children: dict, label: str) -> _ComparisonRun:
    if label not in children:
        raise ExtractionError(f"{label}: 자식 실행이 없다")
    child = children[label]
    if child["status"] != "ok":
        raise ExtractionError(f"{label}: 자식 실행 실패(status {child['status']})")
    try:
        run = load_run(batch_dir / child["path"])
    except ResultsError as exc:
        raise ExtractionError(f"{label}: {exc.reason}") from None
    sweep = run.sweeps.get(child["solve"])
    if sweep is None:
        raise ExtractionError(f"{label}: 스윕 {child['solve']}이 없다")
    if run.meta["status"] != "ok" or sweep.status != "ok":
        raise ExtractionError(f"{label}: 자식 실행 또는 스윕 실패(run {run.meta['status']}, sweep {sweep.status})")
    decl = next(d for d in run.meta["sweeps"] if d["name"] == sweep.name)
    return run, sweep, decl


def _bias_row(sweep: Sweep, bias: dict[str, float], *, point: int | None = None) -> int:
    matched = fixed_bias_rows(sweep.columns, bias)
    if point is not None:
        matched &= sweep.columns["point"] == point
    rows = np.flatnonzero(matched)
    if rows.size == 0:
        target = ", ".join(f"V_{name} = {value:g} V" for name, value in bias.items())
        if point is not None:
            raise ExtractionError(f"{sweep.name}: 마지막 요청 점 {point}에 {target} 행이 없다")
        raise ExtractionError(f"{sweep.name}: {target} 점이 없다")
    return int(rows[np.argmin(sweep.columns["point"][rows])])


def _finite_value(value: float) -> float:
    value = float(value)
    if not math.isfinite(value):
        raise ExtractionError("비교 값이 유한하지 않다")
    return value


def _divide(numerator: float, denominator: float) -> float:
    if denominator == 0.0:
        raise ExtractionError("비교의 끔 쪽 분모가 0이다")
    return numerator / denominator


def _current_at(sweep: Sweep, row: int, contact: str) -> float:
    return _finite_value(sweep.columns[f"I_{contact}"][row])


def _field_at(run: Run, sweep: Sweep, row: int) -> Fields:
    point = int(sweep.columns["point"][row])
    fields = run.fields(sweep.name, point)
    bias = fields.meta.get("bias")
    vcols = {name[2:]: column for name, column in sweep.columns.items() if name.startswith("V_")}
    if (fields.meta.get("sweep") != sweep.name or fields.meta.get("point") != point
            or not isinstance(bias, dict) or bias.keys() != vcols.keys()
            or not all(abs(_finite_value(bias[c]) - volts[row]) <= BIAS_TOLERANCE for c, volts in vcols.items())):
        raise ExtractionError(f"{run.path.name}: 점 {point} 필드 바이어스 또는 점 번호가 I–V와 다르다")
    return fields


def _contact_potential(run: Run, fields: Fields, contact: str) -> float:
    nodes = [(region, number) for region, indices in run.mesh.contacts[contact].items() for number in indices]
    if len(nodes) != 1:
        raise ExtractionError(f"{contact} 접촉 노드가 하나가 아니다")
    region, node = nodes[0]
    return _finite_value(fields.node[region]["Potential"][node])


def _neutral_potentials(pair: list[_ComparisonRun], fields: list[Fields]) -> tuple[float, float]:
    """B-7의 x_j − W_p − 3 L_D 왼쪽에서 |Δψ|가 가장 큰 한 노드의 양쪽 ψ."""
    off, on = pair[0][0], pair[1][0]
    doping = off.meta["structure"]["doping"]
    (acceptor,) = (d for d in doping if d["species"] == "acceptor")
    (donor,) = (d for d in doping if d["species"] == "donor")
    region = acceptor["region"]
    base, target = off.mesh.regions[region], on.mesh.regions[region]
    if not np.array_equal(base.coords, target.coords):
        raise ExtractionError("중성 영역 비교에 쓸 두 메쉬의 노드가 다르다")
    params = off.meta["parameters"][base.material]
    na, nd, ni = acceptor["conc"], donor["conc"], params["n_i"]["value"]
    q = CONSTANTS["q"].value
    eps = params["eps_r"]["value"] * CONSTANTS["eps_0"].value
    vt = CONSTANTS["k"].value * off.meta["temperature"] / q
    vbi = vt * math.log(na * nd / ni**2)
    wp = math.sqrt(2 * eps * vbi / (q * na))
    ld = math.sqrt(eps * vt / (q * na))
    x = base.coords[:, 0]
    nodes = np.flatnonzero((acceptor["x"][0] <= x) & (x <= acceptor["x"][1] - wp - 3 * ld))
    if nodes.size == 0:
        raise ExtractionError("B-7 p쪽 중성 노드가 없다")
    a, b = (f.node[region]["Potential"][nodes] for f in fields)
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b))):
        raise ExtractionError("중성 노드 전위가 유한하지 않다")
    k = int(np.argmax(np.abs(b - a)))
    return float(a[k]), float(b[k])


def _interface_electrons(run: Run, fields: Fields) -> float:
    device = run.device
    region = device["semiconductor_region"]
    gate_region = device.get("gate_region")
    if gate_region not in run.mesh.regions:
        raise ExtractionError(f"run.json device.gate_region이 없거나 메쉬에 없다({gate_region})")
    gate_x = run.mesh.regions[gate_region].coords[:, 0]
    middle = (float(np.min(gate_x)) + float(np.max(gate_x))) / 2
    coords = run.mesh.regions[region].coords
    nodes = np.flatnonzero(np.abs(coords[:, 1]) <= 1e-12)
    if nodes.size == 0:
        raise ExtractionError("y = 0인 계면 채널 노드가 없다")
    k = nodes[np.argmin(np.abs(coords[nodes, 0] - middle))]
    return _finite_value(fields.node[region]["Electrons"][k])


def _diode_max(pair: list[_ComparisonRun], voltage_range: tuple[float, float] | None) -> _ComparisonValues:
    if voltage_range is None:
        raise ExtractionError("호출자가 다이오드 비교 범위를 넘기지 않았다")
    lo, hi = voltage_range
    for _, sweep, decl in pair:
        if sweep.contact != "anode" or decl["from"] > lo + BIAS_TOLERANCE or decl["to"] < hi - BIAS_TOLERANCE:
            raise ExtractionError("다이오드 anode 순방향 스윕이 비교 범위를 덮지 않는다")
    _, _, decl = pair[0]
    start, stop, step = decl["from"], decl["to"], decl["step"]
    last = round((stop - start) / step)
    first_k = max(0, math.ceil((lo - BIAS_TOLERANCE - start) / step))
    last_k = min(last, math.floor((hi + BIAS_TOLERANCE - start) / step))
    # §0.4: 정해진 격자에서 열평형과 잡음 바닥 아래 점을 제외한다.
    threshold = 1000.0 * max(noise_floor(run) for run, _, _ in pair)
    expected = 0
    points: tuple[list[int], list[int]] = ([], [])
    worst = None
    for k in range(first_k, last_k + 1):
        voltage = stop if k == last else round(start + k * step, 12)
        if abs(voltage) <= BIAS_TOLERANCE:
            continue
        expected += 1
        rows = [_bias_row(s, {"anode": voltage, "cathode": 0.0}) for _, s, _ in pair]
        off, on = (_current_at(s, row, "anode") for (_, s, _), row in zip(pair, rows, strict=True))
        if off == 0.0 or abs(off) < threshold:
            continue
        error = abs(on - off) / abs(off)
        if worst is None or error > worst[2]:
            worst = off, on, error
        for (_, s, _), row, used in zip(pair, rows, points, strict=True):
            used.append(int(s.columns["point"][row]))
    if worst is None or len(points[0]) < 0.8 * expected:
        raise ExtractionError(f"다이오드 비교 불가(잡음): 비교한 점 {len(points[0])}/{expected}, 덮개 80% 미만")
    off, on, delta = worst
    return off, on, delta, points


def _comparison_values(
    quantity: str, pair: list[_ComparisonRun], voltage_range: tuple[float, float] | None,
) -> _ComparisonValues:
    """(off, on, delta, (off 점 목록, on 점 목록))."""
    if quantity == "diode_max_rel":
        return _diode_max(pair, voltage_range)
    if quantity == "vth_shift":
        values, points = [], []
        for run, _, decl in pair:
            if not decl.get("extract_vth_ss", True):
                raise ExtractionError("extract_vth_ss가 false인 스윕이다")
            grid, vg, drain = sweep_curve(run, decl)
            value, used = threshold_voltage(vg, drain, critical_current(run.device["L"], run.device["W"]))
            values.append(value)
            points.append([int(grid[k]) for k in used])
        off, on = values
        return off, on, on - off, (points[0], points[1])

    rows = []
    for run, sweep, decl in pair:
        if quantity in {"vbi_shift", "psi_p_neutral"}:
            found = np.flatnonzero(sweep.columns["point"] == 0)
            if found.size == 0:
                raise ExtractionError("열평형 점 0이 없다")
            row = int(found[0])
        elif quantity == "i_fwd_rel":
            row = _bias_row(sweep, {"anode": 0.5})
        else:
            roles = run.device["roles"]
            interface = quantity == "n_interface_ratio"
            vg = 2.5 if interface else 1.5
            vd = 0.05 if interface or quantity == "id_lin_rel" else 1.5
            point = decl["n_requested"] - 1 if interface else None
            row = _bias_row(sweep, {roles["gate"]: vg, roles["drain"]: vd}, point=point)
        rows.append(row)

    off_points, on_points = ([int(s.columns["point"][row])] for (_, s, _), row in zip(pair, rows, strict=True))
    fields = []
    if quantity in {"vbi_shift", "psi_p_neutral", "n_interface_ratio"}:
        fields = [_field_at(run, sweep, row) for (run, sweep, _), row in zip(pair, rows, strict=True)]
    if quantity == "psi_p_neutral":
        off, on = _neutral_potentials(pair, fields)
        return off, on, abs(on - off), (off_points, on_points)

    values = []
    for i, ((run, sweep, _), row) in enumerate(zip(pair, rows, strict=True)):
        if quantity == "vbi_shift":
            value = _contact_potential(run, fields[i], "cathode") - _contact_potential(run, fields[i], "anode")
        elif quantity == "n_interface_ratio":
            value = _interface_electrons(run, fields[i])
        elif quantity == "i_fwd_rel":
            value = _current_at(sweep, row, "anode")
        else:
            role = "body" if quantity == "ib_rel" else "drain"
            value = _current_at(sweep, row, run.device["roles"][role])
            if role == "body":
                value = abs(value)
        values.append(value)
    off, on = values
    if quantity == "n_interface_ratio":
        a, b = (f.meta["bias"] for f in fields)
        if a.keys() != b.keys() or any(abs(a[c] - b[c]) > BIAS_TOLERANCE for c in a):
            raise ExtractionError("마지막 점의 두 필드 바이어스가 다르다")
        delta = _divide(on, off)
    elif quantity == "vbi_shift":
        delta = on - off
    elif quantity == "ib_rel":
        run, sweep, _ = pair[0]
        delta = _divide(on - off, _current_at(sweep, rows[0], run.device["roles"]["drain"]))
    else:
        delta = _divide(on, off) - 1.0
    return off, on, delta, (off_points, on_points)


def extract_comparisons(
    batch_dir: str | Path, *,
    ii_diode_range: tuple[float, float] | None = None,
    dg_diode_range: tuple[float, float] | None = None,
) -> dict:
    """batch.json의 compare 순서로 B-13 결과를 만든다. 다이오드 범위는 카드 호출자가 넘긴다."""
    batch_dir = Path(batch_dir)
    meta = load_batch_meta(batch_dir)
    compare = meta.get("compare", [])
    if not isinstance(compare, list):
        raise ResultsError(batch_dir / "batch.json", "compare가 목록이 아니다")
    children = {child["label"]: child for child in meta["children"]}
    ranges = {_II: ii_diode_range, _DG: dg_diode_range}
    comparisons = []
    for k, entry in enumerate(compare):
        if (not isinstance(entry, dict) or not all(isinstance(entry.get(key), str) for key in ("model", "off", "on"))
                or not isinstance(entry.get("invariant", False), bool)):
            raise ResultsError(batch_dir / "batch.json", f"compare.{k}의 모델·레이블·invariant 형식이 틀렸다")
        if entry["off"] == entry["on"]:
            raise ResultsError(batch_dir / "batch.json", f"compare.{k}의 off·on 레이블이 같다")
        model, invariant = entry["model"], entry.get("invariant", False)
        quantities = _COMPARISON_QUANTITIES.get((model, invariant))
        if quantities is None:
            raise ResultsError(batch_dir / "batch.json", f"compare.{k}에 모르는 (model, invariant) 조합이 있다")
        child_error = None
        try:
            pair = [_comparison_child(batch_dir, children, entry[side]) for side in ("off", "on")]
        except (ExtractionError, KeyError, TypeError, OSError) as exc:
            pair, child_error = [], exc
        for quantity in quantities:
            row = {"model": model, "off": entry["off"], "on": entry["on"], "quantity": quantity,
                   "off_value": None, "on_value": None, "delta": None, "unit": "V" if quantity in _VOLTAGE_QUANTITIES else "1",
                   "invariant": invariant, "points": None, "reason": None}
            try:
                if child_error is not None:
                    raise child_error
                off, on, delta, (off_points, on_points) = _comparison_values(quantity, pair, ranges.get(model))
                off, on, delta = map(_finite_value, (off, on, delta))
                row.update(off_value=off, on_value=on, delta=delta, points={"off": off_points, "on": on_points})
            except (ResultsError, KeyError, TypeError, ValueError, IndexError, OSError, ArithmeticError) as exc:
                reason = exc.reason if isinstance(exc, ResultsError) else str(exc)
                for root in {str(batch_dir.absolute()), batch_dir.absolute().as_posix()}:
                    reason = reason.replace(root, ".")
                row["reason"] = f"결과에 필요한 키가 없다: {reason}" if isinstance(exc, KeyError) else reason
            comparisons.append(row)
    return {"kind": MODEL_COMPARE_KIND, "comparisons": comparisons}


def write_comparison_extraction(
    batch_dir: str | Path, *,
    ii_diode_range: tuple[float, float] | None = None,
    dg_diode_range: tuple[float, float] | None = None,
) -> Path:
    """모델 비교 batch-extract.json을 원자적으로 쓴다."""
    doc = extract_comparisons(batch_dir, ii_diode_range=ii_diode_range, dg_diode_range=dg_diode_range)
    return _write_json(Path(batch_dir) / "batch-extract.json", doc)


# 폭 비교(3D 대 2D) -----------------------------------------------------------------------


def _width_side(batch_dir: Path, children: dict, label: str) -> dict:
    """자식 하나의 유일한 게이트 스윕 값 {sweep, v_d, vth, ss, points, L, W, i_crit, i_floor}(`_child_row`와 같은 방식).

    폭 비교와 나노 추출이 같이 쓴다(L·W·i_crit·i_floor는 나노만 옮긴다). 못 읽은 값은 None이고 까닭은 "errors" 목록에 든다.
    까닭에는 절대 경로를 넣지 않는다(E-4).
    """
    side: dict = {"sweep": None, "v_d": None, "vth": None, "ss": None, "points": None,
                  "L": None, "W": None, "i_crit": None, "i_floor": None, "errors": []}
    child = children.get(label)
    if child is None:
        side["errors"].append("batch.json에 자식이 없다")
        return side
    if child.get("status") != "ok":
        side["errors"].append(f"자식 실행 실패(status {child.get('status')})")
        return side
    run_dir = batch_dir / child["path"]
    extract_path = run_dir / "extract.json"
    if not extract_path.is_file():
        side["errors"].append("extract.json이 없다")
        return side
    try:
        doc = load_extraction(run_dir)
    except ExtractionError as exc:
        side["errors"].append(str(exc).removeprefix(f"{extract_path}: "))
        return side
    device = doc.get("device") if isinstance(doc.get("device"), dict) else {}
    side.update(L=_number(device.get("L")), W=_number(device.get("W")), i_crit=_number(doc.get("i_crit")),
                i_floor=_number(doc.get("i_floor")))
    try:
        sweeps = doc["sweeps"]
        if len(sweeps) != 1:
            side["errors"].append(f"게이트 스윕이 {len(sweeps)}개다(1개여야 한다)")
            return side
        name, sweep = next(iter(sweeps.items()))
        side.update(sweep=name, v_d=float(sweep["v_d"]))
        for key in ("vth", "ss"):
            entry = sweep[key]
            value = entry.get("value")
            if isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value):
                side[key] = float(value)
                if key == "vth":
                    side["points"] = [int(p) for p in entry["points"]]
            else:
                side["errors"].append(f"{key}: {entry.get('error') or f'값이 유한한 수가 아니다: {value!r}'}")
    except (KeyError, TypeError, ValueError, AttributeError) as exc:
        side["errors"].append(f"extract.json 형식 오류: {type(exc).__name__}: {exc}")
    return side


def _number(value: object) -> float | None:
    """유한한 실수(bool 제외)면 float, 아니면 None."""
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        return None
    return float(value)


def _declared_width(batch_dir: Path, children: dict, label: str) -> float | None:
    """3D 자식 run.json의 device.W(cm). 없거나 양의 유한한 수가 아니면 None이다."""
    child = children.get(label)
    if child is None:
        return None
    width = _declared_device(_declared_run(batch_dir / child["path"])).get("W")
    if isinstance(width, bool) or not isinstance(width, (int, float)) or not (math.isfinite(width) and width > 0.0):
        return None
    return float(width)


def _width_pair(batch_dir: Path, children: dict, entry: dict) -> dict:
    three, two = (_width_side(batch_dir, children, entry[key]) for key in ("3d", "2d"))
    width = _declared_width(batch_dir, children, entry["3d"])
    errors = [f"{key} {entry[key]}: {why}" for key, side in (("3d", three), ("2d", two)) for why in side["errors"]]
    if width is None:
        errors.append(f"3d {entry['3d']}: run.json device.W가 양의 유한한 수가 아니다")
    mismatch = []
    if three["sweep"] is not None and two["sweep"] is not None and three["sweep"] != two["sweep"]:
        mismatch.append(f"두 자식의 스윕 이름이 다르다: {three['sweep']}, {two['sweep']}")
    if three["v_d"] is not None and two["v_d"] is not None and abs(three["v_d"] - two["v_d"]) > BIAS_TOLERANCE:
        mismatch.append(f"두 자식의 V_d가 다르다: {three['v_d']:g} V, {two['v_d']:g} V")
    errors += mismatch
    consistent = not mismatch  # 다른 스윕끼리는 빼지 않는다
    dvth = ss_rel = None
    if consistent and three["vth"] is not None and two["vth"] is not None:
        dvth = three["vth"] - two["vth"]
    if consistent and three["ss"] is not None and two["ss"] is not None:
        if two["ss"] == 0.0:
            errors.append("2d SS가 0이라 ss_rel을 낼 수 없다")
        else:
            ss_rel = three["ss"] / two["ss"] - 1.0
    return {
        "3d": entry["3d"], "2d": entry["2d"],
        "sweep": three["sweep"] if three["sweep"] is not None else two["sweep"],
        "v_d": three["v_d"] if three["v_d"] is not None else two["v_d"],
        "width": width,
        "vth_3d": three["vth"], "vth_2d": two["vth"], "dvth": dvth,
        "ss_3d": three["ss"], "ss_2d": two["ss"], "ss_rel": ss_rel,
        "points": {"3d": three["points"], "2d": two["points"]},
        "reason": "; ".join(errors) if errors else None,
    }


def extract_width(batch_dir: str | Path) -> dict:
    """batch.json `width_compare` 쌍마다 3D·2D 자식의 V_th·SS 차(format.md "폭 비교"). 자식을 못 읽어도 예외 없이 null과 까닭이다.

    batch.json이 없거나 `width_compare`가 `{"3d", "2d"}` 문자열 쌍의 비지 않은 목록이 아니면 `ResultsError`다.
    """
    batch_dir = Path(batch_dir)
    meta = load_batch_meta(batch_dir)
    pairs = meta.get("width_compare")
    if not isinstance(pairs, list) or not pairs or not all(
            isinstance(p, dict) and isinstance(p.get("3d"), str) and isinstance(p.get("2d"), str) for p in pairs):
        raise ResultsError(batch_dir / "batch.json", 'width_compare가 {"3d", "2d"} 레이블 쌍의 비지 않은 목록이 아니다')
    children = {c["label"]: c for c in meta["children"] if isinstance(c, dict) and isinstance(c.get("label"), str)}
    return {"schema_version": BATCH_SCHEMA_VERSION, "kind": WIDTH_COMPARE_KIND,
            "pairs": [_width_pair(batch_dir, children, pair) for pair in pairs]}


def write_width_extraction(batch_dir: str | Path) -> Path:
    """폭 비교 batch-extract.json을 원자적으로 쓴다(UTF-8, NaN 없음, 임시 파일 뒤 `os.replace`)."""
    return _write_json(Path(batch_dir) / "batch-extract.json", extract_width(batch_dir))


# 나노(6단계 S6) -------------------------------------------------------------------------

_SIDE_KEYS = ("sweep", "v_d", "vth", "ss", "points", "L", "W", "i_crit", "i_floor")
# S6-4 n(y) 선에서 같은 x·z 층을 가르는 좌표 허용치(cm). 층은 채널 가운데에 가장 가까운 노드 층이다.
_LINE_TOLERANCE = 1e-12


def _nano_side(batch_dir: Path, children: dict, label: str) -> dict:
    side = _width_side(batch_dir, children, label)
    return {"label": label, **{key: side[key] for key in _SIDE_KEYS}, "errors": side["errors"]}


def _channel_line(run: Run, fields: Fields) -> tuple[np.ndarray, np.ndarray]:
    """채널 가운데 x·z(run.json device.center에 가장 가까운 노드 층)를 지나는 y 방향 반도체 노드의 (y, n), y 오름차순.

    `_interface_electrons`(2D 계면 노드)의 3D 상자 모드 꼴이다. 선의 첫 노드(가장 작은 y)가 Si·산화막 계면이다.
    """
    device = run.device
    center = device.get("center")
    if device.get("geometry") != "box" or not isinstance(center, list) or len(center) != 3:
        raise ExtractionError("run.json device가 3D 상자 모드(geometry box, center)가 아니다")
    region = device["semiconductor_region"]
    coords = run.mesh.regions[region].coords
    x0 = coords[np.argmin(np.abs(coords[:, 0] - center[0])), 0]
    z0 = coords[np.argmin(np.abs(coords[:, 2] - center[2])), 2]
    nodes = np.flatnonzero((np.abs(coords[:, 0] - x0) <= _LINE_TOLERANCE) & (np.abs(coords[:, 2] - z0) <= _LINE_TOLERANCE))
    if nodes.size < 2:
        raise ExtractionError("채널 가운데 x·z 선에 반도체 노드가 둘 미만이다")
    nodes = nodes[np.argsort(coords[nodes, 1], kind="stable")]
    electrons = fields.node[region]["Electrons"][nodes]
    if not np.all(np.isfinite(electrons)):
        raise ExtractionError("채널 가운데 선의 전자 농도가 유한하지 않다")
    return coords[nodes, 1], electrons


def _line_profile(run: Run, sweep: Sweep, decl: dict) -> dict:
    """S6-4 진단 한쪽: 스윕 끝(마지막 요청 점) 필드의 n(y)와 계면 n, 봉우리 깊이(계면에서의 거리, nm).

    봉우리는 계면에서 채널 가운데 y(device.center)까지의 반쪽에서 찾는다(마주 보는 계면의 대칭 봉우리를 빼려는 것).
    """
    point = decl["n_requested"] - 1
    rows = np.flatnonzero(sweep.columns["point"] == point)
    if rows.size == 0:
        raise ExtractionError(f"{sweep.name}: 스윕 끝 점 {point}이 iv.csv에 없다")
    fields = _field_at(run, sweep, int(rows[0]))
    y, n = _channel_line(run, fields)
    depth = (y - y[0]) * 1e7  # cm -> nm
    half = np.flatnonzero(y <= run.device["center"][1] + _LINE_TOLERANCE)
    peak = int(half[np.argmax(n[half])])
    gate = run.device["roles"]["gate"]
    return {"point": point, "bias": {c: float(v) for c, v in fields.meta["bias"].items()},
            "vg": float(fields.meta["bias"][gate]), "n_interface": _finite_value(n[0]),
            "peak_depth_nm": float(depth[peak]), "profile": {"depth_nm": [float(v) for v in depth], "n": [float(v) for v in n]}}


def _nano_long(batch_dir: Path, children: dict, off_label: str, dg_label: str) -> dict:
    off, dg = _nano_side(batch_dir, children, off_label), _nano_side(batch_dir, children, dg_label)
    errors = [f"{role} {side['label']}: {why}" for role, side in (("off", off), ("dg", dg)) for why in side.pop("errors")]
    dvth = None if off["vth"] is None or dg["vth"] is None else dg["vth"] - off["vth"]
    interface: dict = {"off": None, "dg": None, "n_ratio": None, "reason": None}
    try:
        pair = [_comparison_child(batch_dir, children, label) for label in (off_label, dg_label)]
        interface["off"], interface["dg"] = (_line_profile(run, sweep, decl) for run, sweep, decl in pair)
        a, b = interface["off"]["bias"], interface["dg"]["bias"]
        if a.keys() != b.keys() or any(abs(a[c] - b[c]) > BIAS_TOLERANCE for c in a):
            raise ExtractionError("두 자식의 스윕 끝 필드 바이어스가 다르다")
        interface["n_ratio"] = _divide(interface["dg"]["n_interface"], interface["off"]["n_interface"])
    except (ResultsError, ExtractionError, KeyError, TypeError, ValueError, IndexError, OSError) as exc:
        reason = exc.reason if isinstance(exc, ResultsError) else str(exc)
        for root in {str(batch_dir.absolute()), batch_dir.absolute().as_posix()}:
            reason = reason.replace(root, ".")
        interface.update(off=None, dg=None, n_ratio=None,
                         reason=f"결과에 필요한 키가 없다: {reason}" if isinstance(exc, KeyError) else reason)
    return {"off": off, "dg": dg, "dvth": dvth, "interface": interface, "reason": "; ".join(errors) if errors else None}


def _nano_short(batch_dir: Path, children: dict, lin_label: str, sat_label: str) -> dict:
    lin, sat = _nano_side(batch_dir, children, lin_label), _nano_side(batch_dir, children, sat_label)
    errors = [f"{role} {side['label']}: {why}" for role, side in (("lin", lin), ("sat", sat)) for why in side.pop("errors")]
    v_dd = sat["v_d"]
    dibl_value = None
    if lin["vth"] is not None and sat["vth"] is not None and v_dd is not None:
        if abs(v_dd - LINEAR_DRAIN_VOLTAGE) <= BIAS_TOLERANCE:
            errors.append(f"V_DD가 lin V_d와 같은 {v_dd:g} V라 DIBL을 낼 수 없다")
        else:
            dibl_value = dibl(lin["vth"], sat["vth"], v_dd, LINEAR_DRAIN_VOLTAGE)
    on: dict = {}
    child = children.get(sat_label)
    if v_dd is not None and sat["sweep"] is not None and sat["i_floor"] is not None and child is not None:
        on = _on_off_row(batch_dir / child["path"], sat["sweep"], v_dd, sat["i_floor"])
        if "error" in on:
            errors.append(f"sat {sat_label}: on_off: {on['error']}")
    structure = (children.get(lin_label) or {}).get("structure")
    return {"lin": lin, "sat": sat, "structure": structure if isinstance(structure, str) else lin_label, "v_dd": v_dd,
            "dibl": dibl_value, **{key: on.get(key) for key in ("ion", "ioff", "ioff_below_floor", "ratio", "ratio_is_lower_bound")},
            "reason": "; ".join(errors) if errors else None}


def _nano_block(meta: dict) -> dict:
    block = meta.get("nano")
    long = block.get("long") if isinstance(block, dict) else None
    short = block.get("short", []) if isinstance(block, dict) else None
    if (not isinstance(block, dict) or not isinstance(short, list)
            or not (long is None or (isinstance(long, dict) and all(isinstance(long.get(k), str) for k in ("off", "dg"))))
            or not all(isinstance(s, dict) and all(isinstance(s.get(k), str) for k in ("lin", "sat")) for s in short)
            or (long is None and not short)):
        raise ResultsError("batch.json", 'nano가 {"long": {"off", "dg"} | null, "short": [{"lin", "sat"}]} 형식(하나 이상)이 아니다')
    return {"long": long, "short": short}


def extract_nano(batch_dir: str | Path) -> dict:
    """batch.json `nano` 블록의 S6 추출값(format.md "나노"). 자식을 못 읽어도 예외 없이 null과 까닭이다.

    V_th·SS는 자식 extract.json(§0.8, I_crit = 1e-7 A × W_eff/L)에서, V_DD는 sat의 고정 drain 바이어스, DIBL = (V_th,lin − V_th,sat)/(V_DD − 0.05 V),
    Ion·Ioff는 sat 스윕의 V_g = V_DD·0 점(`extraction.on_off`, Ioff < 1000 I_floor면 상한과 비 하한), ΔV_th = V_th(dg) − V_th(off)다.
    S6-4 진단은 두 long 자식의 스윕 끝 필드에서 채널 가운데 x·z 선의 n(y)다. batch.json이 없거나 `nano`가 형식에 맞지 않으면 `ResultsError`다.
    """
    batch_dir = Path(batch_dir)
    meta = load_batch_meta(batch_dir)
    try:
        block = _nano_block(meta)
    except ResultsError as exc:
        raise ResultsError(batch_dir / "batch.json", exc.reason) from None
    children = {c["label"]: c for c in meta["children"] if isinstance(c, dict) and isinstance(c.get("label"), str)}
    long = block["long"]
    return {"schema_version": BATCH_SCHEMA_VERSION, "kind": NANO_KIND, "nano": {
        "long": None if long is None else _nano_long(batch_dir, children, long["off"], long["dg"]),
        "short": [_nano_short(batch_dir, children, s["lin"], s["sat"]) for s in block["short"]],
    }}


def write_nano_extraction(batch_dir: str | Path) -> Path:
    """나노 batch-extract.json을 원자적으로 쓴다(UTF-8, NaN 없음, 임시 파일 뒤 `os.replace`)."""
    return _write_json(Path(batch_dir) / "batch-extract.json", extract_nano(batch_dir))


# 갇힌 전하(trap, SM1 카드) ----------------------------------------------------------------

_TRAP_ROLES = ("reference", "charged")


def _ratio(numerator: float | None, denominator: float | None) -> float | None:
    """둘 다 값이고 분모가 0이 아니면 비, 아니면 None."""
    if numerator is None or denominator is None or denominator == 0.0:
        return None
    return numerator / denominator


def _trap_block(meta: dict) -> dict:
    block = meta.get("trap")
    pairs = block.get("pairs") if isinstance(block, dict) else None
    if (not isinstance(pairs, list) or not pairs or not isinstance(block.get("planar_limit"), bool)
            or not all(isinstance(p, dict) and all(isinstance(p.get(k), str) for k in _TRAP_ROLES) for p in pairs)):
        raise ResultsError("batch.json", 'trap이 {"pairs": [{"reference", "charged"}](하나 이상), "planar_limit": bool} 형식이 아니다')
    return block


def _child_run(batch_dir: Path, children: dict, label: str) -> dict:
    child = children.get(label)
    return {} if child is None else _declared_run(batch_dir / child["path"])


def _pair_runs(batch_dir: Path, children: dict, entry: dict) -> tuple[dict, dict]:
    """(charged run.json, 기하를 읽을 run.json). 두 구조는 charges 외에 같으므로(목록 검사) 좌표계·반도체 위치는
    charged를 못 읽으면 reference에서 읽는다. 해석식은 전하 상자가 있는 charged에서만 읽는다."""
    charged = _child_run(batch_dir, children, entry["charged"])
    return charged, charged or _child_run(batch_dir, children, entry["reference"])


def _trap_pair(batch_dir: Path, children: dict, entry: dict) -> dict:
    """쌍 하나: V_th는 두 자식 extract.json, 해석식은 charged run.json에서 `analytic.trap_inputs`(fixed_charge.md 식 4–6)."""
    from opentcad.verify import analytic  # 모듈 머리 설명: verify 패키지와의 순환을 피한다

    ref, charged = (_width_side(batch_dir, children, entry[role]) for role in _TRAP_ROLES)
    errors = [f"{role} {entry[role]}: {why}" for role, side in zip(_TRAP_ROLES, (ref, charged), strict=True)
              for why in side["errors"]]
    run, geometry = _pair_runs(batch_dir, children, entry)
    coordinates = _declared_device(geometry).get("coordinates", "cartesian") if geometry else None
    inputs = analytic.trap_inputs(run)
    dvth_analytic, premises = None, []
    if "error" in inputs:
        errors.append(f"charged {entry['charged']}: 해석식: {inputs['error']}")
    else:
        formula = analytic.dvth_cylindrical if coordinates == "cylindrical" else analytic.dvth_planar
        dvth_analytic = formula(inputs["conc"], inputs["r_a"], inputs["r_b"], inputs["layers"], inputs["r_g"])
        i_crit = None if ref["i_crit"] is None or charged["i_crit"] is None else (charged["i_crit"], ref["i_crit"])
        premises = analytic.premises(inputs, i_crit)
    dvth = None if ref["vth"] is None or charged["vth"] is None else charged["vth"] - ref["vth"]
    return {
        "reference": entry["reference"], "charged": entry["charged"], "coordinates": coordinates,
        "vth_ref": ref["vth"], "vth": charged["vth"], "dvth": dvth, "dvth_analytic": dvth_analytic,
        "ratio": _ratio(dvth, dvth_analytic), "i_crit": {"reference": ref["i_crit"], "charged": charged["i_crit"]},
        "premises": premises, "errors": errors,
    }


def _semiconductor_lower(run: dict) -> float | None:
    """run.json structure의 반도체 영역 x 아래끝(원통이면 채널 안쪽 반지름 R0, cm). 못 읽으면 None."""
    try:
        region = _declared_device(run)["semiconductor_region"]
        return _number(next(r for r in run["structure"]["regions"] if r["name"] == region)["x"][0])
    except (KeyError, TypeError, IndexError, StopIteration):
        return None


def _trap_planar(batch_dir: Path, children: dict, pairs: list[dict], rows: list[dict]) -> dict:
    """평면 극한: 원통 쌍마다 ratio_sim = ΔV_cyl/ΔV_cart, ratio_analytic = 해석식끼리의 같은 비, r0 = 반도체 x 아래끝."""
    cartesian = [i for i, row in enumerate(rows) if row["coordinates"] == "cartesian"]
    base = rows[cartesian[0]] if len(cartesian) == 1 else None
    errors = [] if base is not None else [f"직교 쌍이 하나가 아니다({len(cartesian)}개)"]
    cylindrical = [
        {"pair": i, "r0": _semiconductor_lower(_pair_runs(batch_dir, children, pairs[i])[1]),
         "ratio_sim": None if base is None else _ratio(row["dvth"], base["dvth"]),
         "ratio_analytic": None if base is None else _ratio(row["dvth_analytic"], base["dvth_analytic"])}
        for i, row in enumerate(rows) if row["coordinates"] == "cylindrical"
    ]
    return {"cartesian": cartesian[0] if base is not None else None, "cylindrical": cylindrical, "errors": errors}


def extract_trap(batch_dir: str | Path) -> dict:
    """batch.json `trap` 쌍마다 ΔV_th = V_th(charged) − V_th(reference)와 해석식 비(format.md "갇힌 전하(trap)").

    자식을 못 읽어도 예외 없이 null과 까닭(`errors`)이다. `planar_limit`이면 평면 극한 블록을, 아니면 null을 둔다.
    batch.json이 없거나 `trap`이 형식에 맞지 않으면 `ResultsError`다.
    """
    batch_dir = Path(batch_dir)
    meta = load_batch_meta(batch_dir)
    try:
        block = _trap_block(meta)
    except ResultsError as exc:
        raise ResultsError(batch_dir / "batch.json", exc.reason) from None
    children = {c["label"]: c for c in meta["children"] if isinstance(c, dict) and isinstance(c.get("label"), str)}
    rows = [_trap_pair(batch_dir, children, pair) for pair in block["pairs"]]
    return {"schema_version": BATCH_SCHEMA_VERSION, "kind": TRAP_KIND, "pairs": rows,
            "planar_limit": _trap_planar(batch_dir, children, block["pairs"], rows) if block["planar_limit"] else None}


def write_trap_extraction(batch_dir: str | Path) -> Path:
    """갇힌 전하 batch-extract.json을 원자적으로 쓴다(UTF-8, NaN 없음, 임시 파일 뒤 `os.replace`)."""
    return _write_json(Path(batch_dir) / "batch-extract.json", extract_trap(batch_dir))


# 스트링 간섭(interference, SM2 카드, multicell/string.md 식 S7–S8) -----------------------------------------

_FAR_GROUP_POINTS = 3  # single.far_pair는 간격 점이 이만큼 이상인 WL 3·가운데 선택 묶음에서 고른다
_SERIES_KEYS = ("dv_series", "ss_loc", "alpha_g", "kappa_s", "kappa_d", "r_pass", "r_n", "i_crit")


def _interference_block(meta: dict) -> dict:
    block = meta.get("interference")
    valid = (
        isinstance(block, dict) and isinstance(block.get("pairs"), list) and bool(block["pairs"])
        and all(isinstance(p, dict) and all(isinstance(p.get(k), str) for k in _TRAP_ROLES) for p in block["pairs"])
        and (block.get("single") is None or isinstance(block["single"], str))
        and isinstance(block.get("mirror"), list)
        and all(isinstance(m, list) and len(m) == 2 and all(isinstance(x, str) for x in m) for m in block["mirror"])
        and isinstance(block.get("symmetric"), list) and all(isinstance(s, str) for s in block["symmetric"])
    )
    if not valid:
        raise ResultsError("batch.json", 'interference가 {"pairs": [{"reference", "charged"}](하나 이상), "single": str | null, '
                                         '"mirror": [[a, b]], "symmetric": [str]} 형식이 아니다')
    return block


def _vth_errors(side: dict) -> list[str]:
    """`_width_side`의 까닭 중 간섭 행이 쓰는 값(V_th·I_crit)의 것. SS는 옮기지 않아 SS 까닭은 뺀다(스트링 창 0.6 V는 SS 구간이 자주 모자라다)."""
    return [why for why in side["errors"] if not why.startswith("ss: ")]


def _wl_spacing(structure: dict, cells: list[str], k: int) -> float | None:
    """선택 WL k의 gate y 구간과 가장 가까운 다른 WL gate y 구간 사이 간격(cm). WL이 하나면 None."""
    contacts = {c["name"]: c for c in structure["contacts"]}
    lo, hi = contacts[cells[k]]["y"]
    gaps = [max(contacts[name]["y"][0] - hi, lo - contacts[name]["y"][1]) for j, name in enumerate(cells) if j != k]
    return min(gaps) if gaps else None


def _interference_pair(batch_dir: Path, children: dict, entry: dict) -> dict:
    """쌍 하나: V_th는 두 자식 extract.json, 셀 배치(cell·n_wl·selected·spacing·programmed)는 run.json device·structure."""
    ref, charged = (_width_side(batch_dir, children, entry[role]) for role in _TRAP_ROLES)
    errors = [f"{role} {entry[role]}: {why}" for role, side in zip(_TRAP_ROLES, (ref, charged), strict=True)
              for why in _vth_errors(side)]
    row = {"reference": entry["reference"], "charged": entry["charged"], "cell": None, "n_wl": None, "selected": None,
           "spacing": None, "programmed": None, "vth_ref": ref["vth"], "vth": charged["vth"],
           "dvth": None if ref["vth"] is None or charged["vth"] is None else charged["vth"] - ref["vth"],
           "i_crit": {"reference": ref["i_crit"], "charged": charged["i_crit"]}, "errors": errors}
    runs = [_child_run(batch_dir, children, entry[role]) for role in _TRAP_ROLES]
    try:
        device = runs[1]["device"]
        cells, cell = list(device["cells"]), device["cell"]
        k = cells.index(cell)
        concs = [wl_concs(run["structure"], cells) for run in runs]
        row.update(cell=cell, n_wl=len(cells), selected=k, spacing=_wl_spacing(runs[1]["structure"], cells, k),
                   programmed=[j - k for j, (a, b) in enumerate(zip(*concs, strict=True)) if a != b])
    except (KeyError, TypeError, ValueError, IndexError) as exc:
        errors.append(f"run.json에서 스트링 셀 배치를 읽을 수 없다: {type(exc).__name__}: {exc}")
    return row


def _interference_groups(rows: list[dict]) -> list[dict]:
    """(n_wl, selected, programmed)가 같은 쌍을 간격 오름차순으로 묶는다(묶음 순서는 첫 행의 순서)."""
    keyed: dict[tuple, list[int]] = {}
    for i, row in enumerate(rows):
        if row["programmed"] is not None:
            keyed.setdefault((row["n_wl"], row["selected"], tuple(row["programmed"])), []).append(i)
    groups = []
    for (n_wl, selected, programmed), members in keyed.items():
        members = sorted(members, key=lambda i: (rows[i]["spacing"] is None, rows[i]["spacing"] or 0.0))
        groups.append({"n_wl": n_wl, "selected": selected, "programmed": list(programmed), "pairs": members,
                       "spacing": [rows[i]["spacing"] for i in members], "dvth": [rows[i]["dvth"] for i in members]})
    return groups


def _nplus_length(structure: dict, region: str) -> float:
    """반도체 영역 donor 상자 y 길이의 합(cm)."""
    return sum(d["y"][1] - d["y"][0] for d in structure["doping"] if d["species"] == "donor" and d["region"] == region)


def _series_values(batch_dir: Path, children: dict, reference: str, single: str, vth_single: float) -> dict:
    """식 S8 직렬 저항 오프셋 어림. far 행 reference 자식(곡선·run.json)과 single 자식(run.json, V_th)에서 읽는다.

    못 구하면 ValueError(까닭)다. 읽기 오류는 호출자가 받는다.
    """
    from opentcad.verify import analytic  # 모듈 머리 설명: verify 패키지와의 순환을 피한다

    child = children.get(reference)
    if child is None or child.get("status") != "ok":
        raise ValueError(f"far 행 reference 자식 {reference}이 없거나 실패했다")
    run_dir = batch_dir / child["path"]
    run = load_run(run_dir)
    meta, device = run.meta, run.device
    structure, (decl,) = meta["structure"], meta["sweeps"]
    i_crit = float(load_extraction(run_dir)["i_crit"])
    _, vg, i_d = sweep_curve(run, decl)
    current = np.abs(i_d)
    above = np.flatnonzero(current >= i_crit)
    if above.size == 0 or above[0] == 0:
        raise ValueError("reference 곡선에 I_crit를 끼은 두 점이 없다")
    k1 = int(above[0])
    ss = float((vg[k1] - vg[k1 - 1]) / (math.log10(current[k1]) - math.log10(current[k1 - 1])))  # SS_loc(식 S8b)
    q = CONSTANTS["q"].value
    v_t = CONSTANTS["k"].value * float(meta["temperature"]) / q
    bias = decl["bias"]
    f = 1.0 / math.expm1(float(bias[device["roles"]["drain"]]) / v_t)
    alpha_g = math.log(10.0) * v_t / ss
    alpha_s = (1.0 - alpha_g) / 2.0
    kappa_s, kappa_d = (1.0 - alpha_s + f) / alpha_g, (alpha_s + f) / alpha_g  # 식 S8a

    single_run = _child_run(batch_dir, children, single)
    single_structure, single_device = single_run["structure"], single_run["device"]
    single_conc = wl_concs(single_structure, [single_device["roles"]["gate"]])[0]
    inputs = analytic.trap_inputs(single_run)

    def dv_cyl(conc: float) -> float:
        """식 S5의 ΔV_cyl(single 자식의 층으로)."""
        if conc == 0.0:
            return 0.0
        if "error" in inputs:
            raise ValueError(f"single {single} 해석식 인자: {inputs['error']}")
        return analytic.dvth_cylindrical(conc, inputs["r_a"], inputs["r_b"], inputs["layers"], inputs["r_g"])

    cells = list(device["cells"])
    k = cells.index(device["cell"])
    concs = wl_concs(structure, cells)
    region = device["semiconductor_region"]
    semi = next(r for r in structure["regions"] if r["name"] == region)
    mu_n = float(meta["parameters"][semi["material"]]["mu_n"]["value"])
    r_pass = []
    for j, name in enumerate(cells):
        if j == k:
            continue
        overdrive = float(bias[name]) - (vth_single - dv_cyl(single_conc) + dv_cyl(concs[j]))  # 식 S8c
        if overdrive <= 0.0:
            raise ValueError(f"통과 셀 {name}의 V_pass − V_th,pass가 0 이하다: {overdrive:g} V")
        r_pass.append(device["L"] / device["W"] / (mu_n * device["C_ox"] * overdrive))
    r_in, r_out = semi["x"]
    extra = _nplus_length(structure, region) - _nplus_length(single_structure, single_device["semiconductor_region"])
    r_n = extra / (q * mu_n * device["n_d"]) / (math.pi * (r_out**2 - r_in**2))  # 식 S8d
    r_source = sum(r_pass[:k]) + r_n / 2.0
    r_drain = sum(r_pass[k:]) + r_n / 2.0
    return {"dv_series": i_crit * (kappa_s * r_source + kappa_d * r_drain), "ss_loc": ss, "alpha_g": alpha_g,
            "kappa_s": kappa_s, "kappa_d": kappa_d, "r_pass": r_pass, "r_n": r_n, "i_crit": i_crit}


def _series_estimate(batch_dir: Path, children: dict, reference: str, single: str, vth_single: float | None) -> dict:
    out: dict = {**dict.fromkeys(_SERIES_KEYS), "errors": []}
    if vth_single is None:
        out["errors"].append("single V_th가 없다")
        return out
    try:
        out.update(_series_values(batch_dir, children, reference, single, vth_single))
    except (ResultsError, ExtractionError, OSError, KeyError, TypeError, ValueError, IndexError, StopIteration) as exc:
        out["errors"].append(f"{type(exc).__name__}: {exc}")
    return out


def _interference_single(batch_dir: Path, children: dict, label: str, rows: list[dict], groups: list[dict]) -> dict:
    """단일 셀 기준: far 행(간격 점이 셋 이상인 WL 3·가운데 선택 묶음의 최원 간격) reference V_th와 single V_th의 차, 식 S8."""
    side = _width_side(batch_dir, children, label)
    out = {"label": label, "vth": side["vth"], "far_pair": None, "vth_far": None, "dv": None, "series": None,
           "errors": [f"single {label}: {why}" for why in _vth_errors(side)]}
    candidates = [i for g in groups if g["n_wl"] == 3 and g["selected"] == 1 and len(g["pairs"]) >= _FAR_GROUP_POINTS
                  for i in g["pairs"]]
    if not candidates:
        out["errors"].append(f"간격 점이 {_FAR_GROUP_POINTS}개 이상인 WL 3·가운데 선택 묶음이 없다")
        return out
    far = max(candidates, key=lambda i: rows[i]["spacing"])
    vth_far = rows[far]["vth_ref"]
    out.update(far_pair=far, vth_far=vth_far, dv=None if vth_far is None or side["vth"] is None else vth_far - side["vth"],
               series=_series_estimate(batch_dir, children, rows[far]["reference"], label, side["vth"]))
    return out


def _interference_mirror(rows: list[dict], mirror: list[list[str]]) -> list[dict]:
    """거울 쌍: 두 charged 행의 ΔV_th 차와 그 차의 평균 크기 대비 비."""
    dvth: dict[str, float | None] = {}
    for row in rows:
        dvth.setdefault(row["charged"], row["dvth"])
    out = []
    for a, b in mirror:
        da, db = dvth.get(a), dvth.get(b)
        diff = None if da is None or db is None else abs(da - db)
        out.append({"a": a, "b": b, "dvth_a": da, "dvth_b": db, "diff": diff,
                    "rel": None if diff is None else _ratio(diff, 0.5 * (abs(da) + abs(db)))})
    return out


def _mirror_potential(batch_dir: Path, children: dict, label: str) -> dict:
    """대칭 패턴 자식의 첫 스윕 점 0 전위를 (r, z) ↔ (r, Z − z)로 짝지어 |ψ − ψ_거울|의 최댓값(V)과 짝 없는 노드 수."""
    out = {"label": label, "max_abs_dpsi": None, "unmatched": None, "errors": []}
    child = children.get(label)
    if child is None or child.get("status") != "ok":
        out["errors"].append(f"{label}: 자식이 없거나 실패했다")
        return out
    run_dir = batch_dir / child["path"]
    try:
        sweep = _declared_run(run_dir)["sweeps"][0]["name"]
        with np.load(run_dir / "mesh.npz") as mesh, np.load(run_dir / "fields" / sweep / "0000.npz") as fields:
            coords = {key.split("/")[1]: mesh[key] for key in mesh.files if key.startswith("region/") and key.endswith("/coords")}
            potential = {r: fields[f"region/{r}/Potential"] for r in coords}
    except (OSError, KeyError, IndexError, TypeError, ValueError) as exc:
        out["errors"].append(f"{label}: 점 0 전위를 읽을 수 없다: {type(exc).__name__}: {exc}")
        return out
    z = np.concatenate([c[:, 1] for c in coords.values()])
    lo, hi = float(z.min()), float(z.max())
    unit = 1e-9 * (hi - lo)
    worst, unmatched = None, 0
    for region, c in coords.items():
        table = {(round(x / unit), round(y / unit)): float(v) for x, y, v in zip(c[:, 0], c[:, 1], potential[region], strict=True)}
        for x, y, v in zip(c[:, 0], c[:, 1], potential[region], strict=True):
            mate = table.get((round(x / unit), round((lo + hi - y) / unit)))
            if mate is None:
                unmatched += 1
            else:
                worst = abs(v - mate) if worst is None else max(worst, abs(v - mate))
    out.update(max_abs_dpsi=worst, unmatched=unmatched)
    if unmatched:
        out["errors"].append(f"{label}: 거울 짝 없는 노드 {unmatched}개")
    return out


def _superposition(rows: list[dict]) -> list[dict]:
    """같은 reference에 programmed [-1]·[+1]·[-1, +1] 쌍이 모두 있으면 ΔV_th(둘 다)와 하나씩의 합."""
    by_reference: dict[str, dict[tuple, float]] = {}
    for row in rows:
        if row["programmed"] is not None and row["dvth"] is not None:
            by_reference.setdefault(row["reference"], {}).setdefault(tuple(row["programmed"]), row["dvth"])
    out = []
    for reference, dvth in by_reference.items():
        if all(key in dvth for key in ((-1,), (1,), (-1, 1))):
            total = dvth[(-1,)] + dvth[(1,)]
            out.append({"reference": reference, "both": dvth[(-1, 1)], "sum": total, "diff": dvth[(-1, 1)] - total})
    return out


def extract_interference(batch_dir: str | Path) -> dict:
    """batch.json `interference`의 쌍·간격 묶음·단일 셀·거울·대칭·중첩(format.md "간섭(interference)").

    자식을 못 읽어도 예외 없이 null과 까닭(`errors`)이다. batch.json이 없거나 `interference`가 형식에 맞지 않으면 `ResultsError`다.
    """
    batch_dir = Path(batch_dir)
    meta = load_batch_meta(batch_dir)
    try:
        block = _interference_block(meta)
    except ResultsError as exc:
        raise ResultsError(batch_dir / "batch.json", exc.reason) from None
    children = {c["label"]: c for c in meta["children"] if isinstance(c, dict) and isinstance(c.get("label"), str)}
    rows = [_interference_pair(batch_dir, children, pair) for pair in block["pairs"]]
    groups = _interference_groups(rows)
    single = block.get("single")
    return {
        "schema_version": BATCH_SCHEMA_VERSION, "kind": INTERFERENCE_KIND, "pairs": rows, "groups": groups,
        "single": None if single is None else _interference_single(batch_dir, children, single, rows, groups),
        "mirror": _interference_mirror(rows, block["mirror"]),
        "symmetric": [_mirror_potential(batch_dir, children, label) for label in block["symmetric"]],
        "superposition": _superposition(rows),
    }


def write_interference_extraction(batch_dir: str | Path) -> Path:
    """스트링 간섭 batch-extract.json을 원자적으로 쓴다(UTF-8, NaN 없음, 임시 파일 뒤 `os.replace`)."""
    return _write_json(Path(batch_dir) / "batch-extract.json", extract_interference(batch_dir))
