"""배치 결과 형식: 배치 메타 `batch.json`과 L별 배치 추출 `batch-extract.json`(형식은 format.md "배치" 절, 계획 E-7·E-10).

배치 폴더의 batch.json과 자식 run.json·extract.json만 읽는다. numpy·json·표준 라이브러리와 결과 레이어만 쓰고
devsim·verify·report는 가져오지 않는다. 자식 extract.json은 `load_extraction`으로, Ion·Ioff 행은 `sweep_curve`로 읽는다.

batch-extract.json에는 시각·호스트·절대 경로를 넣지 않는다(같은 입력이면 폴더 위치와 병렬 설정이 달라도 바이트가 같다, E-4).
전압 V, 길이 cm, DIBL mV/V, 전류 A/cm(내부 단위)다.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path

import numpy as np

from opentcad.results.extraction import (
    BIAS_TOLERANCE,
    LINEAR_DRAIN_VOLTAGE,
    ExtractionError,
    dibl,
    load_extraction,
    on_off,
    sweep_curve,
)
from opentcad.results.reader import ResultsError, load_run

BATCH_SCHEMA_VERSION = 1
BATCH_KIND = "opentcad.batch"
BATCH_EXTRACT_KIND = "opentcad.batch-extraction"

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
