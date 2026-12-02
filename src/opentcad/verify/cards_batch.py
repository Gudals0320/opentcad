"""배치 검증 카드 S4-1…S4-3과 같은 소자 계열 전제 Q1…Q4(정의와 허용치는 docs/testing.md 4단계 표, 계획 E-12).

값은 배치 폴더의 batch-extract.json, 자식 run.json, 자식 `mesh-half/extract.json`에서만 읽는다(devsim을 import하지 않는다).
L마다 V_th·DIBL을 모은 표는 `results.batch`가 만들어 둔 batch-extract.json의 `table`이고, 카드는 그 값을 다시 계산하지 않는다
(S4-3의 반분 DIBL만 `extraction.dibl`로 계산한다). Liu 모형 값(`verify.analytic.liu_reference`)은 판정에 쓰지 않고 details에 적는다.

전제를 어기면 해당 없음(passed None)과 어긴 전제 목록이고, 판정에 드는 자식의 V_th를 못 뽑았으면 판정 못 함(passed False)과 까닭이다.
길이는 cm, 전압 V, 카드 details의 키에는 단위를 붙인다(`_mv`, `_mv_per_v`, `_um`).
"""

from __future__ import annotations

import functools
import json
import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path

from opentcad.results import ResultsError, load_run
from opentcad.results.batch import BATCH_EXTRACT_KIND, LENGTH_RTOL, REFERENCE_LENGTH, load_batch_meta
from opentcad.results.extraction import BIAS_TOLERANCE, LINEAR_DRAIN_VOLTAGE, ExtractionError, dibl, load_extraction
from opentcad.verify.analytic import liu_inputs, liu_reference
from opentcad.verify.card import SCHEMA_VERSION, Card, card_factory
from opentcad.verify.cards_mosfet import MESH_HALF, _child_failure, _number

# id -> (제목, 허용치, 단위)
CARDS_S4: dict[str, tuple] = {
    "S4-1": ("V_th roll-off", 2.0, "mV(최소 감소)"),
    "S4-2": ("DIBL", 2.0, "mV/V(최소 증가)"),
    "S4-3": ("메쉬(가장 짧은 L, 간격 반)", 1.0, "허용 대비"),
}
_card = card_factory(CARDS_S4)

SHORT_LENGTH = 0.5e-4  # 짧은 L의 상한(L ≤ 0.5 µm에서 roll-off·DIBL 경향을 본다)
ONE_UM = 1.0e-4
MIN_TREND = 2.0  # 짧은 L 한 단계의 최소 변화(엄격히 큼): mV, mV/V
LONG_CHANNEL_DVTH_MV = 10.0  # |ΔV_th(1 µm)| 한도(head 결정 Q-limits)
LONG_CHANNEL_DIBL = 10.0  # DIBL(2 µm) 한도(mV/V)
MESH_TOLERANCE = 0.1  # S4-3 상대 허용(head 결정 Q-S43)
FAMILY_RTOL = 1e-9  # 같은 소자 계열 비교의 상대·절대(V, 소자 크기 배) 허용


class _Verdict(Exception):
    """카드 판정을 일찍 끝낸다. passed가 None이면 해당 없음, False면 판정 못 함이다."""

    def __init__(self, passed: bool | None, reason: str) -> None:
        super().__init__(reason)
        self.passed = passed
        self.reason = reason


@dataclass
class _Batch:
    path: Path
    meta: dict  # batch.json
    extraction: dict  # batch-extract.json
    runs: dict[str, dict]  # 레이블 -> 자식 run.json(읽을 수 있는 것만)
    child_paths: dict[str, str]  # 레이블 -> 배치 폴더 기준 자식 폴더


# 읽기 -------------------------------------------------------------------------------------


def _read_json(path: Path) -> dict:
    try:
        doc = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:  # JSONDecodeError·UnicodeDecodeError
        raise ResultsError(path, f"{path.name}을 읽을 수 없다: {type(exc).__name__}") from None
    if not isinstance(doc, dict):
        raise ResultsError(path, f"{path.name} 최상위가 객체가 아니다")
    return doc


def _load(path: Path) -> _Batch:
    """배치 폴더를 읽는다. 읽을 수 없으면 `ResultsError`다(Q1)."""
    meta = load_batch_meta(path)
    target = path / "batch-extract.json"
    if not target.is_file():
        raise ResultsError(path, "batch-extract.json이 없다")
    extraction = _read_json(target)
    if extraction.get("kind") != BATCH_EXTRACT_KIND:
        raise ResultsError(target, f"batch-extract.json kind가 {BATCH_EXTRACT_KIND}가 아니다")
    if not all(isinstance(extraction.get(key), list) for key in ("table", "children", "errors")):
        raise ResultsError(target, "batch-extract.json 형식이 틀렸다(table·children·errors가 목록이 아니다)")
    runs: dict[str, dict] = {}
    child_paths: dict[str, str] = {}
    for child in meta["children"]:
        child_paths[child["label"]] = child["path"]
        try:
            runs[child["label"]] = _read_json(path / child["path"] / "run.json")
        except ResultsError:
            continue  # 못 읽은 자식은 batch-extract.json 행의 error로 드러난다
    return _Batch(path, meta, extraction, runs, child_paths)


# 길이·표 도우미 -----------------------------------------------------------------------------


def _same_length(a: float, b: float) -> bool:
    return math.isclose(a, b, rel_tol=LENGTH_RTOL)


def _finite(value: object) -> float | None:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    return float(value) if math.isfinite(value) else None


def _lengths(extraction: dict) -> list[float]:
    """자식 행과 표에 나온 서로 다른 L(cm), 내림차순. 실패한 자식의 L도 센다."""
    found = [length for length in (_finite(r.get("L")) for r in extraction["children"] + extraction["table"])
             if length is not None]
    return _distinct_lengths(found)


def _distinct_lengths(found: list[float]) -> list[float]:
    """상대 허용치(LENGTH_RTOL) 안의 L을 첫 값으로 묶어 내림차순으로 돌려준다."""
    out: list[float] = []
    for length in sorted(found, reverse=True):
        if not out or not _same_length(length, out[-1]):
            out.append(length)
    return out


def _chain(lengths: list[float]) -> list[float]:
    """L ≤ 0.5 µm인 L을 내림차순으로 이은 목록(이웃 쌍이 S4-1·S4-2의 단계다)."""
    return [length for length in lengths if length <= SHORT_LENGTH * (1.0 + LENGTH_RTOL)]


def _entry(extraction: dict, length: float) -> dict | None:
    return next((e for e in extraction["table"] if _finite(e.get("L")) is not None and _same_length(e["L"], length)), None)


def _um(length: float) -> float:
    return length * 1e4


def _rows_at(extraction: dict, lengths: list[float]) -> list[dict]:
    return [r for r in extraction["children"]
            if _finite(r.get("L")) is not None and any(_same_length(r["L"], length) for length in lengths)]


def _trouble(extraction: dict, lengths: list[float]) -> str:
    """lengths의 자식 중 V_th를 못 뽑은 자식의 까닭(없으면 빈 문자열)."""
    rows = _rows_at(extraction, lengths)
    return "; ".join(f"{r['label']}: {r['vth']['error']}" for r in rows
                     if isinstance(r.get("vth"), dict) and "error" in r["vth"])


def _unjudged(extraction: dict, lengths: list[float], what: str) -> _Verdict:
    trouble = _trouble(extraction, lengths)
    where = ", ".join(f"{_um(length):g} µm" for length in lengths)
    return _Verdict(False, f"판정 못 함({what}을 읽을 수 없다: L = {where}" + (f"; {trouble})" if trouble else ")"))


def _orphans(extraction: dict) -> list[str]:
    """L을 모르는 자식의 오류. 어느 L의 값인지 몰라 판정에서 뺄 수 없다."""
    return [f"{r['label']}: {r['vth']['error']}" for r in extraction["children"]
            if _finite(r.get("L")) is None and isinstance(r.get("vth"), dict) and "error" in r["vth"]]


def _need_values(extraction: dict, lengths: list[float], key: str, what: str) -> dict[float, float]:
    """표의 L별 값(`key`). 하나라도 없으면 판정 못 함이다."""
    orphans = _orphans(extraction)
    if orphans:
        raise _Verdict(False, "판정 못 함(L을 모르는 자식 오류: " + "; ".join(orphans) + ")")
    values: dict[float, float] = {}
    for length in lengths:
        entry = _entry(extraction, length)
        value = None if entry is None else _finite(entry.get(key))
        if value is None:
            raise _unjudged(extraction, [length], what)
        values[length] = value
    return values


# 전제 Q2: 같은 소자 계열 --------------------------------------------------------------------


def _same(a: object, b: object, scale: float) -> bool:
    if isinstance(a, bool) or isinstance(b, bool):
        return a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return abs(a - b) <= FAMILY_RTOL * max(scale, abs(a), abs(b))
    if isinstance(a, Mapping) and isinstance(b, Mapping):
        return a.keys() == b.keys() and all(_same(a[k], b[k], scale) for k in a)
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(_same(x, y, scale) for x, y in zip(a, b, strict=True))
    return a == b


def _gate_grid(meta: dict) -> tuple:
    """게이트 스윕 격자를 `(전극, from, [(to, step), …])`로 정규화한다. segments가 null이면 구간 하나다."""
    sweeps = meta["sweeps"]
    if len(sweeps) != 1:
        return ("스윕 수", len(sweeps))
    decl = sweeps[0]
    pieces = decl.get("segments") or [{"from": decl["from"], "to": decl["to"], "step": decl["step"]}]
    return (decl["contact"], pieces[0]["from"], [(p["to"], p["step"]) for p in pieces])


def _doping_entries(meta: dict, left: float, right: float) -> list[tuple]:
    """도핑 상자마다 (종류, region, species, profile, conc, y0, y1, 위치 둘). 위치는 L이 바뀌어도 같은 기준점에서 잰다."""
    entries = []
    for box in meta["structure"]["doping"]:
        x0, x1 = box["x"]
        if box["species"] != "donor":
            kind, anchors = "other", (x0 - left, right - x1)  # 기판 acceptor 등: Si 양 끝에서
        elif 0.5 * (x0 + x1) < 0.5 * (left + right):
            kind, anchors = "source", (x0, x1)  # source n+: x 구간 그대로
        else:
            kind, anchors = "drain", (x1 - x0, right - x1)  # drain n+: Si 오른쪽 끝에서
        y0, y1 = box["y"]
        entries.append((kind, box["region"], box["species"], box["profile"], box["conc"], y0, y1, anchors))
    return sorted(entries, key=lambda e: (e[:4], e[5], e[6], e[4], e[7]))


def _signature(meta: dict) -> tuple[dict[str, tuple[str, object]], float]:
    """run.json에서 계열 비교 항목을 모은다. 항목 -> (비교 방식, 값)과 소자 크기(Si x 길이)."""
    device, structure = meta["device"], meta["structure"]
    roles = device["roles"]
    silicon = next(r for r in structure["regions"] if r["name"] == device["semiconductor_region"])
    left, right = silicon["x"]
    contacts = {c["name"]: c for c in structure["contacts"]}
    sig: dict[str, tuple[str, object]] = {}
    for key in ("channel", "t_ox", "W", "x_j", "n_a", "n_d"):
        sig[f"소자 {key}"] = ("rel", device.get(key))
    sig["게이트 type"] = ("rel", contacts[roles["gate"]]["type"])
    sig["physics"] = ("rel", structure["physics"])
    sig["온도"] = ("rel", meta["temperature"])
    sig["parameters"] = ("rel", meta["parameters"])
    sig["게이트 스윕"] = ("rel", _gate_grid(meta))
    decl = meta["sweeps"][0]
    skip = {roles["drain"], roles["gate"]}
    bias = {name: 0.0 for name in roles.values() if name not in skip}  # 생략한 역할 전극은 0 V
    bias.update({k: float(v) for k, v in (decl.get("bias") or {}).items() if k not in skip})
    for name, volts in bias.items():
        sig[f"{name} 바이어스"] = ("volt", volts)
    entries = _doping_entries(meta, left, right)
    sig["도핑"] = ("rel", [e[:7] for e in entries])
    sig["도핑(상자 위치)"] = ("geom", [e[7] for e in entries])
    # 게이트 겹침 = (source n+ 끝 − gate 시작, gate 끝 − drain n+ 시작)
    gate = contacts[roles["gate"]]["x"]
    boxes = [b for b in structure["doping"] if b["species"] == "donor"]
    source_end = max((b["x"][1] for b in boxes if 0.5 * sum(b["x"]) < 0.5 * (left + right)), default=None)
    drain_start = min((b["x"][0] for b in boxes if 0.5 * sum(b["x"]) >= 0.5 * (left + right)), default=None)
    sig["게이트 겹침"] = ("geom", None if source_end is None or drain_start is None
                      else (source_end - gate[0], gate[1] - drain_start))
    source, drain = (contacts[roles[name]] for name in ("source", "drain"))
    electrodes = {
        "source": (source["type"], *source["x"]),
        "drain": (drain["type"], right - drain["x"][0], right - drain["x"][1]),
    }
    if roles["body"] is not None:  # 3D 상자 구조는 body 전극이 없다(roles.body null)
        body = contacts[roles["body"]]
        electrodes["body"] = (body["type"], body["x"][0] - left, right - body["x"][1], body["y"])
    sig["전극"] = ("geom", electrodes)
    return sig, right - left


def _differences(a: tuple, b: tuple) -> list[str]:
    """두 계열 서명(`_signature`의 결과)이 다른 항목 이름. 바이어스 항목이 한쪽에 없으면 0 V로 본다."""
    names = []
    for name in dict.fromkeys([*a[0], *b[0]]):
        left = a[0].get(name, ("volt", 0.0) if name.endswith("바이어스") else None)
        right = b[0].get(name, ("volt", 0.0) if name.endswith("바이어스") else None)
        mode = (left or right)[0]
        scale = {"rel": 0.0, "volt": 1.0, "geom": max(a[1], b[1])}[mode]
        if left is None or right is None or not _same(left[1], right[1], scale):
            names.append(name)
    return names


def _q2(batch: _Batch) -> str | None:
    signatures = {label: _signature(run) for label, run in batch.runs.items()}
    labels = list(signatures)
    if len(labels) < 2:
        return None
    pairs = {(x, y): _differences(signatures[x], signatures[y]) for x in labels for y in labels if x < y}

    def diff(x: str, y: str) -> list[str]:
        return pairs[(x, y)] if x < y else pairs[(y, x)]

    # 가장 많은 자식과 같은 서명을 기준으로 삼는다(하나만 다른 자식을 다른 쪽이 아니라 그 하나로 짚으려고)
    ref = max(labels, key=lambda x: sum(1 for y in labels if y != x and not diff(x, y)))
    found = [f"{label}: {', '.join(diff(ref, label))}" for label in labels if label != ref and diff(ref, label)]
    if not found:
        return None
    return f"같은 소자 계열이 아니다(기준 {ref}와 다른 항목: " + "; ".join(found) + ")"


# 전제 Q1·Q3·Q4 -----------------------------------------------------------------------------


def _child_point(run: dict) -> tuple[float, float] | None:
    """자식 run.json이 선언한 (L, V_d). 상태와 상관없이 읽는다. 읽을 수 없으면 None이다(생략한 drain 바이어스는 0 V)."""
    try:
        sweeps, device = run["sweeps"], run["device"]
        if len(sweeps) != 1:
            return None
        length = _finite(device["L"])
        v_d = _finite((sweeps[0].get("bias") or {}).get(device["roles"]["drain"], 0.0))
    except (KeyError, TypeError, AttributeError):
        return None
    return None if length is None or v_d is None else (length, v_d)


def _by_voltage(points: list[tuple[float, str]]) -> list[tuple[float, list[str]]]:
    """(V_d, 레이블) 목록을 V_d 순으로 훑어 허용치(BIAS_TOLERANCE) 안의 값은 첫 값으로 묶는다."""
    groups: list[tuple[float, list[str]]] = []
    for v_d, label in sorted(points):
        if groups and v_d - groups[-1][0] <= BIAS_TOLERANCE:
            groups[-1][1].append(label)
        else:
            groups.append((v_d, [label]))
    return groups


def _q3(batch: _Batch) -> str | None:
    """(L, V_d)마다 자식 수를 센다. 상태와 상관없이 모든 자식을 세므로 실패한 자식이 중복을 지우지 못한다(E-12 Q3).

    V_d = V_DD는 L과 상관없이 하나여야 한다. run.json을 읽을 수 없는 자식은 (L, V_d)를 알 수 없어 세지 못한다.
    """
    points = {label: _child_point(run) for label, run in batch.runs.items()}
    placed = [(*point, label) for label, point in points.items() if point is not None]
    lengths = _distinct_lengths([*_lengths(batch.extraction), *(length for length, _, _ in placed)])
    problems = []
    v_dds: list[float] = []
    for length in lengths:
        groups = _by_voltage([(v_d, label) for child_l, v_d, label in placed if _same_length(child_l, length)])
        lin = [g for g in groups if abs(g[0] - LINEAR_DRAIN_VOLTAGE) <= BIAS_TOLERANCE]
        sat = [g for g in groups if g not in lin]
        v_dds += [v_d for v_d, _ in sat]
        for name, found in ((f"V_d = {LINEAR_DRAIN_VOLTAGE:g} V", lin), ("V_DD", sat)):
            if not found:
                problems.append(f"L = {_um(length):g} µm: {name} 자식이 없다")
        for v_d, labels in groups:
            if len(labels) > 1:
                problems.append(f"L = {_um(length):g} µm: V_d = {v_d:g} V 자식이 {len(labels)}개다({', '.join(sorted(labels))})")
    distinct = [v for v, _ in _by_voltage([(v, "") for v in v_dds])]
    if len(distinct) > 1:
        problems.append("V_DD가 둘 이상이다: " + ", ".join(f"{v:g} V" for v in distinct))
    if problems:
        return "L마다 V_d 0.05 V와 V_DD 자식이 하나씩이고 V_DD는 하나여야 한다(" + "; ".join(problems) + ")"
    return None


def _q4(batch: _Batch, card_id: str) -> str | None:
    extraction = batch.extraction
    lengths = _lengths(extraction)
    problems = []
    if not any(_same_length(length, REFERENCE_LENGTH) for length in lengths):
        problems.append("기준 L = 2 µm 자식이 없다")
    elif extraction.get("table") and (_finite(extraction.get("l_ref")) is None
                                      or not _same_length(extraction["l_ref"], REFERENCE_LENGTH)):
        problems.append(f"batch-extract.json l_ref가 2 µm가 아니다({extraction.get('l_ref')!r})")
    shorts = _chain(lengths)
    if len(shorts) < 2:
        problems.append(f"비교할 짧은 L 쌍이 없음(L ≤ 0.5 µm가 {len(shorts)}개, 서로 다른 L 둘 이상이어야 한다)")
    if card_id == "S4-1" and not any(_same_length(length, ONE_UM) for length in lengths):
        problems.append("L = 1 µm 자식이 없다")
    return "; ".join(problems) or None


def _assess(batch_dir: Path) -> tuple[_Batch | None, dict]:
    """배치를 읽고 전제 Q1…Q4를 따진다. Q1을 어기면 batch는 None이고 나머지는 평가하지 않는다."""
    skipped = "Q1 위반으로 평가하지 않았다"
    try:
        batch = _load(batch_dir)
    except ResultsError as exc:
        q1, batch = exc.reason, None
    else:
        q1 = next((f"MOSFET이 아닌 자식이 있다({label}: {run['device']['kind']})" for label, run in batch.runs.items()
                   if run.get("device", {}).get("kind", "mosfet") != "mosfet"), None)
    if q1 is not None or batch is None:
        return None, {"Q1": q1, "Q2": skipped, "Q3": skipped, "Q4": {card_id: skipped for card_id in CARDS_S4}}
    try:
        q2 = _q2(batch)
    except (KeyError, TypeError, ValueError, IndexError, StopIteration) as exc:
        q2 = f"run.json에서 소자 계열을 비교할 수 없다({type(exc).__name__}: {exc})"
    held = {"Q1": None, "Q2": q2, "Q3": _q3(batch), "Q4": {card_id: _q4(batch, card_id) for card_id in CARDS_S4}}
    return batch, held


def premises(batch_dir: str | Path) -> dict:
    """전제 Q1…Q4. 만족이면 None, 아니면 까닭. Q4는 카드별 `{카드: 까닭}`이다.

    배치 폴더(batch.json, batch-extract.json)와 자식 run.json만 읽는다. Q1을 어기면 나머지는 평가하지 않는다.
    """
    return _assess(Path(batch_dir))[1]


def _violations(held: dict, card_id: str) -> str | None:
    if held["Q1"] is not None:
        return f"배치를 읽을 수 없거나 MOSFET 배치가 아니다(Q1: {held['Q1']})"
    broken = [f"{name}: {held[name]}" for name in ("Q2", "Q3") if held[name] is not None]
    if held["Q4"][card_id] is not None:
        broken.append(f"Q4: {held['Q4'][card_id]}")
    return "같은 소자 계열 전제를 어겼다: " + "; ".join(broken) if broken else None


def _judged(card_id: str):
    """전제를 먼저 확인하고(어기면 해당 없음), 본문의 `_Verdict`를 해당 없음·판정 못 함 카드로 바꾼다."""

    def decorate(fn: Callable[[_Batch], tuple[bool | None, float | None, dict]]):
        @_card(card_id)
        @functools.wraps(fn)
        def judge(batch: _Batch | None, held: dict):
            broken = _violations(held, card_id)
            if broken is not None:
                return None, None, {"reason": broken}
            try:
                return fn(batch)
            except _Verdict as verdict:
                return verdict.passed, None, {"reason": verdict.reason}

        return judge

    return decorate


# 카드 ---------------------------------------------------------------------------------------


def _liu(batch: _Batch, lengths: list[float]) -> dict:
    """Liu 모형의 ΔV_th(L)(mV, 2 µm 기준)와 DIBL(mV/V). 판정에 쓰지 않는 참고값이다."""
    entry = _entry(batch.extraction, REFERENCE_LENGTH)
    label = None if entry is None else (entry.get("labels") or {}).get("lin")
    if label not in batch.runs:
        return {"error": "기준 L = 2 µm의 V_d = 0.05 V 자식 run.json이 없다"}
    inputs = liu_inputs(batch.runs[label])
    if "error" in inputs:
        return {"error": inputs["error"]}
    try:
        ref = liu_reference(REFERENCE_LENGTH, LINEAR_DRAIN_VOLTAGE, **inputs)
        rows = []
        for length in lengths:
            value = liu_reference(length, LINEAR_DRAIN_VOLTAGE, **inputs)
            rows.append({"l_um": _um(length), "dvth_mv": (value["dvth"] - ref["dvth"]) * 1e3,
                         "dibl_mv_per_v": value["dibl"]})
    except (ValueError, ZeroDivisionError, OverflowError) as exc:
        return {"error": f"Liu 값을 계산할 수 없다({type(exc).__name__}: {exc})"}
    return {"l_char_um": _um(ref["l"]), "rows": rows}


def _steps(chain: list[float], values: dict[float, float], sign: float) -> list[dict]:
    """이웃 쌍마다 sign × (값(L_k) − 값(L_{k+1}))."""
    return [{"l_um_from": _um(a), "l_um_to": _um(b), "step": sign * (values[a] - values[b])}
            for a, b in zip(chain, chain[1:], strict=False)]


@_judged("S4-1")
def card_s4_1(batch: _Batch):
    """ΔV_th(L) = V_th(L) − V_th(2 µm)(V_d 0.05 V). 짧은 L 이웃 쌍마다 감소 > 2 mV이고 |ΔV_th(1 µm)| ≤ 10 mV."""
    extraction = batch.extraction
    lengths = _lengths(extraction)
    chain = _chain(lengths)
    dvth = _need_values(extraction, [REFERENCE_LENGTH, ONE_UM, *chain], "dvth_lin", "V_th(V_d = 0.05 V)")
    dvth_mv = {length: value * 1e3 for length, value in dvth.items()}
    steps = _steps(chain, dvth_mv, 1.0)
    decreases = [s["step"] for s in steps]
    one_um = dvth_mv[ONE_UM]
    passed = all(d > MIN_TREND for d in decreases) and abs(one_um) <= LONG_CHANNEL_DVTH_MV
    value = min(decreases)
    return passed, value, {
        "table": [{"l_um": _um(e["L"]), "label": (e.get("labels") or {}).get("lin"), "vth_v": e.get("vth_lin"),
                   "dvth_mv": None if _finite(e.get("dvth_lin")) is None else e["dvth_lin"] * 1e3}
                  for e in extraction["table"]],
        "decreases_mv": [{"l_um_from": s["l_um_from"], "l_um_to": s["l_um_to"], "decrease_mv": s["step"]} for s in steps],
        "dvth_1um_mv": one_um,
        "liu": _liu(batch, [ONE_UM, *chain]),
        "limits": {"min_decrease_mv": MIN_TREND, "dvth_1um_mv": LONG_CHANNEL_DVTH_MV},
    }


@_judged("S4-2")
def card_s4_2(batch: _Batch):
    """DIBL(L)(mV/V). 짧은 L 이웃 쌍마다 증가 > 2 mV/V이고 DIBL(2 µm) ≤ 10 mV/V."""
    extraction = batch.extraction
    chain = _chain(_lengths(extraction))
    dibls = _need_values(extraction, [REFERENCE_LENGTH, *chain], "dibl", "DIBL")
    steps = _steps(chain, dibls, -1.0)
    increases = [s["step"] for s in steps]
    long_channel = dibls[REFERENCE_LENGTH]
    passed = all(i > MIN_TREND for i in increases) and long_channel <= LONG_CHANNEL_DIBL
    return passed, min(increases), {
        "table": [{"l_um": _um(e["L"]), "label": (e.get("labels") or {}).get("sat"), "dibl_mv_per_v": e.get("dibl")}
                  for e in extraction["table"]],
        "increases_mv_per_v": [{"l_um_from": s["l_um_from"], "l_um_to": s["l_um_to"], "increase_mv_per_v": s["step"]}
                               for s in steps],
        "dibl_2um_mv_per_v": long_channel,
        "liu": _liu(batch, [REFERENCE_LENGTH, *chain]),
        "limits": {"min_increase_mv_per_v": MIN_TREND, "dibl_2um_mv_per_v": LONG_CHANNEL_DIBL},
    }


def _half_vth(batch: _Batch, labels: dict[str, str]) -> dict[str, float]:
    """가장 짧은 L 두 자식의 mesh-half V_th. 없으면 해당 없음, 실패했거나 읽을 수 없으면 판정 못 함이다."""
    state: dict[str, str] = {}
    errors = []
    for kind, label in labels.items():
        run_dir = batch.path / batch.child_paths[label]
        error_file = run_dir / f"{MESH_HALF}.error.txt"
        children = batch.runs.get(label, {}).get("children") or []
        if error_file.is_file():
            state[kind] = "error"
            errors.append(f"{label}: {error_file.read_text(encoding='utf-8').strip()}")
        elif any(child.get("label") == MESH_HALF for child in children):
            state[kind] = "present"
        else:
            state[kind] = "absent"
    if errors:
        raise _Verdict(False, "판정 못 함(하위 실행 실패: " + "; ".join(errors) + ")")
    if set(state.values()) == {"absent"}:
        raise _Verdict(None, "--mesh-check 없이 돌린 배치(mesh-half 하위 실행이 없다)")
    if "absent" in state.values():
        lacking = [labels[kind] for kind, value in state.items() if value == "absent"]
        raise _Verdict(False, "판정 못 함(mesh-half 하위 실행이 없는 자식: " + ", ".join(lacking) + ")")
    values = {}
    for kind, label in labels.items():
        half_dir = batch.path / batch.child_paths[label] / MESH_HALF
        try:
            failure = _child_failure(load_run(half_dir))
            if failure is not None:
                raise _Verdict(False, f"판정 못 함(하위 실행 실패: {label}: {failure})")
            doc = load_extraction(half_dir)
            if len(doc["sweeps"]) != 1:
                raise ExtractionError(f"게이트 스윕이 {len(doc['sweeps'])}개다(1개여야 한다)")
            values[kind] = _number(doc, next(iter(doc["sweeps"])), "vth")
        except ResultsError as exc:
            raise _Verdict(False, f"판정 못 함({label}/{MESH_HALF}: {exc.reason})") from None
        except (ExtractionError, KeyError, TypeError) as exc:
            reason = str(exc).removeprefix(f"{half_dir / 'extract.json'}: ")
            raise _Verdict(False, f"판정 못 함({label}/{MESH_HALF}: {reason})") from None
    return values


@_judged("S4-3")
def card_s4_3(batch: _Batch):
    """가장 짧은 L의 두 자식과 mesh-half 비교(Q-S43). r_vth ≤ 0.1(두 V_d), r_dibl ≤ 0.1, 반분 값으로도 짧은 L 경향이 선다."""
    extraction = batch.extraction
    lengths = _lengths(extraction)
    chain = _chain(lengths)
    l_min = chain[-1]
    entry = _entry(extraction, l_min)
    labels = {} if entry is None else {k: v for k, v in (entry.get("labels") or {}).items() if v is not None}
    if set(labels) != {"lin", "sat"}:
        raise _unjudged(extraction, [l_min], "가장 짧은 L의 두 V_d 자식")
    half = _half_vth(batch, labels)
    v_dd = _finite(extraction.get("v_dd"))
    if v_dd is None:
        raise _Verdict(False, "판정 못 함(batch-extract.json v_dd가 유한한 수가 아니다)")
    ref = {kind: _need_values(extraction, [REFERENCE_LENGTH], f"vth_{kind}", f"V_th(2 µm, {kind})")[REFERENCE_LENGTH]
           for kind in ("lin", "sat")}
    base = {kind: _need_values(extraction, [l_min], f"vth_{kind}", f"V_th(L_min, {kind})")[l_min]
            for kind in ("lin", "sat")}
    dibl_base = dibl(base["lin"], base["sat"], v_dd, LINEAR_DRAIN_VOLTAGE)
    dibl_half = dibl(half["lin"], half["sat"], v_dd, LINEAR_DRAIN_VOLTAGE)
    if dibl_base == 0.0:
        raise _Verdict(False, "판정 못 함(기준 DIBL이 0이라 상대 차이가 정의되지 않는다)")
    denominators = {kind: abs(base[kind] - ref[kind]) for kind in ("lin", "sat")}
    zero = [kind for kind, value in denominators.items() if value == 0.0]
    if zero:
        raise _Verdict(False, "판정 못 함(V_th(L_min) − V_th(2 µm)이 0이라 상대 차이가 정의되지 않는다: "
                              + ", ".join(zero) + ")")
    d_vth = {kind: abs(half[kind] - base[kind]) for kind in ("lin", "sat")}
    r_vth = {kind: d_vth[kind] / denominators[kind] for kind in ("lin", "sat")}
    r_dibl = abs(dibl_half - dibl_base) / abs(dibl_base)
    # (c) S4-1·S4-2의 경향 조건을 L_min의 값만 반분 값으로 바꿔 다시 따진다
    dvth = _need_values(extraction, chain[:-1], "dvth_lin", "V_th(V_d = 0.05 V)")
    dibls = _need_values(extraction, chain[:-1], "dibl", "DIBL")
    dvth_mv = {length: value * 1e3 for length, value in dvth.items()}
    dvth_mv[l_min] = (half["lin"] - ref["lin"]) * 1e3
    dibls[l_min] = dibl_half
    decreases = [s["step"] for s in _steps(chain, dvth_mv, 1.0)]
    increases = [s["step"] for s in _steps(chain, dibls, -1.0)]
    holds = all(d > MIN_TREND for d in decreases) and all(i > MIN_TREND for i in increases)
    ratios = [r_vth["lin"], r_vth["sat"], r_dibl]
    passed = all(r <= MESH_TOLERANCE for r in ratios) and holds
    return passed, max(ratios) / MESH_TOLERANCE, {
        "l_min_um": _um(l_min), "labels": labels,
        "d_vth_mv": {kind: value * 1e3 for kind, value in d_vth.items()},
        "r_vth": r_vth,
        "dibl_base_mv_per_v": dibl_base, "dibl_half_mv_per_v": dibl_half, "r_dibl": r_dibl,
        "trend_with_half": {"holds": holds, "decrease_mv": decreases[-1], "increase_mv_per_v": increases[-1],
                            "decreases_mv": decreases, "increases_mv_per_v": increases},
        "tolerance": MESH_TOLERANCE,
    }


# 실행·기록 ----------------------------------------------------------------------------------


def run_cards_batch(batch_dir: str | Path) -> list[Card]:
    """배치 폴더를 읽어 카드 S4-1…S4-3을 만든다. 전제 Q1…Q4를 어기면 해당 없음, 값을 못 읽으면 판정 못 함이다."""
    batch, held = _assess(Path(batch_dir))
    return [card_s4_1(batch, held), card_s4_2(batch, held), card_s4_3(batch, held)]


def write_verify_batch(batch_dir: str | Path, cards: list[Card]) -> Path:
    """batch_dir/verify.json을 쓴다(UTF-8, NaN 없음, schema_version 1). 받은 cards를 그대로 쓰고 전제는 다시 읽어 적는다."""
    batch_dir = Path(batch_dir)
    doc = {
        "schema_version": SCHEMA_VERSION,
        "cards": [vars(c) for c in cards],
        "diagnostics": {"premises": premises(batch_dir), "extraction": "batch-extract.json"},
    }
    path = batch_dir / "verify.json"
    path.write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8")
    return path
