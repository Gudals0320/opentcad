"""공통 결과 형식 writer. 형식 명세는 format.md(schema_version 1).

실행 중 점이 풀릴 때마다 I-V 행과 solver_log 행을 바로 디스크에 쓴다(행마다 파일을 열어 덧붙이고 닫으므로
중간에 죽어도 그때까지의 결과가 남는다). run.json은 임시 파일에 쓴 뒤 os.replace로 바꿔 쓰므로
읽는 쪽이 반쯤 쓴 파일을 보지 않는다. numpy·json·csv·표준 라이브러리만 쓴다(devsim 불필요).
"""

from __future__ import annotations

import csv
import json
import os
import re
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

SCHEMA_VERSION = 1
KIND = "opentcad.run"

SOLVERS = ("devsim", "refsolver")
ROLES = ("primary", "reference-same-nodes", "reference-fine", "mesh-half")
CURRENT_METHODS = ("contact_current", "recombination_integral")

REQUIRED_META = ("name", "solver", "role", "dimension", "units", "current_method", "sweeps")
SWEEP_DECLARATION_KEYS = ("name", "contact", "from", "to", "step", "n_requested")

REGION_KEYS = (
    "coords", "edges", "elements", "NodeVolume", "EdgeCouple", "EdgeLength",
    "NetDoping", "Donors", "Acceptors",
)
# 있을 때만 쓰는 영역 노드 배열: 절연체 고정 전하 농도(0이 아닌 conc 전하 상자가 있는 영역). 없으면 mesh.npz 바이트 불변이다.
OPTIONAL_REGION_KEYS = ("FixedCharge",)
NODE_FIELDS = ("Potential", "Electrons", "Holes", "USRH", "Le")  # Le: density gradient를 켠 영역에만 있다(B-10)
EDGE_FIELDS = ("ElectronCurrent", "HoleCurrent", "ElectricField")

SOLVER_LOG_COLUMNS = (
    "sweep", "attempt", "point", "contact", "bias", "step", "converged",
    "iterations", "region", "equation", "abs_error", "rel_error",
)

# 동작 시퀀스 항목(format.md "동작 시퀀스")의 걸음 시계열 `<name>.seq.csv` 열(걸음마다 한 행)과 체크포인트 npz 배열.
# sequence 항목이 없는 실행에는 이 파일들이 없다.
SEQUENCE_COLUMNS = (
    "step", "op_index", "op", "t_op", "t_total", "dt", "v_gate", "q_start", "i_total", "i_end",
    "e_center", "e_max", "iterations",
)
CHECKPOINT_ARRAYS = ("z", "lambda", "e_a")

_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


def iv_columns(contacts: list[str]) -> list[str]:
    """iv.csv 열 이름. 전극마다 In·Ip·I를 이어 붙인다."""
    columns = ["point"] + [f"V_{c}" for c in contacts]
    for c in contacts:
        columns += [f"In_{c}", f"Ip_{c}", f"I_{c}"]
    return columns


def format_value(value: object) -> str:
    """CSV 한 칸. 실수는 .17g(왕복 정확), 불리언은 true/false, None은 빈 칸."""
    if value is None:
        return ""
    if isinstance(value, (bool, np.bool_)):
        return "true" if value else "false"
    if isinstance(value, (float, np.floating)):
        return format(float(value), ".17g")
    return str(value)


def _json_default(obj: object) -> object:
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, Path):
        return obj.as_posix()
    raise TypeError(f"JSON으로 쓸 수 없는 값: {type(obj).__name__}")


def _check_name(kind: str, name: str) -> None:
    if not _NAME_RE.match(name):
        raise ValueError(f"{kind} 이름 {name!r}은 {_NAME_RE.pattern} 꼴이어야 한다")


def register_children(parent_dir: str | Path, children: list[tuple[str, str | Path, str]]) -> None:
    """닫힌 실행 parent_dir의 run.json children에 (label, path, role) 하위 실행들을 한 번에 올린다(D-25).

    같은 label은 바꿔 넣는다. path는 parent_dir 기준 상대 경로. 임시 파일에 쓴 뒤 os.replace 한 번(원자적)이라
    여러 자식을 올리다 중간에 실패해도 run.json에는 일부만 남지 않는다. 열린 writer는 add_child를 쓴다.
    """
    for _, _, role in children:
        if role not in ROLES:
            raise ValueError(f"role은 {ROLES} 중 하나여야 한다: {role!r}")
    parent_dir = Path(parent_dir)
    run_json = parent_dir / "run.json"
    doc = json.loads(run_json.read_text(encoding="utf-8"))
    for label, path, role in children:
        entry = {"label": label, "path": Path(path).as_posix(), "role": role}
        doc["children"] = [c for c in doc["children"] if c["label"] != label] + [entry]
    tmp = parent_dir / "run.json.tmp"
    with tmp.open("w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, allow_nan=False, indent=2)
        fh.write("\n")
    os.replace(tmp, run_json)


def register_child(parent_dir: str | Path, label: str, path: str | Path, role: str) -> None:
    """닫힌 실행 parent_dir의 run.json children에 하위 실행 하나를 올린다(D-25). 같은 label은 바꿔 넣는다."""
    register_children(parent_dir, [(label, path, role)])


def _sequence_block(name: str, sequence: dict) -> dict:
    """run.json sweeps 항목의 ``sequence``: 선언(cell·start·ops·model)에 시계열 파일 이름과 빈 체크포인트 목록을 더한다.
    ``model.v0``(op마다 V_0 또는 null)가 선언에 없으면 null 목록으로 두고 finish_sweep이 채운다."""
    model = dict(sequence["model"])
    model.setdefault("v0", [None] * len(sequence["ops"]))
    return {**sequence, "model": model, "series": f"{name}.seq.csv", "checkpoints": []}


def _as_array(label: str, value: object, *, integer: bool = False) -> np.ndarray:
    arr = np.asarray(value, dtype=np.int64 if integer else None)
    if arr.dtype.kind not in "biuf":
        raise ValueError(f"{label}: 숫자 배열이어야 한다(dtype {arr.dtype})")
    return arr


class RunWriter:
    """한 실행 디렉터리를 쓴다. 생성 시 run.json을 status running으로 쓴다."""

    def __init__(self, path: Path, meta: dict) -> None:
        missing = [k for k in REQUIRED_META if k not in meta]
        if missing:
            raise ValueError(f"meta에 필요한 키가 없다: {missing}")
        for key, allowed in (("solver", SOLVERS), ("role", ROLES), ("current_method", CURRENT_METHODS)):
            if meta[key] not in allowed:
                raise ValueError(f"meta[{key!r}]={meta[key]!r}은 {allowed} 중 하나여야 한다")
        _check_name("실행", meta["name"])

        self.path = Path(path)
        self.path.mkdir(parents=True, exist_ok=True)
        self._t0 = time.perf_counter()
        self._meta = dict(meta)
        self._meta["provenance"] = dict(meta.get("provenance") or {})
        self._meta["provenance"].setdefault("created", datetime.now(timezone.utc).isoformat())
        self._status = "running"
        self._diagnostics = meta.get("diagnostics")
        self._geometry_check: dict | None = None
        self._children: list[dict] = []
        self._mesh_meta: dict | None = None
        self._contacts: list[str] = []
        self._sizes: dict[str, tuple[int, int]] = {}
        self._fields_seen: dict[str, set[str]] = {"node": set(), "edge": set()}
        self._sweeps: dict[str, dict] = {}
        self._points: dict[str, set[int]] = {}
        for decl in meta["sweeps"]:
            absent = [k for k in SWEEP_DECLARATION_KEYS if k not in decl]
            if absent:
                raise ValueError(f"스윕 선언에 필요한 키가 없다: {absent}")
            name = decl["name"]
            _check_name("스윕", name)
            if name in self._sweeps:
                raise ValueError(f"스윕 이름 중복: {name}")
            self._sweeps[name] = {
                **{k: decl[k] for k in SWEEP_DECLARATION_KEYS},
                "bias": decl.get("bias"),
                "segments": decl.get("segments"),
                **({"extract_vth_ss": False} if decl.get("extract_vth_ss", True) is False else {}),
                # 읽기 항목만(format.md "셀 읽기(read)"): 셀 결과 목록은 finish_sweep이 채운다. 스윕 항목에는 키가 없다
                **({"read": {**decl["read"], "results": []}} if decl.get("read") else {}),
                # 동작 시퀀스 항목만(format.md "동작 시퀀스"): 체크포인트 목록은 finish_sweep이 채운다. 다른 항목에는 키가 없다
                **({"sequence": _sequence_block(name, decl["sequence"])} if decl.get("sequence") else {}),
                "field_points": [],
                "n_converged": 0,
                "status": "running",
                "failure": None,
                "iv": f"{name}.iv.csv",
                "fields_dir": f"fields/{name}",
            }
            self._points[name] = set()

        self._log_path = self.path / "solver_log.csv"
        with self._log_path.open("w", encoding="utf-8", newline="") as fh:
            csv.writer(fh).writerow(SOLVER_LOG_COLUMNS)
        self._flush_meta()

    # run.json -------------------------------------------------------------

    def _flush_meta(self) -> None:
        m = self._meta
        doc = {
            "schema_version": SCHEMA_VERSION,
            "kind": KIND,
            "name": m["name"],
            "solver": m["solver"],
            "role": m["role"],
            "dimension": m["dimension"],
            "device": m.get("device"),
            "status": self._status,
            "units": m["units"],
            "current_method": m["current_method"],
            "precision": m.get("precision"),
            "solver_settings": m.get("solver_settings"),
            "parallel": m.get("parallel"),
            "temperature": m.get("temperature"),
            "parameters": m.get("parameters"),
            "structure": m.get("structure"),
            "mesh": self._mesh_meta,
            "fields": {k: sorted(v, key=(NODE_FIELDS + EDGE_FIELDS).index)
                       for k, v in self._fields_seen.items()},
            "sweeps": list(self._sweeps.values()),
            "children": self._children,
            "diagnostics": self._diagnostics,
            "provenance": m["provenance"],
        }
        if self._geometry_check is not None:  # 원통·전하 실행만(그 밖의 run.json에는 geometry_check 키가 없다)
            doc["geometry_check"] = self._geometry_check
        tmp = self.path / "run.json.tmp"
        with tmp.open("w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, allow_nan=False, indent=2, default=_json_default)
            fh.write("\n")
        os.replace(tmp, self.path / "run.json")

    # 입력·메쉬 ------------------------------------------------------------

    def write_input(self, text: str) -> None:
        (self.path / "input.yaml").write_text(text, encoding="utf-8")

    def write_mesh(
        self,
        regions: dict[str, dict[str, np.ndarray]],
        contacts: dict[str, dict[str, np.ndarray]],
        *,
        region_materials: dict[str, str],
        contact_types: dict[str, str],
    ) -> None:
        """mesh.npz를 쓴다. contacts의 순서가 iv.csv 전극 열 순서가 된다."""
        arrays: dict[str, np.ndarray] = {}
        region_meta = []
        for rname, data in regions.items():
            _check_name("영역", rname)
            if set(data) - set(OPTIONAL_REGION_KEYS) != set(REGION_KEYS):
                raise ValueError(f"영역 {rname}의 배열 키가 {sorted(REGION_KEYS)}(+선택 {OPTIONAL_REGION_KEYS})와 다르다: {sorted(data)}")
            coords = _as_array(f"{rname}/coords", data["coords"])
            if coords.ndim != 2:
                raise ValueError(f"{rname}/coords는 (N, dim) 배열이어야 한다")
            edges = _as_array(f"{rname}/edges", data["edges"], integer=True)
            if edges.ndim != 2 or edges.shape[1] != 2:
                raise ValueError(f"{rname}/edges는 (E, 2) 배열이어야 한다")
            n_nodes, n_edges = coords.shape[0], edges.shape[0]
            expected = {"NodeVolume": n_nodes, "NetDoping": n_nodes, "Donors": n_nodes,
                        "Acceptors": n_nodes, "EdgeCouple": n_edges, "EdgeLength": n_edges,
                        **{key: n_nodes for key in OPTIONAL_REGION_KEYS if key in data}}
            for key, length in expected.items():
                arr = _as_array(f"{rname}/{key}", data[key])
                if arr.shape != (length,):
                    raise ValueError(f"{rname}/{key}의 모양 {arr.shape}이 ({length},)와 다르다")
                arrays[f"region/{rname}/{key}"] = arr
            arrays[f"region/{rname}/coords"] = coords
            arrays[f"region/{rname}/edges"] = edges
            arrays[f"region/{rname}/elements"] = _as_array(f"{rname}/elements", data["elements"], integer=True)
            self._sizes[rname] = (n_nodes, n_edges)
            region_meta.append({"name": rname, "material": region_materials[rname],
                                "n_nodes": n_nodes, "n_edges": n_edges})
        contact_meta = []
        for cname, per_region in contacts.items():
            _check_name("전극", cname)
            for rname, nodes in per_region.items():
                if rname not in regions:
                    raise ValueError(f"전극 {cname}이 모르는 영역 {rname}을 가리킨다")
                arrays[f"contact/{cname}/{rname}/nodes"] = _as_array(
                    f"contact/{cname}/{rname}/nodes", nodes, integer=True)
            contact_meta.append({"name": cname, "type": contact_types[cname], "regions": list(per_region),
                                 "n_nodes": sum(len(nodes) for nodes in per_region.values())})
        np.savez(self.path / "mesh.npz", **arrays)
        self._contacts = list(contacts)
        self._mesh_meta = {"file": "mesh.npz", "regions": region_meta, "contacts": contact_meta}
        self._flush_meta()

    # 점별 기록 ------------------------------------------------------------

    def log_attempt(self, **row: object) -> None:
        unknown = set(row) - set(SOLVER_LOG_COLUMNS)
        if unknown:
            raise ValueError(f"solver_log에 없는 열: {sorted(unknown)}")
        with self._log_path.open("a", encoding="utf-8", newline="") as fh:
            csv.writer(fh).writerow([format_value(row.get(c)) for c in SOLVER_LOG_COLUMNS])

    def _iv_path(self, sweep: str) -> Path:
        path = self.path / self._sweeps[sweep]["iv"]
        if not path.exists():
            with path.open("w", encoding="utf-8", newline="") as fh:
                csv.writer(fh).writerow(iv_columns(self._contacts))
        return path

    def add_point(
        self,
        sweep: str,
        point: int,
        bias: dict[str, float],
        currents: dict[str, tuple[float, float, float]],
        fields: dict[str, dict[str, np.ndarray]],
    ) -> None:
        """수렴한 요청 점 하나를 쓴다. fields는 {영역: {양 이름: 배열}}(비어 있으면 npz를 만들지 않는다)."""
        if sweep not in self._sweeps:
            raise ValueError(f"선언하지 않은 스윕: {sweep}")
        if self._mesh_meta is None:
            raise ValueError("write_mesh 전에 점을 쓸 수 없다")
        if point in self._points[sweep]:
            raise ValueError(f"스윕 {sweep}의 점 {point}이 이미 쓰였다")
        if set(bias) != set(self._contacts) or set(currents) != set(self._contacts):
            raise ValueError(f"bias·currents의 전극이 {self._contacts}와 같아야 한다")

        staged, seen = self._stage_fields(fields)
        tmp = self._write_fields_tmp(sweep, point, bias, staged) if staged else None

        row = [point] + [bias[c] for c in self._contacts]
        for c in self._contacts:
            row += list(currents[c])
        try:
            with self._iv_path(sweep).open("a", encoding="utf-8", newline="") as fh:
                csv.writer(fh).writerow([format_value(v) for v in row])
        except BaseException:
            if tmp is not None:
                tmp.unlink(missing_ok=True)
            raise
        if tmp is not None:
            self._commit_fields(sweep, point, tmp, seen)
        self._points[sweep].add(point)
        self._sweeps[sweep]["n_converged"] = len(self._points[sweep])

    def add_fields(
        self, sweep: str, point: int, bias: dict[str, float], fields: dict[str, dict[str, np.ndarray]]
    ) -> None:
        """이미 쓴 점 하나에 필드 npz를 덧붙인다(점을 쓴 뒤에야 그 점이 필드 점으로 정해질 때). 형식은 add_point와 같다."""
        if sweep not in self._sweeps:
            raise ValueError(f"선언하지 않은 스윕: {sweep}")
        if point not in self._points[sweep]:
            raise ValueError(f"스윕 {sweep}의 점 {point}을 아직 쓰지 않았다")
        if point in self._sweeps[sweep]["field_points"]:
            raise ValueError(f"스윕 {sweep}의 점 {point}의 필드가 이미 쓰였다")
        staged, seen = self._stage_fields(fields)
        if not staged:
            raise ValueError("쓸 필드가 없다")
        self._commit_fields(sweep, point, self._write_fields_tmp(sweep, point, bias, staged), seen)

    def _stage_fields(
        self, fields: dict[str, dict[str, np.ndarray]]
    ) -> tuple[dict[str, np.ndarray], dict[str, set[str]]]:
        """필드를 검사하고 npz에 넣을 배열 {키: 배열}과 본 양 이름을 돌려준다(아무것도 쓰지 않는다)."""
        staged: dict[str, np.ndarray] = {}
        seen = {"node": set(), "edge": set()}
        for rname, quantities in fields.items():
            if rname not in self._sizes:
                raise ValueError(f"모르는 영역의 필드: {rname}")
            n_nodes, n_edges = self._sizes[rname]
            for qname, values in quantities.items():
                if qname in NODE_FIELDS:
                    kind, length = "node", n_nodes
                elif qname in EDGE_FIELDS:
                    kind, length = "edge", n_edges
                else:
                    raise ValueError(f"모르는 필드 양: {qname}")
                arr = _as_array(f"{rname}/{qname}", values)
                if arr.shape != (length,):
                    raise ValueError(f"{rname}/{qname}의 모양 {arr.shape}이 ({length},)와 다르다")
                staged[f"region/{rname}/{qname}"] = arr
                seen[kind].add(qname)
        return staged, seen

    def _write_fields_tmp(
        self, sweep: str, point: int, bias: dict[str, float], staged: dict[str, np.ndarray]
    ) -> Path:
        """필드를 `<k:04d>.npz.tmp`에 쓴다. 최종 이름은 _commit_fields가 os.replace로 붙인다."""
        fdir = self.path / self._sweeps[sweep]["fields_dir"]
        fdir.mkdir(parents=True, exist_ok=True)
        meta = json.dumps({"sweep": sweep, "point": point, "bias": bias},
                          ensure_ascii=False, allow_nan=False, default=_json_default)
        tmp = fdir / f"{point:04d}.npz.tmp"
        try:
            with tmp.open("wb") as fh:
                np.savez(fh, meta=np.array(meta), **staged)
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
        return tmp

    def _commit_fields(self, sweep: str, point: int, tmp: Path, seen: dict[str, set[str]]) -> None:
        os.replace(tmp, tmp.with_suffix(""))
        for kind in seen:
            self._fields_seen[kind] |= seen[kind]
        self._sweeps[sweep]["field_points"] = sorted({*self._sweeps[sweep]["field_points"], point})

    # 동작 시퀀스 ------------------------------------------------------------

    def _sequence(self, sweep: str) -> dict:
        if sweep not in self._sweeps:
            raise ValueError(f"선언하지 않은 스윕: {sweep}")
        if "sequence" not in self._sweeps[sweep]:
            raise ValueError(f"스윕 {sweep}은 동작 시퀀스 항목이 아니다")
        return self._sweeps[sweep]["sequence"]

    def _seq_path(self, sweep: str) -> Path:
        path = self.path / self._sequence(sweep)["series"]
        if not path.exists():
            with path.open("w", encoding="utf-8", newline="") as fh:
                csv.writer(fh).writerow(SEQUENCE_COLUMNS)
        return path

    def add_sequence_step(self, sweep: str, row: dict[str, object]) -> None:
        """동작 시퀀스 걸음 하나를 ``<name>.seq.csv``에 덧붙인다(실수는 .17g). row의 키는 SEQUENCE_COLUMNS와 같아야 한다."""
        path = self._seq_path(sweep)
        if set(row) != set(SEQUENCE_COLUMNS):
            raise ValueError(f"seq.csv 열이 {SEQUENCE_COLUMNS}와 다르다: {sorted(row)}")
        with path.open("a", encoding="utf-8", newline="") as fh:
            csv.writer(fh).writerow([format_value(row[c]) for c in SEQUENCE_COLUMNS])

    def add_checkpoint(self, sweep: str, index: int, arrays: dict[str, np.ndarray]) -> Path:
        """체크포인트 스냅샷 ``<name>.ckpt/<index>.npz``(z, lambda, e_a: 같은 길이의 1차원 배열)를 쓰고 경로를 돌려준다.

        임시 파일에 쓴 뒤 os.replace로 이름을 붙이므로 반쯤 쓴 npz가 남지 않는다. 같은 index를 두 번 쓰지 않는다.
        """
        self._sequence(sweep)
        if set(arrays) != set(CHECKPOINT_ARRAYS):
            raise ValueError(f"체크포인트 배열이 {CHECKPOINT_ARRAYS}와 다르다: {sorted(arrays)}")
        staged = {key: _as_array(f"체크포인트 {index}/{key}", arrays[key]) for key in CHECKPOINT_ARRAYS}
        if any(arr.ndim != 1 or arr.shape != staged["z"].shape for arr in staged.values()):
            raise ValueError(f"체크포인트 {index}의 배열은 같은 길이의 1차원이어야 한다: "
                             f"{ {key: arr.shape for key, arr in staged.items()} }")
        cdir = self.path / f"{sweep}.ckpt"
        cdir.mkdir(exist_ok=True)
        path = cdir / f"{index}.npz"
        if path.exists():
            raise ValueError(f"스윕 {sweep}의 체크포인트 {index}가 이미 쓰였다")
        tmp = cdir / f"{index}.npz.tmp"
        try:
            with tmp.open("wb") as fh:
                np.savez(fh, **staged)
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
        os.replace(tmp, path)
        return path

    def finish_sweep(
        self, name: str, status: str, failure: dict | None = None, read_results: list[dict] | None = None,
        *, checkpoints: list[dict] | None = None, v0: list[float | None] | None = None,
    ) -> None:
        """스윕(또는 읽기·동작 시퀀스 항목)을 닫는다. ``read_results``는 읽기 항목의 셀 결과 목록(run.json ``read.results``),
        ``checkpoints``·``v0``는 동작 시퀀스 항목의 체크포인트 목록(``sequence.checkpoints``)과 op마다의 V_0(``sequence.model.v0``)다.
        동작 시퀀스 항목은 걸음이 없어도 머리줄만 있는 ``<name>.seq.csv``를 남긴다."""
        if name not in self._sweeps:
            raise ValueError(f"선언하지 않은 스윕: {name}")
        if status not in ("ok", "failed"):
            raise ValueError(f"스윕 status는 ok 또는 failed여야 한다: {status!r}")
        if read_results is not None:
            if "read" not in self._sweeps[name]:
                raise ValueError(f"스윕 {name}은 읽기 항목이 아니라 셀 결과를 쓸 수 없다")
            self._sweeps[name]["read"]["results"] = read_results
        if "sequence" in self._sweeps[name]:
            sequence = self._sequence(name)
            if checkpoints is not None:
                sequence["checkpoints"] = checkpoints
            if v0 is not None:
                if len(v0) != len(sequence["ops"]):
                    raise ValueError(f"v0는 op마다 하나여야 한다(op {len(sequence['ops'])}개, v0 {len(v0)}개)")
                sequence["model"]["v0"] = list(v0)
            self._seq_path(name)
        elif checkpoints is not None or v0 is not None:
            raise ValueError(f"스윕 {name}은 동작 시퀀스 항목이 아니라 체크포인트·v0를 쓸 수 없다")
        self._iv_path(name)
        self._sweeps[name]["status"] = status
        self._sweeps[name]["failure"] = failure
        self._flush_meta()

    def add_child(self, label: str, path: str | Path, role: str) -> None:
        """하위 실행(ref/, ref-fine/)을 children에 올린다. path는 이 실행 디렉터리 기준 상대 경로."""
        if role not in ROLES:
            raise ValueError(f"role은 {ROLES} 중 하나여야 한다: {role!r}")
        self._children.append({"label": label, "path": Path(path).as_posix(), "role": role})
        self._flush_meta()

    def close(self, status: str, diagnostics: dict | None = None, geometry_check: dict | None = None) -> None:
        """실행을 닫는다. ``geometry_check``(소자 조립 뒤 기하 검사 값)가 있으면 run.json 끝에 같은 이름의 키로 쓴다."""
        if status not in ("ok", "failed"):
            raise ValueError(f"실행 status는 ok 또는 failed여야 한다: {status!r}")
        self._status = status
        if diagnostics is not None:
            self._diagnostics = diagnostics
        if geometry_check is not None:
            self._geometry_check = geometry_check
        self._meta["provenance"]["wall_time_s"] = time.perf_counter() - self._t0
        self._flush_meta()
