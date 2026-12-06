"""공통 결과 형식 loader. 형식 명세는 format.md(schema_version 1).

devsim 없이 numpy·json·csv만으로 읽는다. 형식이 어긋나면 ResultsError(path, reason)를 낸다.
status running인 실행도 읽히며 Run.meta["status"]로 드러난다.
"""

from __future__ import annotations

import csv
import json
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from opentcad.results.writer import CHECKPOINT_ARRAYS, KIND, SCHEMA_VERSION, SEQUENCE_COLUMNS, SOLVER_LOG_COLUMNS

_STATIC_KEYS = ("NetDoping", "Donors", "Acceptors")
_LOG_INT = ("attempt", "point", "iterations")  # 빈 칸 -> -1
_SEQUENCE_INT = ("step", "op_index", "iterations")
_LOG_FLOAT = ("bias", "step", "abs_error", "rel_error")  # 빈 칸 -> nan, inf·nan은 그대로


class ResultsError(Exception):
    """결과 디렉터리가 형식에 맞지 않을 때."""

    def __init__(self, path: Path | str, reason: str) -> None:
        self.path = Path(path)
        self.reason = reason
        super().__init__(f"{self.path}: {reason}")


@dataclass
class Region:
    name: str
    material: str
    coords: np.ndarray
    edges: np.ndarray
    elements: np.ndarray
    node_volume: np.ndarray
    edge_couple: np.ndarray
    edge_length: np.ndarray
    static: dict[str, np.ndarray]
    fixed_charge: np.ndarray | None = None  # 절연체 고정 전하 농도(cm^-3), mesh.npz에 키가 있을 때만


@dataclass
class Mesh:
    regions: dict[str, Region]
    contacts: dict[str, dict[str, np.ndarray]]


@dataclass
class Sweep:
    """run.json sweeps 항목 하나와 그 iv.csv. 읽기 항목(format.md "셀 읽기(read)")과 동작 시퀀스 항목은 스윕 전극이 없어
    ``contact``가 None이다."""

    name: str
    contact: str | None
    status: str
    failure: dict | None
    columns: dict[str, np.ndarray]


@dataclass
class Fields:
    meta: dict
    node: dict[str, dict[str, np.ndarray]]
    edge: dict[str, dict[str, np.ndarray]]


@dataclass
class Run:
    path: Path
    meta: dict
    mesh: Mesh
    sweeps: dict[str, Sweep] = field(default_factory=dict)

    @property
    def device(self) -> dict:
        """run.json device. 없는 옛 run.json은 1D 다이오드다."""
        return self.meta.get("device") or {"kind": "diode"}

    def fields(self, sweep: str, point: int) -> Fields:
        """점 하나의 필드를 읽는다(지연 로드)."""
        if sweep not in self.sweeps:
            raise ResultsError(self.path, f"스윕 {sweep}이 없다")
        fdir = next(s["fields_dir"] for s in self.meta["sweeps"] if s["name"] == sweep)
        path = self.path / fdir / f"{point:04d}.npz"
        if not path.is_file():
            raise ResultsError(path, "필드 파일이 없다")
        node: dict[str, dict[str, np.ndarray]] = {}
        edge: dict[str, dict[str, np.ndarray]] = {}
        node_names, edge_names = self.meta["fields"]["node"], self.meta["fields"]["edge"]
        try:
            with np.load(path, allow_pickle=False) as npz:
                if "meta" not in npz.files:
                    raise ResultsError(path, "필드 파일에 meta가 없다")
                try:
                    meta = json.loads(str(npz["meta"]))
                except ValueError as exc:
                    raise ResultsError(path, f"meta를 읽을 수 없다: {exc}") from None
                for key in npz.files:
                    if key == "meta":
                        continue
                    parts = key.split("/")
                    if len(parts) != 3:
                        raise ResultsError(path, f"필드 키 형식이 region/<영역>/<양>이 아니다: {key!r}")
                    _, rname, qname = parts
                    region = self.mesh.regions.get(rname)
                    if region is None:
                        raise ResultsError(path, f"모르는 영역의 필드: {rname}")
                    if qname in node_names:
                        target, length = node, len(region.coords)
                    elif qname in edge_names:
                        target, length = edge, len(region.edges)
                    else:
                        raise ResultsError(path, f"run.json fields에 없는 양: {qname}")
                    arr = npz[key]
                    if arr.shape != (length,):
                        raise ResultsError(path, f"배열 길이 불일치: {key} 모양 {arr.shape}, 기대 ({length},)")
                    target.setdefault(rname, {})[qname] = arr
        except ResultsError:
            raise
        except (zipfile.BadZipFile, EOFError, OSError, ValueError) as exc:
            raise ResultsError(path, f"필드 파일을 읽을 수 없다(손상된 npz): {type(exc).__name__}: {exc}") from None
        return Fields(meta=meta, node=node, edge=edge)

    def sequence_series(self, sweep: str) -> dict[str, np.ndarray]:
        """동작 시퀀스 항목의 걸음 시계열 ``<name>.seq.csv``를 열 이름 -> 배열로 읽는다(행 순서 그대로, format.md "동작 시퀀스").

        op는 문자열, step·op_index·iterations는 int64, 나머지는 float64다. 파일이 없거나 머리줄·칸 수·값이 틀리면 ResultsError다."""
        entry = next((s for s in self.meta["sweeps"] if s["name"] == sweep and "sequence" in s), None)
        if entry is None:
            raise ResultsError(self.path, f"스윕 {sweep}은 동작 시퀀스 항목이 아니다")
        path = self.path / entry["sequence"]["series"]
        if not path.is_file():
            raise ResultsError(path, "run.json이 가리키는 파일이 없다")
        with path.open(encoding="utf-8", newline="") as fh:
            rows = list(csv.reader(fh))
        if not rows or tuple(rows[0]) != SEQUENCE_COLUMNS:
            raise ResultsError(path, f"머리줄이 {','.join(SEQUENCE_COLUMNS)}가 아니다")
        body = rows[1:]
        for lineno, row in enumerate(body, start=2):
            if len(row) != len(SEQUENCE_COLUMNS):
                raise ResultsError(path, f"배열 길이 불일치: {lineno}번 줄 칸 수 {len(row)}, 머리줄 {len(SEQUENCE_COLUMNS)}")
        columns: dict[str, np.ndarray] = {}
        for j, name in enumerate(SEQUENCE_COLUMNS):
            values = [row[j] for row in body]
            try:
                if name == "op":
                    columns[name] = np.array(values, dtype=np.str_)
                elif name in _SEQUENCE_INT:
                    columns[name] = np.array([int(v) for v in values], dtype=np.int64)
                else:
                    columns[name] = np.array([float(v) for v in values], dtype=np.float64)
            except ValueError as exc:
                raise ResultsError(path, f"{name} 열을 읽을 수 없다: {exc}") from None
        return columns

    def checkpoint(self, sweep: str, index: int) -> dict[str, np.ndarray]:
        """동작 시퀀스 체크포인트 ``<name>.ckpt/<index>.npz``의 z·lambda·e_a 배열(format.md "동작 시퀀스")."""
        path = self.path / f"{sweep}.ckpt" / f"{index}.npz"
        if not path.is_file():
            raise ResultsError(path, "체크포인트 파일이 없다")
        try:
            with np.load(path, allow_pickle=False) as npz:
                if sorted(npz.files) != sorted(CHECKPOINT_ARRAYS):
                    raise ResultsError(path, f"배열이 {sorted(CHECKPOINT_ARRAYS)}가 아니다: {sorted(npz.files)}")
                arrays = {key: npz[key] for key in CHECKPOINT_ARRAYS}
        except ResultsError:
            raise
        except (zipfile.BadZipFile, EOFError, OSError, ValueError) as exc:
            raise ResultsError(path, f"체크포인트 파일을 읽을 수 없다(손상된 npz): {type(exc).__name__}: {exc}") from None
        if len({a.shape for a in arrays.values()}) != 1 or arrays["z"].ndim != 1:
            raise ResultsError(path, f"배열 길이 불일치: {({k: a.shape for k, a in arrays.items()})}")
        return arrays

    def solver_log(self) -> dict[str, np.ndarray]:
        """solver_log.csv를 열 이름 -> 배열로 읽는다(행 순서 그대로).

        sweep·contact·region·equation은 문자열(빈 칸 ""), attempt·point·iterations는 int64(빈 칸 -1),
        bias·step·abs_error·rel_error는 float64(빈 칸 nan), converged는 bool(총계 행만 값이 있고 빈 칸 = False).
        """
        path = self.path / "solver_log.csv"
        if not path.is_file():
            raise ResultsError(path, "solver_log.csv가 없다")
        with path.open(encoding="utf-8", newline="") as fh:
            rows = list(csv.reader(fh))
        if not rows or tuple(rows[0]) != SOLVER_LOG_COLUMNS:
            raise ResultsError(path, f"머리줄이 {','.join(SOLVER_LOG_COLUMNS)}가 아니다")
        body = rows[1:]
        for lineno, row in enumerate(body, start=2):
            if len(row) != len(SOLVER_LOG_COLUMNS):
                raise ResultsError(path, f"배열 길이 불일치: {lineno}번 줄 칸 수 {len(row)}, 머리줄 {len(SOLVER_LOG_COLUMNS)}")
        columns: dict[str, np.ndarray] = {}
        for j, name in enumerate(SOLVER_LOG_COLUMNS):
            values = [row[j] for row in body]
            try:
                if name in _LOG_INT:
                    columns[name] = np.array([int(v) if v else -1 for v in values], dtype=np.int64)
                elif name in _LOG_FLOAT:
                    columns[name] = np.array([float(v) if v else np.nan for v in values], dtype=np.float64)
                elif name == "converged":
                    if not set(values) <= {"true", "false", ""}:
                        raise ValueError(f"true·false가 아닌 값 {sorted(set(values) - {'true', 'false', ''})}")
                    columns[name] = np.array([v == "true" for v in values], dtype=np.bool_)
                else:
                    columns[name] = np.array(values, dtype=np.str_)
            except ValueError as exc:
                raise ResultsError(path, f"{name} 열을 읽을 수 없다: {exc}") from None
        return columns

    def child(self, label: str) -> Run:
        for entry in self.meta["children"]:
            if entry["label"] == label:
                return load_run(self.path / entry["path"])
        raise ResultsError(self.path, f"하위 실행 {label}이 없다")


def _load_mesh(path: Path, meta: dict) -> Mesh:
    mesh_path = path / meta["mesh"]["file"]
    if not mesh_path.is_file():
        raise ResultsError(mesh_path, "run.json이 가리키는 파일이 없다")
    regions: dict[str, Region] = {}
    contacts: dict[str, dict[str, np.ndarray]] = {}
    try:
        with np.load(mesh_path, allow_pickle=False) as npz:
            for entry in meta["mesh"]["regions"]:
                name = entry["name"]
                try:
                    get = {k: npz[f"region/{name}/{k}"] for k in
                           ("coords", "edges", "elements", "NodeVolume", "EdgeCouple", "EdgeLength", *_STATIC_KEYS)}
                except KeyError as exc:
                    raise ResultsError(mesh_path, f"배열이 없다: {exc.args[0]}") from None
                n_nodes, n_edges = entry["n_nodes"], entry["n_edges"]
                if get["coords"].ndim != 2 or len(get["coords"]) != n_nodes:
                    raise ResultsError(mesh_path, f"배열 길이 불일치: region/{name}/coords 모양 {get['coords'].shape}, n_nodes {n_nodes}")
                if get["edges"].shape != (n_edges, 2):
                    raise ResultsError(mesh_path, f"배열 길이 불일치: region/{name}/edges 모양 {get['edges'].shape}, n_edges {n_edges}")
                for key, length in (("NodeVolume", n_nodes), ("EdgeCouple", n_edges), ("EdgeLength", n_edges),
                                    *((k, n_nodes) for k in _STATIC_KEYS)):
                    if get[key].shape != (length,):
                        raise ResultsError(mesh_path, f"배열 길이 불일치: region/{name}/{key} 모양 {get[key].shape}, 기대 ({length},)")
                fixed_key = f"region/{name}/FixedCharge"
                fixed_charge = npz[fixed_key] if fixed_key in npz.files else None
                if fixed_charge is not None and fixed_charge.shape != (n_nodes,):
                    raise ResultsError(mesh_path, f"배열 길이 불일치: {fixed_key} 모양 {fixed_charge.shape}, 기대 ({n_nodes},)")
                regions[name] = Region(
                    name=name, material=entry["material"], coords=get["coords"], edges=get["edges"],
                    elements=get["elements"], node_volume=get["NodeVolume"], edge_couple=get["EdgeCouple"],
                    edge_length=get["EdgeLength"], static={k: get[k] for k in _STATIC_KEYS}, fixed_charge=fixed_charge)
            for entry in meta["mesh"]["contacts"]:
                per_region = {}
                for rname in entry["regions"]:
                    try:
                        per_region[rname] = npz[f"contact/{entry['name']}/{rname}/nodes"]
                    except KeyError as exc:
                        raise ResultsError(mesh_path, f"배열이 없다: {exc.args[0]}") from None
                contacts[entry["name"]] = per_region
    except ResultsError:
        raise
    except (zipfile.BadZipFile, EOFError, OSError, ValueError) as exc:
        raise ResultsError(mesh_path, f"mesh.npz를 읽을 수 없다(손상된 npz): {type(exc).__name__}: {exc}") from None
    return Mesh(regions=regions, contacts=contacts)


def _load_sweep(path: Path, entry: dict) -> Sweep:
    iv_path = path / entry["iv"]
    if not iv_path.is_file():
        raise ResultsError(iv_path, "run.json이 가리키는 파일이 없다")
    with iv_path.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh))
    if not rows:
        raise ResultsError(iv_path, "머리줄이 없다")
    header, body = rows[0], rows[1:]
    for lineno, row in enumerate(body, start=2):
        if len(row) != len(header):
            raise ResultsError(iv_path, f"배열 길이 불일치: {lineno}번 줄 칸 수 {len(row)}, 머리줄 {len(header)}")
    columns: dict[str, np.ndarray] = {}
    for j, name in enumerate(header):
        values = [row[j] for row in body]
        columns[name] = (np.array([int(v) for v in values], dtype=np.int64) if name == "point"
                         else np.array([float(v) for v in values], dtype=np.float64))
    if entry["status"] != "running" and entry["n_converged"] != len(body):
        raise ResultsError(iv_path, f"배열 길이 불일치: run.json n_converged {entry['n_converged']}, 행 수 {len(body)}")
    if "sequence" in entry:  # 동작 시퀀스 항목은 걸음 시계열 <name>.seq.csv가 있어야 한다
        series = path / entry["sequence"]["series"]
        if not series.is_file():
            raise ResultsError(series, "run.json이 가리키는 파일이 없다")
    return Sweep(name=entry["name"], contact=entry["contact"], status=entry["status"],
                 failure=entry["failure"], columns=columns)


def load_run(path: str | Path) -> Run:
    path = Path(path)
    meta_path = path / "run.json"
    if not meta_path.is_file():
        raise ResultsError(path, "run.json이 없다")
    try:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
    except ValueError as exc:
        raise ResultsError(path, f"run.json을 읽을 수 없다: {exc}") from None
    if not isinstance(meta, dict) or meta.get("kind") != KIND:
        raise ResultsError(path, f"run.json kind가 {KIND}가 아니다")
    if meta.get("schema_version") != SCHEMA_VERSION:
        raise ResultsError(path, f"지원하지 않는 schema_version {meta.get('schema_version')!r}(지원: {SCHEMA_VERSION})")
    try:
        mesh = _load_mesh(path, meta)
        sweeps = {e["name"]: _load_sweep(path, e) for e in meta["sweeps"]}
    except (KeyError, TypeError, ValueError) as exc:
        raise ResultsError(path, f"run.json 형식 오류: {type(exc).__name__}: {exc}") from None
    return Run(path=path, meta=meta, mesh=mesh, sweeps=sweeps)
