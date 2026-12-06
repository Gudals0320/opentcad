"""접합형 NAND 스트링(원통 2D) 구조 생성기: 셀 템플릿과 스트링 규칙에서 구조 YAML을 만든다.

유도 노트: string.md(식 S1–S6, 읽기 규칙 식 S9). 길이 인자는 nm(float), 도핑·전하는 cm^-3, 전압은 V이고, 구조 YAML에는 단위를 붙여 쓴다.
devsim을 import하지 않는다. verify.analytic(자기 전하 ΔV_th)에 의존하므로 structure/ 밖의 패키지에 둔다.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from collections.abc import Sequence
from pathlib import Path
from typing import Literal

import numpy as np
import yaml
from scipy.linalg import eigh_tridiagonal

from opentcad.physics.params import CONSTANTS, MATERIALS
from opentcad.structure import Structure, validate_structure
from opentcad.structure.mesh import axis_nodes
from opentcad.verify.analytic import dvth_cylindrical

NM = 1e-7  # cm
_REL = 1e-9  # 길이 정수배 판정의 상대 허용
MACARONI_VTH0 = -0.2898  # V, 지움 단일 셀 V_th(string.md 표 S5-1)
DECAY_CELLS = 4000  # 식 S4 유한 체적 칸 수


@dataclass(frozen=True)
class Layer:
    name: str
    material: str
    r_in: float
    r_out: float


@dataclass(frozen=True)
class ZMesh:
    style: Literal["ladder", "m1"] = "ladder"
    fine_w: float = 10.0
    fine_p: float = 0.5
    ladder_cells: int = 8
    p_max: float = 4.0
    end_p: float = 2.0  # m1만
    mid_p: float = 1.0  # m1만


_MACARONI_LAYERS = (
    Layer("core", "SiO2", 0.0, 15.0),
    Layer("ch", "Si", 15.0, 25.0),
    Layer("tox", "SiO2", 25.0, 30.0),
    Layer("nit", "Si3N4", 30.0, 36.0),
    Layer("box", "SiO2", 36.0, 44.0),
)


@dataclass(frozen=True)
class CellTemplate:
    layers: tuple[Layer, ...] = _MACARONI_LAYERS
    channel: str = "ch"
    trap: str = "nit"
    x_mesh: tuple[tuple[float, float], ...] = ((0, 1), (15, 0.2), (20, 0.5), (25, 0.1), (30, 0.25), (36, 0.25), (44, 0.5))
    wl_length: float = 30.0
    spacing: float = 30.0
    end_length: float = 100.0
    body_acceptor: float = 1e17
    junction_donor: float = 1e20
    junction: Literal["sym", "edge"] = "sym"
    z_mesh: ZMesh = field(default_factory=ZMesh)
    vth0: float = MACARONI_VTH0
    pass_coupling: float = 0.15  # 1/V, 식 S5
    models: tuple[str, ...] = ("poisson", "continuity", "srh", "mobility.constant")
    temperature: float = 300.0

    def layer(self, name: str) -> Layer:
        return next(layer for layer in self.layers if layer.name == name)


MACARONI = CellTemplate()


@dataclass(frozen=True)
class StringRule:
    n_wl: int
    charges: tuple[float, ...]
    selected: int
    pass_bias: float = 6.0
    drain_bias: float = 0.05
    sweep: tuple[float, float, float] | None = None  # (from, to, step) V, None이면 식 S6
    name: str | None = None
    wl_names: tuple[str, ...] | None = None
    read: tuple[int, ...] | None = None  # 읽을 WL 번호(읽는 차례). 주면 solve가 읽기 항목 하나다(식 S9)
    at: tuple[float, ...] | None = None  # V_read 목록(V, 오름차순). 읽기 규칙에서만, solve read.at(식 S11)


def _cells(length: float, p: float) -> int | None:
    """length가 p의 양의 정수배면 칸 수, 아니면 None."""
    n = round(length / p)
    return n if n >= 1 and abs(n * p - length) <= _REL * length else None


def _check(t: CellTemplate, r: StringRule) -> None:
    z = t.z_mesh
    problems = []
    if not 1 <= r.n_wl <= 8:
        problems.append(f"WL 수 {r.n_wl}은 1–8이어야 한다")
    if len(r.charges) != r.n_wl:
        problems.append(f"charges 길이 {len(r.charges)}가 WL 수 {r.n_wl}와 다르다")
    if not 0 <= r.selected < r.n_wl:
        problems.append(f"선택 WL {r.selected}가 0–{r.n_wl - 1} 밖이다")
    for label, v in (("wl_length", t.wl_length), ("spacing", t.spacing), ("end_length", t.end_length)):
        if _cells(v, z.fine_p) is None:
            problems.append(f"{label} {v:g} nm가 fine_p {z.fine_p:g} nm의 양의 정수배가 아니다")
    if t.spacing < 2 * z.fine_p:
        problems.append(f"spacing {t.spacing:g} nm가 2·fine_p보다 작다")
    if t.end_length < z.fine_w:
        problems.append(f"end_length {t.end_length:g} nm가 fine_w {z.fine_w:g} nm보다 작다")
    if r.wl_names is not None and (len(r.wl_names) != r.n_wl or len(set(r.wl_names)) != r.n_wl):
        problems.append(f"wl_names {r.wl_names}는 서로 다른 이름 {r.n_wl}개여야 한다")
    if r.read is not None:
        if not r.read or len(set(r.read)) != len(r.read) or not all(0 <= k < r.n_wl for k in r.read):
            problems.append(f"read {r.read}는 0–{r.n_wl - 1} 안의 서로 다른 WL 번호여야 한다")
        elif r.selected != r.read[0]:
            problems.append("read 규칙의 selected는 read[0]이어야 한다")
        if r.sweep is not None:
            problems.append("read 규칙에는 sweep을 줄 수 없다")
    if r.at is not None:
        if r.read is None:
            problems.append("at은 read 규칙에서만 줄 수 있다")
        if not r.at or any(b <= a for a, b in zip(r.at, r.at[1:])):
            problems.append(f"at {r.at}는 비어 있지 않은 엄격한 오름차순이어야 한다")
    if z.style == "m1" and r.n_wl != 1:
        problems.append(f"z 메쉬 m1은 WL 하나만 받는다(WL {r.n_wl})")
    if problems:
        raise ValueError("; ".join(problems))


def _wl_names(r: StringRule) -> tuple[str, ...]:
    return r.wl_names or tuple(f"wl{k}" for k in range(r.n_wl))


def rule_name(t: CellTemplate, r: StringRule) -> str:
    pattern = "".join("p" if c != 0 else "e" for c in r.charges)
    kind = ("vread" if r.at is not None else "read") if r.read is not None else f"c{r.selected}"
    return r.name or f"string{r.n_wl}-s{t.spacing:g}-{kind}-{pattern}"


def z_layout(t: CellTemplate, r: StringRule) -> dict:
    """WL 구간, n+ 상자, 전체 길이(nm). 식 S1 배치, 식 S3 대칭 접합."""
    _check(t, r)
    wl, s, end = t.wl_length, t.spacing, t.end_length
    wls = [(end + k * (wl + s), end + k * (wl + s) + wl) for k in range(r.n_wl)]
    total = wls[-1][1] + end
    upper = [(wls[k][1], wls[k + 1][0]) for k in range(r.n_wl - 1)] + [(wls[-1][1], total)]
    shift = t.z_mesh.fine_p if t.junction == "sym" else 0.0  # (식 S3)
    nplus = [(0.0, end)] + [(a + shift, b) for a, b in upper]
    return {"wls": wls, "nplus": nplus, "total": total}


def _ladder(z: ZMesh, length: float, fold: bool) -> list[tuple[float, float]]:
    """WL 끝(오프셋 0)에서 바깥으로 (오프셋, spacing) 선(식 S2). fold면 length는 간격의 절반이고 마지막 블록이 가운데를 건넌다."""
    p = z.fine_p
    if length <= z.fine_w * (1 + _REL):
        span = 2 * length if fold else length
        if _cells(span, p) is None:
            raise ValueError(f"미세 구간 길이 {span:g} nm가 fine_p {p:g} nm의 정수배가 아니다")
        return [(0.0, p)] if fold else [(0.0, p), (length, p)]
    lines = [(0.0, p), (z.fine_w, p)]
    start = pos = z.fine_w  # 마지막 균일 블록의 시작
    while p < z.p_max:
        q, step = 2 * p, 1.5 * p  # 전환은 길이 1.5p의 한 칸(get_points의 xl + sl > xh − sh 갈래)
        if pos + step + z.ladder_cells * q > length:
            break
        pos += step
        start, p = pos, q
        pos += z.ladder_cells * q
        lines += [(start, q), (pos, q)]
    if lines[-1][0] > start:
        lines.pop()  # 남은 길이는 마지막 균일 블록에 합친다
    span = 2 * (length - start) if fold else length - start
    if start == z.fine_w:
        if _cells(span, p) is None:
            raise ValueError(f"미세 구간 밖 길이 {span:g} nm가 fine_p {p:g} nm의 정수배가 아니고 사다리도 만들 수 없다")
        last = p
    else:
        last = span / max(1, round(span / p))  # 정수 칸이 되게 블록 시작 선 간격을 다시 정한다
        lines[-1] = (start, last)
    return lines if fold else [*lines, (length, last)]


def z_mesh_lines(t: CellTemplate, r: StringRule) -> list[tuple[float, float]]:
    """z(y) 메쉬 선 (위치, spacing) nm, 위치 순(식 S2)."""
    lay = z_layout(t, r)
    wls, total, z = lay["wls"], lay["total"], t.z_mesh
    if z.style == "m1":
        (a, b), = wls
        return [(0.0, z.end_p), (a, z.fine_p), ((a + b) / 2, z.mid_p), (b, z.fine_p), (total, z.end_p)]
    out: dict[float, float] = {}
    for off, p in _ladder(z, wls[0][0], fold=False):
        out[round(wls[0][0] - off, 9)] = p
    for k, (a, b) in enumerate(wls):
        out[round(a, 9)] = out[round(b, 9)] = z.fine_p
        if k < len(wls) - 1:
            c = wls[k + 1][0]
            for off, p in _ladder(z, (c - b) / 2, fold=True):  # 간격 가운데에서 거울로 접는다
                out[round(b + off, 9)] = out[round(c - off, 9)] = p
    for off, p in _ladder(z, total - wls[-1][1], fold=False):
        out[round(wls[-1][1] + off, 9)] = p
    return sorted(out.items())


def _outer_layers(t: CellTemplate) -> list[Layer]:
    """채널 바깥 층(채널 r_out부터 마지막 층까지)."""
    edge = t.layer(t.channel).r_out
    return [layer for layer in t.layers if layer.r_in >= edge]


def _eps(material: str) -> float:
    return MATERIALS[material]["eps_r"].default * CONSTANTS["eps_0"].value  # F/cm


def decay_length(t: CellTemplate, cells: int = DECAY_CELLS) -> float:
    """채널 바깥 스택의 가장 느린 반경 모드 감쇠 길이 λ(nm), 식 S4."""
    outer = _outer_layers(t)
    r = np.linspace(outer[0].r_in, outer[-1].r_out, cells + 1) * NM
    h = r[1] - r[0]
    mid = 0.5 * (r[:-1] + r[1:])
    tops = np.array([layer.r_out * NM for layer in outer])
    eps = np.array([_eps(layer.material) for layer in outer])[np.minimum(np.searchsorted(tops, mid), len(outer) - 1)]
    flux = eps * mid / h  # 변 i−1/2의 계수(식 S4b)
    right = np.append(flux[1:], 0.0)  # 바깥 끝 R′ = 0
    diag = flux + right
    weight = 0.5 * h * (eps * r[1:] + np.append(eps[1:] * r[1:-1], 0.0))  # 노드 셀의 ε·r 부피(식 S4b)
    scale = 1.0 / np.sqrt(weight)
    mu = eigh_tridiagonal(diag * scale**2, -right[:-1] * scale[:-1] * scale[1:], eigvals_only=True,
                          select="i", select_range=(0, 0))[0]
    return float(1.0 / math.sqrt(mu) / NM)


def dvth_self(t: CellTemplate, conc: float) -> float:
    """질화막 상자 conc(cm^-3)가 옮기는 V_th(V): fixed_charge.md 식 5를 템플릿 층(cm)에 적용(식 S5의 ΔV_cyl)."""
    trap, outer = t.layer(t.trap), _outer_layers(t)
    layers = [(layer.r_in * NM, layer.r_out * NM, _eps(layer.material)) for layer in outer]
    return dvth_cylindrical(conc, trap.r_in * NM, trap.r_out * NM, layers, outer[-1].r_out * NM)


def vth_estimate(t: CellTemplate, r: StringRule, k: int | None = None) -> float:
    """셀 k(기본 선택 WL)의 V_th 어림(V), 식 S5."""
    _check(t, r)
    k = r.selected if k is None else k
    neighbours = [j for j in (k - 1, k + 1) if 0 <= j < r.n_wl]
    fringe = len(neighbours) * r.pass_bias * math.exp(-t.spacing / decay_length(t))
    return t.vth0 + dvth_self(t, r.charges[k]) - t.pass_coupling * fringe


def sweep_window(t: CellTemplate, r: StringRule) -> tuple[float, float, float]:
    """선택 WL 스윕 (from, to, step) V, 식 S6."""
    start = round(vth_estimate(t, r) - 0.3, 2)
    return start, round(start + 0.6, 2), 0.01


def _q(v: float) -> str:
    return f"{v:.12g} nm"


def _span(a: float, b: float) -> list[str]:
    return [_q(a), _q(b)]


def _solve(t: CellTemplate, r: StringRule, names: tuple[str, ...]) -> dict:
    """solve 항목 하나: 읽기 규칙이면 모든 WL 통과 + 셀별 시작점(식 S9), 아니면 선택 WL 스윕(식 S6)."""
    if r.read is not None:
        bias = {name: f"{r.pass_bias:g} V" for name in names}
        bias["drain"] = f"{r.drain_bias:g} V"
        starts = [round(vth_estimate(t, r, k) - 0.3, 2) + 0.0 for k in r.read]  # 식 S9(+0.0: −0 표기 없음)
        read = {"cells": [names[k] for k in r.read], "start": [f"{v:g} V" for v in starts]}
        if r.at is not None:
            read["at"] = [f"{v:g} V" for v in r.at]  # 식 S11
        return {"name": "read", "bias": bias, "read": read}
    start, stop, step = r.sweep or sweep_window(t, r)
    bias = {names[k]: f"{r.pass_bias:g} V" for k in range(r.n_wl) if k != r.selected}
    bias["drain"] = f"{r.drain_bias:g} V"
    return {"name": "idvg", "bias": bias, "sweep": {"contact": names[r.selected], "from": f"{start:g} V",
                                                 "to": f"{stop:g} V", "step": f"{step * 1000:g} mV"}}


def string_raw(t: CellTemplate, r: StringRule) -> dict:
    """구조 YAML 값(dict, 손 파일과 같은 키 순서). 식 S1 배치, S2 메쉬, S3 접합, S6 스윕 또는 S9 읽기."""
    lay = z_layout(t, r)
    wls, total = lay["wls"], lay["total"]
    names, ch, trap = _wl_names(r), t.layer(t.channel), t.layer(t.trap)
    gate_r = t.layers[-1].r_out
    body = {"region": ch.name, "species": "acceptor", "profile": "uniform", "conc": t.body_acceptor,
            "x": _span(ch.r_in, ch.r_out), "y": _span(0, total)}
    return {
        "name": rule_name(t, r),
        "dimension": 2,
        "coordinates": "cylindrical",
        "temperature": f"{t.temperature:g} K",
        "device": {"kind": "mosfet", "channel": "n", "gate": names[r.selected], "source": "source", "drain": "drain"},
        "mesh": {
            "x": [{"at": _q(a), "spacing": _q(p)} for a, p in t.x_mesh],
            "y": [{"at": _q(a), "spacing": _q(p)} for a, p in z_mesh_lines(t, r)],
        },
        "regions": [{"name": layer.name, "material": layer.material, "x": _span(layer.r_in, layer.r_out),
                     "y": _span(0, total)} for layer in t.layers],
        "doping": [body] + [{"region": ch.name, "species": "donor", "profile": "uniform", "conc": t.junction_donor,
                             "x": _span(ch.r_in, ch.r_out), "y": _span(a, b)} for a, b in lay["nplus"]],
        "charges": [{"region": trap.name, "x": _span(trap.r_in, trap.r_out), "y": _span(a, b), "conc": float(c)}
                    for (a, b), c in zip(wls, r.charges, strict=True)],
        "contacts": [{"name": n, "type": "oxide", "x": _q(gate_r), "y": _span(a, b)} for n, (a, b) in zip(names, wls, strict=True)]
        + [{"name": "source", "type": "ohmic", "x": _span(ch.r_in, ch.r_out), "y": _q(0)},
           {"name": "drain", "type": "ohmic", "x": _span(ch.r_in, ch.r_out), "y": _q(total)}],
        "physics": {"models": list(t.models)},
        "solve": [_solve(t, r, names)],
    }


def _header(t: CellTemplate, r: StringRule, raw: dict) -> str:
    stack = ", ".join(f"{x.name} {x.material} {x.r_in:g}–{x.r_out:g}" for x in t.layers)
    v_est = vth_estimate(t, r)
    step = raw["solve"][0]
    if r.read is not None:
        estimates = ", ".join(f"{vth_estimate(t, r, k):.4f}" for k in r.read)
        window = (f"읽기: 셀 {step['read']['cells']} 차례, 시작 {step['read']['start']}"
                  f" (식 S9: start_k = round(V_est(k) − 0.3, 2), V_est(k) = [{estimates}] V, 셀마다 새 소자 재시작).")
        if r.at is not None:
            window += f" V_read(식 S11): {step['read']['at']}."
    else:
        source = "규칙이 준 값" if r.sweep else "식 S6: from = round(V_est − 0.3, 2), to = from + 0.6 V"
        window = f"스윕: from {step['sweep']['from']}, to {step['sweep']['to']}, step {step['sweep']['step']} ({source})."
    n_x = len(axis_nodes([(a * NM, p * NM) for a, p in t.x_mesh]))
    n_y = len(axis_nodes([(a * NM, p * NM) for a, p in z_mesh_lines(t, r)]))
    lines = [
        "접합형 NAND 스트링(원통 2D, opentcad.multicell.string 생성). 좌표: x = r(축 x = 0), y = z. 길이 nm.",
        f"템플릿: 층 {stack} nm, WL {t.wl_length:g} nm, 간격 {t.spacing:g} nm, 끝 n+ {t.end_length:g} nm,",
        f"  몸체 acceptor {t.body_acceptor:g}, n+ donor {t.junction_donor:g} cm^-3, 접합 {t.junction}, z 메쉬 {t.z_mesh.style}.",
        f"규칙: WL {r.n_wl}, 질화막 전하 {list(r.charges)} cm^-3, 선택 {raw['device']['gate']}, 통과 {r.pass_bias:g} V,"
        f" 드레인 {r.drain_bias:g} V.",
        f"V_est(식 S5) = {v_est:.4f} V: vth0 {t.vth0:g} V + ΔV_cyl {dvth_self(t, r.charges[r.selected]) + 0.0:.4f} V"
        f" − {t.pass_coupling:g}/V·Σ V_pass·exp(−s/λ), λ = {decay_length(t):.2f} nm.",
        window,
        f"노드 수: x {n_x} × y {n_y}.",
    ]
    return "".join(f"# {line}\n" for line in lines)


def string_yaml(t: CellTemplate, r: StringRule) -> str:
    raw = string_raw(t, r)
    return _header(t, r, raw) + yaml.safe_dump(raw, allow_unicode=True, sort_keys=False)


def string_structure(t: CellTemplate, r: StringRule) -> Structure:
    return validate_structure(string_raw(t, r), rule_name(t, r))


def write_batch(out_dir: Path, children: Sequence[tuple[CellTemplate, StringRule]], *, name: str, keys: dict) -> Path:
    """자식 ``<규칙 이름>.yaml``과 목록 ``<name>.yaml``(batch_version 1, children 뒤 ``keys``)을 쓰고 목록 경로를 돌려준다."""
    labels = [rule_name(t, r) for t, r in children]
    if len(set(labels)) != len(labels):
        raise ValueError(f"규칙 이름이 겹친다: {labels}")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for label, (t, r) in zip(labels, children, strict=True):
        (out_dir / f"{label}.yaml").write_text(string_yaml(t, r), encoding="utf-8")
    batch = {"batch_version": 1, "name": name, "children": [f"{label}.yaml" for label in labels], **keys}
    path = out_dir / f"{name}.yaml"
    path.write_text(yaml.safe_dump(batch, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return path


def write_string_batch(
    out_dir: Path, t: CellTemplate, rules: list[StringRule], *, name: str, interference: dict | None = None
) -> Path:
    """한 템플릿의 스트링 규칙들로 ``write_batch``(주면 ``interference`` 키)."""
    keys = {} if interference is None else {"interference": interference}
    return write_batch(out_dir, [(t, r) for r in rules], name=name, keys=keys)
