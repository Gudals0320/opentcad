"""합성 나노 배치 폴더 도우미(devsim 없음, `_batch_synth.py` 꼴). 계획 m6-nano 할 일 11의 S6 추출·카드·리포트 시험이 같이 쓴다.

자식마다 3D 상자 모드 run 폴더(run.json device.geometry "box"·center, 텐서 격자 칸마다 사면체 6개)를 RunWriter로 쓰고
extract.json은 `write_extraction`이 만든다. 전류는 점 0(열평형) ±floor, 점 k ≥ 1은 I_d = I_crit · 10^((V_g − V_th)/S)
(I_crit = 1e-7 A × W_eff/L)라 §0.8 정전류법 V_th·SS가 입력 V_th·S와 같다. long 자식의 스윕 끝 필드는 채널 가운데 x·z 선의
n(y) = N0 × 배수(PROFILE_OFF·PROFILE_DG)이고 나머지 노드는 N0다. 시험의 기대값은 이 입력과 정의 식에서 다시 계산한다.
"""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np

from opentcad.results import RunWriter, write_batch_meta
from opentcad.results.extraction import critical_current, write_extraction

ROOT = Path(__file__).resolve().parent.parent
TINY_BOX = ROOT / "tests" / "data" / "stage6" / "tiny-box-gaa.yaml"
NM = 1e-7  # cm
W_EFF = 2 * (3.0 + 4.0) * NM  # tiny-box-gaa Si 단면 3 nm × 4 nm의 GAA W_eff = 2(T + W)
V_LIN = 0.05
V_DD = 0.7
FLOOR = 1e-20
N0 = 1e18
CONTACTS = ("gate", "source", "drain")
# 격자(cm): 채널 가운데 선은 x = XS[1], z = ZS[1]이고 y는 계면(YS[0])에서 가운데(YS[2])를 지나 반대쪽 계면까지다.
XS = np.array([0.0, 15.0, 30.0]) * NM
YS = np.array([1.0, 2.0, 2.5, 3.0, 4.0]) * NM
ZS = np.array([1.0, 3.0, 5.0]) * NM
CENTER = [float(XS[1]), float(YS[2]), float(ZS[1])]
PROFILE_OFF = (5.0, 4.0, 3.0, 4.0, 5.0)  # 끔: 계면이 가장 크다(봉우리 깊이 0)
PROFILE_DG = (1.0, 3.0, 2.0, 3.0, 1.0)  # 켬: 계면 n이 1/5, 봉우리는 YS[1](계면에서 1 nm)

LONG = {"off": "gaa-L1000.lin", "dg": "gaa-L1000-dg.lin"}
SHORTS = (("gaa-L20", "gaa-L20.lin", "gaa-L20.sat"), ("fin-L20", "fin-L20.lin", "fin-L20.sat"))


def _kuhn(xs, ys, zs) -> dict[str, np.ndarray]:
    """텐서 격자 칸마다 사면체 6개(꼭짓점 (0,0,0)에서 (1,1,1)로 축을 하나씩 더해 가는 길)."""
    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
    coords = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)
    index = np.arange(len(coords)).reshape(len(xs), len(ys), len(zs))
    tets = []
    for i, j, k in itertools.product(range(len(xs) - 1), range(len(ys) - 1), range(len(zs) - 1)):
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
            "EdgeLength": np.ones(e), "NetDoping": np.full(n, -1e15), "Donors": np.zeros(n), "Acceptors": np.full(n, 1e15)}


def drain_current(vg: float, *, length: float, vth: float, ss_mv: float) -> float:
    """합성 전류 I_d = I_crit · 10^((V_g − V_th)/S)."""
    return critical_current(length, W_EFF) * 10.0 ** ((vg - vth) / (ss_mv * 1e-3))


def gate_grid(stop: float) -> np.ndarray:
    return np.round(np.arange(round(stop / 0.01) + 1) * 0.01, 12)


def _input_text(name: str, dg: bool) -> str:
    text = TINY_BOX.read_text(encoding="utf-8").replace("name: tiny-box-gaa", f"name: {name}")
    if dg:
        text = text.replace("models: [poisson, continuity, srh, mobility.constant]",
                            "models: [poisson, continuity, srh, mobility.constant, density_gradient.electron]")
    return text


def write_child(path: Path, *, length: float, v_d: float, vth: float, ss_mv: float, stop: float,
                profile: tuple[float, ...] | None = None, dg: bool = False, floor: float = FLOOR) -> Path:
    """합성 3D 상자 모드 자식 하나(run.json·mesh.npz·iv.csv·input.yaml, extract.json). profile이면 스윕 끝에 필드를 쓴다."""
    grid = gate_grid(stop)
    decl = {"name": path.name.rsplit(".", 1)[-1], "contact": "gate", "from": 0.0, "to": stop, "step": 0.01,
            "bias": {"drain": v_d}, "segments": None, "n_requested": len(grid) + 1}
    sweep = decl["name"]
    meta = {
        "name": path.name, "solver": "devsim", "role": "primary", "dimension": 3,
        "device": {"kind": "mosfet", "channel": "n", "roles": {"gate": "gate", "source": "source", "drain": "drain", "body": None},
                   "L": length, "t_ox": 1 * NM, "W": W_EFF, "C_ox": 3.4515e-13 / NM, "x_j": None, "n_a": 1e15, "n_d": 1e20,
                   "gate_region": "si", "semiconductor_region": "si", "geometry": "box", "center": CENTER},
        "units": {"length": "cm", "potential": "V", "concentration": "cm^-3", "edge_current_density": "A/cm^2",
                  "terminal_current": "A"},
        "current_method": "contact_current", "temperature": 300.0, "sweeps": [decl],
    }
    writer = RunWriter(path, meta)
    writer.write_input(_input_text(path.name, dg))
    region = _kuhn(XS, YS, ZS)
    writer.write_mesh({"si": region}, {c: {"si": np.array([j])} for j, c in enumerate(CONTACTS)},
                      region_materials={"si": "Si"}, contact_types={"gate": "oxide", "source": "ohmic", "drain": "ohmic"})
    coords = region["coords"]
    line = (coords[:, 0] == XS[1]) & (coords[:, 2] == ZS[1])
    zero = dict.fromkeys(CONTACTS, 0.0)
    writer.add_point(sweep, 0, zero, {"gate": (0.0, 0.0, 0.0), "source": (-floor, 0.0, -floor), "drain": (floor, 0.0, floor)}, {})
    for k, vg in enumerate(grid, start=1):
        i_d = drain_current(float(vg), length=length, vth=vth, ss_mv=ss_mv)
        fields = {}
        if profile is not None and k == len(grid):
            electrons = np.full(len(coords), N0)
            electrons[line] = N0 * np.array(profile)[np.searchsorted(YS, coords[line, 1])]
            fields = {"si": {"Electrons": electrons, "Potential": np.zeros(len(coords))}}
        writer.add_point(sweep, k, {**zero, "drain": v_d, "gate": float(vg)},
                         {"gate": (0.0, 0.0, 0.0), "source": (-i_d, 0.0, -i_d), "drain": (i_d, 0.0, i_d)}, fields)
    writer.finish_sweep(sweep, "ok")
    writer.close("ok")
    write_extraction(path)
    return path


# 기본 입력: 장채널 L 1 µm(끔 V_th 0.40 V·SS 60, 켬 0.42 V·60.5), 단채널 L 20 nm(lin 0.45 V·65, sat 0.42 V·66).
LONG_INPUT = {"off": {"vth": 0.40, "ss_mv": 60.0, "profile": PROFILE_OFF},
              "dg": {"vth": 0.42, "ss_mv": 60.5, "profile": PROFILE_DG}}
SHORT_INPUT = {"lin": {"vth": 0.45, "ss_mv": 65.0}, "sat": {"vth": 0.42, "ss_mv": 66.0}}
LONG_L, SHORT_L, LONG_STOP = 1e-4, 20 * NM, 0.6


def make_nano_batch(tmp: Path, *, long: dict | None = None, short: dict | None = None, with_long: bool = True,
                    with_short: bool = True, with_nano: bool = True, failed: tuple[str, ...] = (), floor: float = FLOOR) -> Path:
    """합성 나노 배치 폴더(batch.json `nano`, 자식 run 폴더). long·short는 LONG_INPUT·SHORT_INPUT 항목을 얕게 덮어쓴다.

    floor는 모든 자식의 열평형 점 전극 전류 크기(= I_floor)다. failed의 레이블은 폴더 없이 status failed다.
    """
    batch_dir = Path(tmp) / "nano-batch"
    batch_dir.mkdir(parents=True)
    long_in = {role: {**LONG_INPUT[role], **(long or {}).get(role, {})} for role in LONG_INPUT}
    short_in = {role: {**SHORT_INPUT[role], **(short or {}).get(role, {})} for role in SHORT_INPUT}
    children = []

    def child(label: str, structure: str, **kwargs) -> None:
        if label not in failed:
            write_child(batch_dir / label, floor=floor, **kwargs)
        children.append({"label": label, "path": label, "structure": structure, "solve": label.rsplit(".", 1)[-1],
                         "status": "failed" if label in failed else "ok"})

    if with_long:
        for role in ("off", "dg"):
            child(LONG[role], LONG[role].rsplit(".", 1)[0], length=LONG_L, v_d=long_in[role].get("v_d", V_LIN),
                  vth=long_in[role]["vth"], ss_mv=long_in[role]["ss_mv"], stop=LONG_STOP,
                  profile=long_in[role]["profile"], dg=role == "dg")
    if with_short:
        for structure, lin, sat in SHORTS:
            child(lin, structure, length=SHORT_L, v_d=V_LIN, stop=V_DD, **short_in["lin"])
            child(sat, structure, length=SHORT_L, v_d=V_DD, stop=V_DD, **short_in["sat"])
    meta = {"schema_version": 1, "kind": "opentcad.batch", "name": "nano-batch", "status": "ok", "children": children}
    if with_nano:
        meta["nano"] = {"long": dict(LONG) if with_long else None,
                        "short": [{"lin": lin, "sat": sat} for _, lin, sat in SHORTS] if with_short else []}
    write_batch_meta(batch_dir, meta)
    return batch_dir
