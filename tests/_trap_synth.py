"""합성 갇힌 전하(trap) 배치 폴더 도우미(devsim 없음, `_nano_synth.py` 꼴). 계획 mc-m1 할 일 8의 trap 목록·추출 시험이 쓴다.

셀은 수직 gate 얇은 막 스택(반도체 Si 10 nm, 터널 SiO2 5 nm, 질화막 Si3N4 6 nm, 차단 SiO2 8 nm, gate는 스택 바깥면)이다.
직교 셀은 x = 0부터, 원통 셀은 채널 안쪽 반지름 R0만큼 옮긴 사본이고, 전하 상자는 질화막 전체 두께 × 게이트 y 구간이다.
자식 run 폴더는 `_batch_synth.write_child_run`(지수 I–V, 정전류법 V_th = 입력 V_th)으로 쓰고 run.json structure는 이 셀을
검증한 dump, parameters의 eps_r는 `physics.params.MATERIALS` 기본값이다. 시험의 기대값은 이 입력과 해석식에서 다시 계산한다.
"""

from __future__ import annotations

from pathlib import Path

import yaml

from opentcad.physics.params import MATERIALS
from opentcad.results import write_batch_meta
from opentcad.results.extraction import write_extraction
from opentcad.structure import validate_structure
from _batch_synth import write_child_run

NM = 1e-7  # cm
# (영역, 재료, 반도체 바깥면에서 잰 x 아래·위 nm). 반도체는 바깥면 아래 10 nm다.
STACK = (("ch", "Si", -10.0, 0.0), ("tox", "SiO2", 0.0, 5.0), ("nit", "Si3N4", 5.0, 11.0), ("box", "SiO2", 11.0, 19.0))
GATE_Y = (50.0, 150.0)  # nm
LENGTH = (GATE_Y[1] - GATE_Y[0]) * NM
V_LIN = 0.05
FLOOR = 1e-20  # 열평형 점 전극 전류(I_floor). SS 구간 하한이 1000 I_floor보다 커서 SS도 구해진다


def _nm(value: float) -> str:
    return f"{value:g} nm"


def cell(name: str, *, r0: float | None, conc: float, step_mv: float = 50.0) -> dict:
    """셀 구조 표(YAML로 쓸 값). r0가 None이면 직교(x = 0부터), 아니면 원통이고 채널 안쪽 반지름 r0 nm다."""
    top = (0.0 if r0 is None else r0) + 10.0

    def x(lo: float, hi: float) -> list[str]:
        """반도체 바깥면 기준 nm 구간을 절대 좌표로."""
        return [_nm(top + lo), _nm(top + hi)]

    y = [_nm(0.0), _nm(200.0)]
    return {
        "name": name, "dimension": 2, **({} if r0 is None else {"coordinates": "cylindrical"}), "temperature": "300 K",
        "device": {"kind": "mosfet", "channel": "n", "gate": "gate", "source": "source", "drain": "drain"},
        "mesh": {
            "x": [{"at": _nm(top + at), "spacing": _nm(sp)} for at, sp in ((-10, 0.5), (0, 0.5), (5, 1), (11, 1), (19, 2))],
            "y": [{"at": _nm(at), "spacing": _nm(sp)} for at, sp in ((0, 10), (50, 5), (150, 5), (200, 10))],
        },
        "regions": [{"name": r, "material": m, "x": x(lo, hi), "y": y} for r, m, lo, hi in STACK],
        "doping": [
            {"region": "ch", "species": "acceptor", "profile": "uniform", "conc": 1e17, "x": x(-10, 0), "y": y},
            {"region": "ch", "species": "donor", "profile": "uniform", "conc": 1e20, "x": x(-10, 0), "y": [_nm(0), _nm(50)]},
            {"region": "ch", "species": "donor", "profile": "uniform", "conc": 1e20, "x": x(-10, 0), "y": [_nm(150), _nm(200)]},
        ],
        "charges": [{"region": "nit", "x": x(5, 11), "y": [_nm(v) for v in GATE_Y], "conc": conc}],
        "contacts": [
            {"name": "gate", "type": "oxide", "x": _nm(top + 19), "y": [_nm(v) for v in GATE_Y]},
            {"name": "source", "type": "ohmic", "x": x(-10, 0), "y": _nm(0)},
            {"name": "drain", "type": "ohmic", "x": x(-10, 0), "y": _nm(200)},
        ],
        "physics": {"models": ["poisson", "continuity", "srh", "mobility.constant"]},
        "solve": [{"name": "idvg", "bias": {"drain": f"{V_LIN} V"},
                   "sweep": {"contact": "gate", "from": "0 V", "to": "1 V", "step": f"{step_mv:g} mV"}}],
    }


def write_cell(path: Path, data: dict) -> Path:
    path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return path


def analytic_layers(r0: float | None) -> tuple[float, float, list[tuple[float, float, float]], float]:
    """해석식 인자(cm): (질화막 안쪽 끝, 바깥 끝, 반도체 바깥면에서 gate까지 층 (안, 바깥, ε), gate x). ε는 MATERIALS 기본값 × ε_0."""
    eps_0 = 8.85e-14  # verify.analytic _EPS_0와 같은 §0.1 상수(F/cm)
    top = (0.0 if r0 is None else r0) + 10.0
    layers = [((top + lo) * NM, (top + hi) * NM, MATERIALS[m]["eps_r"].default * eps_0) for _, m, lo, hi in STACK[1:]]
    return (top + 5.0) * NM, (top + 11.0) * NM, layers, (top + 19.0) * NM


def _parameters() -> dict:
    return {m: {"eps_r": {"value": MATERIALS[m]["eps_r"].default, "unit": "1", "source": "MATERIALS 기본값"}}
            for m in ("Si", "SiO2", "Si3N4")}


def write_trap_child(path: Path, data: dict, vth: float) -> Path:
    """셀 하나의 합성 자식 run 폴더(run.json·iv.csv·mesh.npz)와 extract.json. 정전류법 V_th는 `vth`다."""
    structure = validate_structure(yaml.safe_load(yaml.safe_dump(data)), str(path)).model_dump(mode="json", by_alias=True)
    device = {"semiconductor_region": "ch", "gate_region": "tox", "x_j": None,
              **({"coordinates": "cylindrical"} if data.get("coordinates") == "cylindrical" else {})}
    row = {"L": LENGTH, "v_d": V_LIN, "vth": vth, "device": device, "structure": structure, "floor": FLOOR,
           "sweep": {"from": 0.0, "to": 1.5, "step": 0.01}, "meta": {"parameters": _parameters()}}
    write_child_run(path, path.name, "primary", row)
    write_extraction(path)
    return path


def make_trap_batch(tmp: Path, pairs: list[tuple[dict, float, dict, float]], *, planar_limit: bool = False,
                    failed: tuple[str, ...] = ()) -> Path:
    """합성 trap 배치 폴더. pairs는 (기준 셀, 기준 V_th, 전하 셀, 전하 V_th)이고 레이블은 `<셀 name>.idvg`다.

    같은 기준 셀을 여러 쌍이 써도 자식은 한 번만 만든다. failed의 레이블은 폴더 없이 status failed다.
    """
    batch_dir = Path(tmp) / "trap-batch"
    batch_dir.mkdir(parents=True)
    children: dict[str, dict] = {}
    entries = []
    for ref, vth_ref, charged, vth in pairs:
        labels = []
        for data, value in ((ref, vth_ref), (charged, vth)):
            label = f"{data['name']}.idvg"
            labels.append(label)
            if label in children:
                continue
            if label not in failed:
                write_trap_child(batch_dir / label, data, value)
            children[label] = {"label": label, "path": label, "structure": data["name"], "solve": "idvg",
                               "status": "failed" if label in failed else "ok"}
        entries.append({"reference": labels[0], "charged": labels[1]})
    meta = {"schema_version": 1, "kind": "opentcad.batch", "name": "trap-batch", "status": "ok",
            "children": list(children.values()), "trap": {"pairs": entries, "planar_limit": planar_limit}}
    write_batch_meta(batch_dir, meta)
    return batch_dir


# 계획 mc-m1 records/mc-m1/cell-long.yaml(긴 게이트 macaroni 셀, 31,439 노드, 실측 최대 개인 메모리 1.17 GiB)의 제품 형식 사본:
# 질화막 재료 Si3N4, body 없는 device, 원통 좌표, 질화막 게이트 구간 전하 상자. 메쉬는 실측과 같아야 해서 그대로 두었고,
# y 100 nm 아래의 간격 조각 때문에 구조 교차 검사(validate_structure)는 거부하므로 시험은 스키마(Structure)로만 읽는다.
CELL_LONG = """\
name: cell-long
dimension: 2
coordinates: cylindrical
temperature: 300 K
device: {kind: mosfet, channel: n, gate: gate, source: source, drain: drain}
mesh:
  x:
    - {at: 0 nm,    spacing: 1 nm}
    - {at: 15 nm,   spacing: 0.2 nm}
    - {at: 20 nm,   spacing: 0.5 nm}
    - {at: 25 nm,   spacing: 0.1 nm}
    - {at: 30 nm,   spacing: 0.25 nm}
    - {at: 36 nm,   spacing: 0.25 nm}
    - {at: 44 nm,   spacing: 0.5 nm}
  y:
    - {at: 0 nm,    spacing: 5 nm}
    - {at: 100 nm,  spacing: 1 nm}
    - {at: 350 nm,  spacing: 10 nm}
    - {at: 600 nm,  spacing: 1 nm}
    - {at: 700 nm,  spacing: 5 nm}
regions:
  - {name: core, material: SiO2,  x: [0 nm, 15 nm],  y: [0 nm, 700 nm]}
  - {name: ch,   material: Si,    x: [15 nm, 25 nm], y: [0 nm, 700 nm]}
  - {name: tox,  material: SiO2,  x: [25 nm, 30 nm], y: [0 nm, 700 nm]}
  - {name: nit,  material: Si3N4, x: [30 nm, 36 nm], y: [0 nm, 700 nm]}
  - {name: box,  material: SiO2,  x: [36 nm, 44 nm], y: [0 nm, 700 nm]}
doping:
  - {region: ch, species: acceptor, profile: uniform, conc: 1e17, x: [15 nm, 25 nm], y: [0 nm, 700 nm]}
  - {region: ch, species: donor,    profile: uniform, conc: 1e20, x: [15 nm, 25 nm], y: [0 nm, 100 nm]}
  - {region: ch, species: donor,    profile: uniform, conc: 1e20, x: [15 nm, 25 nm], y: [600 nm, 700 nm]}
charges:
  - {region: nit, x: [30 nm, 36 nm], y: [100 nm, 600 nm], conc: -1e19}
contacts:
  - {name: gate,   type: oxide, x: 44 nm,          y: [100 nm, 600 nm]}
  - {name: source, type: ohmic, x: [15 nm, 25 nm], y: 0 nm}
  - {name: drain,  type: ohmic, x: [15 nm, 25 nm], y: 700 nm}
physics:
  models: [poisson, continuity, srh, mobility.constant]
solve:
  - name: idvg
    bias: {drain: 0.05 V}
    sweep: {contact: gate, from: 2 V, to: 3 V, step: 10 mV}
"""
CELL_LONG_PEAK_GIB = 1.17
