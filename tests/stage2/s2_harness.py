"""2단계 O/N 하네스의 공통 부분: solve 기록, 바이어스 램프, 결과 파일 읽고 쓰기, DEVSIM 저장소 위치.

O(DEVSIM 원본 python_packages)와 N(opentcad.physics)이 같은 드라이버(`s2_drivers`)로 돌고, 이 모듈이 두 쪽의
solve를 같은 방식으로 기록한다. 여기서는 `opentcad.engine`만 import한다(O 쪽 하위 프로세스가 opentcad.physics를,
N 쪽이 devsim.python_packages를 불러오지 않았음을 `run_example`이 단언하기 위해서다).

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/ramp.py rampbias(9-93), Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: ds를 첫 인자로 받고, 수렴 실패를 예외 대신 `info=True`의 `converged`로 받아 기록하며, 최소 스텝 아래면
RuntimeError 대신 False를 돌려 멈춘다. 매 시도를 Recorder에 남긴다. 출력(print)과 콜백은 없다.
유도 노트: 없음(수치 방법이 아니라 시험 하네스).
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from types import ModuleType

import numpy as np

from opentcad.engine import set_precision

DEVSIM_REPO = "https://github.com/devsim/devsim.git"
DEVSIM_TAG = "v2.12.0rc2"

ELECTRON_EQUATION = "ElectronContinuityEquation"
HOLE_EQUATION = "HoleContinuityEquation"


def set_extended(ds: ModuleType) -> None:
    """solve·모델 평가·방정식 조립을 extended 정밀도로 한다(전역, 하위 프로세스가 끝나면 사라진다)."""
    set_precision(ds, True)


def bias_name(contact: str) -> str:
    """전극 바이어스 파라미터 이름(원본 simple_physics.GetContactBiasName과 같은 규칙)."""
    return f"{contact}_bias"


def semiconductor_regions(ds: ModuleType, device: str) -> list[str]:
    """Electrons 해가 있는 영역(재료 이름으로 고르지 않는다: MOS 산화막 영역의 재료 문자열이 "Silicon"이다)."""
    return [r for r in ds.get_region_list(device=device) if "Electrons" in ds.get_node_model_list(device=device, region=r)]


class Recorder:
    """solve를 `info=True`로 부르고 시도마다 기록하며, 수렴하면 그 점의 해와 접촉 전류를 저장한다.

    label은 `f"{phase}/{contact}={bias!r}"`(접촉을 지정했을 때), 지정하지 않으면 phase 이름 또는 호출자가 준 label이다.
    같은 label이 다시 나오면 `#2`, `#3`...을 붙인다.
    """

    def __init__(self, ds: ModuleType, device: str, groups: list[list[str]]) -> None:
        self.ds = ds
        self.device = device
        self.side: dict = {"attempts": [], "points": {}, "groups": [list(g) for g in groups], "models": {}}
        self._labels: set[str] = set()

    def _biases(self) -> dict[str, float]:
        ds, device = self.ds, self.device
        return {c: float(ds.get_parameter(device=device, name=bias_name(c))) for c in ds.get_contact_list(device=device)}

    def _unique(self, label: str) -> str:
        unique, k = label, 1
        while unique in self._labels:
            k += 1
            unique = f"{label}#{k}"
        self._labels.add(unique)
        return unique

    def solve(
        self, phase: str, abs_error: float, rel_error: float, max_iter: int, *, contact: str | None = None, label: str | None = None
    ) -> bool:
        """dc solve 한 번. 수렴 여부를 돌려준다(실패해도 예외를 내지 않는다)."""
        ds = self.ds
        biases = self._biases()
        if label is None:
            label = phase if contact is None else f"{phase}/{contact}={biases[contact]!r}"
        label = self._unique(label)
        info = ds.solve(
            type="dc", absolute_error=abs_error, relative_error=rel_error, maximum_iterations=max_iter, info=True
        )
        converged = bool(info["converged"])
        self.side["attempts"].append(
            {"label": label, "phase": phase, "biases": biases, "converged": converged, "iterations": len(info["iterations"])}
        )
        if converged:
            self.side["points"][label] = self._capture(phase, biases)
        return converged

    def _capture(self, phase: str, biases: dict[str, float]) -> dict:
        ds, device = self.ds, self.device
        potential: dict[str, np.ndarray] = {}
        electrons: dict[str, np.ndarray] = {}
        holes: dict[str, np.ndarray] = {}
        for region in ds.get_region_list(device=device):
            names = ds.get_node_model_list(device=device, region=region)
            for name, store in (("Potential", potential), ("Electrons", electrons), ("Holes", holes)):
                if name in names:
                    store[region] = np.asarray(ds.get_node_model_values(device=device, region=region, name=name))
        currents: dict[str, list[float]] = {}
        for contact in ds.get_contact_list(device=device):
            equations = ds.get_contact_equation_list(device=device, contact=contact)
            if ELECTRON_EQUATION in equations and HOLE_EQUATION in equations:
                currents[contact] = [
                    float(ds.get_contact_current(device=device, contact=contact, equation=ELECTRON_EQUATION)),
                    float(ds.get_contact_current(device=device, contact=contact, equation=HOLE_EQUATION)),
                ]
        return {
            "phase": phase,
            "biases": biases,
            "potential": potential,
            "electrons": electrons,
            "holes": holes,
            "currents": currents or None,
        }


def rampbias(
    ds: ModuleType,
    device: str,
    contact: str,
    end_bias: float,
    step_size: float,
    min_step: float,
    max_iter: int,
    rel_error: float,
    abs_error: float,
    rec: Recorder,
    phase: str,
) -> bool:
    """접촉 바이어스를 end_bias까지 올린다. 모두 수렴하면 True, 스텝이 min_step 아래로 줄어 멈추면 False."""
    start_bias = ds.get_parameter(device=device, name=bias_name(contact))
    step_sign = 1 if start_bias < end_bias else -1
    step_size = abs(step_size)

    last_bias = start_bias
    while abs(last_bias - end_bias) > min_step:
        next_bias = last_bias + step_sign * step_size
        next_step_sign = 1 if next_bias < end_bias else -1
        if next_step_sign != step_sign:
            next_bias = end_bias
        ds.set_parameter(device=device, name=bias_name(contact), value=next_bias)
        if rec.solve(phase, abs_error, rel_error, max_iter, contact=contact):
            last_bias = next_bias
            continue
        ds.set_parameter(device=device, name=bias_name(contact), value=last_bias)
        step_size *= 0.5
        if step_size < min_step:
            return False
    return True


def snapshot_models(ds: ModuleType, device: str, regions: list[str]) -> dict[str, np.ndarray]:
    """반도체 영역의 모든 node·edge 모델 값. 키는 "영역/node|edge/이름"이다."""
    out: dict[str, np.ndarray] = {}
    for region in regions:
        for name in ds.get_node_model_list(device=device, region=region):
            out[f"{region}/node/{name}"] = np.asarray(ds.get_node_model_values(device=device, region=region, name=name))
        for name in ds.get_edge_model_list(device=device, region=region):
            out[f"{region}/edge/{name}"] = np.asarray(ds.get_edge_model_values(device=device, region=region, name=name))
    return out


def _encode(obj: object, arrays: list[np.ndarray]) -> object:
    """배열은 `{"__array__": 번호}`로 바꿔 npz에 따로 담고 나머지는 JSON 값으로 둔다(실수는 repr로 정확히 돌아온다)."""
    if isinstance(obj, np.ndarray):
        arrays.append(obj)
        return {"__array__": len(arrays) - 1}
    if isinstance(obj, dict):
        return {str(k): _encode(v, arrays) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_encode(v, arrays) for v in obj]
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    return obj


def _decode(obj: object, arrays: dict[str, np.ndarray]) -> object:
    if isinstance(obj, dict):
        if set(obj) == {"__array__"}:
            return arrays[f"a{obj['__array__']}"]
        return {k: _decode(v, arrays) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_decode(v, arrays) for v in obj]
    return obj


def write_payload(stem: Path | str, payload: dict) -> None:
    """`<stem>.json`(구조·스칼라)과 `<stem>.npz`(배열)로 쓴다. 두 쪽 하위 프로세스가 부모와 주고받는 유일한 길이다."""
    arrays: list[np.ndarray] = []
    encoded = _encode(payload, arrays)
    Path(f"{stem}.json").write_text(json.dumps(encoded), encoding="utf-8")
    np.savez(f"{stem}.npz", **{f"a{i}": a for i, a in enumerate(arrays)})


def read_payload(stem: Path | str) -> dict:
    encoded = json.loads(Path(f"{stem}.json").read_text(encoding="utf-8"))
    with np.load(f"{stem}.npz", allow_pickle=False) as npz:
        arrays = {k: npz[k] for k in npz.files}
    return _decode(encoded, arrays)


def write_side(stem: Path | str, side: dict) -> None:
    write_payload(stem, side)


def read_side(stem: Path | str) -> dict:
    return read_payload(stem)


def devsim_src() -> Path | None:
    """DEVSIM v2.12.0rc2 저장소 위치. `OPENTCAD_DEVSIM_SRC` 또는 임시 폴더의 받아 둔 것, 없으면 받는다(실패하면 None).

    `tests/libs/test_devsim_examples.py`와 같은 폴더·방식이라 한쪽이 받아 두면 다른 쪽이 쓴다.
    """
    given = os.environ.get("OPENTCAD_DEVSIM_SRC")
    if given:
        return Path(given)
    dst = Path(tempfile.gettempdir()) / f"opentcad-devsim-{DEVSIM_TAG}"
    if (dst / ".git").exists():
        return dst
    shutil.rmtree(dst, ignore_errors=True)
    try:
        subprocess.run(
            ["git", "clone", "--depth", "1", "--branch", DEVSIM_TAG, DEVSIM_REPO, str(dst)],
            check=True, capture_output=True, text=True, timeout=600,
        )
    except (OSError, subprocess.SubprocessError):
        shutil.rmtree(dst, ignore_errors=True)
        return None
    return dst
