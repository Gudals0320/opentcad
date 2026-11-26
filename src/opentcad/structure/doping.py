"""도핑 프로파일 평가.

도핑 구간은 반열린 [시작, 끝)이고, 끝이 소자의 마지막 끝점이면 닫힌 [시작, 끝]이다. 그래서 pn
접합 노드(0.5 um)는 뒤쪽 구간(donor)에 속하고 마지막 노드(1 um)도 빠지지 않는다. 같은 종류가 겹치면
더한다. 1D 전용이다(x 구간만 본다). 노드 좌표 x는 구조 파일과 같은 단위(cm)다.
"""

from __future__ import annotations

import math

import numpy as np

from opentcad.structure.schema import Structure


def net_doping(structure: Structure, region: str, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """노드 좌표 ``x``(cm)에서 영역 ``region``의 (Donors, Acceptors)를 cm^-3로 돌려준다."""
    device_end = max(r.x[1] for r in structure.regions)
    donors = np.zeros(x.shape)
    acceptors = np.zeros(x.shape)
    for d in structure.doping:
        if d.region != region:
            continue
        start, end = d.x
        below_end = x <= end if math.isclose(end, device_end, rel_tol=1e-12) else x < end
        (donors if d.species == "donor" else acceptors)[(x >= start) & below_end] += d.conc
    return donors, acceptors
