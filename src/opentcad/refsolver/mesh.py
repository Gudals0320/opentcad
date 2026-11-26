"""1D 노드 좌표 세분. 단위는 cm.

식은 DEVSIM 2.12.0 python_packages/simple_physics.py·simple_dd.py(Apache-2.0)와 같게 독립 구현했다.
코드는 가져오지 않았다.
참조 솔버는 노드 좌표 배열만 받는다. 비교 하네스는 DEVSIM 메셔가 만든 노드를 그대로 넘기거나(같은 노드),
그 노드를 여기서 세분해 넘긴다(메쉬 수렴, testing.md S1-6). 노트: src/opentcad/refsolver/derivation.md §3.
"""

from __future__ import annotations

import numpy as np


def refine_nodes(x: np.ndarray, levels: int = 1) -> np.ndarray:
    """모든 edge의 가운데에 노드를 넣어 간격을 1/2로 줄이는 일을 levels번 한다. 원래 노드는 그대로 남는다.

    노드 N개는 levels번 뒤 2^levels (N - 1) + 1개가 된다(257 → 1025, levels = 2).
    """
    x = np.asarray(x, dtype=float)
    for _ in range(levels):
        refined = np.empty(2 * x.size - 1)
        refined[0::2] = x
        refined[1::2] = 0.5 * (x[:-1] + x[1:])
        x = refined
    return x
