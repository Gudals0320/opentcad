"""시험 공용: 그라데이션 1D 노드(참조 솔버 가짜 primary의 메쉬)."""

import numpy as np


def graded_nodes() -> np.ndarray:
    """간격이 0 -> 0.5 um에서 10 nm -> 1 nm, 0.5 -> 1 um에서 1 -> 10 nm로 선형 변하는 노드(접합 노드 정확히 0.5 um)."""

    def half(a: float, b: float, s_a: float, s_b: float) -> np.ndarray:
        xs = np.linspace(a, b, 200001)
        spacing = s_a + (s_b - s_a) * (xs - a) / (b - a)
        density = 1.0 / spacing
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (density[1:] + density[:-1]) * np.diff(xs))])
        t = np.linspace(0.0, cum[-1], int(round(cum[-1])) + 1)
        out = np.interp(t, cum, xs)
        out[0], out[-1] = a, b
        return out

    return np.concatenate([half(0.0, 0.5e-4, 1e-6, 1e-7), half(0.5e-4, 1e-4, 1e-7, 1e-6)[1:]])
