"""Bernoulli 함수 B(x) = x / (exp(x) - 1)과 도함수.

식은 DEVSIM 2.12.0 python_packages/simple_physics.py·simple_dd.py(Apache-2.0)와 같게 독립 구현했다.
코드는 가져오지 않았다. Scharfetter–Gummel 전류(식 (11), (12))에 쓴다.
노트: src/opentcad/refsolver/derivation.md §5, 식 (13)–(16).

수치 계산은 두 구간으로 나눈다(식 (16)).
- |x| < 1e-2: Taylor 급수. x / expm1(x)는 x → 0에서 0/0이고, 도함수 정의식은 자리 상쇄로 정밀도를 잃는다.
- 그 밖: B = x / expm1(x), B' = B(x)(1 - B(-x)) / x. x가 크면 expm1이 inf로 넘쳐 B = 0이 되고(넘침 경고는 끈다),
  x가 아주 음수면 expm1(x) = -1이라 B = -x가 그대로 나온다. 따로 극한 분기를 두지 않는다.
"""

from __future__ import annotations

import numpy as np

_SERIES_LIMIT = 1.0e-2


def bernoulli(x: np.ndarray) -> np.ndarray:
    """B(x) = x / (exp(x) - 1), B(0) = 1. 식 (13), (16)."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = np.abs(x) < _SERIES_LIMIT
    xs = x[small]
    # B(x) = 1 - x/2 + x^2/12 - x^4/720 + O(x^6)
    out[small] = 1.0 - xs / 2.0 + xs**2 / 12.0 - xs**4 / 720.0
    xl = x[~small]
    with np.errstate(over="ignore"):
        out[~small] = xl / np.expm1(xl)
    return out


def bernoulli_derivative(x: np.ndarray) -> np.ndarray:
    """dB/dx, dB/dx(0) = -1/2. 식 (15), (16)."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = np.abs(x) < _SERIES_LIMIT
    xs = x[small]
    # dB/dx = -1/2 + x/6 - x^3/180 + x^5/5040 + O(x^7)
    out[small] = -0.5 + xs / 6.0 - xs**3 / 180.0 + xs**5 / 5040.0
    xl = x[~small]
    out[~small] = bernoulli(xl) * (1.0 - bernoulli(-xl)) / xl
    return out
