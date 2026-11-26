"""모델 카탈로그: 구조 YAML의 ``physics.models``에 쓸 수 있는 이름.

1단계는 DEVSIM ``python_packages.simple_physics``를 그대로 부르므로 네 모델을 함께 켜는 조합만
돈다(simple_physics의 드리프트-확산 조립에 SRH와 상수 이동도가 묶여 있다). 하나씩 켜고 끄는 일은
2단계(물리 레이어 재구성)에서 한다.
"""

from __future__ import annotations

MODELS: dict[str, str] = {
    "poisson": "Poisson 방정식(전위)",
    "continuity": "전자·정공 연속 방정식(드리프트-확산, Scharfetter–Gummel)",
    "srh": "Shockley–Read–Hall 재결합",
    "mobility.constant": "상수 이동도(mu_n, mu_p)",
}

# 1단계에서 실행할 수 있는 조합.
STAGE1_MODELS: frozenset[str] = frozenset(MODELS)
