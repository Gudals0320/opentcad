"""상수 이동도: DEVSIM 모델을 만들지 않고 연속 방정식에 영역 파라미터 이름을 넘긴다.

출처: DEVSIM 2.12.0(GitHub v2.12.0rc2) lib/devsim/python_packages/simple_physics.py CreateSiliconDriftDiffusion(324-329)의
기본 인자 mu_n="mu_n", mu_p="mu_p", Copyright 2013 DEVSIM LLC, Apache-2.0.
고친 점: 모델을 만드는 코드는 없고 이름 두 개만 둔다. 값 400·200은 `params.py`의 mu_n·mu_p가 영역 파라미터로 넣는다.
유도 노트: mobility_constant.md
"""

from __future__ import annotations

ELECTRON = "mu_n"  # (식 1) 전자 이동도 영역 파라미터 이름. 전자 연속 방정식에 인자로 넘긴다.
HOLE = "mu_p"  # (식 2) 정공 이동도 영역 파라미터 이름. 정공 연속 방정식에 인자로 넘긴다.
