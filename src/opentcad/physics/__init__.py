"""물리 레이어.

- 카탈로그와 파라미터: ``models``(켜고 끌 수 있는 모델 이름과 조합 규칙), ``params``(재료 파라미터 표, 값·단위·출처).
- 조립: ``assemble``(소자 명세 ``DeviceSpec``로 모델 모듈을 정해진 순서로 불러 DEVSIM 식을 만든다).
- 모델 모듈: ``poisson``, ``continuity``, ``srh``, ``mobility_constant``, ``klaassen``, ``current_direction``,
  ``philips_surface``, ``velocity_saturation``, ``element_continuity``, 경계 ``contacts``·``interfaces``.
  모델마다 같은 이름의 ``.md`` 유도 노트가 옆에 있고, 식 도우미는 ``model_create``에 있다.

모든 함수는 devsim을 모듈 수준에서 import하지 않고 첫 인자 ``ds``로 받는다.
"""
