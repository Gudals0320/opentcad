# 전류 방향 전계 유도 노트

`current_direction.py`가 만드는 요소(삼각형) 모델을 적는다. 원본은 DEVSIM 2.12.0(GitHub v2.12.0rc2)
`lib/devsim/python_packages/mos_physics.py`의 `CreateNormalElectricFieldFromCurrentFlow`(64-152, Apache-2.0)이고,
식 문자열·모델 이름·만드는 순서는 원본과 글자 단위로 같다. 이 모델의 쓰임은 두 가지다: 속도 포화(`velocity_saturation.md`)는
전류에 **평행한** 전계 E∥를, 표면 이동도(`philips_surface.md`)는 전류에 **수직인** 전계 E⊥를 입력으로 받는다.

## 1. 식

아래 J는 edge 전류 모델 `low_curr`(예: `ElectronCurrent`)를 `element_from_edge_model`로 요소 위에 옮긴 벡터
(`<low_curr>_x`, `<low_curr>_y`), E는 edge 모델 `ElectricField`를 같은 식으로 옮긴 벡터(`ElectricField_x`, `ElectricField_y`)다.
단위: J [A/cm²(1D 환산)], E [V/cm].

**식 1 (전류 크기)** — mos_physics.py:80-95

|J| = sqrt(J_x² + J_y² + 1e-300)  (`<low_curr>_mag`)

작은 전류에서 분모가 0이 되지 않게 하는 바닥이다(1e-300은 double이 다루는 한계에 가깝다고 원본 주석이 적는다).
도함수 모델 `<low_curr>_mag:<변수>@en<k>` = (J_x·∂J_x + J_y·∂J_y)/|J| 는 원본이 손으로 쓴 식이다(변수 = Electrons, Holes, Potential,
k = 0, 1, 2). 원본 주석은 "방향의 크기만 바꾸므로 도함수가 필요한가"라고 의문을 남기지만 식은 그대로 둔다.

**식 2 (단위 전류 벡터)** — mos_physics.py:97-108

Ĵ_x = J_x / |J|, Ĵ_y = J_y / |J|  (`<low_curr>_norm_x`, `<low_curr>_norm_y`)

도함수는 `create_element_model_derivative_2d`(`diff`만, `simplify` 없음)가 만든다. 변수는 Electrons, Holes, Potential.

**식 3 (평행 전계)** — mos_physics.py:110-124

E∥ = Ĵ_x·E_x + Ĵ_y·E_y  (`Eparallel_<low_curr>`), 도함수는 Potential 하나.

**식 4 (전계 크기)** — mos_physics.py:126-136

|E| = sqrt(E_x² + E_y² + 1e-300)  (`ElectricField_mag`), Potential 도함수 `ElectricField_mag:Potential@en<k>`는 손으로 쓴 식
(E_x·∂E_x + E_y·∂E_y)/|E|.

**식 5 (수직 전계)** — mos_physics.py:138-143

E⊥ = sqrt(max(|E|² − E∥², 1e-300))  (`Enormal_<low_curr>`)

**식 6 (수직 전계의 손으로 쓴 도함수)** — mos_physics.py:145-152

∂E⊥ = (|E|·∂|E| − E∥·∂E∥) / E⊥  (변수 = Electrons, Holes, Potential, 꼭짓점 en0..en2)

이 식에서 ∂E∥는 `Eparallel_<low_curr>:<변수>@en<k>`이다. 식 3은 Potential 도함수만 만들기 때문에 Electrons·Holes 쪽 모델은
존재하지 않는다(실험: `Eparallel_ElectronCurrent:Electrons@en0`은 요소 모델 목록에 없고 `:Potential@en0`은 있다). 원본이 그렇게 두므로
고치지 않는다(아래 "원본과 다른 점·원본의 이상한 점").

## 2. 이산화

요소 모델은 삼각형 하나당 값 하나이고, 요소의 세 꼭짓점 `@en0`, `@en1`, `@en2`에 대한 도함수가 따로 있다. 전류 J는 edge 모델이므로
`element_from_edge_model`이 각 요소에서 그 요소의 세 edge 전류로부터 벡터를 복원한다(DEVSIM 내장, 도함수도 같은 방식으로 옮긴다).
`ElectricField`도 같은 방법이다. 따라서 E, J의 벡터는 edge 값에서 복원한 요소 상수다.

## 3. DEVSIM 원본 함수·줄

| 우리 함수 | 원본 함수 | 원본 줄 |
| --- | --- | --- |
| `create_from_current_flow` | `CreateNormalElectricFieldFromCurrentFlow` | mos_physics.py:64-152 |
| (모델 도우미) | `CreateElementModel2d`, `CreateElementModelDerivative2d` | model_create.py:212-236 (`physics/model_create.md` 없음, `model_create.py` 머리 참고) |

2D가 아니면 원본처럼 `ValueError("Supported in 2d only")`를 던진다(65-67).

## 4. 파라미터

이 모듈은 파라미터를 읽지 않는다. 식 안의 상수는 1e-300(식 1, 4, 5)뿐이다.
선행 조건: edge 모델 `<low_curr>`와 그 도함수(`<low_curr>:Potential@n0` 등), `ElectricField`와 그 도함수가 영역에 있어야 한다.
`CreateSiliconDriftDiffusion`(`continuity.md`)이 `ElectronCurrent`·`HoleCurrent`를, `CreateSiliconPotentialOnly`(`poisson.md`)가
`ElectricField`를 만든다.

## 5. 원본과 다른 점·원본의 이상한 점

- 다른 점: 함수 이름 snake_case, `ds` 첫 인자, 모듈 수준 devsim import 없음. 원본의 `CreateNormalElectricFieldFromInterfaceNormal`(46-61)은
  예제도 브리프도 쓰지 않아 옮기지 않았다.
- 이상한 점 1: 식 1의 도함수 모델은 "필요한가"라는 원본 주석이 있다. 식 그대로 둔다.
- 이상한 점 2: 식 6이 가리키는 `Eparallel_<low_curr>:Electrons@en<k>`, `:Holes@en<k>`는 만들어지지 않는다. 같은 식 구조가
  `philips_surface.md`의 식 7에도 있다. 이 실행에서는 오류 없이 평가되고 O/N 스냅샷이 비트 단위로 같다(`tests/test_physics_element.py`).
- 이상한 점 3: 마지막 인자 `low_curr`가 정공 전류(`HoleCurrent`)일 때도 같은 식을 쓴다. 전자·정공의 전류 방향 부호 차이는 고려하지 않는다
  (원본 주석 "sign importance"). 2단계에서 정공 쪽 `Enormal_HoleCurrent`는 `mu_h_0`만 만들고 어떤 방정식도 쓰지 않는다.
