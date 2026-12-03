# 계면 유도 노트 (`interfaces.py`)

DEVSIM 2.12.0 `python_packages/simple_physics.py`(`sp`, Apache-2.0)의 계면 함수를 옮긴 모듈의 노트다. 코드 주석의 `(식 N)`은 아래 식 번호다.
계면 종류는 `semiconductor_insulator`(전위 연속)와 `semiconductor_semiconductor`(전위·전자·정공 연속)다.

## (ⅰ) 식

**(1)** 전위 연속: 계면 양쪽 영역(DEVSIM 이름 `r0`, `r1`)의 ψ가 같다. ψ@r0 = ψ@r1 (sp:426-437).

**(2)** DEVSIM 계면 모델 형태: `continuousPotential` = `Potential@r0 - Potential@r1`, 도함수 모델 `continuousPotential:Potential@r0` = 1,
`continuousPotential:Potential@r1` = −1(문자열 직접 지정). 방정식 `PotentialEquation`을 `type="continuous"`로 건다.

**(3)** 운반자 연속(반도체-반도체, sp:448-463): n@r0 = n@r1, p@r0 = p@r1. 같은 형태의 모델 `continuousElectrons`, `continuousHoles`와
방정식 `ElectronContinuityEquation`, `HoleContinuityEquation`(`type="continuous"`). 원본 주석은 준페르미 전위를 써야 한다고 적어 두었다(TODO).
이 단순한 꼴은 두 영역의 도핑·재료가 같을 때 정확하다.

**(4)** 절연체-절연체 계면(예: SiO2-Si3N4): 두 영역 모두 전위만 푸는 영역이므로 식 (1)·(2)를 그대로 쓴다. 운반자 연속(식 3)은 없다.

**(5)** 전극 모서리 노드: DEVSIM 메셔는 전극(contact)에 속한 모서리 노드를 영역 사이 계면 노드에서 뺀다. 그런 노드는 접촉 방정식이 전위를 정하므로 식 (1)의 계면 연속을 따로 걸지 않는다.

## (ⅱ) 이산화와 DEVSIM 모델 대응

| 식 | DEVSIM 모델 | 방정식 |
| --- | --- | --- |
| (1)·(2) | interface model `continuousPotential`(+ 도함수 둘) | interface equation `PotentialEquation` |
| (3) | interface model `continuousElectrons`, `continuousHoles`(+ 도함수 각 둘) | interface equation `ElectronContinuityEquation`, `HoleContinuityEquation` |

계면 모델 도함수는 `simplify(diff())`가 아니라 문자열 "1", "-1"이다(`create_continuous_interface_model`).

## (ⅲ) DEVSIM 원본 함수·줄

| 우리 함수 | 원본 함수 | 원본 줄 |
| --- | --- | --- |
| `create_potential_continuity` | `CreateSiliconOxideInterface` | sp:426-437 |
| `create_carrier_continuity` | `CreateSiliconSiliconInterface`의 전자·정공 부분 | sp:448-463 |

## (ⅳ) 파라미터

이 모듈이 읽는 파라미터는 없다(식에 상수가 없다). 두 영역의 파라미터는 각 영역 모델의 노트가 다룬다.

## (ⅴ) 원본과 다른 점

- 함수를 `ds` 첫 인자로 바꾸고 snake_case로 이름을 붙였다. 식·모델 이름·방정식 인자는 글자 단위로 같다.
- 원본 `CreateSiliconSiliconInterface`는 한 함수에서 전위·전자·정공 연속을 모두 만든다. 전위만 푸는 단계에는 Electrons·Holes 해가 없으므로
  이 모듈은 둘로 나눴다: 전위 단계에서 `create_potential_continuity`, 드리프트-확산 단계에서 `create_carrier_continuity`.
  두 함수를 차례로 부르면 원본 한 함수를 부른 것과 같은 DEVSIM 상태가 된다(`tests/test_physics_core.py`가 확인).
