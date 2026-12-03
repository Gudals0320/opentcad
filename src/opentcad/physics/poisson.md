# Poisson 방정식 유도 노트 (`poisson.py`)

DEVSIM 2.12.0 `python_packages/simple_physics.py`(Apache-2.0)의 Poisson 부분을 옮긴 모듈의 노트다. 줄 번호는 그 파일
기준이다(`sp`). 코드 주석의 `(식 N)`은 아래 식 번호를 가리킨다. 독립 참조 솔버(`src/opentcad/refsolver/derivation.md`)가
같은 식을 DEVSIM 없이 따로 구현해 같은 노드에서 맞대어 교차 확인한다.

## (ⅰ) 식

ψ는 전위(V), n·p는 전자·정공 농도(cm^-3), N = Donors − Acceptors = `NetDoping`, ε = `Permittivity`(F/cm), q = `ElectronCharge`.

**(1)** Gauss 법칙(반도체): −∇·(ε∇ψ) = q·(p − n + N)

**(2)** edge flux: `PotentialEdgeFlux` = ε·E, E = `ElectricField` = (ψ_n0 − ψ_n1)/L (`EdgeInverseLength` = 1/L). sp:171-186

**(3)** 전위만 푸는 단계의 노드 전하(전자·정공을 따로 풀지 않으므로 진성 농도로 계산):
n = n_i·exp(ψ/V_t) (`IntrinsicElectrons`), p = n_i²/n (`IntrinsicHoles`), 전하 `IntrinsicCharge` = p − n + N
(`kahan3(IntrinsicHoles, -IntrinsicElectrons, NetDoping)`), 노드 항 `PotentialIntrinsicCharge` = −q·`IntrinsicCharge`. sp:144-170

**(4)** 드리프트-확산 단계의 노드 전하: `PotentialNodeCharge` = −q·`kahan3(Holes, -Electrons, NetDoping)` = −q·(p − n + N).
같은 이름의 방정식 `PotentialEquation`을 다시 정의해 (3)의 노드 항을 이 모델로 바꾼다. sp:306-321

**(5)** 절연체(산화막) 영역: −∇·(ε∇ψ) = 0, 곧 노드 항 없이 edge flux만 있다. sp:400-423

**(5b)** 고정 부피 전하가 있는 절연체(`create_insulator(fixed_charge=True)`, 원본에 없는 추가): −∇·(ε∇ψ) = q·N_t,
노드 항 `PotentialFixedCharge` = −q·`FixedCharge`(식 4와 같은 부호 규칙). `FixedCharge`(노드 해, cm^-3)는 호출자가 먼저 넣는다.
유도·값의 규칙·검증식은 fixed_charge.md(식 1–3)에 있다.

## (ⅱ) box 방법 이산화와 DEVSIM 모델 대응

노드 i의 잔차는 이어진 edge flux를 `EdgeCouple`로 곱해 더하고(edge 모델은 n0에 +, n1에 −) 노드 항을 `NodeVolume`으로 곱해 더한 값이다.

Σ_j ε·(ψ_i − ψ_j)/L_ij · EdgeCouple_ij + (−q·(p_i − n_i + N_i))·NodeVolume_i = 0

| 식 | DEVSIM 모델(이름) | 도함수 모델 |
| --- | --- | --- |
| (2) | edge `ElectricField`, `PotentialEdgeFlux` | `…:Potential@n0`, `…:Potential@n1` (`simplify(diff())`) |
| (3) | node `IntrinsicElectrons`, `IntrinsicHoles`, `IntrinsicCharge`, `PotentialIntrinsicCharge` | `…:Potential` (`simplify(diff())`) |
| (4) | node `PotentialNodeCharge` | `…:Electrons`, `…:Holes` |
| (5) | edge `ElectricField`, `PotentialEdgeFlux` | `…:Potential@n0`, `…:Potential@n1` |
| (5b) | node `PotentialFixedCharge`(+ (5)의 edge 모델) | `…:Potential`(0) |

- `kahan3`는 세 항을 보상 합산하는 DEVSIM 내장 함수다. 합산 순서(`Holes, -Electrons, NetDoping`)가 바뀌면 비트 단위로 같지 않으므로 그대로 둔다.
- `variable_update = "log_damp"`는 ψ 갱신량을 로그로 감쇠한다(Newton 갱신이 열전압에 비해 클 때). 절연체는 호출자가 고른다(기본 `"default"`).
- 원본은 "정의 후 교체"를 한다: 전위 단계가 만든 `PotentialEquation`을 드리프트-확산 단계가 같은 이름으로 다시 정의한다. 이 모듈도 같은 순서를 밟는다
  (`create_potential_only` 뒤 `create_dd_charge`).

## (ⅲ) DEVSIM 원본 함수·줄

| 우리 함수 | 원본 함수 | 원본 줄 |
| --- | --- | --- |
| `create_potential_only` | `CreateSiliconPotentialOnly` | sp:144-186 |
| `create_dd_charge` | `CreatePE` | sp:306-321 |
| `create_insulator` | `CreateOxidePotentialOnly` | sp:400-423 |

## (ⅳ) 파라미터

| 이름(`params.py`) | DEVSIM 이름 | 값 | 단위 | 원본 줄 |
| --- | --- | --- | --- | --- |
| `eps_r`(Si) | `Permittivity` = eps_r × eps_0 | 11.1 × 8.85e-14 | F/cm | sp:36, 38, 127-129 |
| `eps_r`(SiO2) | `Permittivity` = eps_r × eps_0 | 3.9 × 8.85e-14 | F/cm | sp:39, 112-119 |
| `eps_r`(Si3N4) | `Permittivity` = eps_r × eps_0 | 7.5 × 8.85e-14 | F/cm | 문헌: Sze·Ng 3판 부록 H(DEVSIM 원본에 없음; SiO2와 같은 절연체 사상) |
| (상수) | `ElectronCharge` | 1.6e-19 | C | sp:34, 130 |
| `n_i` | `n_i` | 1e10 | cm^-3 | sp:41, 131 |

`V_t` = k·T/q(T = 300 K에서 0.0258872 V)는 영역 파라미터이고 상수로 박지 않는다(0.0258872를 쓰면 0.8 V 전류가 1단계 판정을 어긴다).
`NetDoping`은 호출자가 `Donors - Acceptors` 노드 모델로 먼저 만든다. 값의 1차 출처는 `docs/testing.md` §0.1 표다.

## (ⅴ) 원본과 다른 점

- 함수를 `ds` 첫 인자로 바꾸고 snake_case로 이름을 붙였다. 식·모델 이름·방정식 인자는 글자 단위로 같다.
- "Creating Node Solution Potential" 출력은 뺐다(해가 없으면 만드는 동작은 그대로).
- 원본의 이상한 점: `CreateSiliconPotentialOnly`가 만드는 `ElectricField`·`PotentialEdgeFlux`를 `CreatePE`가 다시 만들지 않고 이어 쓴다. 따라서
  `create_dd_charge`는 `create_potential_only`가 먼저 불려야 한다.
