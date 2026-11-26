# 접촉 유도 노트 (`contacts.py`)

DEVSIM 2.12.0 `python_packages/simple_physics.py`(`sp`, Apache-2.0)의 접촉 함수를 옮긴 모듈의 노트다. 코드 주석의 `(식 N)`은 아래 식 번호다.
접촉 종류는 `ohmic`(반도체)과 `oxide`(절연체)다.

## (ⅰ) 식

N = `NetDoping`, n_i = 진성 농도, V_bias = 전극 바이어스, V_t = kT/q.

**(1)** 평형 농도 `celec`·`chole`(sp:31-32): celec = 1e-10 + 0.5·|N + √(N² + 4·n_i²)|, chole = 1e-10 + 0.5·|−N + √(N² + 4·n_i²)|.
`1e-10`은 완전 이온화 한계에서 로그 인수가 0이 되지 않게 하는 DEVSIM 상수다.

**(2)** 오믹 접촉 전위 조건(sp:189-253, 모델 문자열 sp:211-213): 접촉 노드에서
ψ − V_bias + ifelse(N > 0, −V_t·ln(celec/n_i), +V_t·ln(chole/n_i)) = 0. 곧 N > 0이면 ψ = V_bias + V_t·ln(celec/n_i), 아니면 ψ = V_bias − V_t·ln(chole/n_i).
`ifelse`는 N = 0에서 비대칭이다(N > 0 아님 → p형 쪽 식).

**(3)** 오믹 접촉 전자 조건(sp:332-397): n = ifelse(N > 0, celec, n_i²/chole).

**(4)** 오믹 접촉 정공 조건: p = ifelse(N < 0, chole, n_i²/celec).

**(5)** 바이어스 이름: 전극 `c`의 바이어스는 전역 파라미터 `c_bias`(sp:47-48), 접촉 노드 모델 이름은 `cnodemodel`(sp:51-52), 접촉 캐리어 모델은
`cnodeelectrons`·`cnodeholes`.

**(6)** 산화막 접촉(sp:77-106): 접촉 노드에서 ψ = V_bias(일함수 없음). 접촉 전하는 edge 모델 `contactcharge_edge` = ε·E로 구한다.

**(7)** 접촉 전류: `get_contact_current`가 접촉 노드에 이어진 edge의 J_n, J_p를 적분해 돌려준다. 전극에서 소자 안으로 흘러드는 방향이 +이고
(`docs/testing.md` §0.2, `tests/libs/test_devsim_1d.py`가 확인), 1D 단위는 A/cm².

접촉 열평형의 ψ(끝) − ψ(0)은 (2)에서 곧바로 V_t·ln(celec(N_끝)·chole(N_0)/n_i²)이다.

## (ⅱ) 이산화와 DEVSIM 모델 대응

| 식 | DEVSIM 모델·방정식 | 도함수 |
| --- | --- | --- |
| (2) | contact node `<c>nodemodel`, contact equation `PotentialEquation`(`edge_charge_model="contactcharge_edge"`) | `<c>nodemodel:Potential` = 문자열 "1" 직접 지정 |
| (3)·(4) | contact node `<c>nodeelectrons`, `<c>nodeholes`, contact equation `ElectronContinuityEquation`·`HoleContinuityEquation`(`edge_current_model`) | `…:Electrons`, `…:Holes` = "1" 직접 지정 |
| (6) | contact node `<c>nodemodel`, contact equation `PotentialEquation` | `simplify(diff())`(오믹과 달리 문자열 "1"이 아님) |

- 도함수를 "1"로 직접 주는 까닭: 원본 주석에 `ifelse` 도함수의 simplify가 오래 걸린다고 적혀 있다. 산화막 접촉은 식이 단순해 `simplify(diff())`를 그대로 둔다. 통일하지 않는다.
- 접촉 방정식은 영역 방정식과 같은 이름을 쓴다(`PotentialEquation`, `ElectronContinuityEquation`, `HoleContinuityEquation`).

## (ⅲ) DEVSIM 원본 함수·줄

| 우리 함수 | 원본 함수 | 원본 줄 |
| --- | --- | --- |
| `CELEC`, `CHOLE` | `celec_model`, `chole_model` | sp:31-32 |
| `bias_name`, `node_model_name` | `GetContactBiasName`, `GetContactNodeModelName` | sp:47-48, 51-52 |
| `create_ohmic_potential` | `CreateSiliconPotentialOnlyContact`(비회로 경로) | sp:189-253 |
| `create_ohmic_dd` | `CreateSiliconDriftDiffusionAtContact`(비회로 경로) | sp:332-397 |
| `create_oxide` | `CreateOxideContact` | sp:77-106 |
| `set_bias`, `contact_current` | (원본 없음: `set_parameter`, `get_contact_current` 호출) | |

## (ⅳ) 파라미터

| 이름(`params.py`) | DEVSIM 이름 | 값 | 단위 | 원본 줄 |
| --- | --- | --- | --- | --- |
| `n_i` | `n_i` | 1e10 | cm^-3 | sp:41, 131 |
| (상수) | `1e-10`(celec·chole 하한) | 1e-10 | cm^-3 | sp:31-32 |
| (전극 바이어스) | `<전극>_bias` | 0(초기) | V | sp:47-48 |

## (ⅴ) 원본과 다른 점

- 함수를 `ds` 첫 인자로 바꾸고 snake_case로 이름을 붙였다. 식·모델 이름·방정식 인자는 글자 단위로 같다.
- `is_circuit`(회로 노드) 경로와 `PrintCurrents`는 옮기지 않았다. 원본에는 `set_parameter`로 바이어스를 0으로 두는 줄이 주석으로 남아 있어
  `create_ohmic_potential`도 바이어스를 설정하지 않는다. 호출자가 `set_bias`로 먼저 설정한다.
- 원본 `CreateSiliconPotentialOnlyContact`의 모델 문자열은 줄 이음(`\`) 때문에 `ifelse(NetDoping > 0,` 뒤와 `-V_t*log(…),` 뒤에 공백 다섯 개가 들어간다.
  같은 문자열을 만들려고 이 모듈도 같은 공백을 넣는다.
