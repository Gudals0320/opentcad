# 전자·정공 연속 방정식 유도 노트 (`continuity.py`)

DEVSIM 2.12.0 `python_packages/simple_dd.py`(`dd`)와 `simple_physics.py`(`sp`)(Apache-2.0)의 연속 방정식 부분을 옮긴 모듈의 노트다.
코드 주석의 `(식 N)`은 아래 식 번호다. 독립 참조 솔버는 `src/opentcad/refsolver/derivation.md`에 같은 식을 따로 구현한다.

## (ⅰ) 식

n·p는 전자·정공 농도(cm^-3), ψ는 전위(V), V_t = kT/q, L은 edge 길이(`EdgeLength`), μ_n·μ_p는 이동도(cm²/(V·s)), U는 재결합률(srh.md).
J_n·J_p는 전자·정공 전류 밀도로 전극에서 소자 안으로 흘러드는 방향이 +인 conventional current다.

**(1)** 전자 전류, Scharfetter–Gummel (dd:36-55). v = (ψ_n0 − ψ_n1)/V_t로

J_n = q·μ_n·V_t / L · [ n_n1·B(v) + n_n1·v − n_n0·B(v) ]  (`kahan3(Electrons@n1*Bern01, Electrons@n1*vdiff, -Electrons@n0*Bern01)`)

**(2)** 정공 전류 (dd:58-75)

J_p = −q·μ_p·V_t / L · [ p_n1·B(v) − p_n0·B(v) − p_n0·v ]  (`kahan3(Holes@n1*Bern01, -Holes@n0*Bern01, -Holes@n0*vdiff)`)

**(3)** Bernoulli 함수 B(x) = x/(exp(x) − 1) (`Bern01` = `B(vdiff)`, 도함수는 `dBdx`). dd:13-28.
B(−x) = B(x) + x 항등식을 `Bern10` 모델 대신 `n_n1·v` 항으로 풀어 쓴 것이 (1)·(2)의 꼴이다(원본 주석에 `Bern10` 정의가 남아 있다).

**(4)** 전자 연속 방정식 (sp:269-285): ∂n/∂t = (1/q)∇·J_n − U. 정상 상태에서 ∇·J_n = q·U.
이산화: Σ_edge J_n·EdgeCouple + `ElectronGeneration`·NodeVolume = 0, `ElectronGeneration` = −q·U.

**(5)** 정공 연속 방정식 (sp:288-303): ∂p/∂t = −(1/q)∇·J_p − U. 정상 상태에서 ∇·J_p = −q·U.
이산화: Σ_edge J_p·EdgeCouple + `HoleGeneration`·NodeVolume = 0, `HoleGeneration` = +q·U.

**(6)** 시간 항 노드 모델: `NCharge` = −q·n, `PCharge` = +q·p. 정상 상태 풀이에는 기여하지 않지만 방정식에 `time_node_model`로 붙는다
(과도 해석을 하려면 필요하다). 변수 갱신은 `variable_update = "positive"`(n·p가 음수가 되지 않게).

**(7)** 재결합을 끈 영역의 생성항: `USRH` = `ElectronGeneration` = `HoleGeneration` = 0 (원본에 없는 새 함수 `create_zero_generation`).
연속 방정식이 `ElectronGeneration`·`HoleGeneration`을 부르고 결과 writer가 점마다 `USRH`를 읽으므로 셋을 모두 만들고,
Electrons·Holes 도함수 모델(`…:Electrons`, `…:Holes`)도 srh를 켠 경우와 같은 이름으로 만든다.

## (ⅱ) box 방법 이산화와 DEVSIM 모델 대응

| 식 | DEVSIM 모델 | 도함수 모델 |
| --- | --- | --- |
| (3) | edge `vdiff`, `Bern01` | `vdiff:Potential@n0/n1`, `Bern01:Potential@n0/n1`(문자열 직접 지정) |
| (1) | edge `ElectronCurrent` | Electrons·Potential·Holes에 대한 `…@n0`, `…@n1` (`simplify(diff())`) |
| (2) | edge `HoleCurrent` | Holes·Potential·Electrons에 대한 `…@n0`, `…@n1` |
| (6) | node `NCharge`, `PCharge` | `NCharge:Electrons`, `PCharge:Holes` |
| (4)·(5) | equation `ElectronContinuityEquation`, `HoleContinuityEquation` | |

- `kahan3`의 항 순서를 바꾸면 비트 단위로 같지 않다. 원본 순서 그대로다.
- 이동도는 문자열 인자(`mu_n`, `mu_p`)로 받아 식에 그대로 넣는다. 상수 이동도는 영역 파라미터 이름 `mu_n`·`mu_p`, Klaassen은 edge 모델 `mu_bulk_e`·`mu_bulk_h`다.
- 원본은 전류 모델이 없으면 Bernoulli를 먼저 만든다(`EnsureEdgeFromNodeModelExists`로 Potential·Electrons·Holes의 edge 값도 만든다).

## (ⅲ) DEVSIM 원본 함수·줄

| 우리 함수 | 원본 함수 | 원본 줄 |
| --- | --- | --- |
| `create_bernoulli` | `CreateBernoulli` | dd:13-28 |
| `create_electron_current` | `CreateElectronCurrent` | dd:36-55 |
| `create_hole_current` | `CreateHoleCurrent` | dd:58-75 |
| `create_electron_equation` | `CreateECE` | sp:269-285 |
| `create_hole_equation` | `CreateHCE` | sp:288-303 |
| `create_zero_generation` | (없음, 새 함수) | |

## (ⅳ) 파라미터

| 이름(`params.py`) | DEVSIM 이름 | 값 | 단위 | 원본 줄 |
| --- | --- | --- | --- | --- |
| `mu_n` | `mu_n` | 400 | cm²/(V·s) | sp:43, 135 |
| `mu_p` | `mu_p` | 200 | cm²/(V·s) | sp:44, 136 |

`V_t`·`ElectronCharge`는 poisson.md의 표와 같다. 문헌: 이 이동도는 DEVSIM 예제 값이다(도핑·전계 무관 상수).

## (ⅴ) 원본과 다른 점, 정밀도, 참조 솔버

- 함수를 `ds` 첫 인자로 바꾸고 snake_case로 이름을 붙였다. 식 문자열·모델 이름은 글자 단위로 같다. `create_zero_generation`만 새 함수다.
- 원본 주석 처리된 `Bern10` 식은 옮기지 않았다.

**extended 정밀도.** `opentcad.engine.set_precision(ds, True)`는 전역 파라미터 `extended_solver`, `extended_model`, `extended_equation`을 참으로 둔다
(각각 선형 풀이, 모델 평가, 방정식 조립을 80비트 확장 정밀도로 한다). 까닭: 두 솔버를 같은 노드에서 1e-6 안에서 비교하려면 DEVSIM 쪽 수치 잡음
(double에서 전류 바닥 약 1e-10 A/cm²)이 충분히 낮아야 한다(`docs/testing.md` §0.6, 비용은 double의 약 2.7배, 1D 37점 약 3.9 s).
관찰한 동작(`tests/test_engine_physics.py`): 설정한 적이 없으면 `get_parameter`가 "Cannot find parameter" 오류를 낸다(= 기본 double).
`reset_devsim()`은 세 파라미터를 지운다. 그래도 실행 루프는 끝에서 `set_precision(ds, False)` 뒤 `reset_devsim()`을 불러 reset 동작에 기대지 않는다.
`engine_info()["extended_precision"]`은 빌드 지원 여부(항상 참)이지 켜짐 여부가 아니다.

**참조 솔버와의 관계.** (1)–(5)와 poisson.md·contacts.md의 식을 `refsolver`가 DEVSIM 없이 numpy/scipy로 다시 구현한다(독립 구현, 코드 가져오지 않음).
식·상수·접촉 조건이 같아야 같은 노드에서 1e-6 안으로 일치하며(S1-8), 일치하지 않으면 한쪽 구현의 실수다.
