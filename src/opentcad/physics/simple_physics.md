# simple_physics 얇은 물리 층 유도 노트

`devsim_simple.py`가 부르는 DEVSIM 2.12.0 `python_packages/simple_physics.py`·`simple_dd.py`(Apache-2.0)가
만드는 식과 파라미터를 적는다. 코드는 원본을 부르기만 하고 식을 새로 쓰지 않는다. 줄 번호는
`.venv/Lib/site-packages/devsim/python_packages/`의 DEVSIM 2.12.0 파일 기준이다(`sp` = simple_physics.py,
`dd` = simple_dd.py).

독립 참조 솔버(`src/opentcad/refsolver/`)는 같은 식을 따로 구현해 두 구현을 같은 노드에서 맞대어 교차 확인한다.
참조 솔버의 식 번호와 유도는 `src/opentcad/refsolver/derivation.md`에 있고, 아래 식 1–7이 그쪽 식과 일대일로 대응한다.

## 1. 1단계가 부르는 함수

| 우리 함수(`devsim_simple.py`) | 부르는 DEVSIM 함수 | 원본 줄 |
| --- | --- | --- |
| `set_doping` | `model_create.CreateNodeModel`(NetDoping) | 노드 모델 `Donors - Acceptors` |
| `set_silicon_parameters` | `SetSiliconParameters` | sp:122-141 |
| `setup_potential_only` | `CreateSiliconPotentialOnly`, `CreateSiliconPotentialOnlyContact` | sp:144-186, 189-253 |
| `setup_drift_diffusion` | `CreateSiliconDriftDiffusion`(= `CreatePE`, `CreateBernoulli`, `CreateSRH`, `CreateECE`, `CreateHCE`), `CreateSiliconDriftDiffusionAtContact` | sp:324-329(306-321, 256-266, 269-285, 288-303), sp:332-396; dd:13-28 |
| `bias_name`, `set_bias` | `GetContactBiasName`(바이어스 전역 파라미터 `<전극>_bias`) | sp:47-48 |
| `contact_current` | `get_contact_current`(ECE, HCE) | DEVSIM 내장 |

호출 순서는 `tests/libs/_cases.py`가 검증한 조립과 같다: 도핑 → 파라미터 → 전위만(`setup_potential_only`) 풀기 →
Electrons·Holes를 진성 농도로 초기화 → 드리프트-확산(`setup_drift_diffusion`) 풀기 → 바이어스 올리기.

## 2. 만들어지는 식

1D box 이산화에서 노드 i의 잔차는 이어진 edge의 flux를 `EdgeCouple`로 곱해 더하고 노드 항을 `NodeVolume`으로
곱해 더한 값이다(DEVSIM 조립 규약: edge 모델은 n0에 +, n1에 −). ψ는 전위(V), n·p는 전자·정공 농도(cm^-3),
N = Donors − Acceptors = NetDoping, L은 edge 길이(`EdgeLength`), v = (ψ_n0 − ψ_n1)/V_t.

**식 1 (Poisson, 노드 모델 `PotentialNodeCharge` + edge `PotentialEdgeFlux`)** — sp:306-321, sp:144-186 (`PotentialEdgeFlux` sp:171, 178-186)

- edge: ε·E, E = (ψ_n0 − ψ_n1)/L
- 노드: −q·(p − n + N) (`kahan3(Holes, -Electrons, NetDoping)`, 합산 오차를 줄이는 보상 합)
- 변수 갱신은 `log_damp`(ψ 갱신량 감쇠), 전위만 푸는 단계에서는 n = n_i·exp(ψ/V_t), p = n_i²/n(sp:151-154)로 전하를 계산한다.

**식 2 (전자 전류, Scharfetter–Gummel)** — dd:36-55, `Bern01` = B(v) dd:13-28

J_n = q·μ_n·V_t / L · [ n_n1·B(v) + n_n1·v − n_n0·B(v) ]  (`kahan3(Electrons@n1*Bern01, Electrons@n1*vdiff, -Electrons@n0*Bern01)`)

B(x) = x/(exp(x) − 1) 은 Bernoulli 함수이고, B(−v) = B(v) + v 항등식을 `Bern10` 대신 `n_n1·v` 항으로 풀어 쓴 꼴이다.

**식 3 (정공 전류, SG)** — dd:58-75

J_p = −q·μ_p·V_t / L · [ p_n1·B(v) − p_n0·B(v) − p_n0·v ]

**식 4 (SRH 재결합)** — sp:256-266

U = (n·p − n_i²) / ( τ_p·(n + n1) + τ_n·(p + p1) ), 전자 생성 G_n = −q·U, 정공 생성 G_p = +q·U.

**식 5 (연속 방정식)** — sp:269-285(전자), sp:288-303(정공)

노드 i마다 전자: Σ_edge J_n·EdgeCouple + G_n·NodeVolume = 0, 정공: Σ_edge J_p·EdgeCouple + G_p·NodeVolume = 0
(정상 상태이므로 시간 항 `NCharge`·`PCharge`는 풀이에 기여하지 않는다). 변수 갱신은 `positive`(n·p가 음수가 되지 않게).

**식 6 (오믹 접촉, 전위)** — sp:189-253, 모델 문자열 sp:211-213, celec·chole sp:31-32

celec = 1e-10 + 0.5·|N + √(N² + 4·n_i²)|, chole = 1e-10 + 0.5·|−N + √(N² + 4·n_i²)|

접촉 노드에서 ψ − V_bias + ifelse(N > 0, −V_t·ln(celec/n_i), +V_t·ln(chole/n_i)) = 0.
곧 N > 0이면 ψ = V_bias + V_t·ln(celec/n_i), 아니면 ψ = V_bias − V_t·ln(chole/n_i).
ifelse는 N = 0에서 비대칭이다(N > 0 아님 → p형 쪽 식). `1e-10`은 완전 이온화 한계에서 로그 인수가 0이 되지 않게 하는 DEVSIM 상수다.

**식 7 (오믹 접촉, 캐리어)** — sp:332-396, 모델 문자열 sp:337-344

접촉 노드에서 n = ifelse(N > 0, celec, n_i²/chole), p = ifelse(N < 0, chole, n_i²/celec).
전류 적분은 접촉 노드에 이어진 edge의 J_n, J_p이고(`edge_current_model`), `get_contact_current`가 돌려준다.
부호는 전극에서 소자 안으로 흘러드는 방향이 +이며(`tests/libs/test_devsim_1d.py`가 확인), 1D 단위는 A/cm².

접촉 열평형의 ψ(끝) − ψ(0)은 식 6에서 곧바로 V_t·ln(celec(N_끝)·chole(N_0)/n_i²)이다(판정 S1-2).

## 3. 파라미터와 출처

`set_silicon_parameters`는 `SetSiliconParameters`(sp:122-141)로 기본값을 넣은 뒤, 받은 `dict[str, float]`의 모든
이름을 `set_parameter(device, region, name, value)`로 덮어쓴다. 키: Permittivity, ElectronCharge, n_i, T, kT, V_t,
mu_n, mu_p, n1, p1, taun, taup.

| 이름 | 값 | 원본 줄 | 비고 |
| --- | --- | --- | --- |
| Permittivity | 11.1 × 8.85e-14 F/cm | sp:36, 38, 127-129 | ε_si × ε_0 |
| ElectronCharge (q) | 1.6e-19 C | sp:34, 130 | |
| k | 1.3806503e-23 J/K | sp:35 | |
| T | 300 K | 인자 | 호출자가 준다 |
| kT, V_t | k·T, k·T/q (T = 300 K에서 0.0258872 V) | sp:133-134 | V_t를 상수로 박지 않는다. 0.0258872를 쓰면 0.8 V 전류가 S1-8을 어긴다(계획 단계 측정) |
| n_i | 1e10 cm^-3 | sp:41, 131 | |
| mu_n, mu_p | 400, 200 cm²/(V·s) | sp:43-44, 135-136 | 도핑·전계 무관 상수 이동도 |
| n1, p1 | n_i | sp:138-139 | SRH 기준 준위 |
| taun, taup | 기본 1e-5 s, 기준 소자 1e-7 s | sp:140-141 | 기준 소자는 구조 YAML `physics.params`가 덮어쓴다 |

값의 1차 출처는 `docs/testing.md` §0.1 표(DEVSIM 값과 같다). 이 모듈은 값을 갖지 않고 호출자가 주는 dict를
그대로 쓴다. 덮어쓰기가 실제로 먹는지는 `tests/test_engine_physics.py`가 τ = 1e-5와 1e-7의 0.6 V 전류가
다름으로 확인한다.

## 4. extended 정밀도

`opentcad.engine.set_precision(ds, True)`는 전역 파라미터 `extended_solver`, `extended_model`,
`extended_equation`을 참으로 둔다(각각 선형 풀이, 모델 평가, 방정식 조립을 80비트 확장 정밀도로 한다).
까닭: 두 솔버를 같은 노드에서 1e-6 안에서 비교하려면 DEVSIM 쪽 수치 잡음(double에서 전류 바닥 약 1e-10 A/cm²)이
충분히 낮아야 한다(`docs/testing.md` §0.6, 비용은 double의 약 2.7배, 1D 37점 약 3.9 s).

관찰한 동작(`tests/test_engine_physics.py`):

- 설정한 적이 없으면 `get_parameter`가 "Cannot find parameter" 오류를 낸다(= 기본 double).
- `reset_devsim()`은 세 파라미터를 지운다(다시 오류). 그래도 실행 루프는 끝에서 `set_precision(ds, False)` 뒤
  `reset_devsim()`을 불러 reset 동작에 기대지 않는다.
- `engine_info()["extended_precision"]`은 빌드 지원 여부(항상 참)이지 켜짐 여부가 아니다.

## 5. 참조 솔버와의 관계

이 모듈이 부르는 식 1–7을 `refsolver`가 DEVSIM 없이 numpy/scipy로 다시 구현한다(독립 구현, 코드 가져오지 않음).
식·상수·접촉 조건이 같아야 같은 노드에서 1e-6 안으로 일치하며(S1-8), 일치하지 않으면 한쪽 구현의 실수다.
