# 충돌 이온화 유도 노트 (`impact_ionization.py`)

van Overstraeten–de Man 충돌 이온화(`impact_ionization.vanoverstraeten`)를 전자·정공 연속 방정식의 생성항으로 더한다. DEVSIM 원본에 이
모델이 없어 이 저장소가 새로 쓴 모듈이다. 연속 방정식에 생성항을 적분하는 틀(edge 부피)은 devsim/devsim_density_gradient 58bc1bb
`dg_common.py`의 `setup_edge_volume`·`setup_dg_equation`을 따른다(Copyright 2013 DEVSIM LLC, Apache-2.0). 코드 주석의 `(식 N)`은 아래
식 번호이고, 계획의 꼬리표와는 다음처럼 대응한다.

| 계획 꼬리표 | 이 노트 |
| --- | --- |
| II-1 | 식 1 |
| II-2 | 식 2 |
| II-3 | 식 3 |
| II-4 | 식 4 |
| II-5 | 식 5(S4-5 어림) |
| II-6 | 식 6(바뀌지 않을 곳) |
| (진단) | 식 7(Hu 기판 전류 해석식) |

## 1. 식

q = 기본 전하, F = 구동력(V/cm), J = 전류 밀도(A/cm²).

**식 1 (생성률)** R. van Overstraeten, H. de Man, Solid-State Electron. 13, 583–608 (1970)

G = ( α_n(F_n) |J_n| + α_p(F_p) |J_p| ) / q  (cm^-3 s^-1)

전자 α_n·|J_n|/q는 전자가 만드는 전자–정공 쌍, α_p·|J_p|/q는 정공이 만드는 쌍이다. 쌍마다 전자 하나와 정공 하나가 생긴다.

**식 2 (이온화 계수)** α = a exp(−b/F)(1/cm). 전자는 전 전계에서 한 벌이고 정공은 F = E_0에서 계수를 바꾼다.

α_n(F) = a_n exp(−b_n/F)

α_p(F) = a_p,lo exp(−b_p,lo/F) (F < E_0), a_p,hi exp(−b_p,hi/F) (F ≥ E_0)

E_0 = 4.0e5 V/cm에서 두 정공 식은 α_p = 9737–9740 /cm로 거의 이어진다. dα/dF = α b/F²(Jacobian의 손 도함수).

**식 3 (구동력, 전류 방향 전계 E∥J의 매끄러운 사영)** edge e마다 전계를 전류 방향으로 사영한 성분 max(0, E_e·J_c,e/|J_c,e|)를 구동으로 쓰고,
|J|와 max를 매끄러운 꼴로 쓴다(사람 결정 #706, 계획 B-25). c = n(J_c = `ElectronCurrent`), p(`HoleCurrent`)이고 아래 식은 edge마다다.

식 3a: s_c = sqrt(J_c² + j0²)

식 3b: x_c = E_e·J_c / s_c

식 3c: F_c = ½·( x_c + sqrt(x_c² + w²) ) + 1 V/cm

식 3d: ∂F_c/∂v@k = m_c·( [v = Potential]·(∂E_e/∂ψ@k)·J_c/s_c + E_e·(j0²/s_c³)·∂J_c/∂v@k ),  m_c = ½·( 1 + x_c/sqrt(x_c² + w²) )

(v ∈ {Potential, Electrons, Holes}, k ∈ {n0, n1}.) E_e는 edge `ElectricField` = (ψ@n0 − ψ@n1)·EdgeInverseLength이고 J_c는 edge 전류다. 셋 모두 n0 → n1
방향이 양이다. 드리프트 전류는 전계와 같은 방향의 전도 전류이므로(전자는 전계 반대로 움직이지만 전류는 전계 방향) 전자·정공 모두 "E J > 0"일 때
캐리어가 전계에서 에너지를 얻는다. 1 V/cm 바닥은 exp(−b/F)의 0 나눗셈을 막는 값이다.

- |J_c| ≫ j0이면 식 3a–3b는 x_c = E_e·sgn(J_c)(사영), 그 차는 −E_e·sgn(J_c)·j0²/(2 J_c²)다. |x_c| ≫ w이면 식 3c는 max(0, x_c) + 1이고 그 차는
  w²/(4|x_c|)다(x = 2e5 V/cm에서 0.0125 V/cm). 그래서 전류가 j0보다 크고 전계가 w보다 큰 edge에서는 아래의 이전 식과 같다.
- 이전 식(할 일 18–20): F_c = |E_e|·[E_e J_c > 0] + 1, 도함수는 Potential만, 방향 표시 자체의 도함수는 0이었다. drain n+ 표면(GIDL 자리)에서 J_n이
  0 근처(−2.5e-8 A/cm², E = −4.45e5 V/cm)인 edge의 방향 표시가 전위 1e-7 V 변화에도 뒤집혀(J_n ±6.1e-4 A/cm²) Newton이 정체했다(Jacobian 누락이
  아니다, `.omo/evidence/m4b-models/task-18-diag.md`). 식 3은 이 뒤집힘을 폭 j0(전류)·w(전계)로 잇고 그 도함수(식 3d)를 Jacobian에 넣는다.
- 상수 j0·w는 물리 파라미터가 아니라 1 V/cm 바닥과 같은 수치 정규화 상수다(문헌 출처 없음). `params.py`에 넣지 않고 모듈 상수
  `DRIVE_J0` = 1e-3 A/cm², `DRIVE_W` = 100 V/cm로 둔다. 고른 근거는 2절 (라)다.
- 손 도함수는 중간 edge 모델 `II_s_c`(식 3a), `II_a_c` = J_c/s_c(= ∂x_c/∂E), `II_b_c` = E_e·j0²/s_c³(= ∂x_c/∂J_c), `II_x_c`(식 3b), `II_dsm_c` = m_c
  (= ∂F_c/∂x_c)로 만든다. DEVSIM 2.12 식에는 sqrt가 없어 `pow(·, 0.5)`로 쓴다. x_c ≪ −w에서 식 3c의 x + sqrt(x² + w²)는 자릿수 상쇄가 있지만
  그때 F ≈ 1 V/cm라 α가 0이어서 G에 닿지 않는다. 식 3d와 식 4의 손 도함수는 tests/test_physics_ii.py가 edge 모델 값의 중앙 차분과
  대조한다(1D 소자에서 |J|가 j0 아래에서 위까지, x_c가 −w에서 +w 넘어까지 걸치는 상태).
- j0 이하 전류의 생성은 지운다: |J_c| ≪ j0이면 x_c ≈ E_e·J_c/j0이 작아 F_c ≈ w/2 + 1 = 51 V/cm이고 α_n(51) = a_n·exp(−24137)은 extended 정밀도
  최솟값(약 e^−11355)보다 작아 정확히 0이다. 예: 1단계 꼴 1D 다이오드 −2 V의 |J| ≈ 1e-7 A/cm²에서는 II가 꺼진다(이전 식에서는 전류 +0.39 %).

**식 4 (이산화)** edge 모델 `II_G`(A/cm³)를 연속 방정식의 `edge_volume_model`로 적분한다.

II_G = α_n(F_n) |J_n| + α_p(F_p) |J_p| = q G

전자 방정식: edge_volume_model = +II_G, 정공 방정식: edge_volume_model = −II_G(`II_G_p`).

까닭: DEVSIM 연속 방정식의 잔차는 (노드로 나가는 전류 합) + (생성항 × 부피)이고, SRH의 생성항은 ElectronGeneration = −q U, HoleGeneration = +q U(U는
순재결합률)다. 쌍 생성은 U를 −G로 두는 것과 같으므로 전자 쪽에 +q G, 정공 쪽에 −q G가 더해진다. 적분 부피는 edge가 두 끝 노드에 나눠 주는 몫이다.

EdgeNodeVolume = (1D) 0.5·EdgeCouple·EdgeLength, (2D) 0.25·EdgeCouple·EdgeLength, 파라미터 `edge_node0_volume_model`·
`edge_node1_volume_model`이 이 모델을 가리킨다(dg_common.py `setup_edge_volume`, 한 노드의 부피는 이 몫들의 합이다). edge 하나가 두 노드에
같은 몫을 주므로 edge 하나의 총 부피는 2·EdgeNodeVolume이다. 도함수 edge 모델 `II_G:<변수>@n0`·`@n1`(변수 = Electrons, Holes, Potential)은

dII_G/dx = α_n' F_n' |J_n| + α_n sgn(J_n) dJ_n/dx + α_p' F_p' |J_p| + α_p sgn(J_p) dJ_p/dx (α' = dα/dF)

이고 F'는 식 3d다(Potential·Electrons·Holes 모두). 모두 손으로 쓴다: 식을 펼쳐 DEVSIM `simplify`에 맡기면 끝나지 않았다(계획 단계 실측).
연속 방정식은 continuity.py와 같은 인자에 `edge_volume_model`만 더해 같은 이름으로 다시 정의한다. 오믹 접촉 노드는 접촉 방정식이 대신한다.

DEVSIM 식의 `sign()`은 2.12에서 음수에도 1을 돌려줘(실측) 쓰지 않는다. sgn(x)는 `ifelse(x < 0, -1, 1)`로 쓴다. 이 부호 때문에 손 도함수가 true 도함수의 반대 부호로
나왔던 것을 edge 모델 값 차분(상대 오차 1e-9)으로 잡아 고쳤다.

열평형 보호: `II_G`에 모든 접촉 바이어스가 0 V이면 0, 아니면 1인 edge 모델 `II_on`(`ifelse(Σ|<접촉>_bias| > 0, 1, 0)`)을 곱한다. 열평형(모든 접촉 0 V)은 전류가 0이라
쌍 생성도 0이므로 해와 전류가 그대로다. 필요한 까닭: 밴드갭 축소·Fermi–Dirac과 함께 켜면 드리프트-확산 열평형의 첫 해(진성 농도에서 시작해 전류가 1e7 A/cm² 꼴로 크다)에서 방향
조건 E J > 0이 반복마다 뒤집혀(조건의 도함수는 0이다) Newton이 한 주기에 갇혔다(n+ 1e20 다이오드 FD+II는 50회 반복에도 수렴하지 않았다). 바이어스가 0이 아닌
점에서는 식 4 그대로다(`II_on` = 1). `II_on`은 파라미터에만 기대므로 변수 도함수가 없다.

**식 5 (S4-5 어림, 1차 섭동 어림)** 충돌 이온화를 끈 자식(같은 바이어스·같은 메쉬)의 판정점 필드(`ElectricField`·`ElectronCurrent`·
`HoleCurrent` edge 값, 2D 필드가 남는 마지막 점 V_g = V_d = 1.5 V)에 식 2·3을 같은 파라미터로 적용한다. 구동력은 켠 실행과 같은 식 3a–3c다
(`drive_field`, 같은 상수 j0·w): 어림과 시뮬레이션이 같은 구동력을 써야 비가 조립·단위·부호·결합만 가른다.

I_b,est = Σ_e ( α_n(F_n,e) |J_n,e| + α_p(F_p,e) |J_p,e| ) · 2 V_e (A/cm, 단위 폭당)

V_e = EdgeNodeVolume_e(식 4의 식), 합은 반도체 영역의 모든 edge다. 켠 실행의 결과를 쓰지 않고 정의가 기계적이다. 판정량은 `ib_rel` =
(|I_body,on| − |I_body,off|)/I_d,off이므로 어림도 같은 꼴 I_b,est/I_d,off로 나눠 비교한다. 비 = ib_rel/어림이 0.3–3이면 통과한다. I_d 증가(`id_rel` > 0)는
부호만 본다.

까닭: α ∝ exp(−b/F)이고 b/E_m ≈ 10이라 최대 전계 E_m의 해석식이 10% 틀리면 어림이 약 e배 바뀐다. Hu 같은 의사 2D 해석식(식 7)으로는 0.3–3배를
가를 수 없다. 섭동 어림은 생성항의 조립·단위·부호·결합을 판정하고, α(E) 식과 파라미터는 출처 값 단위 시험(식 2의 E = 2e5, 4e5, 6e5 V/cm 값)이 판정한다.

**손 계산 표**(합성 필드, 2D, 식 3a–3c의 j0 = 1e-3 A/cm², w = 100 V/cm, 시험이 같은 입력을 쓴다): edge 세 개

| edge | E (V/cm) | J_n (A/cm²) | J_p (A/cm²) | EdgeCouple·EdgeLength (cm²) |
| --- | --- | --- | --- | --- |
| 1 | +2.0e5 | +1.0 | +0.5 | 4e-9 |
| 2 | +2.0e5 | −1.0 | −0.5 | 4e-9 |
| 3 | −5.0e5 | −2.0 | −0.2 | 8e-9 |

| 중간 값 | edge 1 | edge 2 | edge 3 |
| --- | --- | --- | --- |
| x_n = E J_n/s_n (V/cm, 식 3b) | 199999.9 | −199999.9 | 499999.9375 |
| x_p = E J_p/s_p (V/cm) | 199999.6 | −199999.6 | 499993.7501 |
| F_n (V/cm, 식 3c) | 200000.9125 | 1.0125 | 500000.9425 |
| F_p (V/cm) | 200000.6125 | 1.0125 | 499994.7551 |
| α_n (1/cm) | 1.4923991e3 | 0 | 5.9941047e4 |
| α_p (1/cm) | 5.9993223e1 | 0 | 2.2708371e4 |
| G·q = α_n\|J_n\| + α_p\|J_p\| (A/cm³) | 1.5223957e3 | 0 | 1.2442377e5 |
| V_e = 0.25·EdgeCouple·EdgeLength (cm²) | 1e-9 | 1e-9 | 2e-9 |
| 2 V_e G q (A/cm) | 3.0447915e-6 | 0 | 4.9769507e-4 |
| **I_b,est (A/cm)** | | | **5.0073987e-4** |

(edge 3은 F ≥ E_0라 α_p가 정공 고전계 계수 a_p,hi·b_p,hi를 쓴다. 이전 식 3의 같은 표는 F = 200001, 1, 500001 V/cm, I_b,est = 5.0074078e-4 A/cm였다:
식 3의 차는 상대 1.8e-6이다.)

**식 6 (바뀌지 않을 곳: 1단계 다이오드 0–0.6 V)** 1단계 다이오드(acceptor·donor 1e17, 길이 1 µm, 열평형 0 V)의 최대 전계는
E_m = 2 V_bi/W = 1.17e5 V/cm (V_bi = 0.8345 V, 공핍 폭 W = 1.43e-5 cm)이고 정방향 0.6 V에서는 더 작다. 전류 방향 전계가 E_m이라고 보수적으로 두면
α_n(1.2e5) = 24.65 /cm, α_p(1.2e5) = 0.0677 /cm이다. 전하 증배의 상대 변화는 ∫α dx이고

∫α_n dx ≤ α_n(1.2e5)·W = 3.5e-4, ∫α_p dx ≤ α_p(1.2e5)·W = 9.7e-7

이다(삼각형 전계 분포로 적분하면 각각 2.9e-5, 5.1e-8). 둘 다 1%보다 두 자릿수 이상 작다. 그래서 II를 켠 다이오드의 정방향 0–0.6 V 전류는
끈 것과 1% 안(`diode_max_rel` ≤ 0.01)이다. 역방향 −2 V는 전계 2.2e5 V/cm에서 증배가 % 단위가 되어 쓰지 않는다. 계획 단계 시제품에서 E∥J 구동의 0–0.6 V 차는
2e-15, 열평형 전류는 5.8e-26 A/cm²였다. 매끄러운 사영(식 3)은 구동력을 키우지 않는다(F_c ≤ max(0, E·sgn J) + w/2 + 1, 식 3c)라 이 위쪽 어림이 그대로
성립한다.

**식 7 (진단: Hu 기판 전류 해석식)** 판정이 아닌 참고값이다.

I_b/I_d = (a_n/b_n) (V_d − V_dsat) exp( −b_n l / (V_d − V_dsat) ), l = sqrt( ε_si t_ox x_j / ε_ox ), V_dsat = V_gt = V_g − V_th

V_g = V_d = 1.5 V에서는 V_d − V_dsat = V_th다. L = 0.5 µm 소자: t_ox = 10 nm, x_j = 0.1 µm, ε_si = 11.1, ε_ox = 3.9로 l = 53.349 nm이고
V_th(L = 0.5 µm, V_d = 0.05 V) = 0.91356 V(`VTH_L0P50_LIN`, testing-basis "4단계 실측" 표)를 쓰면 I_b/I_d = 3.9393e-4다. 계획이 2D 결과 전에 적은 값은
3.98e-4다. 같은 식에서 3.98e-4가 되려면 V_th가 0.9148 V여야 하고(V_th가 1.5 mV 다르면 값이 1% 다르다), 계획의 3.98e-4는 계획 단계 손 계산의 반올림 값이다.
같은 식과 입력은 구현과 독립 검증에서 모두 3.9393e-4를 준다. 이 노트와 함수는 위 입력으로 계산한 값을 쓴다. 계획 단계 시제품 I_b/I_d = 4.10e-3은 이 값의 약 10.4배(계획의 10.3배는 3.98e-4 기준)이고,
이유는 식 5의 까닭과 같다: α가 exp(−b/F)이라 해석식의 특성 길이 l 가정(F가 길이 l에 걸쳐 일정하다는 가정)이 지수에 들어가 값을 한 자릿수 바꾼다.

## 2. 구동력 선택 근거(계획 단계 실측)

L 0.5 µm, 상수 이동도 + II, 같은 메쉬로 세 가지를 바꿔 보았다.

- (가) edge 전계 크기 |E|: 수렴은 빨랐지만 V_d = 0.05 V에서도 I_b/I_d가 1.4e-4였다. 전자가 감속되는 소스 접합 내부 전계와 게이트 수직 전계에서도 생성을
  세는 가짜 생성이다. V_d = 1.5 V의 4.11e-3은 E∥J의 4.10e-3과 거의 같아, 그 바이어스의 생성은 drain 쪽 실제 생성이다.
- (나) 준페르미 전위 기울기: 1/n 도함수 탓에 V_g = 0에서 drain을 0.19 V 올리는 걸음도 발산했다(NaN 해).
- (다) E∥J(식 3): relative_error 1e-12에서 0.1 V 걸음마다 Newton 9–13회로 수렴, 1단계 다이오드 0–0.6 V 차 2e-15, 열평형 전류 5.8e-26 A/cm².

(가)는 거짓 생성, (나)는 수렴 실패라 쓰지 않고 (다)를 썼다. 계획 단계 확인: E∥J 시제품에서 끈 자식 필드로 계산한 I_b,est = 1.88524e-3 A/cm, 켠 자식 body 전류
1.88525e-3 A/cm(비 0.99999), I_d +0.460%.

- (라) E∥J의 매끄러운 사영(식 3, 사람 결정 #706): (다)의 방향 표시 ifelse(E J > 0)가 L 0.5 µm sat(relative_error 1e-12)에서 Newton을 정체시켰다
  (task-18-diag.md: drain n+ 표면 edge의 방향 뒤집힘, 정공 상대 잔차 4.5e-7–1.5e-5에서 멈춤, |E| 변형은 4회 이차 수렴). 진단 dx18
  (`.omo/evidence/m4b-models/task-dx18.md`, 같은 구조·허용치·반분 규칙의 하네스, 배치 solver_log를 반복 수까지 재현)의 사실:
  - (다) 그대로도 반분으로 16/16점을 relative_error 1e-12에서 끝낸다: 벽시계 992 s, 100회 실패 시도 8번(drain 0 → 1.5 V에서 4번, V_g 0.1 V 목표에서 4번,
    걸음을 0.00625 V까지 줄여 지난다).
  - 매끄러운 사영 C1(j0 = 1e-3 A/cm², w = 100 V/cm): 16/16, 595 s, 실패 2번(drain은 한 걸음 25회). C2(j0 = 1 A/cm², w = 100 V/cm): 16/16, 541 s, 실패 2번.
    실패 수 차이는 시료 1개씩이라 인과로 말하지 않는다. 반복 경로가 수렴을 가른다는 진단과 맞는다.

**j0·w를 고른 근거(식 3a–3c의 상수).** 판정점 V_g = V_d = 1.5 V 값을 (다)의 제품 식과 비교했다(dx18 4절, 끈 자식 같음).

| 양 | (다) 제품 식 | C1 (1e-3, 100) | C1 상대차 | C2 (1, 100) | C2 상대차 |
| --- | --- | --- | --- | --- | --- |
| I_d,on (A/cm) | 4.620538605e-1 | 4.620538608e-1 | 6.5e-10 | 4.620538177e-1 | 9.3e-8 |
| I_body,on (A/cm) | −1.885252e-3 | −1.885253e-3 | 5.3e-7 | −1.885206e-3 | 2.4e-5 |
| ib_rel | 4.098912e-3 | 4.098913e-3 | 2.4e-7 | 4.098811e-3 | 2.5e-5 |
| 어림(식 5, 같은 구동력) | 4.098877e-3 | 4.098878e-3 | 2.4e-7 | 4.098828e-3 | 1.2e-5 |
| 100회 실패 시도(16점 경로) | 8 | 2 | | 2 | |

사람 결정 #706 (a)는 판정점 값이 제품 식과 상대 1e-5 안이기를 요구한다. C2는 I_body·ib_rel·어림이 1.2e-5–2.5e-5로 넘고 C1은 5.3e-7 안이라
j0 = 1e-3 A/cm²(C1)을 쓴다. 이 값은 이전 진단의 뒤집힘 진폭(J_n ±6.1e-4 A/cm²)을 덮는 가장 작은 자릿수이고, 채널·접합 전류 밀도(약 1e4–1e6 A/cm²)보다
7자릿수 이상 작다. 약반전 차도 작다: I_body는 V_g = 0.7 V에서 C1·제품 모두 2.273e-7 A/cm(C2는 1.743e-7, −23 %), V_g ≤ 0.3 V에서 C1의 on/off = 1(제품 식은
V_g = 0에서도 |J| ≈ 1e-8 A/cm² edge의 생성으로 I_d를 3.6 % 올렸다). w = 100 V/cm는 F(x = 0) = w/2 + 1 = 51 V/cm에서 exp(−b_n/F) = e^−24137이 extended
최솟값 아래라 α가 정확히 0이 되는 값이다(제품 식의 "E J ≤ 0이면 구동 0"을 그대로 지킨다). w = 1e3이면 e^−2457 ≈ 1e−1067이 남고, 탐색
(j0, w) = (1e-2, 1e3)은 drain ramp에서 실패했다(dx18 2절 표, 공식 선택이 아닌 탐색).

## 3. 파라미터 표

| 이름(`params.py`) | 값 | 단위 | 출처 |
| --- | --- | --- | --- |
| `ii_an` | 7.03e5 | 1/cm | R. van Overstraeten, H. de Man, Solid-State Electron. 13, 583–608 (1970) 전자 a(전 전계) |
| `ii_bn` | 1.231e6 | V/cm | 같은 논문 전자 b |
| `ii_ap_lo` | 1.582e6 | 1/cm | 같은 논문 정공 a(E < 4e5 V/cm) |
| `ii_bp_lo` | 2.036e6 | V/cm | 같은 논문 정공 b(E < 4e5 V/cm) |
| `ii_ap_hi` | 6.71e5 | 1/cm | 같은 논문 정공 a(E ≥ 4e5 V/cm) |
| `ii_bp_hi` | 1.693e6 | V/cm | 같은 논문 정공 b(E ≥ 4e5 V/cm) |
| `ii_E0` | 4.0e5 | V/cm | 같은 논문 정공 전계 구간 경계 |

식 2 값(단위 시험의 기준, 상대 1e-12): E = 2e5 → α_n 1492.3572126782815, α_p 59.9913525284744; E = 4e5 → α_n 32390.231868772287, α_p 9740.272911973285(고전계 구간);
E = 6e5 → α_n 90349.9284523838, α_p 39928.98376368137.

## 4. 켜기 조건

- `continuity`가 필요하다. SRH는 있어도 없어도 된다(생성항이 SRH와 따로 더해진다).
- `continuity.electron_element`(요소 전자 전류)와는 함께 쓸 수 없다(R8): 생성항은 edge 전류 `ElectronCurrent`·`HoleCurrent`와 edge 전계 위에서 만들어진다.
- 밴드갭 축소·Fermi–Dirac과는 함께 쓸 수 있다. 이 모델은 켠 모델이 다시 정의한 `ElectronCurrent`·`HoleCurrent`를 이름으로 읽고 연속 방정식을 마지막에 다시
  정의하므로 유효 전위 전류가 그대로 구동력에 들어간다. 열평형(전류 0)에서는 생성이 0이라 열평형 해와 전류가 바뀌지 않는다.
- `density_gradient.electron`과는 2D에서 함께 쓸 수 없다(R11). 두 모델이 영역 파라미터 `edge_node0·1_volume_model` 하나를 제 edge 부피
  모델로 바꾸고(식 4의 `EdgeNodeVolume` 0.25·EC·EL, density_gradient.md 식 2의 `DG_EdgeNodeVolume` 0.5·EC·EL) DEVSIM 2.12.0은
  방정식별 edge 부피 모델을 받지 않는다. 드리프트-확산 조립에서 이 모델이 나중에 불려 DG의 edge 부피 항을 절반으로 센다. 1D는 두 계수가
  0.5로 같아 허용한다. 문구: "density_gradient.electron과 impact_ionization.*은 함께 쓸 수 없다(edge 부피 모델 파라미터를 나눠 써
  DG 항이 바뀐다)".
- 차원: 1D·2D(EdgeNodeVolume의 계수만 다르다).

## 5. 원본과 다른 점

DEVSIM 원본에 충돌 이온화가 없다. edge 부피 모델과 `edge_node{0,1}_volume_model` 파라미터는 devsim_density_gradient 58bc1bb `dg_common.py`
`setup_edge_volume`(1D 0.5·EdgeCouple·EdgeLength, 2D 0.25·EdgeCouple·EdgeLength)을 그대로 옮겼고, 3D(1/6)는 이 저장소가 다루지 않아 옮기지 않았다.
