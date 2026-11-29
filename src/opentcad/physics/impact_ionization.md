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

**식 3 (구동력, 전류 방향 전계 E∥J)** edge e마다 전류와 같은 방향의 전계 성분만 구동으로 쓴다.

F_n = |E_e| (E_e J_n,e > 0), 아니면 0, 여기에 1 V/cm를 더한다. F_p는 J_p,e로 같은 꼴이다.

E_e는 edge `ElectricField` = (ψ@n0 − ψ@n1)·EdgeInverseLength이고 J_e는 edge `ElectronCurrent`·`HoleCurrent`다. 셋 모두 n0 → n1 방향이 양이다.
드리프트 전류는 전계와 같은 방향의 전도 전류이므로(전자는 전계 반대로 움직이지만 전류는 전계 방향) 전자·정공 모두 "E J > 0"일 때
캐리어가 전계에서 에너지를 얻는다. 1 V/cm 바닥은 exp(−b/F)의 0 나눗셈을 막는 값이고 α는 exp(−1.2e6)으로 0이다.
도함수는 F_n:Potential@n0 = sgn(E_e)·(ElectricField:Potential@n0) (E_e J_n,e > 0일 때), 아니면 0이다. Electrons·Holes에 대한 F의 도함수와 방향
표시(E J > 0 조건) 자체의 도함수는 0으로 둔다(방향이 뒤집히는 edge는 근사 Jacobian이다).

**식 4 (이산화)** edge 모델 `II_G`(A/cm³)를 연속 방정식의 `edge_volume_model`로 적분한다.

II_G = α_n(F_n) |J_n| + α_p(F_p) |J_p| = q G

전자 방정식: edge_volume_model = +II_G, 정공 방정식: edge_volume_model = −II_G(`II_G_p`).

까닭: DEVSIM 연속 방정식의 잔차는 (노드로 나가는 전류 합) + (생성항 × 부피)이고, SRH의 생성항은 ElectronGeneration = −q U, HoleGeneration = +q U(U는
순재결합률)다. 쌍 생성은 U를 −G로 두는 것과 같으므로 전자 쪽에 +q G, 정공 쪽에 −q G가 더해진다. 적분 부피는 edge가 두 끝 노드에 나눠 주는 몫이다.

EdgeNodeVolume = (1D) 0.5·EdgeCouple·EdgeLength, (2D) 0.25·EdgeCouple·EdgeLength, 파라미터 `edge_node0_volume_model`·
`edge_node1_volume_model`이 이 모델을 가리킨다(dg_common.py `setup_edge_volume`, 한 노드의 부피는 이 몫들의 합이다). edge 하나가 두 노드에
같은 몫을 주므로 edge 하나의 총 부피는 2·EdgeNodeVolume이다. 도함수 edge 모델 `II_G:<변수>@n0`·`@n1`(변수 = Electrons, Holes, Potential)은

dII_G/dx = α_n' F_n' |J_n| + α_n sgn(J_n) dJ_n/dx + α_p' F_p' |J_p| + α_p sgn(J_p) dJ_p/dx (α' = dα/dF)

이고 F'는 Potential에서만 0이 아니다. 모두 손으로 쓴다: 식을 펼쳐 DEVSIM `simplify`에 맡기면 끝나지 않았다(계획 단계 실측).
연속 방정식은 continuity.py와 같은 인자에 `edge_volume_model`만 더해 같은 이름으로 다시 정의한다. 오믹 접촉 노드는 접촉 방정식이 대신한다.

DEVSIM 식의 `sign()`은 2.12에서 음수에도 1을 돌려줘(실측) 쓰지 않는다. sgn(x)는 `ifelse(x < 0, -1, 1)`로 쓴다. 이 부호 때문에 손 도함수가 true 도함수의 반대 부호로
나왔던 것을 edge 모델 값 차분(상대 오차 1e-9)으로 잡아 고쳤다.

열평형 보호: `II_G`에 모든 접촉 바이어스가 0 V이면 0, 아니면 1인 edge 모델 `II_on`(`ifelse(Σ|<접촉>_bias| > 0, 1, 0)`)을 곱한다. 열평형(모든 접촉 0 V)은 전류가 0이라
쌍 생성도 0이므로 해와 전류가 그대로다. 필요한 까닭: 밴드갭 축소·Fermi–Dirac과 함께 켜면 드리프트-확산 열평형의 첫 해(진성 농도에서 시작해 전류가 1e7 A/cm² 꼴로 크다)에서 방향
조건 E J > 0이 반복마다 뒤집혀(조건의 도함수는 0이다) Newton이 한 주기에 갇혔다(n+ 1e20 다이오드 FD+II는 50회 반복에도 수렴하지 않았다). 바이어스가 0이 아닌
점에서는 식 4 그대로다(`II_on` = 1). `II_on`은 파라미터에만 기대므로 변수 도함수가 없다.

**식 5 (S4-5 어림, 1차 섭동 어림)** 충돌 이온화를 끈 자식(같은 바이어스·같은 메쉬)의 판정점 필드(`ElectricField`·`ElectronCurrent`·
`HoleCurrent` edge 값, 2D 필드가 남는 마지막 점 V_g = V_d = 1.5 V)에 식 2·3을 같은 파라미터로 적용한다.

I_b,est = Σ_e ( α_n(F_n,e) |J_n,e| + α_p(F_p,e) |J_p,e| ) · 2 V_e (A/cm, 단위 폭당)

V_e = EdgeNodeVolume_e(식 4의 식), 합은 반도체 영역의 모든 edge다. 켠 실행의 결과를 쓰지 않고 정의가 기계적이다. 판정량은 `ib_rel` =
(|I_body,on| − |I_body,off|)/I_d,off이므로 어림도 같은 꼴 I_b,est/I_d,off로 나눠 비교한다. 비 = ib_rel/어림이 0.3–3이면 통과한다. I_d 증가(`id_rel` > 0)는
부호만 본다.

까닭: α ∝ exp(−b/F)이고 b/E_m ≈ 10이라 최대 전계 E_m의 해석식이 10% 틀리면 어림이 약 e배 바뀐다. Hu 같은 의사 2D 해석식(식 7)으로는 0.3–3배를
가를 수 없다. 섭동 어림은 생성항의 조립·단위·부호·결합을 판정하고, α(E) 식과 파라미터는 출처 값 단위 시험(식 2의 E = 2e5, 4e5, 6e5 V/cm 값)이 판정한다.

**손 계산 표**(합성 필드, 2D, 시험이 같은 입력을 쓴다): edge 세 개

| edge | E (V/cm) | J_n (A/cm²) | J_p (A/cm²) | EdgeCouple·EdgeLength (cm²) |
| --- | --- | --- | --- | --- |
| 1 | +2.0e5 | +1.0 | +0.5 | 4e-9 |
| 2 | +2.0e5 | −1.0 | −0.5 | 4e-9 |
| 3 | −5.0e5 | −2.0 | −0.2 | 8e-9 |

| 중간 값 | edge 1 | edge 2 | edge 3 |
| --- | --- | --- | --- |
| E J > 0 | 참 | 거짓 | 참 |
| F = F_n = F_p (V/cm) | 200001 | 1 | 500001 |
| α_n (1/cm) | 1.4924031e3 | 0 | 5.9941064e4 |
| α_p (1/cm) | 5.9994406e1 | 0 | 2.2709331e4 |
| G·q = α_n\|J_n\| + α_p\|J_p\| (A/cm³) | 1.5224003e3 | 0 | 1.2442399e5 |
| V_e = 0.25·EdgeCouple·EdgeLength (cm²) | 1e-9 | 1e-9 | 2e-9 |
| 2 V_e G q (A/cm) | 3.0448007e-6 | 0 | 4.9769598e-4 |
| **I_b,est (A/cm)** | | | **5.0074078e-4** |

(edge 3은 F ≥ E_0라 α_p가 정공 고전계 계수 a_p,hi·b_p,hi를 쓴다.)

**식 6 (바뀌지 않을 곳: 1단계 다이오드 0–0.6 V)** 1단계 다이오드(acceptor·donor 1e17, 길이 1 µm, 열평형 0 V)의 최대 전계는
E_m = 2 V_bi/W = 1.17e5 V/cm (V_bi = 0.8345 V, 공핍 폭 W = 1.43e-5 cm)이고 정방향 0.6 V에서는 더 작다. 전류 방향 전계가 E_m이라고 보수적으로 두면
α_n(1.2e5) = 24.65 /cm, α_p(1.2e5) = 0.0677 /cm이다. 전하 증배의 상대 변화는 ∫α dx이고

∫α_n dx ≤ α_n(1.2e5)·W = 3.5e-4, ∫α_p dx ≤ α_p(1.2e5)·W = 9.7e-7

이다(삼각형 전계 분포로 적분하면 각각 2.9e-5, 5.1e-8). 둘 다 1%보다 두 자릿수 이상 작다. 그래서 II를 켠 다이오드의 정방향 0–0.6 V 전류는
끈 것과 1% 안(`diode_max_rel` ≤ 0.01)이다. 역방향 −2 V는 전계 2.2e5 V/cm에서 증배가 % 단위가 되어 쓰지 않는다. 계획 단계 시제품에서 E∥J 구동의 0–0.6 V 차는
2e-15, 열평형 전류는 5.8e-26 A/cm²였다.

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

(가)는 거짓 생성, (나)는 수렴 실패라 쓰지 않고 (다)를 쓴다. 계획 단계 확인: E∥J 시제품에서 끈 자식 필드로 계산한 I_b,est = 1.88524e-3 A/cm, 켠 자식 body 전류
1.88525e-3 A/cm(비 0.99999), I_d +0.460%.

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
- 차원: 1D·2D(EdgeNodeVolume의 계수만 다르다).

## 5. 원본과 다른 점

DEVSIM 원본에 충돌 이온화가 없다. edge 부피 모델과 `edge_node{0,1}_volume_model` 파라미터는 devsim_density_gradient 58bc1bb `dg_common.py`
`setup_edge_volume`(1D 0.5·EdgeCouple·EdgeLength, 2D 0.25·EdgeCouple·EdgeLength)을 그대로 옮겼고, 3D(1/6)는 이 저장소가 다루지 않아 옮기지 않았다.
