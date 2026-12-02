# 전자 density gradient 유도 노트 (`density_gradient.py`)

전자 양자 보정 전위 Λ_n(DEVSIM 해 `Le`, V)을 푸는 density gradient 모델(`density_gradient.electron`)이다. 식과 이산화는
devsim/devsim_density_gradient 커밋 58bc1bb의 `dg_common.py`(`set_dg_parameters`, `setup_atox`, `setup_log_si_potential_only`,
`setup_log_si`, `setup_dg_edge`, `setup_dg_volume`, `setup_edge_volume`, `setup_dg_equation`, `setup_dg_contact`), `dg_physics.py`
(`CreateSiliconPotentialOnly`의 IntrinsicElectrons 꼴), `test_1d.py`(`ActivateLe2`, `gamma_ramp_n`)를 옮겼다(Copyright 2013 DEVSIM LLC,
Apache-2.0). 모델은 A. Wettstein, O. Penzin, E. Lyumkis, VLSI Design 15(4), 751–759 (2002)이고 산화막 경계 조건은
A.J. Garcia-Loureiro et al., IEEE TCAD 30(6), 841–851 (2011)이다(저장소 README). 코드 주석의 `(식 N)`은 아래 식 번호이고, 계획의 꼬리표와는
다음처럼 대응한다.

| 계획 꼬리표 | 이 노트 |
| --- | --- |
| DG-1 | 식 1(Λ_n 방정식) |
| DG-2 | 식 2(이산화: flux·edge 부피·노드 항) |
| DG-3 | 식 3(ln n 기울기의 두 꼴, DD 꼴 부호) |
| DG-4 | 식 4(경계: 산화막 계면 항, 오믹 접촉) |
| DG-5 | 식 5(계수 b_n, b_nox, x_np와 Γ 연속 단계) |
| DG-6 | 식 6(전위 전용 진성 농도, 전자 전류의 δ_n = −Λ_n) |
| DG-7 | 식 7(S4-5 어림: 문턱 전압 이동) |
| DG-8 | 식 8(DG 평형 SRH) |
| DG-9 | 식 9(바뀌지 않을 곳: 다이오드 낮은 바이어스 차 어림) |
| S6-3 | 식 10(나노시트 부띠 어림) |

할 일 19 본문은 다이오드 낮은 바이어스 어림을 "DG-8"이라 부르지만 계획 B-9는 SRH를 DG-8로 정했다. 이 노트는 B-9를 따라 SRH를 식 8, 다이오드
어림을 식 9로 둔다.

## 1. 식

q = 기본 전하(`ElectronCharge`), V_t = kT/q, n = 전자 농도, ħ = 환산 Planck 상수, m_0 = 전자 정지 질량.

**식 1 (Λ_n 방정식)** Wettstein 2002의 전자 density gradient 꼴이다.

Λ_n = −(b_n/2) ( ∇² ln n + ½ |∇ ln n|² )

전자 농도는 n = n_i exp((ψ − Λ_n − φ_n)/V_t)이다(식 6). 산화막 계면처럼 n이 급히 줄어드는 곳은 ∇² ln n < 0이라 Λ_n > 0이 되어 n을 줄인다
(양자 구속). 공핍층처럼 ln n이 거의 직선인 곳은 |∇ ln n|² 항이 남아 Λ_n < 0이다(식 9).

**식 2 (이산화)** 반도체 영역마다 방정식 `Lambda_e`(변수 `Le`, variable_update default)를 DEVSIM 상자 적분으로 만든다.

- edge 모델(flux) `del_log_n1` = ½ b_ne d_l_n
- edge 부피 적분 대상 `del_log_n2` = dim · ¼ b_ne · 1e8 · (1e-4 · d_l_n)²(= dim · ¼ b_ne d_l_n². 괄호 안은 원본 식을 그대로 옮기고 줄이지 않는다.
  dim은 `ds.get_dimension`, 아래 "edge 부피")
- 노드 모델 `Le_eqn` = Le − AtOx · b_nox · SurfaceArea / (NodeVolume · x_np)(식 4), `Le_eqn:Le` = 1

b_ne는 노드 모델 b_n의 edge 산술 평균이다. 노드 i의 잔차는 Σ_e ±del_log_n1·EdgeCouple + Σ_e del_log_n2·EdgeNodeVolume + Le_eqn·NodeVolume이다.
DEVSIM은 flux를 edge의 n0에 더하고 n1에서 빼며(원본 `setup_dg_edge` 주석) edge 부피 항은 두 노드에 모두 더한다. d_l_n = (ln n@n1 − ln n@n0)/L
이므로 flux 합은 ½ b_n Σ_j (ln n_j − ln n_i)/L_ij · EdgeCouple_ij ≈ ½ b_n ∇² ln n · V_i, edge 부피 합은 ¼ b_n |∇ ln n|² · V_i가 되어 잔차 0은 식 1과 같다
(Poisson 방정식이 Σ ε(ψ_i − ψ_j)/L·EdgeCouple + (−ρ)V = 0인 것과 같은 부호 규칙).

*edge 부피.* 영역 파라미터 `edge_node0_volume_model`·`edge_node1_volume_model`은 DEVSIM 내장 edge 모델 `EdgeNodeVolume`
(EdgeCouple·EdgeLength/(2·dim))을 가리키고(조립이 이 값을 명시한다. 상수 `model_create.BUILTIN_EDGE_VOLUME`) 적분 대상을 dim배한다:

dim · del_log_n2 × EdgeNodeVolume = dim · del_log_n2 · EC·EL/(2·dim) = 0.5 · EC · EL · del_log_n2

즉 모든 차원에서 edge가 두 끝 노드에 주는 몫이 0.5·EdgeCouple·EdgeLength다(아래 계수의 유도). 내장 이름은 다시 정의하지
않는다: DEVSIM 2.12.0의 내장 `NodeVolume`은 내장 `EdgeNodeVolume`에서 다시 평가되어(solve가 다시 평가한다), 그 이름을
0.5·EC·EL로 바꾸면 모든 노드 부피 적분(Poisson 전하, SRH, 식 4의 계면 항)이 2D에서 2배, 3D에서 3배가 된다(실측: tiny2d-gmsh
NodeVolume 합 3.0e-8 → 6.0e-8 cm²). 원본 `setup_edge_volume`은 내장 이름을 다시 정의한다.

이력: 이전 판은 제 이름의 edge 부피 모델(0.5·EC·EL)을 만들고 파라미터를 그쪽으로 돌렸다. 적분 값은 같고(반올림 수준),
파라미터를 내장 이름으로 두면 충돌 이온화(같은 파라미터에 내장 값을 두는 모델)와 함께 쓸 수 있다(아래 "충돌 이온화와의 공존").

*항등식 검사.* 이 적분은 내장 EdgeNodeVolume = EC·EL/(2·dim)에 기댄다. `assemble.quantum_potential_only`는 DG를 조립하는 반도체
영역마다 조립 전에 내장 `EdgeNodeVolume`·`EdgeCouple`·`EdgeLength`와 차원을 읽어 max|ENV − EC·EL/(2·dim)| / max|ENV|
(`density_gradient.edge_volume_deviation`)를 계산하고, 1e-12(`EDGE_VOLUME_TOLERANCE`)를 넘으면 PhysicsError("density_gradient.electron:
영역 <r>의 내장 EdgeNodeVolume이 EdgeCouple·EdgeLength/(2·dim)과 상대 <x>만큼 달라(원통 좌표 등) DG 항을 적분할 수 없다")를
던진다. 계획 실측: 판정·예제 메쉬 14개에서 값 ≤ 2.0e-16. 2D 원통 좌표(축대칭)는 내장 부피가 `CylindricalEdgeNodeVolume`이라
이 항등식이 다르다. 그 경우는 이 검사가 거부하고 따로 유도한다(후속). 도함수(변수 v의 @n0, @n1):

del_log_n1:v = ½ b_ne d_l_n:v,  del_log_n2:v = dim · ½ b_ne d_l_n d_l_n:v

*edge 부피 계수의 유도(사람 결정 #923).* edge 부피 항은 기울기 제곱 |∇f|²(f = ln n)을 노드 상자에 적분한다. edge 하나는 기울기의 한
방향 성분(Δf/EdgeLength)만 담고, 상자 방법의 Dirichlet 꼴 적분은

∫|∇f|² dV ≈ Σ_edge EdgeCouple·EdgeLength·(Δf/EdgeLength)²

이다(선형 f와 텐서 격자·Kuhn 사면체에서 정확히 같다: 각 축 edge가 제 방향 성분의 ∫(∂f/∂x_k)² dV를 담고 대각선 edge의
EdgeCouple은 0이다). 그러므로 edge가 두 끝 노드에 주는 몫은 차원과 무관하게 EdgeCouple·EdgeLength/2다. 1/(2·dim)은 등방 노드량
(생성항처럼 방향이 없는 양)의 box 부피 몫이다: Σ_edge EdgeCouple·EdgeLength = dim·V이므로 Σ_edge 2·EdgeCouple·EdgeLength/(2·dim) = Σ NodeVolume = V가
되지만, 이 항에 쓰면 ∫|∇f|²를 1/dim배로 센다. 원본 devsim_density_gradient 58bc1bb `setup_edge_volume`의 2D 0.25는 이 항을 절반으로
센다(1D 0.5만 맞다. upstream 결함으로 인계). 시험(`tests/test_physics_dg.py`)은 1D·2D 균일 격자와 3D Kuhn 사면체 상자 메쉬에서
모든 방향 성분이 0이 아닌 선형 f에 대해 DG 노드 몫 dim × 내장 EdgeNodeVolume으로
Σ_edge 2·dim·EdgeNodeVolume·(Δf/EdgeLength)² = ∫|∇f|² dV(상대 1e-12)를, 내장 몫만 쓰면 1/dim배가 됨을 함께 본다. 2D DG +
충돌 이온화(tests/data/stage6/dg-ii-2d.yaml)를 런너 흐름으로 조립한 뒤에도 같은 항등식이 상대 1e-12 안임을 본다. box 부피 항등식은 메쉬 기하 검사로만 남기고 이 계수의 근거로 쓰지 않는다.

계획 실측(1/4 GAA L20 3D, V_d 0.05 V, DG 끔 대비 1e-9 A에서의 ΔV, 계획 기록 `dg-coef-compare.json`): 계수 0.5에서 7.8 mV,
0.25에서 22.8 mV, 1/6에서 43.2 mV. 식 10의 S6-3 어림(E_1/q ≈ 21 mV)은 이 실측에 맞춰 고치지 않는다. 산화막 계면 노드 항
−AtOx·b_nox·SurfaceArea/(NodeVolume·x_np)(식 4)는 V_i를 곱하면 −(b_nox/x_np)·SurfaceArea라 차원과 무관하다(1D·2D·3D가 같은 식).

충돌 이온화와의 공존: 두 모델은 영역 파라미터 하나(`edge_node0·1_volume_model`)를 쓴다. DEVSIM 2.12.0에는 방정식별
edge 부피 모델을 고르는 길이 없다(`equation`의 인자는 적분할 `edge_volume_model` 이름뿐이고 그 부피는 이 파라미터가
정한다). 충돌 이온화의 생성항은 등방 노드량이라 1/(2·dim)이 맞고(impact_ionization.md 식 4) 내장 이름 `EdgeNodeVolume`을
같은 값(1D 0.5, 2D 0.25)으로 다시 정의하며 파라미터도 그 이름으로 둔다. DG도 같은 이름을 쓰고 적분 대상을 dim배하므로,
드리프트-확산 조립에서 나중에 부르는 충돌 이온화가 파라미터를 바꿔도 이 항의 적분은 0.5·EC·EL 그대로다. 두 모델은
1D·2D에서 함께 켤 수 있다(tests/data/stage6/dg-ii-2d.yaml이 `sim check`를 통과하고 수렴한다). 충돌 이온화는 3D에서 열리지 않는다.

**식 3 (ln n 기울기의 두 꼴)** d_l_n은 (ln n@n1 − ln n@n0)·EdgeInverseLength이고, 단계마다 다른 변수로 쓴다.

- 전위 전용 단계(전자 농도가 해가 아니다): n = n_i exp((ψ − Λ_n)/V_t)(식 6)에서
  d_l_n = ((ψ@n1 − ψ@n0) + (Λ@n0 − Λ@n1)) / V_t · EdgeInverseLength,
  d_l_n:Potential@n0 = −EIL/V_t, d_l_n:Potential@n1 = EIL/V_t, d_l_n:Le@n0 = EIL/V_t, d_l_n:Le@n1 = −EIL/V_t
  (`setup_log_si_potential_only` 그대로, EIL = EdgeInverseLength).
- 드리프트-확산 단계(전자 농도가 해다): d_l_n = ln(Electrons@n1 / Electrons@n0) · EIL,
  d_l_n:Electrons@n0 = −EIL/Electrons@n0, d_l_n:Electrons@n1 = EIL/Electrons@n1, Potential·Le 도함수는 0으로 다시 정의한다(앞 단계 도함수를 지운다).

원본과 다른 점(DD 꼴 부호): 원본 `setup_log_si`는 ln(Electrons@n0/Electrons@n1)이라 전위 전용 꼴과 부호가 반대다. 전위 전용 꼴에서
ln(n1/n0) = ((ψ1 − Λ1) − (ψ0 − Λ0))/V_t이므로 같은 d_l_n을 전자 농도로 쓰면 ln(n1/n0)이어야 두 단계의 식 1이 같은 방정식이 된다. 원본 README는 전체
드리프트-확산 경로가 "MOSCAP의 전위 + 전자 또는 정공 방정식" 말고는 시험되지 않았다고 적는다. 계획 단계 시제품에서 원본 부호는 1D 다이오드 DD
첫 반복에서 발산했고, 이 부호로 고치자 DD 열평형이 3회에 수렴했다.

**식 4 (경계)** AtOx는 반도체–절연체(SiO2) 계면 노드에서 1, 나머지 노드에서 0인 노드 해다(`setup_atox`: 계면의 반도체 쪽 `node_index`).
반도체–반도체 계면과 계면이 아닌 경계는 0이다. 계면 노드의 노드 항 −b_nox · SurfaceArea/(NodeVolume · x_np)는 V_i로 곱하면
−(b_nox/x_np) · SurfaceArea가 되어, 산화막 쪽으로 나가는 경계 flux를 b_nox/x_np(단위 넓이당, V·cm)로 두는 Garcia-Loureiro 2011 경계 조건이다
(산화막 안의 파동 함수가 감쇠 길이 x_np로 줄어든다고 보고 산화막 영역에는 Λ_n 방정식을 두지 않는다; 이 노트는 원본 구현을 옮기며 식의 단위와
부호만 확인했다). 모든 오믹 접촉에서 Λ_n = 0이다: 접촉 노드 모델 `Lambda_e_<접촉>` = Le, 도함수 1, contact 방정식 `Lambda_e`
(`setup_dg_contact`). 원본 1D 시험(`ActivateLe2`)은 실리콘 쪽 접촉 하나에만 이 방정식을 둔다. 오믹 접촉의 Λ_n = 0 덕분에 접촉 전위·접촉 캐리어 값은
고전 식(contacts.md) 그대로다.

**식 5 (계수와 Γ 연속 단계)** 원본 `set_dg_parameters`의 식(1e4는 m² → cm²)이다.

b_n = 1e4 · Γ_n · ħ² / (6 q m_n m_0)  (V·cm²),  b_nox = 1e4 · Γ_nox · ħ² / (6 q m_nox m_0)  (V·cm²),
x_np = 1e2 · ħ / (2 m_t m_0 q Φ_B)^½  (cm)

기본값(파라미터 표)으로 b_n = 4.1990e-16 V·cm²(Γ_n = 3.6, m_n = 1.0903), b_nox = 9.0837e-16 V·cm²(Γ_nox = 1, m_nox = 0.14),
x_np = 1.7401e-8 cm(m_t = 0.4, Φ_B = 3.15 eV)이다.

열평형 연속 단계(계획 B-10, 런너): 고전 전위 전용 solve → DG 전위 전용 모델 조립 → 인자 f = 0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.2, 0.4, 0.6, 0.8,
1.0마다 (Γ_n, Γ_nox) = f · (dg_gamma_n, dg_gamma_nox)로 두고 solve → 드리프트-확산 조립(식 3의 DD 꼴) → DD solve. f = 0에서는 b_n = b_nox = 0이라
Λ_n = 0이 바로 해다. 한 단계라도 수렴하지 않으면 열평형 실패다. 계획 단계 실측: L 2 µm MOSFET에서 0 V부터 전위와 Λ_n을 함께 풀면 둘째 반복에 NaN으로
발산했고 이 순서면 모두 수렴했다. solver_log.csv에는 이 단계가 `sweep = equilibrium`, `contact = density_gradient`, `bias = f`로 남는다.

Γ_nox 끝값: 1D MOSCAP 시험 경로(`test_1d.py` `gamma_ramp_n`)의 끝값 1.0을 쓴다. 원본 2D 예제(`test_2d.py:242`)는 Γ_nox를 0.25까지만 올리지만 저장소
README상 2D는 충분히 시험된 경로가 아니다. 계획 단계 L 2 µm 시제품은 1.0이었다.

**식 6 (전위 전용 진성 농도와 전자 전류)** 전위 전용 단계의 진성 농도를 Λ_n을 넣어 다시 정의한다(원본 `CreateSiliconPotentialOnly`의
IntrinsicElectrons·IntrinsicHoles 꼴, 원본의 지수 80 상한은 이 저장소 고전 식(poisson.md)에 없어 넣지 않는다):

n = n_i exp((ψ − Λ_n)/V_t),  p = n_i exp(−ψ/V_t)

IntrinsicCharge = p − n + NetDoping, PotentialIntrinsicCharge = −q·IntrinsicCharge와 그 Potential·Le 도함수. 드리프트-확산 단계의 전자는
유효 전위 ψ_eff,n = ψ + δ_n, δ_n = −Λ_n을 느낀다(effective_potential.md 식 2, 식 3): `vdiff_n` = ((ψ@n0 − Λ@n0) − (ψ@n1 − Λ@n1))/V_t,
δ_n:Le = −1. 정공은 고전 그대로(δ_p = 0)다. 전자 전류의 Le 도함수를 Jacobian에 넣는다.

**식 7 (S4-5 어림: 문턱 전압 이동)** 고전 대비 같은 반전 전하를 만드는 표면 전위 이동 Δψ_s를 삼각 우물 바닥 부띠로 어림한다(2D 결과 전에 적은 식).

Δψ_s = E_0/q − V_t ln( Σ_i N_2D,i exp(−(E_i − E_0)/kT) / (N_c kT/(q E_s)) )

E_i = (ħ²/(2 m_z,i))^{1/3} (9π q E_s / 8)^{2/3},  N_2D,i = g_i m_d,i kT / (π ħ²)

부띠: Δ2(m_z 0.916, g 2, m_d 0.19 m_0)와 Δ4(m_z 0.19, g 4, m_d 0.417 m_0)의 바닥 하나씩, E_0는 Δ2 바닥이다(Si 유효 질량은
T. Ando, A.B. Fowler, F. Stern, Rev. Mod. Phys. 54(2), 437–672 (1982)의 값). 표면 전계 E_s = Q_dep/ε_si,
Q_dep = (2 ε_si q N_A 2φ_F)^½, φ_F = V_t ln(N_A/n_i). 분모 N_c kT/(q E_s)는 고전 반전층(두께 kT/(qE_s))의 같은 표면 농도 면밀도이고 N_c는
Fermi–Dirac 파라미터 표의 값(S.M. Sze 2판 부록 G, 2.8e19 cm^-3)이다. 문턱 전압 이동:

ΔV_th = Δψ_s (1 + C_dep/C_ox),  C_dep = ε_si/W_dep, W_dep = (2 ε_si 2φ_F/(q N_A))^½, C_ox = ε_ox/t_ox

기준 소자(L 2 µm, N_A 1e17, t_ox 10 nm, ε_si 11.1, ε_ox 3.9, n_i 1e10, T 300 K) 손 계산: φ_F = 0.417252 V, E_s = 1.64876e5 V/cm,
E_0 = 52.101 meV, E_1 = 88.015 meV, N_2D = 4.1037e12·1.8013e13 cm^-2, N_c kT/(qE_s) = 4.3963e12 cm^-2, **Δψ_s = 34.724 mV**,
1 + C_dep/C_ox = 1.28116, **ΔV_th = 44.487 mV**(계획이 적은 약 45 mV). 판정량 `vth_shift` = V_th,on − V_th,off(§0.8)이고 비 = vth_shift/ΔV_th가
0.3–3이면 통과한다(부호는 +). 계획 단계 시제품 ΔV_th 38.01 mV는 비 0.85다(어림을 맞추는 데 쓰지 않는다).

계면 n 감소(부호만 판정): V_g = 2.5 V(L 2 µm 쌍 스윕의 마지막 점)에서 계면(y = 0) 채널 가운데 노드의 n이 켬 < 끔이다(`n_interface_ratio` < 1). 식 1에서
계면 노드는 Λ_n > 0이라 n이 줄어든다.

**식 8 (DG 평형 SRH)** 구조에 `srh`가 켜졌을 때만 SRH를 DG 평형에 맞춰 다시 정의한다(effective_potential.md 식 6의 DG 인자, γ_n = exp(−Λ_n/V_t)).

U = (n p − n_i² e^{−Λ_n/V_t}) / ( τ_p (n + n_1 e^{−Λ_n/V_t}) + τ_n (p + p_1) )

열평형(φ_n = φ_p)에서 n p = n_i² e^{−Λ_n/V_t}이라 U = 0이다. 고전 SRH를 그대로 두면 Λ_n ≠ 0인 곳에서 열평형 생성이 0이 아니다(계획 단계 실측: 1단계
다이오드 열평형 전류 2.7e-10 A/cm², S1-5 한도 9.6e-12 위; 이 식으로 1.3e-25). `srh`가 없으면 0 생성항(continuity.md)을 그대로 둔다.
γ_n의 노드 모델 `DG_gn`과 손 도함수 `DG_gn:Le` = −DG_gn/V_t를 USRH의 Le 도함수가 쓴다. 접촉 캐리어 값은 고전 그대로다(식 4).

**식 9 (바뀌지 않을 곳: 다이오드 낮은 바이어스 차 어림)** 1단계 다이오드(acceptor·donor 1e17)의 낮은 정방향 전류는 공핍층 SRH 전류이고
그 크기는 n_ie,eff = n_i e^{−Λ_n/(2V_t)}(식 8)에 비례한다. 공핍층의 ln n은 거의 직선이라 식 1에서 |∇ ln n|² = (E/V_t)² 항이 남고, 최대 전계 E_m에서

Λ_m ≈ −b_n E_m² / (4 V_t²),  ΔI/I ≈ −Λ_m/(2 V_t) = b_n E_m² / (8 V_t³)

E_m = (2 q V_bi N_A N_D / (ε_si (N_A + N_D)))^½, V_bi = V_t ln(N_A N_D/n_i²). ∇² ln n = ∇²ψ/V_t 항(½ b_n q N/(ε_si V_t) = 0.13 mV)은 접합 양쪽에서
부호가 바뀌어 빠진다. 손 계산(바이어스 0 극한): V_bi = 0.834505 V, E_m = 1.16585e5 V/cm, **Λ_m = −2.1291 mV**, **ΔI/I = 4.112%**. 정방향 V에서는
E_m² ∝ V_bi − V라 (V_bi − V)/V_bi배로 줄고, 0.3 V 위에서는 확산 전류(Λ_n = 0인 중성 영역이 정한다)가 커져 차가 더 줄어든다.

실측과 자릿수 비교(계획 단계 1단계 다이오드, Γ_n 3.6): 고전 SRH 시제품 0.05·0.1·0.2 V 차 5.0·3.4·2.0%, DG 평형 SRH(식 8) 3.34·3.01·1.97%,
0.3–0.6 V 0.37–0.75%, 0.7 V 1.00%, 0.75 V 1.06%. 어림 4.1%(0.05 V에서 (V_bi − V)/V_bi를 곱하면 3.9%)와 같은 자릿수다. 그래서 head 결정 Q-dg대로
판정 범위는 정방향 0.3–0.6 V에서 ≤ 1%(`diode_max_rel`, `cards_compare.DG_DIODE_RANGE`)이고 0.05–0.2 V는 진단이다.

알려진 한계: 1단계 다이오드 역방향은 −0.3 V까지 수렴하고 −0.4 V에서 NaN 해로 발산했다(계획 단계, B-11 가드가 미수렴으로 바꾼다). DG 판정은 역방향을
쓰지 않고(비교 배치의 `diagnostic` 자식) 다이오드 DG 역방향 수렴은 후속이다.

**식 10 (나노시트 부띠 어림, S6-3)** 6단계 GAA 나노시트(두께 T, 폭 W)의 양자 구속 문턱 이동을 두 방향 무한 우물의 바닥 에너지로
어림한다(3D 시뮬레이션을 돌리기 전에 적은 식이다).

E_1 = ħ²π²/(2 m_l T²) + ħ²π²/(2 m_t W²),  ΔV ≈ E_1/q

(100) Si Δ2 골짜기: 두께 방향 종 질량 m_l = 0.916 m_0, 폭 방향 횡 질량 m_t = 0.19 m_0(식 7의 Δ2 부띠 m_z와 m_d, Ando–Fowler–Stern
1982 값과 같다. `SUBBANDS[0]`을 그대로 쓴다). ħ·m_0는 상수 표(`CONSTANTS`)의 값, q는 `CONSTANTS["q"]`다. 기준 소자 T = 5 nm,
W = 20 nm(testing-basis 6b 기준 소자 표)에서 손 계산: ħ²π²/(2 m_l T²) = 16.4 meV, ħ²π²/(2 m_t W²) = 5.0 meV, **E_1 ≈ 21 meV**
(E_1/q ≈ 21 mV). 함수 `estimate_subband_shift(thickness, width)`(cm 입력, V 출력)가 이 식이다.

DG는 유효 질량 파라미터(`dg_m_n` 1.0903 등)에 따라 달라 자릿수만 본다(docs/research/testing-basis.md "허용 폭의 까닭":
0.3–3배, 7–63 mV). 이 어림을 시뮬레이션 값에 맞춰 고치지 않는다.

## 2. 파라미터 표

| 이름(`params.py`) | 값 | 단위 | 출처 |
| --- | --- | --- | --- |
| `dg_gamma_n` | 3.6 | 1 | devsim_density_gradient 58bc1bb test_1d.py: gamma_ramp_n Gamman stop=3.6; A. Wettstein et al., VLSI Design 15(4), 751–759 (2002) |
| `dg_gamma_nox` | 1.0 | 1 | 같은 파일 gamma_ramp_n Gammanox stop=1 |
| `dg_m_n` | 1.0903 | m_0 | dg_common.py: set_dg_parameters meff_elec = 1.0903*mass_electron(Cogenda 기본값) |
| `dg_m_nox` | 0.14 | m_0 | 같은 함수 b_nox의 0.14*mass_electron(산화막 전자 질량) |
| `dg_m_tunnel` | 0.4 | m_0 | 같은 함수 x_np의 0.4*mass_electron |
| `dg_barrier_n` | 3.15 | eV | 같은 함수 x_np의 3.15(Si/SiO2 전도대 장벽); A.J. Garcia-Loureiro et al., IEEE TCAD 30(6), 841–851 (2011) |

상수(`CONSTANTS`, YAML로 덮어쓰지 않는다): ħ = 1.054571596e-34 J·s(dg_common.py: set_dg_parameters hbar), m_0 = 9.10938188e-31 kg
(같은 함수 mass_electron). 계수 식에 숫자로 넣는다(DEVSIM 파라미터를 따로 만들지 않는다). q는 재료 파라미터 `ElectronCharge`(1.6e-19 C, 원본
SetUniversalParameters q와 같다)다.

## 3. 켜기 조건

- `continuity`가 필요하다. 1D·2D·3D(3D는 같은 조립: dim × 내장 EdgeNodeVolume = 0.5·EC·EL 적분(식 2), AtOx·SurfaceArea/NodeVolume 경계(식 4). 늘이기 3D가 같은
  단면 2D × W와 점별 1e-6 안이고 Λ가 z로 균일함을 `tests/stage6/test_dg_3d.py`가 본다).
- `continuity.electron_element`와 함께 쓸 수 없다(R8): 전자 전류는 edge 전류만 고친다.
- `statistics.fermi_dirac`·`bandgap_narrowing.slotboom`과 함께 쓸 수 없다(R9): 식 1·6의 n = n_i exp((ψ − Λ)/V_t)가 Boltzmann·n_i 기준이다.
- 충돌 이온화와 함께 쓸 수 있다(1D·2D, 생성항이 이 모델이 다시 정의한 `ElectronCurrent`를 이름으로 읽는다). 둘 다 내장
  `EdgeNodeVolume`을 쓴다(식 2 뒤 "충돌 이온화와의 공존").
- 내장 EdgeNodeVolume이 EC·EL/(2·dim)과 다른 좌표계(2D 원통 좌표 등)는 조립이 PhysicsError로 거부한다(식 2 "항등식 검사").
- 정공 density gradient와 산화막 영역의 Λ 방정식은 없다(후속).

## 4. 원본 대비 고친 점

- DD 꼴 d_l_n 부호(식 3).
- 산화막 영역에 Λ_n 방정식·변수를 두지 않는다(원본 `ActivateLe2` 꼴; 원본은 산화막에도 `Le`·`d_l_n` 모델을 만들지만 방정식이 없다).
- 계수 식의 ħ·m_0는 숫자로, q는 `ElectronCharge`, 질량비·장벽·Γ는 이 저장소 파라미터 이름(`dg_*`)이다. 원본 `Gamman`·`Gammanox`는 `dg_gamma_n`·
  `dg_gamma_nox`다. 정공 계수(b_p, b_pox, x_pp)는 옮기지 않았다.
- 전위 전용 진성 농도에 원본의 지수 80 상한이 없다(식 6). V_t는 원본 노드 모델 `V_t_edge` 대신 같은 값의 파라미터 `V_t`다.
- SRH를 DG 평형 꼴(식 8)로 다시 정의한다(원본 `CreateSRH`는 USRH = 0이다).
- 원본 1D 시험 스크립트의 Γ 순서(`test_1d.py`)는 Γ_n = 10, Γ_nox = 1로 첫 solve를 하고 `gamma_ramp_n`에서 Γ_nox를 1 → 1(걸음 없음), Γ_n을 10 → 3.6(걸음 1)으로
  내린다. MOSCAP 재현 시험(`tests/stage4b/test_dg_moscap.py`)은 이 순서와 원본 파라미터를 그대로 쓰고, 런너는 식 5의 연속 단계를 쓴다.
