# 장채널 1D MOS Pao-Sah 유도 노트

`src/opentcad/paosah/mos1d.py`가 푸는 식과 맞춤 방법을 적는다. 코드 주석의 "식 (n)"은 이 문서의 번호다.

이 계산은 S3-1·S3-6의 해석 기준(SS_ref, V_th,ref)과 S3-7 재현의 기준점이다. DEVSIM 코드를 가져오지 않았고, numpy·scipy·math만 쓰며 devsim과 다른 opentcad 모듈을 import하지 않는다. 시뮬레이터와 같은 코드를 두 번 재지 않기 위해서다. 기대값과 허용 폭의 근거는 `docs/research/testing-basis.md` "SS_ref 재현"이다.

단위는 cm·s·V·K다. 반환 전류는 I_d L/W(A)다.

## §1 기호와 파라미터

| 기호 | 코드 | 기준 값 | 출처 |
|---|---|---|---|
| q | `MosInputs.q` | 1.6e-19 C | testing §0.1(DEVSIM simple_physics.py:34) |
| k | `MosInputs.k` | 1.3806503e-23 J/K | testing §0.1(simple_physics.py:35) |
| ε_0 | `MosInputs.eps_0` | 8.85e-14 F/cm | testing §0.1(simple_physics.py:36) |
| ε_si/ε_0 | `MosInputs.eps_si_r` | 11.1 | testing §0.1(simple_physics.py:38) |
| ε_ox/ε_0 | `MosInputs.eps_ox_r` | 3.9 | testing §0.1 |
| n_i | `MosInputs.n_i` | 1e10 cm^-3 | testing §0.1(simple_physics.py:41) |
| T | `MosInputs.temperature` | 300 K | basis 입력 |
| N_A | `MosInputs.n_a` | 1e17 cm^-3 | basis 입력 |
| t_ox | `MosInputs.t_ox` | 10 nm = 1e-6 cm | basis 입력 |
| μ | `MosInputs.mu` | 400 cm²/(V·s) | testing §0.1(simple_physics.py:43), 상수 이동도 |
| V_d | `MosInputs.v_d` | 0.05 V | basis 입력 |

`BASIS`가 이 값들의 고정 조합이다. 모듈 전역에 숨겨 둔 상수는 없고, 모든 함수가 `MosInputs`를 인자로 받는다.

열 전압과 산화막 정전용량:

    V_t = k T / q,   ε_si = ε_si,r ε_0,   C_ox = ε_ox,r ε_0 / t_ox

## §2 식

**(식 1) 평형 농도와 페르미 전위.** simple_physics 접촉식(chole)과 같다.

    p0 = N_A/2 + sqrt(N_A²/4 + n_i²),   n0 = n_i²/p0
    φ_F = V_t ln(p0/n_i),   ψ_b = −φ_F

게이트 ψ = V_g이고 일함수는 없으므로 진성 준위 기준 bulk 전위는 −φ_F다. 기준 입력에서 φ_F = 0.417252 V.

**(식 2) 무차원 변수.**

    u = (ψ − ψ_b)/V_t,   v = V/V_t

V는 전자 준페르미 준위의 source 대비 차(채널 방향 전위)다. u = 0은 중성 bulk, u_s는 표면 값이다.

**(식 3) 표면 전계.** 균일 N_A, Boltzmann 통계, 정공은 평형, 전자는 준페르미 준위 V를 따른다. 공간 전하는

    ρ/q = p0 (e^{−u} − 1) − n0 (e^{u−v} − 1)

이고 Poisson은 d²ψ/dx² = −ρ/ε_si다. 양변에 dψ/dx를 곱해 bulk(u = 0, 전계 0)에서 u까지 한 번 적분한다.

    (1/2) E² = −(q V_t/ε_si) ∫_0^u [p0 (e^{−u'} − 1) − n0 (e^{u'−v} − 1)] du'
             = (q V_t/ε_si) [p0 (e^{−u} + u − 1) + n0 (e^{−v}(e^u − 1) − u)]

따라서 전계의 크기는

    E(u, v) = sqrt(2 q V_t/ε_si) · sqrt( p0 g(u) + n0 (e^{−v}(e^u − 1) − u) ),
    g(u) = e^{−u} + u − 1

e^u − 1은 `expm1`로 계산한다. 코드는 E를 크기로 돌려준다(u < 0에서도 양수).

**(식 4) 게이트 식.** 산화막 전계는 일정하고 계면에서 전속이 이어지므로

    V_g = ψ_s + ε_si E(u_s, v)/C_ox,   ψ_s = ψ_b + u_s V_t

V_g와 v가 주어지면 u_s를 `brentq`로 푼다. 구간은 [1e-9, 60], `xtol` = 1e-14, `rtol` = 4 ε_mach. V_g ≥ 0이면 u = 1e-9에서 좌변이 −φ_F 근처로 V_g보다 작고 u = 60에서는 훨씬 커서 구간에 근이 있다.

**(식 5) 반전 전하.** 전자 농도는 n = n0 e^{u−v}이고 bulk 값은 n0 e^{−v}다. 초과 전자를 깊이로 적분한다. x는 계면(x = 0, u = u_s)에서 bulk(x → ∞, u = 0)로 깊어지고 dψ/dx = −E(E는 크기)이므로 dx = −V_t du/E(u, v)이다. 깊이 적분 ∫_0^∞ dx는 u에서 ∫_{u_s}^0이고, 음의 부호가 적분 한계를 뒤집어 ∫_0^{u_s}로 돌려놓는다.

    Q_i = q ∫ (n − n0 e^{−v}) dx = q V_t n0 e^{−v} ∫_0^{u_s} (e^u − 1)/E(u, v) du

u → 0에서 e^u − 1 ≈ u, E ∝ u(v = 0에서)이라 피적분 함수는 유한하다. 구적은 `quad`(`epsrel` = rtol/10, `epsabs` = 0, `limit` = 200)다.

**(식 6) Pao-Sah 전류.** 장채널(gradual channel)에서 전류 연속과 상수 이동도로

    I_d L/W = μ ∫_0^{V_d} Q_i(V_g, V) dV

바깥 구적은 `quad`(`epsrel` = rtol, 기본 1e-11)이고 안쪽(식 5)이 매 V마다 (식 4)를 새로 푼다.

**(식 7) 작은 u 급수.** u가 작으면 e^{−u} + u − 1의 세 항이 거의 상쇄해 double의 유효숫자를 잃는다. u = 1e-12에서 참값 g = 5e-25인데 계산값은 0 또는 ±1.1e-16이다. 곱해지는 p0 = 1e17이 이 잡음을 ±10 정도로 키우고, 정확한 p0 g = 5e-8과 비교가 안 된다. 그 결과 E² < 0이 되어 sqrt가 domain error를 내거나 brentq가 멈춘다(계획 D-17 실측). 그래서 |u| < 1e-3에서는 Taylor 급수를 쓴다.

    g(u) ≈ u² (1/2 − u/6 + u²/24)

버린 첫 항은 −u⁵/120이라 상대 오차 u³/60 ≤ 1.7e-11이다. 반대편 정확식의 상쇄 오차는 상대 ε_mach/(u²/2) ≈ 2e-10(u = 1e-3)이다. 둘 다 1e-9 아래라 전환점에서 값이 이어진다(시험 `test_series_branch_is_continuous_at_switch`).

v > 0이면 n0 항이 작은 u에서 음수 n0 u (e^{−v} − 1)를 낸다. E² > 0은 u > 2 n0 (1 − e^{−v})/p0(기준 입력에서 약 1.7e-14)에서 성립한다. (식 4)의 u 하한 1e-9는 이보다 크다. (식 5)의 적분 하한 0 근처는 구적 절점이 그 깊이까지 내려가지 않아 E² < 0 구간에 닿지 않는다(재현 시험이 통과하는 것이 그 확인이다).

**(식 8) 맞춤.** testing §0.8과 같다. 스윕은 V_g 0 → 2.5 V, 10 mV 간격이고 0.6–0.9 V는 5 mV(281점, `basis_grid`).

- V_th: I_d L/W = 1e-7 A가 되는 V_g. 이 값을 처음 넘는 두 점 사이에서 log10 I_d에 선형 보간한다.
- SS: I_d L/W ∈ [1e-10, 1e-8] A인 모든 점으로 V_g = a + SS log10 I_d를 최소제곱한다(기준에서 32점, V_g 0.695–0.850 V). 기울기 SS를 mV/dec로 낸다.
- μ_ext/μ: V_th + 1 V에 가장 가까운 격자 점에서 g_m을 중앙 차분(이웃 두 점의 차)으로 구하고 μ_ext = g_m/(C_ox V_d), 비 μ_ext/μ를 낸다. I_d L/W를 쓰므로 W/L은 이미 빠져 있다.

기대값(basis 표)과 이 코드의 재현값:

| 양 | basis | 재현 |
|---|---|---|
| SS | 79.765(허용 ±0.05 around 79.77) | 79.7647 |
| V_th | 0.9462 V | 0.94619 V |
| μ_ext/μ | 0.954 | 0.95401 |
| SS 맞춤 점 수 | 32 | 32 |
| I_d L/W(V_g = 0) | 1.3e-18 A | 1.29e-18 A |

**(식 9) 교과서 SS와 최대 공핍폭.** BRIEF의 근사식이다.

    W_dmax = sqrt(2 ε_si (2 φ_F)/(q N_A)),   C_dep = ε_si/W_dmax
    SS_textbook = ln10 · V_t (1 + C_dep/C_ox)

기준 입력에서 W_dmax = 101.23 nm, C_dep/C_ox = 0.28116, SS_textbook = 76.37 mV/dec(재현 76.367). 정밀값 79.765와의 차(+4.45%)는 근사에서 온다. 맞춤 구간의 표면 전위가 2φ_F보다 낮아 C_dep가 더 크고, 부임계 전류의 앞인자가 달라지기 때문이다(basis 참조).

## §3 구현 메모

- 모든 적분은 `epsabs` = 0이다. I_d가 1e-18 A까지 내려가므로 절대 허용 오차를 두면 작은 전류가 뭉개진다.
- 점마다 (식 4)의 근을 두 구적이 중첩해서 다시 푼다. 281점이 기준 환경에서 0.25 s 안팎이다.
- 틀린 상수 하나가 SS를 허용 폭 밖으로 옮기는지는 `tests/test_paosah.py`가 본다(q = 1.602e-19, t_ox × 1.01, n_i = 1.45e10, ε_si = 11.7 ε_0).
