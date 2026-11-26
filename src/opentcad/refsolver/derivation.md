# 1D 참조 솔버 유도 노트

`src/opentcad/refsolver/`가 푸는 식과 그 이산화·Newton·단자 전류를 적는다. 코드 주석의 "식 (n)"은 이 문서의 번호다.

이 솔버는 DEVSIM 2.12.0 `python_packages/simple_physics.py`·`simple_dd.py`(Apache-2.0)가 만드는 식과 같은 식을 numpy/scipy로 따로 구현한 것이다. 코드는 가져오지 않았고, devsim과 다른 opentcad 모듈을 import하지 않는다. 같은 식을 독립으로 구현해야 DEVSIM 결과와의 비교(testing.md S1-1, S1-3, S1-6, S1-8)가 같은 코드를 두 번 재는 일이 되지 않는다. 원본 줄 번호는 이 저장소 `.venv`에 깔린 DEVSIM 2.12.0 파일 기준이다.

## §1 기호와 상수

단위는 DEVSIM 관례(cm, s, V, K)다. 기본값은 `simple_physics.py` 34-44줄 상수와 `SetSiliconParameters`(122-141줄)이고, testing.md §0.1 표와 같다.

| 기호 | 코드 | 값 | 출처 |
|---|---|---|---|
| q | `Parameters.q` | 1.6e-19 C | simple_physics.py:34 |
| k | `Parameters.k` | 1.3806503e-23 J/K | simple_physics.py:35 |
| ε_0 | `Parameters.eps_0` | 8.85e-14 F/cm | simple_physics.py:36 |
| ε_r | `Parameters.eps_r` | 11.1 | simple_physics.py:38 |
| n_i | `Parameters.n_i` | 1e10 cm^-3 | simple_physics.py:41 |
| μ_n, μ_p | `mu_n`, `mu_p` | 400, 200 cm²/(V·s) | simple_physics.py:43-44 |
| τ_n, τ_p | `taun`, `taup` | 1e-5 s(기준 소자는 1e-7로 덮어씀) | simple_physics.py:140-141 |
| n1, p1 | `n1`, `p1` | n_i | simple_physics.py:138-139 |
| T | `T` | 300 K | 호출자가 준다 |

    V_t = k T / q                                                     (1)
    ε = ε_r ε_0                                                       (2)

V_t는 언제나 식 (1)로 계산한다(§12).

## §2 연속 식

정상상태 드리프트-확산. ψ는 정전위, n·p는 전자·정공 농도, N = N_D − N_A는 NetDoping이다.

    d/dx (−ε dψ/dx) = q (p − n + N)                                   (3)
    dJ_n/dx = q U                                                     (4)
    dJ_p/dx = −q U                                                    (5)
    U = (n p − n_i²) / (τ_p (n + n1) + τ_n (p + p1))                  (6)

J_n·J_p는 +x 방향으로 흐르는 (관례적) 전류 밀도, A/cm²다. 식 (6)은 simple_physics.py:257 `USRH`와 같다.

## §3 box 기하

노드 x_0 < … < x_{N−1}, edge k는 노드 k(n0) → 노드 k+1(n1), 길이 h_k = x_{k+1} − x_k. 1D에서 EdgeCouple = 1이다. 노드 i의 box 부피(1D에서는 길이)는 양옆 edge의 반씩이다.

    V_i = h_{i−1}/2 + h_i/2   (끝 노드는 한쪽만)                       (7)

비균일 노드를 그대로 받는다. `refine_nodes`는 모든 edge의 가운데에 노드를 넣어(원래 노드 보존) N → 2N − 1로 만들고, 두 번이면 257 → 1025다(S1-6).

## §4 이산 Poisson

edge 전속(simple_physics.py:170-171 `ElectricField`, `PotentialEdgeFlux`):

    D_k = ε (ψ_k − ψ_{k+1}) / h_k                                     (8)

노드 i의 잔차는 "box에서 나가는 플럭스 합 + 노드 항 × V_i"다. DEVSIM 조립 규약대로 edge 플럭스는 n0 행에 +, n1 행에 −로 더한다. 노드 항은 simple_physics.py:307 `PotentialNodeCharge = −q (p − n + N)`이다.

    F^ψ_i = D_i − D_{i−1} − q ((N_i − n_i) + p_i) V_i                 (9)

(끝 노드에는 있는 쪽 edge만.) 전하를 `(N − n) + p` 순서로 더한다. 중성 영역에서 N과 n(또는 −N과 p)이 거의 같아 먼저 빼야 자리를 덜 잃는다. DEVSIM은 같은 세 항을 `kahan3`로 보상 합산한다.

## §5 Scharfetter–Gummel 전류와 Bernoulli 함수

    v_k = (ψ_k − ψ_{k+1}) / V_t                                        (10)
    J_n,k = (q μ_n V_t / h_k) [n_{k+1} B(−v_k) − n_k B(v_k)]          (11)
    J_p,k = (q μ_p V_t / h_k) [p_k B(−v_k) − p_{k+1} B(v_k)]          (12)
    B(x) = x / (eˣ − 1),  B(0) = 1                                    (13)
    B(−x) = B(x) + x                                                  (14)
    B'(x) = B(x) (1 − B(−x)) / x,  B'(0) = −1/2                       (15)

simple_dd.py:19 `vdiff`가 식 (10)이다. simple_dd.py:48-49의 전자 전류 `q μ_n V_t / h · kahan3(n1 B(v), n1 v, −n0 B(v))`는 식 (14)로 n1 (B(v) + v) = n1 B(−v)이므로 식 (11)과 같다. simple_dd.py:69-70의 정공 전류 `−q μ_p V_t / h · kahan3(p1 B(v), −p0 B(v), −p0 v)`도 −(p1 B(v) − p0 B(−v))라 식 (12)와 같다. v = 0이면 식 (11)은 q μ_n V_t (n_{k+1} − n_k)/h_k(확산), 식 (12)는 q μ_p V_t (p_k − p_{k+1})/h_k로 둘 다 +x 방향 전류다.

수치 계산(`bernoulli.py`):

    |x| < 1e-2:  B = 1 − x/2 + x²/12 − x⁴/720,
                 B' = −1/2 + x/6 − x³/180 + x⁵/5040
    그 밖:       B = x / expm1(x),  B' = B(x) (1 − B(−x)) / x          (16)

급수의 첫 생략 항은 |x| = 1e-2에서 B가 x⁶/30240 ≈ 3e-17, B'가 x⁷/151200 ≈ 7e-20으로 double 반올림보다 작다. x가 크면 expm1이 inf로 넘쳐 B = 0, B' = 0이 된다(넘침 경고만 끈다). x가 아주 음수면 expm1 = −1이라 B = −x, B' = −1이 그대로 나온다. 그래서 극한 분기를 따로 두지 않는다.

정밀도: B는 모든 구간에서 상대 1.4e-16 안이다(decimal 50자리 기준). B'의 정의식은 |x|가 1e-2 바로 위일 때 1 − B(−x) ≈ −x/2에서 자리 상쇄가 일어나 eps를 약 2/|x| = 200배 키운다(잰 최대 5e-14). B'는 Jacobian에만 들어가 Newton 경로만 바꾸고 수렴한 해는 바꾸지 않으므로 그대로 둔다. 이 플랫폼(Windows)의 `np.longdouble`은 float64라 시험의 기준값은 decimal로 계산한다.

## §6 이산 연속식

simple_physics.py:258-259 `ElectronGeneration = −q U`, `HoleGeneration = +q U`가 노드 항이다(269-303줄 `CreateECE`, `CreateHCE`).

    F^n_i = J_n,i − J_n,i−1 − q U_i V_i                                (17)
    F^p_i = J_p,i − J_p,i−1 + q U_i V_i                                (18)

식 (17)·(18)은 식 (4)·(5)를 box에서 적분한 꼴이다(나가는 전류 − 들어오는 전류 = box 안의 순생성 부호 반대).

## §7 옴 접촉

첫 노드(anode)와 마지막 노드(cathode)는 Dirichlet 조건이다. 접촉 노드의 세 행은 bulk 식 (9), (17), (18) 대신 다음을 쓴다(DEVSIM `contact_equation`이 그 노드의 bulk 행을 접촉 모델로 바꾸는 것과 같다). simple_physics.py:31-32:

    celec = 1e-10 + ½ |N + √(N² + 4 n_i²)|
    chole = 1e-10 + ½ |−N + √(N² + 4 n_i²)|                            (19)

운반자(337-344줄, ifelse의 비대칭 조건을 그대로):

    n_c = celec          (N > 0),   n_i² / chole   (그 밖)
    p_c = chole          (N < 0),   n_i² / celec   (그 밖)            (20)

전위(211-213줄, bias V):

    ψ_c = V + V_t ln(celec / n_i)    (N > 0)
    ψ_c = V − V_t ln(chole / n_i)    (그 밖, N = 0 포함)               (21)

N = 0이면 세 식 모두 "그 밖" 쪽을 탄다. 1e-10 항을 무시하면 celec/n_i = e^{asinh(N/2n_i)}, chole/n_i = e^{−asinh(N/2n_i)}이므로

    ψ_c − V = V_t asinh(N / (2 n_i))                                  (22)

로 두 분기가 같은 값이다(N > 0과 N < 0에서 상대 1e-12 안, 시험으로 확인). S1-2 접촉 전위차 V_t ln(celec(N_끝) chole(N_0)/n_i²)는 식 (21)의 차다.

## §8 해석 Jacobian

미지수와 행은 노드별로 끼워 놓는다.

    u[3i] = ψ_i,  u[3i+1] = n_i,  u[3i+2] = p_i;  행 3i = F^ψ_i, 3i+1 = F^n_i, 3i+2 = F^p_i      (23)

이렇게 하면 Jacobian이 폭 좁은 띠 행렬이 된다(블록 순서보다 LU 채움이 적다). 편미분:

    ∂D_k/∂ψ_k = ε/h_k,  ∂D_k/∂ψ_{k+1} = −ε/h_k                        (24)
    ∂F^ψ_i/∂n_i = q V_i,  ∂F^ψ_i/∂p_i = −q V_i                         (25)

c = q μ_n V_t / h_k, ∂v/∂ψ_k = 1/V_t, ∂v/∂ψ_{k+1} = −1/V_t, 식 (14)에서 d B(−v)/dv = B'(v) + 1:

    ∂J_n,k/∂v = c [n_{k+1} (B'(v) + 1) − n_k B'(v)]
    ∂J_n,k/∂n_k = −c B(v),  ∂J_n,k/∂n_{k+1} = c B(−v)                 (26)

c = q μ_p V_t / h_k:

    ∂J_p,k/∂v = c [p_k (B'(v) + 1) − p_{k+1} B'(v)]
    ∂J_p,k/∂p_k = c B(−v),  ∂J_p,k/∂p_{k+1} = −c B(v)                 (27)

d = τ_p (n + n1) + τ_n (p + p1), e = n p − n_i²:

    ∂U/∂n = (p d − e τ_p) / d²,  ∂U/∂p = (n d − e τ_n) / d²             (28)

edge 항의 도함수는 식 (9), (17), (18)처럼 n0 행에 +, n1 행에 −로 더한다. 접촉 행은 bulk 항을 걸러 내고 대각에 1을 둔다.

    ∂(u_r − u_c)/∂u_r = 1   (접촉 노드의 세 행, 다른 항 없음)          (29)

시험은 이 Jacobian을 중앙 차분(ψ 걸음 1e-6 V_t, n·p 걸음 1e-6 u_j)과 내부 행에서 비교한다. 척도 s = (V_t, n, p)로 max_j |ΔJ_ij| s_j / Σ_j |J_ij| s_j ≤ 1e-6이다.

## §9 Newton

    J(u) δ = −F(u)   (scipy.sparse.linalg.spsolve, CSC)                (30)

ψ 갱신은 로그 감쇠(DEVSIM `variable_update="log_damp"`, simple_physics.py:185, 320):

    |δψ| > V_t이면 δψ ← sign(δψ) V_t ln(1 + |δψ| / V_t)               (31)

DEVSIM의 `log_damp`는 문턱을 0.0259 V로 고정해 쓴다. 여기서는 V_t를 쓴다. 감쇠는 반복 경로만 바꾸고, 수렴하면 δ → 0이라 감쇠가 걸리지 않으므로 해는 같다.

n·p 갱신은 양수 유지(DEVSIM `variable_update="positive"`, 283, 301줄의 뜻):

    c + δc ≤ 0이면 c ← 10⁻³ c                                          (32)

수렴(testing.md §0.7): 감쇠 전 갱신으로

    max( max|δψ|/V_t, max|δn/n|, max|δp/p| ) < 1e-10                   (33)

이면 그 갱신을 적용하고 멈춘다. 선형계가 유한한 해를 내지 못하면(특이 행렬) 그 반복에서 수렴 실패다. 기준 소자의 DEVSIM 노드 257개에서 반복 수는 열평형 12, 순방향 점당 5–6, 역방향 7이다.

## §10 초기값과 연속법

열평형 초기값은 전하 중성 해다. n − p = N, n p = n_i²에서

    ψ⁰ = V_t asinh(N / (2 n_i)),  n⁰ = n_i e^{ψ⁰/V_t},  p⁰ = n_i e^{−ψ⁰/V_t}     (34)

여기서 결합 Newton을 바로 돈다(DEVSIM처럼 전위만 먼저 풀지 않는다).

스윕은 이전 해를 초기값으로 각 목표 바이어스에 한 번에 가 본다. 실패하면 마지막 수렴 바이어스 V_last에서

    V_trial = V_last + s,  실패할 때마다 s ← s/2                        (35)

로 중간 점을 거쳐 목표로 간다(중간 점 전압은 소수 12자리로 반올림, 목표는 정확히). |s| < min_step(1e-4 V)이거나 연속 실패가 max_retries(8)를 넘으면 `RefSolverError`다. 성공하면 연속 실패 수를 0으로 되돌리고, 목표마다 다시 전체 스텝으로 시작한다.

## §11 재결합 적분 단자 전류

전극에서 소자로 들어가는 쪽이 양이다(testing.md §0.2). edge 0이 anode 쪽이고, M = N − 1은 edge 수다. 식 (18)이 내부 노드 i = 1…N−2에서 0이면 J_p,i−1 = J_p,i + q U_i V_i다. 이를 이어 붙이면

    J_p,0 = J_p,M−1 + q Σ_{i=1}^{N−2} U_i V_i                          (36)

이다. 식 (17)에서도 같은 방법으로 J_n,M−1 = J_n,0 + q Σ U_i V_i다. 그래서 단자 전류를

    I_n,a = J_n,0,                    I_p,a = J_p,M−1 + q Σ_{i=1}^{N−2} U_i V_i
    I_n,c = −(J_n,0 + q Σ U_i V_i),   I_p,c = −J_p,M−1
    I_a = I_n,a + I_p,a,              I_c = −I_a                       (37)

로 정의한다(testing.md §0.6). 소수 운반자 전류(anode 쪽 p 영역의 전자, cathode 쪽 n 영역의 정공)는 접촉 edge에서 직접 읽고, 다수 운반자 쪽은 재결합 적분으로 잇는다. 역방향에서 접촉 edge의 다수 운반자 전류는 크기가 비슷한 두 SG 항의 차라 반올림 잡음이 전류 자체만큼 클 수 있는데, 식 (37)은 그 차를 쓰지 않는다. 정의상 I_c = −I_a이므로 S1-4(키르히호프)는 DEVSIM에만 적용한다.

진단(절대값, A/cm²):

    edge_spread = max_k | J_n,k + J_p,k − I_a |                        (38)

해가 맞으면 edge마다 전체 전류가 같아야 하므로 이 값은 반올림 수준(≈ eps × SG 항 크기)이다. 기준 소자에서 ~1e-9 A/cm²이고, 역방향 전류(~1e-8)와 비교하면 edge 차분 꼴이 왜 부족한지 보여 준다.

## §12 정밀도 함정

- V_t를 0.0258872로 박지 않는다. 식 (1)의 k·T/q(= 0.025887193…)와 7자리 뒤가 달라 0.8 V 전류가 exp(V/V_t)로 그 차를 키워 S1-8(상대 1e-6)을 어긴다(계획 단계 측정).
- 단자 전류는 식 (37)로만 낸다. J_n,0 + J_p,0을 직접 쓰면 역방향에서 위 §11의 자리 상쇄가 결과를 덮는다.
- Poisson 전하는 `(N − n) + p` 순서(§4).
- 같은 노드에서 DEVSIM extended와 맞대면 max|Δψ| 4.4e-16 V, anode 전류 상대 차 1e-14 수준이다(기준 소자 37점, 할 일 3 진단).
