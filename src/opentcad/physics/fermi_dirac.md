# Fermi–Dirac 통계 유도 노트 (`fermi_dirac.py`)

축퇴(n+ 1e20 같은 높은 도핑)에서 n = N_c F_{1/2}(η)의 Fermi–Dirac 적분을 Boltzmann 식으로 근사하지 않고 켠다(`statistics.fermi_dirac`).
Poisson·연속 방정식이 푸는 변수는 그대로 n, p이고, 전류와 접촉·SRH가 쓰는 유효 전위에 γ = n/(N_c e^η) 보정을 넣는다(`effective_potential.md`).
역함수 η(u)는 Joyce–Dixon 근사를 이 저장소가 직접 쓴다. DEVSIM 내장 `InvFermi`·`Fermi`는 쓰지 않는다(아래 0절).
코드 주석의 `(식 N)`은 아래 식 번호이고, 계획의 꼬리표와는 다음처럼 대응한다.

| 계획 꼬리표 | 이 노트 |
| --- | --- |
| FD-1 | 식 1 (n = N_c F_{1/2}(η)와 η_n의 정의) |
| FD-2 | 식 2 (F_{1/2}와 그 역함수 η(u)) |
| FD-3 | 식 3 (Joyce–Dixon, Sommerfeld, u_b, c_off) |
| FD-4 | 식 4 (ln γ와 손 도함수) |
| FD-5 | 식 5 (유효 전위 전류·오믹 접촉·SRH에 넣는 방식, DD 단계에서만) |
| FD-6 | 식 6 (S4-5 어림 ΔV_bi) |
| FD-7 | 식 7 (p쪽 중성 영역 노드) |

## 0. DEVSIM 내장 InvFermi를 쓰지 않는 까닭

DEVSIM 2.12의 `Fermi(x)`·`InvFermi(x)`(DEVSIM v2.12.0rc2 `src/MathEval/Fermi.cc`, 이 저장소에 옮기지 않았다)는 Joyce–Dixon 식의 계수 두 곳이
틀려 있다. 이 코드를 읽고 값을 눈으로 확인했다.

| 위치(Fermi.cc) | 원본 | 맞는 값 |
| --- | --- | --- |
| `Joyce()`의 1차 계수 `sqrt1_8` | `0.5 * one_div_root_pi` = 0.28209 | 1/√8 = 0.35355(같은 줄 위 주석 처리된 `1.0/sqrt(8.)`가 맞는 식) |
| `Expansion()`의 `d1` | `three_quarters_pi` = 3π/4 = 2.3562 | 3√π/4 = 1.3293(`3./4.* sqrt(M_PI)`가 주석 처리됨) |

그래서 `InvFermi`는 정확한 Fermi 적분의 역함수가 아니고 `Fermi`(`InvFermi`를 뉴턴으로 뒤집은 것)도 F_{1/2}가 아니다. 이 저장소의 DEVSIM 2.12.0에서 재현한 값
(`InvFermi`·`Fermi`를 노드 모델 식으로 평가, `opentcad.engine.load_devsim()`)과 scipy 수치 적분 F_{1/2}(식 2)의 값:

| 입력 | DEVSIM 내장 | 정확(수치 적분) | 상대 차 |
| --- | --- | --- | --- |
| `Fermi(0)` | 0.80037 | 0.76515 | 4.6 % |
| `Fermi(2)` | 3.1656 | 2.8237 | 12.1 % |
| `InvFermi(1e20/2.8e19 = 3.5714)` | 2.2233 | 2.4786 | η에서 −0.255 |

n+ 1e20 접촉에서는 η 오차 0.255가 곧 접촉 전위 오차 V_t × 0.255 = 6.6 mV이다. 계획 단계에서 DEVSIM 내장 InvFermi로 만든 시제품의
ΔV_bi는 +24.67 mV였고 정확한 F_{1/2} 어림(식 6)은 31.30 mV이다(약 6.6 mV 모자란다). Fermi.cc의 `breakpoint` 8.46296036621705는 이 노트의 u_b(식 3)와
같고 `offset` −0.0137050034663995는 이 노트의 c_off −0.01370489(식 3, 계수를 4자리로 적은 차)와 같은 값이다. 즉 접속점·보정은 맞고 두 계수만 틀렸다.
DEVSIM 원본(Apache-2.0)은 옮기지 않았으므로 NOTICE는 바뀌지 않는다. DEVSIM upstream에 계수 두 곳을 이슈로 알리는 것은 handoff 문서의 후속이다.

## 1. 식

V_t = kT/q, n_i는 재료 값, N_c·N_v는 4절 파라미터. u_n = n/N_c, u_p = p/N_v. δ_n^0, δ_p^0은 다른 모델이 정한 변수에 기대지 않는 보정(밴드갭 축소면 ±ΔE_g/2,
없으면 0, `effective_potential.md` 식 1)이다.

**식 1 (Fermi–Dirac 캐리어 농도)** — 정공도 같은 꼴

n = N_c · F_{1/2}(η_n), η_n = (ψ + δ_n^0 − φ_n)/V_t − ln(N_c/n_i),
p = N_v · F_{1/2}(η_p), η_p = (φ_p − ψ − δ_p^0)/V_t − ln(N_v/n_i).

Boltzmann(F_{1/2}(η) → e^η)이면 n = n_i exp((ψ + δ_n^0 − φ_n)/V_t)이다.

**식 2 (Fermi 적분과 역함수)** F_{1/2}는 2/√π로 정규화한 Fermi–Dirac 적분이다.

F_{1/2}(η) = (2/√π) ∫_0^∞ √t / (1 + exp(t − η)) dt  (η → −∞이면 e^η, η → +∞이면 (4/(3√π)) η^{3/2}).

식 1의 η는 u = F_{1/2}(η)의 역함수 η(u)다: η_n = η(n/N_c), η_p = η(p/N_v). 닫힌 꼴이 없으므로 다음 식 3으로 근사한다. 정확한 값(η = η(u))은 시험에서 scipy 수치 적분
F_{1/2}를 브렌트로 뒤집어 얻는다.

**식 3 (Joyce–Dixon, Sommerfeld 확장)** — W.B. Joyce, R.W. Dixon, Appl. Phys. Lett. 31(5), 354–356 (1977)

u < u_b: η(u) = ln u + A_1 u + A_2 u² + A_3 u³ + A_4 u⁴,
A = (0.35355339, −4.95009e−3, 1.48386e−4, −4.42563e−6).

u ≥ u_b: η(u) = sqrt( (3√π u/4)^{4/3} − π²/6 ) + c_off  (큰 u의 Sommerfeld 전개).

u_b = 8.46296036621705(두 식의 기울기가 같아지는 접속점: u_b에서 d(ln γ)/du가 JD 쪽 −0.29092147, Sommerfeld 쪽 −0.29092143으로 7자리 가까이 같다).
c_off는 u_b에서 두 식의 값이 같도록 정한 상수다.

c_off = η_JD(u_b) − sqrt( (3√π u_b/4)^{4/3} − π²/6 ).

계산: η_JD(u_b) = 4.840512944, (3√π/4)^{4/3} = 1.461666409, π²/6 = 1.644934067, sqrt(…) = 4.854217833이므로
**c_off = −0.0137048886**. 이 값은 `fermi_dirac.py`가 같은 식으로 계산한다(상수를 따로 적지 않는다).

정확도: scipy 수치 적분 F_{1/2}의 역함수와의 차 η(식 3) − η_정확(`task-11` 계산, 같은 u에서).

| u | 0.1 | 1 | 2 | 3.7 | 5.9 | 8.1 | u_b 아래 | 10.3 | 30 | 50 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Δη | −6.3e−11 | −1.0e−7 | −3.2e−6 | −6.8e−5 | −6.8e−4 | −3.2e−3 | −4.0e−3 | −7.3e−3 | −1.31e−2 | −1.35e−2 |

단위 시험의 한도는 u ≤ 3.7에서 1e−4, u ≤ 50에서 2e−2이고 u_b에서 값이 이어진다. u가 아무리 커도(예: 60) η는 유한하다(식 3은 u에 대한 유한한 식이다).
c_off를 두면 큰 u에서 순수 Sommerfeld(c_off = 0)보다 Δη가 0.0137만큼 음으로 치우친다. 그 대가로 u_b에서 η가 끊기지 않아 γ가 이어진다.

**식 4 (ln γ와 손 도함수)** γ = n/(N_c e^{η(n/N_c)}) = u e^{−η(u)}: Boltzmann 대비 곱해지는 인자(F_{1/2}(η) ≤ e^η라 γ ≤ 1).

ln γ(u) = ln u − η(u)

u < u_b이면 ln γ = −(A_1 u + A_2 u² + A_3 u³ + A_4 u⁴)(ln u가 서로 지워져 u → 0에서도 유한하고 γ → 1),
u ≥ u_b이면 ln γ = ln u − sqrt(S) − c_off, S = (3√π u/4)^{4/3} − π²/6.

도함수(노드 모델 도함수에 쓴다, u = n/N_c이므로 ∂/∂n = (1/N_c) d/du):

d(ln γ)/du = −(A_1 + 2A_2 u + 3A_3 u² + 4A_4 u³)  (u < u_b),
d(ln γ)/du = 1/u − (2/3)(3√π/4)^{4/3} u^{1/3} / sqrt(S)  (u ≥ u_b).

손 도함수를 준다. 식을 DEVSIM `simplify(diff())`에 맡기면 FD에서 900 s 넘게 끝나지 않았다(계획 단계 실측; 중간 모델 + 손 도함수는 3.1 s).
DEVSIM `ifelse`는 두 가지를 모두 평가하므로 u < u_b에서 S가 음수가 되어 NaN이 나지 않도록 Sommerfeld 가지는 `ifelse(u < u_b, u_b, u)`(= max(u, u_b))에서 평가한다.

**식 5 (유효 전위에 넣는 방식, 드리프트-확산 단계에서만)** 식 1에서 ln(n/n_i) = (ψ + δ_n^0 + V_t ln γ_n − φ_n)/V_t가 되므로 Boltzmann 식의 ψ_eff,n에 V_t ln γ_n을 더한 것과 같다:

δ_n = δ_n^0 + V_t ln γ_n, δ_p = δ_p^0 − V_t ln γ_p

(`FD_lgn`·`FD_lgp`가 ln γ, `FD_dn`·`FD_dp`가 δ). 이것을 `effective_potential.md`의 식 2–6에 넣는다:

- 전류: `vdiff_n`·`Bern01_n`의 δ_n이 `Electrons`(정공은 `Holes`)에 기대므로 `vdiff_n:Electrons@n0` = `FD_dn:Electrons@n0`/V_t 등 도함수 모델을 더한다(`FD_dn:Electrons` = V_t·`FD_lgn:Electrons`, 식 4).
- 오믹 접촉: n형 접촉 ψ = V_b − δ_n^0 + V_t [η_c + ln(N_c/n_i)], η_c = η(c_e/N_c)(c_e는 n_ie를 쓴 접촉 전자 농도). p형은 ψ = V_b − δ_p^0 − V_t [η_c,p + ln(N_v/n_i)].
  유도: 접촉 노드의 φ_n = V_b, n = c_e를 식 1에 넣는다(η_n = η(c_e/N_c)).
  접촉 캐리어는 같은 평형에서 소수 캐리어를 정한다: n형 접촉의 정공은 n_ie² γ_n(c_e)/c_e(n p = n_ie² γ_n γ_p, 정공 쪽 γ_p ≈ 1), p형 접촉의 전자도 같은 꼴이다.
- SRH(구조에 `srh`가 켜졌을 때만): n·p = n_ie² γ_n γ_p가 열평형 곱이므로 U = (n p − n_ie² γ_n γ_p)/(τ_p (n + n1,eff γ_n) + τ_n (p + p1,eff γ_p)).
  n1,eff = n1 n_ie/n_i, p1,eff = p1 n_ie/n_i는 밴드갭 축소가 쓰는 규약(트랩 준위가 진성 준위와 함께 움직인다, 사용자 n1·p1을 n_ie/n_i로 곱한다)을 그대로 두고 그 위에 γ를 곱한다.
  기본 n1 = p1 = n_i이고 밴드갭 축소가 없으면 n_ie = n_i라 계획 B-4의 n1 = n_ie,n γ_n, p1 = n_ie,p γ_p와 같다. 열평형(φ_n = φ_p)에서 U = 0이다.
- 전위 전용 단계는 바꾸지 않는다(고전 진성 농도·고전 접촉 전위). 정확한 정방향 F_{1/2}가 DEVSIM 식에 없어서다(0절). 계획 단계 실측: n+ 1e20 다이오드에서 전위 전용까지 FD로 쓴 시제품과
  DD 단계에서만 바꾼 시제품의 전류·열평형 ψ가 차 0.0이고 DD 열평형은 5–6회에 수렴했다.

**식 6 (S4-5 어림: 열평형 접합 전위 이동)** 고전 접촉식 대비 FD 접촉 전위 이동의 합.

ΔV_bi = V_t [η(N_D/N_c) − ln(N_D/N_c)] + V_t [η(N_A/N_v) − ln(N_A/N_v)].

유도: V_bi = ψ(cathode) − ψ(anode)이다. n형 접촉 ψ는 V_t[η_c + ln(N_c/n_i)]이고 고전 접촉식(η_c → ln u_n)보다 V_t(η − ln u_n)만큼 높다. p형 접촉 ψ는 −V_t[η_c,p + ln(N_v/n_i)]로
고전보다 V_t(η_p − ln u_p)만큼 낮다. 두 이동이 모두 V_bi를 키운다(검토 r6 B1). η는 식 3이 아니라 scipy 수치 적분 F_{1/2}를 브렌트로 뒤집은 정확한 값(노트 함수 `estimate_vbi_shift`)이다.

n+ 1e20 / p 1e17, N_c = 2.8e19, N_v = 1.04e19, V_t = 0.0258872 V(CONSTANTS의 k·q, T = 300 K):

| 항 | u | η(정확) | η − ln u | 이동 |
| --- | --- | --- | --- | --- |
| n쪽 | 3.571429 | 2.478614 | 1.205648 | 31.2108 mV |
| p쪽 | 9.615385e−3 | −4.640992 | 3.3991e−3 | 0.0880 mV |
| 합(**식 6**) | | | | **31.2988 mV** |

계획 단계 어림은 31.2109 + 0.0880 = 31.2988 mV였다(위 표와 같다). 판정(S4-5 FD): 시뮬레이션의 열평형 V_bi(FD) − V_bi(끔)가 어림의 0.3–3배이고 부호가 양이다.
시뮬레이션 값으로 어림을 맞추지 않는다.

**식 7 (p쪽 중성 영역 노드)** 접합에서 먼 p쪽에서는 γ_n, γ_p ≈ 1이라 ψ가 끔과 같아야 한다(S4-5 "바뀌지 않을 곳", 차 ≤ 1 mV). 그 노드는

x ≤ x_j − W_p − 3 L_D,
W_p = sqrt(2 ε V_bi/(q N_A)), V_bi = V_t ln(N_A N_D/n_i²), L_D = sqrt(ε V_t/(q N_A)).

x_j는 acceptor 구간과 donor 구간의 경계다. 이 소자(p 1e17 / n 1e20): V_bi = 1.013327 V, W_p = 0.11155 µm, L_D = 12.61 nm, 한계 x ≤ 0.35063 µm(x_j = 0.5 µm).
계획에 적은 W_p 0.115 µm·한계 0.346 µm는 어림으로 반올림한 값이고 이 식의 값은 위와 같다. 노트 함수 `neutral_p_nodes`가 같은 식을 구조에서 계산한다. 계획 단계 실측(DEVSIM 내장
InvFermi 시제품): 이 노드의 |Δψ| 0.07 mV.

## 2. 이산화와 DEVSIM 모델 대응

노드 모델(영역마다 같은 이름). `FD_lgn`은 Electrons, `FD_lgp`는 Holes에 기대고 도함수는 손으로 준다.

| 노드 모델 | 식 | 의존 |
| --- | --- | --- |
| `FD_lgn` = ln γ_n, `FD_lgn:Electrons` | 식 4 | Electrons, N_c |
| `FD_lgp` = ln γ_p, `FD_lgp:Holes` | 식 4 | Holes, N_v |
| `FD_gn` = e^{FD_lgn}, `FD_gn:Electrons` | 식 4 | `FD_lgn` |
| `FD_gp` = e^{FD_lgp}, `FD_gp:Holes` | 식 4 | `FD_lgp` |
| `FD_dn` = δ_n^0 + V_t `FD_lgn`, `FD_dn:Electrons` | 식 5 | `FD_lgn`, (밴드갭 축소면 `BGN_dn`) |
| `FD_dp` = δ_p^0 − V_t `FD_lgp`, `FD_dp:Holes` | 식 5 | `FD_lgp`, (밴드갭 축소면 `BGN_dp`) |

접촉·전류·SRH의 재정의는 `effective_potential.py`가 한다(`effective_potential.md` 식 2–6). 함수 `eta_expression(u)`는 식 3의 η(u)를 DEVSIM 식 문자열로 돌려주고,
시험이 노드 모델로 만들어 numpy 값과 비교한다. 표 값 u_b·c_off·계수는 Python에서 한 번 계산해 식 문자열에 같은 숫자로 들어간다.

## 3. 켜기 조건

- `continuity`가 필요하고 `continuity.electron_element`(요소 전자 전류)와는 함께 쓸 수 없다(R8): 요소 전류는 `vdiff`·`Bern01`을 쓰고 유효 전위를 받지 않는다.
- `density_gradient.electron`과는 함께 쓸 수 없다(R9, Λ 식이 Boltzmann·n_i 기준이다).
- 밴드갭 축소와는 함께 쓸 수 있다(허용 조합 BGN+FD). 오믹 접촉 전위가 바뀌므로 S1-2(고전 접촉식)는 해당 없음이다.
- 정공·전자 연속 방정식·Poisson·접촉 방정식의 이름은 그대로이고, 전류·접촉 모델·SRH만 같은 이름으로 다시 정의한다.

## 4. 파라미터 표

| 이름(`params.py`) | 값 | 단위 | 출처 |
| --- | --- | --- | --- |
| `N_c` | 2.8e19 | cm^-3 | S.M. Sze, Physics of Semiconductor Devices 2판 (1981) 부록 G, Si 300 K 전도대 유효 상태 밀도 |
| `N_v` | 1.04e19 | cm^-3 | 같은 표, 가전자대 유효 상태 밀도 |

식 3의 계수(A_1…A_4)와 u_b는 모델 상수로 코드에 둔다(YAML로 덮어쓰지 않는다; 출처 Joyce & Dixon 1977). n_i, μ_n, μ_p, τ_n, τ_p, ε는 재료 기본 표 값을 그대로 쓴다.
N_c·N_v와 n_i는 서로 독립으로 둔 값이다(n_i = 1e10은 DEVSIM 기본값이고 N_c, N_v, E_g로 정해지는 값이 아니다). 식 5의 ln(N_c/n_i)는 이 값들에서 나온다.

## 5. 원본과 다른 점

- DEVSIM 내장 `Fermi`·`InvFermi`·`dFermidx`를 쓰지 않는다(0절). Joyce–Dixon 식과 Sommerfeld 확장을 논문 계수로 이 저장소가 다시 썼다. Fermi.cc는 옮기지 않았다.
- DEVSIM 예제에는 FD 전류 모델이 없다. 전류 식 틀은 `continuity.md` 식 1·2와 같고 vdiff·Bern01만 `effective_potential.md`로 바뀐다.
