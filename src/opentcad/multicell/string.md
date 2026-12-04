# 접합형 NAND 스트링 생성기 (string.py)

원통 축대칭 2D(x = r, y = z) 접합형 스트링 구조를 셀 템플릿(`CellTemplate`)과 스트링 규칙(`StringRule`)에서 만든다.
길이 인자는 nm, 도핑·전하 cm^-3, 전압 V이고, 구조 YAML에는 단위를 붙여 쓴다(길이 `f"{v:.12g} nm"`).
시험: `tests/test_multicell_string.py`.

기본 템플릿 `MACARONI`: core SiO2 0–15, 채널 Si 15–25, 터널 SiO2 25–30, 질화막 Si3N4 30–36, 차단 SiO2 36–44 nm,
WL 30 nm, 간격 30 nm, 끝 n+ 100 nm, p 몸체 1e17, n+ 1e20 cm^-3, 반경 메쉬 선은 M1 cell-short와 같다.

## 식 S1 배치

WL 길이 w, 간격 s, 끝 n+ 길이 e, WL 수 n일 때

- WL k(0부터) = [e + k(w + s), e + k(w + s) + w],
- 전체 길이 Z = 마지막 WL 위끝 + e,
- n+ 상자 = [0, e], WL 사이 간격들, [마지막 WL 위끝, Z](위쪽 상자의 시작은 식 S3).

영역은 템플릿 층 순서로 y [0, Z]. 도핑은 채널 층 acceptor(몸체) 전체 + donor n+ 상자들. 전하는 WL마다 전하 층의 x 구간·WL y 구간
상자를 둔다(conc 0도 둔다: 상자 목록이 패턴과 무관). 전극은 WL마다 oxide(x = 마지막 층 바깥 반경, y = WL), source(y = 0)·drain(y = Z)
ohmic(x = 채널 구간). solve는 `idvg` 하나: bias는 선택 아닌 WL마다 통과 전압(선언 순서) 뒤 drain, 스윕은 선택 WL(식 S6).

## 식 S2 z 메쉬(사다리, style ladder)

미세 간격 p₀(fine_p), 미세 폭 W_f(fine_w), 단계 칸 수 m(ladder_cells), 최대 간격 p_max.

1. WL 안은 p₀ 균일. WL 끝에서 바깥으로 W_f까지 p₀ 균일.
2. 그 뒤 간격을 p → 2p로 두 배씩 늘린다. 전환은 길이 1.5p의 한 칸이다: 선 (x₁, p)와 (x₁ + 1.5p, 2p) 사이는
   `structure/mesh.py` `get_points`의 `xl + sl > xh − sh` 갈래(mesh.md 식 4)라 한 칸이 되고, 거울 쪽에서도 같은 한 칸이다.
   단계마다 m칸 균일 블록을 두고, 다음 단계가 남은 길이에 들어가지 않거나 p_max에 닿으면 멈춘다.
3. 남은 길이는 마지막 균일 블록에 합치고 그 블록 시작 선의 간격을 길이/round(길이/p)로 다시 정한다(정수 칸). 기울기 구간
   (mesh.md `_variable`)을 만들지 않는다: `_variable`은 왼쪽부터 늘려 거울 대칭을 깨고 끝에 자투리 칸을 남긴다.
4. WL 사이 간격은 가운데에서 거울로 접는다(반 간격으로 1–3을 만들고 마지막 블록이 가운데를 건넌다). 끝 n+는 접지 않는다.
5. 미세 구간 밖 길이가 p₀의 정수배가 아니고 사다리도 만들 수 없으면 `ValueError`.

그래서 y 노드는 전체 길이에 대해 거울 대칭이고(|z_i + z_(N−1−i) − Z| ≤ 1e-12·Z), 자투리 칸(mesh.md 식 5)이 없고, 선택 WL 끝 ±W_f의
노드가 간격·WL 수와 무관하게 단일 셀과 같다. 마지막 블록 간격은 나누어떨어지지 않는 소수라 YAML에 12자리로 찍히지만, 칸 수 × 반올림
오차(≪ 1e-3 nm = mesh.py TOLERANCE)라 노드를 다시 계산해도 자투리가 생기지 않는다.

style m1(M1 재현, WL 하나만): 선 (0, end_p), (WL 아래끝, p₀), (WL 가운데, mid_p), (WL 위끝, p₀), (Z, end_p) = M1 cell-short의 y 선.

## 식 S3 대칭 접합(junction sym)

`structure/doping.py`의 상자는 축마다 반열린 구간 [시작, 끝)이다(소자 끝 노드만 닫힘). WL 위끝에서 시작하는 n+ 상자는 WL 위끝
노드를 n+로, WL 아래끝 노드(아래 상자의 열린 끝)를 몸체로 주어 채널 노드 도핑이 거울 비대칭이 된다. 대칭 접합은 위쪽 n+ 상자
(간격·drain 쪽 끝)를 WL 위끝 + p₀에서 시작해 몸체 노드가 WL 양끝 노드를 모두 포함하게 한다: 채널 노드 도핑이 거울 대칭이다.
junction edge는 WL 위끝에서 시작한다(M1 상자 그대로).

## 식 S4 감쇠 길이

WL 사이 간격 구간에서 채널 바깥 절연체 스택 r ∈ [r_c, r_g](r_c = 채널 바깥 반경, r_g = 마지막 층 바깥 반경)의 전위가
φ = R(r)·exp(−|z|/λ)이면 ∇·(ε∇φ) = 0에서

(1/r) d/dr(ε r dR/dr) + ε R/λ² = 0, R(r_c) = 0(n+ 간격은 도체), R′(r_g) = 0(gate가 없는 면). (S4a)

가장 작은 고유값 1/λ²가 가장 느린 감쇠를 준다. 유한 체적(균일 N = 4000칸, 노드 r_i): 변 i−1/2의 계수 F = ε_(i−1/2) r_(i−1/2)/h,
노드 셀의 부피 가중 B_i = (h/2)(ε_(i−1/2) + ε_(i+1/2)) r_i(바깥 끝은 왼쪽 반만)로 A R = μ B R, μ = 1/λ². (S4b)

B는 대각이라 B^(−1/2) A B^(−1/2)는 대칭 삼중대각이고, 가장 작은 고유값을 `scipy.linalg.eigh_tridiagonal`로 구한다(조밀 `eigvalsh`와
같은 값, 4000칸에서 수 ms). ε는 `physics/params.py` 재료 eps_r(SiO2 3.9, Si3N4 7.5) × eps_0. MACARONI에서 λ = 13.69 nm이고,
균질 얇은 막(두께 d, 반경 ≫ d)에서는 평면 한계 λ = 2d/π다(시험이 둘 다 본다).

## 식 S5 V_th 어림

V_est(k) = vth0 + ΔV_cyl(N_k) − c_pass · Σ_(j = k±1, 0 ≤ j < n) V_pass · exp(−s/λ). (S5)

- vth0: 템플릿의 지움 단일 셀 V_th(표 S5-1). 대칭 접합(MACARONI) 단일 셀 실측 −0.2898 V(표 S5-1 둘째 줄)이다. 기본 접합 v2 실측은 −0.3201 V였다.
- ΔV_cyl(N): 질화막 상자 N(cm^-3)이 옮기는 V_th, `physics/fixed_charge.md` 식 5(`verify.analytic.dvth_cylindrical`, 층은 템플릿
  채널 바깥 층을 cm로).
- c_pass = 0.15 /V: 통과 WL 프린지 결합. 실측 V_th(E-P-E, s) − V_th(s240) ≈ −1.8 V·exp(−s/13.7 nm)(이웃 둘, 6 V) → 1.8/12.
- λ: 식 S4.

표 S5-1 계획 단계 시제품 실측(DEVSIM 2.12.0, v2 사다리 메쉬, 선택 P = 질화막 −1e19, E = 0, V_d 0.05 V, 통과 6 V)과 식 S5:

| 경우 | 실측 V_th (V) | 식 S5 (V) |
|---|---|---|
| 지움 단일 셀(WL 1, 기본 접합) | −0.3201 | vth0 |
| 지움 단일 셀(WL 1, 대칭 접합, 2026-12-04) | −0.2898 | vth0 |
| WL 5 s30 가운데 지움 | −0.523 | −0.52 |
| WL 5 s30 끝 셀(wl0) 지움 | −0.414 | −0.421 |
| WL 3 s20 가운데 P(E-P-E) | 1.405 | 1.51 |
| WL 3 s240 가운데 P(E-P-E) | 1.820 | 1.93 |

대칭 접합 줄은 `MKL_NUM_THREADS=1 uv run sim run`(스윕 −0.70 → −0.10 V, step 10 mV, 원본 `StringRule(n_wl=1, charges=(0.0,), selected=0)`의 MACARONI 구조)으로 쟀다. 접합 근처 메쉬에 V_th가 10 mV 수준으로 민감하므로, 표의 줄은 같은 접합·메쉬 규칙으로 만든 구조끼리만 비교한다.

P 셀의 어림은 실측보다 약 0.1 V 높다(ΔV_cyl은 긴 게이트 1D 식이고 30 nm 셀은 source·drain 결합이 크다). 스윕 창(식 S6)이 이 차를 품는다.

## 식 S6 스윕 창

from = round(V_est − 0.3, 2), to = round(from + 0.6, 2), step 0.01 V(10 mV). (S6)

시제품에서 실측 V_th는 모두 from + 0.09 – 0.5 V 안이었다. 규칙이 `sweep`을 주면 그 값을 쓴다(M1 재현).

## 식 S7 간섭 어림

선택 셀이 P(질화막 −1e19 cm^-3)이고 이웃 WL 하나가 지움(E)에서 P로 바뀔 때 선택 셀 V_th가 옮기는 양(간섭)은 두 몫의 합이다.

ΔV_th(s) ≈ A·exp(−s/λ) + ΔV_floor. (S7)

- 정전기 몫 A·exp(−s/λ): 이웃 전하의 전위가 WL 사이 간격 구간의 절연체 스택을 따라 가장 느린 반경 모드(식 S4, λ = 13.69 nm)로 줄어든다.
  이웃 하나의 앞인자 A ≈ 0.13 V는 간격 구간을 다리(폭 s의 스택 띠)로 본 라플라스 어림이다(계획 단계 자문, 이웃 하나
  32.62·15.00·1.654·0.0207·3e-6 mV at s = 20·30·60·120·240 nm).
- 직렬 저항 바닥 ΔV_floor: 프로그램된 통과 셀은 자기 V_th가 높아 같은 V_pass에서 on 저항이 크고, 그 차가 선택 셀 V_th를 간격과
  상관없이 옮긴다(식 S8의 R_pass 차). 이웃 하나 0.4–0.5 mV, 양쪽 0.93 mV.

표 S7-1 계획 단계 실측(DEVSIM 2.12.0, v2 사다리 메시, 기본 접합, 선택 P, V_d 0.05 V, 통과 6 V)과 식 S7(양쪽 이웃 = 2 × 정전기 + 0.93 mV):

| s (nm) | V_th E-P-E (V) | V_th P-P-P (V) | ΔV 실측 (mV) | 식 S7 (mV) |
|---|---|---|---|---|
| 20 | 1.405173 | 1.468836 | 63.66 | 66.2 |
| 30 | 1.616168 | 1.646192 | 30.02 | 30.9 |
| 60 | 1.795087 | 1.799286 | 4.20 | 4.24 |
| 120 | 1.818456 | 1.819400 | 0.945 | 0.97 |
| 240 | 1.819500 | 1.820405 | 0.906 | 0.93 |

표 S7-2 s30 거울·중첩(같은 조건, 대칭 접합): ΔV(P-P-E) = 15.40 mV, ΔV(E-P-P) = 14.87 mV, 거울 차 0.522 mV(3.4%),
중첩 오차 ΔV(P-P-P) − ΔV(P-P-E) − ΔV(E-P-P) = 0.043 mV, 점 0(열평형) 전위 거울 오차 7.3e-14 V. 거울 차는 V_d 0.05 V가 장벽
꼭대기를 source 쪽으로 약 1.2 nm 옮겨 생긴다(자문 어림 3–4%). 기본 접합(식 S3 앞)은 거울 차 1.314 mV(8.7%)이고 열평형 거울 오차 0.056 V다.

배치 추출(`results/batch.py` `extract_interference`, format.md "간섭(interference)")이 이 양들을 낸다: 쌍마다 ΔV_th와 간격 s(선택 WL과
가장 가까운 다른 WL의 gate y 구간 사이), (WL 수, 선택, 프로그램 위치)별 간격 묶음, 거울 차와 중첩 오차, 점 0 전위 거울 오차.

## 식 S8 직렬 저항 오프셋 어림

먼 간격(정전기 몫 ≈ 0) 스트링의 선택 셀 V_th와 단일 셀(WL 하나) V_th의 차는 통과 셀 on 저항과 더 긴 n+ 구간의 직렬 저항이다.
선택 셀을 부임계 지수 소자 I = I_0·exp((α_g V_g + α_s V_s + α_d V_d)/V_T)로 두고 source·drain 쪽 직렬 저항 ΔR_s·ΔR_d가
만드는 전압 강하를 V_th(정전류 I_crit) 이동으로 옮기면(자문 어림, 선형 차수)

ΔV_series = I_crit·(κ_s·ΔR_s + κ_d·ΔR_d), ΔR_s = ΣR_pass(source 쪽) + R_n/2, ΔR_d = ΣR_pass(drain 쪽) + R_n/2. (S8)

통과 셀이 양쪽에 하나씩 같은 값이면 ΔV_series = I_crit·(κ_s + κ_d)·(R_pass + R_n/2)다.

- κ_s = (1 − α_s + f)/α_g, κ_d = (α_s + f)/α_g, α_g = ln10·V_T/SS_loc, α_s = α_d = (1 − α_g)/2, f = 1/(exp(V_d/V_T) − 1). (S8a)
  V_T = kT/q(`physics/params.py` CONSTANTS, run.json temperature). f는 drain 쪽 되흐름 전류 몸이다.
- SS_loc = (V_g,k1 − V_g,k0)/(log₁₀ I_k1 − log₁₀ I_k0): 먼 간격 reference 자식 곡선에서 I_crit를 끼은 두 점(k1 = |I| ≥ I_crit인 첫 점,
  k0 = 그 앞 점). (S8b)
- R_pass = (L/W)/(μ_n·C_ox·(V_pass − V_th,pass)), V_th,pass = V_th,single − ΔV_cyl(N_single) + ΔV_cyl(N_pass). (S8c)
  통과 셀 자기 상태의 단일 셀 V_th를 single 자식 V_th에서 식 S5의 ΔV_cyl(single 자식 층의 `dvth_cylindrical`) 차로 옮긴다(지움 통과 =
  V_th,single − ΔV_cyl(N_single)). L·W(= 2πr_s)·C_ox(절연체 스택 직렬 용량/넓이)는 run.json device(선택 셀과 같은 템플릿),
  μ_n은 run.json parameters(채널 재료 mu_n, mobility.constant), V_pass는 스윕 bias다.
- R_n = ρ·(ℓ_n+,string − ℓ_n+,single)/A, ρ = 1/(q·μ_n·N_D), A = π(r_out² − r_in²). (S8d)
  ℓ_n+는 채널 영역 donor 상자 y 길이의 합, N_D는 run.json device n_d, r_in·r_out은 채널 영역 x 구간이다.

계획 단계 어림(SS_loc 0.459 V/dec): s240 ≈ 3.0 mV(실측 V_th − 단일 셀 3.11 mV), s120 ≈ 2.2 mV(실측 2.07 mV).
진단 양이다: 선형 차수 어림이라 실측과 10–20% 다를 수 있다.

## 식 S9 읽기 규칙과 시작점

`StringRule.read`(읽을 WL 번호, 읽는 차례)를 주면 solve는 읽기 항목 `read` 하나다: bias는 모든 WL = 통과 전압(선언 순서) 뒤
drain, `read.cells` = 읽는 차례의 WL 이름, `read.start`는 셀마다

start_k = round(V_est(k) − 0.3 V, 2), V_est(k) = 식 S5를 셀 k에 쓴 값(자기 전하 N_k, 이웃 수는 k의 위치). (S9)

- 시작점은 식 S6 스윕 창의 from과 같은 규칙이다. 식 S5의 V_est는 P 셀에서 실측보다 약 0.1 V 높고(표 S5-1·W8-1),
  지움 셀에서 수십 mV 안이라, 시작점은 실측 V_th보다 0.2–0.3 V 아래(부임계)다. 목표 풀이(`run/target.md`)는 그 아래에서 오른쪽으로
  구간을 잡고, 외삽 걸음 상한 step_max 0.3 V가 이 여유와 같은 크기다.
- 셀 진입은 셀마다 새 소자 + H-10b 재시작(그 셀 gate = start_k에서 열평형) + B′(나머지 WL을 통과 전압까지 1/4씩 네 계단)
  뒤 drain ramp다. 그래서 같은 셀 V_th는 읽는 차례·다른 셀의 유무와 무관하다(근거와 실측은 `run/target.md`
  "셀마다 재시작": 진입 433 s 대 125 s, 차례·동시 수 비트 무관, 같은 소자 경로와 차 ≤ 0.39 µV). 시작점이 셀마다 다른 것은
  이 재시작이 셀마다 따로이기 때문이다.
- 읽기 규칙의 selected는 read[0]이고 device.gate = 그 WL이다(소자 기하·구조 검사가 쓰는 셀). read는 0–n−1 안의 서로
  다른 번호이고 sweep과 함께 주지 않는다(어기면 `ValueError`). 기본 이름은 `string{n}-s{s}-read-{패턴}`(패턴은 스윕과 같은 p/e).
- 생성 머리 주석은 읽는 셀, 시작점, 셀마다의 V_est(k)를 적는다.

## 식 S10 패턴·간섭·마진

패턴 코드 p는 WL 순서(wl0 = source 쪽)의 상태 번호 숫자열이고, 숫자 d는 질화막 전하 states[d]다(0번 = 기준 지움).
`multicell/patterns.py`의 `codes(n, m)`는 모든 코드를 사전순으로, `pattern_rule`은 코드의 읽기 규칙(모든 셀, 기본 차례 0..n−1,
이름 `string{n}-s{s}-read-{코드}`)을 만든다.

ΔV_th(p, k) = V_th(p, k) − V_th(p_k, k), p_k = p에서 셀 k만 남기고 나머지를 0으로 둔 코드(`reference_code(p, k)`). (S10a)

ΔV_th는 같은 자기 상태에서 이웃 상태가 옮기는 양(간섭)이다. p = p_k이면 0이다.

인접 상태 i, i+1(i = 0..m−2)의 읽기 마진과 읽기 전압은

M_i = min V_th(상태 i+1) − max V_th(상태 i), V_read,i = (min V_th(상태 i+1) + max V_th(상태 i))/2. (S10b)

min·max는 그 상태인 셀의 V_th 전부에서 잰다. 위치별(셀 k마다 그 위치 셀만)과 전체(모든 위치)를 따로 낸다.
끝 셀은 통과 이웃이 하나라 가운데보다 프린지 하나만큼 높아(식 S5, 표 W8-2), 전체 마진은 위치별 마진보다 작다.

표 S10-1 분포 모양 사전 어림(시뮬 전). 판정 패턴 집합: WL 3, s30, MACARONI, states = (0, −3.33e18, −6.67e18, −1e19) cm^-3
(상태 E, P1, P2, P3), 코드 64개. 근거는 계획 단계 실측, 표 C-1·W8-1·W8-2, 식 S5의 ΔV_cyl(conc에 비례)이다.
시뮬 열은 판정 배치 뒤에 채운다.

| 양 | 사전 어림 | 근거 | 시뮬 |
|---|---|---|---|
| 가운데 셀 V_th(이웃 지움) E | −0.49 V | 계획 단계 실측 | |
| 가운데 셀 V_th(이웃 지움) P1 · P2 | E + 0.712 V · E + 1.425 V | ΔV_cyl이 conc에 비례 | |
| 가운데 셀 V_th(이웃 지움) P3 | 1.643 V(E + 2.137 V) | ΔV_cyl(−1e19) | |
| 끝 셀 − 가운데 셀(같은 상태) | +0.10 – +0.105 V | 식 S5 프린지 하나, 표 W8-2 | |
| 이웃 하나 ΔV_th, 이웃 P3 | 15.4 mV(source 쪽) / 14.9 mV(drain 쪽) | 표 C-1·C-3 | |
| 이웃 하나 ΔV_th, 이웃 P1 · P2 | 약 5.1 · 10.3 mV | conc 비례 | |
| ΔV_th 범위, 가운데 셀(이웃 16조합) | 0 – 30.3 mV | 이웃 둘 합 | |
| ΔV_th 범위, 끝 셀(이웃 4조합) | 0 – 15.4 mV | 이웃 하나 | |
| 상태마다 V_th 폭 | 위치별 ΔV_th 폭과 같다, 전체는 끝 셀 0.1 V가 더해진 두 무리 | 위 두 줄 | |
| 인접 상태 마진 M_i, 가운데 위치 | 약 0.68 V(0.712 − 0.030) | 식 S10b | |
| 인접 상태 마진 M_i, 끝 위치 | 약 0.70 V | 식 S10b | |
| 인접 상태 마진 M_i, 전체 | 약 0.59 V(0.712 − 0.105 − 0.015) | 식 S10b | |
| 거울 쌍(코드 뒤집기) 끝 셀 차 | 수 mV | M2 c0 ppeee − c4 eeepp 2.7 mV | |
| 거울 쌍 가운데 셀 차 | 약 0.5 mV + 0.1–0.3 mV | V_d 비대칭(표 C-3) + 직렬 저항 이동(표 W8-1) | |
| 중첩 잔차 | 수십 µV | 표 S7-2 0.043 mV | |

## 간섭·직렬 저항 어림 대 시뮬 대조

시뮬 값은 slow 판정(`tests/multicell/test_sm2.py`)의 string-spacing·string-wl5 배치 추출(batch-extract.json, DEVSIM 2.12.0,
MACARONI 대칭 접합, 선택 P, V_d 0.05 V, 통과 6 V, 2026-12-04)이다. 어림은 식 S7·S8과 계획 단계 시제품(표 S7-1·S7-2, 같은 조건의
v2 사다리 메쉬) 값이다. 50%를 넘게 다른 항목은 없다.

표 C-1 이웃 하나 ΔV_th(이웃 wl0 E → P, WL 3, 선택 wl1) 대 식 S7. 정전기 몫은 계획 단계 라플라스 어림(식 S7 첫 항목의 다섯 값), 바닥은
이웃 하나 0.465 mV(양쪽 0.93 mV의 절반), 차 = (시뮬 − 식 S7)/식 S7.

| s (nm) | 시뮬 ΔV_th (mV) | 정전기 몫 (mV) | 식 S7 (mV) | 차 (%) |
|---|---|---|---|---|
| 20 | 32.633 | 32.62 | 33.085 | -1.4 |
| 30 | 15.396 | 15 | 15.465 | -0.4 |
| 60 | 2.184 | 1.654 | 2.119 | +3.1 |
| 120 | 0.515 | 0.02067 | 0.486 | +6.0 |
| 240 | 0.493 | 3.23e-06 | 0.465 | +6.1 |

- s ≤ 30 nm는 정전기 몫(exp(−s/λ), λ = 13.69 nm)이, s ≥ 120 nm는 직렬 저항 바닥이 거의 전부다. 계획 단계 대칭 접합 s30 이웃 하나
  실측(표 S7-2) 15.40 mV와 시뮬 15.396 mV는 같은 값이다.
- s ≥ 60 nm에서 시뮬이 3–6% 크다: 바닥 0.465 mV는 기본 접합 양쪽 값(표 S7-1 s240 0.906 mV → 어림 0.93 mV)의 절반이고, 대칭 접합
  s240 이웃 하나 실측은 0.493 mV다(SM2-1b 값).

표 C-2 직렬 저항 오프셋(SM2-1a: V_th(s240 E-P-E) − V_th(단일 셀 P)) 대 식 S8 dv_series(배치 추출 single.series).

| 양 | 시뮬 (mV) | 식 S8 (mV) | 차 (%) | SS_loc (V/dec) | 계획 시제품 실측 / 어림 (mV) |
|---|---|---|---|---|---|
| SM2-1a s240 | 3.072 | 2.938 | +4.5 | 0.4495 | 3.11 / 2.98 |

식 S8은 선형 차수 어림이라 10–20% 차를 예상했는데 4.5%다. 남은 0.13 mV는 SM2-1b(s240 이웃 하나 0.49 mV)와 같은 크기다.

표 C-3 거울 차 rel = |ΔV_a − ΔV_b| / (0.5(|ΔV_a| + |ΔV_b|)) 대 V_d 어림(3–4%, 식 S7 뒤 표 S7-2 문단). 계획 시제품(대칭 접합 s30) 3.4%.

| 목록 | 쌍 | ΔV_a (mV) | ΔV_b (mV) | rel (%) |
|---|---|---|---|---|
| string-spacing | string3-s30-ppe ~ string3-s30-epp | 15.396 | 14.874 | 3.45 |
| string-wl5 | string5-c2-eppee ~ string5-c2-eeppe | 15.369 | 14.852 | 3.42 |
| string-wl5 | string5-c0-ppeee ~ string5-c4-eeepp | 14.498 | 15.010 | 3.47 |

세 거울 모두 V_d 어림 안이고 WL 수·선택 위치(가운데·끝)와 무관하게 차가 0.51–0.52 mV다. 세 거울 모두 프로그램된 이웃이
source 쪽에 있을 때(ppe, eppee, c4 eeepp의 wl3) ΔV가 크다. V_d가 장벽 꼭대기를 source 쪽으로 옮긴다는 식 S7 뒤 설명과 같은 방향이다.

시험 범위: B′ 재시작과 이 노트의 모든 실측은 통과 전압 6 V에서만 했다. 다른 pass_bias(`StringRule.pass_bias`)는 시험하지 않았다.
지움 선택 셀의 동작(IS-13)은 표 S5-1 둘째 줄의 단일 셀 지움 실행으로 확인했다: `sim run` 종료 0, 스윕 62/62점 ok,
V_th −0.28981 V, 실행 카드 S3-3·S3-4·SM1-2 통과, SS는 extract.json의 오류 항목(누설이 커 SS 구간이 없음)이다.

## WL8 셀별 V_th

`examples/multicell/string-wl8-cells.yaml`(string8-c0…c7, WL 8 s30, 선택 셀만 P, 나머지 지움 통과 6 V)을
`MKL_NUM_THREADS=1 uv run sim batch ... --jobs 1`로 한 번 풀었다(2026-12-04, 배치 ok, 자식 8개 62/62점, 벽시계 7632 s, 자식 최대
PeakPagedMemorySize64 3.52 GiB). slow 시험에는 넣지 않았다(비용). V_th는 batch-extract.json children, V_est는 식 S5.

표 W8-1 자식별 V_th.

| 자식 | 선택 | V_th 시뮬 (V) | V_est 식 S5 (V) | 시뮬 − V_est (mV) |
|---|---|---|---|---|
| string8-c0 | wl0 | 1.752136 | 1.8602 | -108.1 |
| string8-c1 | wl1 | 1.647408 | 1.7596 | -112.2 |
| string8-c2 | wl2 | 1.647496 | 1.7596 | -112.1 |
| string8-c3 | wl3 | 1.647690 | 1.7596 | -111.9 |
| string8-c4 | wl4 | 1.647884 | 1.7596 | -111.7 |
| string8-c5 | wl5 | 1.648077 | 1.7596 | -111.5 |
| string8-c6 | wl6 | 1.648372 | 1.7596 | -111.2 |
| string8-c7 | wl7 | 1.749500 | 1.8602 | -110.7 |

표 W8-2 끝 셀과 가운데 셀 차.

| 차 | 시뮬 (mV) | 식 S5 (mV) |
|---|---|---|
| c0 − c3 | 104.446 | 100.600 |
| c7 − c4 | 101.617 | 100.600 |
| c0 − c7 | 2.636 | 0.000 |
| c3 − c4 | -0.194 | 0.000 |
| 식 S5 이웃 하나 프린지 c_pass·V_pass·exp(−s/λ) |  | 100.600 |

- 끝 셀은 통과 이웃이 하나라 프린지 하나만큼 높다: 식 S5 100.6 mV 대 시뮬 101.6–104.4 mV(1–4%). 절대값은 식 S5가 108–112 mV 높다(식 S5 뒤
  "P 셀의 어림은 실측보다 약 0.1 V 높다"와 같은 차, 1D ΔV_cyl).
- 식 S5가 0으로 보는 두 차는 식 S5 밖의 작은 효과다(어림 0이라 상대 차는 정의되지 않는다).
  - 가운데 셀 c1 → c6은 한 칸마다 0.09–0.30 mV 오른다(c3 − c4 = −0.194 mV). 통과 셀 하나가 drain 쪽에서 source 쪽으로
    옮겨 가는 식 S8 이동 I_crit·(κ_s − κ_d)·R_pass = 5.236e-7 A × 1 × 258 Ω ≈ 0.135 mV(κ_s − κ_d = (1 − 2α_s)/α_g = 1, R_pass는 표 C-2와
    같은 배치 추출값)와 같은 크기·방향이다.
  - c0 − c7 = +2.6 mV: 직렬 저항만이면 통과 셀 7개가 모두 source 쪽인 c7이 높아야 하는데 반대다. 통과 이웃이 source 쪽에 있을 때
    프린지가 더 크다는 거울 비대칭(표 C-3, 약 3.4%)이 프린지 100 mV에 걸려 약 3.4 mV이고, 그것에서 직렬 저항 몸을 뺀 값과 맞는다
    (같은 방향의 어림, 따로 검증하지 않음).

## 접합 없는 스트링(진단)

제품 생성기·기하는 접합형만 다룬다. 진단으로, WL 3 s30 생성기 출력에서 WL 사이 간격 n+ donor 상자 둘을 지우고(끝 n+ 100 nm는 둔다)
채널 acceptor를 1e15 cm^-3으로 바꾼 구조 둘(선택 wl1 지움, 이웃 wl0 지움(eee) 대 P(pee), wl2 지움)을 풀었다. 제품 `sim check`는
이 구조를 `device.gate`(선택 WL 양옆 n+ 상자가 없다)로 거부하고 종료 1이라, 시제품은 기하(L = 선택 WL 길이, source·drain 상자 =
끝 n+ 상자, cell = wl1)를 바꿔 끼워 제품 runner(B′ 재시작 포함)로 풀었다. 같은 메쉬(x 145 × y 409 노드), V_d 0.05 V, 통과 6 V.

표 J-1 접합 없는 WL 3 s30(지움 선택). solve / 실패는 수렴한 solve 시도 수 / 수렴하지 않은 시도 수다.

| 구조 | 스윕 (V) | 상태 | V_th (V) | solve / 실패 | 벽시계 (s) |
|---|---|---|---|---|---|
| jl3-s30-eee | -1.4 V → 0.2 V | ok | -0.039870 | 170 / 0 | 1694 |
| jl3-s30-pee | -1.4 V → 0.2 V | failed | - | 18 / 9 | 622 |
| jl3-s30-pee-r2 | -0.6 V → 0.6 V | ok | -0.014302 | 130 / 0 | 1060 |

- pee 첫 실행은 수렴하지 않았다: gate = from(−1.4 V) 재시작과 통과 1/4 계단은 수렴했지만 drain 0 → 0.05 V 고정 바이어스가
  반분 9번(마지막 걸음 0.195 mV, 매번 30회 반복)에 max_retries로 멈췄다. runner 힌트대로 from을 −0.6 V로 옮긴 다시 풀기는 실패 0이다.
  지움 선택 셀이 −1.4 V에서 깊게 꺼진 데다 이웃 P가 간격 채널 장벽을 더한 쪽이라 drain 단계가 어려웠다고 본다(검증하지 않음).
- 이웃 하나 ΔV_th(접합 없음) = 25.57 mV, 접합형 s30 이웃 하나(표 C-1) 15.396 mV, 비 1.66. 간격 n+는 식 S4의 도체 경계
  R(r_c) = 0으로 이웃 전하의 전위를 가린다. n+가 없으면 간격 채널은 통과 6 V가 만든 반전층으로만 가려져 간섭이 커진다.
- 지움 V_th는 접합형 s30 E-E-E(계획 단계 −0.534 V)보다 약 0.49 V 높다(1e15 몸체, 선택 셀 옆이 n+가 아니라 통과 WL이 여는 채널).
- 주의: 접합형 비교값은 선택 P, 이 진단은 선택 E이고, 두 스윕의 시작점(재시작 열평형 gate)이 다르다. pee-r2는 SS 구간이 없어
  extract.json SS가 오류다(누설). 제품 경로·예제·시험에는 넣지 않았다.

## 출력

`string_raw`는 손 파일과 같은 키 순서(name, dimension, coordinates, temperature, device, mesh, regions, doping, charges, contacts,
physics, solve)의 dict, `string_yaml`은 머리 주석(템플릿·규칙·V_est·창 근거·노드 수) 뒤 YAML, `string_structure`는
`validate_structure`를 거친 `Structure`, `write_string_batch`는 자식 `<규칙 이름>.yaml`들과 목록 `<name>.yaml`
(`batch_version: 1`, `name`, `children`, 주면 `interference`)을 쓴다. 규칙 이름 기본값은 `string{n}-s{s}-c{선택}-{패턴}`
(패턴은 WL마다 전하 ≠ 0이면 p, 아니면 e), 읽기 규칙이면 `string{n}-s{s}-read-{패턴}`(식 S9).

목록 쓰기는 `write_batch`(자식마다 템플릿·규칙 쌍, children 뒤 키) 하나가 맡는다. `patterns.write_pattern_batch`는 코드마다 읽기
자식과 `pattern: {states, judge}`를, `patterns.write_read_check_batch`는 스윕·읽기 자식과
`read_check: {sweep: [{read, sweep}], order: [[a, b]]}`(값은 배치 레이블 `<자식>.read`·`<자식>.idvg`, 빈 쪽 키는 쓰지 않음)를 쓴다.
