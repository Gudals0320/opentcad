# Slotboom–Klaassen 밴드갭 축소 유도 노트 (`bandgap_narrowing.py`)

도핑이 높은 Si에서 밴드갭이 줄어드는 효과를 켠다(`bandgap_narrowing.slotboom`). DEVSIM에 같은 모델이 없어 이 저장소가 새로 쓴
모듈이다(유효 전위 전류 틀은 `effective_potential.md`). 코드 주석의 `(식 N)`은 아래 식 번호이고, 계획의 꼬리표와는 다음처럼 대응한다.

| 계획 꼬리표 | 이 노트 |
| --- | --- |
| BGN-1 | 식 1 |
| BGN-2 | 식 2 |
| BGN-3 | 식 3 |
| BGN-4 | 식 4(S4-5 어림) |

## 1. 식

N = Donors + Acceptors(전체 도핑, 노드 해, cm^-3). V_t = kT/q.

**식 1 (밴드갭 축소량)** — D.B.M. Klaassen, J.W. Slotboom, H.C. de Graaff, Solid-State Electron. 35(2), 125–129 (1992) 식 (6)

ΔE_g(N) = V_0 · [ ln(N/N_0) + sqrt( ln²(N/N_0) + C ) ]  (단위 V, 노드 모델 `BGN_dEg`)

N ≫ N_0이면 ΔE_g ≈ 2·V_0·ln(N/N_0)이고, N ≪ N_0이면 ΔE_g ≈ V_0·C/(2·|ln(N/N_0)|)로 0에 가깝다.
`BGN_dEg`는 도핑에만 기대고 풀 변수에 기대지 않으므로 변수 도함수가 없다.

**식 2 (유효 진성 농도)** n_ie = n_i · exp( ΔE_g / (2 V_t) )  (노드 모델 `BGN_nie`)

np = n_ie² = n_i² · exp(ΔE_g/V_t) (열평형, 비축퇴).

**식 3 (띠 끝 나눔)** 전도대 끝이 ΔE_g/2 내려가고 가전자대 끝이 ΔE_g/2 올라간다고 둔다. 유효 전위 보정(effective_potential.md 식 1)은

δ_n = +ΔE_g/2 (노드 모델 `BGN_dn`), δ_p = −ΔE_g/2 (노드 모델 `BGN_dp`).

반씩 나누는 것은 모델 가정이다(Slotboom–Klaassen 원문은 띠 끝 분배를 정하지 않는다). 열평형 np = n_ie²는 분배와 무관하지만 접합 전이 영역의 ψ와 n·p 분포는 이 선택에 기댄다.

**식 4 (S4-5 어림: 짧은 다이오드 주입비)** 켬/끔 순방향 전류비 − 1.

짧은 다이오드(1D, pn 접합 하나, 양쪽 균일)의 전류는 J = q n_i² [ D_n/(N_A W_p') + D_p/(N_D W_n') ] (e^{V/V_t} − 1)이다
(S1-7 해석식, `verify/analytic.py`). 각 항은 반대쪽 중성 영역으로 들어가는 소수 캐리어 주입이고, 그 영역의 np 곱이 n_ie²(그 영역의 도핑)로 정해진다.
따라서 켠 쪽 전류는 전자 항에 e^{ΔE_g(N_A)/V_t}, 정공 항에 e^{ΔE_g(N_D)/V_t}가 곱해진다.
f_n = D_n/(N_A W_p'), f_p = D_p/(N_D W_n')이라 두면

ΔI/I = [ f_n·(e^{ΔE_g(N_A)/V_t} − 1) + f_p·(e^{ΔE_g(N_D)/V_t} − 1) ] / (f_n + f_p),

f_p/f_n = (μ_p/μ_n) · (N_A/N_D) · (W_p'/W_n').

W' = 중성 영역 폭 = 접합에서 전극까지의 거리 − 공핍 폭 쪽 몫, 공핍은 접합 전압 V에서 W_dep = sqrt(2 ε (V_bi − V)(1/N_A + 1/N_D)/q),
x_p = W_dep·N_D/(N_A + N_D), x_n = W_dep·N_A/(N_A + N_D), V_bi = V_t ln(N_A N_D / n_i²)(0.5 V 공핍 근사, 밴드갭 축소를 넣지 않은 고전 값).
공핍 영역 재결합 전류와 도핑 구배 전계는 무시한다. 이동도는 상수(`mobility.constant`)다.

**손 계산 표**(`examples/models/diode-n20-off.yaml`과 같은 소자: p 1e17 / n 1e20, 각 0.5 µm, 바이어스 V = 0.5 V, T = 300 K, `CONSTANTS`의 k·q, 이동도 400·200 cm²/(V·s), n_i = 1e10, ε = 11.1·8.85e-14 F/cm)

| 중간 값 | 값 |
| --- | --- |
| V_t | 0.0258872 V |
| ln(N_A/N_0), ln(N_D/N_0) | −0.262364, 6.645391 |
| ΔE_g(N_A), ΔE_g(N_D) | 3.40358e-3 V, 9.22318e-2 V |
| ΔE_g/V_t (N_A, N_D) | 0.131477, 3.562835 |
| e^{·} − 1 (N_A, N_D) | 0.140512, 34.26304 |
| V_bi | 1.013327 V |
| W_dep | 7.94332e-6 cm |
| x_p, x_n | 7.93539e-6 cm, 7.93539e-9 cm |
| W_p', W_n' | 4.20646e-5 cm, 4.99921e-5 cm |
| f_p/f_n | 4.20713e-4 |
| **ΔI/I (식 4)** | **0.154862** |

계획 단계의 손 계산은 0.1547이었다. 위 표처럼 자릿수를 끝까지 이어 계산하면 0.154862이고, 두 값의 상대 차 1.05e-3은 손 계산의 반올림 차다.
단위 시험은 이 표의 입력과 같은 값(0.154862)을 상대 1e-6로 확인한다. 시뮬레이션 값으로 어림을 맞추지 않는다.

판정(S4-5 BGN): 시뮬레이션의 0.5 V 전류비 − 1이 어림의 0.3–3배 안이다. 이 소자는 n쪽 정공 주입 항이 ΔE_g(N_D) = 92 mV로 크게 부풀지만
f_p/f_n이 4e-4로 작아 전체 증가를 0.15 정도로 묶는다.

## 2. 이산화와 DEVSIM 모델 대응

모두 노드 모델이다. 식 1·2·3은 `bandgap_narrowing.py`가 영역마다 만들고, 식 3의 `BGN_dn`·`BGN_dp`를 `effective_potential.py`가 받아
전자·정공 전류의 Bernoulli 인자와 접촉·SRH에 넣는다(effective_potential.md 식 2–6).

| 노드 모델 | 식 | 의존 |
| --- | --- | --- |
| `BGN_dEg` | 식 1 | Donors, Acceptors, bgn_V0, bgn_N0, bgn_C |
| `BGN_nie` | 식 2 | `BGN_dEg`, n_i, V_t |
| `BGN_dn` | 식 3 | `BGN_dEg` |
| `BGN_dp` | 식 3 | `BGN_dEg` |

## 3. 켜기 조건

- 모든 반도체 노드에 donor 또는 acceptor가 있어야 한다(ln N). `sim check`가 도핑이 없는 구간을 거부한다(R10). N에 1 cm^-3 같은 값을 몰래 더하지 않는다.
- `continuity`가 필요하고, `continuity.electron_element`(요소 전자 전류)와는 함께 쓸 수 없다(R8): 요소 전류는 `vdiff`·`Bern01`을 쓰고 이 모델의 유효 전위를 받지 않는다.
- 오믹 접촉 전위가 바뀌므로 S1-2(고전 접촉식)는 해당 없음이다.

## 4. 파라미터 표

| 이름(`params.py`) | 값 | 단위 | 출처 |
| --- | --- | --- | --- |
| `bgn_V0` | 6.92e-3 | V | Klaassen, Slotboom, de Graaff, Solid-State Electron. 35(2), 125–129 (1992) 식 (6) 맞춤값 V_1 = 6.92 mV |
| `bgn_N0` | 1.3e17 | cm^-3 | 같은 논문 N_2 = 1.3e17 |
| `bgn_C` | 0.5 | 무차원 | 같은 논문 C = 0.5 |

n_i, μ_n, μ_p, ε는 재료 기본 표 값을 그대로 쓴다.

## 5. 원본과 다른 점

DEVSIM 원본에 이 모델이 없다. 전류 식 틀(Scharfetter–Gummel)은 `continuity.md`와 같고, 유효 전위로 바뀐 부분은 `effective_potential.md`에 있다.

## 6. SRH 트랩 항 규약(n1·n_ie/n_i)

SRH 재결합의 트랩 농도는 밴드갭 축소를 켠 노드에서 n1_eff = n1 · n_ie/n_i, p1_eff = p1 · n_ie/n_i로 쓴다(effective_potential.md 식 6).
대칭 BGN 밴드 가장자리 분할에서 트랩의 에너지가 진성 준위로부터 떨어진 간격은 그대로 두고, 그 결과 트랩 농도 n1, p1이 n_ie/n_i배로 바뀐다고 본다.

기본값 n1 = p1 = n_i에서는 n1_eff = p1_eff = n_ie가 되어, 계획 B-4가 쓴 n1 = n_ie(트랩이 진성 준위에 있음)와 같다.
차이는 사용자가 n1·p1을 덮어쓸 때만 생긴다. B-4를 문자 그대로 적용하면 n1_eff = p1_eff = n_ie로 두어 사용자가 준 n1·p1을 무시하고, 이 구현은 덮어쓴 값에 n_ie/n_i를 곱한다.
측정 예(노드 105, 0.5 V, n1 = p1 = 1e16, tau 1e-7)에서 USRH는 구현 (n1·n_ie/n_i, p1·n_ie/n_i)가 1.2850907446348073e19, B-4 문자 적용 (n_ie, n_ie)가 8.28125535219809e20, 보정 없이 사용자 값 (n1, p1)을 쓴 경우가 1.3709641905443045e19이다(`.omo/evidence/m4b-models/task-10-verify.md`, `task-10-note-verify.md`).

결정(head, 2026-11-29): 현재 구현 형태를 유지한다. B-4 문장은 후속에서 이 규약에 맞춰 정리한다.
