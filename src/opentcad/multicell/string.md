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

## 출력

`string_raw`는 손 파일과 같은 키 순서(name, dimension, coordinates, temperature, device, mesh, regions, doping, charges, contacts,
physics, solve)의 dict, `string_yaml`은 머리 주석(템플릿·규칙·V_est·창 근거·노드 수) 뒤 YAML, `string_structure`는
`validate_structure`를 거친 `Structure`, `write_string_batch`는 자식 `<규칙 이름>.yaml`들과 목록 `<name>.yaml`
(`batch_version: 1`, `name`, `children`, 주면 `interference`)을 쓴다. 규칙 이름 기본값은 `string{n}-s{s}-c{선택}-{패턴}`
(패턴은 WL마다 전하 ≠ 0이면 p, 아니면 e).
