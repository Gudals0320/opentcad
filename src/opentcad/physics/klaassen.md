# Klaassen bulk 이동도 (`klaassen.py`)

DEVSIM 2.12.0 `Klaassen.py` `Klaassen_Mobility`(88-213)를 식·이름·순서 그대로 옮긴 모델이다. 반도체 영역의 노드마다 전자·정공의
bulk 이동도 `mu_bulk_e_Node`·`mu_bulk_h_Node`를 계산하고, edge마다 두 끝 노드의 기하 평균 `mu_bulk_e`·`mu_bulk_h`를 만든다.
이 edge 값이 연속 방정식의 이동도(`mu_n`·`mu_p` 자리)로 들어간다. 모든 모델은 `Electrons`·`Holes`로 미분한 도함수를 함께 만든다.
식 번호는 `klaassen.py` 주석이 가리키는 번호다. 전자(`_e`)와 정공(`_h`) 식은 같은 꼴이고 아래는 전자 쪽으로 쓴다.
정공 쪽은 e와 h를 맞바꾸고 donor와 acceptor를 맞바꾼 식이다(`N_h_sc`, `PCW_h`는 `Z_A`, `F_Ph`의 질량비는 m_h/m_e).

원본 논문의 모델: D.B.M. Klaassen, "A unified mobility model for device simulation", Solid-State Electron. 35(7), 953-959 and 961-967 (1992).
아래 식은 **원본 코드가 쓰는 식**을 적은 것이고 논문 식과 한 줄씩 대조하지 않았다.

## 기호

- n, p: `Electrons`, `Holes`(cm^-3). N_D, N_A: `Donors`, `Acceptors`(cm^-3). T: 영역 파라미터 `T`(K).
- 모든 이동도 단위는 cm^2/(V*s), 농도는 cm^-3.

## 식

(1) 격자 산란 이동도(`mu_L_e`)

mu_L = mu_max * (300/T)^theta1

(2) 불순물 산란 기준 이동도(`mu_e_N`)

mu_N = mu_max^2 / (mu_max - mu_min) * (T/300)^(3*alpha_1 - 1.5)

(3) 운반자-운반자 산란 기준 이동도(`mu_e_c`)

mu_c = mu_min * mu_max / (mu_max - mu_min) * (300/T)^0.5

(4) Brooks-Herring 차폐 변수(`PBH_e`)

P_BH = 1.36e20 / (n + p) * m * (T/300)^2

(5) 클러스터링 계수(`Z_D`, `Z_A`)

Z_D = 1 + 1 / (c_D + (Nref_D / N_D)^2), Z_A = 1 + 1 / (c_A + (Nref_A / N_A)^2)

(6) 클러스터링을 곱한 농도(노드 모델 이름은 `N_D`, `N_A`; 아래에서는 도핑 N_D, N_A와 구별하려고 프라임을 붙인다)

N_D' = Z_D * N_D, N_A' = Z_A * N_A

(7) 산란 중심 농도(`N_e_sc`, `N_h_sc`)

N_e_sc = N_D' + N_A' + p, N_h_sc = N_A' + N_D' + n

(8) Conwell-Weisskopf 차폐 변수(`PCW_e`)

P_CW,e = 3.97e13 * (1 / (Z_D^3 * N_e_sc) * (T/300)^3)^(2/3), P_CW,h는 Z_D 대신 Z_A, N_e_sc 대신 N_h_sc

(9) 합친 차폐 변수(`Pe`)

P = 1 / (f_CW / P_CW + f_BH / P_BH)

(10) G(P)(`G_Pe`)

G(P) = 1 - s1 / (s2 + (1/m * T/300)^s4 * P)^s3 + s5 / ((m * 300/T)^s7 * P)^s6

(11) F(P)(`F_Pe`)

F(P) = (r1 * P^r6 + r2 + r3 * m_e/m_h) / (P^r6 + r4 + r5 * m_e/m_h)

(12) 유효 산란 중심 농도(`N_e_sc_eff`, `N_h_sc_eff`)

N_e_sc_eff = N_D' + G(P_e) * N_A' + p / F(P_e), N_h_sc_eff = N_A' + G(P_h) * N_D' + n / F(P_h)

(13) 불순물·운반자 산란 이동도(`mu_e_D_A_h`, `mu_h_D_A_e`)

mu_D+A+h = mu_N * N_sc / N_sc_eff * (Nref_1 / N_sc)^alpha_1 + mu_c * ((n + p) / N_sc_eff)

(14) Matthiessen 합(`mu_bulk_e_Node`)

mu_bulk = mu_D+A+h * mu_L / (mu_D+A+h + mu_L)

(15) edge 기하 평균(`mu_bulk_e`)과 도함수. 노드 값 mu_i, mu_j에 대해 edge 값은 sqrt(mu_i * mu_j)이고, 도함수는 DEVSIM의
`edge_average_model(average_type="geometric")` 도함수 모델 `mu_bulk_e:Electrons@n0`, `...@n1`, `mu_bulk_e:Holes@n0`, `...@n1`이다.
노드 모델의 `Electrons`, `Holes` 도함수 `모델:Electrons`, `모델:Holes`는 `simplify(diff(식, 변수))`다(`model_create.py` 머리 설명).
`mu_L`, `mu_N`, `mu_c`, `Z_D`, `Z_A`, `N_D`, `N_A`는 `Electrons`·`Holes`에 의존하지 않아 도함수를 만들지 않는다.

## 파라미터

값은 `params.py`의 `mobility.klaassen` 항목(31개)이고, 원본 코드 `Set_Mobility_Parameters`의 값과 같다. **값은 원본 코드와 같고 논문 표와 대조하지 않았다.**
영역 파라미터로 설정돼야 하며(`set_parameter(device, region, name, value)`), `T`는 SetSiliconParameters가 이미 넣은 영역 파라미터를 쓴다.
같은 `Set_Mobility_Parameters`가 넣는 나머지 18개(속도 포화 2개, Philips 표면 16개)는 각각의 모델 노트가 설명한다.
문헌 열: 모두 Klaassen(1992) 모델의 파라미터이며 원본 코드 값이다.

| 이름 | 값 | 단위 | 원본 줄 | 설명 |
| --- | --- | --- | --- | --- |
| `mu_min_e` | 52.2 | cm^2/(V*s) | 20 | 전자 최소 이동도(불순물 산란 한계) |
| `mu_max_e` | 1417 | cm^2/(V*s) | 21 | 전자 최대 이동도(격자 산란) |
| `theta1_e` | 2.285 | 1 | 22 | 전자 격자 산란 온도 지수 |
| `m_e` | 1 | 1 | 23 | 전자 유효 질량비 |
| `f_BH` | 3.828 | 1 | 24 | Brooks-Herring 항 계수 |
| `f_CW` | 2.459 | 1 | 25 | Conwell-Weisskopf 항 계수 |
| `c_D` | 0.21 | 1 | 26 | donor 클러스터링 계수 |
| `Nref_D` | 4e+20 | cm^-3 | 27 | donor 클러스터링 기준 농도 |
| `Nref_1_e` | 9.68e+16 | cm^-3 | 28 | 전자 불순물 산란 기준 농도 |
| `alpha_1_e` | 0.68 | 1 | 29 | 전자 불순물 산란 지수 |
| `mu_min_h` | 44.9 | cm^2/(V*s) | 32 | 정공 최소 이동도(불순물 산란 한계) |
| `mu_max_h` | 470.5 | cm^2/(V*s) | 33 | 정공 최대 이동도(격자 산란) |
| `theta1_h` | 2.247 | 1 | 34 | 정공 격자 산란 온도 지수 |
| `m_h` | 1.258 | 1 | 35 | 정공 유효 질량비 |
| `c_A` | 0.5 | 1 | 36 | acceptor 클러스터링 계수 |
| `Nref_A` | 7.2e+20 | cm^-3 | 37 | acceptor 클러스터링 기준 농도 |
| `Nref_1_h` | 2.2e+17 | cm^-3 | 38 | 정공 불순물 산란 기준 농도 |
| `alpha_1_h` | 0.719 | 1 | 39 | 정공 불순물 산란 지수 |
| `r1` | 0.7643 | 1 | 42 | F(P) 식 계수 r1 |
| `r2` | 2.2999 | 1 | 43 | F(P) 식 계수 r2 |
| `r3` | 6.5502 | 1 | 44 | F(P) 식 계수 r3 |
| `r4` | 2.367 | 1 | 45 | F(P) 식 계수 r4 |
| `r5` | -0.01552 | 1 | 46 | F(P) 식 계수 r5(원본 값이 음수) |
| `r6` | 0.6478 | 1 | 47 | F(P) 식 계수 r6 |
| `s1` | 0.892333 | 1 | 50 | G(P) 식 계수 s1 |
| `s2` | 0.41372 | 1 | 51 | G(P) 식 계수 s2 |
| `s3` | 0.19778 | 1 | 52 | G(P) 식 계수 s3 |
| `s4` | 0.28227 | 1 | 53 | G(P) 식 계수 s4 |
| `s5` | 0.005978 | 1 | 54 | G(P) 식 계수 s5 |
| `s6` | 1.80618 | 1 | 55 | G(P) 식 계수 s6 |
| `s7` | 0.72169 | 1 | 56 | G(P) 식 계수 s7 |

## 원본의 가정과 이상한 점

- `Electrons`, `Holes`, `Donors`, `Acceptors`가 영역에 이미 있어야 하고(원본 주석 "require ... already exist") `T`와 위 파라미터가 영역 파라미터로 있어야 한다.
- **도핑이 정확히 0인 노드에서는 계산되지 않는다.** 식 (5)의 `(Nref_D / Donors)^2`에서 `Donors = 0`이면 DEVSIM이 "Divide-by-zero floating point exception while evaluating pow(Donors,(-1))"로 평가를 중단하고,
  `get_node_model_values`와 `solve` 모두 오류를 낸다(실험: 1D pn 다이오드 한쪽 도핑 0, `mu_bulk_e_Node` 조회·`solve` 둘 다 `Z_D`/`Z_A` 평가 오류). `Acceptors = 0`도 `Z_A`에서 같다.
  원본에는 보호가 없고 이 모듈도 넣지 않는다(식 그대로, 비트 단위 같음). 쓰는 쪽이 두 도핑을 모두 양수로 해야 한다(예: 0 대신 하한 1e5 cm^-3).
  1D 1e17 다이오드에서 반대 도핑을 하한 1e5 cm^-3로 두고 0.5 V를 13번 solve한 계획 단계 실험은 오류 없이 돌았고 전자 이동도는 679-879 cm^2/(V*s), 정공 이동도 최소 309.7이었다
  (도핑을 0으로 두면 같은 실험이 위 오류로 멈춘다 — 계획 단계 설명 "0 도핑에서도 돈다"는 하한을 둔 경우의 결과다).
- 식 (4) `P_BH`는 n + p가 0이면 분모가 0이다. `m_e`와 `m_h`가 같은 식에 나뉘어 들어가므로(식 11, 10) 질량비 파라미터는 0이 아니어야 한다.
- 식 (3)·(2)의 `mu_max - mu_min`이 0이면 분모가 0이다(원본에는 보호가 없다).
- 온도 의존은 모두 영역 파라미터 `T`로만 들어오고 노드별 온도 변수는 없다(온도에 대한 도함수 없음).

## 차원(1D·2D·3D)

이 모델은 노드 모델(식 1-14)과 edge 기하 평균(식 15)만 쓰고 요소 모델·좌표 성분(`_x`, `_y`)을 쓰지 않는다. 그래서
**3D에서 식이 같다**: 노드 값은 노드의 농도·도핑만으로, edge 값은 두 끝 노드만으로 정해지고 차원은 DEVSIM이 edge를 만드는 방식에만 들어간다.
카탈로그는 `mobility.klaassen`을 1D·2D·3D에서 연다. 3D 근거는 6a S2(devsim_3dmos 405b058 `ieee/sweeps.py --model bulk --no-hfs`를
같은 메쉬 `cubit01_interface.gmsh`에서 원본과 비교하는 6단계 판정)다.
- 원본 3dmos의 Klaassen.py는 식 (5)를 `Nref_D / max(Donors,1e-20)`로 바꾼 판이다(계획 기록 `newmodels-eqdiff.txt`). 이 모듈은
  2.12.0 식 그대로라 3D에서도 도핑 0인 노드에서 평가되지 않는다(위 항목). 3dmos 판과 식이 같아지는 것은 두 도핑이 모두 1e-20 cm^-3보다 클 때다.
