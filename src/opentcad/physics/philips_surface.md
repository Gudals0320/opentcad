# Philips(Lucent) 표면 이동도 유도 노트

`philips_surface.py`는 반전층에서 표면에 수직인 전계 E⊥가 클 때 이동도를 낮추는 표면 산란을 더한다. 원본은 DEVSIM 2.12.0
(GitHub v2.12.0rc2) `lib/devsim/python_packages/Klaassen.py`의 `Philips_Surface_Mobility`(232-318, Apache-2.0), 원본 주석은
"Lucent Mobility"(Klaassen.py:62)이다. 모델 문헌은 M.N. Darwish et al., IEEE Trans. Electron Devices 44(9), 1529-1538 (1997)이다.
**파라미터 값은 원본 코드의 값이고 논문 표와 대조하지 않았다.** 식·이름·순서는 원본과 글자 단위로 같다.

## 1. 식

아래에서 e·h 접미사는 전자·정공이다(식은 두 종류 모두 같은 꼴). E⊥는 `current_direction.md` 식 5의 `Enormal_<전류>`,
`μ_bulk`는 Klaassen bulk 이동도(`klaassen.md`)이다.

**식 1 (온도 항)** — Klaassen.py:234-237

T' = (T/300)^κ  (`T_prime_e`, `T_prime_h` edge 모델). T는 영역 파라미터(변수가 아니다).

**식 2 (도핑 합 NI)** — Klaassen.py:239-240

NI_node = N_D + N_A (노드 모델), NI = 그 edge 기하 평균(`NI`). N_D·N_A는 Klaassen 노트의 노드 모델이다.

**식 3 (음향 포논 산란 μ_ac)** — Klaassen.py:248-263

μ_ac = B / max(E⊥, 1e2) + C·NI^τ·max(E⊥, 1e2)^(−1/3) / T'

E⊥가 작을 때 터무니없는 이동도를 막으려고 하한 1e2 V/cm를 둔다. Potential 도함수만 `diff`로 만든다.

**식 4 (지수 γ)** — Klaassen.py:271-289

γ = A + α·(n + p)·NI_node^(−η)

원본은 edge 값(`edgeElectrons`)으로 만든 γ를 주석으로 남기고 "덜 문제가 되는 식"으로 노드에서 만든 뒤 기하 평균을 취한다.
노드 모델 `gamma_e_Node`(도함수: Electrons, Holes)와 그 edge 기하 평균 `gamma_e`(도함수 포함)가 만들어진다.

**식 5 (표면 거칠기 산란 μ_sr)** — Klaassen.py:291-302

μ_sr = δ·max(E⊥, 1e2)^(−γ)

Potential·Electrons·Holes 도함수를 `diff`로 만든다.

**식 6 (Matthiessen 합 μ_0)** — Klaassen.py:304-307

μ_0 = μ_bulk·μ_ac·μ_sr / (μ_bulk·μ_ac + μ_bulk·μ_sr + μ_ac·μ_sr), 곧 1/μ_0 = 1/μ_bulk + 1/μ_ac + 1/μ_sr.

모델 이름: 전자 `mu_e_0`(`philips_surface.ELECTRON`), 정공 `mu_h_0`(`philips_surface.HOLE`). 2단계에서 정공 `mu_h_0`은 만들지만
어떤 방정식도 쓰지 않는다(정공 연속은 edge 이동도 `mu_bulk_h`).

**식 7 (μ_0의 손으로 쓴 도함수)** — Klaassen.py:309-318

∂μ_0 = μ_0² · (μ_bulk^(−2)·∂μ_bulk + μ_ac^(−2)·∂μ_ac + μ_sr^(−2)·∂μ_sr)

변수 = Potential, Electrons, Holes, 꼭짓점 en0..en2(모델 이름 `mu_e_0:Potential@en0` 꼴). `diff`가 아니라 식 7을 손으로 쓴다.

## 2. 이산화

μ_ac, μ_sr, μ_0은 요소 모델이다(삼각형 하나당 값 하나, 꼭짓점 세 개의 도함수). μ_bulk는 edge 모델이지만 요소 식에서
`mu_bulk_e`로 불려 DEVSIM이 요소 위에서 평가한다. γ만 노드 → edge 기하 평균을 거쳐 요소 식에서 쓰인다.
이 모델의 출력 `mu_e_0`은 다음 단계 입력(`velocity_saturation.md`의 `mu_bulk` 인자)으로 쓰인다.

## 3. DEVSIM 원본 함수·줄

| 우리 함수 | 원본 함수 | 원본 줄 |
| --- | --- | --- |
| `create_philips_surface` | `Philips_Surface_Mobility` | Klaassen.py:232-318 |
| (모델 도우미) | `CreateEdgeModel`, `CreateNodeModel(Derivative)`, `CreateGeometricMean(Derivative)`, `CreateElementModel2d`, `CreateElementModelDerivative2d` | model_create.py |

## 4. 파라미터 표

값은 Klaassen.py:63-78(`Set_Mobility_Parameters` 안의 "Lucent Mobility" 구역)이고, `params.py` 항목 이름은 DEVSIM 이름과 같다
(모델 `mobility.philips_surface`). 원본이 단위를 적지 않으므로 아래 단위는 식에서 맞춘 합성 단위다.

| 이름 | 값 | 원본 줄 | 단위 | 쓰임 |
| --- | --- | --- | --- | --- |
| alpha_e, alpha_h | 6.85e-21, 7.82e-21 | 63, 64 | cm^(3−3η) | 식 4 |
| A_e, A_h | 2.58, 2.18 | 65, 66 | 무차원 | 식 4 |
| B_e, B_h | 3.61e7, 1.51e7 | 67, 68 | cm/s | 식 3 |
| C_e, C_h | 1.70e4, 4.18e3 | 69, 70 | cm²/(V·s)·(V/cm)^(1/3)·cm^(3τ) | 식 3 |
| kappa_e, kappa_h | 1.7, 0.9 | 71, 72 | 무차원 | 식 1 |
| tau_e, tau_h | 0.0233, 0.0119 | 73, 74 | 무차원 | 식 3 |
| eta_e, eta_h | 0.0767, 0.123 | 75, 76 | 무차원 | 식 4 |
| delta_e, delta_h | 3.58e18, 4.10e15 | 77, 78 | cm²/(V·s)·(V/cm)^γ | 식 5 |

T = 300 K 기준 T' 정규화는 식 1에 300이 박혀 있다(원본). 온도 파라미터 T는 `SetSiliconParameters`가 영역에 넣는다.

## 5. 원본과 다른 점·원본의 이상한 점

- 다른 점: 함수 이름 snake_case, `ds` 첫 인자, 모듈 수준 devsim import 없음. 원본의 주석 처리된 대안(edge 기반 γ, `mu_sr = 1e8`,
  `mu_*_ph`)은 옮기지 않았다.
- 이상한 점 1: 식 7이 부르는 `mu_ac_*:Electrons@en<k>`, `:Holes@en<k>`는 만들어지지 않는다(식 3은 Potential 도함수만 만든다).
  `mu_bulk_*:<변수>@en<k>`도 영역 요소 모델 목록에 없다(실험: `mu_bulk_e:Potential@en0` 없음). 없는 이름을 가리켜도 DEVSIM은 오류 없이
  평가하고 O/N 스냅샷이 비트 단위로 같다. DEVSIM이 그 항을 0으로 취급하는지는 확인하지 않았다. E⊥가 Electrons·Holes에 기대는 효과와
  μ_bulk의 도함수는 이 이동도의 Newton 도함수에 들어가지 않을 수 있다. 원본이 그렇게 두므로 고치지 않는다.
- 이상한 점 2: γ의 단위가 γ 자체에 의존해 합성 단위가 값에 따라 달라진다(delta의 단위). 표의 단위는 식을 맞추는 형식이다.
- 이상한 점 3: 식 3·5의 `max(E⊥, 1e2)` 하한 때문에 반전층이 아닌 곳(작은 E⊥)에서는 μ_ac, μ_sr이 하한값으로 고정된다.
