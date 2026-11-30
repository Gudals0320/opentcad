# Philips 속도 포화 유도 노트

`velocity_saturation.py`는 전류 방향 전계 E∥가 클 때 전자 이동도를 포화 속도 v_sat로 눌러 낮춘다. 원본은 DEVSIM 2.12.0
(GitHub v2.12.0rc2) `lib/devsim/python_packages/Klaassen.py`의 `Philips_VelocitySaturation`(220-227, Apache-2.0)이고
식 문자열·모델 이름은 원본과 글자 단위로 같다.

## 1. 식

**식 1 (속도 포화 이동도)** — Klaassen.py:221-227

μ_sat = 2·μ / ( 1 + sqrt( 1 + 4·( max(0, μ·E∥) / v_sat )² ) )

- μ = 입력 이동도 요소 모델(`mu_bulk` 인자). 입력 이동도 사슬: bulk(`mu_n` 또는 `mu_bulk_e`) → [`mu_e_0`, 표면 이동도] → [`mu_vsat_e`].
  예제 kla는 `mu_e_0`을 넣고, 표면 이동도를 쓰지 않는 조합은 `mu_bulk_e`나 `mu_n`을 넣는다.
- E∥ = 전류에 평행한 전계(`Eparallel_<전류>`, `current_direction.md` 식 3). **전자만** 만든다(`ELECTRON = "mu_vsat_e"`).
  정공은 edge 이동도 그대로이고 속도 포화를 받지 않는다.
- v_sat = 파라미터 `vsat_e`(`vsat` 인자는 파라미터 *이름*).
- `max(0, μ·E∥)`: 전류와 전계가 반대 방향(μ·E∥ < 0)이면 포화를 적용하지 않는다. 이 항이 없으면 음수 제곱 때문에 이동도가
  대칭적으로 낮아진다. 도함수 모델은 Potential, Electrons, Holes 세 변수에 대해 `diff`로 만든다(꼭짓점 en0..en2).

μ_sat의 극한: E∥ → 0이면 μ_sat → μ, E∥ → ∞이면 μ_sat → v_sat/E∥(속도가 v_sat로 포화).

## 2. 이산화

μ_sat는 요소 모델(삼각형 하나당 값 하나)이다. 연속 방정식에는 `element_continuity.md` 식 1의 요소 전류가 이 이동도를 곱해서 쓴다.

## 3. DEVSIM 원본 함수·줄

| 우리 함수 | 원본 함수 | 원본 줄 |
| --- | --- | --- |
| `create_philips_vsat` | `Philips_VelocitySaturation` | Klaassen.py:220-227 |

## 4. 파라미터 표

| 이름 | 값 | 원본 줄 | 단위 | 출처 |
| --- | --- | --- | --- | --- |
| vsat_e | 1.0e7 | Klaassen.py:59 | cm/s | 원본 코드 값(문헌 대조 안 함) |
| vsat_h | 1.0e7 | Klaassen.py:60 | cm/s | 원본 코드 값(문헌 대조 안 함, 2단계는 정공 속도 포화를 쓰지 않는다) |

`params.py` 항목 이름은 `vsat_e`, `vsat_h`(모델 `velocity_saturation.philips`, kind `velocity`, 단위 cm/s).

## 5. 원본과 다른 점·원본의 이상한 점

- 다른 점: 함수 이름 snake_case, `ds` 첫 인자, 모듈 수준 devsim import 없음.
- 이상한 점: 정공용 속도 포화는 원본에도 호출 예가 없다(`vsat_h`는 값만 있다). 포화 속도 값은 코드 값이고 문헌과 대조하지 않았다.

## 6. S4-5 어림(4b 모델 비교)

모델 비교 카드 `S4-5:velocity_saturation.philips`가 쓰는 어림이다. 위 식 1은 그대로 두고 식 번호를 이어 쓴다. 계획의 꼬리표와는 다음처럼 대응한다.

| 계획 꼬리표 | 이 노트 |
| --- | --- |
| VS-4 | 식 2(Ion 감소 어림) |
| VS-5 | 식 3(바뀌지 않을 곳) |

**식 2 (Ion 어림: Taur–Ning 포화 전류 비)** — Y. Taur, T.H. Ning, Fundamentals of Modern VLSI Devices(Cambridge, 1998) 속도 포화 절의 포화 전류식

I_vs / I_0 = E_c·L / (V_gt + E_c·L),  E_c = 2·v_sat / μ,  V_gt = V_g − V_th

- I_0은 속도 포화가 없는 상수 이동도 포화 전류 (W/L)·μ·C_ox·V_gt²/2이고, I_vs는 속도 포화를 넣은 포화 전류 W·C_ox·v_sat·V_gt²/(V_gt + E_c·L)이다. 둘의 비가 위 식이다.
  E_c = 2 v_sat/μ는 Taur–Ning이 포화 전계로 정의한 값이다(μ·E_c = 2 v_sat).
- 켠 쪽의 Ion 변화 어림(`velocity_saturation.estimate_ion_change`)은 비 − 1 = −V_gt / (V_gt + E_c·L)이다. 부호가 음(Ion 감소)이다.
- 입력: L = 0.5 µm, V_g = V_d = 1.5 V, μ = `mu_n` 400 cm²/(V·s), v_sat = `vsat_e` 1.0e7 cm/s(위 파라미터 표).
  V_th는 0.1 V 간격 스윕에서 추출하지 않고(S4-5 쌍은 V_th·SS를 추출하지 않는다) 고정 입력 `VTH_L0P50_LIN` = 0.91356 V를 쓴다.
  출처: docs/research/testing-basis.md "4단계 실측" 표의 L = 0.5 µm 행(4a 기준 배치의 V_d = 0.05 V V_th). 어림 함수는 V_gt를 인자로 받고 `verify/cards_compare.py`가 이 상수를 넘긴다.
- 손 계산: E_c = 2·1e7/400 = 5e4 V/cm, E_c·L = 2.5 V, V_gt = 1.5 − 0.91356 = 0.58644 V,
  I_vs/I_0 = 2.5/3.08644 = 0.80999이고 **Ion 변화 어림 = −0.19001**(−19%).
- 한계: Taur–Ning은 채널 전체를 한 전계로 보는 어림이고 문턱 이동·채널 길이 변조를 무시한다. 그래서 판정은 시뮬레이션의 `ion_rel`이 이 값의 0.3–3배(−0.057 … −0.57)에 들고 부호가 음인지만 본다.

**식 3 (바뀌지 않을 곳: V_d = 0.05 V)**

E = V_d / L,  μ_sat/μ = 2 / (1 + sqrt(1 + 4·(μ·E / v_sat)²))  (식 1에 E∥ = E를 넣은 값)

- 채널 평균 전계 E = V_d/L은 소스 쪽을 과대로 보는 값이라(실제 E∥는 소스에서 작고 드레인에서 크다) 감소율의 상한에 가깝다.
- 손 계산: E = 0.05/0.5e-4 = 1000 V/cm, μ·E/v_sat = 400·1000/1e7 = 0.04, sqrt(1 + 4·0.04²) = 1.003195, μ_sat/μ = 0.998405.
  **I_d 감소율 어림 = 1 − 0.998405 = 1.595e-3**(약 0.16%).
- 판정(testing 4단계 표): V_d = 0.05 V에서 I_d 상대 변화 |id_lin_rel| ≤ 5%. 식 3의 값은 그 한도보다 30배 작아 이 어림이 아니라 5%가 판정 기준이다.

## 7. velocity_saturation.philips_fulljac (빠진 Eparallel 도함수 6개)

카탈로그 이름 `velocity_saturation.philips_fulljac`은 **잔차 식이 위 식 1과 같고 Jacobian만 채운** 같은 모델이다.
`velocity_saturation.philips`는 원본 그대로 두고(S2 비트 같음), 이 이름이 켜졌을 때만 아래 도함수 6개를 더 만든다.
원본 DEVSIM 2.12.0 `mos_physics.py`의 `CreateNormalElectricFieldFromCurrentFlow`(121-123, Apache-2.0)가 `Eparallel_ElectronCurrent`의 도함수를
Potential에 대해서만 만들고 Electrons·Holes에 대해서는 만들지 않는다. 이 절은 그 누락과 채운 식, 진단 수치, 카탈로그 규칙을 적는다.

### 7.1 원본의 누락과 채운 식

`Philips_VelocitySaturation`(Klaassen.py:225-227)은 식 1의 `mu_vsat_e`와 그 도함수 `mu_vsat_e:<변수>@en<k>`를 `diff`로 만든다. `diff`가 E∥를 거쳐 가는 항은
`Eparallel_ElectronCurrent:<변수>@en<k>` 모델을 찾는데, 원본은 변수 = Potential인 것만 만든다. DEVSIM은 없는 도함수 모델을 0으로 둔다.
그래서 `mu_vsat_e:Electrons@en<k>`·`mu_vsat_e:Holes@en<k>`가 모두 0이 되고, 요소 전자 전류의 Electrons 열이 틀린다(아래 7.3).

**식 4 (빠진 평행 전계 도함수)** — 새 함수, 원본 mos_physics.py:121-123에 없음

∂E∥/∂n_k = Σ_{d ∈ {x, y}} (∂Ĵ_d/∂n_k) · E_d,  n ∈ {Electrons, Holes}, k = 0, 1, 2

- E_d(`ElectricField_x`·`_y`)는 Potential에만 의존하므로 n에 대한 도함수가 없다. ∂Ĵ_d/∂n_k는 `current_direction.md` 식 2가 이미 만들어 둔
  `ElectronCurrent_norm_<d>:<n>@en<k>`이다.
- 구현은 `current_direction.md` 식 3의 식 `Eparallel_ElectronCurrent = ElectronCurrent_norm_x*ElectricField_x + ElectronCurrent_norm_y*ElectricField_y`를
  Electrons·Holes에 대해 `diff`로 미분해 `Eparallel_ElectronCurrent:Electrons@en0..2`, `:Holes@en0..2` 6개를 만드는 것이다(Potential 도함수는 원본이 이미 만든다).
- HoleCurrent 경로(정공 전류 방향 전계)는 바꾸지 않는다. 속도 포화는 전자만 받는다.

**식 5 (채워지는 이동도 도함수)** — 식 1의 연쇄 법칙, 구현은 `diff`가 만든다

u = max(0, μ·E∥)/v_sat,  s = sqrt(1 + 4u²),  μ_sat = 2μ/(1 + s)

∂μ_sat/∂n_k = (∂μ_sat/∂μ)·(∂μ/∂n_k) + (∂μ_sat/∂E∥)·(∂E∥/∂n_k),

∂μ_sat/∂E∥ = −8·μ²·u / (v_sat · s · (1 + s)²)  (μ·E∥ > 0), 0 (μ·E∥ ≤ 0)

- 원본은 ∂E∥/∂n_k = 0으로 두는 셈이라 둘째 항이 통째로 빠진다. 식 4가 이 항의 ∂E∥/∂n_k를 채운다. 상수 이동도에서는 ∂μ/∂n_k = 0이라 둘째 항이 전부다.
- 이 항이 빠지면 Electrons 열의 상대 오차가 O(1) 이상이 되고(7.3의 1.0, 24.8) Newton이 선형 수렴한다.

### 7.2 카탈로그 규칙

- 이름 `velocity_saturation.philips_fulljac`, requires `continuity.electron_element`, 2D 전용. entry는 `velocity_saturation.create_philips_vsat_fulljac`
  (식 4의 도함수를 만들고 `create_philips_vsat`를 부른다).
- `velocity_saturation.philips`와 함께 켤 수 없다(같은 모델의 두 Jacobian). `models.EXTENDED`에 든다(S4-4의 "모두 끔"에 포함).
  요소 전류 위의 모델이라 `models.EDGE_ONLY`(R8 대상)에는 넣지 않는다.
- 파라미터 `vsat_e`·`vsat_h`는 위 4절 표 그대로이고 두 이름이 함께 켜지지 않아 값·출처가 같다(`models.parameter_models`가 philips 항목을 쓰게 한다).
- 기존 `velocity_saturation.philips`의 호출·인자·순서는 그대로다. 새 이름이 꺼져 있으면 아무 호출도 늘지 않는다.

### 7.3 진단 수치(실행 1 할 일 22, `.omo/handoff/m4b-1-vs-diagnosis.md`)

소자: L 0.5 µm 2D MOSFET, rel 1e-10, abs 1e10, max_iterations 100, extended, 스레드 1. 경로는 열평형 → drain 0 → V_d → gate 0 → 1.5 V 0.1 V 간격.

- Jacobian 성분 대조(해: V_d 1.5 V, V_g 0.4 V, `get_matrix_and_rhs`의 행렬 대 rhs 중앙 차분 상대 섭동 1e-7): 전자 연속 × Electrons 열의 최대 상대 차가
  채널 가운데 노드에서 1.0 → 1.1e-7, drain 쪽 노드에서 24.8 → 5.4e-10으로 줄었다(도함수 6개를 더하기 전 → 후). 정공 연속 행(≤ 9.3e-10)과 전자 연속 × Potential 열(≤ 2.0e-6)은 전후가 같다.
- 같은 해: 공통 수렴점의 drain 전류 차 |fulljac/원본 − 1| ≤ 7.1e-10(sat 0.0–0.4 V, lin 0.0–0.6 V).
- 수렴: 원본 식은 반복당 오차가 0.5–0.7배로 선형 감소하고 sat은 V_g 0.5 V, lin은 V_g 0.7 V 근처에서 100회에 실패했다. 도함수를 더하면 이차 수렴(반복당 감소율 ≤ 0.03,
  드물게 0.18)하고 걸음당 7–18회로 lin·sat 모두 V_g 1.5 V까지 갔다.
- 자식 벽시계(동시 6개): rel 1e-10에서 sat 2623 s, lin 938 s.
- 남은 한계: 전류가 전계와 반대인 source 장벽 구간에서는 max(0, μ·E∥) = 0이고 이웃 노드의 작은 전위 변화에도 전류 방향이 뒤집힌다. 이것은 전류 방향 E∥ 정식화
  자체의 불연속이라 도함수를 채워도 남는다. sat V_g 1.2 V에서 NaN 해가 한 번 나왔고 NaN 지킴과 스텝 반분 세 번으로 회복했다(멈춤 기준 바로 아래).

### 7.4 S4-5 어림

`velocity_saturation.philips`와 같은 식이다(위 식 2·3, 같은 `VTH_L0P50_LIN`·같은 입력). 카드 id는 `S4-5:velocity_saturation.philips_fulljac`이고
판정 쌍은 `mos-L0p50-vsoff` ↔ `mos-L0p50-vs`(끔 쪽은 기준 넷, 켬 쪽은 + continuity.electron_element, velocity_saturation.philips_fulljac)이다.
판정량은 `ion_rel`(부호 음, 어림의 0.3–3배)과 `id_lin_rel`(|값| ≤ 5%)이다. 두 쪽이 같은 relative_error를 쓰고 값은 할 일 25의 실측이 정한다.

### 7.5 원본과 다른 점

- 원본에 없는 도함수 6개(식 4)를 더한다. 잔차 식은 원본과 같고 해도 같다(7.3).
- 새 함수 이름: `create_philips_vsat_fulljac`(velocity_saturation.py), `create_eparallel_carrier_derivatives`(current_direction.py). 원본 함수는 바꾸지 않았다.

### 7.6 DEVSIM upstream 제안

python_packages `mos_physics.py:121-123` `CreateNormalElectricFieldFromCurrentFlow`는 `Eparallel_ElectronCurrent`의 도함수를 Potential에 대해서만 만들고
`:Electrons@en<k>`·`:Holes@en<k>`를 만들지 않는다. 그래서 `Klaassen.py:225-227` `Philips_VelocitySaturation`이 `diff`로 만든
`mu_vsat_e:Electrons@en<k>`·`:Holes@en<k>`가 모두 0이 되고 요소 전자 전류의 Electrons 열이 틀린다. 증상은 Newton 오차가 반복당 약 0.5–0.7배로 선형 감소하고
문턱 근처에서 100회에 실패하는 것이다. 빠진 도함수만 더하면 같은 해(전류 차 ≤ 7.1e-10)에 이차 수렴한다.
