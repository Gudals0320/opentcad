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
