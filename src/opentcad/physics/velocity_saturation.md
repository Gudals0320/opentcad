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
