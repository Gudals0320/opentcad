# 상수 이동도 유도 노트 (`mobility_constant.py`)

DEVSIM 2.12.0 `python_packages/simple_physics.py`(`sp`, Apache-2.0)의 기본 이동도 인자를 모델 이름으로 옮긴 모듈의 노트다.
이 모듈은 DEVSIM 모델을 만들지 않는다. 코드 주석의 `(식 N)`은 아래 식 번호다.

## (ⅰ) 식

**(1)** 전자 이동도: μ_n = 400 cm²/(V·s), 도핑·전계와 무관한 상수.

**(2)** 정공 이동도: μ_p = 200 cm²/(V·s).

## (ⅱ) 이산화와 DEVSIM 모델 대응

이동도는 영역 파라미터 `mu_n`, `mu_p`이고 연속 방정식 생성 함수에 이름 문자열로 넘어가 전류 식(continuity.md 식 1·2)에
그대로 들어간다. 따라서 이 모듈이 만드는 DEVSIM 모델은 없다. `mobility.klaassen`을 켜면 같은 인자 자리에 edge 모델 이름 `mu_bulk_e`·`mu_bulk_h`가 들어가고
(klaassen.md), 둘은 배타다.

## (ⅲ) DEVSIM 원본 함수·줄

| 우리 상수 | 원본 | 원본 줄 |
| --- | --- | --- |
| `ELECTRON` = "mu_n" | `CreateSiliconDriftDiffusion(device, region, mu_n="mu_n", mu_p="mu_p")` 기본 인자 | sp:324 |
| `HOLE` = "mu_p" | 같은 함수 | sp:324 |

## (ⅳ) 파라미터

| 이름(`params.py`) | DEVSIM 이름 | 값 | 단위 | 원본 줄 |
| --- | --- | --- | --- | --- |
| `mu_n` | `mu_n` | 400 | cm²/(V·s) | sp:43, 135 |
| `mu_p` | `mu_p` | 200 | cm²/(V·s) | sp:44, 136 |

문헌 대조는 하지 않았다(DEVSIM 예제 값, `docs/testing.md` §0.1 표와 같다).

## (ⅴ) 원본과 다른 점

원본에는 이 이름이 함수 인자 기본값으로만 있다. 이 저장소는 카탈로그가 모델 이름으로 이동도를 고르므로 이름 두 개를 모듈 상수로 뒀다.
