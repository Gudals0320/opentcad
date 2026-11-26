# SRH 재결합 유도 노트 (`srh.py`)

DEVSIM 2.12.0 `python_packages/simple_physics.py`(`sp`, Apache-2.0)의 `CreateSRH`(sp:256-266)를 옮긴 모듈의 노트다. 코드 주석의 `(식 N)`은 아래 식 번호다.

## (ⅰ) 식

n·p는 전자·정공 농도(cm^-3), n_i는 진성 농도, n1·p1은 트랩 준위의 전자·정공 농도, τ_n·τ_p는 수명(s).

**(1)** Shockley–Read–Hall 재결합률: U = (n·p − n_i²) / ( τ_p·(n + n1) + τ_n·(p + p1) ) (`USRH`, 단위 cm^-3/s)

**(2)** 생성항: 전자 `ElectronGeneration` = G_n = −q·U, 정공 `HoleGeneration` = G_p = +q·U. 연속 방정식(continuity.md 식 4·5)의 노드 항으로 들어간다.

**(3)** 도함수 모델 `USRH:Electrons`, `USRH:Holes`, `ElectronGeneration:Electrons`, … 여섯 개(`simplify(diff())`).

## (ⅱ) 이산화와 DEVSIM 모델 대응

재결합은 노드 항이다: 노드 i의 잔차에 G·NodeVolume_i가 더해진다. 모델은 모두 노드 모델이다
(`USRH`, `ElectronGeneration`, `HoleGeneration`과 위 (3)의 도함수 여섯 개).

## (ⅲ) DEVSIM 원본 함수·줄

| 우리 함수 | 원본 함수 | 원본 줄 |
| --- | --- | --- |
| `create_srh` | `CreateSRH` | sp:256-266 |

## (ⅳ) 파라미터

| 이름(`params.py`) | DEVSIM 이름 | 값 | 단위 | 원본 줄 |
| --- | --- | --- | --- | --- |
| `taun` | `taun` | 1e-5 | s | sp:140 |
| `taup` | `taup` | 1e-5 | s | sp:141 |
| `n1` | `n1` = n_i | 1e10 | cm^-3 | sp:138 |
| `p1` | `p1` = n_i | 1e10 | cm^-3 | sp:139 |
| `n_i` | `n_i` | 1e10 | cm^-3 | sp:41, 131 |

n1 = p1 = n_i는 트랩이 진성 준위에 있다는 가정이다. 기본 τ는 1e-5 s이고, 기준 소자(예제 diode_1d)는 1e-8 s로 덮어쓴다
(구조 YAML `physics.params`가 덮어쓰며 run.json `parameters`에 출처가 `input:`으로 남는다). 문헌 대조는 하지 않았다(원본 코드 값).

## (ⅴ) 원본과 다른 점

- 함수를 `ds` 첫 인자로 바꾸고 snake_case로 이름을 붙였다. 식·모델 이름은 글자 단위로 같다.
- srh를 끈 실행은 이 함수를 부르지 않고 `continuity.create_zero_generation`이 생성항 셋을 0으로 만든다(continuity.md 식 7).
