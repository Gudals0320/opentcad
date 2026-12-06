# 도구 레이어 노트 (opentcad.tools)

에이전트(함수 호출 LLM, 결정적 스크립트)와 사람이 같은 입구로 멀티셀 스트링 평가를 부른다. 템플릿은 MACARONI 하나이고(입력 키 없음), 입력은 설계 변수 몇 개(간격, WL 수, 셀, 상태 코드)다. 결과는 JSON 직렬화되는 출력 봉투(dict) 하나다.

## 1. 도구 셋

| 도구 | 입력 | 결과 |
| --- | --- | --- |
| `describe` | `{}` | 템플릿(층 nm, WL·끝 길이 nm, 통과·drain 바이어스 V), 입력 범위, 상태 표(cm^-3), V_th 정의, WL 3–8 × 간격 20·30·60·120·240 nm의 노드 수·메모리 어림(식 TL-4)·시간 어림(식 TL-5), 메모리 한도 4.0 GiB |
| `evaluate_interference` | `spacing_nm`, `n_wl`, `cell`, `pattern` | 셀 하나의 V_th(pattern), V_th(기준 패턴), ΔV_th(식 TL-3), i_crit |
| `evaluate_pattern` | `spacing_nm`, `n_wl`, `pattern`, `v_read`(생략 = []) | 모든 셀 V_th·i_crit, v_read를 주면 셀 × V_read drain 전류 |

도구는 이 셋뿐이다. 입력·출력 모델은 `models.py`, 스키마 파일은 `schema.json`(모델에서 만든다, 5절).

## 2. 입력 범위

사람 결정 "범위 전체 허용": 아래 범위 안 입력은 모두 받는다. 자식 메모리 어림(식 TL-4)이 4.0 GiB를 넘으면 거부하지 않고 결과 `warnings`에 `memory_estimate`를 단다.

| 키 | 형 | 범위 |
| --- | --- | --- |
| `spacing_nm` | number | 20–240 nm, 0.5 nm의 정수배(생성기 z 메쉬 fine_p 0.5 nm, string.md) |
| `n_wl` | integer | 3–8 |
| `cell` | integer | 0–7, `cell < n_wl` |
| `pattern` | string | `^[0-3]{3,8}$`, 길이 = `n_wl`. 숫자 d = 상태 d(질화막 전하 `STATES[d]`, `opentcad.multicell.patterns.STATES`: 0, −3.33e18, −6.67e18, −1e19 cm^-3, 0 = 기준 지움, 3 = P) |
| `v_read` | number 목록 | 0–8개, 엄격한 오름차순(V) |

모든 키가 필수다(`evaluate_pattern.v_read`만 생략하면 []). 모르는 키는 거부한다(`additionalProperties: false`). 입력 모델은 strict다: JSON 정수 30은 number 키가 받지만 문자열 "30", integer 키의 3.0, true는 형 오류다.

기준 패턴은 셀 k만 남기고 나머지를 0으로 둔 코드 `reference_code(pattern, k)`다(string.md 식 S10).

## 3. 오류 코드

입력 오류는 DEVSIM을 부르기 전에 모두 모아 `status: invalid_input`, `errors: [{field, code, reason}]`로 돌려준다. `field`는 입력 키(중첩이면 점 경로 `v_read.2`, 입력 전체면 null), `reason`은 한국어 문장이다.

| code | 뜻 | 나오는 곳 |
| --- | --- | --- |
| `missing` | 필수 키가 없다 | pydantic `missing` |
| `unknown_field` | 모르는 키 | pydantic `extra_forbidden` |
| `type` | 형이 틀리다 | pydantic `*_type`·`*_parsing`·`int_from_float` |
| `out_of_range` | 범위 밖(목록이면 개수 초과) | pydantic `greater_than_equal`·`less_than_equal`·`greater_than`·`less_than`·`too_long` |
| `not_multiple` | 0.5 nm의 정수배가 아니다 | pydantic `multiple_of` |
| `length_mismatch` | pattern 자리 수가 틀리다(3–8자리 밖이거나 ≠ n_wl) | `string_pattern_mismatch`(글자가 모두 0–3) 또는 교차 규칙 |
| `bad_digit` | pattern에 0–3 밖의 글자 | `string_pattern_mismatch`(그 밖) |
| `cell_out_of_range` | `cell ≥ n_wl` | 교차 규칙 |
| `not_increasing` | v_read가 엄격한 오름차순이 아니다 | 교차 규칙 |
| `not_constructible` | 생성기가 구조를 만들지 못했다(ValueError·StructureError) | 마지막 관문 |
| `bad_json` | CLI `--json` 값이 JSON이 아니거나 최상위가 object가 아니다 | CLI |
| `internal` | 예외, 배치 내부 오류(`status: error`) | 실행 |
| `busy` | 같은 키 폴더를 다른 살아 있는 프로세스가 잠갔다(`status: error`) | 캐시 |

교차 규칙(길이·셀·오름차순)은 모델 validator가 아니라 `errors.validate_input`이 필드 검사 뒤에 낸다. 필드 검사에서 오류가 난(또는 빠진) 필드가 얽힌 교차 규칙은 건너뛴다(같은 문제를 두 번 말하지 않는다). 한국어 문장은 `structure/validate.py`의 `schema_issue`에 맡기고, 그 함수가 모르는 종류(less_than_equal, multiple_of, string_pattern_mismatch, too_long)는 `errors.py`가 만든다.

## 4. 출력 봉투

키 차례 고정: `schema_version`(1), `tool`, `status`(ok·failed·invalid_input·error), `exit_code`, `input`(정규화 입력 또는 null), `result`(도구별 또는 null), `units`, `artifacts`(`run_dir`, `structures`, `list`, `<out>` 기준 상대 posix, 또는 null), `warnings`(`[{code, message}]`), `errors`(`[{field, code, reason}]`), `failure`(null 또는 `{reason: "read", runs: [...]}`). 시각·호스트·절대 경로·벽시계·cache 표시는 넣지 않는다. 한 줄 JSON은 `json.dumps(..., ensure_ascii=False, allow_nan=False, separators=(",", ":"))` + `\n`이다.

`status` → `exit_code`: ok → 배치 종료 코드(0 또는 4), failed → 3, invalid_input → 1, error → 5.

## 5. 스키마 파일

`schema.json` = `[{name, description, input_schema, output_schema} … 도구 차례]`, 모델의 `model_json_schema()`를 `json.dumps(indent=2, ensure_ascii=False) + "\n"`으로 쓴 것이다. input_schema는 `$ref` 없이 평평하고 최상위 `type: object`, `additionalProperties: false`라 함수 호출 꼴로 바로 옮긴다. output_schema는 `$defs`를 쓴다.

- 다시 쓰기: `uv run python -m opentcad.tools --write-schema`
- 비교: `uv run python -m opentcad.tools --check`(다르면 종료 1, 줄바꿈은 LF로 맞춰 비교)

## 6. 정규화와 캐시 키

식 TL-1(정규화): `spacing_nm` → `round(2·s)/2`(float), `n_wl`·`cell` → int, `v_read` 각 값 → `float(f"{v:g}")`(생성기가 V_read를 6자리 `{v:g}`로 쓴다, string.py `_solve`). 정규 JSON = `json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)`.

식 TL-2(캐시 키): key = sha256(정규 JSON `{"cache_version": 1, "tool", "input": <TL-1 정규화 입력>, "structures": [자식 구조 원문 sha256 … 돌리는 차례]}`), 폴더 이름은 앞 16자. 결과는 시간·스레드·jobs·난수·절대 경로에 달리지 않는다(jobs는 키에 들지 않는다).

식 TL-3(간섭): ΔV_th = V_th(pattern, 셀 k) − V_th(reference_code(pattern, k), 셀 k). pattern = 기준이면 자식 하나만 돌리고 ΔV_th = 0.

## 7. 메모리 어림 (식 TL-4)

mem = 1.5845 + 1.2870e-5 · N GiB, N = `batch._semiconductor_nodes(structure, "base")`(원통 구조는 모든 영역 노드 합).

| 점 | N (노드) | 실측 (GiB) | 출처 |
| --- | --- | --- | --- |
| WL3 s20·30·45·60·120·240 | 54,981–78,225 | 2.31–2.65 | 이 단계 계획 실측(셀 하나 읽기 자식 둘, jobs 2, 트리 최대) |
| WL6 s30 | 114,581 | 3.05 | M3 뒤 진단 WL 6 패턴 배치(string6-patterns) |
| WL8 s30 | 150,341 | 3.52 | M2 WL8 스윕(string-wl8-cells) |

선형 최소제곱, 점 8개, 잔차 최대 0.059 GiB. 4.0 GiB에 닿는 N ≈ 187,700: WL8은 s ≳ 115 nm부터 넘는다(WL 7 이하는 범위 안 최대 3.96 GiB). 적용 범위는 MACARONI 원통 스트링, threads 1, 자식 하나의 프로세스 트리다. `batch.task_memory_gib`(배치 스케줄 어림)는 이 구조의 실측보다 약 2배 커서(WL3 s30 4.90 대 2.36 GiB) 비용 어림에 쓰지 않는다. N 밖(WL3 미만, 150,341 노드 초과)은 외삽이다.

## 8. 시간 어림 (식 TL-5)

t_child = N · (α + β · c), c = 읽는 셀 수, α = 1.600e-3 s/노드, β = 8.934e-4 s/노드/셀. `evaluate_interference` ≈ N·(α + β)(자식 둘을 jobs 2로 함께 돌려 벽시계는 자식 하나 꼴), `evaluate_pattern` ≈ N·(α + β·n_wl).

맞춤: jobs 2 자식 82개의 run.json `provenance.wall_time_s`, 최소제곱. 데이터: M3 판정 배치 string-patterns 64(WL3 s30 셀 셋), M3 읽기 대조 배치 string-read-check의 WL3·WL5 읽기 자식 여섯(셀 셋·다섯), 이 단계 계획 실측 단일 셀 자식 12. 상대 잔차 −17…+13%. WL 6 이상은 외삽이라 ±40%로 본다: WL6 s30 전 셀 어림 798 s 대 M3 뒤 진단 실측 약 1240 s(V_read 몫을 뺀 값, 노드 수에 초선형).

## 9. 사용법

```python
from opentcad import tools

if __name__ == "__main__":
    print(tools.describe()["result"]["estimates"][0])
```

평가 도구는 배치(`batch.run_batch`)를 돌리고 배치는 spawn으로 자식 프로세스를 띄운다. 그래서 `opentcad.tools`의 평가를 부르는 스크립트는 반드시 `if __name__ == "__main__":` 안에서 불러야 한다(아니면 자식이 스크립트를 다시 실행한다).
