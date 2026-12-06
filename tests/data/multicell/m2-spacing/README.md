# M2 간격 기준 고정본(SM4-2 기준)

멀티셀 M2 판정(SM2) 간격 배치 `examples/multicell/string-spacing.yaml`의 간섭 쌍 가운데 이웃 하나(wl0)만 P인 다섯 간격의 축소 결과다. SM4-2(`tests/multicell/test_sm4.py`)는 도구 `evaluate_interference`의 ΔV_th를 이 파일과 비교해 새 입구가 물리 결과를 바꾸지 않았음을 확인한다. 시험은 이 커밋 파일만 읽고 M2 보존 폴더는 읽지 않는다.

## 만든 방법

- 원본: M2 판정 한 번의 보존 출력 `<M2 보존>/multicell-string-spacing0/string-spacing/batch-extract.json`, sha256 `b0b80e9ac92f5fc13097b2b06e839a2d5e5fd1f388bf75e7bdb35ba35c9e7e44`.
- 코드 커밋: `135e8cb` (시험: 멀티셀 M2 판정 간격 목록(SM2-1·SM2-2·SM2-3) slow)
- 명령(그 커밋의 워크트리에서):

  ```
  MKL_NUM_THREADS=1 uv run pytest -m slow -n 0 tests/multicell/test_sm2.py -k spacing
  ```

- 환경: Windows 11, Python 3.12.13, DEVSIM 2.12.0, jobs 2(batch.json `parallel.chosen`), MKL_NUM_THREADS 1. 배치 벽시계 약 2696 s.
- 옮기기: 원본 `pairs` 가운데 `programmed == [-1]`인 다섯 행(간격 20·30·60·120·240 nm)을 골라 sha256을 확인한 뒤 아래 꼴로 썼다. `spacing_nm = round(spacing · 1e7, 6)`(원본은 cm), 나머지 값은 원본 float 그대로다. M2 스윕은 다시 돌리지 않았다.

## 파일 꼴

`m2-spacing.json`: `{"source_sha256": <원본 sha256>, "rows": [행 … 간격 오름차순]}`. 행은

| 키 | 뜻 |
|---|---|
| `spacing_nm` | WL 간격(nm) |
| `reference` | 기준 자식 레이블(`string3-s<간격>-epe.idvg`, wl1만 P) |
| `charged` | 이웃 P 자식 레이블(`string3-s<간격>-ppe.idvg`, wl0·wl1 P) |
| `cell` | 판정 셀(`wl1`) |
| `vth_ref` | 기준 자식 wl1 스윕 V_th(V) |
| `vth` | 이웃 P 자식 wl1 스윕 V_th(V) |
| `dvth` | `vth − vth_ref`(V) |

## SM4-2가 쓰는 방법

도구 입력 `{"spacing_nm": <간격>, "n_wl": 3, "cell": 1, "pattern": "330"}`(기준 패턴 `030`)은 위 쌍과 같은 소자다(상태 3 = P, 0 = 지움). 다섯 간격마다 도구 `result.dvth`와 행 `dvth`의 차를 구하고, 차의 절댓값 최대가 `SM4_2_LIMIT` = 2 × SM3-1a 한도(5e-5 V) = 1e-4 V 이하여야 한다. 도구 V_th는 셀 읽기(목표 풀이)이고 M2 값은 gate 스윕 보간이라 읽기 − 스윕 차(SM3-1a)가 두 V_th에 따로 들어간다. 그 차가 쌍 둘에서 반대로 가는 최악을 더해 한도를 2배로 잡았다.
