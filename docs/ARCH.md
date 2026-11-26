# ARCH

코드·데이터·흐름의 지금 구조. 길을 찾는 데 필요한 것만 적고, 조율 값(수치·상한)과 지난 경위는 적지 않는다.

지금은 뼈대와 라이브러리 검증 시험(`tests/libs/`)만 있다: 레이어별 패키지, `engine.load_devsim()`(고정 버전·수학 라이브러리 확인), `sim` 명령 자리, 구조 파일 형식 초안(`examples/diode1d.yaml`). 아래는 1단계부터 채워 갈 배치이고, 코드가 생기면 실제 구조로 고친다.

## 흐름

```
구조.yaml → structure(검증·메쉬) → physics(모델 조립) → run(바이어스 램프·스윕)
          → results(공통 형식·파라미터 추출) → verify(카드) → report(report.html)
```

## 배치

| 경로 | 맡는 일 |
|---|---|
| `src/opentcad/cli.py` | `sim` 명령(run, check, batch) |
| `src/opentcad/engine/` | DEVSIM 불러오기(수학 라이브러리 확인), 고정 버전 확인 |
| `src/opentcad/structure/` | YAML 스키마·검증, 1D·2D 내장 메셔, 3D Gmsh |
| `src/opentcad/physics/` | 모델 카탈로그(켜기·끄기), 모델별 모듈과 그 옆의 유도 노트(`<모델>.md`), 파라미터와 출처 |
| `src/opentcad/run/` | 바이어스 램프, 스텝 축소 재시도, 스윕·배치, 점마다 반복·잔차 기록 |
| `src/opentcad/results/` | 1D·2D·3D 공통 결과 형식, Vth·SS·DIBL·Ion/Ioff 추출 |
| `src/opentcad/verify/` | 검증 카드(KCL, 열평형, 해석식, 차원 간 일치, 메쉬 수렴) |
| `src/opentcad/report/` | 단일 오프라인 HTML 리포트 |
| `src/opentcad/refsolver/` | 1D 참조 솔버(numpy/scipy만)와 유도 노트(`derivation.md`) |
| `examples/` | 1D 다이오드, 2D MOSFET, 3D 나노시트 구조 파일 |
| `tests/` | 단계별 완료 기준을 재는 테스트 |
| `tests/libs/` | 스펙이 기대는 DEVSIM·Gmsh 능력을 확인하는 시험(라이브러리 버전을 바꿀 때 먼저 돌린다) |
| `docs/testing.md` | 단계별 판정 기준: 기준 소자, 추출 방법, 해석 기준값, 비교 방법과 허용 오차 |
| `AGENTS.md` | 모든 에이전트의 작업 규칙(`CLAUDE.md`는 이것을 불러온다) |
| `.omo/omo.jsonc` | OMO 워커의 프로젝트 설정: Opus 5.5·Sonnet 5.5만 쓰는 모델 배정 |
| `docs/research/omo-workflow.md` | OMO 워커 운용: 역할, 모델 배정, 계획→실행 흐름, 주의 |
| `NOTICE` | DEVSIM 출처 표기 |

## 경계

- 물리 모델은 `physics/`에서만 DEVSIM 식(`node_model`, `edge_model`, `equation`)을 만든다. 다른 레이어는 카탈로그 이름과 파라미터로만 모델을 고른다.
- `refsolver/`는 devsim을 import하지 않는다.
