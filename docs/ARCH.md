# ARCH

코드·데이터·흐름의 지금 구조. 길을 찾는 데 필요한 것만 적고, 조율 값(수치·상한)과 지난 경위는 적지 않는다.

3단계까지 구현되어 있다: 1D·2D 구조 검사, DEVSIM 1D 실행과 2D 내장 메셔 실행, 1D 참조 솔버, 공통 결과 형식(2D 메쉬·extract.json 포함), 파라미터 추출, 장채널 Pao–Sah 계산, 검증 카드 S1-1…S1-8·S3-1…S3-7, report.html(다이오드·MOSFET), DEVSIM 물리를 옮긴 모델 카탈로그(8개)와 조립 API. 3D 자리(Gmsh)는 해당 단계에서 이 배치에 더한다.

## 흐름

```
구조.yaml → structure(검증·메쉬) → physics(모델 조립) → run(바이어스 램프·스윕)
          → results(공통 형식·파라미터 추출) → verify(카드) → report(report.html)
```

run이 results writer로 점마다 저장하고, verify·report는 results reader로 저장된 결과만 읽는다.

## 배치

| 경로 | 맡는 일 |
|---|---|
| `src/opentcad/cli.py` | `sim check`(검사·요약, 2D는 축별 노드 수·최소 간격·최대 이웃비, devsim 안 부름), `sim run`(실행 → 다이오드면 참조 솔버 → 소자별 카드 → 리포트, `--mesh-check`면 이분 반분 하위 실행을 별도 프로세스로 동시에), 종료 코드 0…5(경고 카드는 빼고) |
| `src/opentcad/units.py` | 단위 문자열 해석·표기(`20 nm` ↔ cm), 내부 단위 표 |
| `src/opentcad/engine/` | DEVSIM 불러오기(고정 버전·수학 라이브러리 확인), `set_precision`(extended 켜고 끄기) |
| `src/opentcad/structure/` | `schema.py`(pydantic 스키마), `validate.py`(YAML 읽기·거부 규칙, 축당 노드 수 상한), `doping.py`(노드 도핑), `mesh.py`(DEVSIM 메셔 간격 규칙 복제, 조각 간격 검사, 이분 반분)와 유도 노트 `mesh.md`, `geometry.py`(MOSFET 역할에서 L·t_ox 등 소자 기하). 1D·2D |
| `src/opentcad/physics/` | `models.py`(카탈로그: 모델 이름과 켜기 규칙, `sim check`와 공유), `assemble.py`(`DeviceSpec` → 전위만·드리프트-확산 단계를 원본 예제와 같은 순서로 조립), `params.py`(재료값과 출처, 켜진 모델의 파라미터만), 모델 모듈 `poisson`·`continuity`·`srh`·`mobility_constant`·`klaassen`·`element_continuity`·`philips_surface`·`velocity_saturation`·`current_direction`·`contacts`·`interfaces`와 식 도우미 `model_create`, 모듈마다 옆의 유도 노트 `<모델>.md` |
| `src/opentcad/run/` | `device.py`(DEVSIM 1D 소자, 2D는 명시 노드 메쉬·공기 두르기·빈 전극 검사), `sweep.py`(바이어스 격자·구간 간격, 고정 바이어스 램프, 스텝 반분 재시도), `extract.py`(점별 필드·전류·solve 기록), `runner.py`(열평형 → 고정 바이어스 → 스윕, 2D 필드 저장 점 선택, engine.log, 결과 쓰기) |
| `src/opentcad/results/` | `writer.py`·`reader.py`(공통 결과 형식 쓰기·읽기, `load_run`, 하위 실행 등록 `register_child`), `extraction.py`(§0.8 V_th·SS·g_m 이동도·최대 g_m 외삽·DIBL·Ion/Ioff 순수 함수, 쓴 점 번호를 함께 돌려줌)와 형식 명세 `format.md`(2D, extract.json) |
| `src/opentcad/verify/` | `compare.py`(점별 비교·덮개), `analytic.py`(짧은 다이오드 식), `reference.py`(참조 솔버 실행 `ref/`·`ref-fine/`), `card.py`(공용 `Card`·severity·해당 없음·판정 못 함), `cards.py`(카드 S1-1…S1-8, verify.json), `cards_mosfet.py`(카드 S3-1…S3-7, 전제 P1…P5) |
| `src/opentcad/report/` | `figures.py`(matplotlib SVG 그림), `figures_mosfet.py`(Id–Vg·g_m·2D 단면 맵), `html.py`(단일 오프라인 report.html, 소자 종류별 절과 경고 카드) |
| `src/opentcad/paosah/` | 장채널 1D MOS Pao–Sah 정밀 계산(numpy/scipy만): `mos1d.py`와 유도 노트 `derivation.md`. S3-1·S3-6 기준값과 S3-7 재현 |
| `src/opentcad/refsolver/` | 1D 참조 솔버(numpy/scipy만): `params`, `mesh`, `device`, `bernoulli`, `equations`(box + SG), `newton`, `solve`, `terminal`(재결합 적분 단자 전류)와 유도 노트 `derivation.md` |
| `examples/` | 1D 다이오드, 2D MOSFET, 3D 나노시트 구조 파일 |
| `tests/` | 단계별 완료 기준을 재는 테스트 |
| `tests/stage2/` | 2단계 비교: 예제마다 원본 `python_packages`(O)와 `physics.assemble`(N)을 하위 프로세스로 돌려 S2-1…S2-4와 조립 구조 등가를 본다. MOS 두 예제는 slow |
| `tests/stage3/` | 3단계 판정: 기준 소자 `examples/mosfet2d.yaml`을 세션에서 한 번 돌려 S3 카드를 판정(marker `slow`, `--mesh-check` 실행은 `meshcheck`). 기본 묶음의 스모크·tiny 구조는 `tests/data/stage3/` |
| `tests/data/stage1_baseline/` | 1단계 결과 고정본(1단계 불변 시험의 기준) |
| `tests/libs/` | 스펙이 기대는 DEVSIM·Gmsh 능력을 확인하는 시험(라이브러리 버전을 바꿀 때 먼저 돌린다) |
| `docs/testing.md` | 단계별 판정 기준: 기준 소자, 추출 방법, 해석 기준값, 비교 방법과 허용 오차 |
| `AGENTS.md` | 모든 에이전트의 작업 규칙(`CLAUDE.md`는 이것을 불러온다) |
| `.omo/omo.jsonc` | OMO 워커의 프로젝트 설정: 모델 배정(Claude 지휘·구현, GPT-6.2 검토)과 동시 실행 수 |
| `docs/research/omo-workflow.md` | OMO 워커 운용: 역할, 모델 배정, 계획→실행 흐름, 주의 |
| `NOTICE` | DEVSIM 출처 표기 |

## 경계

- 물리 모델은 `physics/`에서만 DEVSIM 식(`node_model`, `edge_model`, `equation`)을 만든다. 다른 레이어는 카탈로그 이름과 파라미터로만 모델을 고른다.
- `refsolver/`와 `paosah/`는 numpy/scipy(와 math)만 import한다(devsim도, 다른 opentcad 모듈도 부르지 않는다).
- `results`(`extraction` 포함)·`verify`·`report`·`structure`(`mesh` 포함)·`units`·`paosah`와 `physics`의 모든 모듈은 devsim 없이 import된다. DEVSIM 호출은 `engine`, `physics` 모델 모듈의 함수 안(`engine.load_devsim()`으로), `run`에만 있다. `src/`는 DEVSIM `python_packages`를 import하지 않는다. `tests/test_smoke.py`가 이 경계를 검사한다.
