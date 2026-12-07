# ARCH

코드·데이터·흐름의 지금 구조. 길을 찾는 데 필요한 것만 적고, 조율 값(수치·상한)과 지난 경위는 적지 않는다.

6단계까지 구현되어 있다: 1D·2D·3D 구조 검사, DEVSIM 1D 실행과 2D 내장 메셔 실행, Gmsh 메쉬(2D 단면, 3D Kuhn 사면체) 실행과 3D 실행의 MKL CBWR, 1D 참조 솔버, 공통 결과 형식(2D 메쉬·extract.json 포함), 파라미터 추출, 장채널 Pao–Sah 계산, 검증 카드 S1-1…S1-8·S3-1…S3-7, report.html(다이오드·MOSFET), L 스윕 배치 실행(프로세스 풀)과 배치 카드 S4-1…S4-3·배치 리포트, 모델 카탈로그(DEVSIM 물리 8개, 확장 모델 다섯)와 조립 API, 켬·끔 비교 배치(S4-4·S4-5), 3D = 2D × 폭 비교 배치(S5-1…S5-4), 3D 상자 모드 GAA 나노시트·FinFET과 나노 배치(S6-1…S6-4), 멀티셀 M1(원통 좌표 2D, Si3N4·절연체 고정 전하, 실행 카드 SM1-2, 갇힌 전하 배치와 배치 카드 SM1-1·SM1-3)과 M2(접합형 NAND 스트링 생성기, 스트링 기하와 통과 WL 계단 재시작 B′, 간섭 배치와 배치 카드 SM2-1a…SM2-3)과 M3(셀 읽기 목표 풀이, 셀 패턴 배치와 V_th 분포·마진, 배치 카드 SM3-1a·SM3-1b·SM3-2)과 M3 뒤 진단(셀 읽기 V_read 전류 `read.at`, 패턴 분포)과 M4(도구 호출 `opentcad.tools`의 `evaluate_interference`·`evaluate_pattern`·`describe`, `sim tool`, 입력 캐시, 스크립트 에이전트 `examples/agent/`)과 M5(국소 FN 터널링·준정적 Heun 전하 적분, 동작 시퀀스 `sequence`, 카드 SM5-1…SM5-3).

## 흐름

```
구조.yaml → structure(검증·메쉬) → physics(모델 조립) → run(바이어스 램프·스윕)
          → results(공통 형식·파라미터 추출) → verify(카드) → report(report.html)
목록.yaml → structure/batch(자식 나누기) → batch(프로세스 풀, 자식마다 pipeline) → results/batch → verify(배치 카드 S4·S5·S6·SM1·SM2·SM3) → report/batch
도구 입력 JSON → tools(검사·캐시) → batch(셀 읽기 자식) → 결과 JSON
```

run이 results writer로 점마다 저장하고, verify·report는 results reader로 저장된 결과만 읽는다.

## 배치

| 경로 | 맡는 일 |
|---|---|
| `src/opentcad/cli.py` | `sim check`(검사·요약, 2D는 축별 노드 수·최소 간격·최대 이웃비, devsim 안 부름), `sim run`(실행 → 다이오드면 참조 솔버 → 소자별 카드 → 리포트, `--mesh-check`면 이분 반분 하위 실행을 별도 프로세스로 동시에), `sim batch`(`--jobs`·`--threads`·`--mesh-check`), `sim tool`(`--list`는 `tools/schema.json` 바이트, `<이름> --json`은 stdout에 JSON 한 줄, devsim은 평가 때만 부른다), 종료 코드 0…5(경고 카드는 빼고) |
| `src/opentcad/pipeline.py` | 실행 하나의 사슬(실행 → 참조 솔버 → 카드 → 리포트, mesh-half 수거) |
| `src/opentcad/batch.py` | 배치 실행: (이름, 구조, 원문) 목록 API, 프로세스 풀, 자식 실패 기록, batch.json. 작업은 반도체 노드 수가 큰 것부터 띄운다(LPT, 원통·전하 2D와 3D 상자는 모든 영역 노드 수). `--threads`가 없으면 자식이 뜨고 끝날 때마다 도는 자식끼리 코어 예산을 다시 나누고, 자식은 solve 직전에 공유 값(`multiprocessing.Value`)을 읽어 `threads_available`만 바꾼다 |
| `src/opentcad/units.py` | 단위 문자열 해석·표기(`20 nm` ↔ cm), 내부 단위 표 |
| `src/opentcad/engine/` | DEVSIM 불러오기(고정 버전·수학 라이브러리 확인), `set_precision`(extended 켜고 끄기), 모델 평가 스레드·MKL 설정(1D·2D MKL 1, 3D는 MKL 계산 전 `enable_cbwr`와 스레드 몫이라 새 프로세스에서 돈다) |
| `src/opentcad/structure/` | `schema.py`(pydantic 스키마), `validate.py`(YAML 읽기·거부 규칙, 축당 노드 수 상한), `doping.py`(노드 도핑), `mesh.py`(DEVSIM 메셔 간격 규칙 복제, 조각 간격 검사, 이분 반분)와 유도 노트 `mesh.md`, `geometry.py`(MOSFET 역할에서 L·t_ox·W_eff 등 소자 기하, 수직 gate 셀, 스트링의 선택 WL L과 WL 목록 `word_lines`, 절연체-절연체 계면 목록), `charge.py`(절연체 고정 전하 상자의 노드 값, 노드 box 겹침 가중), `batch.py`(배치 목록 읽기·거부 규칙, `width_compare`, 나노 판정 짝 `nano:`, 간섭 목록 `interference:`), `gmsh_mesh.py`(Gmsh transfinite 단면, z 층 Kuhn 순서 사면체, 상자 메쉬 포함 msh 2.2 쓰기)와 유도 노트 `gmsh_mesh.md`, `box_mesh.py`(상자 모드: 텐서 격자 칸 → 영역, 칸마다 Kuhn 사면체 여섯, 면 전극). 1D·2D·3D(2D 원통은 `coordinates`와 전하 상자 `charges`, 3D 늘이기는 x–y 단면 규칙 + 최상위 `z`, 상자는 x·y·z 상자 `boxes`와 면 전극 `faces`) |
| `src/opentcad/multicell/` | `string.py`(접합형 NAND 스트링 생성기: `CellTemplate`·`StringRule`·`MACARONI`, 대칭 사다리 z 메쉬 `z_mesh_lines`, 대칭 접합, 감쇠 길이 `decay_length`, V_th 어림 `vth_estimate`·`sweep_window`, `string_structure`·`write_string_batch`), `patterns.py`(셀 상태 `STATES`·패턴 코드·판정 64·부분 목록 `SEQ`, 패턴·읽기 대조 목록 생성, `pattern_rule(at=...)`·`StringRule.at`이 읽기 자식에 V_read 목록을 흘린다(식 S11, 자식 이름 `-vread-`))와 노트 `string.md`(식 S1–S8·S10a·S10b, 어림 대 시뮬 대조표, 패턴 분포 표 P-1–P-4). structure 위에 있고 physics.params·verify.analytic을 쓰며 devsim을 import하지 않는다 |
| `src/opentcad/tools/` | 에이전트·스크립트가 부르는 도구 셋: `models.py`(입력·출력 pydantic 모델, `describe`), `errors.py`(오류 코드·한국어 까닭), `evaluate.py`(입력 검사 → 자식 → `batch.run_batch` → 출력 봉투), `cache.py`(`<out>/_tools/<도구>/<key16>/`, 키 식 TL-2, 잠금), `schema.json`(`python -m opentcad.tools --write-schema`·`--check`)과 노트 `tools.md`(식 TL-1–TL-5, 실측 표 TL-6). multicell·structure·batch 위에 있다 |
| `src/opentcad/physics/` | `models.py`(카탈로그: 모델 이름·차원과 켜기 규칙, `sim check`와 공유), `assemble.py`(`DeviceSpec` → 전위만·드리프트-확산 단계를 원본 예제와 같은 순서로 조립), `params.py`(재료값과 출처, 켜진 모델의 파라미터만, 절연체 SiO2·Si3N4), `fn_tunneling.py`(국소 FN 터널링 식 F1–F4, 준정적 Heun 전하 적분 도우미 식 F6, 원통 1D 해석 모델 `CylStack` 식 F7, devsim 없는 순수 함수, 노트 `fn_tunneling.md`), `cylindrical.py`(원통 2D: Pappus 노드 부피를 계산해 넣고 DEVSIM 원통 EdgeCouple·SurfaceArea와 영역 파라미터를 잇는다), 모델 모듈 `poisson`·`continuity`·`srh`·`mobility_constant`·`klaassen`·`element_continuity`·`philips_surface`·`velocity_saturation`·`current_direction`·`contacts`·`interfaces`(반도체-절연체, 반도체-반도체, 절연체-절연체), `poisson`의 절연체 고정 전하 노드 항(`fixed_charge.md`), 확장 모델 `bandgap_narrowing`·`fermi_dirac`·`impact_ionization`·`density_gradient`과 공통 유효 전위 전류 `effective_potential`, 식 도우미 `model_create`, 모듈마다 옆의 유도 노트 `<모델>.md` |
| `src/opentcad/run/` | `device.py`(DEVSIM 1D 소자, 2D 내장 메셔는 명시 노드 메쉬·공기 두르기·빈 전극 검사, Gmsh·상자 경로는 msh 읽기와 기하 검사: box 부피 항등식·전극 측도·EdgeCouple, 상자는 영역 노드 수·계면 삼각형 수도, 원통·전하 2D는 회전체 부피·회전면 넓이·전하 총량 항등식을 run.json `geometry_check`에, 고정 전하는 노드 해 `FixedCharge`로), `sweep.py`(바이어스 격자·구간 간격, 고정 바이어스 램프, 스텝 반분 재시도), `extract.py`(점별 필드·전류·solve 기록), `sequence.py`(동작 시퀀스의 칸 기하: 계면 노드 z 중점 상자, 트랩층 노드 → 칸, 칸 Pappus 부피, 터널 산화막·트랩층 영역 찾기; runner `_Sequence`가 op마다 소자를 새로 조립해(상태 전하를 FixedCharge로) 전위만 gate ramp와 Heun 걸음을 풀고 `<name>.seq.csv`·`<name>.ckpt/<index>.npz`를 쓴다, solve 항목은 sweep·read·sequence 가운데 하나), `target.py`(셀 읽기 목표 풀이: 기울기 외삽 구간 잡기와 secant, ok면 `read.at` 전압으로 ramp해 drain 전류를 읽는다(식 T6), 노트 `target.md`), `runner.py`(3D면 먼저 CBWR, 열평형 → 고정 바이어스 → 스윕, 3D gate 스윕의 음의 시작점은 열평형에서 ramp하고 ramp 점은 쓰지 않음, 원통·전하 2D gate 스윕의 0 아닌 시작점은 0 V 열평형을 점 0으로 저장한 뒤 소자를 다시 조립해 gate = from 열평형에서 시작(스트링은 그 재시작에서 통과 WL을 전위만 단계로 1/4씩 네 번 올림, B′, solver_log `@pass`), 셀 읽기 `read:`는 셀마다 새 소자를 만들어 같은 재시작 뒤 drain ramp와 목표 풀이, 2D 필드 저장 점 선택, engine.log, 결과 쓰기) |
| `src/opentcad/results/` | `writer.py`·`reader.py`(공통 결과 형식 쓰기·읽기, `load_run`, 하위 실행 등록 `register_child`), `extraction.py`(§0.8 V_th·SS·g_m 이동도·최대 g_m 외삽·DIBL·Ion/Ioff 순수 함수, 쓴 점 번호를 함께 돌려줌), `batch.py`(batch.json·batch-extract.json, 폭 비교 추출, 갇힌 전하 추출 kind `trap`: ΔV_th·해석식 비·평면 극한 비, 간섭 추출 kind `interference`: 쌍·간격 묶음·단일 셀(식 S8 직렬 저항 어림)·거울·대칭·중첩), `batch_pattern.py`(패턴 추출 kind `pattern`: 위치×상태 V_th 분포·ΔV_th·인접 상태 마진·거울·중첩, at이 있으면 `vread` 블록(전류 비·판별 수, 식 S11a·S11b)과 `children[].i_read`), `batch_read_check.py`(읽기 대조 추출 kind `read_check`)와 형식 명세 `format.md`(2D, 3D, extract.json, 배치) |
| `src/opentcad/verify/` | `compare.py`(점별 비교·덮개), `analytic.py`(짧은 다이오드 식, Liu ΔV_th·DIBL 참고값, 갇힌 전하 ΔV_th 원통·평면 해석식과 전제 Q1–Q3), `reference.py`(참조 솔버 실행 `ref/`·`ref-fine/`), `card.py`(공용 `Card`·severity·해당 없음·판정 못 함), `cards.py`(카드 S1-1…S1-8, verify.json), `cards_mosfet.py`(카드 S3-1…S3-7, 전제 P1…P5, 상자 P6, 원통·수직 gate 셀 P7), `cards_batch.py`(카드 S4-1…S4-3), `cards_compare.py`(모델 켬·끔 비교 카드 S4-4·S4-5), `cards_width.py`(폭 비교 카드 S5-1…S5-4), `cards_nano.py`(나노 카드 S6-1…S6-4), `cards_multicell.py`(멀티셀 카드 SM1-1·SM1-1d·SM1-3, 간섭 카드 SM2-1a·SM2-1b·SM2-2·SM2-2s·SM2-3과 간격 묶음 규칙 `spacing_groups`, 실행 카드 SM1-2는 `cards.run_cards`가 S3 뒤에 붙인다), `cards_pattern.py`(멀티셀 M3 카드 SM3-1a·SM3-1b·SM3-2), `cards_sequence.py`(동작 시퀀스 카드 SM5-1·SM5-2a·SM5-2b·SM5-3) |
| `src/opentcad/report/` | `figures.py`(matplotlib SVG 그림), `figures_mosfet.py`(Id–Vg·g_m·2D 단면 맵(원통은 r·z 축, 고정 전하가 있으면 FixedCharge 맵, 스트링은 WL gate 구간 선분과 다른 색의 선택 WL), 3D는 z 가운데 x–y 단면과 채널 가로 y–z 단면), `html.py`(단일 오프라인 report.html, 소자 종류별 절과 경고 카드), `batch.py`·`figures_batch.py`·`figures_compare.py`(배치 리포트: L별 표·그림과 Liu 참고값, 모델 비교 절, 폭 비교 절, 나노 절, 갇힌 전하 절, 간섭 절(쌍 표, 간격에 따른 ΔV_th 로그 그림과 SM2 한도선, 단일 셀·거울·대칭·중첩 표), 자식 링크), `batch_pattern.py`·`figures_pattern.py`(셀 패턴 절: 위치별 V_th 그림·상태별 ΔV_th 히스토그램·통계·마진 표, 읽기 대조 절: sweep·order 표) |
| `src/opentcad/paosah/` | 장채널 1D MOS Pao–Sah 정밀 계산(numpy/scipy만): `mos1d.py`와 유도 노트 `derivation.md`. S3-1·S3-6 기준값과 S3-7 재현 |
| `src/opentcad/refsolver/` | 1D 참조 솔버(numpy/scipy만): `params`, `mesh`, `device`, `bernoulli`, `equations`(box + SG), `newton`, `solve`, `terminal`(재결합 적분 단자 전류)와 유도 노트 `derivation.md` |
| `examples/` | 1D 다이오드, 2D MOSFET 구조 파일, `mosfet3d/`(3D MOSFET, 같은 단면 2D Gmsh, 폭 비교 목록 `compare.yaml`), `shortchannel/`(기준 L 스윕 구조 다섯과 `batch.yaml`), `models/`(모델 켬·끔 비교 구조와 `compare.yaml`), `nanosheet/`(GAA L20·L1000·L1000-dg, 판정 목록 `short.yaml`·`long.yaml`), `finfet/`(FinFET L20), `multicell/`(원통 셀: 긴 게이트 `cell-long-*`, 현실 크기 `cell-short-*`, 평면 극한 `planar-*`와 직교 2D, 목록 `trap-long.yaml`·`trap-short.yaml`·`planar.yaml`; 스트링 자식 `string*.yaml` 28개(`make_strings.py`가 씀), 판정 목록 `string-spacing.yaml`·`string-wl5.yaml`, 진단 목록 `string-wl8-cells.yaml`; 읽기 자식 `string*-read-*.yaml`, 목록 `string-read-check.yaml`·`string-patterns.yaml`·`string-patterns-seq.yaml`; V_read 자식·목록 `string1-s30-vread-p`, WL 3 SEQ V_read 목록, WL 6 × 상태 2 `string6-patterns`(V_read 값은 `make_strings.py` 상수)), `agent/`(스크립트 에이전트 `scripted_agent.py`와 결론 스키마 `conclusion.schema.json`, `sim tool`만 부른다) |
| `tests/` | 단계별 완료 기준을 재는 테스트 |
| `tests/stage2/` | 2단계 비교: 예제마다 원본 `python_packages`(O)와 `physics.assemble`(N)을 하위 프로세스로 돌려 S2-1…S2-4와 조립 구조 등가를 본다. MOS 두 예제는 slow |
| `tests/stage3/` | 3단계 판정: 기준 소자 `examples/mosfet2d.yaml`을 세션에서 한 번 돌려 S3 카드를 판정(marker `slow`, `--mesh-check` 실행은 `meshcheck`). 기본 묶음의 스모크·tiny 구조는 `tests/data/stage3/` |
| `tests/stage4/` | 4단계 판정: 기준 L 스윕 배치를 세션에서 한 번 돌려 S4-1·S4-2(slow), S4-3(meshcheck), L 2 µm 자식과 3단계 기준의 바이트 불변. 워커 사이 세션 fixture 공유는 `tests/_shared.py` |
| `tests/stage5/` | 5단계 판정: 폭 비교 배치(`examples/mosfet3d/compare.yaml`)를 세션에서 한 번 돌려 S5-1…S5-4(slow). 기본 묶음의 3D 시험은 3D 실행을 하위 프로세스로 띄운다(CBWR) |
| `tests/stage6a/` | 6a 판정: devsim_3dmos cubit01을 원본 newmodels(O)와 `physics.assemble`(N)로 같은 드라이버(`s6a_drivers.py`)에서 하위 프로세스로 돌려 S2-1…S2-4와 O 충실도(slow) |
| `tests/stage6/` | 6단계 판정: 나노 배치를 세션에서 한 번 돌려 S6-1…S6-4, 3D DG 대조(slow). 기본 묶음의 상자 구조는 `tests/data/stage6/` |
| `tests/multicell/` | 멀티셀 판정(slow, jobs 2): M1 목록 셋으로 SM1-1·SM1-3, M2 `test_sm2.py`(간격·WL 5 목록)로 SM2-1a…SM2-3, `test_sm2_4.py`로 SM2-4, M3 `test_sm3.py`(읽기 대조, 판정 패턴과 부분 목록)로 SM3-1a…SM3-3, `test_vread.py`로 SM3-5(V_read 전류 대 스윕), M4 `test_sm4.py`로 SM4-1·SM4-2(도구 데모, M2 간격 기준 고정본 `tests/data/multicell/m2-spacing/`). 도구 시험(SM4-3, DEVSIM 없음)은 기본 묶음의 `tests/test_tools_models.py`·`test_tools_evaluate.py`·`test_cli_tool.py`·`test_agent_scripted.py`다. 기본 묶음의 원통·전하 작은 구조는 `tests/data/multicell/`, 스트링 생성기 시험은 `tests/test_multicell_string.py` |
| `tests/data/stage6a_baseline/` | 원본 스크립트 흐름 고정본(pandas 격리 환경에서 만든 명령은 그 폴더 README) |
| `tests/data/stage4b_baseline/` | 확장 모델 이전 코드(f536236)로 만든 S4-4 기준 고정본(만든 명령은 그 폴더 README) |
| `tests/data/stage1_baseline/` | 1단계 결과 고정본(1단계 불변 시험의 기준) |
| `tests/libs/` | 스펙이 기대는 DEVSIM·Gmsh 능력을 확인하는 시험(라이브러리 버전을 바꿀 때 먼저 돌린다) |
| `docs/testing.md` | 단계별 판정 기준: 기준 소자, 추출 방법, 해석 기준값, 비교 방법과 허용 오차 |
| `docs/testing-multicell.md` | 멀티셀 트랙 판정 기준(SM 카드). 공통 규칙은 testing.md 0절 |
| `AGENTS.md` | 모든 에이전트의 작업 규칙(`CLAUDE.md`는 이것을 불러온다) |
| `.omo/omo.jsonc` | OMO 워커의 프로젝트 설정: 모델 배정(Claude 지휘·구현, GPT-6.2 검토)과 동시 실행 수 |
| `docs/research/omo-workflow.md` | OMO 워커 운용: 역할, 모델 배정, 계획→실행 흐름, 주의 |
| `NOTICE` | DEVSIM·devsim_density_gradient·devsim_3dmos 출처 표기 |
| `README.md`·`README.ko.md`·`docs/guide/` | 사용자 입구(영어 기본, 한국어판): 설치, 빠른 시작, 구조 파일, 결과·카드 읽기, 따라 하기. 그림은 `docs/images/` |
| `CONTRIBUTING.md`·`CODE_OF_CONDUCT.md`·`SECURITY.md`·`CHANGELOG.md`·`CITATION.cff`·`.github/` | 오픈소스 프로젝트 파일: 기여 안내, 행동 강령, 보안 신고(GitHub 비공개 신고), 변경 기록, 인용 정보, 이슈·PR 템플릿, CI(ubuntu·windows 기본 묶음) |

## 확장 모델

`models.EXTENDED`(S4-4 "모두 끔"의 대상)는 카탈로그 순서로 `velocity_saturation.philips`, `bandgap_narrowing.slotboom`, `statistics.fermi_dirac`, 그리고 아래 세 행이다.

| 이름 | 모듈 | requires | 차원 |
|---|---|---|---|
| `velocity_saturation.philips_fulljac` | `velocity_saturation`: philips 잔차 + 빠진 Eparallel Electrons·Holes 도함수 | `continuity.electron_element` | 2 |
| `impact_ionization.vanoverstraeten` | `impact_ionization`: van Overstraeten–de Man, 매끄러운 E∥J 사영 구동력 | `continuity` | 1, 2 |
| `density_gradient.electron` | `density_gradient`: 전자 Λ_n, 산화막 경계 Garcia-Loureiro, edge 부피는 dim × 내장 EdgeNodeVolume | `continuity` | 1, 2, 3 |

3D(차원 3)는 기본 모델 `poisson`·`continuity`·`srh`·`mobility.constant`·`mobility.klaassen`·`continuity.electron_element`·`continuity.hole_element`(요소 정공 연속, `element_continuity`)와 `density_gradient.electron`만 연다.

켜기 규칙(거부 문구는 카탈로그 순서): R8 `EDGE_ONLY`(BGN·FD·II·DG)는 `continuity.electron_element`와 함께 켜지 않는다(fulljac은 대상 밖). R9 DG는 FD·BGN과 함께 켜지 않는다. R10 BGN은 도핑 없는 반도체를 거부한다. fulljac은 philips와 함께 켜지 않는다(같은 모델의 두 Jacobian). R12 원통 좌표에서는 `models.CYLINDRICAL_MODELS`(poisson·continuity·srh·mobility.constant) 밖의 모델을 거부한다(원통 edge·element 부피를 쓰지 않는다). DG는 조립 전에 영역마다 내장 EdgeNodeVolume이 EdgeCouple·EdgeLength/(2·dim)과 같은지 보고, 다르면(2D 원통 좌표 등) PhysicsError로 거부한다. DG edge 부피는 조립 항등식 시험(`tests/test_physics_dg.py`)이 지킨다.

## 경계

- 물리 모델은 `physics/`에서만 DEVSIM 식(`node_model`, `edge_model`, `equation`)을 만든다. 다른 레이어는 카탈로그 이름과 파라미터로만 모델을 고른다.
- `refsolver/`와 `paosah/`는 numpy/scipy(와 math)만 import한다(devsim도, 다른 opentcad 모듈도 부르지 않는다).
- `results`(`extraction` 포함)·`verify`·`report`·`structure`(`mesh` 포함)·`units`·`paosah`·`tools`와 `physics`의 모든 모듈은 devsim 없이 import된다. tools는 평가 경로에서만 `batch`를 거쳐 DEVSIM을 부르고, `sim tool --list`·`describe`·입력 거부·cache hit은 devsim을 import하지 않는다. DEVSIM 호출은 `engine`, `physics` 모델 모듈의 함수 안(`engine.load_devsim()`으로), `run`에만 있다. `src/`는 DEVSIM `python_packages`를 import하지 않는다. `tests/test_smoke.py`가 이 경계를 검사한다.
