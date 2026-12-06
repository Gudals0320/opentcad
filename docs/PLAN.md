# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 멀티셀 M6 브리프: 3D DRAM 미니 어레이(5·6단계 3D 위, 32 GB에서 최대 규모 측정, 인접 셀 결합 또는 RowHammer 과도 한 사례). 착수 직전에 선형 풀이 콜백 시제품(MKL Pardiso 콜백 → out-of-core → 잔차 감시)을 한다

## 다음

- 멀티셀 M5 뒤 후보(사람이 고른다): 스트링 시퀀스(이웃 셀 프로그램 간섭), 비국소 WKB(원통 곡률·게이트 끝 전계), 정공 터널링·트랩 점유(소거 판정)

## 열린 결정

- 배치 스케줄 재측정: meshcheck 배치 전후(1.117배 느림, 원인 못 가름)를 전·후 번갈아 두 번씩, 다른 프로세스 CPU를 함께 기록하며 다시 잰다
- density gradient 역방향 수렴: 판정 밖 진단이다. 보장할지 정한다
- 급접합 모서리 메쉬 연구: S4-3 반분 차가 x·y 두 축에서 비슷하게 온다. 접합 모서리 국소 세분을 언제 볼지 정한다
- 4a 열린 후속 S35(batch-extract 오류의 L cm 표기)·S40(sim batch KeyboardInterrupt CLI 시험): 인계만 했다. 다룰지 정한다
- 6단계 단채널 목표 수치: S6-2는 건전성만 본다. 실제 소자에 맞춘 Ion·SS 목표를 둘지 정한다
- 6단계 단채널 배치 리포트 다시 만들기: 다음 단채널 판정 때(사람 결정). 지금 리포트는 FinFET을 판정 못 함으로 보인다(판정은 −0.2 V 재실행으로 통과)
- 후속 묶음 후보(막지 않음): 비공개 이름 import 둘(`tests/test_batch_spec.py` `_mosfet_conditions`, `tests/test_report_mosfet.py` `_summary`)과 `validate.py`의 `_LENGTH_REL_TOL` 별칭. 멀티셀에서 남은 것: H-10b의 "gate = from 열평형 실패" 경로는 단위 시험만 있다, B′는 통과 6 V에서만 실측했다, 250줄 넘는 모듈 분리(run/device.py·runner.py·structure/validate.py·geometry.py·verify/cards_mosfet.py, 배치 모듈 structure/batch.py·results/batch.py·report/batch.py), 코드 주석의 `.omo/records` 포인터(커밋하지 않는 기록), trap 표 375 px·간섭 표 1280 px 가로 스크롤, `tests/_devsim_src._checkout`이 `.git`만 보고 캐시를 믿는다. M3에서 남은 것: 재시작 가속(WL 6 셀당 264 s 가운데 재시작 55.0 %, V_read 셋 25.8 %, 목표 풀이 16.5 %, `run/target.md` 표 T-4), batch-extract.json이 없을 때 pattern·read_check 절이 'batch-extract.json을 읽지 못함: batch-extract.json이 없다'로 같은 말을 되풀이한다, `tests/multicell/test_sm3.py`(232줄)를 SM3-1과 SM3-2/3로 나누기, pytest 9.2 + pytest-xdist 3.8에서 xdist_group이 적용되지 않아 test_sm3.py는 시험 정의 순서로 두 배치를 두 워커에 보낸다(올릴 때 다시 본다, 결과는 배정과 무관). M4에서 남은 것: `tools/evaluate.py`가 `results.batch_pattern` 비공개 함수 셋을 import한다(공개하거나 파서를 옮긴다), 시간 어림 식 TL-5에 V_read 항이 없다(+40 %)·WL ≥ 6에서 ±40 %, `batch.task_memory_gib`가 원통 스트링에서 실측의 약 2배다. M5에서 남은 것: FN 층 규칙(`verify.analytic.fn_stack_from_meta`·`fn_v0`)을 run/runner.py가 import한다(physics로 옮긴다), op 끝 Σλ 계산이 extraction·cards 두 곳에 있다. 다음 묶음에 넣을지 정한다
- 도구 메모리 어림 > 4 GiB 입력 정책: 지금은 `warnings`의 `memory_estimate`만 단다(사람 결정 "범위 전체 허용"). 거부할지, jobs를 낮출지 정한다
- strict 함수 호출용 스키마 사본: Claude strict 도구 정의는 minimum·maximum·multipleOf를 못 쓴다. 그것을 뺀 사본을 낼지 정한다(범위는 도구가 다시 검사한다)
- 기본 묶음 시간: 예산 60 s 언저리에서 회차마다 ±5 s 흔들린다(M3 뒤 진단 끝 2084개 중앙값 63.51 s, 기준 2042개 69.07 s, 같은 기계에서 번갈아 3회. M3 끝에서는 +3.36 s였다가 귀속 실행에서 부호가 뒤집혔다). M1에서 늘어난 몫(f6a4c39 대비 +7.27 s)은 귀속하지 못했다. 직렬 `--durations` 대조로 귀속할지, `--dist worksteal`(−4.0 s, 채택 기준 5 s 못 미침, `docs/experiments/devsim-parallel.md`)을 다시 잴지 정한다
