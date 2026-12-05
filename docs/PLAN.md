# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 멀티셀 M3 뒤 진단(M4 전, 사람 결정): 읽기 전압의 스트링 전류(읽기 solve에 V_read 풀이를 더한다)와 WL 6 × 상태 2 패턴 분포(64패턴·셀 384개, jobs 2 약 10시간). 브리프를 쓴다. M3(셀 읽기 목표 풀이, WL 3 × 상태 4 패턴 배치, SM3)는 끝났다

## 다음

- 멀티셀 M4 브리프(M3 뒤 진단을 보고)
- 멀티셀 트랙 나머지: 도구 호출 데모 → 동작 동역학 → 3D DRAM 미니 어레이. M1–M5는 지금 직접 풀이로 충분하고, M6 착수 직전에 선형 풀이 콜백 시제품(MKL Pardiso 콜백 → out-of-core → 잔차 감시)을 한다

## 열린 결정

- 배치 스케줄 재측정: meshcheck 배치 전후(1.117배 느림, 원인 못 가름)를 전·후 번갈아 두 번씩, 다른 프로세스 CPU를 함께 기록하며 다시 잰다
- density gradient 역방향 수렴: 판정 밖 진단이다. 보장할지 정한다
- 급접합 모서리 메쉬 연구: S4-3 반분 차가 x·y 두 축에서 비슷하게 온다. 접합 모서리 국소 세분을 언제 볼지 정한다
- 4a 열린 후속 S35(batch-extract 오류의 L cm 표기)·S40(sim batch KeyboardInterrupt CLI 시험): 인계만 했다. 다룰지 정한다
- 6단계 단채널 목표 수치: S6-2는 건전성만 본다. 실제 소자에 맞춘 Ion·SS 목표를 둘지 정한다
- 6단계 단채널 배치 리포트 다시 만들기: 다음 단채널 판정 때(사람 결정). 지금 리포트는 FinFET을 판정 못 함으로 보인다(판정은 −0.2 V 재실행으로 통과)
- 후속 묶음 후보(막지 않음): 비공개 이름 import 둘(`tests/test_batch_spec.py` `_mosfet_conditions`, `tests/test_report_mosfet.py` `_summary`)과 `validate.py`의 `_LENGTH_REL_TOL` 별칭. 멀티셀에서 남은 것: H-10b의 "gate = from 열평형 실패" 경로는 단위 시험만 있다, B′는 통과 6 V에서만 실측했다, 250줄 넘는 모듈 분리(run/device.py·runner.py·structure/validate.py·geometry.py·verify/cards_mosfet.py, 배치 모듈 structure/batch.py·results/batch.py·report/batch.py), 코드 주석의 `.omo/records` 포인터(커밋하지 않는 기록), trap 표 375 px·간섭 표 1280 px 가로 스크롤, `tests/_devsim_src._checkout`이 `.git`만 보고 캐시를 믿는다. M3에서 남은 것: 셀 읽기 시간 대부분이 셀마다 재시작이다(셀당 약 85 s, WL 6 진단 비용을 좌우), batch-extract.json이 없을 때 pattern·read_check 절이 'batch-extract.json을 읽지 못함: batch-extract.json이 없다'로 같은 말을 되풀이한다, `tests/multicell/test_sm3.py`(232줄)를 SM3-1과 SM3-2/3로 나누기, pytest 9.2 + pytest-xdist 3.8에서 xdist_group이 적용되지 않아 test_sm3.py는 시험 정의 순서로 두 배치를 두 워커에 보낸다(올릴 때 다시 본다, 결과는 배정과 무관). 다음 묶음에 넣을지 정한다
- 기본 묶음 시간: 예산 60 s 언저리에서 회차마다 ±5 s 흔들린다(멀티셀 M3 끝 496d4cd 2042개 중앙값 71.70 s, M2 끝 e5ba691 1927개 68.34 s, 같은 기계에서 번갈아 3회. 같은 조건 `--durations` 귀속 실행은 75.55 s 대 64.94 s로 부호가 뒤집혔다). M1에서 늘어난 몫(f6a4c39 대비 +7.27 s)은 귀속하지 못했다. 직렬 `--durations` 대조로 귀속할지, `--dist worksteal`(−4.0 s, 채택 기준 5 s 못 미침, `docs/experiments/devsim-parallel.md`)을 다시 잴지 정한다
