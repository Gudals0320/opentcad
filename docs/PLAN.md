# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 멀티셀 M1 실행(OMO mass-ulw, 계획 `.omo/plans/mc-m1.md`, 실행 둘, 판 레인 "opentcad multicell"): 축대칭 2D 단일 전하 트랩 셀. 원통 좌표(노드 부피는 자체 계산), Si3N4·고정 전하 상자, 판정 SM1-1–SM1-4

## 다음

- 멀티셀 트랙 나머지: NAND 스트링 정전기 → 패턴 배치 → 도구 호출 데모 → 동작 동역학 → 3D DRAM 미니 어레이. M1–M5는 지금 직접 풀이로 충분하고, M6 착수 직전에 선형 풀이 콜백 시제품(MKL Pardiso 콜백 → out-of-core → 잔차 감시)을 한다

## 열린 결정

- 배치 스케줄 재측정: meshcheck 배치 전후(1.117배 느림, 원인 못 가름)를 전·후 번갈아 두 번씩, 다른 프로세스 CPU를 함께 기록하며 다시 잰다
- density gradient 역방향 수렴: 판정 밖 진단이다. 보장할지 정한다
- 급접합 모서리 메쉬 연구: S4-3 반분 차가 x·y 두 축에서 비슷하게 온다. 접합 모서리 국소 세분을 언제 볼지 정한다
- 4a 열린 후속 S35(batch-extract 오류의 L cm 표기)·S40(sim batch KeyboardInterrupt CLI 시험): 인계만 했다. 다룰지 정한다
- 6단계 단채널 목표 수치: S6-2는 건전성만 본다. 실제 소자에 맞춘 Ion·SS 목표를 둘지 정한다
- 6단계 단채널 배치 리포트 다시 만들기: 다음 단채널 판정 때(사람 결정). 지금 리포트는 FinFET을 판정 못 함으로 보인다(판정은 −0.2 V 재실행으로 통과)
- 시험 정리(막지 않음): 남은 비공개 이름 import 둘(`tests/test_batch_spec.py` `_mosfet_conditions`, `tests/test_report_mosfet.py` `_summary`)과 `validate.py`의 `_LENGTH_REL_TOL` 별칭. 다음 묶음에 넣을지 정한다
- 기본 묶음 `--dist worksteal`: −4.0 s로 채택 기준 5 s에 못 미쳐 두지 않았다(`docs/experiments/devsim-parallel.md`). 회차를 늘려 다시 잴지 정한다
