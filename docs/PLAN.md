# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 멀티셀 M2 실행(NAND 스트링 3–8 WL 정전기, 판정 SM2-1…SM2-4): 계획은 `.atrium/records/omo-mc2-plan-u0cb581/mc-m2.md`(할 일 13, 실행 넷: 기반 / 관문·배치·카드·리포트 / slow 판정·진단 / 인계·최종). 사람이 계획과 기본값을 승인했고, OMO mass-ulw가 돌리고 실행마다 head가 검토한다(실행 1–3 승인, 실행 4 인계·최종 진행 중)

## 다음

- 멀티셀 트랙 나머지: 패턴 배치 → 도구 호출 데모 → 동작 동역학 → 3D DRAM 미니 어레이. M1–M5는 지금 직접 풀이로 충분하고, M6 착수 직전에 선형 풀이 콜백 시제품(MKL Pardiso 콜백 → out-of-core → 잔차 감시)을 한다

## 열린 결정

- 배치 스케줄 재측정: meshcheck 배치 전후(1.117배 느림, 원인 못 가름)를 전·후 번갈아 두 번씩, 다른 프로세스 CPU를 함께 기록하며 다시 잰다
- density gradient 역방향 수렴: 판정 밖 진단이다. 보장할지 정한다
- 급접합 모서리 메쉬 연구: S4-3 반분 차가 x·y 두 축에서 비슷하게 온다. 접합 모서리 국소 세분을 언제 볼지 정한다
- 4a 열린 후속 S35(batch-extract 오류의 L cm 표기)·S40(sim batch KeyboardInterrupt CLI 시험): 인계만 했다. 다룰지 정한다
- 6단계 단채널 목표 수치: S6-2는 건전성만 본다. 실제 소자에 맞춘 Ion·SS 목표를 둘지 정한다
- 6단계 단채널 배치 리포트 다시 만들기: 다음 단채널 판정 때(사람 결정). 지금 리포트는 FinFET을 판정 못 함으로 보인다(판정은 −0.2 V 재실행으로 통과)
- 멀티셀 떠 있는 몸체의 시작 규칙(M2·M3): 지금은 예상 V_th − 0.3 V에서 gate 스윕을 시작하고 그 점에서 열평형을 다시 푼다(H-10b). 셀 여럿에서 V_th 목표 풀이로 시작할지, 몸체 접촉을 둘지 M2 계획 전에 정한다
- 추출 범위: `extract_run`은 device gate 스윕만 담는다. 이웃 WL 같은 다른 전극 스윕을 결과에 담을지 M2 계획 전에 정한다
- 후속 묶음 후보(막지 않음): 비공개 이름 import 둘(`tests/test_batch_spec.py` `_mosfet_conditions`, `tests/test_report_mosfet.py` `_summary`)과 `validate.py`의 `_LENGTH_REL_TOL` 별칭. M1에서 남은 것: H-10b의 "gate = from 열평형 실패" 경로는 단위 시험만 있다, 250줄 넘는 모듈 분리(run/device.py·runner.py·structure/validate.py·geometry.py·verify/cards_mosfet.py·배치 모듈), 코드 주석의 `.omo/records` 포인터(커밋하지 않는 기록), trap 표 375 px 가로 스크롤, `tests/_devsim_src._checkout`이 `.git`만 보고 캐시를 믿는다. 다음 묶음에 넣을지 정한다
- 기본 묶음 시간: 멀티셀 M1 뒤 약 64 s로 예산 60 s를 넘는다. f6a4c39 대비 +7.27 s이고, 비싼 원통·전하 시험을 slow로 옮긴 뒤 남은 몫은 귀속하지 못했다(base 측정이 53.9–60.9 s로 흔들림). 직렬 `--durations` 대조로 귀속할지, `--dist worksteal`(−4.0 s, 채택 기준 5 s 못 미침, `docs/experiments/devsim-parallel.md`)을 다시 잴지 정한다
