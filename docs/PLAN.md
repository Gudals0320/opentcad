# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 멀티셀 M3(스트링 읽기와 패턴 배치: 64개 이상 패턴에서 셀별 V_th·ΔV_th 분포, 병렬 결과 = 순차 결과) 브리프: head가 쓰고 OMO ulw-plan이 계획한다. M2 자식 비용(WL 5 약 11분, WL 8 약 16분, 자식 최대 3.5 GiB)이면 64 패턴 스윕이 수 시간이라 V_th 목표 풀이(`docs/research/multicell.md` 5절, 2D에서 7.7배)를 먼저 본다

## 다음

- 멀티셀 트랙 나머지: 도구 호출 데모 → 동작 동역학 → 3D DRAM 미니 어레이. M1–M5는 지금 직접 풀이로 충분하고, M6 착수 직전에 선형 풀이 콜백 시제품(MKL Pardiso 콜백 → out-of-core → 잔차 감시)을 한다

## 열린 결정

- 배치 스케줄 재측정: meshcheck 배치 전후(1.117배 느림, 원인 못 가름)를 전·후 번갈아 두 번씩, 다른 프로세스 CPU를 함께 기록하며 다시 잰다
- density gradient 역방향 수렴: 판정 밖 진단이다. 보장할지 정한다
- 급접합 모서리 메쉬 연구: S4-3 반분 차가 x·y 두 축에서 비슷하게 온다. 접합 모서리 국소 세분을 언제 볼지 정한다
- 4a 열린 후속 S35(batch-extract 오류의 L cm 표기)·S40(sim batch KeyboardInterrupt CLI 시험): 인계만 했다. 다룰지 정한다
- 6단계 단채널 목표 수치: S6-2는 건전성만 본다. 실제 소자에 맞춘 Ion·SS 목표를 둘지 정한다
- 6단계 단채널 배치 리포트 다시 만들기: 다음 단채널 판정 때(사람 결정). 지금 리포트는 FinFET을 판정 못 함으로 보인다(판정은 −0.2 V 재실행으로 통과)
- 후속 묶음 후보(막지 않음): 비공개 이름 import 둘(`tests/test_batch_spec.py` `_mosfet_conditions`, `tests/test_report_mosfet.py` `_summary`)과 `validate.py`의 `_LENGTH_REL_TOL` 별칭. 멀티셀에서 남은 것: H-10b의 "gate = from 열평형 실패" 경로는 단위 시험만 있다, B′는 통과 6 V에서만 실측했다, 250줄 넘는 모듈 분리(run/device.py·runner.py·structure/validate.py·geometry.py·verify/cards_mosfet.py, 배치 모듈 structure/batch.py·results/batch.py·report/batch.py), 코드 주석의 `.omo/records` 포인터(커밋하지 않는 기록), trap 표 375 px·간섭 표 1280 px 가로 스크롤, `tests/_devsim_src._checkout`이 `.git`만 보고 캐시를 믿는다. 다음 묶음에 넣을지 정한다
- 기본 묶음 시간: 예산 60 s 언저리에서 회차마다 ±5 s 흔들린다(멀티셀 M2 끝 7735909 중앙값 60.2 s, 직전 3923046 66.6 s, 같은 기계에서 번갈아 3회). M1에서 늘어난 몫(f6a4c39 대비 +7.27 s)은 귀속하지 못했다. 직렬 `--durations` 대조로 귀속할지, `--dist worksteal`(−4.0 s, 채택 기준 5 s 못 미침, `docs/experiments/devsim-parallel.md`)을 다시 잴지 정한다
