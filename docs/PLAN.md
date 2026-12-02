# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- v1 후속 묶음 실행(OMO mass-ulw, 계획 `.omo/plans/followup-v1.md`, 실행 둘): R11 풀기, 늘이기 모드 소자 끝 도핑(S5 재판정), 5·6단계 남은 후속, 리포트·마커 문구, 기본 묶음 병렬 분배 조사

## 다음

- 멀티셀 트랙(위 단계와 별도, 판 레인 "opentcad multicell"): 축대칭 2D 메모리 셀 → NAND 스트링 정전기 → 패턴 배치 → 도구 호출 데모 → 동작 동역학 → 3D DRAM 미니 어레이(`docs/research/multicell.md`). M1–M5는 지금 직접 풀이로 충분하고, M6 착수 직전에 선형 풀이 콜백 시제품(MKL Pardiso 콜백 → out-of-core → 잔차 감시)을 한다

## 열린 결정

- 배치 스케줄 재측정: meshcheck 배치 전후(1.117배 느림, 원인 못 가름)를 전·후 번갈아 두 번씩, 다른 프로세스 CPU를 함께 기록하며 다시 잰다
- density gradient 역방향 수렴: 판정 밖 진단이다. 보장할지 정한다
- 급접합 모서리 메쉬 연구: S4-3 반분 차가 x·y 두 축에서 비슷하게 온다. 접합 모서리 국소 세분을 언제 볼지 정한다
- 4a 남은 후속(막지 않음): 브리프 범위 다섯은 HEAD에서 닫힘(471d94c·450d269·6be228c). 남은 S35(batch-extract 오류의 L cm 표기)·S40(sim batch KeyboardInterrupt CLI 시험)과 직렬 기본 묶음 시간은 열린 후속
- 5단계 남은 후속(막지 않음): 배치 리포트 `_interface_profile`과 `figures_mosfet.cross_section`의 `gate_region` 키 처리(맨 키 읽기, 메쉬에 없는 이름이면 KeyError), runner가 `enable_cbwr` 반환값을 쓰지 않음, `MshInfo.n_elements`가 영역 요소만 셈(`.atrium/records/omo-m5-exec-u6830e2/m5-3d-docs.md` "인계 노트"). 후속 묶음에 넣을지 정한다
- 리포트 375 px에서 카드 표 '제목' 칸 줄바꿈: 고칠지 정한다
- 마커 설명의 시간(pyproject `markers`): meshcheck 지금 문구(S3-5 약 97분, S4-3 동시 6 약 62분)를 최근 측정(S3-5 약 58분, S4-3 동시 3 약 83분, 전체 약 2시간 20분)으로 고칠지, slow 설명의 S5 "약 1시간"을 실측 약 36분으로 고칠지 정한다
- 멀티셀 트랙을 언제, 어느 단계 뒤에 시작할지와 그 실행 시간 어림: 진행을 보고 정한다
- 6단계 단채널 목표 수치: S6-2는 건전성만 본다. 실제 소자에 맞춘 Ion·SS 목표를 둘지 정한다
- 6단계 단채널 배치 리포트 다시 만들기: 다음 단채널 판정 때(사람 결정). 지금 리포트는 FinFET을 판정 못 함으로 보인다(판정은 −0.2 V 재실행으로 통과)
- 6단계 남은 후속(막지 않음): 배치 가용 메모리가 커밋 여유를 보지 않음, 늘이기 3D 도핑의 닫힌 끝 비교, `sim check`의 음의 시작 스윕 점 수, 기본 묶음 병렬 차의 xdist 분배, 벽시계 단언 시험, 비공개 이름 import, 단채널 배치 리포트 다시 만들기 등(`.atrium/records/omo-m6-exec-u94daa0/m6-nano-docs.md` "후속"). 후속 묶음에 넣을지 정한다
