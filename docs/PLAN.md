# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 6단계 실행(계획 `.omo/plans/m6-nano.md`, 사람 승인, 실행 다섯): 6a devsim_3dmos cubit01 같은 메쉬 S2(bulk no-hfs), 3D 상자 영역 메쉬로 GAA·FinFET, 3D density gradient(edge 부피 계수 모든 차원 0.5로 고침, 2D 포함, S4-5 DG 재판정), S6-1…S6-4

## 다음

- 6단계 실행: FinFET·GAA 나노시트, 양자 보정
- 7단계(선택): 엔진 수준 확장
- 멀티셀 트랙(위 단계와 별도, 판 레인 "opentcad multicell"): 축대칭 2D 메모리 셀 → NAND 스트링 정전기 → 패턴 배치 → 도구 호출 데모 → 동작 동역학 → 3D DRAM 미니 어레이(`docs/research/multicell.md`)

## 열린 결정

- 배치 스케줄 재측정: meshcheck 배치 전후(1.117배 느림, 원인 못 가름)를 전·후 번갈아 두 번씩, 다른 프로세스 CPU를 함께 기록하며 다시 잰다
- density gradient 역방향 수렴: 판정 밖 진단이다. 보장할지 정한다
- 급접합 모서리 메쉬 연구: S4-3 반분 차가 x·y 두 축에서 비슷하게 온다. 접합 모서리 국소 세분을 언제 볼지 정한다
- 4a 남은 후속(막지 않음): 배치 리포트의 report_error 까닭·실패 자식 링크, 목록의 절대 자식 경로·파일 교체 KeyError, cli FileExistsError 범위, DEVSIM 직접 시험 하네스의 스레드 설정, 직렬 기본 묶음 약 165 s(`.atrium/records/omo-m4a-exec-u6ad4b4/m4a-evidence-summary.md`). 6단계와 함께 고칠지 정한다
- 5단계 남은 후속(막지 않음): 배치 리포트 `_interface_profile`과 `figures_mosfet.cross_section`의 `gate_region` 키 처리(맨 키 읽기, 메쉬에 없는 이름이면 KeyError), runner가 `enable_cbwr` 반환값을 쓰지 않음, `MshInfo.n_elements`가 영역 요소만 셈(`.atrium/records/omo-m5-exec-u6830e2/m5-3d-docs.md` "인계 노트"). 6단계와 함께 고칠지 정한다
- 리포트 375 px에서 카드 표 '제목' 칸 줄바꿈: 고칠지 정한다
- 마커 설명의 시간(pyproject `markers`): meshcheck 지금 문구(S3-5 약 97분, S4-3 동시 6 약 62분)를 최근 측정(S3-5 약 58분, S4-3 동시 3 약 83분, 전체 약 2시간 20분)으로 고칠지, slow 설명의 S5 "약 1시간"을 실측 약 36분으로 고칠지 정한다
- 멀티셀 트랙을 언제, 어느 단계 뒤에 시작할지와 그 실행 시간 어림: 진행을 보고 정한다
- 6단계 단채널 목표 수치: DEVSIM 결과가 나온 뒤 정한다
