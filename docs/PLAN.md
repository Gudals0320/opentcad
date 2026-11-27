# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 4a단계(브리프 준비됨, OMO 계획 시작은 사람 지시 뒤): 실행 가속(DEVSIM `threads_available`, 독립 실행 프로세스 병렬, pytest-xdist), L 스윕 배치 실행과 카드 S4-1…S4-3, 3단계 후속 6건

## 다음

- 4b단계: 확장 모델 넷(밴드갭 축소, Fermi–Dirac, 충돌 이온화, density gradient)과 속도 포화의 켬·끔 비교, 카드 S4-4·S4-5
- 5단계: Gmsh 3D, 3D = 2D × 폭 검증
- 6단계: FinFET·GAA 나노시트, 양자 보정
- 7단계(선택): 엔진 수준 확장
- 멀티셀 트랙(위 단계와 별도, 판 레인 "opentcad multicell"): 축대칭 2D 메모리 셀 → NAND 스트링 정전기 → 패턴 배치 → 도구 호출 데모 → 동작 동역학 → 3D DRAM 미니 어레이(`docs/research/multicell.md`)

## 열린 결정

- 기본 시험 묶음 예산: pytest-xdist를 넣은 뒤 다시 재서 정한다(3단계 끝 직렬 765개 약 129 s)
- 3단계 후속(막지 않음): 극단 입력 경계 사례 6건(V_th 보간 float 동률, 1,200만 점 segments 할당, iv.csv 기록 원자성, 10**400 정수 OverflowError, 손상된 extract.json, 1D step 1e-310 V)과 1,000만 점 시험의 메모리(약 2.1 GB). 목록은 `.atrium/records/omo-m3-exec-uc28bdc/summary.md`. 언제 고칠지 정한다
- 멀티셀 트랙을 언제, 어느 단계 뒤에 시작할지: 진행을 보고 정한다
- 6단계 단채널 목표 수치와 6a 재현 예제(후보: devsim/devsim_3dmos): DEVSIM 결과가 나온 뒤 정한다
