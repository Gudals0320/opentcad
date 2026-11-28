# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 4b단계(계획 승인, 실행 1 중 @omo-m4b-exec1, 실행 2는 그 병합 뒤): 확장 모델 넷(밴드갭 축소, Fermi–Dirac, 충돌 이온화, density gradient)과 속도 포화의 켬·끔 비교, 카드 S4-4·S4-5. 첫 할 일은 4a 후속: `--mesh-check` 배치 동시 수의 메모리 상한(동시 12에서 합계 27 GB, 동시 6이 더 빠름), pytest `-n 12` 고정을 코어 수에 맞추기, meshcheck marker 설명 갱신

## 다음

- 5단계: Gmsh 3D, 3D = 2D × 폭 검증. 3D 스레드 규칙(MKL 다중 스레드)과 메모리로 정하는 동시 수를 함께 정한다(`docs/experiments/devsim-parallel.md` "3D와 지표 추출")
- 6단계: FinFET·GAA 나노시트, 양자 보정
- 7단계(선택): 엔진 수준 확장
- 멀티셀 트랙(위 단계와 별도, 판 레인 "opentcad multicell"): 축대칭 2D 메모리 셀 → NAND 스트링 정전기 → 패턴 배치 → 도구 호출 데모 → 동작 동역학 → 3D DRAM 미니 어레이(`docs/research/multicell.md`)

## 열린 결정

- 급접합 모서리 메쉬 연구: S4-3 반분 차가 x·y 두 축에서 비슷하게 온다. 접합 모서리 국소 세분을 언제 볼지 정한다
- 4a 남은 후속(막지 않음): 배치 리포트의 report_error 까닭·실패 자식 링크, 목록의 절대 자식 경로·파일 교체 KeyError, cli FileExistsError 범위, DEVSIM 직접 시험 하네스의 스레드 설정, 직렬 기본 묶음 약 165 s. 목록은 `.atrium/records/omo-m4a-exec-u6ad4b4/m4a-evidence-summary.md`. 4b와 함께 고칠지 정한다
- 멀티셀 트랙을 언제, 어느 단계 뒤에 시작할지: 진행을 보고 정한다
- 6단계 단채널 목표 수치와 6a 재현 예제(후보: devsim/devsim_3dmos): DEVSIM 결과가 나온 뒤 정한다
