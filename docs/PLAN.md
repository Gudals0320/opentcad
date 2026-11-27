# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 3단계(OMO 계획 중, @omo-m3-plan): 2D 장채널 MOSFET, SS·이동도·열평형 검증. SS_ref를 내는 장채널 1D MOS 정밀 계산(Pao–Sah)을 검증 코드로 구현(`docs/testing.md` S3-7)

## 다음

- 4단계: 2D 단채널, 확장 모델과 켬·끔 비교 리포트
- 5단계: Gmsh 3D, 3D = 2D × 폭 검증
- 6단계: FinFET·GAA 나노시트, 양자 보정
- 7단계(선택): 엔진 수준 확장
- 멀티셀 트랙(위 단계와 별도, 판 레인 "opentcad multicell"): 축대칭 2D 메모리 셀 → NAND 스트링 정전기 → 패턴 배치 → 도구 호출 데모 → 동작 동역학 → 3D DRAM 미니 어레이(`docs/research/multicell.md`)

## 열린 결정

- 멀티셀 트랙을 언제, 어느 단계 뒤에 시작할지: 진행을 보고 정한다
- 6단계 단채널 목표 수치와 6a 재현 예제(후보: devsim/devsim_3dmos): DEVSIM 결과가 나온 뒤 정한다
