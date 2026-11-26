# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 3단계(브리프 준비): 2D 장채널 MOSFET, SS·이동도·열평형 검증. SS_ref를 내는 장채널 1D MOS 정밀 계산(Pao–Sah)을 검증 코드로 구현(`docs/testing.md` S3-7)
- 2단계 후속 정리: 시험의 DEVSIM fixture·비교 도우미 중복을 `tests/conftest.py`·`tests/_equiv.py`로, `tests/stage2/s2_harness.py`와 `tests/libs/test_devsim_examples.py`의 DEVSIM 저장소 받기를 하나로, 기본 시험 시간(지금 약 95 s, 예산 120 s) 감시

## 다음

- 4단계: 2D 단채널, 확장 모델과 켬·끔 비교 리포트
- 5단계: Gmsh 3D, 3D = 2D × 폭 검증
- 6단계: FinFET·GAA 나노시트, 양자 보정
- 7단계(선택): 엔진 수준 확장

## 열린 결정


- 6단계 단채널 목표 수치와 6a 재현 예제(후보: devsim/devsim_3dmos): DEVSIM 결과가 나온 뒤 정한다
