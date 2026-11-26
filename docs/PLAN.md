# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 1단계 후속 정리(막지 않는 것): `tests/test_engine_physics.py`의 simple_physics 줄 번호, `results.reader`가 손상 npz 오류를 감싸지 않음, `Run.fields`의 맨 ValueError, 시험 도우미 `_graded_nodes` 중복, 점별 상대 오차 그림 제목, 반복 수 그림 범례 가림
- 2단계 브리프 준비(구현은 OMO 워커, 사람 승인 뒤)

## 다음

- 2단계: DEVSIM 물리 코드를 `physics/` 카탈로그로 재구성, v2.12.0rc2 원본 예제와 상대 1e-6 일치
- 3단계: 2D 장채널 MOSFET, SS·이동도·열평형 검증. SS_ref를 내는 장채널 1D MOS 정밀 계산(Pao–Sah)을 검증 코드로 구현(`docs/testing.md` S3-7)
- 4단계: 2D 단채널, 확장 모델과 켬·끔 비교 리포트
- 5단계: Gmsh 3D, 3D = 2D × 폭 검증
- 6단계: FinFET·GAA 나노시트, 양자 보정
- 7단계(선택): 엔진 수준 확장

## 열린 결정

- 6단계 단채널 목표 수치와 6a 재현 예제(후보: devsim/devsim_3dmos): DEVSIM 결과가 나온 뒤 정한다
