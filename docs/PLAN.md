# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 2단계(OMO 워커, `omo/dev`): DEVSIM 물리 코드를 `physics/` 카탈로그로 재구성하고 v2.12.0rc2 원본 예제 4개(diode_1d, diode_2d, gmsh_mos2d, gmsh_mos2d_kla)와 `docs/testing.md` S2-1…S2-4로 비교, 1단계 결과 불변. 브리프는 OMO 체크아웃 `.omo/briefs/m2-physics.md`. 1단계 후속 정리(시험 줄 번호, reader 오류 감싸기, 시험 도우미 중복, 리포트 그림 제목·범례)를 같은 계획의 첫 할 일로

## 다음

- 3단계: 2D 장채널 MOSFET, SS·이동도·열평형 검증. SS_ref를 내는 장채널 1D MOS 정밀 계산(Pao–Sah)을 검증 코드로 구현(`docs/testing.md` S3-7)
- 4단계: 2D 단채널, 확장 모델과 켬·끔 비교 리포트
- 5단계: Gmsh 3D, 3D = 2D × 폭 검증
- 6단계: FinFET·GAA 나노시트, 양자 보정
- 7단계(선택): 엔진 수준 확장

## 열린 결정

- 2단계 범위: gmsh_mos2d_kla가 쓰는 Philips 표면 이동도·속도 포화·요소 기반 전자 연속까지 옮길지(예제 그대로 비교), Klaassen bulk 이동도까지만 옮기고 그 예제는 bulk 단계로 줄여 비교할지

- 6단계 단채널 목표 수치와 6a 재현 예제(후보: devsim/devsim_3dmos): DEVSIM 결과가 나온 뒤 정한다
