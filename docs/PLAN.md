# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 4b단계 실행 2(실행 1 합쳐짐): 충돌 이온화(van Overstraeten–de Man, E∥J 구동, 섭동 어림), 전자 density gradient(devsim_density_gradient 이식, DD 꼴 부호 고침), 속도 포화 판정(빠진 Eparallel 도함수를 더한 `velocity_saturation.philips_fulljac`, 허용치 1e-12 실측), 배치 스케줄 개선(큰 자식 먼저, 꼬리 자식에 스레드), meshcheck 전체 재측정

## 다음

- 5단계: Gmsh 3D, 3D = 2D × 폭 검증. 3D 스레드 규칙(MKL 다중 스레드)과 메모리로 정하는 동시 수를 함께 정한다(`docs/experiments/devsim-parallel.md` "3D와 지표 추출")
- 6단계: FinFET·GAA 나노시트, 양자 보정
- 7단계(선택): 엔진 수준 확장
- 멀티셀 트랙(위 단계와 별도, 판 레인 "opentcad multicell"): 축대칭 2D 메모리 셀 → NAND 스트링 정전기 → 패턴 배치 → 도구 호출 데모 → 동작 동역학 → 3D DRAM 미니 어레이(`docs/research/multicell.md`)

## 열린 결정

- DEVSIM upstream 제안 둘: Fermi.cc의 Joyce–Dixon 계수 결함, mos_physics.py의 Eparallel 도함수 누락(속도 포화 선형 수렴의 원인). 언제·어떻게 올릴지 정한다
- 급접합 모서리 메쉬 연구: S4-3 반분 차가 x·y 두 축에서 비슷하게 온다. 접합 모서리 국소 세분을 언제 볼지 정한다
- 4a 남은 후속(막지 않음): 배치 리포트의 report_error 까닭·실패 자식 링크, 목록의 절대 자식 경로·파일 교체 KeyError, cli FileExistsError 범위, DEVSIM 직접 시험 하네스의 스레드 설정, 직렬 기본 묶음 약 165 s. 목록은 `.atrium/records/omo-m4a-exec-u6ad4b4/m4a-evidence-summary.md`. 4b와 함께 고칠지 정한다
- 멀티셀 트랙을 언제, 어느 단계 뒤에 시작할지: 진행을 보고 정한다
- 6단계 단채널 목표 수치와 6a 재현 예제(후보: devsim/devsim_3dmos): DEVSIM 결과가 나온 뒤 정한다
