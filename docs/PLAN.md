# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

- 5단계 준비: Gmsh 3D 브리프(폭 방향 균일 3D MOSFET, 3D = 2D × 폭 검증 S5-1…S5-4). 3D 스레드 규칙(MKL 다중 스레드)과 메모리로 정하는 동시 수를 함께 정한다(`docs/experiments/devsim-parallel.md` "3D와 지표 추출")

## 다음

- 5단계 실행
- 6단계: FinFET·GAA 나노시트, 양자 보정
- 7단계(선택): 엔진 수준 확장
- 멀티셀 트랙(위 단계와 별도, 판 레인 "opentcad multicell"): 축대칭 2D 메모리 셀 → NAND 스트링 정전기 → 패턴 배치 → 도구 호출 데모 → 동작 동역학 → 3D DRAM 미니 어레이(`docs/research/multicell.md`)

## 열린 결정

- DEVSIM upstream 제안 둘: Fermi.cc의 Joyce–Dixon 계수 결함, mos_physics.py의 Eparallel Electrons·Holes 도함수 누락(fulljac로 1e-12 이차 수렴이 근거). 언제·어떻게 올릴지 정한다
- B-16 메모리 어림 고침(사람 확인 필요): 모델 켠 자식의 실측이 어림의 1.6–2.5배(1D 약 3.5배)다(`docs/experiments/devsim-parallel.md` "모델 켠 자식의 메모리"). 계수를 모델 켠 자식에 맞출지, 운용 규칙(가용 − 1 GiB ≥ 2.9 × jobs)으로 둘지 정한다. 기본값이 바뀐다
- 배치 스케줄 재측정: meshcheck 배치 전후(1.117배 느림, 원인 못 가름)를 전·후 번갈아 두 번씩, 다른 프로세스 CPU를 함께 기록하며 다시 잰다
- density gradient 역방향 수렴: 판정 밖 진단이다. 보장할지 정한다
- 급접합 모서리 메쉬 연구: S4-3 반분 차가 x·y 두 축에서 비슷하게 온다. 접합 모서리 국소 세분을 언제 볼지 정한다
- 4a 남은 후속(막지 않음): 배치 리포트의 report_error 까닭·실패 자식 링크, 목록의 절대 자식 경로·파일 교체 KeyError, cli FileExistsError 범위, DEVSIM 직접 시험 하네스의 스레드 설정, 직렬 기본 묶음 약 165 s(`.atrium/records/omo-m4a-exec-u6ad4b4/m4a-evidence-summary.md`). 5단계와 함께 고칠지 정한다
- 리포트 375 px에서 카드 표 '제목' 칸 줄바꿈: 고칠지 정한다
- meshcheck 마커 설명의 시간(pyproject `markers`): 지금 문구(S3-5 약 97분, S4-3 동시 6 약 62분)를 최근 측정(S3-5 약 58분, S4-3 동시 3 약 83분, 전체 약 2시간 20분)으로 고칠지 정한다
- 멀티셀 트랙을 언제, 어느 단계 뒤에 시작할지와 그 실행 시간 어림: 진행을 보고 정한다
- 6단계 단채널 목표 수치와 6a 재현 예제(후보: devsim/devsim_3dmos): DEVSIM 결과가 나온 뒤 정한다
