# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

0단계 기반 마무리: 구현 워커(OMO)에게 넘기기 전에 남은 준비.

- 판정 기준 결정 반영: 아래 열린 결정 둘이 정해지면 `docs/testing.md`와 BRIEF에 넣는다
- `docs/testing.md`를 판정 기준만 남기고 근거·잰 값은 `docs/research/`로 옮긴다(문서 예산 8,000자)
- OMO 워커: 별도 체크아웃(`omo/dev`)에서 노력 high로 다시 띄우고, 하위 작업이 실제로 Opus·Sonnet으로 뜨는지 시험
- 1단계 구현 브리프

## 다음

- 1단계(구현은 OMO 워커): DEVSIM 1D 다이오드 + 1D 참조 솔버, `docs/testing.md` S1-1…S1-7
  - 1D 구조 YAML 최소판과 잘못된 입력 거부
  - DEVSIM 1D 다이오드: 바이어스 램프, 실패 시 스텝 축소, 점마다 반복·잔차 기록
  - 1D 참조 솔버: box 방법 + SG + Newton, DEVSIM `simple_physics`와 같은 식, 단자 전류는 재결합 적분 꼴
  - 비교 하네스, 공통 결과 형식 첫판, 최소 report.html, 카드(KCL, 열평형, 참조 솔버 비교)
- 2단계: DEVSIM 물리 코드를 `physics/` 카탈로그로 재구성, v2.12.0rc2 원본 예제와 상대 1e-6 일치
- 3단계: 2D 장채널 MOSFET, SS·이동도·열평형 검증
- 4단계: 2D 단채널, 확장 모델과 켬·끔 비교 리포트
- 5단계: Gmsh 3D, 3D = 2D × 폭 검증
- 6단계: FinFET·GAA 나노시트, 양자 보정
- 7단계(선택): 엔진 수준 확장

## 열린 결정

- 3단계 SS 기준값(S3-1): 같은 물리의 1D 정밀값 79.8 mV/dec, 또는 BRIEF 식 76.4 mV/dec(맞는 시뮬레이션도 +4.5%라 여유 0.5%)
- 검증용 DEVSIM 실행의 extended 정밀도 기본 사용(1D 2.7배 느림), 1단계에 같은 노드 상대 1e-6 일치를 판정으로 더할지
- 유도 노트 자리: 보드 문서 점검은 docs/ 아래 폴더를 research·experiments·log만 허락한다. docs/physics/를 쓸지, 코드 옆에 둘지
- 결과 저장 형식(run.json + npz 등. DEVSIM `write_devices`에는 HDF5가 없다)과 리포트 그림 방식(인라인 SVG 또는 번들 JS): 1단계 구현에서 제안받아 정한다
- 6단계 단채널 목표 수치와 6a 재현 예제(후보: devsim/devsim_3dmos): DEVSIM 결과가 나온 뒤 정한다
