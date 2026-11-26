# PLAN

지금 하는 일, 다음 할 일, 열린 결정. 끝난 일은 지우고, 정해진 결정은 BRIEF 정한 것 표의 행으로 옮긴다.

## 지금

0단계 기반: 기능 개발 전에 디렉토리 구조, 단계별 판정 기준, 스펙이 기대는 라이브러리 능력을 확정하고 구현 워커(omo)에게 넘긴다.

- 라이브러리 검증: `tests/libs/`에 DEVSIM 1D·2D 풀이, `solve(info=True)` 수렴 기록, Gmsh → DEVSIM 3D 읽기, 결과 꺼내기 API, DEVSIM v2.12.0 원본 예제(1D 다이오드, 2D MOS, 3D MOSFET, density gradient) 위치와 실행
- 판정 기준: `docs/testing.md`에 단계별 기준 소자, 추출 방법(Vth, SS, DIBL, Ion/Ioff, g_m 이동도), 해석 기준값, 비교 방법과 허용 오차
- 인계: `AGENTS.md` 규칙, OMO 모델 배정(`.omo/omo.jsonc`, Opus 5.5·Sonnet 5.5만, `omo doctor --models`로 확인), 운용 방식(`docs/research/omo-workflow.md`), 1단계 구현 브리프

## 다음

- 1단계(구현은 omo 워커): DEVSIM 1D 다이오드 + 1D 참조 솔버, 같은 조건에서 1% 이내 일치
  - 1D 구조 YAML 최소판과 잘못된 입력 거부
  - DEVSIM 1D 다이오드: 바이어스 램프, 실패 시 스텝 축소, 점마다 반복·잔차 기록
  - 1D 참조 솔버: box 방법 + SG + Newton, DEVSIM `simple_physics`와 같은 식
  - 비교 하네스, 공통 결과 형식 첫판, 최소 report.html, 카드(KCL, 열평형, 참조 솔버 비교)
- 2단계: DEVSIM 물리 코드를 `physics/` 카탈로그로 재구성, 원본 예제와 상대 1e-6 일치
- 3단계: 2D 장채널 MOSFET, SS·이동도·열평형 검증
- 4단계: 2D 단채널, 확장 모델과 켬·끔 비교 리포트
- 5단계: Gmsh 3D, 3D = 2D × 폭 검증
- 6단계: FinFET·GAA 나노시트, 양자 보정
- 7단계(선택): 엔진 수준 확장

## 열린 결정

- OMO 작업 브랜치: `/ulw-execute`는 통합 기준 브랜치에 직접 합친다. main을 head 검토 아래 두려면 OMO가 별도 체크아웃의 통합 브랜치에서 일해야 한다
- 유도 노트 자리: 보드 문서 점검은 docs/ 아래 폴더를 research·experiments·log만 허락한다. docs/physics/를 쓸지, 코드 옆에 둘지

- 결과 저장 형식(run.json + npz 또는 HDF5)과 리포트 그림 방식(인라인 SVG 또는 번들 JS): 1단계 구현에서 제안받아 정한다
