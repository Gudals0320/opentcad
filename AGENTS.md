# opentcad 작업 규칙

모든 코딩 에이전트(Claude Code, OMO 등)가 따르는 규칙이다. OMO 워커 운용은 docs/research/omo-workflow.md에 있다.

- 이 저장소의 문서·규칙·주석에는 소문자 낱말 "o p e n c o d e"(띄어쓰기 없이)를 쓰지 않는다. Anthropic 구독 경로가 그 낱말이 든 요청을 추가 과금으로 돌릴 수 있다(OMO known issue #3435).

- 목표·범위·정한 것은 docs/BRIEF.md, 구조는 docs/ARCH.md, 지금 할 일은 docs/PLAN.md에 있다. 이 셋은 head 세션이 고친다. 워커는 바꿀 문장을 done 보고에 적는다.
- 환경은 `uv sync`, 테스트는 `uv run pytest`. 의존성 추가·버전 변경은 head와 먼저 상의한다(uv.lock 충돌 방지).
- DEVSIM은 2.12.0 고정이고 엔진은 수정하지 않는다. devsim은 `opentcad.engine.load_devsim()`으로 불러온다.
- `src/opentcad/refsolver/`는 devsim도, 다른 opentcad 모듈도 import하지 않는다(독립 교차 확인 기준점).
- DEVSIM 코드를 가져오거나 고쳐 쓰면 파일 머리에 출처(원본 경로, DEVSIM 버전, Apache-2.0)를 적는다.
- 단위: 내부는 cm·s·V·K(DEVSIM 관례). 구조 YAML의 길이는 단위를 붙여 쓴다.
- 물리 모델이나 수치 방법을 더하거나 바꾸면 그 코드 옆 Markdown(`src/opentcad/physics/<모델>.md`, `src/opentcad/refsolver/derivation.md`)에 유도 노트와 파라미터 출처를 함께 쓰고, 코드 주석이 노트의 식 번호를 가리키게 한다.
- 문서·주석·커밋 메시지는 한국어로 쓰고, 식별자와 기술 용어는 원문을 쓴다.
- 실행 결과물(runs/)은 커밋하지 않는다.
