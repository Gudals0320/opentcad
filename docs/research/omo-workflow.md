# OMO 워커 운용

이 저장소에서 기능 구현을 맡는 OMO(oh-my-openagent, OmO Native) 워커를 어떻게 쓰는지. 지금 쓰는 방식만 적는다.

## 역할

| 누가 | 맡는 일 |
|---|---|
| 사람 | 방향, 물리 판단, 계획 승인, 결과 검증 |
| head 세션(Claude Code) | 마일스톤 항목을 브리프로 써서 OMO에 넘김, 계획 검토, 결과 검토와 main 병합, BRIEF·ARCH·PLAN 유지 |
| OMO 워커 | `/ulw-plan`으로 계획, `/ulw-execute`로 구현·검증 |

## 모델 배정

프로젝트 설정 `.omo/omo.jsonc`가 사용자 설정(`~/.omo/omo.jsonc`)을 이 저장소에서만 덮어써서 Claude 구독의 Opus 5.5와 Sonnet 5.5만 쓰게 한다. `exclude_models`로 GPT, Fable, Haiku, 옛 Claude 모델, API 키 경로(`anthropic/*`)를 모든 사다리에서 뺀다.

| 쓰임 | 모델(추론 수준) |
|---|---|
| 메인 세션(오케스트레이터) | Opus. 띄울 때 준 `--model`과 `--thinking`이 정한다(명시 모델이 있으면 `model_profile`은 쓰이지 않는다) |
| architect, ultrabrain | Opus(xhigh) |
| deep-high, 게이트 검토(gate-reviewer) | Opus(high) |
| unspecified-high, 코드 검토(code-reviewer) | Opus(medium) |
| artistry | Opus(high) |
| writing(문서·유도 노트) | Opus(low) |
| plan-consultant, plan-reviewer | Opus(xhigh) |
| deep-low, QA 실행(qa-executor), visual-engineering | Sonnet(high) |
| unspecified-low | Sonnet(medium) |
| quick, explore, librarian, 메모리 보조(quick 사용) | Sonnet(low) |

확인: 저장소에서 `omo doctor --models`를 친다. 모든 카테고리·에이전트의 "runs first"가 `anthropic-subscription/claude-opus-5-5` 또는 `anthropic-subscription/claude-sonnet-5-5`이고, 나머지 줄은 "excluded by exclude_models" 또는 "no login"이어야 한다. 하위 작업은 `task.provider_concurrency`로 동시에 3개까지만 돈다.

`exclude_models`가 막지 못하는 것: 메인 세션이 rate limit에 걸렸을 때의 엔진 재시도 사다리(Opus 5.5 → Fable 5.2 → Opus 5). 이것은 사용자 전역 `~/.omo/agent/settings.json`의 `retry.fallbackChains`가 정한다.

## 일 하나의 흐름

1. head가 브리프를 쓴다: 목표, 범위 파일, 손대지 말 것, 판정 기준(`docs/testing.md`의 해당 절), 확인 명령(`uv run pytest …`), 커밋 규칙.
2. 브리프 파일을 OMO 체크아웃의 `.omo/briefs/`에 두고, "ulw-plan 스킬을 불러 이 브리프대로 계획만 한다, high accuracy"를 보낸다. 보드가 글 앞에 머리말을 붙여서 `/ulw-plan`이 맨 앞에 오지 못하므로 스킬을 직접 부르게 한다. OMO는 탐색한 뒤 정할 것을 묻고 승인 게이트에서 멈춘다. 질문과 승인은 사람이 보드의 OMO 터미널에서 답한다.
   - plan-consultant·plan-reviewer는 (1) 그 세션의 사용자 입력에 ulw-plan 요청이 있고 (2) `.omo/plans/*.md`를 read·write·edit 도구로 건드린 뒤에 열린다. 보드가 넣은 글은 OMO 세션 기록에 `inputSource: interactive`로 남아 (1)을 채운다. 계획 뼈대를 셸 스크립트(scaffold-plan.mjs)로 만들면 (2)로 잡히지 않아 첫 호출이 거부되고("no plan artifact … was touched"), 계획 파일을 도구로 고친 뒤에는 열린다.
3. 승인되면 `.omo/plans/<slug>.md`가 생기고 plan-consultant와 plan-reviewer가 검토한다. head는 계획을 판정 기준과 대조한다(물리 판정이 빠졌는지, 범위를 넘는지).
4. `/ulw-execute <slug>`로 실행한다. 작은 계획은 `--light`(워크트리 하나, 끝에 한 번 검증). 페이즈마다 `<저장소>-wt/` 아래 작업용 워크트리를 만들고, 체크박스마다 게이트와 증거(`.omo/ulw-execute/ledger.jsonl`)를 남긴 뒤 통합 기준 브랜치에 합친다.
5. head가 diff, 시험, 증거를 보고 main에 합친다.

OMO 워커는 저장소 옆 별도 체크아웃에서 `omo/dev` 브랜치를 걸고 일한다. `/ulw-execute`가 합치는 "통합 기준 브랜치"가 `omo/dev`가 되고, main은 head만 고친다. 일 하나를 시작하기 전에 `omo/dev`를 main에 맞춰 두고(`git merge main`), 끝나면 head가 `omo/dev`를 검토해 main에 합친다. `/ulw-execute`가 도는 동안에는 head가 `omo/dev`에 커밋·병합하지 않는다. main을 합쳐야 하면 OMO에게 먼저 알린다.

작은 수정은 키워드 없이 그냥 시키거나 `ulw <할 일>; verify with <명령>; stop when <관찰>`로 보낸다. 붙여 넣는 로그·인용에 ulw라는 낱말이 있으면 백틱으로 감싼다.

## 주의

- `/ulw-execute` 풀 모드는 체크박스마다 다섯 게이트와 독립 검증을 돌리고, 계획 검토는 승인될 때까지 라운드를 반복한다. 큰 일 전에 구독 사용량을 본다(`atrium usage`).
- 같은 실패가 두 번이면 OMO가 사람에게 묻고, 체크박스 하나는 실패 3번이나 4시간에서 멈춘다. 멈추면 사람이 판단한다.
- `.omo/` 아래 실행 상태(계획, 초안, boulder, ledger)는 커밋하지 않는다. `.omo/omo.jsonc`와 `.omo/rules/`만 커밋한다.
