# OMO 워커 운용

이 저장소에서 기능 구현을 맡는 OMO(oh-my-openagent, OmO Native) 워커를 어떻게 쓰는지. 지금 쓰는 방식만 적는다.

## 역할

| 누가 | 맡는 일 |
|---|---|
| 사람 | 방향, 물리 판단, 계획 승인, 결과 검증 |
| head 세션(Claude Code) | 마일스톤 항목을 브리프로 써서 OMO에 넘김, 계획 검토, 결과 검토와 main 병합, BRIEF·ARCH·PLAN 유지 |
| OMO 워커 | ulw-plan으로 계획, mass-ulw로 실행(파동마다 workflow run 하나)과 검증 |

## 모델 배정

모델 배정은 사용자 전역 설정(`~/.omo/omo.jsonc`, Claude 구독 전용)을 그대로 쓴다. 프로젝트 설정 `.omo/omo.jsonc`는 동시 실행 수(`task.global_concurrency` 10, Claude 10)만 정한다. 전역 배정(첫 모델 → 대체):

| 쓰임 | 첫 모델 → 대체 |
|---|---|
| 메인 세션(오케스트레이터) | Opus. 띄울 때 준 `--model`과 `--thinking`이 정한다 |
| architect, ultrabrain, deep-high, artistry, visual-engineering, plan-consultant, gate-reviewer | Fable → Opus |
| unspecified-high, writing, code-reviewer, plan-reviewer | Opus → Fable |
| deep-low | Opus → Sonnet |
| qa-executor | Sonnet → Opus |
| unspecified-low | Sonnet → Haiku |
| quick, explore, librarian | Haiku → Sonnet |

전역 설정의 `exclude_models`가 ChatGPT 구독 경로(`chatgpt-subscription/*`, `gpt-*`), API 키 경로(`anthropic/*`, `openai/*`), 옛 Claude 모델을 모든 사다리에서 뺀다. 확인: 저장소에서 `omo doctor --models`. 모든 칸이 위 두 모델뿐이어야 한다. 도는 세션은 시작할 때 읽은 설정을 쓰고 run 중에는 다시 읽지 않는다(화면의 "Hot-reload deferred").

메인 세션이 rate limit에 걸렸을 때의 엔진 재시도 사다리는 사용자 전역 `~/.omo/agent/settings.json`의 `retry.fallbackChains`가 정한다.

## 일 하나의 흐름

1. head가 브리프를 쓴다: 목표, 범위 파일, 손대지 말 것, 판정 기준(`docs/testing.md`의 해당 절), 확인 명령(`uv run pytest …`), 커밋 규칙.
2. 브리프 파일을 OMO 체크아웃의 `.omo/briefs/`에 두고, "ulw-plan 스킬을 불러 이 브리프대로 계획만 한다, high accuracy"를 보낸다. 보드가 글 앞에 머리말을 붙여서 `/ulw-plan`이 맨 앞에 오지 못하므로 스킬을 직접 부르게 한다. OMO는 탐색한 뒤 정할 것을 묻고 승인 게이트에서 멈춘다. 질문과 승인은 사람이 보드의 OMO 터미널에서 답한다.
   - plan-consultant·plan-reviewer는 (1) 그 세션의 사용자 입력에 ulw-plan 요청이 있고 (2) `.omo/plans/*.md`를 read·write·edit 도구로 건드린 뒤에 열린다. 보드가 넣은 글은 OMO 세션 기록에 `inputSource: interactive`로 남아 (1)을 채운다. 계획 뼈대를 셸 스크립트(scaffold-plan.mjs)로 만들면 (2)로 잡히지 않아 첫 호출이 거부되고("no plan artifact … was touched"), 계획 파일을 도구로 고친 뒤에는 열린다.
3. 승인되면 `.omo/plans/<slug>.md`가 생기고 plan-consultant와 plan-reviewer가 검토한다. head는 계획을 판정 기준과 대조한다(물리 판정이 빠졌는지, 범위를 넘는지).
4. 사람이 계획을 승인하면 mass-ulw로 실행을 맡긴다(아래 "mass-ulw로 시키기"의 단계 일 글). ulw-execute 계약은 그대로다: 파동마다 `<저장소>-wt/` 아래 작업용 워크트리를 만들고, 체크박스마다 게이트와 증거(`.omo/ulw-execute/ledger.jsonl`)를 남긴 뒤 통합 기준 브랜치에 합친다. mass-ulw는 각 파동을 workflow run 하나로 정의하고 돌리는 일을 맡는다.
5. OMO는 `atrium done` 전에 head에게 검토를 요청하고(`atrium prompt opentcad-head "검토 요청: …"`), head가 diff, 시험, 증거를 보고 승인하면 done한다. 보드 merger가 켜져 있어 done ok가 곧 `omo/<단계>` → main 병합이기 때문이다. main은 단계가 끝날 때 origin(GitHub)에 올린다.

OMO 워커는 단계마다 저장소 옆에 새로 만든 워크트리(`git worktree add ../opentcad-omo -b omo/<단계> main`)에서 일한다. `/ulw-execute`가 합치는 "통합 기준 브랜치"가 그 브랜치이고, main은 head만 고친다. 실행이 도는 동안에는 head가 그 브랜치에 커밋·병합하지 않는다. 실행 워커가 done ok로 닫으면 보드 merger가 main에 합친 뒤 그 워크트리와 브랜치를 지운다(`worktree remove --force`). 그래서 워크트리 안의 `.omo/`(계획, 증거, ledger, 인계)도 함께 사라진다. 남길 것은 done의 `--record`(계획, 인계, 증거 요약)로 `.atrium/records/`에 붙이고, 브리프 원본은 main 체크아웃의 `.omo/briefs/`(커밋하지 않음)에 둔다. 계획 워커는 커밋이 없어 merger가 지우지 않으므로, 같은 단계의 실행 워커는 같은 워크트리에서 띄운다.

## mass-ulw로 시키기

동작(OmO Native 5.1.83, 스킬 `~/.omo/binary-runtime/5.1.83/plugin/skills/mass-ulw/`):

- 메인 세션이 일을 하위 작업(노드)의 의존 그래프로 나눠 `workflow` 도구로 돌린다. 그래프는 eval 셀에서 SDK(`define` → `node` → `start` → `wait`)로 정의한다. run 하나가 페이즈 하나(계획의 파동 하나)이고 다음 페이즈는 새 run이다.
- 노드는 `id`, 영어 `prompt`(TASK, DELIVERABLE, SCOPE, VERIFY, STOP WHEN), `category`, `dependsOn`을 갖는다. category는 quick부터 일의 어려움만큼 올리고 까닭을 단다. ultrabrain은 그래프에 하나까지다. `dependsOn`은 순서만 정하고 데이터는 파일로 넘긴다. 동시에 도는 노드는 같은 파일을 쓰지 않는다.
- 의존이 풀린 노드는 병렬로 돈다. 동시 수는 `task.global_concurrency`(10)와 `task.provider_concurrency`(Claude 6, ChatGPT 4)로 묶이고 나머지는 줄을 선다. run 하나에 노드 64개까지다.
- 실패한 노드는 `retry`, 도는 노드의 방향은 `send`, 정의를 고치면 `amend`로 되살린다. 끝난 노드의 결과는 다시 쓴다. run은 기록되어 세션이 죽어도 같은 key로 이어진다. 사람은 OMO 화면에서 `/dag`로 노드 상태를 본다.
- 끝남은 노드 보고가 아니라 진짜 검사(시험, 빌드, 파일)로 정한다. 범위·비용·되돌릴 수 없는 일처럼 사람만 정할 결정은 run을 시작하기 전에 질문 도구로 묻는다(머리 "권한", 필수). 답이 없거나 시간이 지나면 그 run을 시작하지 않는다.
- ulw-execute 계약 안에서 쓰면 목표·증거·게이트는 ulw-execute가 갖고, mass-ulw는 파동마다 run을 정의하고 돌리는 일만 한다.

지시법:

- 보드는 글 앞에 머리말을 붙인다. 그래서 `/mass-ulw …`나 "run mass ulw …"처럼 글 맨 앞에 와야 묶이는 형태는 보드 글로 묶이지 않는다. 글에 mass-ulw라는 이름이 있으면 OMO가 "그 스킬을 읽으라"는 안내를 붙이므로, 글에 "mass-ulw 스킬의 SKILL.md와 references/planning.md를 끝까지 읽고 그 절차로"를 적는다(ulw-plan과 같은 방식).
- "mass ulw"처럼 ulw가 낱말로 든 글은 ultrawork 모드(약 17KB 규칙)도 켠다. 켜지 않을 자리(인용, 파일 이름)의 ulw는 백틱으로 감싼다.
- 단계 일(승인된 계획이 있을 때)의 글:

  ```
  [<단계> 실행: mass-ulw]
  mass-ulw 스킬의 SKILL.md와 references/planning.md를 끝까지 읽고 그 절차로 승인된 계획 .omo/plans/<slug>.md를 실행한다.
  ulw-execute 계약(목표, 체크박스 게이트, 증거 ledger, 파동별 작업 워크트리, omo/<단계> 브랜치에만 합치기)을 따르고, 계획의 파동마다
  workflow run 하나를 eval 셀에서 정의한다: key <slug>-w<N>, 노드 = 그 파동의 할 일, category = 계획의 Recommended category,
  노드마다 읽기·쓰기 범위를 SCOPE에 적고 겹치지 않게 한다. run 전에 사람만 정할 것이 있으면 질문 도구(머리 "권한")로 묻는다.
  끝나면 done 전에 atrium prompt opentcad-head "검토 요청: <끝 커밋, 시험, 판정 값>"으로 검토를 요청하고, 승인을 받으면
  atrium done ok "<보고>" --record <인계·증거 파일>로 닫는다.
  ```

- 계획 없는 중간 크기 일: 브리프를 `.omo/briefs/`에 두고 "mass-ulw 스킬로 이 브리프를 실행한다. 먼저 탐색하고 노드 목록, 노드마다 쓰는 파일, quick보다 높은 category의 까닭, 끝남을 증명할 검사를 몇 줄로 말한 뒤 run을 시작한다"를 보낸다. 그래프는 작게 시작하고 검사는 메인 세션이 직접 돌린다.
- 작은 수정은 mass-ulw 없이 그냥 시킨다. 순서 없는 노드 둘은 DAG가 아니다.

## 브리프와 실행 지시에 넣을 것

4b 실행 2(약 20시간)에서 시간을 잃은 자리를 막는 규칙이다. 브리프와 실행 지시 글에 그대로 적는다.

1. 긴 명령은 끝날 때까지 턴 안에서 기다린다. 백그라운드로 띄우고 턴을 끝내지 않는다. 도구 timeout은 예상 시간의 1.5배 이상으로 준다. 오케스트레이터는 보고 없이 끝난 노드의 하위 프로세스가 살아 있으면 10분 안에 잡아 `send`로 되살린다(60분 무진행 감지를 기다리지 않는다).
2. 노드마다 실측에서 정한 예상 시간과 한도를 적고, 실행 전체 예산(6–8시간)도 적는다. 넘을 실행은 나눈다.
3. 최종 검증은 착지한 파동의 결과를 다시 쓴다. 결과 바이트가 순서·스레드와 무관하다는 시험이 있으면, 그 뒤 바뀐 코드에 걸리는 배치만 다시 돈다.
4. 벽시계를 재는 측정은 잠금 파일로 한 번에 하나만 돈다. 시간을 재지 않는 검증(F1·F2·F4)은 측정과 겹쳐 돌린다.
5. 멈춤 감시는 걸음 반분이 최소 걸음에 닿은 뒤의 실패만 센다(반분 회복을 막지 않는다).
6. 배치 동시 수는 모델별 실측 최대 메모리로 정한다. 시작할 때 가용 물리 메모리를 재고, 30초마다 재서 1 GiB 아래면 멈추고 묻는다. 기본 묶음(-n auto)은 시작할 때 가용이 6 GiB 미만이면 돌리지 않는다(사람 작업과 겹쳐 0.49 GiB까지 떨어진 일이 있다).
7. 재부팅·인터럽트 뒤에는 고아 프로세스와 부분 결과를 먼저 확인하고 이어 간다. 사람이 턴을 끊으면 goal이 blocked로 바뀌니 head가 이어 가라는 글을 보낸다.
8. 계획 단계의 시제품 스크립트와 손 계산은 `--record`로 남긴다. 시험 기대값은 코드에 숫자로 박지 않고 노트의 식과 입력에서 다시 계산한다.
9. 잔차 식에 불연속 스위치(`ifelse`로 값이 뛰는 꼴)를 기본으로 쓰지 않는다. 필요하면 매끄러운 꼴로 쓰고 유한 차분 Jacobian 시험을 붙인다.
10. 사람이 정할 만한 것(모델 정의, 판정 허용치의 대안, 기본값)은 브리프에 기본값과 함께 미리 적어 실행 중 대기를 줄인다.
11. 계획의 수락 명령은 계획 단계에서 한 번 돌려 본다. 마커 없는 파일에 `-m slow`를 붙여 0개 선택, `git grep`이 부분 문자열에 걸림(`-w` 필요), 데이터 위치 착오 같은 문구 결함을 거른다.

## 주의

- `/ulw-execute` 풀 모드는 체크박스마다 다섯 게이트와 독립 검증을 돌리고, 계획 검토는 승인될 때까지 라운드를 반복한다. 큰 일 전에 구독 사용량을 본다(`atrium usage`).
- 같은 실패가 두 번이면 OMO가 사람에게 묻고, 체크박스 하나는 실패 3번이나 4시간에서 멈춘다. 멈추면 사람이 판단한다.
- `.omo/` 아래 실행 상태(계획, 초안, boulder, ledger)는 커밋하지 않는다. `.omo/omo.jsonc`와 `.omo/rules/`만 커밋한다.
- 기본 `uv run pytest`는 xdist `-n 12`로 돈다. 노드가 시험 파일 하나만 돌릴 때와 slow·meshcheck는 `-n 0`을 붙인다. 시험 명령마다 `MKL_NUM_THREADS=1`이고, 기본 묶음 예산 측정만 변수 없이 깨끗한 상태에서 잰다.
- 긴 실행(slow 약 1시간, meshcheck 약 2시간 반)을 맡은 노드는 턴 안에서 기다린다. 턴을 끝내면 노드가 끝난 것으로 잡혀 하위 프로세스만 남는다. 메인 세션이 DAG를 기다리다 "stalled(inactivity)"로 서면 head가 깨운다.
- OMO가 head에 `--wait`로 물으면 head 답 본문이 돌아가지 않을 수 있다. 실행 지시에 "검토 요청은 `--wait` 없이 보내고 head 답은 `--steer`로 받는다, `atrium inbox`로 확인한다"를 적는다. OmO는 스티어를 도는 도구 호출이 끝난 뒤에야 읽으므로, 감시 셀은 30분 단위로 끊는다.
- 분리 런처(PowerShell `Start-Process -PassThru`)는 바로 뒤에 `$null = $p.Handle`을 두어야 종료 코드가 남는다. 없으면 ExitCode가 비어 노드가 끝난 배치를 계속 기다린다. 노드가 30분 넘게 DEVSIM 프로세스 없이 돌면 멈춘 것으로 보고 확인한다.
- 관문과 slow 판정이 같은 자식을 돌리면 목록을 한 번만 돌리고 보존 출력을 판정·대조·인계에 다시 쓴다. 계획 검토 때 시뮬 목록이 겹치는지 본다.
- OMO 체크아웃(`opentcad-omo`)에 커밋 안 한 변경을 두지 않는다. 남아 있으면 보드 merger가 병합을 거부한다. 설정을 바꿀 때는 main에 커밋하고, 실행 중이면 다음 단계 워크트리에서 받는다. 도는 세션은 동시 실행 수를 run 중간에 다시 읽지 않는다.
