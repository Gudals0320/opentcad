# 멀티셀 판정 기준

멀티셀 트랙(`docs/research/multicell.md` 3절)의 단계별 완료 기준을 시험으로 옮기는 정의: 기준 셀, 추출 방법, 해석 기준값, 허용 오차. 공통 규칙(상수, 부호·단위, 잡음 바닥, 점별 비교, 정밀도, Newton, 추출)은 [testing.md](testing.md) 0절을 따른다. 번호(SM1-1 등)는 리포트 카드와 시험 이름에 그대로 쓴다.

## M1: 축대칭 2D 전하 트랩 셀

3D NAND macaroni 셀 하나를 원통 좌표(x = r, 축 x = 0, y = z)로 푼다(`examples/multicell/`). 반지름 방향: core SiO2 0–15 nm, 채널 Si 15–25 nm(p 1e17, 양끝 100 nm n+ 1e20), 터널 SiO2 25–30 nm, Si3N4 30–36 nm, 차단 SiO2 36–44 nm. gate는 r = 44 nm 바깥면의 WL 구간(oxide, 일함수 없음), source·drain은 채널 고리의 z 끝면(ohmic)이다. 판정 셀은 긴 게이트(`cell-long-*`, WL 0.5 µm)이고 현실 크기(`cell-short-*`, WL 30 nm)는 진단이다. 갇힌 전하는 질화막 안 WL 구간의 균일 부피 전하 상자(−2e19, −1e19, +5e18 cm^-3)다. 모델은 poisson·continuity·srh·mobility.constant와 고정 전하다.

V_th는 testing.md §0.8 정전류(W_eff = 2π·채널 바깥 반지름, V_d = 0.05 V)다. ΔV_th 해석식(`src/opentcad/physics/fixed_charge.md` 식 4–6): 원통은 ΔV_th = −∫ Q_enc(r)/(2π ε(r) r) dr(Q_enc는 r 안쪽 질화막 전하, 단위 길이당), 평면 극한은 ΔV_th = −(1/ε)∫ x ρ(x) dx이다. 전제: (Q1) 긴 게이트 L ≥ 10 × (gate 반지름 − 반도체 바깥 반지름), (Q2) 기준과 전하 실행의 정전류 I_crit가 같다, (Q3) 전하 상자가 게이트 z 구간 안에 있다. 어기면 SM1-1은 해당 없음과 까닭이다. 정전류 V_th는 I_floor 위에서만 정의되므로 쌍마다 i_crit를 batch-extract에 남긴다.

스윕: 떠 있는 p 몸체는 음전하에서 0 V 열평형 뒤 수렴하지 않으므로 gate 스윕은 V_th0 + ΔV_th,해석 − 0.3 V에서 시작하고, 0 V 열평형을 점 0으로 저장한 뒤 gate = from에서 열평형을 다시 푼다(H-10b). 원통·수직 gate 셀은 testing.md 3단계 해석식 전제에 더한 P7(평면 수평 gate 벌크 소자) 위반이라 S3-1·S3-2·S3-5·S3-6·S3-7은 해당 없음이고 S3-3·S3-4는 판정한다.

| 번호 | 무엇 | 방법 | 허용 |
|---|---|---|---|
| SM1-1 | ΔV_th 대 원통 해석식 | 긴 게이트 쌍(전하 0 기준, 전하 셋)마다 \|ΔV_th/ΔV_th,해석 − 1\| | 각 쌍 ≤ 5% |
| SM1-1d | 해석식 차(진단) | SM1-1과 같은 값, 경고라 종료 코드에 들지 않는다 | ≤ 1% |
| SM1-2 | 원통 기하·전하 적분 | 실행마다 run.json `geometry_check`의 합 항목(영역 부피 = 회전체 부피, 전극·계면 넓이 = 회전면 넓이, 상자 총전하)의 상대 오차 최댓값. 노드별 비교(`node_volume_max`)는 보이기만 한다 | ≤ 1e-12 |
| SM1-3 | 평면 극한 | 같은 스택을 R0 = 0.1·1 µm 옮긴 원통 셀과 직교 2D 셀(`planar.yaml`): 원통 쌍마다 \|ratio_sim/ratio_해석 − 1\|의 최댓값, 모든 쌍 \|ΔV/ΔV_해석 − 1\| ≤ 1%, \|1 − ratio_sim\|이 R0와 함께 준다 | ≤ 1e-3 |
| SM1-4 | 전하 0과 직교 불변 | 값 0 전하 상자 실행과 전하 없는 실행의 결과 바이트, 직교 1–6단계 결과 바이트 | 바이트 같음 |

시험: SM1-1·SM1-3은 `tests/multicell/test_sm1.py`(`-m slow -n 0`, `trap-long`·`planar`·`trap-short` 배치를 jobs 2로, 약 33–50분). SM1-4 원통 스모크도 slow다. 기본 묶음에는 원통·전하 작은 구조(`tests/data/multicell/`)의 기하·조립·입력 시험만 둔다.

## M2: 접합형 NAND 스트링 정전기

3–8 WL 접합형 macaroni 스트링을 원통 좌표 2D로 푼다(`examples/multicell/string*.yaml`, 생성기 `src/opentcad/multicell/string.py`, 노트 `string.md`). 스택은 M1 셀과 같고(WL 30 nm, 끝 n+ 100 nm), WL 사이는 대칭 n+ 접합, z 메쉬는 셀마다 같은 대칭 사다리다. 선택 WL 하나의 V_th(testing.md §0.8 정전류, V_d = 0.05 V)를 재고 나머지 WL에는 통과 전압 6 V를 건다. 셀 상태는 질화막 고정 전하다(자식 이름의 p = 프로그램, e = 지움). ΔV_th = V_th(전하 자식) − V_th(기준 자식)이고, 접합 근처 메쉬에 V_th가 10 mV 넘게 민감하므로 판정·대조는 같은 템플릿으로 만든 구조끼리만 한다.

스윕: M1의 H-10b 재시작에서 통과 WL을 전위만 단계로 1/4씩 네 번 올린 뒤(B′) 드리프트-확산을 푼다. 창은 생성기 V_th 어림(식 S5) V_est − 0.3 V부터 0.6 V, 10 mV 간격이다.

| 번호 | 무엇 | 방법 | 허용 |
|---|---|---|---|
| SM2-1a | 분리 극한 V_th | 최원 간격 가운데 셀(이웃 지움) V_th와 단일 셀 V_th의 차 절댓값. details에 식 S8 직렬 저항 어림 | ≤ 5 mV |
| SM2-1b | 분리 극한 ΔV_th | 간격 묶음마다 최원 간격 이웃 하나 프로그램의 \|ΔV_th\| | ≤ 1 mV |
| SM2-2 | 거울 쌍 | 거울 쌍마다 rel = \|ΔV_a − ΔV_b\| / (0.5(\|ΔV_a\| + \|ΔV_b\|)) | ≤ 10% |
| SM2-2s | 대칭 패턴 열평형 전위 | 점 0 전위 max\|ψ(z) − ψ(−z)\|, 짝 없는 노드 0 | ≤ 1e-9 V |
| SM2-3 | 간격 단조 | 간격 묶음마다 \|ΔV_th\|가 간격을 따라 엄격히 줄고 최근접 값이 한도 이상(하한, details.bound lower) | ≥ 10 mV |
| SM2-4 | 직교·M1 불변 | 1–6단계·M1 결과 12입력과 M1 trap-short 배치의 결과 바이트(실행마다 바뀌는 시각·벽시계·가용 메모리만 정규화), 생성기 M1 템플릿 cell-short-q0 실행의 바이트 동치 | 바이트 같음 |

- 간격 묶음은 WL 수·선택 셀·프로그램 이웃(바로 옆 하나)이 같고 간격 점이 셋 이상인 쌍의 묶음이다(키 `n<WL 수>c<선택>p<이웃>`). 없으면 SM2-1b·SM2-3은 해당 없음이고, 목록에 `interference.single`이 없으면 SM2-1a가 해당 없음이다. batch-extract.json을 못 읽으면 판정 못 함이고, 카드 실패와 함께 배치 종료 코드 4다.
- 판정 목록은 `string-spacing.yaml`(자식 13: 단일 셀, WL 3 s20·30·60·120·240 nm의 epe·ppe, s30 epp·ppp)과 `string-wl5.yaml`(자식 7: 가운데 셀 거울 c2 eppee/eeppe, 끝 셀 거울 c0 ppeee/c4 eeepp, 대칭 c2 eepee. SM2-1a·1b·3은 해당 없음)이다.

시험: SM2-1a…SM2-3은 `tests/multicell/test_sm2.py`(`-m slow -n 0`, jobs 2, `-k spacing` 약 45분, `-k wl5` 약 43분), SM2-4는 `tests/multicell/test_sm2_4.py`(slow, 약 3분), B′ 계단은 `tests/test_runner_string.py`(slow)다. 기본 묶음에는 생성기 시험(`tests/test_multicell_string.py`, DEVSIM 없음)과 예제 시험(`tests/test_examples_string.py`)만 둔다. WL 8 셀별 V_th(`string-wl8-cells.yaml`, jobs 1 약 2시간, 자식 최대 3.5 GiB)는 진단이라 시험에 넣지 않는다.

## M3: 셀별 고정 전하 패턴

WL 3 s30 접합형 스트링(M2 템플릿 MACARONI)에서 셀마다 상태를 바꿔 가며 셀 V_th를 읽는다. 상태 `STATES = (0.0, −3.33e18, −6.67e18, −1e19)` cm^-3(번호 0–3, 0 = 지움)은 질화막 고정 전하다. 패턴 코드는 WL 순서(아래 → 위, wl0이 source 쪽)의 상태 번호 숫자열이다. 셀 읽기는 `read:` 목표 풀이(셀마다 새 소자 + H-10b·B′ 재시작)다.

| 번호 | 무엇 | 방법 | 한도 | 단위 | 방향 |
|---|---|---|---|---|---|
| SM3-1a | 읽기 대 스윕 V_th 차 | sweep 행 max\|읽기 V_th − 같은 셀 gate 스윕 V_th\| | 5e-5 | V | 상한 |
| SM3-1b | 읽는 차례 V_th 차 | order 행 max(max_abs_diff), 읽는 차례만 다른 두 읽기의 셀 V_th 차 | 1e-9 | V | 상한 |
| SM3-2 | 패턴 수(판정 집합) | 자식 행 수 ≥ 한도, V_th·ΔV_th 누락 0, 위치×상태 분포 count ≥ 1, 인접 상태 마진 모두 complete | 64 | 개 | 하한 |
| SM3-3 | 병렬 = 순차(시험) | 부분 목록 16패턴 jobs 1 배치와 재계산을 판정 배치(jobs 2) 같은 자식과 바이트 대조 | 0 | 파일 | 바이트 같음 |
| SM3-4 | 직교·M1·M2 불변(시험) | 1–6단계·M1·M2 결과 12입력, string3-s30-ppe sim run, trap-short 배치를 기준 대 최종 바이트 대조 | 0 | 파일 | 바이트 같음 |
| SM3-5 | V_read 전류 대 스윕(시험) | WL 1 `string1-s30-vread-p` V_read 1.7·1.85·2.0 V 전류와 같은 전압 스윕 iv 행 전류의 상대 차, 셀 V_th 비트 같음, iv 행 수 같음 | 1e-9 | 상대 | 상한 |
| SM3-6 | at 없는 입력 불변(시험) | M3 최종 대비 입력 14개 바이트, M3 보존 패턴·읽기 대조 배치 재추출, SM2-4. read-epe는 기준 대 최종 단일 실행끼리(배치는 자식 이름을 다시 붙인다) | 0 | 파일 | 바이트 같음 |

- 해당 없음: 목록에 `read_check`가 없으면 SM3-1a·1b, sweep·order 행이 없으면 그 카드, `pattern.judge`가 false면 SM3-2. batch.json·batch-extract.json을 못 읽으면 판정 못 함(passed False)이고 배치 종료 코드 4다. details.bound는 SM3-2 lower, 나머지 upper.
- 패턴 집합: 판정 64 = 코드 `"000"`…`"333"` 사전순(`string-patterns.yaml`, 셀 192개). 부분 목록 16 `SEQ = ("000", "100", "200", "300", "010", "020", "030", "001", "002", "003", "111", "222", "333", "123", "321", "213")`(`string-patterns-seq.yaml`, 모든 위치에 모든 상태). 읽기 대조 목록은 `string-read-check.yaml`(자식 13).
- 2026-12 실측(읽기 대조): SM3-1a 9.178e-6 V(한도 5e-5 V, 여유 5.45), SM3-1b 0 V(한도 1e-9 V).
- 2026-12 실측(패턴): SM3-2 64패턴(하한 64), 누락 0. 인접 상태 마진 위치별 0.682–0.699 V, 전체 0.590–0.593 V. SM3-3 대조 대상 114개 differ 0, 할 일 10 단일 sim run 세 자식(read-123·231·312)과 판정 배치 자식 differ 0.
- SM3-4: 기준 e5ba691 대 최종 496d4cd, 14입력 파일 316개 중 same 281, same-normalized 35, differ 0, 구조 덤프 differ 0. 정규화는 compare.py의 run.json 두 키, report.html 두 칸, batch.json 세 키만이다. SM2-4 slow 시험도 통과했다(2 passed).
- 시험: 판정은 `MKL_NUM_THREADS=1 uv run pytest -m slow -n 0 tests/multicell/test_sm3.py -k check`(jobs 2, 4 passed 2401.5 s, 프로세스 트리 최대 2.867 GiB)와 `-m slow -n 2 --dist loadgroup tests/multicell/test_sm3.py -k "patterns or sequential"`(5 passed 8350.7 s: 판정 배치 8337.5 s jobs 2, 부분 목록 4126.1 s jobs 1을 함께, 트리 최대 3.049 GiB, 프로세스 하나 PeakPagedMemorySize64 최대 2.373 GiB). BATCH_TIMEOUT_S = 실측 × 1.5: string-read-check 3600 s, string-patterns 12507 s, string-patterns-seq 6190 s. pytest 9.2 + xdist 3.8에서 xdist_group은 적용되지 않고 워커 배정은 시험 정의 순서를 따른다.
- 2026-12 실측(M3 뒤 진단): SM3-5 상대 차 0(세 점), V_th 1.8450325048238196 V 비트 같음. SM3-6 differ 0. WL 6 × 상태 2(64패턴·셀 384개, 8묶음 jobs 2): E–P 마진 전체 2.0160 V, V_read,0 0.6378 V(어림 2.017·0.635 V), V_read 0.59·0.69·0.79 V에서 상태 0–1 전류 비 8410·4767·2676, 판별 192/192, at 1152개 모두 ok. 진단이라 시험에 넣지 않는다.

## M4: 도구 호출

M2 템플릿 MACARONI 스트링을 도구(`sim tool`, `opentcad.tools`, 노트 `src/opentcad/tools/tools.md`)로 부른다. 스크립트 에이전트 `examples/agent/scripted_agent.py`는 n_wl 3·cell 1·pattern 330에서 ΔV_th ≤ 목표 5 mV인 최소 간격을 찾는다(사다리 240·120·60·30·20 nm 뒤 로그 보간·이분, 격자 0.5 nm, 예산 7 평가). ΔV_th는 pattern V_th − 기준 패턴(이웃 지움, 식 S10) V_th다.

| 번호 | 무엇 | 방법 | 한도 | 단위 | 방향 |
|---|---|---|---|---|---|
| SM4-1 | 스크립트 에이전트 끝까지(시험) | `sim tool`만으로 발견 → describe → 평가 → 결론 JSON, conclusion 스키마 통과, cache hit 재실행 결론 바이트 같음 | status found | - | 같음 |
| SM4-2 | 도구 ΔV_th 대 M2 스윕 | s 20·30·60·120·240 nm에서 max\|ΔV_tool − ΔV_M2\| | 1e-4 | V | 상한 |
| SM4-3 | 스키마·입력 거부(기본 묶음) | 스키마 파일 = 재생성, 함수 인자 = 입력 모델, 출력이 출력 모델 통과, 범위 밖 입력은 DEVSIM 전에 invalid_input | 어긋남 없음 | - | 같음 |
| SM4-4 | 불변(대조) | M3D 최종 대비 입력 14개 바이트, SM2-4, `make_strings.py --check` | differ 없음 | 파일 | 바이트 같음 |

- 2026-12 실측: SM4-1 결론 found, 최소 간격 46.5 nm, 구간 [46, 46.5] nm, ΔV_th 4.975 mV, 평가 6번(240·120·60·30·46.5·46 nm). cache hit 재실행 결론 바이트 같음.
- SM4-2 max 4.36e-6 V(한도 1e-4 V, 여유 23). s20·s30 셀 V_th는 M3 읽기 대조와 비트 같다.
- SM4-3: 기본 묶음 새 시험 75개, `-n 0` 시간 합 2.89 s = 하위 프로세스 시험 1.27 s + 나머지 1.62 s(나머지 ≤ 2 s, head 결정).
- SM4-4: M3D 최종 대비 입력 14개 바이트 대조, 입력 14개 differ 0, SM2-4 통과. 착지 트리 기본 묶음 2159 passed.
- 시험: `MKL_NUM_THREADS=1 uv run pytest -m slow -n 0 tests/multicell/test_sm4.py`(4 passed, 1310.8 s, jobs 2, 트리 최대 2.652 GiB). 실제 LLM 에이전트 실행은 진단이라 시험에 넣지 않는다(research/multicell.md 10절).

## M5: 동작 시퀀스
- 판정 카드는 `verify/cards_sequence.py`가 만든다. SM5-1 FN 기울기(첫 program op 걸음, 한도 0.03, 모든 걸음 η ∈ [0.90, 1.02], 전제 Q1), SM5-2a 전하 항등식(한도 1e-9, op 항 분모는 max(\|Σλ_끝\|, \|Σλ_시작\|)), SM5-2b 사다리꼴 대 상태(한도 1e-2), SM5-3 원통 1D FN 해석식(ΔV_sim ≥ 0.2 V 체크포인트, 한도 0.03, 마지막 세 점의 decade당 증분이 줄어드는 포화 조건, 전제 Q1), SM5-4 불변(M3D 최종 14입력 바이트 대조 differ 0, string1-s30-vread-p 대조, SM2-4, make_strings --check).
- 실측(fn-cell-long): SM5-1 0.0108(η 0.926–1.008), SM5-2a 1.6e-16, SM5-2b 1.43e-3, SM5-3 0.0086. 현실 셀(fn-cell-short, WL 30 nm): SM5-1·SM5-3 해당 없음(Q1), SM5-2a 4.1e-16, SM5-2b 2.24e-3. 창 program 3.63 V·erase −3.74 V, 유지 손실 0은 진단이다.
- SM5-4: 입력 14개 differ 0, 종료 코드 같음 14/14, vread 대조 differ 0, SM2-4 2 passed, make_strings --check 통과.
- 스레드: fn-tiny를 --threads 1과 4로 돌린 쌍은 all result files byte-identical; run.json differs only in parallel.threads (it records the thread count). 곧 모든 결과 파일이 바이트 같고 run.json은 parallel.threads(스레드 수 기록)만 다르다.
- 해석 시험은 식 F7 기준을 시뮬과 같은 `params.CONSTANTS`로 계산한다. CODATA 상수로 계산하면 fn-cell-long ΔV(1e-4 s)에서 약 6.3 mV 다르다.
- 시험: `MKL_NUM_THREADS=1 uv run pytest -m slow -n 0 tests/multicell/test_sm5.py`(5 passed, 1005.30 s, 두 셀 동시, 트리 최대 2.05 GiB). 기본 묶음 새 시험 8파일 68개 `-n 0` 합 1.56 s.
