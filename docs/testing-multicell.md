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
