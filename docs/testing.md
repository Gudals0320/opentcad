# 판정 기준

BRIEF 단계별 완료 기준을 시험으로 옮기는 정의: 기준 소자, 추출 방법, 판정에 쓰는 기준값, 허용 오차. 왜 그런지(유도, 잰 표, 근사 비교, 메쉬 근거, 함정)는 [docs/research/testing-basis.md](research/testing-basis.md)(아래 "basis")에 있다. 기준 번호(S1-1 등)는 리포트 카드와 시험 이름(`test_S1_1_*` 꼴)에 그대로 쓴다. DEVSIM 경로는 태그 v2.12.0rc2 기준이다.

## 0. 공통 규칙

**0.1 상수.** DEVSIM 2.12.0 `simple_physics.py` 기본값: q = 1.6e-19 C, k = 1.3806503e-23 J/K, T = 300 K, V_t = 0.0258872 V, ε_0 = 8.85e-14 F/cm, ε_si = 11.1 ε_0, ε_ox = 3.9 ε_0, n_i = 1e10 cm^-3, μ_n/μ_p = 400/200 cm²/(V·s), τ_n = τ_p = 1e-5 s(SRH, n1 = p1 = n_i). DEVSIM, 참조 솔버, 해석식이 반드시 같은 값을 쓴다. 단계에서 바꾸는 값은 그 단계에 적는다.

**0.2 부호·단위.** 단자 전류는 전극에서 소자로 들어가는 쪽이 양(`get_contact_current`와 같다). 1D A/cm², 2D A/cm(식에서 W = 1 cm), 3D A.

**0.3 잡음 바닥.** I_floor = max(max_c |I_c(모든 전극 0 V)|, max_k |Σ_c I_c(V_k)|). 리포트는 실행마다 적는다.

**0.4 점별 비교.** A(대상)와 B(기준)를 같은 바이어스 점에서 비교한다.
- e_k = |I_A,k − I_B,k| / |I_B,k|, 판정은 비교한 점의 max_k e_k.
- 제외: |I_B,k| < 1000 × max(I_floor,A, I_floor,B)인 점. 리포트에 "잡음 바닥 아래"로 남긴다.
- 덮개: 스윕마다(V = 0 빼고) 80% 이상 비교되어야 한다. 모자라면 "비교 불가(잡음)"로 실패.

**0.5 사실상 0.** 모든 전극 0 V에서 전극마다 |I_c| ≤ 1e-3 × I_min. I_min은 그 단계가 비교·추출에 쓰는 가장 작은 전류(단계마다 적는다).

**0.6 정밀도(결정).** 비교·검증 카드용 DEVSIM 실행은 extended(float128)로 돌린다: `set_parameter(name=..., value=True)`를 `extended_solver`, `extended_model`, `extended_equation`에. double 단자 전류는 역방향에서 1% 넘게 흔들린다(basis "정밀도와 전류 추출"). 참조 솔버는 1D 단자 전류를 재결합 적분 꼴로 낸다: I_anode = J_n,0 + J_p,M−1 + q Σ_{i=1}^{N−2} U_i V_i, I_cathode = −I_anode(edge 0이 anode 쪽).

**0.7 Newton.** DEVSIM `relative_error ≤ 1e-10`(권장 1e-12), `absolute_error` 1e10 이상. 비교하는 양쪽의 허용치를 같게 조인다. 참조 솔버는 |δψ|/V_t와 n·p 상대 갱신이 모두 1e-10 아래에서 멈춘다.

**0.8 추출(3–6단계).** I_d는 drain 전류, 스윕 간격 ΔV_g ≤ 10 mV(부임계 5 mV 권장).
- V_th: 정전류법. I_d = I_crit = 1e-7 A × W/L(2D: I_d/W = 1e-7 A / L)인 V_g를 log10 I_d 선형 보간으로. 최대 g_m 외삽은 참고로만.
- SS: I_d ∈ [1e-3, 1e-1] I_crit의 모든 점으로 V_g = a + SS · log10 I_d 최소제곱 기울기(mV/dec). 점 5개 미만이면 스윕을 촘촘히. 구간 하한은 누설과 I_floor보다 1000배 이상.
- DIBL = (V_th(0.05 V) − V_th(V_DD)) / (V_DD − 0.05 V), mV/V.
- Ion = I_d(V_g = V_d = V_DD), Ioff = I_d(V_g = 0, V_d = V_DD). Ioff < 1000 I_floor면 "< 1000 I_floor"로, Ion/Ioff는 하한으로 적는다.
- g_m 이동도: V_d = 0.05 V, V_g = V_th + 1.0 V에서 중앙 차분 g_m으로 μ_ext = g_m L / (W C_ox V_d), C_ox = ε_ox/t_ox.

## 1단계: DEVSIM 1D 다이오드 + 참조 솔버

기준 소자 `examples/diode1d.yaml`: Si x ∈ [0, 1] µm, anode x = 0, cathode 1 µm(옴). acceptor 1e17 [0, 0.5) µm, donor 1e17 [0.5, 1] µm. τ = 1e-7 s. 메쉬: 1D 메셔 선 (0, 10 nm), (0.5 µm, 1 nm), (1 µm, 10 nm) → 노드 257개. 스윕: 열평형 → anode 0 → 0.8 V(0.05 V), 열평형 → 0 → −2 V(0.1 V), cathode 0 V.

기준값(DEVSIM extended): 열평형 ψ(0) = −0.417252 V, ψ(1 µm) = +0.417252 V.

| V_anode (V) | 0.05 | 0.2 | 0.4 | 0.6 | 0.8 | −0.1 | −1 | −2 |
|---|---|---|---|---|---|---|---|---|
| I_anode (A/cm²) | 1.1778e-8 | 4.6143e-7 | 3.0365e-4 | 6.2211e-1 | 9.4038e2 | −9.5888e-9 | −5.9334e-8 | −1.0108e-7 |

| 번호 | 무엇 | 방법 | 허용 |
|---|---|---|---|
| S1-1 | 열평형 전위 | 같은 노드 max\|ψ_R − ψ_D\| / (max ψ_D − min ψ_D) | ≤ 1% |
| S1-2 | 접촉 전위 | \|ψ(1 µm) − ψ(0) − V_t ln(celec(N_R)·chole(N_L)/n_i²)\|, simple_physics 접촉식 | ≤ 1e-6 V |
| S1-3 | I–V | anode 전류, §0.4, B = DEVSIM extended | max e_k ≤ 1% |
| S1-4 | 키르히호프 | DEVSIM 실행, 비교한 점마다 \|I_a + I_c\|/\|I_a\| | ≤ 1e-3 |
| S1-5 | 열평형 전류 | §0.5, I_min = 9.6e-9(−0.1 V) | 전극마다 ≤ 9.6e-12 A/cm² |
| S1-6 | 메쉬 | 참조 솔버를 두 번 반분한 노드(1025개)에서, DEVSIM 기준 메쉬와 S1-3 방식 | ≤ 1% |
| S1-7 | 해석식(보조) | 0.45–0.65 V에서 짧은 다이오드 식(basis)과의 비 | \|비 − 1\| ≤ 5% |
| S1-8 | 같은 노드 | 참조 솔버에 DEVSIM의 노드 좌표·NetDoping을 그대로 넘겨 모든 점에서 비교. 전류 제외 문턱은 점별 바닥 max(\|I_c(0 V)\|, \|Σ_c I_c(V_k)\|)(두 실행 중 큰 값)의 1e7배 | max\|Δψ\| ≤ 1e-6 V, anode 전류 max e_k ≤ 1e-6 |

S1-4는 DEVSIM에만 적용한다(참조 솔버는 I_cathode = −I_anode로 정의). 기본 모델 넷이 아닌 1D 조합(srh 끔, Klaassen)은 참조 솔버·해석식이 풀지 못해 S1-1·3·4·6·7·8이 "해당 없음", S1-2·S1-5만 판정한다.

## 2단계: 물리 레이어 재구성

DEVSIM 원본 예제(원본 `python_packages`)와 같은 예제를 opentcad `physics/`로 조립한 실행을 같은 메쉬·파라미터·바이어스로 비교한다. 양쪽 extended, solve의 `relative_error = 1e-12`, 나머지 인자는 원본 그대로, `MKL_NUM_THREADS=1`. 예제: `examples/diode/diode_1d.py`, `examples/diode/diode_2d.py`, `examples/mobility/gmsh_mos2d.py`, `examples/mobility/gmsh_mos2d_kla.py`.

| 번호 | 무엇 | 방법 | 허용 |
|---|---|---|---|
| S2-1 | 단자 전류 | 점·전극마다 전자·정공 전류 각각 e_k, §0.4(제외 문턱 1e6 × I_floor). 덮개는 반도체로 이어진 접촉의 전압이 모두 같은 점을 뺀다 | ≤ 1e-6 |
| S2-2 | 전위 | 모든 노드 max\|Δψ\| | ≤ 1e-6 V |
| S2-3 | 운반자 | 반도체 노드 max\|Δn\|/n, max\|Δp\|/p | ≤ 1e-6 |
| S2-4 | 수렴 | 원본이 수렴한 모든 점에서 재구성판도 수렴 | 모두 |

## 3단계: 2D 장채널 MOSFET

n채널 평면형, 단위 폭당. Si x ∈ [0, 3] µm, 깊이 y ∈ [0, 1] µm(y = 0이 계면, 산화막은 y < 0), p 1e17. source·drain x ∈ [0, 0.5) / [2.5, 3] µm, y < 0.1 µm, n 1e20 상자. L = 2.0 µm. SiO2 t_ox = 10 nm, x ∈ [0.4, 2.6] µm. 전극: gate 산화막 윗면(`CreateOxideContact`, ψ = V_g, 일함수 없음), source Si 윗면 [0, 0.4] µm, drain [2.6, 3] µm, body 바닥면. τ = 1e-5 s. 스윕: V_d = 0.05 V에서 V_g 0 → 2.5 V(10 mV, 0.6–0.9 V는 5 mV). 메쉬: 계면 Si 쪽 첫 간격 ≤ 0.1 nm, 등비 ≤ 1.2로 y = 0.2 µm에서 ≤ 10 nm, 산화막 노드 ≥ 5, 접합 근처 ≤ 20 nm, 채널 가운데 ≤ 100 nm(근거 basis "3단계 메쉬"). 기준 소자 파일 `examples/mosfet2d.yaml`.

판정 기준값: SS_ref·V_th,ref는 그 실행의 파라미터(N_A, t_ox, T, μ_n, V_d, 상수)와 V_g 격자로 같은 물리의 장채널 1D Pao–Sah를 풀어 §0.8로 맞춘 값이다(기준 소자 79.8 mV/dec, 0.946 V). BRIEF 식 ln10·V_t·(1 + C_dep/C_ox) = 76.4 mV/dec는 함께 보고만 한다. 계산식과 입력은 basis "SS_ref 재현".

해석식 전제: (P1) L ≥ 2 × Brews L_min, (P2) 균일 기판(acceptor 상자 하나가 반도체 전체, donor는 source·drain n+ 둘), (P3) 상수 이동도(srh는 있어도 됨)이고 확장 모델이 없다, (P4) 일함수 없음, (P5) 선형 게이트 스윕(gate를 올리며 source·body 0 V, drain 고정 0.05 V). 어기면 S3-1·S3-2·S3-6(P1–P5), S3-7(P1–P4)은 "해당 없음"과 어긴 전제를 적는다. S3-3은 늘 판정, S3-4는 추출 점이 없으면, S3-5는 선형 게이트 스윕이 없거나(P5) 단채널이면(P1, 메쉬 수렴은 S4-3) `--mesh-check`보다 먼저 해당 없음이고, 장채널 선형 실행은 반분이 없으면 해당 없음, 반분이 실패하면 판정 못 함이다. 전제는 run.json만 읽는다.

| 번호 | 무엇 | 방법 | 허용 |
|---|---|---|---|
| S3-1 | SS | §0.8 SS와 SS_ref의 상대 차. 76.4도 보고 | ≤ 5% |
| S3-2 | 이동도 | §0.8 g_m 이동도, μ_in = 400 | \|μ_ext/μ_in − 1\| ≤ 10% |
| S3-3 | 열평형 전류 | §0.5, I_min = 1e-10 A / L(기준 소자 5e-7 A/cm), gate 전류는 정의상 0 | 전극 4개 각각 ≤ 1e-3 I_min(5e-10 A/cm) |
| S3-4 | 키르히호프 | extract.json의 모든 스윕에서 추출에 쓴 점마다 \|Σ_c I_c\|/\|I_d\|(I_d = 0이면 실패) | ≤ 1e-3 |
| S3-5 | 메쉬 수렴 | 기준 메쉬의 모든 간격을 이분한 메쉬로 같은 스윕(`sim run --mesh-check`) | SS·μ_ext < 1%, V_th < 2 mV |
| S3-6 | V_th(보조, 경고) | 그 실행의 V_th,ref와의 차. 넘어도 종료 코드에 들지 않는다 | ≤ 20 mV |
| S3-7 | SS_ref 재현 | 저장소 코드가 basis "SS_ref 재현"의 식·입력·스윕으로 계산 | SS 79.77 ± 0.05 mV/dec, V_th 0.946 ± 0.001 V, μ_ext/μ 0.954 ± 0.002 |

시험: S3-7과 배관 시험은 기본 묶음, 기준 소자 카드는 `-m slow`(기준 실행 한 번, S3-5 해당 없음), S3-5는 `-m meshcheck`(기준·반분 동시). `-m "slow or meshcheck"`는 `--mesh-check` 실행 하나를 함께 쓴다. 기본 묶음은 xdist `-n 12`로 돌고, 파일 하나만 돌릴 때와 slow·meshcheck는 `-n 0`을 붙인다.

## 4단계: 2D 단채널과 모델 확장

3단계 소자에서 L ∈ {2.0, 1.0, 0.5, 0.35, 0.25} µm만 바꾼다(겹침 0.1 µm). V_DD = 1.5 V. 길이마다 V_d = 0.05, 1.5 V에서 V_g 0 → 2.5 V.

| 번호 | 무엇 | 방법 | 허용 |
|---|---|---|---|
| S4-1 | V_th roll-off | ΔV_th(L) = V_th(L) − V_th(2 µm), V_d = 0.05 V | L ≤ 0.5 µm에서 L이 줄 때마다 2 mV보다 크게 감소. L = 1 µm \|ΔV_th\| ≤ 10 mV |
| S4-2 | DIBL | §0.8 | L ≤ 0.5 µm에서 줄 때마다 2 mV/V보다 크게 증가. L = 2 µm ≤ 10 mV/V |
| S4-3 | 메쉬 | 가장 짧은 L, 간격 이분(S3-5와 같은 방법) | V_d마다 V_th 차 ≤ 그 V_d roll-off \|V_th(L) − V_th(2 µm)\|의 10%, DIBL 상대 차 ≤ 10%, 반분 값으로도 S4-1·S4-2 경향 성립 |
| S4-4 | 모델 끔 | 확장 모델을 모두 끈 실행과 이전 결과(확장 모델 이전 코드로 만든 고정본 `tests/data/stage4b_baseline/`, S2-1–S2-3 방법, S2-1 덮개 80% 이상) | ≤ 1e-6 |
| S4-5 | 모델 켬 | 아래 조건에서 차이의 부호, 모델 유도 노트(`src/opentcad/physics/<모델>.md`) 어림값과 0.3–3배 | 모델마다 |

| 모델 | 조건 | 켰을 때 | 바뀌지 않을 곳 |
|---|---|---|---|
| 속도 포화(`philips_fulljac`) | L = 0.5 µm, V_g = V_d = 1.5 V | Ion 감소 | V_d = 0.05 V I_d ≤ 5% |
| 밴드갭 축소 | n 쪽 1e20인 1단계 다이오드, 0.5 V | 순방향 전류 증가 | — |
| Fermi–Dirac | 같은 n+/p, 열평형 | V_bi 증가 | 1e17 영역 ψ ≤ 1 mV |
| 충돌 이온화 | 3단계 소자 L = 0.5 µm, V_g = V_d = 1.5 V | body 전류(섭동 어림과 0.3–3배), I_d 증가 | 1단계 다이오드 0–0.6 V ≤ 1% |
| density gradient | 3단계 소자 L = 2 µm, V_d = 0.05 V | V_th 증가, 계면 n 감소 | 1단계 다이오드 순방향 0.3–0.6 V ≤ 1% |

Liu 모형 값은 판정이 아니고 리포트에 나란히 적는다(basis "4단계 참고값"). density gradient 근거 예제는 devsim/devsim_density_gradient(58bc1bb). 전류가 흐르는 조건의 결과는 진단으로 본다. S4-5 실행 조건: 속도 포화·충돌 이온화 쌍은 L = 0.5 µm에서 V_g 0 → 1.5 V를 0.1 V 간격, 반복 상한 100으로 돌리고 V_th·SS를 추출하지 않는다. 켠 쪽과 끈 쪽은 같은 허용치·같은 바이어스 경로를 쓰고, 켜는 모델은 끈 열평형에서 시작한다. 모든 쌍은 relative_error 1e-12다.

- 속도 포화: 쌍은 sat(V_d 1.5 V)·lin(V_d 0.05 V)이고 켠 쪽은 `continuity.electron_element` + `velocity_saturation.philips_fulljac`다. 원본 Jacobian인 `velocity_saturation.philips`는 1e-12에서 수렴하지 않아 판정에 쓰지 않는다(basis "모델 켬·끔 조건(S4-5)의 까닭").
- 충돌 이온화: 쌍은 sat 하나(V_d 1.5 V)이고 구동력은 매끄러운 E∥J 사영이다(`impact_ionization.md`). 크기는 끈 자식 필드로 계산한 섭동 어림과 켠 자식 body 전류의 비로 판정한다. I_d 증가는 V_g = V_d = 1.5 V에서 부호만 본다. Hu 해석식 비는 리포트 진단이고 판정이 아니다.
- density gradient: 쌍은 L 2 µm에서 4a 격자를 2.5 V까지 쓴다. 어림은 노트의 V_th 이동이고, 다이오드 불변은 순방향 0.3–0.6 V만 본다(역방향은 진단). 모듈은 원본 devsim_density_gradient `test_1d.py` 전자 경로의 MOSCAP(t_ox 1.5·3 nm, N_A 1e17·1e18·1e19, −1.1 → 5 V)을 점마다 재현한다: max\|Δψ\|·max\|ΔΛ\| ≤ 1e-6 V, max\|Δn\|/n ≤ 1e-6(`tests/stage4b/test_dg_moscap.py`, slow, 원본 소스가 없으면 실패).
- 긴 배치의 멈춤 감시(QA 도구, 판정 아님)는 한 목표에서 반분 걸음이 바닥(step < 2 × min_step)에 닿은 시도가 네 번 실패할 때만 멈춘다. 바닥 위 실패, 고정 바이어스 ramp 실패, 진단 자식의 실패, 스윕이나 목표가 바뀐 뒤의 실패는 세지 않는다. 벽시계 한도(7200 s)는 따로 둔다.

시험: S4-1·S4-2는 `-m slow`(기준 배치 `examples/shortchannel/batch.yaml` 한 번), S4-4·S4-5는 `-m slow`(비교 배치 `examples/models/compare.yaml` 한 번), S4-3은 `-m meshcheck`(`--mesh-check` 배치). 기본 묶음에는 S4 판정 없이 작은 배치 스모크와 합성 데이터 시험만 둔다. 결과 불변: 같은 입력이면 jobs·threads가 달라도 `<sweep>.iv.csv`, 필드 npz, `mesh.npz`, `solver_log.csv`, `extract.json`, `batch-extract.json`, 배치 `verify.json`이 바이트로 같다(run.json·batch.json·engine.log·report.html은 시각·병렬 설정이 들어 있어 대상이 아니다). 배치의 L = 2 µm, V_d = 0.05 V 자식은 3단계 기준 실행과 바이트로 같다.

## 5단계: 3D 구조와 메쉬

4단계 L = 1.0 µm 단면을 z로 W = 0.5 µm 늘인 소자(`examples/mosfet3d/`). 측면은 자연 경계, 측면 산화막·게이트 없음. 판정 단면 c20: x 간격 20 nm(가운데 1 µm 선만 60 nm), y는 4단계 그대로. Gmsh transfinite 단면을 z로 5층 쌓아 Kuhn 순서 사면체로 나누고(Gmsh extrude 사면체는 box 부피가 어긋난다, basis "5단계 근거"), 비교용 2D는 같은 단면 메쉬. 스윕: V_d = 0.05, 1.5 V에서 V_g 0 → 2.5 V(50 mV, 0.6–1.0 V는 10 mV).

| 번호 | 무엇 | 방법 | 허용 |
|---|---|---|---|
| S5-1 | 전류 | 점·전극마다 I_3D와 W·I_2D(W = 0.5e-4 cm), §0.4(제외 1000 × max(I_floor,3D, W·I_floor,2D)). 전 구간이 제외 문턱 아래인 전극은 판정에서 빼고 verify.json에 "판정 제외"와 최대 \|I\|·문턱을 남긴다. 0 < 덮개 < 80%인 전극은 실패 | 쌍마다 판정 전극 ≥ 1, 판정 전극마다 ≤ 2% |
| S5-2 | 추출값 | V_th 차, SS 상대 차 | ≤ 2 mV, ≤ 2% |
| S5-3 | 열평형·키르히호프 | S3-3, S3-4와 같게(I_min × W) | 같음 |
| S5-4 | z 균일성(진단) | 같은 (x, y) 열에서 z 방향 ψ 변화, n 변화(그 열의 max n으로 나눔) | 보고만 |

시험: S5-1…S5-4는 `-m slow`(폭 비교 배치 `examples/mosfet3d/compare.yaml` 한 번, 약 36분). 기본 묶음에는 짧은 스윕 3D 시험(작은 구조의 실행·결과 불변, 폭 비교 jobs 2 배치의 S5-1·S5-3)만 둔다. 3D 결과도 jobs·threads·MKL 스레드가 달라도 4단계 목록과 `mesh.msh`가 바이트로 같다(MKL CBWR).

## 6단계: 3D 나노 소자

**6a.** devsim/devsim_3dmos(405b058) `ieee/sweeps.py --model bulk --no-hfs` 흐름(`mos90.py`)을 같은 메쉬 `cubit01_interface.gmsh`에서 원본(O)과 opentcad(N)로 같은 도핑·solve 순서로 풀어 S2-1–S2-4(2단계 방법, MKL은 3D 규칙 CBWR). 경로: V_d 0.1·0.2 V, V_g −0.1 → 1.0 V.

**6b.** GAA 나노시트: 채널 두께 5 nm × 폭 20 nm, 4면 SiO2 1 nm, W_eff = 50 nm. FinFET: 핀 8 × 30 nm, 매몰 산화막 20 nm, 3면, W_eff = 68 nm. 공통: L_g = 20 nm(GAA는 1 µm도), 채널 p 1e15, source·drain n+ 1e20 급접합 게이트 밖 20 nm, 전극 source·drain 끝면과 gate 산화막 바깥면(일함수 없음), V_DD = 0.7 V.

| 번호 | 무엇 | 방법 | 허용 |
|---|---|---|---|
| S6-1 | 장채널 GAA SS | L_g = 1 µm, V_d = 0.05 V, §0.8 | 59.3 ≤ SS ≤ 61.4 mV/dec |
| S6-2 | 단채널 건전성 | L_g = 20 nm, V_th·SS·DIBL·Ion/Ioff | SS ≥ 59.3 mV/dec, DIBL ≥ 0, Ion > Ioff |
| S6-3 | 양자 보정 켬·끔 | 장채널 GAA V_th 차 | ΔV_th > 0, 7–63 mV(E_1/q ≈ 21 mV의 자릿수) |
| S6-4 | 운반자 분포(진단) | 켬에서 계면 n과 봉우리 위치 | 계면 n 감소, 봉우리 안쪽 |

판정 메쉬(전체 단면, 대칭 자르기 없음): 계면 0.2 nm, GAA 시트 가운데 y 0.5·z 1 nm, FinFET fin 가운데 y 2·z 1 nm·BOX 바닥 5 nm, x 접합 0.5 nm·끝 2 nm·채널 가운데 2 nm(L 1 µm 200 nm). 스윕: L 20 nm는 V_d 0.05·0.7 V에서 V_g 0 → 0.7 V 10 mV(FinFET은 −0.2 V부터, 시작점까지는 열평형에서 ramp), L 1 µm는 V_d 0.05 V에서 0 → 0.6 V(0.25 V까지 50 mV, 위는 10 mV). S6-3·S6-4는 L 1 µm 끔·켬 짝(`gaa-L1000-dg.yaml`).

시험: 6a S2·충실도와 S6 판정은 `-m slow -n 0`(단채널 `examples/nanosheet/short.yaml`, 장채널 `long.yaml` 배치 한 번씩). 기본 묶음에는 상자 3D 스모크 하나와 메쉬·구조·항등식 시험만 둔다.

## 멀티셀 M1: 축대칭 2D 전하 트랩 셀

3D NAND macaroni 셀 하나를 원통 좌표(x = r, 축 x = 0, y = z)로 푼다(`examples/multicell/`). 반지름 방향: core SiO2 0–15 nm, 채널 Si 15–25 nm(p 1e17, 양끝 100 nm n+ 1e20), 터널 SiO2 25–30 nm, Si3N4 30–36 nm, 차단 SiO2 36–44 nm. gate는 r = 44 nm 바깥면의 WL 구간(oxide, 일함수 없음), source·drain은 채널 고리의 z 끝면(ohmic)이다. 판정 셀은 긴 게이트(`cell-long-*`, WL 0.5 µm)이고 현실 크기(`cell-short-*`, WL 30 nm)는 진단이다. 갇힌 전하는 질화막 안 WL 구간의 균일 부피 전하 상자(−2e19, −1e19, +5e18 cm^-3)다. 모델은 poisson·continuity·srh·mobility.constant와 고정 전하다.

V_th는 §0.8 정전류(W_eff = 2π·채널 바깥 반지름, V_d = 0.05 V)다. ΔV_th 해석식(`src/opentcad/physics/fixed_charge.md` 식 4–6): 원통은 ΔV_th = −∫ Q_enc(r)/(2π ε(r) r) dr(Q_enc는 r 안쪽 질화막 전하, 단위 길이당), 평면 극한은 ΔV_th = −(1/ε)∫ x ρ(x) dx이다. 전제: (Q1) 긴 게이트 L ≥ 10 × (gate 반지름 − 반도체 바깥 반지름), (Q2) 기준과 전하 실행의 정전류 I_crit가 같다, (Q3) 전하 상자가 게이트 z 구간 안에 있다. 어기면 SM1-1은 해당 없음과 까닭이다. 정전류 V_th는 I_floor 위에서만 정의되므로 쌍마다 i_crit를 batch-extract에 남긴다.

스윕: 떠 있는 p 몸체는 음전하에서 0 V 열평형 뒤 수렴하지 않으므로 gate 스윕은 V_th0 + ΔV_th,해석 − 0.3 V에서 시작하고, 0 V 열평형을 점 0으로 저장한 뒤 gate = from에서 열평형을 다시 푼다(H-10b). 원통·수직 gate 셀은 3단계 전제 P7(평면 수평 gate 벌크 소자) 위반이라 S3-1·S3-2·S3-5·S3-6·S3-7은 해당 없음이고 S3-3·S3-4는 판정한다.

| 번호 | 무엇 | 방법 | 허용 |
|---|---|---|---|
| SM1-1 | ΔV_th 대 원통 해석식 | 긴 게이트 쌍(전하 0 기준, 전하 셋)마다 \|ΔV_th/ΔV_th,해석 − 1\| | 각 쌍 ≤ 5% |
| SM1-1d | 해석식 차(진단) | SM1-1과 같은 값, 경고라 종료 코드에 들지 않는다 | ≤ 1% |
| SM1-2 | 원통 기하·전하 적분 | 실행마다 run.json `geometry_check`의 합 항목(영역 부피 = 회전체 부피, 전극·계면 넓이 = 회전면 넓이, 상자 총전하)의 상대 오차 최댓값. 노드별 비교(`node_volume_max`)는 보이기만 한다 | ≤ 1e-12 |
| SM1-3 | 평면 극한 | 같은 스택을 R0 = 0.1·1 µm 옮긴 원통 셀과 직교 2D 셀(`planar.yaml`): 원통 쌍마다 \|ratio_sim/ratio_해석 − 1\|의 최댓값, 모든 쌍 \|ΔV/ΔV_해석 − 1\| ≤ 1%, \|1 − ratio_sim\|이 R0와 함께 준다 | ≤ 1e-3 |
| SM1-4 | 전하 0과 직교 불변 | 값 0 전하 상자 실행과 전하 없는 실행의 결과 바이트, 직교 1–6단계 결과 바이트 | 바이트 같음 |

시험: SM1-1·SM1-3은 `tests/multicell/test_sm1.py`(`-m slow -n 0`, `trap-long`·`planar`·`trap-short` 배치를 jobs 2로, 약 33–50분). SM1-4 원통 스모크도 slow다. 기본 묶음에는 원통·전하 작은 구조(`tests/data/multicell/`)의 기하·조립·입력 시험만 둔다.
