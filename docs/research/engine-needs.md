# 7단계 검토: 엔진 수준 확장 필요성

작성: 2026-12-03. 대상: DEVSIM 2.12.0(PyPI, 태그 v2.12.0rc2 = ed66f03), mkl 2026.2.1, Windows 11, Ryzen 9 9900X 32 GB.
근거: docs/research/devsim-upstream.md, docs/experiments/devsim-parallel.md, docs/research/testing-basis.md, .atrium/records/(perf-3d, diode-devsim lib-check, m5·m6 계획 실측), DEVSIM 소스(%TEMP%/opentcad-devsim-v2.12.0rc2), devsim/devsim GitHub(읽기만), 이 검토에서 돌린 짧은 실험(아래 3절).

## 결론 먼저

- **지금 7단계(C++ fork)를 시작할 이유는 없다.** 1–6단계에서 만난 엔진 쪽 결함·한계 21건(1절 A1–A10, B1–B11) 가운데 C++를 고쳐야만 풀리는 것은 없다. 정확성 결함은 모두 Python 층에서 피해 갔고 시험이 지킨다. 남은 용량 한계 하나(3D 직접 풀이 메모리, 프로세스 하나 12 GB에서 약 11만 노드)는 DEVSIM 2.12.0에 이미 있는 공개 확장점(`direct_solver="custom"` + `solver_callback`)으로 먼저 풀어 볼 수 있다.
- **DEVSIM 새 버전도 없다.** 2.12.0(2026-11-16) 뒤 릴리스·태그가 없고, 준비 중인 r2.12.1 브랜치는 서식·판 번호 커밋 두 개뿐이다. 우리가 찾은 결함 셋(Fermi.cc, mos_physics Eparallel, DG 2D 계수)은 upstream에서 고쳐지지도 보고되지도 않았다.
- **이 검토에서 새로 찾은 것 셋.**
  1. R11(DG와 충돌 이온화를 2D 이상에서 함께 켜지 않음)은 엔진 없이 풀었다(v1 후속 묶음, 7dad846). 내장 EdgeNodeVolume이 2D·3D에서 EdgeCouple·EdgeLength/(2·dim)과 상대 2e-16 안에서 같다(실험 1). DG의 edge 부피 적분 대상을 dim × del_log_n2로 두고 내장 EdgeNodeVolume을 함께 써, 영역 파라미터를 바꾸지 않고 0.5·EC·EL 적분을 얻는다.
  2. DEVSIM은 Newton 수렴을 갱신량 노름으로만 판정한다. 그래서 부정확한 선형 풀이를 붙이면 틀린 해가 수렴으로 돌아온다(실험 3: 1.6만 노드 3D에서 ILU-GMRES 콜백이 status ok인데 전류가 모든 바이어스 점에서 같은 값으로 멈췄다). 외부 풀이를 쓰려면 콜백 안에서 잔차(b) 노름을 따로 감시해야 한다.
  3. 내장 iterative 풀이(`solver_type="iterative"`)는 extended에서 "GMRES not implemented for extended precision"으로 막힌다(실험 2). 그리고 extended 모드에서도 Pardiso 인수분해는 double이다(MKLPardisoPreconditioner.cc:257–322가 float128 행렬을 double로 바꿔 넘긴다). 그러니 외부 double 풀이로 바꿔도 정밀도 등급은 그대로다.
- **문턱(이것이 생기면 fork를 다시 본다).** 판정이나 멀티셀에 꼭 필요한 3D 문제가 프로세스 하나의 메모리 예산을 넘는다(12 GB에서 기본 모델 약 10.8만, DG 약 8.2만, 요소 전류 약 6.2만 노드). 그리고 7절 "할 일 2"의 Python 콜백 풀이(MKL Pardiso out-of-core, MUMPS·PETSc)가 결과 불일치, 반복 시간 1.3배 초과, 콜백으로 닿지 않는 기능 가운데 하나로 실패한다. 그 전의 첫 항목도 C++가 아니라 콜백이다.

## 1. 항목 목록

원인 칸: C++ = DEVSIM 엔진(src/), pp = DEVSIM python_packages(lib/devsim/python_packages), 별도 = devsim_density_gradient·devsim_3dmos 저장소, MKL = 수학 라이브러리.

### 1.1 정확성 결함

| # | 항목 | 어디서(단계·수치) | 원인 | 지금 우회와 비용 |
|---|---|---|---|---|
| A1 | Fermi.cc Joyce–Dixon 1차 계수 0.5/√π(맞는 값 1/√8), 큰 u 상수 3π/4(맞는 값 3√π/4). 도함수 dExpansiondx는 맞는 3√π/4를 써서 값과 도함수도 서로 어긋난다 | 4b. Fermi(0) 0.8004(정확 0.7651), Fermi(2) 3.166(2.824), InvFermi(3.571) 2.2233(2.4786) | C++ src/MathEval/Fermi.cc(마지막 커밋 a9607d0, 2023-05) | 자체 Joyce–Dixon + Sommerfeld 식(fermi_dirac.md). 실행 비용 없음, 노트·시험 유지 |
| A2 | mos_physics.CreateNormalElectricFieldFromCurrentFlow가 Eparallel 도함수를 Potential에만 만든다 → Philips 속도 포화 Jacobian의 Electrons·Holes 열이 0 | 4b. Newton 오차가 반복당 0.5–0.7배로만 준다 | pp | 자체 velocity_saturation.philips_fulljac. 원본 philips는 카탈로그에 원본대로 남김 |
| A3 | devsim_density_gradient setup_edge_volume의 2D 계수 0.25(맞는 값 0.5) | 4b·6. S4-5 V_th 이동 38.0(0.25) 대 28.65 mV(0.5) | 별도(58bc1bb, 그 뒤 커밋 없음, 이슈 없음) | dim × del_log_n2를 내장 EdgeNodeVolume으로 적분(계수 0.5와 같은 값). 비용 없음 |
| A4 | devsim_3dmos mos90.py source_ox·drain_ox custom equation Jacobian 열이 sieq[j] 자리에 sieq[i] | 6a | 별도 | 원본 충실도 판정이라 O·N 둘 다 원본대로 둔다. 판정 영향 없음 |
| A5 | 해가 NaN이어도 solve가 converged로 돌려준다 | 6단계 3D DG: drain 0.01 → 0.05 V 한 걸음. 판정 배치 DG 켬 자식도 한 번 | C++ Equation.cc:287–312: 상대 오차 최대값을 `if (nrerror > rerr)`로 찾아 NaN은 비교가 거짓이라 건너뛴다 | runner `_guarded`(B-11): 해 보관 → 유한 검사 → 직전 해로 되돌리고 미수렴 기록 → 반분. 비용: solve마다 해 복사·검사(작음) |
| A6 | Newton 수렴이 갱신량 노름만 본다(잔차 기준 없음) | 이 검토 실험 3. upstream #172(MKL 2025.0.0이 0 갱신을 돌려 수렴처럼 보임)도 같은 꼴 | C++ Newton.cc:785 | 내장 Pardiso에서는 드러나지 않았다. 외부 풀이를 붙일 때만 문제다: 콜백이 받는 b(= 잔차)의 노름을 반복마다 기록하고 줄지 않으면 status False로 실패시킨다(Python) |
| A7 | 빈 전극: 2D 격자 바깥 경계 선의 전극, 조각 간격(2.6e-10 cm)에 걸린 전극, 노드를 공유한 뒤 전극이 오류 없이 노드 0개 | 1·3단계 | C++ meshing | 공기 1 nm 두르기, 모든 노드 명시, 전극 노드 수 검사, 조각 간격 거부. 비용: 방정식 없는 공기 영역 노드 |
| A8 | 3D 요소 NodeVolume·ElementEdgeCouple이 부호 없는 면적을 쓰고, 2D 둔각 삼각형은 abs(cot θ)를 쓴다 | 우리 메쉬(텐서 격자·Kuhn 사면체)에서는 없음. Gmsh extrude Left는 box 부피 1.333배였다(5단계) | C++. upstream #171(재열림 #31), #182(유지자 "곧 고칠 수 있다", 커밋 없음) | Kuhn 분할, 영역마다 Σ NodeVolume = 부피·EdgeCouple 유한·음수 없음 검사. 비정렬 메쉬(Cubit 등)를 멀티셀에 쓰면 다시 본다 |
| A9 | 산화막 전극에 get_contact_current(…, ElectronContinuityEquation)가 "Could not find contact equation" | 3단계 | C++(설계상 산화막 전극에 연속 방정식 없음) | iv.csv gate 전류는 정의상 0.0. 비용 없음 |
| A10 | log_damp가 V_t 대신 고정 0.0259 V로 줄인다 | 1단계 | C++ Equation.cc:156 | 수렴 경로만 바꾼다. 조치 없음 |

### 1.2 기능 한계

| # | 항목 | 어디서 | 원인 | 지금 우회와 비용 |
|---|---|---|---|---|
| B1 | msh 2.1·2.2만 읽는다(Gmsh 기본 4.1 거부) | 1단계 lib-check | C++ src/meshing/GmshParser.y. upstream도 그대로 | Mesh.MshFileVersion 2.2. 비용 없음 |
| B2 | 내장 메셔는 1D·2D만 | 5·6단계 | C++ | Gmsh 늘이기와 자체 상자 메쉬(msh 2.2). 유지자도 Python 메쉬 생성(examples/diode/pythonmesh3d.py)을 권한다 |
| B3 | 방정식별 edge 부피 모델 선택이 없다. edge_node0·1_volume_model은 영역 파라미터 하나이고, 내장 NodeVolume은 solve 때 내장 이름 EdgeNodeVolume에서 다시 평가된다(NodeVolume.cc derived_init이 "EdgeNodeVolume"을 콜백으로 등록) | 4b·6. R11: 2D 이상에서 DG + 충돌 이온화 거부(풀림) | C++ 설계 | R11은 v1 후속 묶음에서 풀었다(7dad846). 내장 EdgeNodeVolume = EC·EL/(2·dim)(2D·3D 상대 2e-16)이므로 DG 항을 dim·del_log_n2로 적분하면 파라미터를 내장 값 그대로 두고 0.5·EC·EL 적분이 된다. 원통 좌표(멀티셀 M1)는 노드 부피를 opentcad Pappus 계산(`physics/cylindrical.py`)으로 node_volume_model에 넣고 edge 부피 파라미터는 설정하지 않는다. DEVSIM CylindricalEdgeNodeVolume은 @n0을 0으로 덮어 쓸 수 없고(devsim-upstream.md 7절), 원통에서는 켜기 규칙 R12가 poisson·continuity·srh·mobility.constant 밖의 모델을 거부한다. DG는 조립 항등식 검사도 거부한다 |
| B4 | 다른 스레드의 동시 호출은 RuntimeError, 상태는 프로세스 전역(GlobalData 싱글턴) | 1단계부터 | C++(2.12.0 #177, 의도된 막음) | 프로세스 병렬. 비용: 자식마다 바닥 약 1.55 GiB(spawn 인터프리터 import), 동시 수가 메모리로 묶인다 |
| B5 | 모델 평가 스레드가 1.6–1.75배에서 포화(2D는 선형 풀이 한 스레드, Amdahl) | 4a | C++(조립만 병렬) | 프로세스 병렬이 처리량에서 우세(6 동시 4.35배). 조치 없음 |
| B6 | MKL 재현성: CBWR 없이 3D MKL 다중 스레드는 실행마다 상대 6e-8 다르다. CBWR은 MKL 계산 전에만 켤 수 있고 2D 바이트를 바꾼다 | 5단계 | MKL | 3D는 load_devsim 직후 CBWR AUTO,STRICT, 3D 시험은 하위 프로세스. 비용: 3D 실행마다 새 프로세스 |
| B7 | double 정밀도: 단자 전류 잡음 1e-10–1e-9 A/cm², 2D V_d 1.5 V 램프 실패, 3D 열평형 드리프트-확산 미수렴 | 1·3단계, perf-3d | C++(조립 정밀도)·물리 | extended(float128 조립 + double 인수분해). 비용: 1D 2.7배, 2D 4.7배 |
| B8 | 3D 직접 풀이 메모리: 반복 시간 N^1.6–1.9, 메모리 N^1.2–1.3. 프로세스 하나 12 GB에서 약 11만 노드, 50만 노드 65–76 GB, 100만 노드 155–180 GB | perf-3d, 5·6단계. cubit02(68,845 노드, 요소 모델) 13.23 GiB로 6a에서 뺐다. 6b 판정 메쉬는 12 GB 안에 들게 간격을 골랐다 | C++ 풀이 설정: MKLPardisoPreconditioner의 iparm이 코드에 박혀 있다(iparm[59] out-of-core 꺼짐, iparm[3] 반복-직접 꺼짐, iparm[7] 반복 개선 0) | 메쉬 간격 고르기, 메모리 어림으로 동시 수 묶기, 목표 풀이(2D 7.7배). 비용: 3D 해상도 상한. 공개 확장점(2절)은 아직 쓰지 않았다 |
| B9 | 내장 iterative 풀이가 extended에서 막힌다 | 이 검토 실험 2 | C++ | 해당 없음(쓰지 않음) |
| B10 | 비국소 결합(WKB 터널링 경로, 비국소 BTBT)을 위한 API 없음 | 멀티셀 M5는 국소 FN(음극 전계 하나, 잔차 밖 후처리)으로 비켜 갔다. 원통 곡률·게이트 끝 2D 전계·트랩층 전하가 장벽 모양을 바꾸는 효과(국소 FN이 프로그램에서 1.8–3.5배 크다는 어림)나 직접 터널링을 판정할 때 WKB가 필요하다 | C++ 설계 | 공개 확장점 custom_equation(Python이 행렬 항을 직접 넣는다, 6a mos90.py가 쓴다)이 있다. 성능은 재지 않았다 |
| B11 | DEVSIM 원본 3D 예제가 본 저장소에 없음(testing/gmsh_mos3d.geo만) | 6a | 별도 저장소 | devsim_3dmos 커밋 고정 |

## 2. 엔진을 고치지 않고 풀 길(공개 확장점)

DEVSIM 2.12.0 소스에서 확인했다.

| 확장점 | 무엇을 하나 | 이 검토의 확인 |
|---|---|---|
| set_parameter(direct_solver="custom") + solver_callback(2.4.0부터) | Newton 반복마다 Python 함수가 init / factor(Ap, Ai, Ax를 CSC 또는 CSR로, is_same_symbolic) / solve(b → x)를 받는다(ExternalPreconditioner.cc). extended에서도 행렬은 double로 넘어온다 | 실험 2·3: 동작한다. 2D·3D 작은 구조에서 Pardiso와 바이어스 점 전류 상대 4e-16 안 |
| get_equation_numbers(device, region, equation, variable) | 행 번호 ↔ 방정식·변수 대응. 블록(fieldsplit) 전처리기를 Python에서 짤 수 있다 | 문서만 확인 |
| get_matrix_and_rhs(format) | 지금 Jacobian과 잔차를 꺼낸다(진단·잔차 검사) | 문서만 확인 |
| custom_equation(name, procedure) | Python이 행렬·잔차 항을 직접 더한다(비국소 결합, 회로) | 6a mos90.py가 쓴다 |
| equation의 edge_volume_model·volume_node0_model·volume_node1_model, 영역 파라미터 edge_node0·1_volume_model·node_volume_model | 적분 부피 고르기 | 실험 1이 R11을 푸는 근거 |
| solve(info=True) | 반복별 오차 dict | 이미 씀 |
| DEVSIM_MATH_LIBS, DEVSIM_BLAS_PREFIX·SUFFIX(2.11.1) | 다른 BLAS/LAPACK | 쓰지 않음 |

콜백 경로의 한계(fork가 필요해질 수 있는 곳):
- 반복마다 행렬 값 배열이 C++ → Python으로 복사되고 x가 Python 시퀀스로 돌아온다. 큰 3D에서 이 비용은 재지 않았다(x를 array('d') 버퍼로 돌려주면 줄어든다. DEVSIM umfshim이 그렇게 한다).
- 콜백은 double만 받는다. 선형 풀이를 float128로 하려면 C++를 고쳐야 한다. 다만 지금 내장 Pardiso도 double이라 새로운 손실은 아니다.
- 수렴 판정(A6)은 콜백에서 잔차로 보완할 수 있다. 판정 기준 자체(잔차 기준 수렴)를 바꾸려면 C++다(upstream #134 "convergence test callback" 열림).

## 3. 실험

스크립트는 runner.run_structure를 그대로 부르고 devsim.solve를 감싸 (1) 첫 solve 전에 영역마다 내장 EdgeNodeVolume과 EdgeCouple·EdgeLength/(2·dim)을 비교하고 (2) 모드에 따라 solver_callback을 건다. extended, 모델 평가 스레드 6, MKL_NUM_THREADS=1(3D는 runner가 CBWR와 스레드 몫을 정한다). 다른 작업이 함께 돌아 시간은 ±30%로 읽는다. 메모리는 프로세스 PeakPagefileUsage. 스크립트·결과는 세션 scratchpad exp/(저장소 밖, 커밋하지 않음).

### 실험 1: 내장 EdgeNodeVolume 항등식

| 구조 | 메쉬 | 영역별 max abs(EdgeNodeVolume − EC·EL/(2·dim)) / max EdgeNodeVolume |
|---|---|---|
| tests/data/stage3/mosfet2d_tiny.yaml | 2D 내장 메셔 | air 2.0e-17, ox 1.0e-46, si 2.3e-17 |
| tests/data/stage6/tiny3d-kla.yaml | 3D Gmsh 늘이기 Kuhn | ox 1.5e-16, si 1.0e-16 |
| tests/data/stage6/tiny-box-gaa.yaml | 3D 상자 | ox 1.4e-16, si 1.4e-16 |
| 중간 3D(tiny3d-kla 간격을 줄인 15,730 노드) | 3D 늘이기 Kuhn | ox 1.7e-16, si 1.8e-16 |

소스로도 같다: 2D·3D EdgeNodeVolume은 요소 ElementNodeVolume의 edge 합이고(EdgeNodeVolume.cc), EdgeNodeVolumeAssemble은 적분 대상 × edge_node0_volume_model을 두 끝 노드에 같은 부호로 더한다(Equation.cc:918–960). 그러니 dim × del_log_n2 × EdgeNodeVolume = 0.5 × EC × EL × del_log_n2다.

### 실험 2: 선형 풀이 바꾸기(작은 구조)

| 구조(방정식 수) | 풀이 | 결과 | 바이어스 점 전류, 내장 Pardiso 대비 최대 상대 차 | solve 시간 합 |
|---|---|---|---|---|
| 2D tiny(1,449) | 내장 Pardiso | ok | 기준 | 1.67 s |
| | scipy SuperLU(콜백) | ok | 1e-15 수준(열평형 1e-27 A 잡음 전류만 다름) | 0.86 s |
| | scipy ILU(drop 1e-5) + GMRES | 실패: "Factor is exactly singular" | – | – |
| | 행 스케일링 ILU(drop 1e-6, fill 30) + GMRES | ok, GMRES 평균 3.6회 | 1e-15 수준 | 1.21 s |
| | 내장 solver_type="iterative" | 실패: "GMRES not implemented for extended precision" | – | – |
| 3D tiny-kla(4,347, solve 84번) | 내장 Pardiso | ok | 기준 | 158 s |
| | SuperLU | ok | lin 4.5e-16, sat 3.3e-14 | 216 s |
| | 행 스케일링 ILU + GMRES | ok, GMRES 평균 17, 최대 842 | lin 3.6e-16, sat 2.2e-16 | 170 s |
| 3D tiny-box-gaa(7,047) | 내장 Pardiso | ok | 기준 | 4.6 s |
| | SuperLU | **실패**: drain 램프에서 Newton 정체(전자 연속 절대 오차 1e6–1e12), 반분 10번 | – | 63 s |
| | 행 스케일링 ILU + GMRES | ok, GMRES 평균 54, 최대 611 | 바이어스 점 전류 비트까지 같음 | 11.3 s |

- 콜백 경로 자체는 맞게 동작한다(SuperLU·ILU가 Pardiso와 반올림 수준에서 같다).
- 같은 double 직접 풀이라도 SuperLU(COLAMD, 스케일링 없음)는 상자 GAA의 나쁜 조건수 행렬에서 Newton을 멈추게 했다. Pardiso는 MPS 스케일링·가중 매칭·피벗 섭동 1e-13을 쓴다(MKLPardisoPreconditioner.cc:90–112). 풀이를 바꾸면 수렴 경로도 바뀐다.

### 실험 3: 중간 3D(15,730 노드, 방정식 48,633, 기본 모델 넷, 스윕 4점)

| 풀이 | 결과 | 최대 private | solve 시간 합 |
|---|---|---|---|
| 내장 Pardiso | ok | 2.99 GiB | 39.0 s |
| scipy SuperLU | 4 GiB 상한을 넘어 끊음(600 s 넘게 돌았고, 끊을 때 5.17 GiB) | > 4 GiB | > 600 s |
| 행 스케일링 ILU + GMRES(최대 5×200 반복) | **status ok인데 틀림**: V_g 0, 0.2, 0.4 V에서 I_drain이 모두 −5.17e-16 A로 같다(Pardiso는 4.58e-19 → 1.76e-17 → 3.24e-15 A). ILU 채움 2,025만(행렬 nnz 76.7만의 26배), GMRES 평균 293회 | 3.66 GiB | 504 s(12.9배) |

- GMRES가 허용치에 못 닿고 작은 x를 돌려주면 DEVSIM은 갱신량이 작다고 보고 수렴으로 판정한다(A6). 외부 반복 풀이는 반드시 잔차 감시와 함께 쓰고, 판정에 쓰기 전에 Pardiso와 같은 구조에서 전류를 대조해야 한다.
- 단순한 ILU나 COLAMD SuperLU는 Pardiso보다 메모리·시간이 나쁘다. 메모리를 줄이려면 Pardiso out-of-core, 블록·AMG 전처리, MUMPS(out-of-core·BLR) 같은 더 강한 풀이가 필요하다. 모두 콜백으로 붙일 수 있고 fork는 필요 없다.

## 4. 새 DEVSIM 버전

- 2.12.0 뒤 릴리스 없음(GitHub 최신 "Release v2.12.0rc2" 2026-11-16, PyPI 최신 2.12.0 2026-11-16). origin/r2.12.1은 438ccb2(Python 서식·워크플로)와 3f9238f(판 번호)뿐이고 C++·물리 변화가 없다. 2.11.2rc5 → 2.12.0rc2의 C++ 변화도 거의 clang-format이다(src/math·MathEval·GeomModels·AutoEquation·Equation diff 비어 있음).
- 위 항목 가운데 새 버전으로 풀린 것: 없음. 이미 있던 것: 외부 풀이 콜백(2.4.0), UMFPACK 5.1 shim(2.4.0), 다른 BLAS(2.11.1), equation 인자 edge_volume_model·volume_node0/1_model.
- 우리와 닿는 열린 upstream 항목: #134 convergence test callback(A6), #171 3D 부피 부호·#182 2D 둔각(A8), #181 "no solver is not fatal", #177 스레드 안전(B4), #179 CPU 종류별 작은 수치 차.
- MKL: upstream #172(MKL 2025.0.0 Pardiso가 0 갱신을 돌려 틀린 수렴)는 MKL 2025.0.1에서 고쳐졌다. uv.lock은 mkl 2026.2.1이라 해당 없다. 다만 mkl은 DEVSIM과 따로 오르므로 mkl 판을 바꿀 때도 아래 재판정이 필요하다.
- 버전을 올릴 때 깨질 수 있는 것: 결과 바이트(조립 순서, Pardiso 설정, #179 CPU 차), 원본 비교 기준(tests/stage2의 v2.12.0rc2 사본, tests/data/stage6a_baseline·stage4b_baseline·stage1_baseline), python_packages 위치(2.12.0에서 lib/devsim/python_packages로 옮겨짐), engine.DEVSIM_VERSION 고정. 재판정 범위: tests/libs 먼저, 그다음 S1–S6 전체(slow·meshcheck 약 2시간 20분, S5 약 36분, 6a S2 전체 약 2.9시간(10,283 s), 6단계 나노 배치(GAA L 1 µm DG 켬 자식 하나 3,311 s)). 합쳐 하루 남짓의 계산이다. 지금은 올릴 판이 없으므로 할 일이 없다.

## 5. 앞으로의 수요(멀티셀·3D 규모)

메모리 어림은 docs/experiments/devsim-parallel.md 6단계 식 M = 1.55 + f × 6.57 × (N/74,000)^1.24 GiB(N 전체 노드, f: 기본 1, DG 1.4, 요소 전류 2.0)다. 반복 시간은 perf-3d의 extended·스레드 6·MKL 12 실측 14.25 s(7.4만 노드)를 지수 1.62–1.9로 늘린 어림이다.

프로세스 하나가 쓸 수 있는 노드 수:

| 메모리 예산 | 기본 | DG(×1.4) | 요소 전류(×2.0) |
|---|---|---|---|
| 12 GB(지금 판정 상한) | 약 10.8만 | 약 8.2만 | 약 6.2만 |
| 25 GB(32 GB PC에서 실행 하나만) | 약 20.6만 | 약 15.7만 | 약 11.8만 |

멀티셀 단계별 어림:

| 대상 | 노드 어림 | 메모리 어림 | 반복 하나 | 직접 풀이로 |
|---|---|---|---|---|
| M1–M3 NAND 스트링, 축대칭 2D(셀당 수천–1만, 8 WL) | 2D 4–8만 | 2D 식 1.55 + 0.055·N/1000 → 3.8–6 GiB | 2D라 초 단위 | 된다. 패턴 64개 이상 배치는 메모리로 동시 4–6 |
| 단일 GAA L20(지금 6단계) | 5.8만 | 6.4(DG 8.4) GiB, 실측 5.04(DG 7.03) | 약 10 s | 된다 |
| M6 3×3 어레이, 셀당 1.1만(perf-3d 제안) | 약 10만 | 11.1(DG 14.9) GiB | 23–25 s | 기본은 12 GB 경계, DG는 12 GB 넘음(25 GB 단독이면 됨) |
| M6 3×3, 셀당 GAA L20 해상도 | 약 52만 | 76(DG 106) GiB | 340–590 s | 안 된다 |
| 같은 것 1/4 대칭 | 약 13만 | 20 GiB(DG) | 36–42 s | 25 GB 단독으로만 |
| 3D NAND 스트링(축대칭을 버릴 때, 8 WL × 2만) | 16만 | 18.6 GiB | 50–62 s | 25 GB 단독으로만 |

- RowHammer 같은 과도 해석은 시간 걸음 × 반복 수가 곱해진다. 10만 노드에서 걸음 1,000 × 반복 5면 약 5,000 × 24 s ≈ 33시간이다. 여기서는 메모리보다 시간이 먼저 문제가 될 수 있고, 인수분해 비용이라 fork로 줄지 않는다. 대칭 영역·목표 풀이·성긴 셀 메쉬가 먼저다.
- **직접 풀이가 막는 때**: 멀티셀 M6에서 셀당 해상도를 GAA 단일 소자 수준(셀당 5만 노드 넘게)으로 두거나 DG를 켠 3×3 전체를 대칭 없이 풀 때다. M1–M5(축대칭 2D)는 막히지 않는다. 지금 계획 순서(M1 → M6)라면 직접 풀이 한계는 M6 착수 때 처음 만난다.
- M5의 비국소 터널링(WKB)은 메모리가 아니라 API(B10) 문제다. custom_equation으로 먼저 시도하고 성능을 잰다.

## 6. 결론 표

| 항목 | 근거 | 지금 우회 | 엔진(C++) 필요 | 풀 길 | 비용·위험 | 추천 |
|---|---|---|---|---|---|---|
| A1 Fermi.cc 계수 | 4b 재현 값 | 자체 식 | 아니오 | upstream 이슈+PR(상수 2개 + F_1/2 수치 적분 대조 시험) | PR 작음 | opentcad 안정 뒤 올림(BRIEF대로) |
| A2 mos_physics Eparallel 도함수 | Newton 0.5–0.7배 선형 수렴 | philips_fulljac | 아니오(pp) | upstream PR(Python) | 작음 | 위와 같음 |
| A3 DG 2D 계수 0.25 | S4-5 38.0 대 28.65 mV | 계수 0.5, 제 이름 | 아니오(별도) | devsim_density_gradient PR | 작음 | 위와 같음 |
| A4 mos90.py sieq 인덱스 | 6a | 원본대로 둠 | 아니오(별도) | 이슈 | 작음 | 기록, 나중에 이슈 |
| A5 NaN 해를 수렴으로 | 6단계 3D DG | B-11 가드 | 근본 수정은 C++ 한 줄(NaN이면 오차 = ∞) | upstream 이슈+PR | PR 아주 작음, fork 불필요 | devsim-upstream.md 4절로 더하고 함께 올림 |
| A6 갱신량만 보는 수렴 | 실험 3, upstream #172 | 내장 Pardiso는 문제 없음 | 기준 변경은 C++ | 외부 풀이를 쓸 때 콜백에서 잔차 감시. upstream #134 | 콜백을 쓰기 전까지 위험 없음 | 콜백 시제품 완료 기준에 넣음 |
| A7 빈 전극 | 1·3단계 | 공기 두르기·노드 검사 | 아니오 | upstream 이슈(경고) | 없음 | 그대로 |
| A8 3D 부피 부호·2D 둔각 | upstream #171·#182 | Kuhn·항등식 검사 | 고치는 곳은 C++, 유지자 진행 중 | upstream 대기 | 비정렬 메쉬를 쓸 때만 | 멀티셀에서 비정렬 메쉬를 쓰기 전에 다시 봄 |
| A9·A10 | – | 0 기록·조치 없음 | 아니오 | – | – | 그대로 |
| B1·B2 msh 2.2·메셔 | lib-check | msh 2.2, 자체 메쉬 | 아니오 | – | 없음 | 그대로 |
| B3 방정식별 edge 부피(R11) | 4b·6 | R11 거부 | **아니오(실험 1)** | DG 적분 대상을 dim·del_log_n2로, 내장 EdgeNodeVolume 공유 | Python 몇 줄. 4b 고정본 바이트는 바뀌지 않았다(S4-5 DG 잎 25개 상대차 0). 원통 좌표는 조립 검사가 거부 | v1 후속 묶음에서 끝남(7dad846) |
| B4 스레드 막음·전역 상태 | 1단계 | 프로세스 병렬 | 고치려면 C++ 대공사(GlobalData 싱글턴), upstream이 받을 가능성 낮음 | – | 자식당 1.55 GiB | 하지 않음 |
| B5 조립 병렬 포화 | 4a | 프로세스 병렬 | 아니오 | – | – | 그대로 |
| B6 MKL CBWR | 5단계 | 3D 하위 프로세스 | 아니오(MKL) | – | – | 그대로 |
| B7 double 한계 | 1·3단계·perf-3d | extended | 아니오 | – | 2D 4.7배 | 그대로 |
| B8 3D 직접 풀이 메모리 | perf-3d, 6a cubit02 | 메쉬 간격·메모리 어림 | **아직 아니오** | solver_callback: ctypes MKL Pardiso(같은 iparm, 그다음 out-of-core iparm[59]), MUMPS·PETSc(get_equation_numbers로 블록 전처리) | 시제품은 Python, 새 의존성은 head와 상의. 위험: A6 틀린 수렴, 수렴 경로 변화(실험 2 SuperLU) | **첫 할 일**(멀티셀 M6 전에) |
| B9 내장 iterative + extended 막힘 | 실험 2 | 쓰지 않음 | 쓰려면 C++ | 콜백이 대신함 | – | 하지 않음 |
| B10 비국소 결합 API | 멀티셀 M5 | 아직 없음 | 아직 아니오 | custom_equation | 성능 미측정 | M5 계획 때 시제품으로 잼 |
| B11 원본 3D 예제 | 6a | 커밋 고정 | 아니오 | – | – | 그대로 |
| 새 버전 | 2.12.0 뒤 없음 | – | – | – | 올릴 때 하루 남짓 재판정 | 2.12.1이 나오면 변경 기록부터 읽음 |

## 7. 권고

### 지금 7단계(fork)를 시작할까: 아니오

1. C++를 고쳐야만 풀리는 막힘이 없다. 결함 넷(A1, A2, A3, A5)은 Python 우회를 시험이 지키고, 고침은 upstream PR 크기다(상수 둘, Python 도함수, 계수 하나, 비교 한 줄). BRIEF "엔진" 행의 순서(필요성 문서 → fork → upstream 기여 우선)대로라면 이것들은 fork 없이 upstream으로 바로 간다.
2. 유일한 용량 한계(B8)는 아직 콜백으로 시도하지 않았다. 콜백은 동작하고 결과가 Pardiso와 반올림 수준에서 같다(실험 2). fork는 콜백이 실패한 뒤의 수단이다.
3. fork는 유지 비용이 크다. Windows 빌드(VS 2022·2026, MKL, abi3 wheel), 판이 오를 때마다 병합, "DEVSIM 2.12.0 고정"이라는 BRIEF 전제가 깨진다. 지금 얻을 것이 그 비용보다 작다.

### 7단계 대신 할 일(엔진 무수정, 순서대로)

1. **R11 풀기(끝남, v1 후속 묶음 7dad846).** DG edge 부피를 dim × del_log_n2 + 내장 EdgeNodeVolume으로 바꿨다. density_gradient.md 선형 f 항등식 시험이 1D·2D·3D 상대 1e-12, 2D DG + 충돌 이온화(tests/data/stage6/dg-ii-2d.yaml)가 수렴, S4-5 DG 값과 S6-1·S6-3·S6-4가 이전과 상대차 0, 원통 좌표는 조립 항등식 검사가 PhysicsError로 거부한다.
2. **선형 풀이 콜백 시제품(멀티셀 M6 착수 전 문턱 실험).** 7단계를 열지 정하는 실험이다.
   - 2a. ctypes로 mkl_rt의 pardiso를 DEVSIM과 같은 iparm(MKLPardisoPreconditioner.cc:87–112)으로 부르는 콜백. 완료 기준: tiny3d-kla·tiny-box-gaa·중간 3D에서 iv.csv가 내장과 바이트가 같거나 바이어스 점 전류가 상대 1e-12 안, 반복 하나의 시간이 내장의 1.3배 안.
   - 2b. 같은 콜백에서 out-of-core(iparm[59] = 2, MKL_PARDISO_OOC_* 환경 변수). 완료 기준: 7.4만 노드에서 최대 private 감소량과 시간 배수를 잰다. 12 GB에서 15만 노드 이상이 풀리면 B8은 엔진 없이 닫는다.
   - 2c. 모든 외부 풀이에 잔차 감시(b 노름이 반복마다 줄지 않거나 선형 풀이 상대 잔차가 1e-10을 넘으면 status False). 완료 기준: 실험 3의 ILU-GMRES 같은 부정확한 풀이가 ok가 아니라 미수렴으로 기록된다.
   - 2b가 모자라면 MUMPS(out-of-core·BLR) 또는 PETSc fieldsplit(get_equation_numbers로 Poisson·n·p 블록)를 같은 콜백으로 잰다. 새 의존성이므로 head와 먼저 상의한다.
3. **upstream 올리기**(BRIEF대로 opentcad가 안정된 뒤, 때는 사람이 정함): A1·A2·A3·A5 PR, A4·A7 이슈. 그 전에는 아무것도 올리지 않는다.

### fork를 시작할 문턱

다음 가운데 하나가 생기면 7단계(fork)를 다시 연다. 그때 첫 항목은 문턱을 만든 그 항목이다.

- T1(용량): 판정·멀티셀에 꼭 필요한 3D 문제가 5절 메모리 예산을 넘고, 할 일 2의 콜백 풀이(Pardiso OOC, MUMPS·PETSc) 모두가 결과 불일치, 반복 시간 1.3배 초과(복사 비용 포함), 또는 콜백으로 닿지 않는 기능(예: 행렬 없는 곱, float128 선형 풀이) 때문에 실패한다. fork 범위: src/math에 풀이 하나를 더하거나 Pardiso iparm을 파라미터로 열기(수백 줄). upstream 가능성: 높음(설정 노출은 기존 direct_solver 파라미터와 같은 결).
- T2(정확성): C++ 결함이 판정을 막는데 Python 우회가 없다. 예: 멀티셀 비정렬 메쉬에서 #171·#182가 결과를 틀리게 하고, 그 단계 착수 때까지 upstream 고침이 나오지 않는다.
- T3(API): custom_equation으로 짠 비국소 터널링(M5)이 반복 하나에서 조립 시간의 몇 배를 먹어 실용 범위를 넘는다. fork 범위가 가장 크다(새 모델 종류). upstream과 설계를 먼저 맞춘다.

## 8. 정한 것(사람 결정)

1. 7단계는 이 필요성 문서로 닫는다. fork는 7절의 문턱 T1–T3 가운데 하나가 생길 때까지 보류한다.
2. 선형 풀이 콜백 시제품(7절 할 일 2: MKL Pardiso 콜백 → out-of-core → 잔차 감시)은 멀티셀 M6 착수 직전에 한다.
3. R11 풀기(7절 할 일 1)는 v1 후속 묶음에서 끝냈다(7dad846). 4b 고정본 바이트는 바뀌지 않았다.
4. upstream 올리기는 BRIEF대로 opentcad가 안정된 뒤 한다. NaN 해를 수렴으로 돌려주는 결함(A5)은 `docs/research/devsim-upstream.md` 4절에 기록했다.
5. 외부 풀이 의존성(MUMPS·PETSc 등)은 아직 쓰지 않는다. 할 일 2b가 모자랄 때 상의한다.
