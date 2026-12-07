# BRIEF

이 저장소가 왜 있고 무엇을 하며 무엇을 정했는가. 지금 상태만 담고, 바뀌면 그 문장·행을 다시 쓴다(덧붙이지 않는다).

## 왜

TCAD 결과는 흔히 블랙박스다. opentcad는 검증된 오픈 엔진(DEVSIM) 위에 읽고 고칠 수 있는 물리 레이어, 구조·메쉬 워크플로, 리포트, 내장 검증을 얹어서 1D부터 3D 나노 소자까지 로컬에서 돌리고 고칠 수 있게 한다. 결과마다 그 결과를 믿을 근거(수식, 파라미터 출처, 검증 카드)를 함께 낸다.

## 무엇

- **내가 소유한 물리 레이어**: 모델마다 유도 노트와 파라미터 출처가 있고, 하나씩 켜고 끄고 바꿀 수 있다.
  - 필수: Poisson, 전자·정공 연속, SRH, 이동도(상수, 도핑 의존)
  - 확장: 전계 의존 이동도, 밴드갭 축소, Fermi-Dirac 통계, 충돌 이온화, 양자 보정(density gradient)
- **하나의 흐름**: `sim run <구조>.yaml` 하나로 1D 다이오드, 2D MOSFET, 3D 나노시트가 같은 구조 형식, 같은 결과 형식, 같은 리포트로 돈다.
  - 구조·메쉬: YAML 하나에 영역·재료·도핑·전극. 1D·2D는 DEVSIM 내장 메셔, 3D는 Gmsh 단면 늘이기 또는 상자 격자. 잘못된 입력은 실행 전에 거부한다.
  - 실행: 바이어스를 조금씩 올리고, 실패하면 스텝을 줄여 재시도한다. 스윕과 배치 실행. 바이어스 점마다 반복 횟수와 잔차를 기록한다.
  - 결과: 실행마다 오프라인으로 열리고 휴대폰에서도 보이는 단일 HTML 리포트. 3D는 단면 슬라이스. Vth, SS, DIBL, Ion/Ioff 자동 추출.
- **검증 카드**: 실행마다 자동 검사하고 리포트에 카드로 붙인다.
  - 단자 전류 합 = 0(키르히호프), 열평형에서 단자 전류가 사실상 0, 장채널 소자의 해석식 비교, 폭 방향 균일 3D = 2D × 폭, 메쉬 수렴(선택)
- **1D 참조 솔버**: DEVSIM 없이 numpy/scipy만으로 끝까지 읽을 수 있는 1D 솔버. DEVSIM 결과의 교차 확인 기준점이다.
- **향후 확장(멀티셀)**: 서로 영향을 주는 셀 수 개~수십 개를 한 구조로 푸는 트랙(3D NAND 스트링 → 3D DRAM 미니 어레이). 아래 단계와 별도이고 M3(셀별 고정 전하 패턴 배치, 셀 읽기 목표 풀이와 V_th 분포·마진)과 M3 뒤 진단(V_read 읽기 전류, 패턴 분포), M4(에이전트 도구 호출: `sim tool`·`opentcad.tools`로 WL 간격을 바꿔 가며 간섭을 평가), M5(동작 동역학: 국소 FN 터널링으로 셀 하나에 program·retain·erase를 걸고 사이사이 V_th를 읽는 동작 시퀀스)까지 했다. 방향과 단계 제안은 `docs/research/multicell.md`.

### 단계와 완료 기준

매 단계는 이전 단계 기능을 깨뜨리지 않는다.

| 단계 | 결과물 | 완료 기준 |
|---|---|---|
| 1 | DEVSIM 1D 다이오드 + 1D 참조 솔버 | 같은 조건에서 두 결과가 1% 이내로 일치. 같은 노드에서는 상대 1e-6 이내 |
| 2 | 물리 레이어 재구성 | 내 모듈로 돌린 DEVSIM 원본 예제 결과가 원본과 상대 1e-6 이내 |
| 3 | 2D 장채널 MOSFET | SS가 같은 물리의 장채널 1D 정밀 계산값(SS_ref = 79.8 mV/dec, 저장소 코드로 재현)과 5% 이내(교과서 식 ln10·(kT/q)·(1 + C_dep/C_ox) = 76.4 mV/dec도 함께 보고). 선형 영역(Vd = 50 mV) g_m에서 역산한 이동도가 입력과 10% 이내. 열평형 단자 전류가 사실상 0 |
| 4 | 2D 단채널과 모델 확장 | L을 줄일수록 Vth roll-off와 DIBL 증가 경향. 추가한 모델마다 켜고 끈 비교 리포트 |
| 5 | 3D 구조와 메쉬 | 폭 방향 균일 3D MOSFET 전류가 2D × 폭과 2% 이내 |
| 6 | 3D 나노 소자(FinFET, GAA 나노시트) | DEVSIM 3D MOSFET 예제 재현. 나노시트 Id–Vg와 파라미터 추출. 양자 보정 켬·끔 차이 리포트 |
| 7 | (선택) 엔진 수준 확장 | 필요성 문서(`docs/research/engine-needs.md`)로 닫음. fork는 문턱(T1 콜백 풀이로도 안 되는 3D 용량, T2 우회 없는 C++ 정확성 결함, T3 비국소 식 성능)이 생기면 그 항목부터 열고 upstream 기여를 우선한다 |

## 정한 것

| 주제 | 정한 것 | 까닭 |
|---|---|---|
| 엔진 | DEVSIM 2.12.0(pip, 버전 고정). 기본은 수정하지 않는다. 원본 예제 비교는 PyPI 2.12.0과 같은 GitHub 태그 `v2.12.0rc2` 기준 | 검증된 엔진 위에 물리·흐름·검증을 쌓는 것이 목표. 엔진을 고칠 일은 필요성을 문서로 남긴 뒤 fork하고 upstream 기여를 우선한다. 3D 용량은 `solver_callback`(MKL Pardiso 콜백, out-of-core, 잔차 감시)으로 먼저 넓히고, 외부 풀이 의존성은 그것이 모자랄 때 상의한다 |
| 수학 라이브러리 | Windows에서는 pip `mkl`을 함께 설치한다 | DEVSIM은 BLAS/LAPACK을 실행 중에 불러오며, 없으면 `import devsim`이 실패한다 |
| 파이썬·환경 | Python 3.12(`.python-version`), uv(pyproject + uv.lock) | 고정·재현 가능한 환경 |
| 3D 메쉬 | 늘이기 모드: Gmsh 4.15.2 Python API로 x–y 단면을 transfinite 삼각형(Right)으로 만들고 z로 층을 쌓아 Kuhn 순서 사면체로 나눈다. 비교용 2D도 같은 단면(`mesh.mesher: gmsh`). 상자 모드: 축별 메쉬 선의 텐서 격자 칸마다 영역을 정하고 칸을 Kuhn 사면체 여섯으로 나눈다. 둘 다 msh 2.2로 써서 DEVSIM `create_gmsh_mesh`로 읽고, 영역마다 Σ NodeVolume = 부피, EdgeCouple 유한·음수 없음, 전극 측도를 검사한다 | DEVSIM 내장 메셔는 1D·2D만 있고 msh 2.1·2.2만 읽는다. Gmsh extrude 사면체는 box 부피를 1.002–1.333배로 부풀리고 Kuhn 순서는 정확하다. 산화막이 채널을 두르는 GAA·FinFET은 단면을 쌓아 만들 수 없다 |
| 결과 형식 | `run.json`(schema_version), 스윕마다 `.17g` CSV, `mesh.npz` 한 번, 필드 npz(키 `region/<r>/<양>`, 2D는 열평형·스윕 끝·V_th + 1 V 점만), `extract.json`. 3D 전류는 A(폭 W 전체), 원통 2D 전류는 A(한 바퀴 2π 포함, 직교 2D는 A/cm), Gmsh 경로는 `mesh.msh`도 남긴다. 배치는 자식 실행 폴더와 `batch.json`·`batch-extract.json`·`verify.json`·`report.html`. 명세 `src/opentcad/results/format.md` | 새 의존성 없이 1D·2D·3D를 같은 키로 담고, `.17g`는 double을 잃지 않는다 |
| 리포트 그림 | matplotlib SVG를 data URI `<img>`로 report.html에 넣는다. 그림 글자는 ASCII, 2D·3D 필드는 래스터 | JS 없는 단일 파일이 오프라인·휴대폰에서 열리고, 같은 입력이면 바이트가 같다 |
| 2D 메쉬·전극 | 축별 노드는 DEVSIM 메셔 간격 규칙을 옮긴 `structure/mesh.py`가 구해 모두 명시해 넘기고, 소자를 1 nm 공기로 둘러 전극을 그 경계 선에 둔다. 조각 간격·전극 노드 공유 등은 실행 전에 거부하고, 만든 뒤 전극 노드 수를 확인한다 | DEVSIM은 바깥 경계나 간격 조각에 걸린 전극을 오류 없이 노드 0개로 만든다 |
| 점별 수렴 기록 | `solve(info=True)`의 dict를 쓴다(값은 Newton 갱신량 노름). 수렴으로 돌아와도 해가 유한하지 않으면(NaN) 직전 해로 되돌리고 미수렴으로 기록한다 | 실패해도 예외 없이 `converged = False`와 기록이 남는다. DEVSIM은 발산한 NaN 해를 수렴으로 돌려줄 수 있다 |
| 병렬 실행 | DEVSIM은 프로세스마다 한 스레드에서만 부르고, 서로 독립인 실행은 프로세스로 동시에 돌린다. 배치 동시 수는 코어 예산(논리 코어의 절반)과 노드 수로 어림한 메모리로 묶고 큰 자식부터 띄운다. 모델 평가 스레드(최대 6)는 `--threads`가 없으면 도는 자식끼리 나눈다. MKL은 1D·2D 1, 3D는 계산 전 CBWR `AUTO,STRICT`를 켜고 스레드 몫을 준다(run.json `parallel`). 시험은 pytest-xdist(`-n auto`), 기본 묶음 예산 60 s, 판정은 같은 때 잰 이전 커밋 대비 +5 s | 다른 스레드의 DEVSIM 동시 호출은 RuntimeError. 스레드·프로세스 병렬은 결과 바이트를 바꾸지 않고 처리량은 프로세스 수가 우세하다. MKL 다중 스레드는 3D에서만 빠르고 CBWR이면 바이트가 같고 느려지지 않으나 2D 바이트를 바꾼다(`docs/experiments/devsim-parallel.md`) |
| 멀티셀 대비 | 결과 형식은 셀 여러 개의 지표를 담을 수 있게, 실행 레이어는 서로 독립인 실행 여러 개를 병렬로 돌릴 수 있게 둔다(가능한 범위에서) | 멀티셀 트랙을 나중에 붙이기 쉽게 |
| 물리 코드 출처 | DEVSIM `python_packages`·devsim_density_gradient·devsim_3dmos(Apache-2.0)를 가져와 재구성하고, NOTICE와 파일 머리에 출처를 적는다 | 라이선스 의무와 추적성 |
| 단위 | 내부는 DEVSIM 관례(cm, s, V, K). YAML 길이는 단위를 붙여 쓴다(예: `20 nm`), 농도는 cm^-3 | 엔진과 같은 단위로 변환 실수를 줄이고, 입력은 사람이 읽기 쉽게 |
| 유도 노트 | 모델·수치 방법 코드 옆 Markdown(`src/opentcad/physics/<모델>.md`, `src/opentcad/refsolver/derivation.md`), 코드 주석이 식 번호를 가리킨다 | 모델과 노트가 함께 바뀌고 함께 검토된다 |
| 물리 카탈로그 | DEVSIM `python_packages` 물리를 옮긴 기본 모델 8개는 원본 예제 4개와, 요소 정공 연속은 6a와 S2-1…S2-4로 같다. 확장 모델은 밴드갭 축소(Slotboom–Klaassen)·Fermi–Dirac(자체 Joyce–Dixon)·속도 포화 `philips_fulljac`·충돌 이온화·전자 density gradient이고, 모두 끄면 DEVSIM 호출이 그대로다(S4-4). DG ½\|∇ln n\|² 항은 dim배로 내장 EdgeNodeVolume에 적분해(모든 차원 0.5·EC·EL) 충돌 이온화와 함께 켠다. 3D는 기본 넷·Klaassen·요소 연속·DG를 연다 | 식을 옮긴 재구성이 결과를 바꾸지 않음을 보인다. 원본 Philips 속도 포화는 Eparallel 도함수가 빠졌고 DEVSIM 내장 Fermi 함수는 계수 결함이 있다. edge 하나는 기울기 한 성분만 담고, 내장 이름을 바꾸면 NodeVolume이 바뀐다 |
| 원통 좌표·갇힌 전하(멀티셀 M1) | 2D 구조는 `coordinates: cylindrical`(x = r, 축 x = 0)을 받는다. 노드 부피는 opentcad가 Pappus로 계산하고 EdgeCouple·SurfaceArea는 DEVSIM 원통 모델을 쓴다. 원통에서는 poisson·continuity·srh·mobility.constant만 연다(R12). 절연체 `Si3N4`와 절연체 고정 부피 전하 상자 `charges:`(부호 있는 cm^-3)를 둔다. 채널은 단결정 Si 파라미터이고, 판정 셀은 긴 게이트(L ≥ 10 × 게이트 스택 두께) | 3D NAND 셀은 축대칭이라 2D로 푼다. DEVSIM 2.12.0 원통 노드 부피는 회전체 부피 항등식을 깨고, 원통에서 검증하지 않은 모델은 열지 않는다. 긴 게이트에서 1D 반경 해석식이 맞는다 |
| NAND 스트링(멀티셀 M2) | 접합형 스트링은 생성기 `src/opentcad/multicell/string.py`(노트 `string.md` 식 S1–S8)가 만들고 예제는 `examples/multicell/make_strings.py`(`--check`)가 쓴다. z 메쉬는 셀마다 같은 대칭 사다리, WL 사이 n+는 대칭 접합이다. gate와 같은 면에 수직 oxide 전극이 둘 이상이면 스트링이고, L은 선택 WL(`device.gate`) 양옆 n+ 사이 길이, 선택 아닌 WL은 solve마다 bias에 적는다. 판정·대조는 같은 템플릿으로 만든 구조끼리만 한다 | 접합 근처 메쉬·접합 모양에 V_th가 10 mV 넘게 민감하다(대칭 접합 지움 단일 셀 −0.2898 V, 기본 접합 −0.3201 V) |
| 떠 있는 몸체 시작·추출(멀티셀) | 몸체 접촉은 두지 않는다. gate 스윕은 예상 V_th − 0.3 V에서 시작하고, 0 V 열평형을 점 0으로 저장한 뒤 gate = from에서 열평형을 다시 푼다(H-10b). 스트링은 이 재시작에서 통과 WL(고정 바이어스 oxide 전극)을 전위만 단계로 1/4씩 네 번 올리고(B′, solver_log contact `@pass`), 예상 V_th는 생성기 어림(식 S5)이다. 추출은 device gate 스윕만 담고 이웃 WL 영향은 배치 `interference:` 쌍(구조 둘의 V_th 차)으로 본다 | 떠 있는 p 몸체는 음전하에서 0 V 열평형 뒤 수렴하지 않는다. 시제품 약 40가지에서 B′ 실패 0이고, 통과 WL을 0 V부터 함께 올리면 반복이 1.8배다. 스트링이 아닌 구조는 바이트 그대로다 |
| 셀 읽기(멀티셀) | 셀 V_th는 `read:` 목표 풀이(정전류 기준 전류에 닿는 gate 전압을 기울기 외삽 구간 잡기와 secant로 푼다, `run/target.py`)로 읽는다. 셀마다 새 소자를 만들고 H-10b·B′ 재시작으로 다시 푼다(브리프의 '재조립 없음'을 대신한다). `read.at`(V_read 목록, 오름차순)이 있으면 목표 풀이 ok 뒤 같은 소자를 at 차례로 ramp해 drain 전류를 `read.results[].at`에 남기고, 닿지 못하면 항목이 failed다(식 T6) | 셀마다 재시작하면 읽는 차례·동시 수와 무관하게 V_th 비트가 같다(SM3-1b 0 V). 목표 풀이는 gate 스윕 V_th와 9.2 µV 안이고(SM3-1a), V_read 전류는 같은 전압 스윕 전류와 상대 차 0이다(SM3-5) |
| 패턴 배치(멀티셀) | 셀 패턴 목록은 `pattern:`(상태 `STATES`, 패턴 코드 = WL 순서(source 쪽 wl0부터) 상태 번호 숫자열, `judge`), 읽기 대조 목록은 `read_check:`(sweep·order)다. kind pattern은 위치×상태 V_th 분포·ΔV_th(식 S10a)·인접 상태 마진(식 S10b)을, 자식 `read.at`이 있으면(목록 안에서 같아야 한다) `vread`(위치·상태별 전류, 상태 쌍 전류 비·I_crit 판별, 식 S11)를 낸다. kind read_check는 sweep·order 행이다. 카드 실패나 판정 못 함은 배치 종료 코드 4다 | 셀 상태 조합의 V_th 분포와 읽기 마진을 배치 하나에서 잰다 |
| 도구 호출(멀티셀 M4) | 도구는 `evaluate_interference`(셀 하나 ΔV_th)·`evaluate_pattern`(모든 셀 V_th와 V_read 전류)·`describe`(범위·비용 어림) 셋, 템플릿은 MACARONI 하나다. 입력·출력은 커밋된 JSON Schema `src/opentcad/tools/schema.json`이 정하고 `sim tool`은 JSON 한 줄을 낸다. 같은 정규화 입력은 `<out>/_tools/` 캐시에서 같은 바이트로 돌아온다. 메모리 어림 4 GiB 초과 입력은 거부하지 않고 `warnings`에 단다(사람 결정) | 사람 스크립트와 AI 에이전트가 같은 함수·CLI를 부르고 프레임워크에 묶이지 않는다. 입력 오류는 DEVSIM 전에 `errors[].field`·`code`로 돌려주고 캐시가 재호출 비용을 없앤다 |
| 터널링 모델(멀티셀 M5) | 터널 산화막 음극 전계의 국소 Fowler–Nordheim J = A·E²·exp(−B/E), 기본 장벽 3.1 eV·m* 0.42 m₀, A·B는 `params.CONSTANTS`로(CODATA 대비 A −0.27%, B −0.07%). 전하는 트랩층 z 칸마다 반경으로 균일하게 쌓는다. 정공 터널링·트랩 점유·게이트 역주입·비국소 WKB는 안 한다 | 기준 해석식(원통 1D)과 같은 A·B로 1% 안에서 맞고, 잔차에 들어가지 않아 엔진을 바꾸지 않는다 |
| 시간 적분(멀티셀 M5) | 준정적 Heun: 걸음마다 전위만 정전기 풀이 두 번, Δt = min(m·10^k 격자까지, dvth_max·L_g/(K_λ·\|Σf₀\|)), dvth_max 기본 50 mV. DEVSIM 과도 풀이는 쓰지 않는다 | 전하 이동(µs–s)이 채널 형성보다 훨씬 느리고, 걸음이 해에서만 정해져 결과가 시간·스레드에 달리지 않는다 |
| 시퀀스 읽기(멀티셀 M5) | 구조 파일 solve의 `sequence`(sweep·read와 배타, 유일한 항목, 배치 자식 불가). ops[0] read가 V_th0, program·erase는 decade 체크포인트, op 뒤 read는 op 끝 상태를 새 소자로 읽는다(재시작 시작 전압 = V_th0 − ΔV_th 어림 − 0.1 V, 실패면 +0.25 V 두 번) | 판정이 체크포인트마다 같은 읽기 규칙(extraction의 V_th)을 써서 V_th–t를 셀 읽기와 같은 기준으로 잰다 |
| 1D 모델 조합 검증 | 참조 솔버는 기본 모델 넷만 푼다. 다른 1D 조합은 참조 비교 카드를 "해당 없음"으로 둔다 | 참조 솔버에 새 물리를 넣지 않는다(독립 기준점) |
| 기준 계산 독립성 | `refsolver`(1D 참조 솔버)와 `paosah`(장채널 Pao–Sah)는 numpy/scipy만 쓰고, devsim도 다른 opentcad 모듈도 import하지 않는다 | 교차 확인이 같은 코드를 두 번 재는 일이 되지 않게 |
| 라이선스 | Apache-2.0, 저작권 표기는 "opentcad contributors" | DEVSIM과 같은 라이선스라 가져온 코드와 섞기 쉽다 |
| 문서 언어 | 한국어(식별자·기술 용어는 원문). README·사용자 가이드·오픈소스 프로젝트 파일은 영어 기본에 한국어판 | 사용자가 정함 |
| 1D 참조 솔버 | 기존 프로토타입 없이 새로 작성한다. box 방법 + Scharfetter–Gummel + 완전 결합 Newton, 물리식과 상수는 DEVSIM `simple_physics`와 같게 | 같은 식을 독립 구현해야 교차 확인이 된다 |
| 판정 기준 | `docs/testing.md`의 정의(S1-1…S6-4)와 멀티셀 `docs/testing-multicell.md`의 정의(SM1-1…SM3-6, SM4-1…SM4-4, SM5-1…SM5-4)를 따른다. 상수·재료값은 DEVSIM `simple_physics` 기본값을 쓴다. 비교·검증용 DEVSIM 실행은 extended(float128) 정밀도로 돌린다 | 완료 기준을 시험으로 재고 비교하는 쪽이 모두 같은 값을 쓰게. double 단자 전류는 역방향에서 1% 넘게 흔들린다 |
| 검증 카드 | run.json `device.kind`로 묶음을 고른다(diode → S1, mosfet → S3). S3-6은 경고라 종료 코드에 들지 않고, 해석식 전제를 어긴 카드는 해당 없음과 까닭을 적는다. 배치는 S4-1…S4-3(같은 소자 계열 전제), 단채널 자식의 S3-5는 해당 없음(S4-3이 판정), 폭 비교 배치는 S5-1…S5-4(S5-4는 진단), 나노 배치(`nano:`)는 S6-1…S6-4(S6-4는 진단), 갇힌 전하 배치(`trap:`)는 SM1-1·SM1-3(SM1-1d는 진단), 간섭 배치(`interference:`)는 SM2-1a…SM2-3(SM2-3은 하한), 읽기 대조 배치(`read_check:`)는 SM3-1a·SM3-1b, 패턴 배치(`pattern:`)는 SM3-2(하한). 원통 실행은 SM1-2를 S3 뒤에 붙이고 S3 해석식 카드는 P7 위반으로 해당 없음이다 | 전제 밖 소자에 해석식 판정을 내리지 않는다 |
| 구조 파일 형식 | `examples/diode1d.yaml`·`examples/mosfet2d.yaml` 머리의 규칙: 축별 구간, 반열린 구간 [시작, 끝), 단위 표기, 구조·물리·스윕을 한 파일에. 2D는 x·y 상자, 선분 전극(게이트 `oxide`), `device:` 역할, `bias:`, `segments:`이고 원통 2D(`examples/multicell/`)는 `coordinates`·`charges:`를 더한다. 3D 늘이기(`examples/mosfet3d/`)는 최상위 `z`(폭·층), 3D 상자(`examples/nanosheet/`)는 `mesh.z`·`boxes:`·면 전극 `faces:`를 쓴다. 3D와 원통·전하 2D의 gate 스윕은 0 아닌 값에서 시작해도 된다. 배치 목록은 `batch_version`과 구조 파일 목록이고 solve마다 자식 하나다 | 1D·2D·3D가 같은 형식을 쓰고 `sim run <파일>` 하나로 돈다 |
| 작업 방식 | head 세션이 구조, 판정 기준, 라이브러리 검증, 문서·결정, 검토와 main 병합을 맡는다. 기능 구현은 OMO 워커가 단계마다 새로 만든 별도 워크트리(브랜치 `omo/<단계>`)에서 하고, 병합 뒤 보드 merger가 그 워크트리를 지운다. 에이전트 규칙은 AGENTS.md에 둔다 | 실행은 체크아웃된 브랜치에 바로 합치므로 main과 떼어 둔다. main은 단계가 끝날 때 origin(GitHub 공개 저장소)에 올린다 |
| 만들지 않을 것 | 공정 시뮬레이션, 원자 단위 계산, NEGF 양자 수송(양자 효과는 density gradient까지), 구조 GUI 편집기(v1), 상용 TCAD 파일 형식 호환, 필요성이 입증되기 전의 엔진 재작성 | 범위 고정 |
| DEVSIM upstream | 찾은 DEVSIM 결함(Fermi.cc 계수, mos_physics.py Eparallel 도함수 누락, devsim_density_gradient 2D edge 부피 계수, NaN 해를 수렴으로 돌려줌, 원통 노드 부피 abs 식, CylindricalEdgeNodeVolume @n0 덮어씀)은 `docs/research/devsim-upstream.md`에 재현 값과 함께 두고, opentcad가 안정된 뒤 이슈·PR로 올린다 | DEVSIM 위에서 계속 고쳐 가므로 지금은 자체 식으로 피해 가고 기록만 잘 남긴다 |
