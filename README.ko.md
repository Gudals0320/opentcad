# opentcad

[English](README.md) | **한국어**

opentcad는 소자 설명에서 I–V 곡선까지 모든 단계를 읽고, 고치고, 확인할 수 있게 만든 반도체 소자 시뮬레이터(TCAD)입니다. [DEVSIM](https://github.com/devsim/devsim) 2.12.0 엔진 위에서 돌고, 그 위에 직접 소유하고 문서화한 물리 레이어, YAML 구조 형식 하나, 1D·2D·3D를 모두 다루는 명령 `sim` 하나, 모든 결과에 붙는 검증 카드, 오프라인으로 열리는 단일 `report.html`을 얹었습니다.

<p align="center">
  <img src="docs/images/mosfet2d-idvg.png" alt="2D 장채널 MOSFET 예제의 Id-Vg와 추출한 V_th·SS" width="560">
</p>

*`examples/mosfet2d.yaml`(2D n-MOSFET, L = 2 µm, V_d = 50 mV)의 Id–Vg입니다. `sim run`이 쓴 파일로 그렸습니다. 해당하는 카드를 모두 통과했고, 추출한 SS(79.8 mV/dec)는 저장소의 독립 장채널 Pao–Sah 기준값과 0.07% 안에서 맞습니다.*

> **언어 안내.** 이 저장소의 작업 언어는 한국어입니다. CLI 메시지, `report.html`의 카드 제목, 코드 옆 유도 노트, `docs/`의 설계 문서는 한국어로 씁니다. 카드 번호(`S3-1`, `SM1-2` 등), JSON 키, CSV 열 이름, 단위는 언어와 무관하므로 스크립트에서 결과를 그대로 쓸 수 있습니다. 영어 사용자를 위한 기본 README는 [README.md](README.md)입니다.

---

## 목차

- [opentcad는 무엇인가](#opentcad는-무엇인가)
- [누구를 위한 도구인가](#누구를-위한-도구인가)
- [현재 상태: 지금 되는 것](#현재-상태-지금-되는-것)
- [설치](#설치)
- [빠른 시작](#빠른-시작)
- [구조 파일(YAML)](#구조-파일yaml)
- [결과물과 읽는 법](#결과물과-읽는-법)
- [검증 카드와 종료 코드](#검증-카드와-종료-코드)
- [Python API와 에이전트 도구 인터페이스](#python-api와-에이전트-도구-인터페이스)
- [시험](#시험)
- [성능과 자원](#성능과-자원)
- [한계와 알려진 문제](#한계와-알려진-문제)
- [앞으로 할 일](#앞으로-할-일)
- [문서 지도](#문서-지도)
- [기여, 라이선스, 인용](#기여-라이선스-인용)

---

## opentcad는 무엇인가

TCAD 결과는 흔히 블랙박스입니다. 숫자는 나오지만 그 뒤의 식, 파라미터, 수치 방법은 잘 보이지 않습니다. opentcad는 검증된 오픈 엔진을 아래에 두고 나머지를 모두 열어 둡니다.

| 층 | opentcad가 주는 것 |
|---|---|
| **엔진** | PyPI의 DEVSIM 2.12.0을 버전 고정해 **수정하지 않고** 씁니다. 엔진 호출은 `opentcad.engine`을 거칩니다. 비교·검증용 실행은 DEVSIM extended(float128) 정밀도로 돌립니다. |
| **물리** | `src/opentcad/physics/`의 자체 모델 카탈로그입니다. 모델마다 코드 옆에 유도 노트(`<모델>.md`)가 있어 식 번호와 파라미터 출처를 적고, 코드 주석이 그 식 번호를 가리킵니다. 구조 파일에서 모델 이름으로 켜고 끕니다. |
| **구조·메쉬** | 1D, 2D(직교·원통), 3D가 같은 YAML 형식을 씁니다. 길이에는 단위를 붙입니다(`20 nm`). 1D·2D는 메쉬 선을 명시한 DEVSIM 내장 메셔, 3D는 Gmsh 4.15.2(2D 단면 늘이기) 또는 GAA·FinFET 모양을 위한 텐서 "상자" 메쉬입니다. 잘못된 입력은 풀기 전에 거부합니다. |
| **실행** | 열평형을 먼저 풀고 바이어스를 조금씩 올리며, 실패하면 스텝을 반으로 줄여 다시 시도합니다. 스윕, 셀 읽기(목표 전류에 닿는 게이트 전압을 푸는 것), 시간 적분하는 프로그램·소거·유지 시퀀스를 지원합니다. Newton 시도마다 기록을 남깁니다. |
| **결과** | 공통 실행 폴더 형식(`run.json`, `.17g` CSV, NumPy `.npz`)과 V_th, SS, DIBL, Ion/Ioff, g_m 이동도 자동 추출. |
| **검증** | 실행과 배치마다 카드를 붙입니다. 키르히호프 전류 합, 열평형 전류가 사실상 0, 해석식·독립 기준 해와의 비교, 메쉬 수렴(선택), 3D = 2D × 폭, 멀티셀 검사. 해당하지 않는 카드는 *왜* 해당하지 않는지 적습니다. |
| **리포트** | 실행·배치마다 `report.html` 한 파일. SVG 그림을 data URI로 넣어 JavaScript도 네트워크도 쓰지 않고, 휴대폰에서도 보입니다. 같은 입력이면 같은 바이트가 나옵니다. |
| **독립 기준** | NumPy·SciPy만으로 쓴 1D 드리프트-확산 솔버(`src/opentcad/refsolver/`)와 장채널 Pao–Sah 계산(`src/opentcad/paosah/`). DEVSIM도 다른 opentcad 모듈도 import하지 않아서, 교차 확인이 같은 코드를 두 번 재는 일이 되지 않습니다. |
| **배치·도구** | `sim batch`는 구조 목록을 프로세스 풀로 돌리고 배치 카드와 리포트를 냅니다. `sim tool`은 NAND 스트링 간섭 평가를 JSON 입력·JSON 출력 도구로 열어 스크립트와 AI 에이전트가 부를 수 있게 합니다. |

만들지 않기로 한 것: 공정 시뮬레이션, 원자 단위 계산, NEGF 양자 수송(양자 효과는 density gradient까지), 구조 GUI 편집기, 상용 TCAD 파일 형식 호환, 필요성이 문서로 입증되기 전의 엔진 재작성.

## 누구를 위한 도구인가

- 물리를 한 줄씩 읽을 수 있고 결과에 근거가 붙는, 로컬에서 스크립트로 쓰는 시뮬레이터가 필요한 **소자 엔지니어와 학생**.
- 모델을 바꾸거나 넓히고 무엇이 달라졌는지 켬·끔 비교 리포트로 정확히 보고 싶은 **연구자**.
- 3D NAND 전하 트랩 셀을 다루는 **메모리 소자 연구**: 갇힌 전하에 따른 V_th 이동, 스트링의 워드라인(WL) 간섭, 여러 저장 패턴에서의 읽기 마진, Fowler–Nordheim 프로그램·소거.
- GUI가 아니라 스키마로 정의되고 캐시되는 안정된 JSON 인터페이스가 필요한 **스크립트·AI 에이전트 작업 흐름**.

## 현재 상태: 지금 되는 것

버전은 `0.0.1`(정식 릴리스 전)입니다. 본 트랙(1–6단계)과 멀티셀 트랙 M1–M5가 끝났고, 각 단계는 문서로 정한 완료 기준(`docs/testing.md`, `docs/testing-multicell.md`)을 시험으로 재서 판정했습니다. 7단계(엔진 수준 확장)는 필요성 분석으로 닫았고 엔진은 그대로입니다.

### 본 트랙

| 단계 | 결과물 | 완료 기준(모두 충족) |
|---|---|---|
| 1 | DEVSIM 1D pn 다이오드와 독립 1D 참조 솔버 | DEVSIM과 참조 솔버가 1% 안에서 일치, 같은 노드에서는 상대 1e-6 안 |
| 2 | 물리 레이어를 opentcad 모듈로 재구성 | DEVSIM 원본 예제 네 개를 상대 1e-6 안에서 재현 |
| 3 | 2D 장채널 MOSFET | SS가 장채널 1D 정밀 계산(SS_ref = 79.8 mV/dec)과 5% 안, g_m에서 역산한 이동도가 입력과 10% 안, 열평형 전류가 사실상 0 |
| 4 | 2D 단채널과 모델 확장 | L이 줄수록(2 → 0.25 µm) V_th roll-off와 DIBL 증가, 추가한 모델마다 켬·끔 비교 리포트 |
| 5 | 3D 구조와 메쉬 | 폭 방향 균일 3D MOSFET 전류가 2D × 폭과 2% 안 |
| 6 | 3D 나노 소자 | DEVSIM 3D MOSFET 예제 재현, GAA 나노시트·FinFET Id–Vg와 파라미터 추출, density gradient 양자 보정 켬·끔 리포트 |

모델 카탈로그: `poisson`, `continuity`, `srh`, `mobility.constant`, `mobility.klaassen`, `mobility.philips_surface`, `continuity.electron_element`, `continuity.hole_element`, 그리고 확장 모델 `velocity_saturation.philips`·`velocity_saturation.philips_fulljac`, `bandgap_narrowing.slotboom`, `statistics.fermi_dirac`, `impact_ionization.vanoverstraeten`, `density_gradient.electron`. 확장 모델을 모두 끄면 DEVSIM 호출이 원래 물리와 똑같습니다(저장해 둔 기준 결과와 1e-6로 확인).

### 멀티셀 트랙(3D NAND)

| 단계 | 결과물 | 실측(`docs/research/multicell.md`) |
|---|---|---|
| M1 | 축대칭 2D 전하 트랩 셀: 원통 좌표, Si3N4 층, 절연체 고정 전하 | 원통 해석식 대비 ΔV_th의 \|비 − 1\|이 −2e19, −1e19, +5e18 cm⁻³에서 약 2e-4(한도 5%) |
| M2 | 생성기로 만드는 접합형 NAND 스트링(WL 3–8), 통과 WL 바이어스, 간섭 배치 | 이웃 프로그램 ΔV_th가 간격 20, 30, 60, 120, 240 nm에서 32.63, 15.40, 2.18, 0.515, 0.493 mV로 엄격히 감소, 거울 쌍 차이 3.5% 안 |
| M3 | 목표 풀이로 셀 읽기, V_th 분포·읽기 마진을 내는 패턴 배치 | 64패턴(셀 192개), 읽기 V_th가 전체 게이트 스윕과 9.2 µV 안, 병렬·순차 결과가 바이트까지 같음 |
| M4 | JSON Schema와 캐시를 갖춘 도구 인터페이스 `sim tool`·`opentcad.tools` | 스크립트 에이전트가 ΔV_th ≤ 5 mV인 최소 WL 간격 46.5 nm를 평가 6번으로 찾음, 도구 ΔV_th가 M2 스윕 결과와 4.4 µV 안 |
| M5 | 국소 Fowler–Nordheim 터널링과 준정적 Heun 시간 적분, 프로그램·유지·소거·읽기 시퀀스 | 긴 게이트 셀 프로그램 0.477 → 6.023 V, 원통 1D FN 기준과 0.86% 안 |

<p align="center">
  <img src="docs/images/fn-cell-vth.png" alt="현실 크기 NAND 셀의 FN 프로그램·소거 중 시간에 따른 V_th" width="640">
</p>

*`examples/multicell/fn-cell-short.yaml`(WL 30 nm): +18 V 프로그램과 −16 V 소거의 decade마다 읽은 V_th. 프로그램 창 +3.63 V, 소거 창 −3.74 V. 이 셀은 FN 정확도 카드의 긴 게이트 전제 밖이라 진단용 예제입니다.*

## 설치

### 요구 사항

| 항목 | 버전·설명 |
|---|---|
| OS | Windows 11 x64(개발·시험 환경), Linux x64(CI 설정 제공). macOS는 시험하지 않았습니다. |
| Python | 3.12(`.python-version`, `requires-python >= 3.12`) |
| [uv](https://docs.astral.sh/uv/) | `pyproject.toml`과 `uv.lock`으로 환경을 관리합니다 |
| DEVSIM | `devsim==2.12.0`(uv가 설치, 버전 고정) |
| Intel MKL | Windows·Linux에서는 `mkl` 휠이 자동으로 설치됩니다. DEVSIM은 실행 중에 BLAS/LAPACK을 불러오며, 없으면 `import devsim`이 실패합니다. |
| Gmsh | `gmsh==4.15.2` Python 휠(uv가 설치), 3D 메쉬에 씁니다 |
| 메모리 | 1D·2D 예제는 8 GB면 충분합니다. 멀티셀 배치는 자식 프로세스마다 약 2–3.5 GiB, 큰 3D 실행은 훨씬 많이 씁니다([성능](#성능과-자원)) |
| git | DEVSIM 원본 소스를 받아 비교하는 일부 시험에 필요합니다 |

### 순서

```bash
git clone https://github.com/Gudals0320/opentcad.git
cd opentcad
uv sync            # Python 3.12와 고정된 의존성으로 .venv를 만든다
uv run sim --version
```

`uv run sim --version`은 `opentcad 0.0.1`을 출력합니다. 아래 명령은 모두 `uv run`으로 부르며, 환경을 활성화하지 않아도 프로젝트 환경 안에서 돕니다.

**Windows.** 더 할 일은 없습니다. `mkl` 휠이 DEVSIM이 불러오는 수학 라이브러리를 줍니다. 이 문서의 명령은 PowerShell과 Git Bash에서 모두 돌고, 따옴표 쓰는 법이 다른 곳은 두 형태를 함께 적었습니다.

**Linux.** `uv sync`가 `mkl` 휠도 설치합니다. Gmsh 휠은 X11·OpenGL 라이브러리 몇 개에 링크되어 있어, 최소 설치 시스템(컨테이너, CI 러너)에서는 `libglu1-mesa libxrender1 libxcursor1 libxft2 libxinerama1`(Debian/Ubuntu 패키지 이름)이 필요할 수 있습니다. CI 워크플로는 이것을 설치합니다. Linux 설정은 있지만 아직 관리자가 직접 돌려 보지 않았습니다. 문제가 있으면 알려 주세요.

**스레드.** `MKL_NUM_THREADS`를 따로 정하지 않아도 됩니다. opentcad가 1D·2D 실행에서는 MKL을 한 스레드로 두고, 3D에서는 더 많은 스레드를 쓰기 전에 MKL CBWR(조건부 비트 재현성)을 켜므로 결과가 스레드 수에 달라지지 않습니다.

## 빠른 시작

아래 명령은 모두 12코어 Windows 11 데스크톱에서 적힌 그대로 돌려 확인했고, 시간도 그 기계 기준입니다. 결과는 `runs/<name>/`(git이 무시)에 쓰고, 다른 곳에 쓰려면 `--out <폴더>`를 붙입니다. 같은 입력을 다시 돌리면 이전 실행 폴더를 지우고 새로 씁니다.

### 1. 풀지 않고 구조만 검사

```bash
uv run sim check examples/diode1d.yaml
```

`sim check`는 DEVSIM을 불러오지 않고 파일을 검사해 요약(영역, 도핑, 축별 메쉬 노드 수, 전극, 스윕 점 수)을 보입니다. 1초쯤 걸립니다. 배치 목록이면 모든 자식을 검사합니다. 잘못된 파일은 문제마다 위치를 적어 거부하고(예: `contacts.1.x: 소자 범위 [0 um, 1 um] 밖이다: 1.5 um`) 종료 코드 1을 냅니다.

### 2. 1D 다이오드 실행(약 15초)

```bash
uv run sim run examples/diode1d.yaml
```

```text
pn-diode-1d: 실행 ok -> runs\pn-diode-1d
스윕 forward: ok, 17/17점
스윕 reverse: ok, 21/21점
S1-1  통과  값 1.330e-16  허용 1.000e-02 상대  열평형 전위
S1-2  통과  값 1.110e-16  허용 1.000e-06 V  접촉 전위
S1-3  통과  값 8.254e-15  허용 1.000e-02 상대  I-V 점별 비교(참조 솔버 대 DEVSIM)
...
S1-8  통과  값 8.254e-15  허용 1.000e-06 상대  같은 노드 비교
리포트: runs\pn-diode-1d\report.html
```

DEVSIM으로 순방향·역방향 스윕을 풀고, 같은 다이오드를 독립 참조 솔버로 다시 푼 뒤(`ref/`, 촘촘한 메쉬는 `ref-fine/`) 카드 여덟 개를 판정합니다. 브라우저로 `runs/pn-diode-1d/report.html`을 엽니다.

### 3. 현실 크기 3D NAND 셀 실행(약 80초)

```bash
uv run sim run examples/multicell/cell-short-q0.yaml
```

WL 30 nm인 축대칭(원통) 전하 트랩 셀입니다. 장채널 해석식 카드는 평면 벌크 트랜지스터가 아니라는 까닭과 함께 "해당 없음"으로 나오고, 전류 합·열평형 전류·원통 기하 카드(`S3-3`, `S3-4`, `SM1-2`)는 판정해 통과합니다.

### 4. 배치 실행(jobs 2로 약 2.5분)

```bash
uv run sim batch examples/multicell/trap-short.yaml --jobs 2
```

배치 목록은 구조 파일 여러 개를 적습니다. 각 `solve` 항목이 자식 실행 하나가 되고, 자식은 프로세스로 동시에 돌며, 배치 카드가 자식끼리 비교합니다. 이 목록은 전하 없는 셀과 갇힌 전하 상태 둘을 비교해 ΔV_th를 원통 해석식과 견줍니다(이 짧은 셀에서는 해석식의 약 0.95배라, 5% 카드는 긴 게이트 전제에 걸려 해당 없음). 결과: `runs/trap-short/batch.json`, `batch-extract.json`, `verify.json`, `report.html`, 자식마다 폴더 하나.

### 5. JSON으로 도구 부르기(약 2분, 다시 부르면 캐시에서 즉시)

```bash
uv run sim tool --list                    # 모든 도구의 입력·출력 JSON Schema
uv run sim tool describe --json '{}'      # 템플릿, 범위, 상태, 비용 어림. 시뮬레이션은 하지 않는다
echo '{"spacing_nm": 60, "n_wl": 3, "cell": 1, "pattern": "330"}' | uv run sim tool evaluate_interference --json -
```

마지막 명령은 간격 60 nm인 WL 3개 NAND 스트링을 만들고, 가운데 셀(`cell` 1)의 V_th를 주어진 패턴("330": WL0·WL1은 상태 3, WL2는 지움)으로 한 번, 선택 셀 상태만 남긴 기준 패턴("030")으로 한 번 읽어 JSON 한 줄을 냅니다.

```json
{"schema_version":1,"tool":"evaluate_interference","status":"ok","exit_code":0,"input":{"spacing_nm":60.0,"n_wl":3,"cell":1,"pattern":"330"},"result":{"cell":"wl1","pattern":"330","reference_pattern":"030","vth":1.825733852741451,"vth_ref":1.8235500552701973,"dvth":0.0021837974712537456,"i_crit":5.235987755982985e-07},"units":{...},"artifacts":{...},"warnings":[],"errors":[],"failure":null}
```

ΔV_th = 2.18 mV입니다. 같은 입력을 다시 부르면 `runs/_tools/`에서 같은 바이트를 1초쯤에 돌려줍니다(stderr에 `sim tool: cache hit <key>`). JSON을 표준 입력으로 넘기는 `--json -`은 Git Bash와 PowerShell에서 똑같이 동작하고, `--json '{...}'`로 바로 넘기는 방법도 Bash와 PowerShell 7에서 됩니다.

### 더 긴 예제

주요 기준 소자입니다. 시간은 같은 기계에서 한 번 돌린 값입니다.

| 명령 | 보여 주는 것 | 시간 |
|---|---|---|
| `uv run sim run examples/mosfet2d.yaml` | 3단계 장채널 MOSFET: SS, V_th, g_m 이동도를 Pao–Sah 기준과 비교 | 약 14분 |
| `uv run sim run examples/multicell/string1-s30-read-p.yaml` | 프로그램된 WL 1개 스트링의 셀 읽기(목표 풀이) | 약 30초 |
| `uv run sim run examples/multicell/fn-cell-short.yaml` | V_th 체크포인트가 있는 FN 프로그램·유지·소거 시퀀스 | 약 11분 |
| `uv run sim batch examples/shortchannel/batch.yaml` | 4단계 L 스윕(자식 10개), roll-off·DIBL 카드 | 수십 분 |
| `uv run sim batch examples/nanosheet/short.yaml` | 6단계 L = 20 nm GAA 나노시트·FinFET | 몇 시간 |

리포트를 읽는 법까지 담은 단계별 안내는 **[사용자 가이드](docs/guide/README.ko.md)**에 있습니다.

## 구조 파일(YAML)

구조 파일 하나에 기하, 도핑, 전극, 물리, 풀이 계획을 모두 담습니다. 예제 파일 머리 주석에 규칙이 적혀 있고, 이 절은 그것을 요약합니다. 모든 블록의 자세한 설명은 [사용자 가이드](docs/guide/README.ko.md#구조-파일-참조)에 있습니다.

### 공통 규칙

- **단위.** 길이에는 단위를 붙입니다: `nm`, `um`, `cm`(`20 nm`, `0.5 um`). 농도는 cm⁻³(단위 생략 가능: `1e17`), 전압은 `V`·`mV`, 시간은 `s`, 온도는 `K`. 내부 단위는 DEVSIM과 같은 cm·s·V·K입니다.
- **구간.** 영역·도핑·전극은 축별 구간으로 쓰고 반열린 `[시작, 끝)`으로 읽습니다. 소자의 마지막 끝점만 닫힌 끝입니다.
- **메쉬 선.** `mesh.x`(와 `y`, `z`)는 `{at, spacing}` 선 목록이고, 사이는 메셔가 등비로 잇습니다. 구간 끝점은 모두 메쉬 노드에 놓여야 하며, `sim check`가 이를 확인하고 축별 노드 수·최소 간격·최대 이웃 간격비를 보입니다.
- **이름.** 실행·영역·전극·스윕 이름은 `[A-Za-z0-9._-]`만 씁니다(경로가 되기 때문).

### 1D: pn 다이오드(`examples/diode1d.yaml`)

```yaml
name: pn-diode-1d
dimension: 1
temperature: 300 K
mesh:
  x:
    - {at: 0 um,   spacing: 10 nm}
    - {at: 0.5 um, spacing: 1 nm}
    - {at: 1 um,   spacing: 10 nm}
regions:
  - {name: si, material: Si, x: [0 um, 1 um]}
doping:
  - {region: si, species: acceptor, profile: uniform, conc: 1e17, x: [0 um, 0.5 um]}
  - {region: si, species: donor,    profile: uniform, conc: 1e17, x: [0.5 um, 1 um]}
contacts:
  - {name: anode,   type: ohmic, x: 0 um}
  - {name: cathode, type: ohmic, x: 1 um}
physics:
  models: [poisson, continuity, srh, mobility.constant]
  params:
    Si: {taun: 1e-7 s, taup: 1e-7 s}      # 재료 기본값 덮어쓰기
solve:
  - name: forward
    sweep: {contact: anode, from: 0 V, to: 0.8 V, step: 0.05 V}
  - name: reverse
    sweep: {contact: anode, from: 0 V, to: -2 V, step: 0.1 V}
```

열평형을 먼저 풀고 각 스윕은 열평형에서 시작합니다. 스윕하지 않는 전극은 0 V입니다.

### 2D: MOSFET(`examples/mosfet2d.yaml`)

2D는 `y` 구간, 트랜지스터 역할을 정하는 `device` 블록, 절연체 영역, `type: oxide`인 게이트 전극(산화막 면에 전위를 주고 일함수는 없음)을 더합니다. 전극은 선분이라 한 축은 값, 다른 축은 구간입니다.

```yaml
device: {kind: mosfet, channel: n, gate: gate, source: source, drain: drain, body: body}
regions:
  - {name: si, material: Si,   x: [0 um, 3 um],     y: [0 um, 1 um]}
  - {name: ox, material: SiO2, x: [0.4 um, 2.6 um], y: [-10 nm, 0 nm]}
contacts:
  - {name: gate,   type: oxide, x: [0.4 um, 2.6 um], y: -10 nm}
  - {name: source, type: ohmic, x: [0 um, 0.4 um],   y: 0 um}
  - {name: drain,  type: ohmic, x: [2.6 um, 3 um],   y: 0 um}
  - {name: body,   type: ohmic, x: [0 um, 3 um],     y: 1 um}
solve:
  - name: idvg
    bias: {drain: 0.05 V}                 # 고정 바이어스: 열평형 뒤 올리고 스윕 내내 유지
    sweep:
      contact: gate
      from: 0 V
      segments:                           # 구간마다 다른 간격
        - {to: 0.6 V, step: 10 mV}
        - {to: 0.9 V, step: 5 mV}
        - {to: 2.5 V, step: 10 mV}
```

2D 전류는 단위 폭당(A/cm)입니다. `mesh.mesher: gmsh`를 쓰면 같은 단면을 Gmsh로 만듭니다(2D·3D 비교용).

### 원통 2D: 3D NAND 셀(`examples/multicell/cell-long-q0.yaml`)

`coordinates: cylindrical`은 x를 반지름 r(축 x = 0), y를 축 방향 z로 읽습니다. 전류는 한 바퀴 전체 전류(A)입니다. `charges:`는 절연체 영역에 부호 있는 고정 부피 전하(cm⁻³)를 둡니다. Si3N4 트랩층에 저장된 전하를 이렇게 나타냅니다.

```yaml
coordinates: cylindrical
regions:
  - {name: core, material: SiO2,  x: [0 nm, 15 nm],  y: [0 nm, 700 nm]}
  - {name: ch,   material: Si,    x: [15 nm, 25 nm], y: [0 nm, 700 nm]}
  - {name: tox,  material: SiO2,  x: [25 nm, 30 nm], y: [0 nm, 700 nm]}
  - {name: nit,  material: Si3N4, x: [30 nm, 36 nm], y: [0 nm, 700 nm]}
  - {name: box,  material: SiO2,  x: [36 nm, 44 nm], y: [0 nm, 700 nm]}
charges:
  - {region: nit, x: [30 nm, 36 nm], y: [100 nm, 600 nm], conc: -1e19}
contacts:
  - {name: gate,   type: oxide, x: 44 nm, y: [100 nm, 600 nm]}
  - {name: source, type: ohmic, x: [15 nm, 25 nm], y: 0 nm}
  - {name: drain,  type: ohmic, x: [15 nm, 25 nm], y: 700 nm}
```

원통 실행은 `poisson`, `continuity`, `srh`, `mobility.constant`만 받습니다. 몸체가 떠 있는 이 셀들은 게이트 스윕을 0이 아닌 전압에서 시작할 수 있고, 실행은 0 V 열평형을 점 0으로 저장한 뒤 시작 전압에서 다시 풉니다. WL이 여럿인 NAND 스트링은 손으로 쓰지 않고 `examples/multicell/make_strings.py`(생성기 `opentcad.multicell.string`)로 만듭니다.

### 3D 늘이기(`examples/mosfet3d/mosfet3d.yaml`)

2D 단면에 최상위 `z` 블록을 더하면 Gmsh가 z 방향으로 균일하게 늘입니다.

```yaml
dimension: 3
z: {width: 0.5 um, layers: 5}            # layers 대신 spacing도 된다
```

영역·도핑·전극은 2D와 똑같이 씁니다(z 없음). 전류는 폭 전체의 A입니다.

### 3D 상자 모드(`examples/nanosheet/gaa-L20.yaml`, `examples/finfet/fin-L20.yaml`)

산화막이 채널을 두르는 것처럼 단면을 늘여 만들 수 없는 모양은 `mesh.z`와 x·y·z 상자로 씁니다. 영역은 `boxes` 목록, 전극은 `faces` 목록(각 면은 한 축에 수직)일 수 있습니다.

```yaml
regions:
  - {name: si, material: Si, x: [0 nm, 60 nm], y: [1 nm, 6 nm], z: [1 nm, 21 nm]}
  - name: ox
    material: SiO2
    boxes:
      - {x: [20 nm, 40 nm], y: [0 nm, 1 nm], z: [0 nm, 22 nm]}
      - {x: [20 nm, 40 nm], y: [6 nm, 7 nm], z: [0 nm, 22 nm]}
      # ... 상자 둘을 더해 고리를 닫는다
contacts:
  - name: gate
    type: oxide
    faces:
      - {x: [20 nm, 40 nm], y: 0 nm, z: [0 nm, 22 nm]}
      # ... 면 셋을 더한다
```

어느 상자에도 들지 않는 곳은 빈 곳(자연 경계)입니다. 3D 실행은 `poisson`, `continuity`, `srh`, `mobility.constant`, `mobility.klaassen`, 요소 연속 모델, `density_gradient.electron`을 엽니다.

### solve 항목

`solve:`의 항목마다 `name`과 다음 셋 가운데 하나를 씁니다.

| 종류 | 쓰임 | 예 |
|---|---|---|
| `sweep` | 전극 하나를 올린다: `{contact, from, to, step}` 또는 `{contact, from, segments}`, `bias`가 다른 전극을 붙잡는다 | `examples/mosfet2d.yaml` |
| `read` | 셀 읽기: 셀마다 drain 전류가 정전류 기준에 닿는 게이트 전압을 푼다: `{cells, start, at?}`. `at`은 drain 전류를 함께 남길 읽기 전압 목록 | `examples/multicell/string1-s30-read-p.yaml` |
| `sequence` | 셀 하나의 동작 시퀀스: `{cell, start, ops, tunneling?, dvth_max?}`. `ops`는 `read`, 그리고 `gate`·`t`를 갖는 `program`·`erase`·`retain` | `examples/multicell/fn-cell-short.yaml` |

최상위 `solver:` 블록(선택)으로 Newton 한도(`max_iterations`, 기본 1e-12인 `relative_error`, `min_step`, `max_retries`)를 바꿉니다.

### 배치 목록

```yaml
batch_version: 1
name: trap-short
children:                       # 경로는 이 목록 파일 기준
  - cell-short-q0.yaml
  - cell-short-qm1e19.yaml
  - cell-short-qm2e19.yaml
trap:                           # 판정 블록(선택)
  pairs:
    - {reference: cell-short-q0.idvg, charged: cell-short-qm1e19.idvg}
    - {reference: cell-short-q0.idvg, charged: cell-short-qm2e19.idvg}
```

모든 자식의 모든 `solve` 항목이 `<구조 이름>.<solve 이름>` 레이블의 자식 실행 하나가 됩니다. 선택 블록이 배치 카드와 추출을 고릅니다: `compare`(모델 켬·끔), `width_compare`(3D 대 2D), `nano`, `trap`, `interference`, `pattern`, `read_check`. 그런 블록이 없는 목록(예: `examples/shortchannel/batch.yaml`)은 자식이 한 MOSFET 계열이면 L 스윕 카드를 받습니다.

## 결과물과 읽는 법

### 실행 폴더

```text
runs/<name>/
  run.json          실행 요약: 상태, 단위, 정밀도, 솔버 설정, 병렬 설정, 파라미터, 구조 덤프, 메쉬 정보,
                    스윕별 상태·실패 까닭, 하위 실행, 출처(버전, 호스트 이름, 시각, 벽시계)
  input.yaml        받은 구조 파일 원문
  mesh.npz          영역별 메쉬와 정적 양
  mesh.msh          Gmsh 메쉬(3D와 2D gmsh 실행만)
  <sweep>.iv.csv    수렴한 점마다 한 행: point, V_<전극>..., In_/Ip_/I_<전극>...
  <sweep>.seq.csv   시퀀스 항목: 시간 걸음마다 한 행
  <sweep>.ckpt/     시퀀스 체크포인트(트랩층 칸별 전하)
  fields/<sweep>/<k>.npz   고른 점의 노드·edge 필드
  solver_log.csv    모든 Newton 시도: 바이어스, 스텝, 수렴 여부, 반복 수, 방정식별 오차
  engine.log        엔진 출력
  extract.json      추출 파라미터(아래)
  verify.json       카드(아래)
  report.html       오프라인 리포트
  ref/, ref-fine/, mesh-half/   하위 실행(참조 솔버, 촘촘한 참조, 간격 반 메쉬)
```

텍스트 파일은 모두 UTF-8입니다. CSV 숫자는 `.17g`로 써서 double 값이 그대로 돌아옵니다. 단자 전류는 전극에서 소자로 들어가는 쪽이 양입니다. 단자 전류 단위: 1D A/cm², 2D A/cm(단위 폭당), 3D A(폭 전체), 원통 2D A(한 바퀴 전체). `run.json`에는 호스트 이름과 시각이 들어 있으니 실행 폴더를 공개할 때는 지우세요.

### extract.json

MOSFET 실행은 스윕마다 `vth`(정전류법, I_crit = 1e-7 A × W/L, 로그 선형 보간), `ss`(mV/dec, I_d ∈ [1e-3, 1e-1] I_crit의 최소제곱), `mu_ext`(V_d = 50 mV, V_th + 1 V에서의 g_m 이동도), `vth_max_gm`(참고용)과 `i_crit`, `i_floor`(잡음 바닥), 각 값에 쓴 점 번호를 담습니다. 읽기 항목은 `reads`(셀별 V_th와 읽기 전압별 전류), 시퀀스는 `sequences`(체크포인트별 V_th, 프로그램·소거 창, 유지 손실 비, FN 맞춤)를 더합니다. 추출하지 못한 양은 값 대신 `{"error": "<까닭>"}`입니다. 배치는 비교 표(ΔV_th 쌍, 간격별 간섭, 패턴 분포와 마진 등)를 담은 `batch-extract.json`을 씁니다.

### report.html

검증 카드(세부와 까닭), 추출값, 그림(V_th·SS 구간·잡음 바닥을 표시한 로그·선형 I–V, g_m, 전위·운반자 농도 맵(3D는 단면, 원통 셀은 r–z 맵), 점별 Newton 반복 수), 스윕 상태, 쓴 파라미터, 실행 환경을 담은 파일 하나입니다. 외부 참조도 스크립트도 없어 메일로 보내거나 휴대폰에서 열 수 있습니다. 배치 리포트는 자식에 걸친 표와 그림을 더하고 자식 리포트로 링크합니다.

### Python으로 결과 읽기

```python
from opentcad.results import load_run

run = load_run("runs/mosfet-2d")
iv = run.sweeps["idvg"].columns          # CSV 열 이름을 키로 하는 NumPy 배열 dict
print(run.meta["status"], iv["V_gate"][-1], iv["I_drain"][-1])
```

`load_run`은 NumPy와 표준 라이브러리만 씁니다(DEVSIM 불필요). 결과 형식 전체 명세는 `src/opentcad/results/format.md`입니다.

## 검증 카드와 종료 코드

실행과 배치마다 카드가 붙습니다. 카드는 번호, 값, 허용치, 단위, 세부를 갖습니다.

| 카드 상태 | 뜻 | `verify.json`에서 |
|---|---|---|
| **통과** | 판정했고 허용 안 | `"passed": true` |
| **실패** | 판정했고 허용 밖 | `"passed": false`, `"value"` 있음 |
| **판정 못 함** | 카드를 계산하지 못함(예: 입력 파일이 없음). 실패로 칩니다 | `"passed": false`, `"value": null`, `details.reason` |
| **해당 없음** | 그 소자에서는 카드의 전제가 성립하지 않음. 까닭을 적고, 실패가 아닙니다 | `"passed": null`, `details.reason` |
| **경고** | `"severity": "warning"`인 진단 카드가 실패. 보이지만 종료 코드에 넣지 않습니다 | `"passed": false`, `"severity": "warning"` |

어느 카드가 붙는지는 소자 종류와 배치 블록이 정합니다. 예: 다이오드는 `S1-1…S1-8`(참조 솔버, 키르히호프, 열평형 전류, 메쉬, 해석식), MOSFET은 `S3-1…S3-7`(Pao–Sah 대비 SS·이동도, 열평형 전류, 키르히호프, `--mesh-check` 메쉬 수렴, V_th 경고, 기준값 재현), L 스윕·모델 비교는 `S4-*`, 3D 대 2D는 `S5-*`, 나노 소자는 `S6-*`, 멀티셀은 `SM1-*`…`SM5-*`. 정의, 방법, 허용치는 [docs/testing.md](docs/testing.md)와 [docs/testing-multicell.md](docs/testing-multicell.md)에 있고, 카드 번호는 시험 이름(`test_S3_1_*`)과 같습니다.

### 종료 코드(`sim run`, `sim batch`)

| 코드 | 뜻 |
|---|---|
| 0 | 성공: 실패한 카드 없음(해당 없음은 실패가 아님) |
| 1 | 입력 오류: 구조 검사 실패, 또는 출력 폴더에 이전 실행이 아닌 내용이 있음 |
| 2 | 사용법 오류(잘못된 인자, 직교 2D MOSFET이 아닌 구조에 `--mesh-check`) |
| 3 | 스윕이 끝까지 수렴하지 못함(리포트는 만든다) |
| 4 | 카드 실패 또는 판정 못 함(리포트는 만든다) |
| 5 | 내부·엔진 오류 |

우선순위는 5 > 3 > 4입니다. `sim check`는 0, 1, 2만 냅니다. `sim tool`은 봉투의 `exit_code`를 냅니다: 0 ok, 1 입력 오류, 3 읽기 실패, 4 자식 카드 실패, 5 내부 오류(사용법 오류는 2).

## Python API와 에이전트 도구 인터페이스

### 도구

도구 셋은 템플릿 하나(MACARONI: core SiO2 15 nm, Si 채널 10 nm, 터널 산화막 5 nm, Si3N4 6 nm, 차단 산화막 8 nm, WL 30 nm, 통과 WL 6 V, drain 50 mV)로 만든 3D NAND 스트링을 평가합니다.

| 도구 | 입력 | 결과 |
|---|---|---|
| `describe` | `{}` | 템플릿 층, 입력 범위, 상태 표, V_th 정의, WL 수·간격별 노드 수·메모리·시간 어림 |
| `evaluate_interference` | `spacing_nm`(20–240, 0.5의 배수), `n_wl`(3–8), `cell`, `pattern` | 패턴을 넣은 셀 하나의 V_th, 이웃을 지운 V_th, ΔV_th, I_crit |
| `evaluate_pattern` | `spacing_nm`, `n_wl`, `pattern`, `v_read`(선택 목록) | 모든 셀의 V_th와 읽기 전압마다 drain 전류 |

패턴은 source 쪽(`wl0`)부터 WL마다 숫자 하나인 문자열입니다. 숫자 d는 저장 전하 상태 d를 고릅니다: 0 = 0(지움), 1 = −3.33e18, 2 = −6.67e18, 3 = −1e19 cm⁻³.

- **스키마.** `src/opentcad/tools/schema.json`(`sim tool --list`도 같은 내용을 출력)이 도구마다 평평한 입력 스키마(`additionalProperties: false`, 함수 호출에 바로 쓸 수 있음)와 출력 스키마를 줍니다.
- **봉투.** 모든 호출은 키 차례가 고정된 JSON 객체 하나를 돌려줍니다: `schema_version`, `tool`, `status`(`ok`, `failed`, `invalid_input`, `error`), `exit_code`, `input`(정규화), `result`, `units`, `artifacts`(`--out` 기준 실행 폴더와 만든 구조 파일), `warnings`, `errors`(`[{field, code, reason}]`), `failure`. 시각·호스트 이름·절대 경로가 없어서 같은 입력이면 같은 바이트입니다.
- **입력 오류**는 DEVSIM을 부르기 전에 모아 돌려줍니다. 예: `not_multiple`, `length_mismatch`, `cell_out_of_range`, `bad_digit`, `unknown_field`.
- **캐시.** 결과는 `<out>/_tools/<도구>/<키>/`에 남고, 키는 정규화한 입력과 만든 구조를 해시한 값입니다. 같은 호출은 저장된 바이트를 바로 돌려줍니다. 메모리 어림이 4 GiB를 넘는 입력은 거부하지 않고 `memory_estimate` 경고를 답니다.

### Python

```python
from opentcad import tools

if __name__ == "__main__":       # 필수: 평가가 자식 프로세스를 spawn으로 띄운다
    env = tools.evaluate_interference(spacing_nm=60, n_wl=3, cell=1, pattern="330", out="runs")
    print(env["status"], env["result"]["dvth"])
    bad = tools.call("evaluate_interference", {"spacing_nm": 61.2, "n_wl": 3, "cell": 5, "pattern": "33"})
    print(bad["status"], [e["code"] for e in bad["errors"]])
    # invalid_input ['not_multiple', 'length_mismatch', 'cell_out_of_range']
```

`tools.call(name, payload)`은 CLI와 같은 JSON 객체를 받습니다. 결정적 예제 에이전트 `examples/agent/scripted_agent.py`는 `sim tool`만 불러 ΔV_th ≤ 5 mV인 최소 WL 간격을 찾고, 결론 JSON과 호출 기록을 씁니다(약 20분, `examples/agent/README.md`).

더 아래 단계의 부품도 import할 수 있습니다: `opentcad.structure.load_structure`, `opentcad.pipeline.run_one`, `opentcad.batch.run_batch`, `opentcad.results.load_run`, `opentcad.results.extraction`, `opentcad.multicell.string`(스트링 생성기). 지금은 내부 API라 바뀔 수 있습니다.

## 시험

```bash
uv run pytest
```

기본 묶음은 병렬로 돌고(pytest-xdist, `-n auto`) `slow`·`meshcheck` 표시가 붙은 시험을 뺍니다. 개발 기계(논리 코어 24)에서 시험 2229개가 약 74초에 돌았습니다. 구조 검사, 메쉬 규칙, 물리 모듈마다 조립 항등식, 기준 솔버, 추출, 합성 데이터에 대한 카드, 리포트, CLI, 도구 레이어, 작은 DEVSIM 실행을 다룹니다. 일부 시험은 DEVSIM 원본 예제 스크립트와 비교하므로, 처음 돌 때 DEVSIM v2.12.0rc2와 관련 저장소 둘을 `git`으로 임시 폴더에 받습니다(`OPENTCAD_DEVSIM_SRC`, `OPENTCAD_DEVSIM_DG_SRC`, `OPENTCAD_DEVSIM_3DMOS_SRC`로 이미 받은 경로를 줄 수도 있습니다).

단계별 기준 소자 전체로 판정하는 시험은 표시를 붙여 따로 돌립니다.

```bash
uv run pytest -m slow -n 0 tests/stage3          # 3단계 기준 MOSFET
uv run pytest -m meshcheck -n 0                  # 간격 반 메쉬 수렴(각 약 1–1.5시간)
```

`slow` 시험은 하나에 몇 분에서 몇 시간입니다(예: 멀티셀 M5 약 17분, 6단계 단채널 나노 배치 약 2.8시간, 전체 목록과 시간은 `pyproject.toml`). 평소 변경에는 필요 없습니다.

## 성능과 자원

`docs/experiments/devsim-parallel.md`와 `docs/research/multicell.md`의 측정에서:

- **정밀도가 가장 큰 비용입니다.** 검증하는 실행은 모두 extended(float128)입니다. double은 약 4.7배 빠르지만 부임계 전류가 잡음이라 쓰지 않습니다.
- **병렬.** DEVSIM은 프로세스마다 한 스레드에서만 부르고, 서로 독립인 실행(스윕, L 값, 패턴, 메쉬 반분)을 프로세스로 나누는 것이 가장 큰 가속입니다. 모델 평가 스레드(`--threads`, 기본 최대 6)는 실행 하나를 최대 약 1.75배 빠르게 하고 결과 바이트를 바꾸지 않습니다. 배치 동시 수는 코어 예산(논리 코어의 절반)과 노드 수로 어림한 메모리로 정하고, 큰 자식부터 띄웁니다.
- **결정성.** 결과(`iv.csv`, 필드, `mesh.npz`, `solver_log.csv`, `extract.json`, 배치 추출과 카드)는 `--jobs`·`--threads`가 달라도 바이트로 같습니다. `run.json`, `batch.json`, `engine.log`, `report.html`에는 시각과 설정이 들어 있습니다.
- **메모리.** 멀티셀 자식 실행은 하나에 약 2–3.5 GiB(WL 3 스트링 2.66 GiB, WL 8 스트링 3.52 GiB), 2D 단채널 배치 자식은 프로세스 하나 최대 2.9 GB였습니다. 지금의 직접 풀이(MKL Pardiso, extended)는 프로세스 하나 12 GB에서 약 11만 노드, 약 25 GB에서 약 20만 노드가 끝이라 3D 문제 크기를 제한합니다.
- **대표 시간**(12코어 데스크톱): 1D 다이오드 15초, 2D 장채널 MOSFET 약 14분, 현실 크기 NAND 셀 스윕 80초, NAND 도구 평가 2–3분, 64패턴 스트링 배치 jobs 2로 약 2.3시간.

## 한계와 알려진 문제

- **엔진.** DEVSIM 2.12.0을 수정하지 않고 씁니다. 그 과정에서 찾은 엔진 결함은 opentcad 쪽에서 피해 가고, 재현 값과 함께 `docs/research/devsim-upstream.md`에 적어 두었다가 upstream에 올릴 예정입니다.
- **참조 솔버 범위.** 1D 참조 솔버는 기본 모델 넷만 풉니다. 다른 1D 조합은 참조 카드가 해당 없음입니다.
- **기하별 모델.** 원통 실행은 Poisson, 연속, SRH, 상수 이동도만, 3D 실행은 모델 일부(위)만 엽니다.
- **해석식 카드는 전제가 있어야 합니다.** 장채널 MOSFET 카드(평면 벌크 소자), 원통 ΔV_th·FN 카드(긴 게이트, L ≥ 10 × 게이트 스택 두께)는 전제 밖에서 해당 없음입니다. 현실 크기 30 nm NAND 셀은 진단 사례입니다.
- **터널링 모델.** 터널 산화막 음극 전계의 국소 Fowler–Nordheim만 씁니다. 정공 터널링, 트랩 점유 동역학, 게이트 역주입, 비국소 WKB는 없습니다. 그래서 소거와 유지 결과는 진단입니다. 과소거가 나올 수 있고, 0 V 국소 FN 전류가 double 해상도보다 훨씬 작아 유지 손실이 0으로 계산됩니다(하한).
- **NAND 스트링.** 템플릿 하나로 만든 접합형 스트링만 다룹니다. V_th가 접합 모양과 근처 메쉬에 10 mV 넘게 민감하므로 같은 템플릿으로 만든 구조끼리만 비교합니다. 도구 인터페이스는 MACARONI 템플릿만 지원합니다.
- **3D 크기.** 직접 풀이 때문에 3D 실행은 12 GB당 약 10⁵ 노드가 한계입니다. 반복 풀이와 out-of-core를 계획하고 있습니다.
- **수렴.** density gradient 역방향 수렴은 보장하지 않습니다(진단만). 6단계 단채널 판정은 건전성 검사이고 맞춘 목표 수치가 아닙니다.
- **언어.** CLI 메시지, 리포트 글, 설계 문서 대부분이 한국어입니다.
- **플랫폼.** 시험한 플랫폼은 Windows입니다. Linux는 CI 설정만 있고 아직 확인하지 않았으며, macOS는 시험하지 않았습니다.

## 앞으로 할 일

- **다음: M6, 3D DRAM 미니 어레이.** 5·6단계 3D 역량 위에서 32 GB에 들어가는 최대 규모를 재고, 인접 셀 결합이나 RowHammer 과도 해석을 한 사례 이상 재현합니다. 착수 전에 엔진을 고치지 않고 3D 용량을 넓히는 선형 풀이 콜백 시제품(DEVSIM 솔버 콜백으로 MKL Pardiso → out-of-core, 잔차 감시)을 만듭니다.
- **M5 뒤 후보**(고를 예정): 스트링 전체의 프로그램 시퀀스(이웃 셀 프로그램 간섭), 비국소 WKB 터널링(원통 곡률, 게이트 끝 전계), 소거를 위한 정공 터널링과 트랩 점유.
- **열린 질문**: 메모리 어림 4 GiB를 넘는 도구 입력을 거부할지 jobs를 낮춰 돌릴지, 수치 범위 키워드를 뺀 함수 호출용 스키마 사본을 낼지, density gradient 역방향 수렴을 보장할지, 급접합 모서리 국소 메쉬 세분, 단채널 목표 수치, 큰 모듈 나누기, 기록해 둔 DEVSIM 문제를 upstream에 올리기.

지금 계획은 [docs/PLAN.md](docs/PLAN.md)에 있습니다.

## 문서 지도

| 문서 | 내용 |
|---|---|
| [docs/guide/README.ko.md](docs/guide/README.ko.md) | 사용자 가이드: 단계별 안내와 구조 파일 참조([English](docs/guide/README.md)) |
| [docs/BRIEF.md](docs/BRIEF.md) | 목표, 범위, 단계별 완료 기준, 정한 것과 까닭 |
| [docs/ARCH.md](docs/ARCH.md) | 코드 구조, 데이터 흐름, 모듈 경계 |
| [docs/PLAN.md](docs/PLAN.md) | 지금 하는 일, 다음 할 일, 열린 결정 |
| [docs/testing.md](docs/testing.md), [docs/testing-multicell.md](docs/testing-multicell.md) | 완료 기준과 카드 정의 |
| [docs/research/](docs/research/) | 배경 연구: 판정 근거, 멀티셀 방향, 엔진 필요성, DEVSIM upstream 발견 |
| [docs/experiments/devsim-parallel.md](docs/experiments/devsim-parallel.md) | 스레드·MKL·정밀도·프로세스 병렬 측정 |
| `src/opentcad/physics/*.md`, `src/opentcad/refsolver/derivation.md`, `src/opentcad/paosah/derivation.md` | 모델별 유도 노트와 파라미터 출처 |
| `src/opentcad/results/format.md` | 결과 파일 형식 명세 |
| `src/opentcad/tools/tools.md` | 도구 레이어: 입력, 오류 코드, 캐시, 비용 어림 |
| [CHANGELOG.md](CHANGELOG.md) | 지금 있는 것, 영역별 |

## 기여, 라이선스, 인용

버그 보고, 실패하는 구조 파일, 모델 유도, 문서 고침 등 기여를 환영합니다. 먼저 [CONTRIBUTING.md](CONTRIBUTING.md)를 읽어 주세요. 설정, 시험, 물리를 바꾸면 유도 노트를 함께 쓰는 규칙, DEVSIM에서 가져온 코드의 출처 규칙을 설명합니다. [행동 강령](CODE_OF_CONDUCT.md)을 지켜 주세요. 보안 문제는 [SECURITY.md](SECURITY.md)를 보세요.

**라이선스.** Apache License 2.0([LICENSE](LICENSE)), 저작권 표기 "opentcad contributors". 물리 레이어 일부와 몇몇 시험은 DEVSIM, devsim_density_gradient, devsim_3dmos(모두 Apache-2.0)에서 가져와 고쳐 썼습니다. [NOTICE](NOTICE)에 목록이 있고 해당 파일 머리에 출처를 적었습니다.

**감사.** opentcad는 DEVSIM LLC의 [DEVSIM](https://github.com/devsim/devsim)(엔진, 그리고 모델 레이어를 다시 세운 바탕인 물리 스크립트)과 3D 메쉬를 만드는 [Gmsh](https://gmsh.info/), 그리고 NumPy, SciPy, Matplotlib, pydantic, PyYAML 위에 서 있습니다.

**인용.** 출판물에서 opentcad를 쓰면 저장소를 인용해 주세요. [CITATION.cff](CITATION.cff)에 메타데이터가 있습니다(GitHub의 "Cite this repository" 버튼). DEVSIM도 함께 인용해 주세요.
