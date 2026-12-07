# opentcad 사용자 가이드

[English](README.md) | **한국어**

이 가이드는 적힌 그대로 돌려 본 명령으로 opentcad를 따라가며, 나온 결과를 읽는 법을 설명합니다. 설치와 개요는 [README](../../README.ko.md)를 먼저 보세요. 시간은 12코어·24스레드 Windows 11 데스크톱 기준이라 기계마다 다를 수 있습니다.

목차:

1. [시작하기 전에](#1-시작하기-전에)
2. [따라 하기: 독립 솔버와 맞춰 보는 1D 다이오드](#2-따라-하기-독립-솔버와-맞춰-보는-1d-다이오드)
3. [따라 하기: MOSFET Id–Vg와 리포트](#3-따라-하기-mosfet-idvg와-리포트)
4. [따라 하기: L 스윕 배치(단채널 효과)](#4-따라-하기-l-스윕-배치단채널-효과)
5. [따라 하기: 3D NAND 셀의 갇힌 전하](#5-따라-하기-3d-nand-셀의-갇힌-전하)
6. [따라 하기: 셀 읽기](#6-따라-하기-셀-읽기)
7. [따라 하기: `sim tool`로 WL 간격 간섭 평가](#7-따라-하기-sim-tool로-wl-간격-간섭-평가)
8. [따라 하기: 전하 트랩 셀 프로그램·소거](#8-따라-하기-전하-트랩-셀-프로그램소거)
9. [구조 파일 참조](#구조-파일-참조)
10. [문제 해결](#10-문제-해결)

---

## 1. 시작하기 전에

```bash
uv sync
uv run sim --version          # opentcad 0.0.1
```

- 모든 명령은 기본으로 `runs/<name>/`에 씁니다. `runs/`는 git이 무시합니다. 다른 곳에 쓰려면 `--out <폴더>`를 붙입니다. 같은 구조를 다시 돌리면 이전 실행 폴더를 지우고 새로 쓰고, 이전 실행이 아닌 내용이 든 폴더는 덮어쓰지 않습니다(종료 코드 1).
- 새로 쓰거나 고친 구조는 늘 `sim check`부터 돌립니다. 바로 끝나고 DEVSIM이 필요 없으며, 대부분의 실수(메쉬 밖 끝점, 소자 밖 전극, 모르는 모델·파라미터)를 잡습니다.

## 2. 따라 하기: 독립 솔버와 맞춰 보는 1D 다이오드

```bash
uv run sim check examples/diode1d.yaml
uv run sim run examples/diode1d.yaml          # 약 15초
```

`sim check`는 영역, 도핑, 전극, 두 스윕(`forward: 0 V -> 0.8 V, 17점`, `reverse: 0 V -> -2 V, 21점`)과 덮어쓴 파라미터(`Si.taun = 1e-07 s, Si.taup = 1e-07 s`)를 보입니다.

`sim run`은 다음을 합니다.

1. DEVSIM extended 정밀도로 다이오드를 풉니다(열평형, 그다음 열평형에서 각 스윕).
2. 같은 다이오드를 NumPy/SciPy 참조 솔버로 같은 노드(`ref/`)와 두 번 반분한 메쉬(`ref-fine/`, 1025노드)에서 다시 풉니다.
3. 카드 S1-1부터 S1-8까지 판정하고 `report.html`을 씁니다.

| 카드 | 보는 것 | 이 실행의 값 | 허용 |
|---|---|---|---|
| S1-1 | 열평형 전위, 참조 대 DEVSIM | 1.3e-16 | 1% |
| S1-2 | 접촉식 대비 내장 전위 | 1.1e-16 V | 1e-6 V |
| S1-3 | 점별 I–V, 참조 대 DEVSIM | 8.3e-15 | 1% |
| S1-4 | 키르히호프: anode + cathode 전류 | 2.1e-16 | 1e-3 |
| S1-5 | 열평형 전류가 사실상 0 | 4.5e-25 A/cm² | 9.6e-12 A/cm² |
| S1-6 | 촘촘한 참조 메쉬 대 DEVSIM | 9.8e-4 | 1% |
| S1-7 | 짧은 다이오드 해석식, 0.45–0.65 V | 2.4e-2 | 5% |
| S1-8 | 같은 노드에서 전위·전류 | 8.3e-15 | 1e-6 |

참조 솔버는 DEVSIM과도, opentcad의 다른 코드와도 코드를 나누지 않습니다. 그래서 1e-14 수준의 일치는 식, 경계 조건, 전류 추출이 맞다는 실제 근거입니다. 유도는 `src/opentcad/refsolver/derivation.md`에 있습니다.

## 3. 따라 하기: MOSFET Id–Vg와 리포트

3단계 기준 소자는 2D n-MOSFET입니다: p형 Si 1e17 cm⁻³, n+ source·drain 1e20 cm⁻³, SiO2 10 nm, L = 2 µm.

```bash
uv run sim check examples/mosfet2d.yaml
```

```text
mosfet-2d: 구조 검사 통과
차원: 2D
...
소자: mosfet n채널, gate gate, source source, drain drain, body body
  L = 2 um, t_ox = 10 nm, W = 1 cm
메쉬 x: 선 10개, 노드 181개, 최소 간격 9.226 nm, 최대 이웃비 1.157
메쉬 y: 선 7개, 노드 95개, 최소 간격 0.1 nm, 최대 이웃비 1.122
...
스윕:
  idvg: 전극 gate, 0 V -> 2.5 V, 구간 0.6 V(step 0.01 V), 0.9 V(step 0.005 V), 2.5 V(step 0.01 V), 고정 drain 0.05 V, 282점
```

요약에는 구조에서 구한 소자 기하(L, t_ox, W), 축별 메쉬(노드 수, 최소 간격 — Si/SiO2 계면의 0.1 nm — 최대 이웃 간격비), 요청 점 282개(열평형, drain 50 mV까지 올리기, 문턱 근처 5 mV 간격의 게이트 스윕)가 보입니다.

```bash
uv run sim run examples/mosfet2d.yaml         # 약 14분
```

```text
mosfet-2d: 실행 ok -> runs\mosfet-2d
스윕 idvg: ok, 282/282점
S3-1  통과  값 7.132e-04  허용 5.000e-02 상대  SS(Pao–Sah 기준)
S3-2  통과  값 4.153e-02  허용 1.000e-01 상대  g_m 이동도
S3-3  통과  값 2.492e-25  허용 5.000e-10 A/cm  열평형 전류
S3-4  통과  값 1.486e-16  허용 1.000e-03 상대  키르히호프 전류 합
S3-5  해당 없음  값 -  허용 1.000e+00 허용 대비  메쉬 수렴(간격 반)  (`--mesh-check`로 돌리지 않음)
S3-6  통과  값 6.246e-03  허용 2.000e-02 V  V_th(보조)
S3-7  통과  값 1.879e-01  허용 1.000e+00 허용 대비  SS_ref 재현
리포트: runs\mosfet-2d\report.html
```

**카드가 말하는 것.** 저장소는 이 소자 그대로의 기준값을 독립 장채널 1D Pao–Sah 계산(`src/opentcad/paosah/`)으로 구합니다: SS_ref = 79.76 mV/dec. 시뮬레이션 SS는 79.82 mV/dec로 상대 차 7.1e-4입니다(S3-1, 한도 5%). 교과서 어림 ln10·(kT/q)·(1 + C_dep/C_ox) = 76.4 mV/dec도 함께 적습니다. V_th + 1 V에서 g_m으로 되찾은 이동도는 입력 400에 대해 383.4 cm²/(V·s)입니다(S3-2: 4.2%, 한도 10%, Pao–Sah 기준 자체가 비 0.954를 예측합니다). S3-6은 V_th를 Pao–Sah V_th와 비교합니다(6.2 mV, 경고 등급 카드). 메쉬 수렴 S3-5는 모든 메쉬 간격을 반으로 줄인 두 번째 실행이 필요합니다. `--mesh-check`를 붙이면 둘을 나란히 돌립니다(이 소자는 한 시간쯤, 이 가이드에서는 돌리지 않았습니다).

**extract.json**에는 값과 그 값을 낸 점이 함께 들어 있습니다.

```json
"sweeps": {"idvg": {"v_d": 0.05,
  "vth": {"value": 0.9399420505503269, ...},
  "ss": {"value": 79.82155752977813, "n_points": 32, ...},
  "mu_ext": {"value": 383.386248929345, "gm": 0.03308144095449086, "point": 225, "vg": 1.94},
  "vth_max_gm": {"value": 1.0151269259073694}}}
```

V_th는 정전류 문턱입니다: I_d = I_crit = 1e-7 A × W/L(2D 전류는 폭 1 cm당이므로 여기서는 5e-4 A/cm)인 V_g를 log I_d로 보간합니다. `vth_max_gm`(최대 g_m 외삽)은 참고용입니다.

**report.html**의 절은 위에서부터 다음과 같습니다.

| 제목 | 내용 |
|---|---|
| 검증 카드 | 카드마다 값, 허용치, 단위, 해당 없음·실패의 까닭 |
| 추출값 | V_th, SS, g_m 이동도, 최대 g_m V_th, I_crit, 잡음 바닥 |
| 그림 | SS 구간 점을 채우고 I_crit(파선), V_th(세로선), 잡음 바닥(점선)을 표시한 로그 I_d–V_g, 이동도 점 k*를 표시한 선형 I_d–V_g, g_m–V_g, 열평형과 k*(≈ V_th + 1 V, 반전층이 보임)의 전위·log10 전자 농도 맵, 점별 Newton 반복 수와 마지막 상대 오차 |
| 스윕 상태 | 스윕마다 수렴 점/요청 점과 실패 까닭 |
| 파라미터 | 실제로 쓴 재료 파라미터와 덮어쓴 값 |
| 실행 환경 | 버전, 정밀도, 스레드 설정, 벽시계 |

**Python으로 그리기.** README 맨 위 그림은 실행 폴더에서 이렇게 읽어 그렸습니다.

```python
from opentcad.results import load_run

run = load_run("runs/mosfet-2d")
iv = run.sweeps["idvg"].columns           # V_gate, V_drain, ..., I_drain, In_drain, Ip_drain, ...
print(run.meta["status"], len(iv["V_gate"]), iv["I_drain"][-1])
# ok 282 0.048922007654195604
```

`run.fields("idvg", k)`는 점 `k`에 저장한 노드·edge 필드(`fields/idvg/0000.npz` 등)를 읽고, `run.solver_log()`는 모든 Newton 시도를 배열로 돌려줍니다.

## 4. 따라 하기: L 스윕 배치(단채널 효과)

`examples/shortchannel/batch.yaml`은 3단계 소자를 L = 2, 1, 0.5, 0.35, 0.25 µm로 바꾼 다섯 파일을 적습니다. 구조 파일마다 solve 항목이 둘(V_d = 50 mV, V_d = 1.5 V)이라 자식은 열 개입니다.

```bash
uv run sim check examples/shortchannel/batch.yaml
uv run sim batch examples/shortchannel/batch.yaml
```

```text
shortchannel-L: 배치 ok -> runs\shortchannel-L
  mosfet-2d-L2p00.idvg: ok, 282/282점
  mosfet-2d-L2p00.idvg-sat: ok, 282/282점
  ...
  mosfet-2d-L0p25.idvg-sat: ok, 282/282점
S4-1  통과  값 2.640e+01  허용 2.000e+00 mV(최소 감소)  V_th roll-off
S4-2  통과  값 1.578e+01  허용 2.000e+00 mV/V(최소 증가)  DIBL
S4-3  해당 없음  값 -  허용 1.000e+00 허용 대비  메쉬(가장 짧은 L, 간격 반)  (--mesh-check 없이 돌린 배치(mesh-half 하위 실행이 없다))
배치 리포트: runs\shortchannel-L\report.html
벽시계 2689.2 s, jobs 4, threads 3
```

다른 시뮬레이션이 기계를 함께 쓰는 동안 45분 걸렸습니다. 배치가 코어 예산과 메모리 어림으로 동시 4개, 자식마다 스레드 3을 골랐습니다. `--jobs`와 `--threads`로 바꿀 수 있고, 결과 파일은 달라지지 않습니다.

`runs/shortchannel-L/batch-extract.json`에는 L마다 표가 있습니다(이 실행의 값).

| L (µm) | V_th, V_d = 50 mV (V) | 2 µm 대비 ΔV_th (mV) | DIBL (mV/V) | V_g = V_d = 1.5 V의 Ion (A/cm) |
|---|---|---|---|---|
| 2.0 | 0.9399 | 0 | 8.2 | 0.080 |
| 1.0 | 0.9328 | −7.1 | 9.9 | 0.180 |
| 0.5 | 0.9136 | −26.4 | 16.7 | 0.460 |
| 0.35 | 0.8872 | −52.8 | 32.5 | 0.830 |
| 0.25 | 0.8338 | −106.2 | 71.2 | 1.610 |

S4-1은 0.5 µm 아래에서 한 단계마다 V_th가 2 mV보다 크게 줄고 1 µm에서 |ΔV_th| ≤ 10 mV이기를, S4-2는 한 단계마다 DIBL이 2 mV/V보다 크게 늘고 2 µm에서 10 mV/V 이하이기를 요구합니다. 카드 세부에는 비교용 Liu 단채널 모형 값도 들어 있습니다(판정하지 않음). Ioff가 잡음 바닥의 1000배보다 작으면 경계값으로 적습니다. L = 2 µm, 50 mV 자식은 3절의 단일 실행과 바이트까지 같습니다(두 쪽 모두 V_th 0.9399420505503269 V).

S4-3(가장 짧은 소자의 메쉬 수렴)은 `--mesh-check`가 필요하고, 가장 짧은 L에 간격 반 자식을 더합니다(한 시간 넘게 걸려 여기서는 돌리지 않았습니다).

## 5. 따라 하기: 3D NAND 셀의 갇힌 전하

수직 NAND 셀은 고리 모양이고 게이트가 채널을 두릅니다. opentcad는 이것을 2D 축대칭 문제(`coordinates: cylindrical`)로 풉니다. 저장 전하는 Si3N4 층의 고정 부피 전하입니다.

```bash
uv run sim run examples/multicell/cell-short-q0.yaml           # 약 80초
uv run sim batch examples/multicell/trap-short.yaml --jobs 2    # 약 2.5분
```

단일 셀에서는 장채널 해석식 카드가 까닭(`P7`: 평면 벌크 트랜지스터가 아님, 원통 좌표, 수직 게이트 셀)과 함께 *해당 없음*이고, S3-3, S3-4, SM1-2는 판정합니다. SM1-2는 원통 기하를 봅니다: 영역 부피 = 회전체 부피, 전극 넓이 = 회전면 넓이, 상자마다 전하 = 그 적분. 여기서 2.2e-16입니다(한도 1e-12).

배치는 전하 없는 셀과 질화막 전하 두 수준을 돌려 V_th 쌍을 비교합니다. `runs/trap-short/batch-extract.json`의 값:

| 전하 (cm⁻³) | V_th (V) | ΔV_th (V) | 원통 해석식 ΔV_th (V) | 비 |
|---|---|---|---|---|
| 0 | −0.3212 | — | — | — |
| −1e19 | 1.8142 | 2.1354 | 2.2506 | 0.949 |
| −2e19 | 3.9510 | 4.2723 | 4.5012 | 0.949 |

해석식(`src/opentcad/physics/fixed_charge.md`)은 긴 게이트(L ≥ 10 × 게이트 스택 두께)를 전제합니다. 이 셀은 19 nm 스택에 게이트 30 nm라 5% 카드 SM1-1은 해당 없음이고 비는 진단으로 보입니다. 긴 게이트 셀(`examples/multicell/trap-long.yaml`, WL 0.5 µm)에서는 같은 비교가 약 2e-4 안에서 맞습니다.

## 6. 따라 하기: 셀 읽기

게이트를 스윕하고 보간하는 대신, *읽기*는 drain 전류가 I_crit에 닿는 게이트 전압을 바로 풉니다. `examples/multicell/string1-s30-read-p.yaml`은 프로그램된 셀(−1e19 cm⁻³) 하나인 WL 1개 스트링입니다.

```yaml
solve:
- name: read
  bias: {wl0: 6 V, drain: 0.05 V}
  read:
    cells: [wl0]
    start: [1.66 V]
```

```bash
uv run sim run examples/multicell/string1-s30-read-p.yaml      # 약 30초
```

```text
읽기 read: ok, 셀 1/1(평가 4점)
```

평가 4번으로 목표에 닿았습니다. 실행은 적은 셀마다 새 소자를 만들어 시작 전압에서 다시 시작하고, 목표를 구간으로 잡은 뒤 secant로 좁힙니다. 결과는 `extract.json`의 `reads`에 있습니다. 셀마다 다시 시작하므로 읽는 차례에 결과가 달라지지 않고(SM3-1b 차이 0 V), 전체 게이트 스윕과 9.2 µV 안에서 맞습니다(SM3-1a). `at: [V1, V2, ...]`을 더하면 목표를 찾은 뒤 그 읽기 전압들에서 drain 전류도 남깁니다. WL이 여럿인 읽기 구조와 패턴 배치는 `examples/multicell/make_strings.py`가 만듭니다.

## 7. 따라 하기: `sim tool`로 WL 간격 간섭 평가

도구 인터페이스는 스트링 생성기, 셀 읽기, 배치 실행을 JSON 도구 셋 뒤에 감춥니다. 설계 변수를 넣으면 JSON 한 줄을 받습니다.

```bash
uv run sim tool describe --json '{}'
```

템플릿(층 반지름, WL 길이 30 nm, 통과 바이어스 6 V, drain 바이어스 50 mV), 입력 범위(`spacing_nm` 20–240, 0.5 간격, `n_wl` 3–8), 상태 표, WL 수·간격마다 노드 수와 메모리·시간 어림(예: WL 3개 30 nm는 60,941노드, 2.37 GiB, `evaluate_interference` 약 152초)을 돌려줍니다.

WL 3개 스트링의 가운데 셀에 대한 프로그램된 이웃의 간섭을 여러 간격에서 잽니다(넷을 동시에 돌려 호출마다 2.5–3.5분).

```bash
echo '{"spacing_nm": 20, "n_wl": 3, "cell": 1, "pattern": "330"}' | uv run sim tool evaluate_interference --json -
echo '{"spacing_nm": 30, "n_wl": 3, "cell": 1, "pattern": "330"}' | uv run sim tool evaluate_interference --json -
echo '{"spacing_nm": 60, "n_wl": 3, "cell": 1, "pattern": "330"}' | uv run sim tool evaluate_interference --json -
echo '{"spacing_nm": 120, "n_wl": 3, "cell": 1, "pattern": "330"}' | uv run sim tool evaluate_interference --json -
echo '{"spacing_nm": 240, "n_wl": 3, "cell": 1, "pattern": "330"}' | uv run sim tool evaluate_interference --json -
```

| 간격 (nm) | 패턴 330의 V_th (V) | 기준 030의 V_th (V) | ΔV_th (mV) |
|---|---|---|---|
| 20 | 1.46395 | 1.43133 | 32.63 |
| 30 | 1.65887 | 1.64347 | 15.40 |
| 60 | 1.82573 | 1.82355 | 2.18 |
| 120 | 1.84759 | 1.84708 | 0.516 |
| 240 | 1.84860 | 1.84811 | 0.495 |

ΔV_th는 60 nm 근처까지 빠르게 줄고(정전기 결합, 감쇠 길이 약 14 nm) 0.5 mV 근처에서 평평해집니다. M2 분석은 이 바닥을 직렬 저항 몫으로 봅니다. M2 판정 값(32.63, 15.40, 2.18, 0.515, 0.493 mV)과 맞습니다.

**봉투 읽기.** `result`에 값(V)이, `units`에 키마다 단위가 있습니다. `artifacts.run_dir`은 `runs/_tools/` 아래 배치 폴더를 가리키고, 그 안에 보통의 실행 폴더와 리포트가 있습니다. `warnings`에는 `memory_estimate`가, `errors`에는 `field`, `code`, 한국어 `reason`을 갖는 입력 문제가 들어갑니다. `failure`는 읽기가 실패한 까닭입니다. 종료 코드는 `status`를 따릅니다.

**캐시.** 같은 입력으로 다시 부르면 1초쯤에 같은 바이트를 돌려주고 stderr에 `sim tool: cache hit <key>`를 씁니다. 키는 정규화한 입력과 만든 구조 원문을 덮으므로, 구조를 바꾸는 코드 변경은 캐시를 무효로 만듭니다. 모두 지우려면 `runs/_tools/`를 지웁니다.

**메모리 경고.** 다른 작업이 함께 돌면 배치가 stderr에 `경고: jobs=2의 메모리 어림 11.11 GiB가 예산 10.83 GiB를 넘는다` 같은 줄을 쓸 수 있습니다. 경고일 뿐 호출은 그대로 돕니다. 작은 기계에서는 `--jobs 1`이 안전합니다.

**모든 셀과 읽기 전류.** `evaluate_pattern`은 모든 셀을 읽고, 주어진 읽기 전압에서 drain 전류도 잽니다.

```bash
echo '{"spacing_nm": 30, "n_wl": 3, "pattern": "303", "v_read": [1.0, 2.5]}' | uv run sim tool evaluate_pattern --json -
```

```json
"result": {"pattern": "303", "cells": ["wl0", "wl1", "wl2"],
           "vth": [1.748564029823573, -0.46533378485926435, 1.744994952115773],
           "v_read": [1.0, 2.5],
           "i_read": [[6.16e-09, 7.14e-06], [1.49e-05, 2.31e-05], [6.31e-09, 7.08e-06]]}
```

(전류는 여기서 줄여 적었고, 도구는 전체 자릿수를 냅니다.) 약 8.5분 걸렸습니다. 프로그램된 양 끝 셀은 약 1.75 V, 지운 가운데 셀은 −0.47 V로 읽히고, 1.0 V 읽기에서 지운 셀이 프로그램된 셀보다 약 2400배 많이 흐릅니다.

**Python이나 에이전트에서.** 같은 호출은 `tools.evaluate_interference(...)`, `tools.evaluate_pattern(...)`, `tools.call(name, payload)`이고 봉투를 dict로 돌려줍니다(README 참조). 평가가 자식 프로세스를 spawn하므로 `if __name__ == "__main__":` 안에서 부릅니다. LLM 함수 호출에는 `sim tool --list` 항목마다의 `input_schema`를 그대로 씁니다. `examples/agent/scripted_agent.py`는 `sim tool`만으로 만든 결정적 에이전트 전체 예입니다.

## 8. 따라 하기: 전하 트랩 셀 프로그램·소거

`examples/multicell/fn-cell-short.yaml`은 현실 크기 셀(WL 30 nm)에 동작 시퀀스를 겁니다.

```yaml
solve:
- name: pe
  bias: {drain: 0.05 V}           # 읽기에 쓴다
  sequence:
    cell: wl0
    start: -0.59 V                # 첫 읽기의 시작 전압
    ops:
    - op: read
    - op: program
      gate: 18 V
      t: 1e-4 s                   # decade마다 V_th를 읽는다(program·erase 기본)
    - op: read
    - op: retain
      gate: 0 V
      t: 3.15e8 s                 # 약 10년
      checkpoints: none
    - op: read
    - op: erase
      gate: -16 V
      t: 1e-3 s
    - op: read
    tunneling: {barrier: 3.1 eV, mass: 0.42}
    dvth_max: 50 mV               # 시간 걸음 하나에서 허용하는 V_th 변화 상한
```

```bash
uv run sim run examples/multicell/fn-cell-short.yaml           # 약 11분
```

```text
시퀀스 pe: ok, op 7개, 읽기 15/15(평가 66점)
...
SM5-1  해당 없음 ... (Q1 긴 게이트: L 3e-06 cm < 10 × 1.9e-06 cm)
SM5-2a  통과  값 4.128e-16  허용 1.000e-09 상대  전하 항등식(적분 대 상태)
SM5-2b  통과  값 2.244e-03  허용 1.000e-02 상대  사다리꼴 대 상태
SM5-3  해당 없음 ... (Q1 긴 게이트: ...)
```

**돌아가는 방식.** 프로그램과 소거 동안 전자는 터널 산화막을 지나 이동하고, 그 전류 밀도는 트랩층 칸마다 음극 전계에서 계산한 국소 Fowler–Nordheim 식 J = A·E²·exp(−B/E)입니다. 전하는 칸마다 쌓입니다. 시간 걸음마다 정전기 풀이만 두 번 합니다(준정적 Heun 예측·교정). 걸음 크기는 decade 시간 격자를 따르고, 걸음 하나에서 V_th가 `dvth_max`보다 많이 움직이지 않게 제한합니다. 체크포인트마다 쌓인 전하로 새 소자를 만들어 6절과 같은 규칙으로 셀 V_th를 읽습니다. 모델과 유도는 `src/opentcad/physics/fn_tunneling.md`에 있습니다.

이 실행의 체크포인트 V_th(`extract.json` → `sequences.pe.checkpoints`, README의 그림이 이것을 그립니다):

| 단계 | op 안 시각 | V_th (V) |
|---|---|---|
| 처음 읽기 | — | −0.290 |
| program +18 V | 1e-9 s … 1e-5 s | −0.288, −0.272, −0.129, 0.615, 1.983 |
| program 뒤 읽기(1e-4 s) | — | 3.345 |
| retain 0 V, 3.15e8 s 뒤 읽기 | — | 3.345 |
| erase −16 V | 1e-9 s … 1e-4 s | 3.344, 3.341, 3.312, 3.074, 2.150, 0.837 |
| erase 뒤 읽기(1e-3 s) | — | −0.391 |

`window.program` = +3.63 V, `window.erase` = −3.74 V입니다. 유지 손실은 0입니다. 0 V의 국소 FN 전류가 약 1e-58 A로 double 정밀도가 쌓을 수 있는 크기보다 작기 때문이라, 이것은 유지 예측이 아니라 하한입니다. 소거는 처음 V_th보다 아래에서 끝납니다(과소거). 정공 터널링과 트랩 점유를 모델링하지 않으므로 소거는 진단입니다.

**파일.** `pe.seq.csv`는 시간 걸음마다 한 행(시각, Δt, 게이트 전압, 저장 전하, 터널링 전류, 음극 전계, 반복 수), `pe.ckpt/<index>.npz`는 체크포인트마다 트랩층 칸별 전하, `pe.iv.csv`는 읽기 평가점입니다.

**카드.** SM5-2a는 적분한 전하가 소자에 넣은 전하와 같은지(여기서 4e-16), SM5-2b는 Heun 적분을 사다리꼴 규칙과 비교합니다(2.2e-3). SM5-1(FN 기울기)과 SM5-3(1D 원통 FN 해석식)은 긴 게이트 전제가 필요해 `examples/multicell/fn-cell-long.yaml`(WL 0.5 µm)에 해당하며, 거기서 프로그램 결과가 해석 모델과 0.86% 안에서 맞습니다.

## 구조 파일 참조

구조 파일은 아래 최상위 키를 갖는 YAML 맵입니다. 모르는 키는 거부합니다.

| 키 | 필수 | 뜻 |
|---|---|---|
| `name` | 예 | 실행 이름(`[A-Za-z0-9._-]`), 출력 폴더 이름이기도 함 |
| `dimension` | 예 | 1, 2, 3 |
| `temperature` | 아니오 | 기본 `300 K` |
| `coordinates` | 아니오 | `cartesian`(기본) 또는 `cylindrical`(2D만: x = r, y = z) |
| `device` | MOSFET | `kind`(`diode`, `mosfet`), `channel`(`n`, `p`), `gate`·`source`·`drain`·`body`의 전극 이름 |
| `z` | 3D 늘이기 | `{width, layers}` 또는 `{width, spacing}` |
| `mesh` | 예 | `x`, `y`, `z`: `{at, spacing}` 목록, `mesher`: `devsim`(1D·2D 기본) 또는 `gmsh`(3D 기본) |
| `regions` | 예 | `{name, material, x, y[, z]}` 또는 3D 상자 모드의 `{name, material, boxes: [{x, y, z}, ...]}`, 재료 `Si`, `SiO2`, `Si3N4` |
| `doping` | 아니오 | `{region, species: donor\|acceptor, profile: uniform, conc, x[, y, z]}`, 겹치면 더한다 |
| `charges` | 아니오 | 절연체 고정 전하(2D): `{region, x, y, conc}`, 부호 있는 cm⁻³ |
| `contacts` | 예 | `{name, type: ohmic\|oxide, x[, y, z]}`(한 축은 값, 나머지는 구간) 또는 3D 상자 모드의 `{name, type, faces: [...]}` |
| `physics` | 예 | `models`: 카탈로그 이름 목록, `params`: `{재료: {이름: 단위 붙은 값}}` 덮어쓰기 |
| `solve` | 예 | solve 항목 목록(아래) |
| `solver` | 아니오 | `max_iterations`(30), `relative_error`(1e-12), `absolute_error`(1e10), `potential_absolute_error`(1.0), `min_step`(1e-4 V), `max_retries`(8) |

**물리 파라미터.** `Si`는 DEVSIM `simple_physics` 상수와 확장 모델 파라미터(예: `eps_r`, `n_i`, `mu_n`, `mu_p`, `taun`, `taup`, Klaassen·Philips 계수, `vsat_e`)를, `SiO2`와 `Si3N4`는 `eps_r`을 갖습니다. 켠 모델의 파라미터만 씁니다. 출처는 `src/opentcad/physics/params.py`와 모델 노트에 있습니다.

**모델 규칙.** 일부 조합은 까닭과 함께 거부합니다: 요소 연속과 edge 전용 모델(밴드갭 축소, Fermi–Dirac, 충돌 이온화, density gradient), density gradient와 Fermi–Dirac·밴드갭 축소, Philips 속도 포화 Jacobian 두 가지를 함께, 도핑 없는 반도체의 밴드갭 축소, 원통 좌표에서 기본 넷 밖의 모델. 전체 목록은 `docs/ARCH.md`에 있습니다.

**solve 항목.**

| 종류 | 키 |
|---|---|
| `sweep` | `contact`, `from`, 그리고 `to` + `step`(크기, 방향은 `from`에서 `to` 쪽) 또는 `segments: [{to, step}, ...]`. 선택: `bias`(다른 전극의 고정 전압, 열평형 뒤 올림)와 `extract_vth_ss`(기본 true) |
| `read` | `cells`(읽을 게이트 전극), `start`(셀마다 시작 전압 하나), 선택 `at`(엄격히 오름차순인 읽기 전압). `bias`가 drain과 통과 WL 전압을 정한다 |
| `sequence` | `cell`, `start`, `ops`(각 `{op: read\|program\|erase\|retain, gate, t, checkpoints: decade\|none}`), 선택 `tunneling: {barrier, mass}`(3.1 eV, 0.42)과 `dvth_max`(50 mV). solve 항목이 이것 하나뿐이어야 하고 배치 자식이 될 수 없다 |

**배치 목록.** `batch_version: 1`, `name`, `children`(목록 파일 기준 구조 파일 경로)과 선택 판정 블록:

| 블록 | 쓰임 | 예 |
|---|---|---|
| (없음) | 한 MOSFET 계열의 L 스윕 추출과 카드 S4-1…S4-3 | `examples/shortchannel/batch.yaml` |
| `compare`, `reference`, `diagnostic` | 모델 켬·끔 쌍(S4-4, S4-5) | `examples/models/compare.yaml` |
| `width_compare` | 3D 대 2D × 폭(S5-1…S5-4) | `examples/mosfet3d/compare.yaml` |
| `nano` | GAA·FinFET 판정(S6-1…S6-4) | `examples/nanosheet/short.yaml` |
| `trap` | 갇힌 전하 ΔV_th 쌍(SM1-1, SM1-3) | `examples/multicell/trap-short.yaml` |
| `interference` | 스트링 간섭 쌍, 단일 셀, 거울·대칭 패턴(SM2-*) | `examples/multicell/string-spacing.yaml` |
| `pattern` | 패턴에 걸친 셀별 V_th 분포와 마진(SM3-2) | `examples/multicell/string-patterns.yaml` |
| `read_check` | 읽기 대 스윕, 읽는 차례 검사(SM3-1a, SM3-1b) | `examples/multicell/string-read-check.yaml` |

자식 레이블은 `<구조 이름>.<solve 이름>`이고, 판정 블록은 이 레이블로 자식을 가리킵니다.

## 10. 문제 해결

| 증상 | 할 일 |
|---|---|
| `sim check`가 메쉬 밖 끝점이나 아주 작은 "조각" 간격을 알림 | 그 좌표에 메쉬 선을 더하거나, 선 사이 간격이 요청 간격보다 훨씬 작아지지 않게 선을 옮긴다 |
| 종료 코드 3, `스윕 ...: failed`와 까닭 | `solver_log.csv`(시도마다 한 행과 방정식별 오차)와 리포트의 그림 절을 연다. 실패한 바이어스 근처의 `step`·`segments`를 줄이거나 `solver.max_retries`를 늘리면 대개 된다. 몸체가 떠 있는 셀은 게이트 스윕을 예상 V_th − 0.3 V 근처에서 시작한다 |
| 종료 코드 4, 카드에 `실패` | `verify.json`이나 리포트에서 카드의 `details`를 읽는다. 값, 허용치, 쓴 점이 있다 |
| 기대한 카드가 `해당 없음` | 까닭에 어긴 전제가 적혀 있다(예: P1 장채널, P7 평면 벌크 소자, Q1 긴 게이트) |
| 종료 코드 1과 "이전 실행 결과가 아닌 파일이 있어 덮어쓰지 않는다" | 출력 폴더에 opentcad 실행이 아닌 파일이 있다. 다른 `--out`을 고른다 |
| `opentcad.tools`를 부르는 Python 스크립트가 자기 자신을 다시 실행함 | 호출을 `if __name__ == "__main__":` 안에 둔다(자식 프로세스를 spawn한다) |
| `import devsim` 실패 | `uv sync`를 다시 돌린다. Linux면 `mkl` 휠이 설치됐는지 본다. DEVSIM은 실행 중에 BLAS/LAPACK이 필요하다 |
| Linux에서 공유 라이브러리가 없어 `import gmsh` 실패 | `libglu1-mesa libxrender1 libxcursor1 libxft2 libxinerama1`(Debian/Ubuntu)을 설치한다 |
| 배치에서 메모리 부족 | `--jobs`를 낮춘다. 멀티셀 자식은 하나에 약 2–3.5 GiB가 필요하다 |
