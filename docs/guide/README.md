# opentcad user guide

**English** | [한국어](README.ko.md)

This guide walks through opentcad with commands that were run exactly as shown, and explains how to read what they produce. Start with the [README](../../README.md) for installation and an overview. Times are from a 12-core / 24-thread Windows 11 desktop; your machine may differ.

Contents:

1. [Before you start](#1-before-you-start)
2. [Walkthrough: a 1D diode checked against an independent solver](#2-walkthrough-a-1d-diode-checked-against-an-independent-solver)
3. [Walkthrough: MOSFET Id–Vg and its report](#3-walkthrough-mosfet-idvg-and-its-report)
4. [Walkthrough: an L sweep batch (short-channel effects)](#4-walkthrough-an-l-sweep-batch-short-channel-effects)
5. [Walkthrough: trapped charge in a 3D NAND cell](#5-walkthrough-trapped-charge-in-a-3d-nand-cell)
6. [Walkthrough: reading a cell](#6-walkthrough-reading-a-cell)
7. [Walkthrough: WL spacing interference with `sim tool`](#7-walkthrough-wl-spacing-interference-with-sim-tool)
8. [Walkthrough: program and erase a charge-trap cell](#8-walkthrough-program-and-erase-a-charge-trap-cell)
9. [Structure file reference](#structure-file-reference)
10. [Troubleshooting](#10-troubleshooting)

---

## 1. Before you start

```bash
uv sync
uv run sim --version          # opentcad 0.0.1
```

- Every command writes to `runs/<name>/` by default. `runs/` is ignored by git. Pass `--out <folder>` to write elsewhere. Rerunning the same structure replaces its previous run folder; a folder that holds anything other than an earlier run is never overwritten (exit code 1).
- The command-line output is Korean. The README has a [glossary](../../README.md#reading-korean-cli-output); the most common words are `통과` pass, `실패` fail, `해당 없음` not applicable, `경고` warning, `점` points.
- Always run `sim check` first on a new or edited structure. It is instant, needs no DEVSIM, and catches most mistakes (end points off the mesh, contacts outside the device, unknown models or parameters).

## 2. Walkthrough: a 1D diode checked against an independent solver

```bash
uv run sim check examples/diode1d.yaml
uv run sim run examples/diode1d.yaml          # about 15 s
```

`sim check` prints the regions, doping, contacts and the two sweeps (`forward: 0 V -> 0.8 V, 17 points`, `reverse: 0 V -> -2 V, 21 points`) and the overridden parameters (`Si.taun = 1e-07 s, Si.taup = 1e-07 s`).

`sim run` then:

1. solves the diode with DEVSIM in extended precision (equilibrium, then each sweep from equilibrium);
2. solves the same diode with the NumPy/SciPy reference solver on the same nodes (`ref/`) and on a mesh halved twice (`ref-fine/`, 1025 nodes);
3. checks cards S1-1 to S1-8 and writes `report.html`.

| Card | What it checks | Value in this run | Limit |
|---|---|---|---|
| S1-1 | equilibrium potential, reference vs DEVSIM | 1.3e-16 | 1% |
| S1-2 | built-in potential vs the contact formula | 1.1e-16 V | 1e-6 V |
| S1-3 | I–V point by point, reference vs DEVSIM | 8.3e-15 | 1% |
| S1-4 | Kirchhoff: anode + cathode current | 2.1e-16 | 1e-3 |
| S1-5 | equilibrium current effectively zero | 4.5e-25 A/cm² | 9.6e-12 A/cm² |
| S1-6 | refined reference mesh vs DEVSIM | 9.8e-4 | 1% |
| S1-7 | short-diode analytic formula, 0.45–0.65 V | 2.4e-2 | 5% |
| S1-8 | same nodes, potential and current | 8.3e-15 | 1e-6 |

The reference solver shares no code with DEVSIM or with the rest of opentcad, so agreement to ~1e-14 is real evidence that the equations, boundary conditions and current extraction are right. Its derivation is `src/opentcad/refsolver/derivation.md`.

## 3. Walkthrough: MOSFET Id–Vg and its report

The stage 3 reference device is a 2D n-MOSFET: p-type Si 1e17 cm⁻³, n+ source/drain 1e20 cm⁻³, 10 nm SiO2, L = 2 µm.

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

The summary shows the derived device geometry (L, t_ox, W), the mesh per axis (nodes, minimum spacing — 0.1 nm at the Si/SiO2 interface — and the largest neighbour-spacing ratio) and the 282 requested points (equilibrium, the drain ramp to 50 mV, then the gate sweep with 5 mV steps near threshold).

```bash
uv run sim run examples/mosfet2d.yaml         # about 14 min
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

**What the cards say.** The repository computes a reference for this exact device with an independent long-channel 1D Pao–Sah solver (`src/opentcad/paosah/`): SS_ref = 79.76 mV/dec. The simulated SS is 79.82 mV/dec, a relative difference of 7.1e-4 (S3-1, limit 5%). The textbook estimate ln10·(kT/q)·(1 + C_dep/C_ox) = 76.4 mV/dec is reported alongside. The mobility recovered from g_m at V_th + 1 V is 383.4 cm²/(V·s) against the input 400 (S3-2: 4.2%, limit 10%; the Pao–Sah reference itself predicts a ratio of 0.954). S3-6 compares V_th with the Pao–Sah V_th (6.2 mV, a warning-level card). S3-5, mesh convergence, needs a second run with every mesh spacing halved; add `--mesh-check` to run both side by side (about an hour for this device; not run in this guide).

**extract.json** holds the numbers with the points they came from:

```json
"sweeps": {"idvg": {"v_d": 0.05,
  "vth": {"value": 0.9399420505503269, ...},
  "ss": {"value": 79.82155752977813, "n_points": 32, ...},
  "mu_ext": {"value": 383.386248929345, "gm": 0.03308144095449086, "point": 225, "vg": 1.94},
  "vth_max_gm": {"value": 1.0151269259073694}}}
```

V_th is the constant-current threshold: I_d = I_crit = 1e-7 A × W/L (here 5e-4 A/cm, since 2D currents are per cm of width), interpolated on log I_d. `vth_max_gm` (maximum-g_m extrapolation) is for reference only.

**report.html** has these sections, top to bottom (headings are in Korean):

| Heading | Content |
|---|---|
| 검증 카드 (cards) | every card with value, limit, unit and the reason for not-applicable or failed cards |
| 추출값 (extracted values) | V_th, SS, g_m mobility, maximum-g_m V_th, I_crit, noise floor |
| 그림 (figures) | log-scale I_d–V_g with the SS fitting points filled, I_crit dashed, V_th as a vertical line and the noise floor dotted; linear I_d–V_g with the mobility point k* marked; g_m–V_g; potential and log10 electron-density maps at equilibrium and at k* (≈ V_th + 1 V, where the inversion layer is visible); Newton iterations and final relative error per point |
| 스윕 상태 (sweep status) | converged/requested points and any failure reason per sweep |
| 파라미터 (parameters) | material parameters actually used, with overrides |
| 실행 환경 (environment) | versions, precision, thread settings, wall time |

**Plotting from Python.** The figure at the top of the README was drawn from the run folder like this:

```python
from opentcad.results import load_run

run = load_run("runs/mosfet-2d")
iv = run.sweeps["idvg"].columns           # V_gate, V_drain, ..., I_drain, In_drain, Ip_drain, ...
print(run.meta["status"], len(iv["V_gate"]), iv["I_drain"][-1])
# ok 282 0.048922007654195604
```

`run.fields("idvg", k)` loads the node and edge fields stored for point `k` (`fields/idvg/0000.npz`, ...), and `run.solver_log()` returns every Newton attempt as arrays.

## 4. Walkthrough: an L sweep batch (short-channel effects)

`examples/shortchannel/batch.yaml` lists five copies of the stage 3 device with L = 2, 1, 0.5, 0.35 and 0.25 µm. Each structure file has two solve entries (V_d = 50 mV and V_d = 1.5 V), so the batch has ten children.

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

This run took 45 minutes while other simulations shared the machine; the batch chose 4 parallel jobs and 3 threads each from the core budget and its memory estimate. `--jobs` and `--threads` override the choice; the result files do not change.

`runs/shortchannel-L/batch-extract.json` has a table per L (values from this run):

| L (µm) | V_th, V_d = 50 mV (V) | ΔV_th vs 2 µm (mV) | DIBL (mV/V) | Ion at V_g = V_d = 1.5 V (A/cm) |
|---|---|---|---|---|
| 2.0 | 0.9399 | 0 | 8.2 | 0.080 |
| 1.0 | 0.9328 | −7.1 | 9.9 | 0.180 |
| 0.5 | 0.9136 | −26.4 | 16.7 | 0.460 |
| 0.35 | 0.8872 | −52.8 | 32.5 | 0.830 |
| 0.25 | 0.8338 | −106.2 | 71.2 | 1.610 |

S4-1 requires V_th to drop by more than 2 mV at each step below 0.5 µm and |ΔV_th| ≤ 10 mV at 1 µm; S4-2 requires DIBL to grow by more than 2 mV/V at each step and to stay ≤ 10 mV/V at 2 µm. The card details also carry the Liu short-channel model values for comparison (not judged). Ioff is reported as a bound when it is below 1000 × the noise floor. The L = 2 µm, 50 mV child is byte-identical to the single run of §3 (V_th 0.9399420505503269 V in both).

S4-3 (mesh convergence of the shortest device) needs `--mesh-check`, which adds a half-spacing child for the shortest L (over an hour; not run here).

## 5. Walkthrough: trapped charge in a 3D NAND cell

A vertical NAND cell is a ring: the gate wraps the channel. opentcad solves it as a 2D axisymmetric problem (`coordinates: cylindrical`). Stored charge is fixed volume charge in the Si3N4 layer.

```bash
uv run sim run examples/multicell/cell-short-q0.yaml           # about 80 s
uv run sim batch examples/multicell/trap-short.yaml --jobs 2    # about 2.5 min
```

For the single cell, the long-channel analytic cards are *not applicable* and say why (`P7`: not a planar bulk transistor; cylindrical; vertical-gate cell), while S3-3, S3-4 and SM1-2 are judged. SM1-2 checks the cylindrical geometry: region volumes equal solids of revolution, contact areas equal surfaces of revolution and the charge in each box equals its integral, to 2.2e-16 here (limit 1e-12).

The batch runs the uncharged cell and two charge levels in the nitride and compares V_th pairs. Values from `runs/trap-short/batch-extract.json`:

| Charge (cm⁻³) | V_th (V) | ΔV_th (V) | Cylindrical analytic ΔV_th (V) | Ratio |
|---|---|---|---|---|
| 0 | −0.3212 | — | — | — |
| −1e19 | 1.8142 | 2.1354 | 2.2506 | 0.949 |
| −2e19 | 3.9510 | 4.2723 | 4.5012 | 0.949 |

The analytic formula (`src/opentcad/physics/fixed_charge.md`) assumes a long gate (L ≥ 10 × gate-stack thickness). This cell has a 30 nm gate on a 19 nm stack, so the 5% card SM1-1 is not applicable and the ratio is shown as a diagnostic. With the long-gate cells (`examples/multicell/trap-long.yaml`, WL 0.5 µm) the same comparison agrees to about 2e-4.

## 6. Walkthrough: reading a cell

Instead of sweeping the gate and interpolating, a *read* solves directly for the gate voltage at which the drain current reaches I_crit. `examples/multicell/string1-s30-read-p.yaml` is a one-WL string with a programmed cell (−1e19 cm⁻³):

```yaml
solve:
- name: read
  bias: {wl0: 6 V, drain: 0.05 V}
  read:
    cells: [wl0]
    start: [1.66 V]
```

```bash
uv run sim run examples/multicell/string1-s30-read-p.yaml      # about 30 s
```

```text
읽기 read: ok, 셀 1/1(평가 4점)
```

The target was reached in 4 evaluations. For each listed cell the runner builds a fresh device, restarts from the start voltage, then brackets and refines the target with secant steps; the result is in `extract.json` under `reads`. Because each cell restarts, the result does not depend on the reading order (SM3-1b measured 0 V difference), and it matches a full gate sweep to 9.2 µV (SM3-1a). Adding `at: [V1, V2, ...]` records the drain current at those read voltages after the target is found. Multi-WL read structures and pattern batches are generated by `examples/multicell/make_strings.py`.

## 7. Walkthrough: WL spacing interference with `sim tool`

The tool interface wraps the string generator, cell reads and the batch runner behind three JSON tools. You give design variables; you get one JSON line.

```bash
uv run sim tool describe --json '{}'
```

returns the template (layer radii, WL length 30 nm, pass bias 6 V, drain bias 50 mV), the input ranges (`spacing_nm` 20–240 in steps of 0.5, `n_wl` 3–8), the state table and, for each WL count and spacing, the node count and memory and time estimates (for example 3 WLs at 30 nm: 60,941 nodes, 2.37 GiB, about 152 s for `evaluate_interference`).

Evaluate the interference of a programmed neighbour on the middle cell of a 3-WL string at several spacings (each call took 2.5–3.5 minutes while running four at once):

```bash
echo '{"spacing_nm": 20, "n_wl": 3, "cell": 1, "pattern": "330"}' | uv run sim tool evaluate_interference --json -
echo '{"spacing_nm": 30, "n_wl": 3, "cell": 1, "pattern": "330"}' | uv run sim tool evaluate_interference --json -
echo '{"spacing_nm": 60, "n_wl": 3, "cell": 1, "pattern": "330"}' | uv run sim tool evaluate_interference --json -
echo '{"spacing_nm": 120, "n_wl": 3, "cell": 1, "pattern": "330"}' | uv run sim tool evaluate_interference --json -
echo '{"spacing_nm": 240, "n_wl": 3, "cell": 1, "pattern": "330"}' | uv run sim tool evaluate_interference --json -
```

| spacing (nm) | V_th, pattern 330 (V) | V_th, reference 030 (V) | ΔV_th (mV) |
|---|---|---|---|
| 20 | 1.46395 | 1.43133 | 32.63 |
| 30 | 1.65887 | 1.64347 | 15.40 |
| 60 | 1.82573 | 1.82355 | 2.18 |
| 120 | 1.84759 | 1.84708 | 0.516 |
| 240 | 1.84860 | 1.84811 | 0.495 |

ΔV_th falls quickly up to about 60 nm (electrostatic coupling, decay length about 14 nm) and levels off near 0.5 mV, which the M2 analysis attributes to series resistance. These match the M2 judged values (32.63, 15.40, 2.18, 0.515, 0.493 mV).

**Reading the envelope.** `result` holds the values (V); `units` names the unit of each key; `artifacts.run_dir` points to the batch folder under `runs/_tools/` where the usual run folders and reports are; `warnings` can contain `memory_estimate`; `errors` lists input problems with `field`, `code` and a Korean `reason`; `failure` explains a failed read. The exit code follows `status`.

**Cache.** Calling again with the same input returns the same bytes in about one second and prints `sim tool: cache hit <key>` on stderr. The key covers the normalized input and the generated structure text, so a code change that alters the structures invalidates it. Delete `runs/_tools/` to clear everything.

**Memory warnings.** When other jobs are running, the batch may print to stderr a line such as `경고: jobs=2의 메모리 어림 11.11 GiB가 예산 10.83 GiB를 넘는다` ("the memory estimate for 2 jobs exceeds the budget"). It is a warning; the call still runs. Use `--jobs 1` to be safer on small machines.

**All cells and read currents.** `evaluate_pattern` reads every cell and optionally the drain current at given read voltages:

```bash
echo '{"spacing_nm": 30, "n_wl": 3, "pattern": "303", "v_read": [1.0, 2.5]}' | uv run sim tool evaluate_pattern --json -
```

```json
"result": {"pattern": "303", "cells": ["wl0", "wl1", "wl2"],
           "vth": [1.748564029823573, -0.46533378485926435, 1.744994952115773],
           "v_read": [1.0, 2.5],
           "i_read": [[6.16e-09, 7.14e-06], [1.49e-05, 2.31e-05], [6.31e-09, 7.08e-06]]}
```

(currents shortened here; the tool prints full precision). This took about 8.5 minutes. The two programmed end cells read about 1.75 V and the erased middle cell −0.47 V; at a 1.0 V read the erased cell conducts about 2400 times more than the programmed ones.

**From Python or an agent.** The same calls are `tools.evaluate_interference(...)`, `tools.evaluate_pattern(...)` and `tools.call(name, payload)`, which return the envelope as a dict (see the README). Call them inside `if __name__ == "__main__":` because evaluation spawns worker processes. For LLM function calling, use the `input_schema` of each entry in `sim tool --list` directly. `examples/agent/scripted_agent.py` is a complete, deterministic agent built only on `sim tool`.

## 8. Walkthrough: program and erase a charge-trap cell

`examples/multicell/fn-cell-short.yaml` applies an operation sequence to a realistic cell (WL 30 nm):

```yaml
solve:
- name: pe
  bias: {drain: 0.05 V}           # used for reads
  sequence:
    cell: wl0
    start: -0.59 V                # start voltage of the first read
    ops:
    - op: read
    - op: program
      gate: 18 V
      t: 1e-4 s                   # V_th read at each decade (default for program/erase)
    - op: read
    - op: retain
      gate: 0 V
      t: 3.15e8 s                 # about 10 years
      checkpoints: none
    - op: read
    - op: erase
      gate: -16 V
      t: 1e-3 s
    - op: read
    tunneling: {barrier: 3.1 eV, mass: 0.42}
    dvth_max: 50 mV               # largest V_th change allowed per time step
```

```bash
uv run sim run examples/multicell/fn-cell-short.yaml           # about 11 min
```

```text
시퀀스 pe: ok, op 7개, 읽기 15/15(평가 66점)
...
SM5-1  해당 없음 ... (Q1 긴 게이트: L 3e-06 cm < 10 × 1.9e-06 cm)
SM5-2a  통과  값 4.128e-16  허용 1.000e-09 상대  전하 항등식(적분 대 상태)
SM5-2b  통과  값 2.244e-03  허용 1.000e-02 상대  사다리꼴 대 상태
SM5-3  해당 없음 ... (Q1 긴 게이트: ...)
```

**How it works.** During program and erase, electrons tunnel through the tunnel oxide with the local Fowler–Nordheim current density J = A·E²·exp(−B/E) evaluated at the cathode field of each slice of the trap layer, and the charge is accumulated slice by slice. Each time step solves only the electrostatics twice (a quasi-static Heun predictor–corrector); the step size follows a decade time grid and is limited so that V_th moves at most `dvth_max` per step. At each checkpoint a fresh device is built with the accumulated charge and the cell V_th is read with the same rule as §6. The model and its derivation are in `src/opentcad/physics/fn_tunneling.md`.

V_th at the checkpoints of this run (`extract.json` → `sequences.pe.checkpoints`; the figure in the README plots them):

| Step | Time in op | V_th (V) |
|---|---|---|
| initial read | — | −0.290 |
| program +18 V | 1e-9 s … 1e-5 s | −0.288, −0.272, −0.129, 0.615, 1.983 |
| read after program (1e-4 s) | — | 3.345 |
| read after retain 0 V, 3.15e8 s | — | 3.345 |
| erase −16 V | 1e-9 s … 1e-4 s | 3.344, 3.341, 3.312, 3.074, 2.150, 0.837 |
| read after erase (1e-3 s) | — | −0.391 |

`window.program` = +3.63 V and `window.erase` = −3.74 V. Retention loss is 0: the local FN current at 0 V is about 1e-58 A, below what double precision can accumulate, so this is a lower bound rather than a retention prediction. The erase ends below the initial V_th (over-erase); hole tunnelling and trap occupancy are not modelled, so erase is diagnostic.

**Files.** `pe.seq.csv` has one row per time step (time, Δt, gate voltage, stored charge, tunnelling current, cathode field, iterations); `pe.ckpt/<index>.npz` stores the charge per trap-layer slice at each checkpoint; `pe.iv.csv` holds the read evaluations.

**Cards.** SM5-2a checks that the integrated charge equals the charge placed in the device (4e-16 here), SM5-2b compares the Heun integral with a trapezoid rule (2.2e-3). SM5-1 (FN slope) and SM5-3 (1D cylindrical FN analytic) need the long-gate premise and apply to `examples/multicell/fn-cell-long.yaml` (WL 0.5 µm), where the program result agrees with the analytic model to 0.86%.

## Structure file reference

A structure file is a YAML mapping with these top-level keys. Unknown keys are rejected.

| Key | Required | Meaning |
|---|---|---|
| `name` | yes | run name (`[A-Za-z0-9._-]`), also the output folder name |
| `dimension` | yes | 1, 2 or 3 |
| `temperature` | no | default `300 K` |
| `coordinates` | no | `cartesian` (default) or `cylindrical` (2D only: x = r, y = z) |
| `device` | MOSFET | `kind` (`diode`, `mosfet`), `channel` (`n`, `p`), contact names for `gate`, `source`, `drain`, `body` |
| `z` | 3D extruded | `{width, layers}` or `{width, spacing}` |
| `mesh` | yes | `x`, `y`, `z`: lists of `{at, spacing}`; `mesher`: `devsim` (1D/2D default) or `gmsh` (3D default) |
| `regions` | yes | `{name, material, x, y[, z]}` or, in 3D box mode, `{name, material, boxes: [{x, y, z}, ...]}`; materials `Si`, `SiO2`, `Si3N4` |
| `doping` | no | `{region, species: donor\|acceptor, profile: uniform, conc, x[, y, z]}`; overlapping boxes add up |
| `charges` | no | fixed charge in insulators (2D): `{region, x, y, conc}`, signed cm⁻³ |
| `contacts` | yes | `{name, type: ohmic\|oxide, x[, y, z]}` (one axis a value, the others intervals) or `{name, type, faces: [...]}` in 3D box mode |
| `physics` | yes | `models`: list of catalog names; `params`: `{material: {name: value with unit}}` overrides |
| `solve` | yes | list of solve entries (below) |
| `solver` | no | `max_iterations` (30), `relative_error` (1e-12), `absolute_error` (1e10), `potential_absolute_error` (1.0), `min_step` (1e-4 V), `max_retries` (8) |

**Physics parameters.** `Si` has the DEVSIM `simple_physics` constants and the parameters of the extended models (for example `eps_r`, `n_i`, `mu_n`, `mu_p`, `taun`, `taup`, Klaassen and Philips coefficients, `vsat_e`); `SiO2` and `Si3N4` have `eps_r`. Only parameters of models that are switched on are used. Sources are listed in `src/opentcad/physics/params.py` and the model notes.

**Model rules.** Some combinations are rejected with a reason: element-based continuity with edge-only models (bandgap narrowing, Fermi–Dirac, impact ionization, density gradient); density gradient with Fermi–Dirac or bandgap narrowing; the two Philips velocity-saturation Jacobians together; bandgap narrowing on undoped semiconductors; anything beyond the four basic models in cylindrical coordinates. See `docs/ARCH.md` (Korean) for the full list.

**Solve entries.**

| Kind | Keys |
|---|---|
| `sweep` | `contact`, `from`, then either `to` + `step` (a magnitude; direction is from `from` to `to`) or `segments: [{to, step}, ...]`. Optional `bias` (fixed voltages on other contacts, ramped after equilibrium) and `extract_vth_ss` (default true) |
| `read` | `cells` (gate contacts to read), `start` (one start voltage per cell), optional `at` (strictly increasing read voltages). `bias` sets drain and pass-WL voltages |
| `sequence` | `cell`, `start`, `ops` (each `{op: read\|program\|erase\|retain, gate, t, checkpoints: decade\|none}`), optional `tunneling: {barrier, mass}` (3.1 eV, 0.42) and `dvth_max` (50 mV). Must be the only solve entry and cannot be a batch child |

**Batch lists.** `batch_version: 1`, `name`, `children` (structure file paths relative to the list), and optional judging blocks:

| Block | Purpose | Example |
|---|---|---|
| (none) | L-sweep extraction and cards S4-1…S4-3 for one MOSFET family | `examples/shortchannel/batch.yaml` |
| `compare`, `reference`, `diagnostic` | model on/off pairs (S4-4, S4-5) | `examples/models/compare.yaml` |
| `width_compare` | 3D vs 2D × width (S5-1…S5-4) | `examples/mosfet3d/compare.yaml` |
| `nano` | GAA/FinFET judgement (S6-1…S6-4) | `examples/nanosheet/short.yaml` |
| `trap` | trapped-charge ΔV_th pairs (SM1-1, SM1-3) | `examples/multicell/trap-short.yaml` |
| `interference` | string interference pairs, single cell, mirror and symmetric patterns (SM2-*) | `examples/multicell/string-spacing.yaml` |
| `pattern` | per-cell V_th distributions and margins over patterns (SM3-2) | `examples/multicell/string-patterns.yaml` |
| `read_check` | read vs sweep and read-order checks (SM3-1a, SM3-1b) | `examples/multicell/string-read-check.yaml` |

Children are labelled `<structure name>.<solve name>`; judging blocks refer to children by that label.

## 10. Troubleshooting

| Symptom | What to do |
|---|---|
| `sim check` reports an end point not on the mesh, or a tiny "piece" spacing | add a mesh line at that coordinate, or move a line so the spacing between lines is not much smaller than the requested spacings |
| Exit code 3, `스윕 ...: failed` with a reason | open `solver_log.csv` (one row per attempt, plus per-equation errors) and the Newton-iteration figures in the report; smaller `step` or `segments` near the failing bias, or larger `solver.max_retries`, usually help. Floating-body cells should start their gate sweep near the expected V_th − 0.3 V |
| Exit code 4 with `실패` on a card | read the card's `details` in `verify.json` or the report: the value, limit and the points used are listed |
| `해당 없음` on a card you expected | the reason names the violated premise (for example P1 long channel, P7 planar bulk device, Q1 long gate) |
| Exit code 1 and "이전 실행 결과가 아닌 파일이 있어 덮어쓰지 않는다" | the output folder contains files that are not an opentcad run; choose another `--out` |
| A Python script that calls `opentcad.tools` runs itself again | wrap the calls in `if __name__ == "__main__":` (worker processes are spawned) |
| `import devsim` fails | run `uv sync` again; on Linux check that the `mkl` wheel installed; DEVSIM needs BLAS/LAPACK at run time |
| `import gmsh` fails on Linux with a missing shared library | install `libglu1-mesa libxrender1 libxcursor1 libxft2 libxinerama1` (Debian/Ubuntu) |
| Out of memory in batches | lower `--jobs`; multicell children need about 2–3.5 GiB each |
