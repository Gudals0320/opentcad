# opentcad

**English** | [한국어](README.ko.md)

opentcad is a semiconductor device simulator (TCAD) for people who want to read, change and check every step between a device description and its I–V curve. It runs on the [DEVSIM](https://github.com/devsim/devsim) 2.12.0 engine and adds an owned, documented physics layer, a single YAML structure format, one command-line tool (`sim`) for 1D, 2D and 3D devices, built-in verification cards on every result, and a self-contained offline `report.html`.

<p align="center">
  <img src="docs/images/mosfet2d-idvg.png" alt="Id-Vg of the 2D long-channel MOSFET example, with extracted V_th and SS" width="560">
</p>

*Id–Vg of `examples/mosfet2d.yaml` (2D n-MOSFET, L = 2 µm, V_d = 50 mV), drawn from the files `sim run` wrote. The run passed all applicable cards; the extracted SS (79.8 mV/dec) agrees with the repository's independent long-channel Pao–Sah reference within 0.07%.*

> **Language note.** The code identifiers, file formats and this README are in English. The project's working language is Korean: CLI messages, card titles in `report.html`, derivation notes next to the code and the design documents under `docs/` are written in Korean. Card IDs (`S3-1`, `SM1-2`, …), JSON keys, CSV columns and units are language-neutral, so scripts can use the outputs directly. Section [Reading Korean CLI output](#reading-korean-cli-output) translates the few words you see on screen.

---

## Contents

- [What opentcad is](#what-opentcad-is)
- [Who it is for](#who-it-is-for)
- [Status: what works today](#status-what-works-today)
- [Installation](#installation)
- [Quick start](#quick-start)
- [The structure file (YAML)](#the-structure-file-yaml)
- [Outputs and how to read them](#outputs-and-how-to-read-them)
- [Verification cards and exit codes](#verification-cards-and-exit-codes)
- [Python API and the agent tool interface](#python-api-and-the-agent-tool-interface)
- [Testing](#testing)
- [Performance and resources](#performance-and-resources)
- [Limitations and known issues](#limitations-and-known-issues)
- [Roadmap](#roadmap)
- [Documentation map](#documentation-map)
- [Contributing, license and citation](#contributing-license-and-citation)

---

## What opentcad is

TCAD results are often a black box: a number comes out, but the equations, parameters and numerical choices behind it are hard to see. opentcad keeps a verified open engine underneath and builds everything else in the open:

| Layer | What opentcad provides |
|---|---|
| **Engine** | DEVSIM 2.12.0 from PyPI, pinned and **not modified**. All engine calls go through `opentcad.engine`. Comparison and verification runs use DEVSIM's extended (float128) precision. |
| **Physics** | An owned model catalog in `src/opentcad/physics/`. Every model has a Markdown derivation note next to its code (`<model>.md`) with equation numbers and parameter sources; code comments point to those equation numbers. Models are switched on and off by name in the structure file. |
| **Structure and mesh** | One YAML format for 1D, 2D (Cartesian or cylindrical) and 3D. Lengths carry units (`20 nm`). 1D and 2D use DEVSIM's built-in mesher with explicit lines; 3D uses Gmsh 4.15.2 (an extruded 2D cross-section) or a tensor "box" mesh for gate-all-around and FinFET shapes. Bad input is rejected before any solve. |
| **Run** | Equilibrium first, then bias ramps with automatic step halving on failure. Sweeps, cell reads (solve for the gate voltage that gives a target current) and time-stepped program/erase/retain sequences. Every Newton attempt is logged. |
| **Results** | A common run-folder format (`run.json`, `.17g` CSV, NumPy `.npz`) and automatic extraction of V_th, SS, DIBL, Ion/Ioff and g_m mobility. |
| **Verification** | Cards attached to every run and batch: Kirchhoff current sum, near-zero equilibrium current, comparison with analytic or independent reference solutions, mesh convergence (optional), 3D = 2D × width, and multicell checks. Cards that do not apply say *why*. |
| **Report** | One `report.html` per run or batch, with SVG figures embedded as data URIs, no JavaScript and no network access, readable on a phone. Same input gives the same bytes. |
| **Independent references** | A 1D drift-diffusion solver (`src/opentcad/refsolver/`) and a long-channel Pao–Sah solver (`src/opentcad/paosah/`) written with NumPy/SciPy only. They import neither DEVSIM nor other opentcad modules, so a cross-check never measures the same code twice. |
| **Batches and tools** | `sim batch` runs lists of structures in a process pool with batch-level cards and reports. `sim tool` exposes NAND-string interference evaluation as JSON-in/JSON-out tools for scripts and AI agents. |

Out of scope by design: process simulation, atomistic methods, NEGF quantum transport (quantum effects stop at density gradient), a GUI structure editor, compatibility with commercial TCAD file formats, and rewriting the engine before a documented need exists.

## Who it is for

- **Device engineers and students** who want a local, scriptable simulator whose physics they can read line by line and whose results come with evidence.
- **Researchers** who need to swap or extend a model and see exactly what changed, with on/off comparison reports.
- **Memory-device work** on 3D NAND charge-trap cells: trapped-charge V_th shifts, word-line (WL) interference in strings, read margins over many stored patterns, and Fowler–Nordheim program/erase.
- **Scripted and AI-agent workflows** that need a stable, schema-defined, cached JSON interface rather than a GUI.

## Status: what works today

opentcad is at version `0.0.1` (pre-release). The main track (stages 1–6) and the multicell track milestones M1–M5 are complete; each stage is judged by tests against written acceptance criteria (`docs/testing.md`, `docs/testing-multicell.md`). Stage 7 (engine-level work) is closed by a needs analysis; the engine stays unmodified.

### Main track

| Stage | Result | Acceptance criterion (all met) |
|---|---|---|
| 1 | 1D pn diode on DEVSIM plus an independent 1D reference solver | DEVSIM and reference agree within 1%; on identical nodes within 1e-6 relative |
| 2 | Physics layer rebuilt as opentcad modules | Four original DEVSIM examples reproduced within 1e-6 relative |
| 3 | 2D long-channel MOSFET | SS within 5% of an exact long-channel 1D reference (SS_ref = 79.8 mV/dec), mobility from g_m within 10% of input, equilibrium current effectively zero |
| 4 | 2D short channel and model extensions | V_th roll-off and DIBL grow as L shrinks (L = 2 → 0.25 µm); on/off comparison report for every added model |
| 5 | 3D structure and mesh | Width-uniform 3D MOSFET current equals 2D × width within 2% |
| 6 | 3D nano devices | DEVSIM 3D MOSFET example reproduced; GAA nanosheet and FinFET Id–Vg with parameter extraction; density-gradient quantum correction on/off report |

Model catalog: `poisson`, `continuity`, `srh`, `mobility.constant`, `mobility.klaassen`, `mobility.philips_surface`, `continuity.electron_element`, `continuity.hole_element`, and the extensions `velocity_saturation.philips` / `velocity_saturation.philips_fulljac`, `bandgap_narrowing.slotboom`, `statistics.fermi_dirac`, `impact_ionization.vanoverstraeten` and `density_gradient.electron`. With all extensions off, the DEVSIM calls are exactly those of the original physics (checked against a stored baseline at 1e-6).

### Multicell track (3D NAND)

| Milestone | Result | Measured (from `docs/research/multicell.md`) |
|---|---|---|
| M1 | Axisymmetric 2D charge-trap cell: cylindrical coordinates, Si3N4 layer, fixed charge in insulators | ΔV_th vs a cylindrical analytic formula: \|ratio − 1\| ≈ 2e-4 for −2e19, −1e19 and +5e18 cm⁻³ (limit 5%) |
| M2 | Junction-type NAND strings (3–8 WLs) from a generator, pass-WL biasing, interference batches | Neighbour-programmed ΔV_th falls strictly with WL spacing: 32.63, 15.40, 2.18, 0.515, 0.493 mV at 20, 30, 60, 120, 240 nm; mirror pairs within 3.5% |
| M3 | Cell reads by target solving, pattern batches with V_th distributions and read margins | 64 patterns (192 cells); read V_th within 9.2 µV of a full gate sweep; parallel and sequential runs byte-identical |
| M4 | Tool interface `sim tool` / `opentcad.tools` with JSON Schema and cache | A scripted agent found the minimum WL spacing for ΔV_th ≤ 5 mV: 46.5 nm in 6 evaluations; tool ΔV_th equals the M2 sweep result within 4.4 µV |
| M5 | Local Fowler–Nordheim tunnelling with quasi-static Heun time stepping; program / retain / erase / read sequences | Long-gate cell programmed 0.477 → 6.023 V, within 0.86% of a 1D cylindrical FN reference |

<p align="center">
  <img src="docs/images/fn-cell-vth.png" alt="V_th versus time during FN program and erase of the realistic-size NAND cell" width="640">
</p>

*`examples/multicell/fn-cell-short.yaml` (WL 30 nm): V_th read at every decade of a +18 V program and a −16 V erase. Program window +3.63 V, erase window −3.74 V. This cell is outside the long-gate premise of the FN accuracy cards, so it is a diagnostic example.*

## Installation

### Requirements

| Item | Version / note |
|---|---|
| OS | Windows 11 x64 (developed and tested), Linux x64 (CI configuration provided). macOS is not tested. |
| Python | 3.12 (`.python-version`; `requires-python >= 3.12`) |
| [uv](https://docs.astral.sh/uv/) | Manages the environment from `pyproject.toml` and `uv.lock` |
| DEVSIM | `devsim==2.12.0` (installed by uv, pinned) |
| Intel MKL | The `mkl` wheel is installed automatically on Windows and Linux. DEVSIM loads BLAS/LAPACK at run time and `import devsim` fails without it. |
| Gmsh | `gmsh==4.15.2` Python wheel (installed by uv), used for 3D meshes |
| Memory | 8 GB is enough for 1D/2D examples; multicell batches use about 2–3.5 GiB per child process; large 3D runs need much more (see [Performance](#performance-and-resources)) |
| git | Needed by some tests that fetch the original DEVSIM sources for comparison |

### Steps

```bash
git clone https://github.com/Gudals0320/opentcad.git
cd opentcad
uv sync            # creates .venv with Python 3.12 and the pinned dependencies
uv run sim --version
```

`uv run sim --version` prints `opentcad 0.0.1`. All commands below use `uv run`, which runs inside the project environment without activating it.

**Windows.** Nothing else is needed: the `mkl` wheel provides the math libraries DEVSIM loads. The commands in this README work in PowerShell and in Git Bash; where quoting differs, both forms are shown.

**Linux.** `uv sync` installs the `mkl` wheel as well. The Gmsh wheel links against a few X11/OpenGL libraries; on a minimal system (containers, CI runners) you may need `libglu1-mesa libxrender1 libxcursor1 libxft2 libxinerama1` (Debian/Ubuntu package names). The CI workflow installs these. Linux is configured but has not yet been run by the maintainers; please report problems.

**Threads.** You do not need to set `MKL_NUM_THREADS`: opentcad sets MKL to one thread for 1D/2D runs and enables MKL's conditional bitwise reproducibility (CBWR) for 3D before using more threads, so results do not depend on thread counts.

## Quick start

Each command below was run as shown on a 12-core Windows 11 desktop; times are from that machine. Results go to `runs/<name>/` (ignored by git); use `--out <folder>` to write elsewhere. Rerunning the same input replaces its earlier run folder.

### 1. Check a structure without solving

```bash
uv run sim check examples/diode1d.yaml
```

`sim check` validates the file and prints a summary (regions, doping, mesh nodes per axis, contacts, sweep points) without loading DEVSIM. It takes about a second. For a batch list it checks every child. A bad file is rejected with the location of each problem, for example `contacts.1.x: 소자 범위 [0 um, 1 um] 밖이다: 1.5 um` ("outside the device range"), and exit code 1.

### 2. Run a 1D diode (about 15 s)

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

The run solves the forward and reverse sweeps with DEVSIM, solves the same diode again with the independent reference solver (`ref/`, and a refined mesh in `ref-fine/`), and checks eight cards. `통과` means pass. Open `runs/pn-diode-1d/report.html` in any browser.

### 3. Run a realistic-size 3D NAND cell (about 80 s)

```bash
uv run sim run examples/multicell/cell-short-q0.yaml
```

This is an axisymmetric (cylindrical) charge-trap cell with a 30 nm word line. The long-channel analytic cards are reported as *not applicable* (`해당 없음`) with the reason — the cell is not a planar bulk transistor — while the current-balance, equilibrium-current and cylindrical-geometry cards (`S3-3`, `S3-4`, `SM1-2`) are judged and pass.

### 4. Run a batch (about 2.5 min with 2 jobs)

```bash
uv run sim batch examples/multicell/trap-short.yaml --jobs 2
```

A batch list names several structure files; each `solve` entry becomes a child run, children run in parallel processes, and batch cards compare children. Here the list compares the uncharged cell with two trapped-charge states and reports ΔV_th against the cylindrical analytic formula (about 0.95 of it for this short cell, so the 5% card is marked not applicable by its long-gate premise). Outputs: `runs/trap-short/batch.json`, `batch-extract.json`, `verify.json`, `report.html` and one folder per child.

### 5. Call a tool with JSON (about 2 min, then instant from cache)

```bash
uv run sim tool --list                    # JSON Schema of all tools (input and output)
uv run sim tool describe --json '{}'      # template, ranges, states, cost estimates; no simulation
echo '{"spacing_nm": 60, "n_wl": 3, "cell": 1, "pattern": "330"}' | uv run sim tool evaluate_interference --json -
```

The last command builds a 3-WL NAND string with 60 nm spacing, reads the V_th of the middle cell (`cell` 1) with both neighbours' states as given (`pattern` "330": WL0 and WL1 in state 3, WL2 erased) and again with only the selected cell's state kept (reference pattern "030"), and prints one JSON line:

```json
{"schema_version":1,"tool":"evaluate_interference","status":"ok","exit_code":0,"input":{"spacing_nm":60.0,"n_wl":3,"cell":1,"pattern":"330"},"result":{"cell":"wl1","pattern":"330","reference_pattern":"030","vth":1.825733852741451,"vth_ref":1.8235500552701973,"dvth":0.0021837974712537456,"i_crit":5.235987755982985e-07},"units":{...},"artifacts":{...},"warnings":[],"errors":[],"failure":null}
```

ΔV_th = 2.18 mV. The same input a second time returns the same bytes from `runs/_tools/` in about a second (stderr says `sim tool: cache hit <key>`). Piping the JSON through standard input (`--json -`) works the same way in Git Bash and PowerShell; passing it inline with `--json '{...}'` also works in Bash and PowerShell 7.

### Longer examples

These are the main reference devices. Times are single runs on the same machine.

| Command | What it shows | Time |
|---|---|---|
| `uv run sim run examples/mosfet2d.yaml` | Stage 3 long-channel MOSFET; SS, V_th, g_m mobility vs Pao–Sah reference | about 14 min |
| `uv run sim run examples/multicell/string1-s30-read-p.yaml` | Cell read (target solve) of a programmed one-WL string | about 30 s |
| `uv run sim run examples/multicell/fn-cell-short.yaml` | FN program / retain / erase sequence with V_th checkpoints | about 11 min |
| `uv run sim batch examples/shortchannel/batch.yaml` | Stage 4 L sweep (10 children), roll-off and DIBL cards | tens of minutes |
| `uv run sim batch examples/nanosheet/short.yaml` | Stage 6 GAA nanosheet and FinFET at L = 20 nm | hours |

Step-by-step walkthroughs, including how to read each report, are in the **[user guide](docs/guide/README.md)**.

### Reading Korean CLI output

| On screen | Meaning |
|---|---|
| `구조 검사 통과` / `목록 검사 통과` | structure / batch list check passed |
| `실행 ok`, `배치 ok` | run / batch finished |
| `스윕`, `읽기`, `시퀀스` | sweep, cell read, operation sequence |
| `17/17점` | converged points / requested points |
| `통과` / `실패` / `해당 없음` / `경고` | pass / fail / not applicable / warning |
| `값`, `허용`, `상대` | value, limit, relative |
| `리포트`, `배치 리포트` | report path, batch report path |
| `벽시계` | wall-clock time |

## The structure file (YAML)

A structure file holds geometry, doping, contacts, physics and the solve plan in one place. The examples carry commented headers that state the rules; this section summarizes them. Full walkthroughs and every block are in the [user guide](docs/guide/README.md#structure-file-reference).

### Common rules

- **Units.** Lengths carry a unit: `nm`, `um`, `cm` (`20 nm`, `0.5 um`). Concentrations are in cm⁻³ (the unit may be omitted: `1e17`). Voltages `V` or `mV`, time `s`, temperature `K`. Internally everything is cm·s·V·K, as in DEVSIM.
- **Intervals.** Regions, doping and contacts are given as per-axis intervals, read as half-open `[start, end)`; only the device's last end point is closed.
- **Mesh lines.** `mesh.x` (and `y`, `z`) lists `{at, spacing}` lines; the mesher fills between them with a geometric grading. All interval end points must fall on mesh nodes; `sim check` verifies this and reports node counts, minimum spacing and maximum neighbour ratio.
- **Names** of runs, regions, contacts and sweeps use `[A-Za-z0-9._-]` (they become paths).

### 1D: a pn diode (`examples/diode1d.yaml`)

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
    Si: {taun: 1e-7 s, taup: 1e-7 s}      # override material defaults
solve:
  - name: forward
    sweep: {contact: anode, from: 0 V, to: 0.8 V, step: 0.05 V}
  - name: reverse
    sweep: {contact: anode, from: 0 V, to: -2 V, step: 0.1 V}
```

Equilibrium is solved first; each sweep starts from it; contacts that are not swept stay at 0 V.

### 2D: a MOSFET (`examples/mosfet2d.yaml`)

2D adds `y` intervals, a `device` block that names the transistor roles, insulator regions, and gate contacts of `type: oxide` (potential set on the oxide surface, no work function). Contacts are line segments: one axis is a value, the other an interval.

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
    bias: {drain: 0.05 V}                 # fixed bias, ramped after equilibrium and held
    sweep:
      contact: gate
      from: 0 V
      segments:                           # different steps per range
        - {to: 0.6 V, step: 10 mV}
        - {to: 0.9 V, step: 5 mV}
        - {to: 2.5 V, step: 10 mV}
```

2D currents are per unit width (A/cm). Optionally `mesh.mesher: gmsh` builds the same cross-section with Gmsh (used for 2D/3D comparisons).

### Cylindrical 2D: a 3D NAND cell (`examples/multicell/cell-long-q0.yaml`)

`coordinates: cylindrical` reads x as the radius r (axis at x = 0) and y as the axis z. Currents are then full-revolution currents in A. `charges:` places fixed volume charge (signed, cm⁻³) in insulator regions, which is how stored charge in the Si3N4 trap layer is modelled.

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

Cylindrical runs accept only `poisson`, `continuity`, `srh` and `mobility.constant`. Gate sweeps of these floating-body cells may start at a non-zero voltage; the runner saves a 0 V equilibrium point and restarts from the start voltage. NAND strings with several WLs are generated by `examples/multicell/make_strings.py` (generator `opentcad.multicell.string`) rather than written by hand.

### 3D, extruded (`examples/mosfet3d/mosfet3d.yaml`)

A 2D cross-section plus a top-level `z` block extrudes the device uniformly in z with Gmsh:

```yaml
dimension: 3
z: {width: 0.5 um, layers: 5}            # or spacing instead of layers
```

Regions, doping and contacts are written exactly as in 2D (no z). Currents are in A for the full width.

### 3D, box mode (`examples/nanosheet/gaa-L20.yaml`, `examples/finfet/fin-L20.yaml`)

For shapes that cannot be extruded (oxide wrapping a channel), give `mesh.z` and x·y·z boxes. A region may be a list of `boxes`; a contact may be a list of `faces` (each face is perpendicular to one axis):

```yaml
regions:
  - {name: si, material: Si, x: [0 nm, 60 nm], y: [1 nm, 6 nm], z: [1 nm, 21 nm]}
  - name: ox
    material: SiO2
    boxes:
      - {x: [20 nm, 40 nm], y: [0 nm, 1 nm], z: [0 nm, 22 nm]}
      - {x: [20 nm, 40 nm], y: [6 nm, 7 nm], z: [0 nm, 22 nm]}
      # ... two more boxes close the ring
contacts:
  - name: gate
    type: oxide
    faces:
      - {x: [20 nm, 40 nm], y: 0 nm, z: [0 nm, 22 nm]}
      # ... three more faces
```

Space not covered by any box is empty (natural boundary). 3D runs open `poisson`, `continuity`, `srh`, `mobility.constant`, `mobility.klaassen`, the element continuity models and `density_gradient.electron`.

### Solve entries

Each entry in `solve:` has a `name` and exactly one of:

| Kind | Use | Example |
|---|---|---|
| `sweep` | Ramp one contact: `{contact, from, to, step}` or `{contact, from, segments}`; `bias` holds other contacts | `examples/mosfet2d.yaml` |
| `read` | Cell read: solve for the gate voltage where the drain current reaches the constant-current criterion, per cell: `{cells, start, at?}`; `at` lists read voltages where the drain current is also recorded | `examples/multicell/string1-s30-read-p.yaml` |
| `sequence` | Operation sequence on one cell: `{cell, start, ops, tunneling?, dvth_max?}` where `ops` are `read`, `program`/`erase`/`retain` with `gate` and `t` | `examples/multicell/fn-cell-short.yaml` |

An optional top-level `solver:` block tunes Newton limits (`max_iterations`, `relative_error` default 1e-12, `min_step`, `max_retries`).

### Batch lists

```yaml
batch_version: 1
name: trap-short
children:                       # paths relative to this list file
  - cell-short-q0.yaml
  - cell-short-qm1e19.yaml
  - cell-short-qm2e19.yaml
trap:                           # optional judging block
  pairs:
    - {reference: cell-short-q0.idvg, charged: cell-short-qm1e19.idvg}
    - {reference: cell-short-q0.idvg, charged: cell-short-qm2e19.idvg}
```

Every `solve` entry of every child becomes one child run labelled `<structure name>.<solve name>`. Optional blocks select batch cards and extraction: `compare` (model on/off), `width_compare` (3D vs 2D), `nano`, `trap`, `interference`, `pattern`, `read_check`. Lists without such a block (for example `examples/shortchannel/batch.yaml`) get the L-sweep cards when the children are one MOSFET family.

## Outputs and how to read them

### Run folder

```text
runs/<name>/
  run.json          run summary: status, units, precision, solver settings, parallel settings,
                    parameters, structure dump, mesh info, sweeps with per-sweep status/failure,
                    children, provenance (versions, host name, timestamps, wall time)
  input.yaml        the structure file as given
  mesh.npz          mesh and static quantities per region
  mesh.msh          Gmsh mesh (3D and 2D gmsh runs only)
  <sweep>.iv.csv    one row per converged point: point, V_<contact>..., In_/Ip_/I_<contact>...
  <sweep>.seq.csv   sequence entries: one row per time step
  <sweep>.ckpt/     sequence checkpoints (charge per trap-layer cell)
  fields/<sweep>/<k>.npz   node and edge fields at selected points
  solver_log.csv    every Newton attempt: bias, step, converged, iterations, errors per equation
  engine.log        engine output
  extract.json      extracted parameters (below)
  verify.json       cards (below)
  report.html       the offline report
  ref/, ref-fine/, mesh-half/   child runs (reference solver, refined reference, half-spacing mesh)
```

All text files are UTF-8. Numbers in CSV are written with `.17g`, so doubles round-trip exactly. Terminal currents are positive when flowing from the contact into the device. Units of terminal current: 1D A/cm², 2D A/cm (per unit width), 3D A (full width), cylindrical 2D A (full revolution). `run.json` records the host name and timestamps; remove them if you share run folders publicly.

### extract.json

For MOSFET runs, per sweep: `vth` (constant-current method, I_crit = 1e-7 A × W/L, log-linear interpolation), `ss` (mV/dec, least squares over I_d in [1e-3, 1e-1] I_crit), `mu_ext` (g_m mobility at V_th + 1 V for V_d = 50 mV), `vth_max_gm` (reference only), plus `i_crit`, `i_floor` (noise floor) and the point numbers each value used. Reads add `reads` (per-cell V_th and optional currents at read voltages), sequences add `sequences` (V_th per checkpoint, program/erase windows, retention loss ratio, FN fit). A quantity that cannot be extracted is `{"error": "<reason>"}` instead of a value. Batches write `batch-extract.json` with comparison tables (ΔV_th pairs, interference by spacing, pattern distributions and margins, …).

### report.html

A single file with the verification cards (details and reasons), extracted values, figures (I–V on log and linear axes with V_th, the SS fitting points and the noise floor marked, g_m, potential and carrier-density maps — cross-sections for 3D, r–z maps for cylindrical cells — and Newton iterations per point), sweep status, the parameters used and the run environment. It has no external references and no scripts, so it can be mailed or opened from a phone. Batch reports add tables and figures across children and link to each child report.

### Reading results from Python

```python
from opentcad.results import load_run

run = load_run("runs/mosfet-2d")
iv = run.sweeps["idvg"].columns          # dict of NumPy arrays keyed by CSV column
print(run.meta["status"], iv["V_gate"][-1], iv["I_drain"][-1])
```

`load_run` needs only NumPy and the standard library (no DEVSIM). The full format specification is `src/opentcad/results/format.md`.

## Verification cards and exit codes

Every run and batch gets cards. A card has an ID, a value, a limit, a unit and details:

| Card state | Meaning | In `verify.json` |
|---|---|---|
| **pass** (`통과`) | judged and within the limit | `"passed": true` |
| **fail** (`실패`) | judged and outside the limit | `"passed": false`, `"value"` set |
| **unjudged** | the card could not be evaluated (for example, an input file is missing) and counts as a failure | `"passed": false`, `"value": null`, `details.reason` |
| **not applicable** (`해당 없음`) | the card's premises do not hold for this device; the reason is stated; not a failure | `"passed": null`, `details.reason` |
| **warning** (`경고`) | a diagnostic card with `"severity": "warning"` that failed; shown but excluded from the exit code | `"passed": false`, `"severity": "warning"` |

Which cards apply depends on the device kind and the batch blocks. Examples: `S1-1…S1-8` for diodes (reference solver, Kirchhoff, equilibrium current, mesh, analytic), `S3-1…S3-7` for MOSFETs (SS and mobility vs Pao–Sah, equilibrium current, Kirchhoff, mesh convergence with `--mesh-check`, V_th warning, reference reproduction), `S4-*` for L sweeps and model comparison, `S5-*` for 3D vs 2D, `S6-*` for nano devices, `SM1-*`…`SM5-*` for multicell. Definitions, methods and limits are in [docs/testing.md](docs/testing.md) and [docs/testing-multicell.md](docs/testing-multicell.md) (Korean); card IDs match test names (`test_S3_1_*`).

### Exit codes (`sim run`, `sim batch`)

| Code | Meaning |
|---|---|
| 0 | success: no card failed (not-applicable cards are not failures) |
| 1 | input error: structure check failed, or the output folder holds something that is not an earlier run |
| 2 | usage error (bad arguments, `--mesh-check` on a structure that is not a Cartesian 2D MOSFET) |
| 3 | a sweep did not converge to its end (the report is still written) |
| 4 | a card failed or could not be judged (the report is still written) |
| 5 | internal or engine error |

Priority is 5 > 3 > 4. `sim check` returns only 0, 1 or 2. `sim tool` returns the envelope's `exit_code`: 0 ok, 1 invalid input, 3 read failure, 4 a child card failed, 5 internal error (2 for usage errors).

## Python API and the agent tool interface

### Tools

Three tools evaluate 3D NAND strings built from one template (MACARONI: core SiO2 15 nm, Si channel 10 nm, tunnel oxide 5 nm, Si3N4 6 nm, blocking oxide 8 nm; WL 30 nm; pass WLs at 6 V, drain 50 mV):

| Tool | Input | Result |
|---|---|---|
| `describe` | `{}` | template layers, input ranges, state table, V_th definition, node/memory/time estimates per WL count and spacing |
| `evaluate_interference` | `spacing_nm` (20–240, multiple of 0.5), `n_wl` (3–8), `cell`, `pattern` | V_th of one cell with the pattern, V_th with neighbours erased, ΔV_th, I_crit |
| `evaluate_pattern` | `spacing_nm`, `n_wl`, `pattern`, `v_read` (optional list) | V_th of every cell, and drain currents at each read voltage |

A pattern is a digit string, one digit per WL from the source side (`wl0`) upward; digit d selects stored charge state d: 0 = 0 (erased), 1 = −3.33e18, 2 = −6.67e18, 3 = −1e19 cm⁻³.

- **Schema.** `src/opentcad/tools/schema.json` (also printed by `sim tool --list`) gives each tool's flat input schema (`additionalProperties: false`, ready for function calling) and its output schema.
- **Envelope.** Every call returns one JSON object with fixed key order: `schema_version`, `tool`, `status` (`ok`, `failed`, `invalid_input`, `error`), `exit_code`, `input` (normalized), `result`, `units`, `artifacts` (run folder and generated structure files, relative to `--out`), `warnings`, `errors` (`[{field, code, reason}]`), `failure`. No timestamps, host names or absolute paths, so equal inputs give equal bytes.
- **Input errors** are collected before DEVSIM is called, for example `not_multiple`, `length_mismatch`, `cell_out_of_range`, `bad_digit`, `unknown_field`.
- **Cache.** Results are stored under `<out>/_tools/<tool>/<key>/`; the key hashes the normalized input and the generated structures. A repeated call returns the stored bytes immediately. Inputs whose memory estimate exceeds 4 GiB are accepted with a `memory_estimate` warning.

### Python

```python
from opentcad import tools

if __name__ == "__main__":       # required: evaluation starts worker processes (spawn)
    env = tools.evaluate_interference(spacing_nm=60, n_wl=3, cell=1, pattern="330", out="runs")
    print(env["status"], env["result"]["dvth"])
    bad = tools.call("evaluate_interference", {"spacing_nm": 61.2, "n_wl": 3, "cell": 5, "pattern": "33"})
    print(bad["status"], [e["code"] for e in bad["errors"]])
    # invalid_input ['not_multiple', 'length_mismatch', 'cell_out_of_range']
```

`tools.call(name, payload)` takes the same JSON objects as the CLI. A deterministic example agent, `examples/agent/scripted_agent.py`, uses only `sim tool` to search for the smallest WL spacing with ΔV_th ≤ 5 mV and writes a conclusion JSON and a call transcript (about 20 minutes; see `examples/agent/README.md`).

Lower-level building blocks are also importable: `opentcad.structure.load_structure`, `opentcad.pipeline.run_one`, `opentcad.batch.run_batch`, `opentcad.results.load_run`, `opentcad.results.extraction`, `opentcad.multicell.string` (string generator). They are internal APIs at this stage and may change.

## Testing

```bash
uv run pytest
```

The default suite runs in parallel (pytest-xdist, `-n auto`) and excludes the `slow` and `meshcheck` markers. On the development machine (24 logical cores) it ran 2229 tests in about 74 s. It covers structure validation, mesh rules, every physics module's assembly identities, the reference solvers, extraction, cards on synthetic data, reports, the CLI, the tool layer and small DEVSIM runs. Some tests compare with the original DEVSIM example scripts: on first use they fetch DEVSIM v2.12.0rc2 and two companion repositories with `git` into the temp folder (or use paths given in `OPENTCAD_DEVSIM_SRC`, `OPENTCAD_DEVSIM_DG_SRC`, `OPENTCAD_DEVSIM_3DMOS_SRC`).

The acceptance tests that judge each stage on the full reference devices are marked and run separately:

```bash
uv run pytest -m slow -n 0 tests/stage3          # stage 3 reference MOSFET
uv run pytest -m meshcheck -n 0                  # half-spacing mesh convergence runs (about 1-1.5 h each)
```

`slow` runs range from minutes to hours each (for example multicell M5 about 17 min, the stage 6 short-channel nano batch about 2.8 h; the full list with durations is in `pyproject.toml`). They are not needed for everyday changes.

## Performance and resources

From the measurements in `docs/experiments/devsim-parallel.md` and `docs/research/multicell.md`:

- **Precision is the main cost.** Extended (float128) precision is used for every verified run; double is about 4.7× faster but its sub-threshold currents are noise, so it is not used.
- **Parallelism.** DEVSIM is called from one thread per process; independent runs (sweeps, L values, patterns, mesh halves) run as separate processes, which gives the largest speedup. Model-evaluation threads (`--threads`, up to 6 by default) speed a single run up to about 1.75× and never change result bytes. Batch concurrency is limited by a core budget (half the logical cores) and a memory estimate from node counts; larger children start first.
- **Determinism.** Results (`iv.csv`, fields, `mesh.npz`, `solver_log.csv`, `extract.json`, batch extraction and cards) are byte-identical across `--jobs` and `--threads` settings; `run.json`, `batch.json`, `engine.log` and `report.html` contain times and settings.
- **Memory.** Multicell child runs use about 2–3.5 GiB each (WL 3 string 2.66 GiB, WL 8 string 3.52 GiB); 2D short-channel batch children peaked at 2.9 GB per process. The current direct solver (MKL Pardiso, extended) reaches about 110k nodes in 12 GB per process and roughly 200k nodes in 25 GB, which bounds 3D problem size.
- **Typical times** (12-core desktop): 1D diode 15 s; 2D long-channel MOSFET about 14 min; realistic NAND cell sweep 80 s; NAND tool evaluation 2–3 min; 64-pattern string batch about 2.3 h with 2 jobs.

## Limitations and known issues

- **Engine.** DEVSIM 2.12.0 is used unmodified. Engine defects found along the way are worked around in opentcad and recorded with reproductions in `docs/research/devsim-upstream.md`, to be reported upstream.
- **Reference solver scope.** The 1D reference solver solves only the four basic models; other 1D combinations mark the reference cards not applicable.
- **Model availability by geometry.** Cylindrical runs allow only Poisson, continuity, SRH and constant mobility; 3D runs allow a subset of models (above).
- **Analytic cards need their premises.** Long-channel MOSFET cards (planar bulk device), cylindrical ΔV_th and FN cards (long gate, L ≥ 10 × gate-stack thickness) are reported as not applicable outside their premises — the realistic 30 nm NAND cell is a diagnostic case.
- **Tunnelling model.** Local Fowler–Nordheim at the tunnel-oxide cathode field only. No hole tunnelling, trap occupancy dynamics, gate back-injection or non-local WKB. Erase and retention results are therefore diagnostic: over-erase can appear, and retention loss computes as zero because local FN current at 0 V is far below double-precision resolution (a lower bound).
- **NAND strings.** Junction-type strings from one template only. V_th is sensitive (more than 10 mV) to junction shape and nearby mesh, so compare only structures built from the same template. The tool interface supports the MACARONI template only.
- **3D size.** Direct solving limits 3D runs to about 10⁵ nodes per 12 GB; iterative and out-of-core solving are planned.
- **Convergence.** Density-gradient reverse-bias convergence is not guaranteed (diagnostic only). The stage 6 short-channel checks are sanity checks, not calibrated targets.
- **Language.** CLI messages, report text and most design documents are in Korean.
- **Platforms.** Windows is the tested platform; Linux is configured in CI but not yet verified; macOS is untested.

## Roadmap

- **Next: M6, a 3D DRAM mini array** on top of the stage 5–6 3D capabilities: measure the largest problem that fits in 32 GB and reproduce at least one adjacent-cell coupling or RowHammer transient case. Before it starts, a linear-solver callback prototype (MKL Pardiso through DEVSIM's solver callback, then out-of-core, with residual monitoring) to extend 3D capacity without modifying the engine.
- **Candidates after M5** (to be chosen): program sequences on whole strings (neighbour-cell program disturb), non-local WKB tunnelling (cylindrical curvature, gate-edge fields), hole tunnelling and trap occupancy for erase.
- **Open questions** under discussion: whether tool inputs above the 4 GiB memory estimate should be refused or run with fewer jobs; a function-calling schema variant without numeric range keywords; whether to guarantee density-gradient reverse-bias convergence; local mesh refinement at abrupt junction corners; calibrated short-channel targets; splitting large modules; reporting the recorded DEVSIM issues upstream.

The live plan is [docs/PLAN.md](docs/PLAN.md) (Korean).

## Documentation map

| Document | Content |
|---|---|
| [docs/guide/README.md](docs/guide/README.md) | User guide: walkthroughs and structure file reference (English; [Korean](docs/guide/README.ko.md)) |
| [docs/BRIEF.md](docs/BRIEF.md) | Goals, scope, stage criteria and design decisions with reasons |
| [docs/ARCH.md](docs/ARCH.md) | Code structure, data flow and module boundaries |
| [docs/PLAN.md](docs/PLAN.md) | Current work, next steps, open decisions |
| [docs/testing.md](docs/testing.md), [docs/testing-multicell.md](docs/testing-multicell.md) | Acceptance criteria and card definitions |
| [docs/research/](docs/research/) | Background studies: testing basis, multicell direction, engine needs, DEVSIM upstream findings |
| [docs/experiments/devsim-parallel.md](docs/experiments/devsim-parallel.md) | Threading, MKL, precision and process-parallel measurements |
| `src/opentcad/physics/*.md`, `src/opentcad/refsolver/derivation.md`, `src/opentcad/paosah/derivation.md` | Derivation notes and parameter sources per model |
| `src/opentcad/results/format.md` | Result file format specification |
| `src/opentcad/tools/tools.md` | Tool layer: inputs, error codes, cache, cost estimates |
| [CHANGELOG.md](CHANGELOG.md) | What exists now, by area |

Documents other than the README, the user guide and the project files are in Korean.

## Contributing, license and citation

Contributions are welcome — bug reports, structure files that fail, model derivations, documentation fixes. Read [CONTRIBUTING.md](CONTRIBUTING.md) first; it explains the setup, tests, the rule that every physics change comes with a derivation note, and the provenance rules for DEVSIM-derived code. Please follow the [Code of Conduct](CODE_OF_CONDUCT.md). Security issues: see [SECURITY.md](SECURITY.md).

**License.** Apache License 2.0 ([LICENSE](LICENSE)). Copyright "opentcad contributors". Parts of the physics layer and some tests are derived from DEVSIM, devsim_density_gradient and devsim_3dmos (all Apache-2.0); [NOTICE](NOTICE) lists them and each such file states its origin in its header.

**Acknowledgments.** opentcad stands on [DEVSIM](https://github.com/devsim/devsim) by DEVSIM LLC (the engine, and the physics scripts the model layer was rebuilt from) and on [Gmsh](https://gmsh.info/) for 3D meshing, as well as NumPy, SciPy, Matplotlib, pydantic and PyYAML.

**Citation.** If you use opentcad in published work, please cite the repository; [CITATION.cff](CITATION.cff) provides the metadata (GitHub shows a "Cite this repository" button). Please also cite DEVSIM.
