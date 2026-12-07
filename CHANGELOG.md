# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project intends to follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html) once it makes releases. Until the first release, the version stays `0.0.1` and everything is listed under "Unreleased".

## [Unreleased]

This section summarises what exists now, by area. Acceptance criteria and measured results are in [docs/testing.md](docs/testing.md), [docs/testing-multicell.md](docs/testing-multicell.md) and [docs/research/multicell.md](docs/research/multicell.md).

### Added

#### Engine and environment
- DEVSIM 2.12.0 (pinned, unmodified) loaded through `opentcad.engine`, with the MKL math libraries on Windows and Linux, extended (float128) precision for verification runs, and per-run thread control (MKL one thread for 1D/2D; MKL CBWR for 3D).
- Python 3.12 environment managed by uv (`pyproject.toml`, `uv.lock`).

#### Structure and mesh
- One YAML structure format for 1D, 2D (Cartesian and cylindrical) and 3D, with lengths carrying units and rejection of invalid input before solving (`sim check`).
- 1D/2D meshes from DEVSIM's mesher with explicit node lines; 3D meshes with Gmsh 4.15.2 by extruding a 2D cross-section (Kuhn-ordered tetrahedra) or by a tensor box mesh for GAA nanosheets and FinFETs; geometry identity checks on every mesh.
- Fixed charge boxes in insulators, Si3N4 material, cylindrical node volumes computed with the Pappus theorem.
- NAND string generator (`opentcad.multicell.string`, `patterns`) and example writer `examples/multicell/make_strings.py`.

#### Physics
- Owned model catalog with derivation notes: Poisson, electron and hole continuity (edge and element forms), SRH, constant, Klaassen and Philips surface mobility, Philips velocity saturation (original and full-Jacobian), Slotboom bandgap narrowing, Fermi–Dirac statistics (Joyce–Dixon), van Overstraeten–de Man impact ionization, electron density gradient, local Fowler–Nordheim tunnelling.
- Model combination rules checked before assembly.

#### Running
- Bias ramps with step halving and retry limits, per-attempt solver log, NaN-solution guard.
- Gate sweeps, cell reads by target solving (bracketing and secant) with optional read-voltage currents, and quasi-static program / erase / retain / read sequences with decade checkpoints.
- Floating-body restart for cylindrical cells and stepped pass-WL ramp for strings.
- `sim batch`: process-pool batches with core and memory budgets, largest-first scheduling, dynamic thread sharing, byte-identical results across jobs and threads.

#### Results and reports
- Common run-folder format (`run.json`, `.17g` CSV, NumPy npz fields, solver log) and `opentcad.results.load_run` reader.
- Extraction of V_th (constant current), SS, DIBL, Ion/Ioff, g_m mobility; batch extraction for L sweeps, model comparison, width comparison, nano devices, trapped charge, interference, patterns and read checks.
- Single-file offline `report.html` for runs and batches (SVG figures as data URIs, no JavaScript).

#### Verification
- Independent 1D reference solver and long-channel Pao–Sah solver (NumPy/SciPy only).
- Verification cards for every run and batch: S1 (diode), S3 (MOSFET), S4 (short channel, model on/off), S5 (3D vs 2D × width), S6 (nano devices), SM1–SM5 (multicell), with pass, fail, unjudged, not-applicable and warning states and documented exit codes.
- Default test suite (about 2,200 tests) plus `slow` and `meshcheck` acceptance tests for every stage and milestone.

#### Tool interface
- `sim tool` and `opentcad.tools`: `describe`, `evaluate_interference`, `evaluate_pattern` with a committed JSON Schema, one-line JSON envelopes, input errors before simulation, and a content-addressed result cache.
- Deterministic example agent `examples/agent/scripted_agent.py`.

#### Documentation and project files
- English README with a full Korean version, user guide with walkthroughs (English and Korean), contributing guide, code of conduct, security policy, citation metadata, issue and pull request templates, and a CI workflow for Windows and Linux.
