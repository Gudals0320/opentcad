# Contributing to opentcad

Thank you for considering a contribution. Bug reports, structure files that fail, physics derivations, new verification cards and documentation fixes are all welcome. This file explains how the project is set up and the few rules that keep its results trustworthy.

> **한국어 안내.** 이 저장소의 문서·주석·커밋 메시지는 한국어가 관례입니다(식별자와 기술 용어는 원문). 영어로 보내는 이슈와 PR도 환영합니다. 아래 규칙은 언어와 관계없이 같습니다.

## Ways to contribute

- **Report a problem**: open an issue with the bug report form. Attach the structure file, the exact command, the console output and, if possible, `run.json`, `solver_log.csv` and `verify.json` from the run folder (remove the host name in `run.json` if you prefer).
- **Propose a feature or model**: open a feature request first, so scope and verification can be agreed before code is written. The project's scope and non-goals are in [docs/BRIEF.md](docs/BRIEF.md).
- **Improve documentation**: the README and user guide exist in English and Korean; please update both, or say in the PR which one you could not update.
- **Security issues**: do not open a public issue; see [SECURITY.md](SECURITY.md).

## Development setup

```bash
git clone https://github.com/Gudals0320/opentcad.git
cd opentcad
uv sync
uv run pytest
```

- Python 3.12 and [uv](https://docs.astral.sh/uv/) are required. The environment is defined by `pyproject.toml` and `uv.lock`.
- The default test suite runs in parallel and takes one to a few minutes depending on the machine. Some tests fetch the original DEVSIM sources with `git` into the temp folder on first use (see the README, "Testing").
- Acceptance tests for full reference devices are marked `slow` or `meshcheck` and can take hours. Run the ones related to your change with `uv run pytest -m slow -n 0 <path>`; you do not need to run all of them.

## Project rules

These rules come from the project's working agreements (`AGENTS.md`) and apply to every change.

1. **The engine is DEVSIM 2.12.0, pinned and unmodified.** Load it with `opentcad.engine.load_devsim()`, never with a bare `import devsim` in new modules. Engine defects are worked around in opentcad and recorded in `docs/research/devsim-upstream.md`.
2. **Physics and numerical methods come with a derivation note.** If you add or change a physics model or a numerical method, update the Markdown note next to the code (`src/opentcad/physics/<model>.md`, `src/opentcad/refsolver/derivation.md`, …) with the derivation and parameter sources, and make code comments point to the note's equation numbers.
3. **Independent references stay independent.** `src/opentcad/refsolver/` and `src/opentcad/paosah/` import only NumPy, SciPy and the standard library — never DEVSIM and never other opentcad modules. `tests/test_smoke.py` checks the module boundaries.
4. **DEVSIM-derived code keeps its provenance.** If you copy or adapt code from DEVSIM or its companion repositories (Apache-2.0), put the origin at the top of the file (original path, DEVSIM version or commit, Apache-2.0) and add an entry to [NOTICE](NOTICE).
5. **Units.** Internally cm, s, V, K (DEVSIM convention). Lengths in structure YAML carry a unit (`20 nm`).
6. **Results do not change silently.** Many tests compare result files byte for byte. If your change alters numbers on purpose, say so in the PR, explain why, and update the affected baselines in the same PR.
7. **Run outputs are not committed.** `runs/` is ignored; keep generated folders out of commits.
8. **Dependencies.** Adding a dependency or changing a version changes `uv.lock`. Please open an issue to discuss it first.
9. **New verification.** A new card needs a written definition (what, method, limit) in `docs/testing.md` or `docs/testing-multicell.md` and a test named after its ID (`test_S3_1_*` style).

## Commit messages and pull requests

The history uses short Korean commit messages in the form `<area>: <what changed>`, for example `물리: ...` (physics), `시험: ...` (tests), `문서: ...` (docs), `결과: ...` (results), `검증: ...` (verification), `리포트: ...` (report). English messages in the same form (`docs: ...`, `physics: ...`) are welcome.

A pull request should:

- describe what changes for users and why;
- list the tests you ran (`uv run pytest`, plus any `slow` tests relevant to the change) and their results;
- keep unrelated changes out;
- update the README and user guide (both languages where possible) if user-visible behaviour changes.

The design documents `docs/BRIEF.md`, `docs/ARCH.md` and `docs/PLAN.md` are maintained by the maintainers; if your change affects them, describe the needed change in the PR and a maintainer will update them.

## License of contributions

opentcad is licensed under the Apache License 2.0. By submitting a contribution you agree that it is licensed under the same terms (Apache-2.0, section 5). Copyright is recorded collectively as "opentcad contributors".

## Code of conduct

Everyone taking part is expected to follow the [Code of Conduct](CODE_OF_CONDUCT.md).
