# Security policy

## Supported versions

opentcad is pre-release (`0.0.1`). Only the latest commit on the `main` branch is supported; fixes are not backported.

## Reporting a vulnerability

Please do **not** report security problems in public issues, pull requests or discussions.

Use GitHub's private vulnerability reporting: open the repository's **Security** tab and choose **Report a vulnerability** (direct link: <https://github.com/Gudals0320/opentcad/security/advisories/new>). The report is visible only to the maintainers. Please include:

- what the problem is and where (file, function, command);
- how to reproduce it (a minimal structure file, batch list or tool input, and the command);
- what an attacker could achieve;
- the opentcad commit and your platform.

You should receive an acknowledgement within a week. We will work with you on a fix and a coordinated disclosure, and credit you in the advisory unless you prefer otherwise.

## Scope notes

opentcad is a local command-line simulator. Things that are in scope include, for example:

- a structure file, batch list or `sim tool` JSON input that makes opentcad read or write files outside the intended input and output folders, or execute code;
- unsafe handling of run folders or the `sim tool` cache (`<out>/_tools/`).

Structure files and batch lists are parsed with PyYAML's safe loader. Python scripts you run yourself (for example `examples/multicell/make_strings.py` or `examples/agent/scripted_agent.py`) execute with your permissions by design. Problems in DEVSIM, Gmsh or other dependencies should be reported to those projects; tell us too if opentcad's use of them makes the problem exploitable.
