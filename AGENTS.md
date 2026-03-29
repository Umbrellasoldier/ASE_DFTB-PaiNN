# Repository Guidelines

## Project Structure & Module Organization
`src/config/config.py` is the single runtime/config source. Add simulation stages under `src/simulation/` and post-processing tools under `src/analysis/`; keep shared logic in helpers like `calculators.py` and `settings.py`, not inside CLI `main()` blocks. Tests mirror the source tree in `tests/simulation/` and `tests/analysis/`, with fixtures in `tests/conftest.py`. `3ob-3-1/` stores DFTB assets. `test_dynamic/` and `test_minimize/` are legacy validation folders and should usually remain untouched.

## Build, Test, and Development Commands
From the repo root:

- `pytest`
- `pytest tests/simulation/`
- `pytest tests/analysis/`
- `pytest tests/simulation/test_calculators_helpers.py -k "test_name"`

From `src/` (required because DFTB+ writes temp files to the current working directory):

- `python config/config.py` checks config import.
- `python simulation/run_workflow.py`
- `python simulation/run_workflow.py --resume-dir ../output/..._workflow`
- `python analysis/analyze.py nvt <log> --skip 500`

There is no `Makefile` or `pyproject.toml`; use direct `python` and `pytest` commands.

## Coding Style & Naming Conventions
Use 4-space indentation, module docstrings, and `snake_case` for modules, functions, and variables. Reserve `UPPER_SNAKE_CASE` for constants in `src/config/config.py`. Keep runnable stage scripts named `run_<stage>.py`. Existing scripts bootstrap imports from `src/` with `sys.path`; follow that pattern when adding new CLIs. No formatter or linter config is checked in, so match surrounding style.

## Testing Guidelines
Name tests `test_*.py` and keep them beside the subsystem they cover. Prefer fast unit tests that mock DFTB+/PaiNN behavior instead of requiring external executables. `pytest.ini` limits discovery to `tests/`, and `tests/conftest.py` sets `MPLBACKEND=Agg` and injects `src/` into `sys.path`. No coverage threshold is configured.

## Commit & Pull Request Guidelines
Recent commits use short imperative subjects such as `Add harmonic frequency calculation and workflow integration`. Keep commit titles specific to one feature or module. PRs should note the affected stage or analysis tool, any `config.py` path changes, and the exact `pytest` command(s) run. Include plots only when analysis output or documentation visuals changed.

## Configuration & Output Notes
`src/config/config.py` contains machine-specific absolute paths for DFTB+, parameter sets, and PaiNN models, so avoid committing casual local edits. Generated data belongs under `output/` and is ignored by `.gitignore`, along with common trajectory files like `*.xyz` and `*.traj`.
