# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Delta-learning MD simulation framework combining semi-empirical DFTB3+D3 (via DFTB+) with a PaiNN neural network correction (via SchNetPack). Built on ASE for molecular dynamics of water systems. See `README.md` for detailed physics parameters, verified experiment results, and per-analysis documentation.

## Common Commands

```bash
# Run tests (from repo root)
pytest                    # all tests
pytest tests/simulation/  # simulation tests only
pytest tests/analysis/    # analysis tests only
pytest tests/simulation/test_calculators_helpers.py -k "test_name"  # single test

# Validate config (from src/ directory)
cd src
python config/config.py   # prints "配置加载正常" if OK

# Run simulations (MUST run from src/ — DFTB+ writes temp files to cwd)
python simulation/run_minimize.py [--input-file X] [--output-dir DIR]
python simulation/run_nve.py [--input-file X] [--output-dir DIR]
python simulation/run_nvt.py [--input-file X] [--output-dir DIR]
python simulation/run_npt.py [--input-file X] [--output-dir DIR]
python simulation/run_workflow.py [--resume-dir DIR]

# Run analysis (from src/ directory)
python analysis/analyze.py nve <log> [--skip N]
python analysis/rdf.py <traj> [--skip 100]
python analysis/msd.py <traj> [--skip 100]
python analysis/hbond.py <traj> [--mode water|peptide]
```

## Architecture

### `src/config/config.py` — Single Source of Truth
All simulation parameters, paths, physical constants, and analysis settings live here. Exported via `from .config import *` in `__init__.py`. Key global switches: `USE_PAINN` (True=hybrid, False=pure DFTB3+D3), `SYSTEM_PERIODIC` (True=PBC+Ewald, False=vacuum).

### `src/simulation/` — MD Engines
- **`calculators.py`**: Factory functions for DFTB+, PaiNN, and hybrid (SumCalculator) calculators. Dynamically builds DFTB+ input blocks (Hubbard derivatives, angular momentum) based on which elements (H/C/N/O/S) are present. Also provides `prepare_md_start()` which unifies three startup modes (fresh/restart/handoff), checkpoint save/load, output directory creation, and a `working_directory()` context manager for DFTB+ temp file isolation.
- **`run_*.py`**: One module per ensemble (minimize, nve, nvt, npt, anneal). Each exposes a `run_<stage>_stage()` entry point and a `main()` with argparse CLI.
- **`run_workflow.py`**: Orchestrates sequential stage execution (minimize→nve→nvt→npt) with automatic inter-stage handoff and gate-based quality control (NVE energy conservation R < 1e-3, NVT temperature stability ±10%). Stage order is validated — must follow the fixed ordering.
- **`settings.py`**: Auto-generates `run_settings.txt` and `run_settings.json` snapshots per run for reproducibility. Workflow state tracked in `workflow_status.json` for resume support.

### `src/analysis/` — Post-Processing
Each analysis tool (rdf, msd, vdos, hbond, rmsd, dihedrals, rg, secondary_structure) is a standalone CLI script that reads trajectory files and produces CSV + PNG output in timestamped directories.

### Import Convention
All `src/` modules resolve imports via sys.path manipulation:
```python
_src_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _src_dir)
import config
from simulation.calculators import create_hybrid_calculator
```

### Test Suite
Tests live in `tests/` (configured in `pytest.ini`). `conftest.py` adds both `src/` and `src/analysis/` to sys.path, sets `MPLBACKEND=Agg`, and provides fixtures (`sample_atoms`, `fixtures_dir`). Tests mock heavy dependencies (DFTB+, PaiNN) for fast unit testing — test files in `tests/fixtures/`.

### Legacy Scripts
`test_minimize/` and `test_dynamic/` contain historical validation scripts — preserved but not maintained. Do not modify these.

## Key Design Decisions

- **Checkpoint/handoff system**: `save_checkpoint()` persists positions/velocities/cell as pickle. `RESTART_FROM` resumes same-stage; `*_HANDOFF_FROM` passes state between stages. Do not mix these — `RESTART_FROM` is only for same-stage restart.
- **Output isolation**: Every run creates a timestamped directory under `output/` (`YYYYMMDD_HHMMSS_<task>/`).
- **NPT is experimental**: The PaiNN delta model lacks stress tensor training. Its garbage stress output is summed with DFTB stress in SumCalculator, causing pressure sign inversion and thermal explosion. NPT requires a stress-trained model to be production-ready.
- **Working directory matters**: DFTB+ writes temporary `.hsd`/`.out` files to the process cwd. The `working_directory()` context manager in `calculators.py` ensures these land in the output directory, not the repo root.

## Dependencies

Python environment: conda `ase_painn`. Key packages: ASE, DFTB+, SchNetPack, PyTorch, NumPy, Matplotlib, SciPy, pytest.
