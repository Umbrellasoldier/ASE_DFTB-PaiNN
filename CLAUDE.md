# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Delta-learning MD simulation framework combining semi-empirical DFTB3+D3 (via DFTB+) with a PaiNN neural network correction (via SchNetPack). Built on ASE for molecular dynamics of water systems.

## Common Commands

```bash
# Run tests (from repo root)
pytest                    # all tests
pytest tests/simulation/  # simulation tests only
pytest tests/analysis/    # analysis tests only
pytest tests/simulation/test_calculators_helpers.py -k "test_name"  # single test

# Run simulations (from src/ directory)
cd src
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
All simulation parameters, paths, physical constants, and analysis settings live here. Exported via `from .config import *` in `__init__.py`. Organized into 13 sections: global flags, paths, parallelism, DFTB3/D3 method params, checkpoint/restart, workflow, and per-ensemble (minimize/NVE/NVT/NPT/anneal) + analysis parameters.

### `src/simulation/` — MD Engines
- **`calculators.py`**: Factory functions for DFTB+, PaiNN, and hybrid (SumCalculator) calculators. Also handles checkpoint save/load, cross-stage handoff, output directory creation, and environment setup.
- **`run_*.py`**: One module per ensemble (minimize, nve, nvt, npt, anneal). Each exposes a `run_<stage>_stage()` entry point and a `main()` with argparse CLI.
- **`run_workflow.py`**: Orchestrates sequential stage execution (minimize→nve→nvt→npt) with automatic inter-stage handoff and gate-based quality control (NVE energy conservation R < 1e-3, NVT temperature stability ±10%).
- **`settings.py`**: Saves `run_settings.txt` snapshots and `workflow_status.json` for run reproducibility and resume.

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
Tests live in `tests/` (configured in `pytest.ini`). `conftest.py` sets up `sys.path` and provides fixtures (`sample_atoms`, `fixtures_dir`). Tests mock heavy dependencies (DFTB+, PaiNN) for fast unit testing.

### Legacy Scripts
`test_minimize/` and `test_dynamic/` contain historical validation scripts — preserved but not maintained. Do not modify these.

## Key Design Decisions

- **Checkpoint/handoff system**: `save_checkpoint()` persists positions/velocities/cell as pickle. `RESTART_FROM` resumes same-stage; `*_HANDOFF_FROM` passes state between stages.
- **Output isolation**: Every run creates a timestamped directory under `output/` (`YYYYMMDD_HHMMSS_<task>/`).
- **NPT is experimental**: The PaiNN model lacks stress tensor training, making NPT pressure unreliable.
- **Element-aware DFTB+ input**: `calculators.py` dynamically builds Hubbard derivatives and angular momentum blocks based on which elements (H/C/N/O/S) are present in the system.

## Dependencies

Python environment: conda `ase_painn`. Key packages: ASE, DFTB+, SchNetPack, PyTorch, NumPy, Matplotlib, SciPy, pytest.
