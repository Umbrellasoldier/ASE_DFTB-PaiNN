# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This is a **general-purpose semi-empirical + delta machine learning molecular dynamics framework** (PaiNN+DFTB3). Do NOT frame it as water-specific or restricted to specific molecular systems. The framework supports any system with available 3ob parameters.

Delta-learning MD simulation framework combining semi-empirical DFTB3+D3 (via DFTB+) with a PaiNN neural network correction (via SchNetPack). Built on ASE for molecular dynamics. See `README.md` for detailed physics parameters, verified experiment results, and per-analysis documentation.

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
python simulation/run_anneal.py [--input-file X] [--output-dir DIR]
python simulation/run_freq.py [--input-file X] [--output-dir DIR]
python simulation/run_ts.py [--input-file X] [--output-dir DIR]
python simulation/run_irc.py [--input-file X] [--eigenmode-file Y] [--output-dir DIR]
python simulation/run_workflow.py [--resume-dir DIR]

# Batch processing (from repo root or any directory — handles cwd internally)
python src/scripts/batch_ts_freq.py [--stages ts freq irc] [--start N] [--end N]
python src/scripts/batch_ts_freq.py --resume-batch output/YYYYMMDD/YYYYMMDD_HHMMSS_batch
python src/scripts/batch_ts_freq.py --input-dir /path/to/xyz --pattern "mol_*.xyz"
python src/scripts/batch_ts_freq.py --retry-with-anderson  # 三轮策略：Broyden → Broyden重试 → Anderson

# Run analysis (from src/ directory)
python analysis/analyze.py nve <log> [--skip N]
python analysis/analyze.py nvt <log> [--skip N]
python analysis/analyze.py npt <log> [--skip N]
python analysis/rdf.py <traj> [--skip 100]
python analysis/msd.py <traj> [--skip 100]
python analysis/vdos.py <traj> [--skip 100]
python analysis/hbond.py <traj> [--mode water|peptide]
python analysis/rmsd.py <traj> [--skip 100]
python analysis/rg.py <traj> [--skip 100]
python analysis/dihedrals.py <traj> [--skip 100]
python analysis/secondary_structure.py <traj> [--skip 100]
python analysis/convert.py <traj> [--format xyz|extxyz]
python analysis/freq.py <frequencies.csv> [--broadening 10] [--freq-max 4000]
python analysis/irc.py <irc_energies.csv> [--output-dir DIR]
```

## Architecture

### `src/config/config.py` — Single Source of Truth
All simulation parameters, paths, physical constants, and analysis settings live here. Exported via `from .config import *` in `__init__.py`. Key global switches: `USE_PAINN` (True=hybrid, False=pure DFTB3+D3), `SYSTEM_PERIODIC` (True=PBC+Ewald, False=vacuum), `DFTB_MIXER` (None=default Broyden, or `'Anderson { History = 20 }'` for SCC convergence issues).

The 3ob-3-1 parameter set supports 15 elements: H, C, N, O, S, F, P, Cl, Br, I, Na, K, Ca, Mg, Zn. `calculators.py` dynamically builds DFTB+ `MaxAngularMomentum` and `HubbardDerivs` blocks based on which elements are actually present in the structure.

### `src/simulation/` — MD Engines
- **`calculators.py`**: Factory functions for DFTB+, PaiNN, and hybrid (SumCalculator) calculators. Also provides `prepare_md_start()` which unifies three startup modes (fresh/restart/handoff), checkpoint save/load, output directory creation, and a `working_directory()` context manager for DFTB+ temp file isolation.
- **`run_*.py`**: One module per ensemble (minimize, nve, nvt, npt, anneal). Each exposes a `run_<stage>_stage()` entry point and a `main()` with argparse CLI.
- **`run_workflow.py`**: Orchestrates sequential stage execution with automatic inter-stage handoff and gate-based quality control. Stage order is validated — must follow `_STAGE_ORDER = ['minimize', 'ts', 'freq', 'irc', 'nve', 'nvt', 'npt']`. Non-MD stages (`minimize`, `ts`, `freq`, `irc`) always start fresh, require no checkpoint, and use the 4-argument call signature. TS and IRC produce `structure_file` (participate in handoff); freq does not (transparent bypass). In workflow mode, IRC automatically inherits the Dimer eigenmode log from the preceding `ts` stage.
- **`settings.py`**: Auto-generates `run_settings.txt` and `run_settings.json` snapshots per run for reproducibility. Workflow state tracked in `workflow_status.json` for resume support.

### `src/analysis/` — Post-Processing
Each analysis tool is a standalone CLI script that reads trajectory or log files and produces CSV + PNG output in timestamped directories:
- **`analyze.py`**: Parses structured log files (NVE/NVT/NPT) using regex patterns. Also provides `analyze_nve/nvt/npt()` functions called by `run_workflow.py` for gate evaluation.
- **`rdf/msd/vdos/hbond`**: Trajectory-based property calculations for water/periodic systems.
- **`rmsd/rg/dihedrals/secondary_structure`**: Peptide/macromolecule-specific analysis; require appropriate trajectory files.
- **`convert.py`**: Trajectory format conversion utility.
- **`irc.py`**: Plots IRC energy profile from `irc_energies.csv` output of `run_irc.py`.

### `src/scripts/` — Batch Utilities
- **`batch_ts_freq.py`**: Batch TS→freq→IRC workflow over a directory of `gen_*.xyz` files. Handles natural-sort ordering, per-structure subdirectories under a single timestamped batch directory, resume support (`--resume-batch`), and a summary CSV. Internally changes cwd to `src/` before each run to satisfy DFTB+ temp-file requirements. Supports `--retry-with-anderson` for three-round SCC convergence strategy (Broyden → Broyden retry → Anderson).

### Log Formats (parsed by `analyze.py`)
```
# NVE/NVT: Step: {step} | N: {n} | V: {vol} | T: {temp} K | Etot: {etot} eV | Epot: {epot} eV | Ekin: {ekin} eV
# NPT:     Step: {step} | N: {n} | P: {pres} bar | T: {temp} K | V: {vol} Å³ | Etot: ... | Epot: ... | Ekin: ...
```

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
- **Output isolation**: Every run creates a timestamped directory under `output/YYYYMMDD/` (`YYYYMMDD_HHMMSS_<task>/`).
- **NPT is experimental**: The PaiNN delta model lacks stress tensor training. Its garbage stress output is summed with DFTB stress in SumCalculator, causing pressure sign inversion and thermal explosion. NPT requires a stress-trained model to be production-ready.
- **Working directory matters**: DFTB+ writes temporary `.hsd`/`.out` files to the process cwd. The `working_directory()` context manager in `calculators.py` ensures these land in the output directory, not the repo root.

## Documentation Guidelines

- When writing README or documentation text, avoid unsubstantiated claims, speculative language, or overconfident assertions (e.g., 'systematic bias', 'linear scaling') unless directly supported by data in the repository.
- When asked to update or edit README.md, focus on accuracy and objectivity. Cross-check claims against actual output data and config files in the repository before writing.

## Environment

Primary languages: Python for code, Markdown for documentation. Project uses DFTB+ for simulations. Environment is CentOS 8 (HPC). Use `wkhtmltopdf` for PDF generation (weasyprint and Playwright are not available).

## Dependencies

Python environment: conda `ase_painn`. Key packages: ASE, DFTB+, SchNetPack, PyTorch, NumPy, Matplotlib, SciPy, pytest.
