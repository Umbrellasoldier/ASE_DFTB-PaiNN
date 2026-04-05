# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This is a **general-purpose semi-empirical + delta machine learning molecular dynamics framework** (PaiNN+DFTB3). Do NOT frame it as water-specific or restricted to specific molecular systems. The framework supports any system with available 3ob parameters.

Delta-learning MD simulation framework combining semi-empirical DFTB3+D3 (via DFTB+) with a PaiNN neural network correction (via SchNetPack). Built on ASE for molecular dynamics. See `README.md` for detailed physics parameters, verified experiment results, and per-analysis documentation.

## Common Commands

```bash
# Activate environment (required before any command)
conda activate ase_painn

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

python src/scripts/batch_conformer_ts.py                    # 自动并行，早停策略
python src/scripts/batch_conformer_ts.py --samples 0-10 --max-conformers 5 --jobs 8

# Dataset generation (batch DFTB3+D3 single-point → SchNetPack .db)
python src/scripts/batch_dataset_gen.py --input-dir xyz_output/             # XYZ 目录
python src/scripts/batch_dataset_gen.py --input-pkl structure/samples_all.pkl  # PKL 文件
python src/scripts/batch_dataset_gen.py --input-traj trajectory.traj --start 0 --end 100
python src/scripts/batch_dataset_gen.py --input-dir xyz/ --format db+extxyz --jobs 6
python src/scripts/batch_dataset_gen.py --resume-batch output/.../dataset   # 续跑
python src/scripts/batch_dataset_gen.py --resume-batch output/.../dataset --retry-errors

# Batch output structure
# output/YYYYMMDD/YYYYMMDD_HHMMSS_batch/batch_summary.csv    — one row per structure
# output/YYYYMMDD/YYYYMMDD_HHMMSS_batch/batch_status.json    — timing, config, resume state
# output/YYYYMMDD/YYYYMMDD_HHMMSS_batch/analysis_report.md   — manually generated analysis

# Monitor running batch
# ps aux | grep batch                                          — check if batch process is alive
# wc -l output/.../batch_summary.csv                           — count completed samples
# tail -f output/.../sample_NNNN/.../run_ts.log                — watch active workflow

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
- **`calculators.py`**: Factory functions for DFTB+, PaiNN, and hybrid (SumCalculator) calculators. Calculator stack: `Dftb(SCC, ThirdOrder, HubbardDerivs, MaxAngularMomentum)` → wrapped in `DFTD3(damping='bj')` → if `USE_PAINN`: `SumCalculator([dftb_d3, SpkCalculator(PaiNN)])`. Also provides `prepare_md_start()` which unifies three startup modes (fresh/restart/handoff) and returns `{'start_mode', 'restart_step', 'handoff_source_step', 'source_checkpoint'}`. Other utilities: checkpoint save/load, output directory creation, `working_directory()` context manager for DFTB+ temp file isolation, and `resolve_path()` for finding files across multiple base directories.
- **`run_*.py`**: One module per ensemble/task (minimize, nve, nvt, npt, anneal, freq, ts, irc). Each exposes a `run_<stage>_stage()` entry point and a `main()` with argparse CLI.
- **`run_workflow.py`**: Orchestrates sequential stage execution with automatic inter-stage handoff and gate-based quality control. Stage order is validated — must follow `_STAGE_ORDER = ['minimize', 'ts', 'freq', 'irc', 'nve', 'nvt', 'npt']`. Default `WORKFLOW_STAGES = ['ts', 'freq', 'irc']` (not the full pipeline). Two call signatures:
  - **Non-MD stages** (minimize, ts, freq, irc): `run_<stage>_stage(input_file, output_dir, show_guidance, environment)` — always start fresh, no checkpoint.
  - **MD stages** (nve, nvt, npt): adds `restart_from`, `handoff_from`, `checkpoint_file` (7-arg signature) — support restart/handoff.
  
  TS and IRC produce `structure_file` (participate in handoff); freq does not (transparent bypass). IRC automatically inherits the Dimer eigenmode log from the preceding `ts` stage. Quality gates run after each stage — see Key Design Decisions for gate criteria.
- **`settings.py`**: Reproducibility layer. Key API: `managed_settings_snapshot()` context manager auto-tracks timing and success/failure, `collect_environment_summary()` captures Python/DFTB+/PaiNN paths and thread counts. Writes `run_settings.txt` + `run_settings.json` per run. Workflow state tracked in `workflow_status.json` for resume support.

### `src/analysis/` — Post-Processing
Each analysis tool is a standalone CLI script that reads trajectory or log files and produces CSV + PNG output in timestamped directories:
- **`analyze.py`**: Parses structured log files (NVE/NVT/NPT) using regex patterns. Also provides `analyze_nve/nvt/npt()` functions called by `run_workflow.py` for gate evaluation.
- **`rdf/msd/vdos/hbond`**: Trajectory-based property calculations for water/periodic systems.
- **`rmsd/rg/dihedrals/secondary_structure`**: Peptide/macromolecule-specific analysis; require appropriate trajectory files.
- **`convert.py`**: Trajectory format conversion utility.
- **`irc.py`**: Plots IRC energy profile from `irc_energies.csv` output of `run_irc.py`.

### `src/scripts/` — Batch Utilities
- **`batch_ts_freq.py`**: Batch TS→freq→IRC workflow over a directory of `gen_*.xyz` files. Handles natural-sort ordering, per-structure subdirectories under a single timestamped batch directory, resume support (`--resume-batch`), and a summary CSV. Internally changes cwd to `src/` before each run to satisfy DFTB+ temp-file requirements. Supports `--retry-with-anderson` for three-round SCC convergence strategy (Broyden → Broyden retry → Anderson).
- **`batch_conformer_ts.py`**: Processes conformers from `samples_all.pkl` with early stopping strategy. For each sample, tests conformers sequentially until finding a valid first-order TS (converged + exactly 1 imaginary frequency), then skips remaining conformers. Supports automatic sample-level parallelism (default: CPU cores / 3, max 16 workers). Progress bar via tqdm. Output: one row per sample in `batch_summary.csv` showing which conformer succeeded.
- **`batch_dataset_gen.py`**: Batch DFTB3+D3 single-point calculations for generating delta-MLFF training data. Three input modes: XYZ directory, ASE trajectory, PyG PKL. Outputs SchNetPack-compatible ASE `.db` (fields: `energy_low`, `forces_low`) and/or extended XYZ. Supports joblib parallelism, resume (`--resume-batch`), retry (`--retry-errors`), and Anderson mixer fallback. See `docs/batch_dataset_gen_guide.md` for full usage.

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
Tests live in `tests/` (configured in `pytest.ini`). `conftest.py` adds both `src/` and `src/analysis/` to sys.path, sets `MPLBACKEND=Agg`, and provides fixtures (`sample_atoms` = H₂ with PBC+velocities, `fixtures_dir` → `tests/fixtures/`). Tests mock heavy dependencies (DFTB+, PaiNN) via monkeypatching (fake `Dftb`, `DFTD3`, `SpkCalculator`, `torch`) for fast unit testing — never invoke real executables. No coverage threshold configured. Test files in `tests/fixtures/` include sample NVE/NVT/NPT logs and PDB topology.

### Legacy Scripts
`test_minimize/` and `test_dynamic/` contain historical validation scripts — preserved but not maintained. Do not modify these.

### `docs/` — Research Documentation
Candidate system survey documents and literature reviews. Reference material only — not part of the simulation framework.

## Key Design Decisions

- **Checkpoint/handoff system**: `save_checkpoint()` persists positions/velocities/cell as pickle. `RESTART_FROM` resumes same-stage; `*_HANDOFF_FROM` passes state between stages. Do not mix these — `RESTART_FROM` is only for same-stage restart.
- **Output isolation**: Every run creates a timestamped directory under `output/YYYYMMDD/` (`YYYYMMDD_HHMMSS_<task>/`). The `output/` directory and common MD file types (`*.xyz`, `*.traj`, `*.log`, `*.out`) are git-ignored.
- **NPT is experimental**: The PaiNN delta model lacks stress tensor training. Its garbage stress output is summed with DFTB stress in SumCalculator, causing pressure sign inversion and thermal explosion. NPT requires a stress-trained model to be production-ready.
- **Workflow quality gates**: Each stage has a pass/fail gate evaluated before proceeding: `minimize` → output file exists; `ts` → converged + negative curvature + structure exists; `freq` → imaginary modes ≤ `WORKFLOW_FREQ_MAX_IMAGINARY_MODES` (default 1); `irc` → both directions converged; `nve` → R=std(Etot)/std(Ekin) < `WORKFLOW_NVE_MAX_R` (1e-3); `nvt` → temp deviation < `WORKFLOW_NVT_MAX_TEMP_DEVIATION_RATIO` (10%). Gate thresholds are configurable in `config.py`.
- **Working directory matters**: DFTB+ writes temp files to cwd. Simulation scripts must run from `src/`; batch scripts handle this internally. The `working_directory()` context manager in `calculators.py` redirects temp files to the output directory.
- **Config contains machine-specific paths**: `src/config/config.py` has absolute paths for DFTB+, parameter sets, and PaiNN models. Avoid committing casual local edits to these paths.
- **SCC convergence fallback**: `DFTB_MIXER` (default `None` = Broyden) can be set to `'Anderson { History = 20 }'` for systems with SCC convergence issues. `batch_ts_freq.py --retry-with-anderson` implements a three-round strategy: Broyden → Broyden retry → Anderson.
- **Batch parallelism**: On 24-core nodes (2×12 Xeon E5-2680v3) with `OMP_NUM_THREADS=4`, use `--jobs 6` (6×4=24 threads = physical cores). Do NOT use `--jobs 16` — causes 2.7× thread oversubscription and severe performance degradation (~5× slower per workflow).
- **PyG version workaround**: `samples_all.pkl` was saved with an older PyTorch Geometric version. Access attributes via `data[i].__dict__['pos']` instead of `data[i].pos` to avoid "created by older version of PyG" RuntimeError. The `idx` field in each sample maps to the original `gen_NNNN` numbering; sequential `sample_NNNN` indices diverge from `idx` after gaps in the original sequence.

## Coding Style

Use 4-space indentation, module docstrings, and `snake_case` for modules, functions, and variables. Reserve `UPPER_SNAKE_CASE` for constants in `src/config/config.py`. Keep runnable stage scripts named `run_<stage>.py`. No formatter or linter config is checked in — match surrounding style. Commit messages use short imperative subjects scoped to one feature or module (e.g., `Add harmonic frequency calculation and workflow integration`).

## Documentation & Writing Guidelines

- When writing README or documentation, avoid unsubstantiated claims or speculative language unless directly supported by data in the repository. Cross-check claims against actual output data and config files before writing. If uncertain, use hedging language.
- Do not add references to models, methods, or components unless they are explicitly present in the codebase or requested by the user.
- When researching literature or DOIs, always verify each DOI resolves correctly before including it. Never fabricate or guess DOIs.

## Environment & Dependencies

- CentOS 8 (HPC), Python via conda `ase_painn`. Key packages: ASE, DFTB+, SchNetPack, PyTorch, NumPy, Matplotlib, SciPy, pytest.
- No `Makefile` or `pyproject.toml` — use direct `python` and `pytest` commands.
- Use `wkhtmltopdf` for PDF generation (weasyprint and Playwright are not available).
- `AGENTS.md` in repo root mirrors a subset of these conventions for other AI tools.

## Project Context

- This project uses the full 3ob DFTB parameter set. Do not restrict or hardcode element lists unless explicitly told to. Always check existing config files for the actual supported elements.

## Workflow Preferences

- When a task involves both planning and execution (e.g., benchmarks, restructuring), prioritize executing at least a minimal working version rather than only producing plans. Ask the user before spending extensive time in plan mode.
