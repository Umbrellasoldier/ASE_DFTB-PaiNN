import os
import sys
from pathlib import Path

import pytest
from ase import Atoms

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / 'src'
ANALYSIS = SRC / 'analysis'
for path in (SRC, ANALYSIS):
    path_str = str(path)
    if path_str not in sys.path:
        sys.path.insert(0, path_str)

os.environ.setdefault('MPLBACKEND', 'Agg')


@pytest.fixture
def fixtures_dir():
    return Path(__file__).resolve().parent / 'fixtures'


@pytest.fixture
def sample_atoms():
    atoms = Atoms('H2', positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]])
    atoms.set_cell([12.0, 13.0, 14.0])
    atoms.set_pbc([True, True, True])
    atoms.set_velocities([[0.1, 0.2, 0.3], [-0.1, -0.2, -0.3]])
    return atoms
