import numpy as np
import pytest
from ase import Atoms
from ase.io import read

import analysis.rg as rg


def test_calc_rg_and_get_ca_indices(fixtures_dir):
    atoms = Atoms('H2', positions=[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    assert rg.calc_rg(atoms) == pytest.approx(1.0)
    assert rg.get_ca_indices(fixtures_dir / 'backbone.pdb') == [1, 5, 9]


def test_calc_ree_with_topology_and_fallback(fixtures_dir):
    atoms = read(str(fixtures_dir / 'backbone.pdb'))
    expected = np.linalg.norm(atoms.get_positions()[9] - atoms.get_positions()[1])
    assert rg.calc_ree(atoms, topology=fixtures_dir / 'backbone.pdb') == pytest.approx(expected)

    fallback_atoms = Atoms('HCHC', positions=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [4.0, 0.0, 0.0]])
    assert rg.calc_ree(fallback_atoms) == pytest.approx(3.0)
