import numpy as np
import pytest
from ase import Atoms

import analysis.rmsd as rmsd


def test_kabsch_align_and_calc_rmsd():
    P = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]])
    Q = np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]])

    aligned = rmsd.kabsch_align(P - P.mean(axis=0), Q - Q.mean(axis=0))
    np.testing.assert_allclose(aligned, Q - Q.mean(axis=0), atol=1e-7)
    assert rmsd.calc_rmsd(P, Q) == pytest.approx(0.0, abs=1e-7)


def test_heavy_atom_and_backbone_indices(fixtures_dir, monkeypatch):
    atoms = Atoms('HCO')
    assert rmsd.get_heavy_atom_indices(atoms) == [1, 2]

    monkeypatch.setattr(rmsd.config, 'RMSD_BACKBONE_ONLY', False)
    assert rmsd.get_backbone_indices_from_pdb(fixtures_dir / 'backbone.pdb') == list(range(12))

    monkeypatch.setattr(rmsd.config, 'RMSD_BACKBONE_ONLY', True)
    assert rmsd.get_backbone_indices_from_pdb(fixtures_dir / 'backbone.pdb') == [1, 5, 9]
