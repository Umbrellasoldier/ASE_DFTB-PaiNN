import numpy as np
import pytest
from ase.io import read

import analysis.dihedrals as dihedrals


def test_dihedral_returns_expected_angle():
    angle = dihedrals.dihedral(
        np.array([1.0, 0.0, 0.0]),
        np.array([0.0, 0.0, 0.0]),
        np.array([0.0, 1.0, 0.0]),
        np.array([0.0, 1.0, 1.0]),
    )
    assert abs(angle) == pytest.approx(90.0)


def test_parse_backbone_and_compute_phi_psi(fixtures_dir):
    pdb_file = fixtures_dir / 'backbone.pdb'
    residues = dihedrals.parse_backbone_from_pdb(pdb_file)
    assert len(residues) == 3
    assert residues[1]['resid'] == 2
    assert residues[1]['N'] == 4
    assert residues[1]['CA'] == 5
    assert residues[1]['C'] == 6

    atoms = read(str(pdb_file))
    pos = atoms.get_positions()
    angles = dihedrals.compute_phi_psi(pos, residues)
    expected_phi = dihedrals.dihedral(pos[2], pos[4], pos[5], pos[6])
    expected_psi = dihedrals.dihedral(pos[4], pos[5], pos[6], pos[8])
    assert len(angles) == 1
    assert angles[0][0] == 1
    assert angles[0][1] == pytest.approx(expected_phi)
    assert angles[0][2] == pytest.approx(expected_psi)
