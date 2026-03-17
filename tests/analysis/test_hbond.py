from ase import Atoms

import analysis.hbond as hbond


def test_count_hbonds_frame_water_mode_counts_current_geometry_rule():
    atoms = Atoms('OHO', positions=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-2.0, 0.0, 0.0]])
    atoms.set_cell([20.0, 20.0, 20.0])
    atoms.set_pbc([False, False, False])

    assert hbond.count_hbonds_frame(atoms, oo_cutoff=3.5, angle_cutoff_deg=30.0) == 1


def test_count_hbonds_frame_peptide_mode_enables_nitrogen_donors():
    atoms = Atoms('NHO', positions=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-2.0, 0.0, 0.0]])
    atoms.set_cell([20.0, 20.0, 20.0])
    atoms.set_pbc([False, False, False])

    assert hbond.count_hbonds_frame(atoms, 3.5, 30.0) == 0
    assert hbond.count_hbonds_frame(
        atoms,
        3.5,
        30.0,
        donor_elems=('O', 'N'),
        acceptor_elems=('O', 'N'),
    ) == 1
