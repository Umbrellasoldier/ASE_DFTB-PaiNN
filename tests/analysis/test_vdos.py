import numpy as np
from ase import Atoms

import analysis.vdos as vdos


def test_compute_vacf_for_constant_velocities():
    frames = []
    for _ in range(4):
        atoms = Atoms('H2', positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.7]])
        atoms.set_velocities([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
        frames.append(atoms)

    vacf = vdos.compute_vacf(frames, max_lag=3)
    np.testing.assert_allclose(vacf, np.ones(3))
