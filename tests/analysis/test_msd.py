import numpy as np
import pytest
from ase import Atoms

import analysis.msd as msd


def test_unwrap_trajectory_handles_pbc_crossing():
    frames = []
    for x in [0.9, 0.1, 0.3]:
        atoms = Atoms('H', positions=[[x, 0.0, 0.0]], cell=[1.0, 1.0, 1.0], pbc=[True, True, True])
        atoms.set_velocities([[0.0, 0.0, 0.0]])
        frames.append(atoms)

    unwrapped, symbols = msd.unwrap_trajectory(frames)
    assert symbols == ['H']
    np.testing.assert_allclose(unwrapped[:, 0, 0], np.array([0.9, 1.1, 1.3]))


def test_compute_msd_and_fit_diffusion():
    unwrapped = np.array(
        [
            [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0]],
        ]
    )
    lags, msd_dict = msd.compute_msd(unwrapped, ['H', 'O'], max_lag=3)
    assert lags.tolist() == [1, 2]
    np.testing.assert_allclose(msd_dict['H'], np.array([1.0, 4.0]))
    np.testing.assert_allclose(msd_dict['O'], np.array([1.0, 4.0]))

    D, slope, intercept = msd.fit_diffusion(np.array([1, 2, 3, 4]), np.array([6.0, 12.0, 18.0, 24.0]), timestep_fs=1.0)
    assert slope == pytest.approx(6.0)
    assert D == pytest.approx(1e-5)
    assert intercept == pytest.approx(0.0)
