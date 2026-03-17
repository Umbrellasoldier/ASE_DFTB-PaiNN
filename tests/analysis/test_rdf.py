import numpy as np

import analysis.rdf as rdf


def test_compute_rdf_uses_ase_analysis(monkeypatch):
    import ase.io as ase_io
    import ase.geometry.analysis as ase_analysis

    calls = []

    class FakeAnalysis:
        def __init__(self, atoms_list):
            self.atoms_list = atoms_list

        def get_rdf(self, cutoff, nbins, elements=None, return_dists=None):
            calls.append((cutoff, nbins, elements, return_dists, len(self.atoms_list)))
            distances = np.array([0.5, 1.0, 1.5])
            rdf_values = np.array([0.1, 0.2, 0.3])
            return rdf_values, distances

    monkeypatch.setattr(ase_io, 'read', lambda path, index=None: ['f1', 'f2', 'f3'])
    monkeypatch.setattr(ase_analysis, 'Analysis', FakeAnalysis)

    results = rdf.compute_rdf('traj.traj', skip=2, cutoff=8.0, nbins=100, pairs=[('O', 'O'), ('O', 'H')])

    assert sorted(results.keys()) == ['OH', 'OO']
    np.testing.assert_allclose(results['OO'][0], np.array([0.5, 1.0, 1.5]))
    np.testing.assert_allclose(results['OO'][1], np.array([0.1, 0.2, 0.3]))
    assert calls[0] == (8.0, 100, ('O', 'O'), True, 3)
    assert calls[1][2] == ('O', 'H')
