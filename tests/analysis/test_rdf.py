import numpy as np
import pytest

import analysis.rdf as rdf


def test_compute_rdf_uses_ase_analysis(monkeypatch):
    """ASE fallback 路径测试（强制禁用 MDAnalysis）。"""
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
    monkeypatch.setattr(rdf, 'HAS_MDA', False)  # 强制走 ASE 路径

    results = rdf.compute_rdf('traj.traj', skip=2, cutoff=8.0, nbins=100, pairs=[('O', 'O'), ('O', 'H')])

    assert sorted(results.keys()) == ['OH', 'OO']
    np.testing.assert_allclose(results['OO'][0], np.array([0.5, 1.0, 1.5]))
    np.testing.assert_allclose(results['OO'][1], np.array([0.1, 0.2, 0.3]))
    assert calls[0] == (8.0, 100, ('O', 'O'), True, 3)
    assert calls[1][2] == ('O', 'H')


def test_compute_rdf_mda_path(monkeypatch):
    """MDAnalysis InterRDF 路径测试（强制启用，mock InterRDF）。"""
    pytest.importorskip('MDAnalysis')
    import ase.io as ase_io
    from ase import Atoms
    import numpy as np

    # 伪造 atoms_list（需含 get_chemical_symbols、get_positions 等 ASE 接口）
    fake_atoms = Atoms('OOH', positions=[[0, 0, 0], [3, 0, 0], [0.96, 0, 0]])
    fake_atoms.set_cell([10, 10, 10])
    monkeypatch.setattr(ase_io, 'read', lambda path, index=None: [fake_atoms] * 3)

    # Mock InterRDF：返回固定 bins/rdf
    class FakeRDF:
        def __init__(self, *args, **kwargs):
            pass

        def run(self):
            return self

        @property
        def results(self):
            class R:
                bins = np.array([0.5, 1.0, 1.5])
                rdf = np.array([0.0, 1.0, 0.5])
            return R()

    monkeypatch.setattr(rdf, '_InterRDF', FakeRDF)
    monkeypatch.setattr(rdf, 'HAS_MDA', True)

    results = rdf.compute_rdf('traj.traj', skip=0, cutoff=8.0, nbins=3, pairs=[('O', 'O')])

    assert 'OO' in results
    np.testing.assert_allclose(results['OO'][0], np.array([0.5, 1.0, 1.5]))
    np.testing.assert_allclose(results['OO'][1], np.array([0.0, 1.0, 0.5]))
