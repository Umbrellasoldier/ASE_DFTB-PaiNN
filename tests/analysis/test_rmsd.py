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


def test_calc_rmsd_symm_batch_handles_symmetric_rotation():
    """验证 spyrmsd 对等价原子重标记后 RMSD 为 0（Kabsch 仅优化旋转，无法处理此情形）。

    构造：4 个等同 C 原子组成正方形，仅交换相邻两个原子的索引（0↔1）。
    该置换无法由任何旋转实现（需要反射），因此 Kabsch 对固定配对报非零 RMSD，
    而 spyrmsd 枚举等价置换后得到 RMSD = 0。
    """
    pytest.importorskip('spyrmsd')

    # 正方形四角，全 C 原子
    positions_ref = np.array([
        [0.0,  1.0, 0.0],   # A
        [1.0,  0.0, 0.0],   # B
        [0.0, -1.0, 0.0],   # C
        [-1.0, 0.0, 0.0],   # D
    ])
    # 仅交换 A↔B，C、D 保持原位
    positions_swapped = positions_ref[[1, 0, 2, 3]]

    ref_atoms = Atoms('CCCC', positions=positions_ref)
    swapped_atoms = Atoms('CCCC', positions=positions_swapped)
    ref_atoms.set_cell([10.0, 10.0, 10.0])
    swapped_atoms.set_cell([10.0, 10.0, 10.0])

    sel = list(range(4))
    rmsd_arr = rmsd.calc_rmsd_symm_batch([swapped_atoms], ref_atoms, sel)

    assert rmsd_arr[0] == pytest.approx(0.0, abs=1e-5)

    # 反验证：Kabsch 对此固定配对报非零 RMSD（无法通过旋转消除单对原子交换）
    kabsch_val = rmsd.calc_rmsd(positions_swapped, positions_ref)
    assert kabsch_val > 0.5  # 确认 spyrmsd 确实解决了真实问题
