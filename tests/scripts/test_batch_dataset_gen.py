"""
tests/scripts/test_batch_dataset_gen.py

batch_dataset_gen.py 的单元测试。
使用 monkeypatch 模拟 DFTB+/D3 计算器，不执行真实计算。
"""

import csv
import json
import os
import pickle
import sys
import types

import numpy as np
import pytest
from ase import Atoms
from ase.io import read as ase_read, write as ase_write

# 确保 src/scripts 在 sys.path
_test_dir = os.path.dirname(os.path.abspath(__file__))
_repo_root = os.path.dirname(os.path.dirname(_test_dir))
_src_dir = os.path.join(_repo_root, 'src')
_scripts_dir = os.path.join(_src_dir, 'scripts')
for p in (_src_dir, _scripts_dir):
    if p not in sys.path:
        sys.path.insert(0, p)

import scripts.batch_dataset_gen as bdg


# ── fixtures ─────────────────────────────────────────────────────────────────

@pytest.fixture
def water_atoms():
    """3-atom water molecule."""
    return Atoms('H2O', positions=[[0.0, 0.0, 0.0],
                                    [0.0, 0.76, 0.59],
                                    [0.0, -0.76, 0.59]])


@pytest.fixture
def xyz_dir(tmp_path, water_atoms):
    """创建包含 5 个 gen_*.xyz 文件的目录。"""
    d = tmp_path / 'xyz_input'
    d.mkdir()
    for i in range(5):
        atoms = water_atoms.copy()
        atoms.positions += np.random.randn(3, 3) * 0.01
        ase_write(str(d / f'gen_{i:04d}.xyz'), atoms, format='xyz')
    return str(d)


@pytest.fixture
def traj_file(tmp_path, water_atoms):
    """创建包含 10 帧的轨迹文件。"""
    frames = []
    for i in range(10):
        atoms = water_atoms.copy()
        atoms.positions += np.random.randn(3, 3) * 0.01
        frames.append(atoms)
    traj_path = str(tmp_path / 'test.traj')
    ase_write(traj_path, frames, format='traj')
    return traj_path


@pytest.fixture
def pkl_file(tmp_path, water_atoms):
    """创建模拟 samples_all.pkl 的 PKL 文件。"""
    samples = []
    for i in range(3):
        z = np.array([8, 1, 1])  # O, H, H
        pos = water_atoms.positions + np.random.randn(3, 3) * 0.01
        # 使用 SimpleNamespace 替代本地类（可 pickle）
        sample = types.SimpleNamespace(idx=i, z=z, pos=pos)
        samples.append(sample)

    pkl_path = str(tmp_path / 'test_samples.pkl')
    with open(pkl_path, 'wb') as f:
        pickle.dump(samples, f)
    return pkl_path


# ── 辅助 ─────────────────────────────────────────────────────────────────────

def _make_fake_result(sid, atoms, success=True):
    """生成一个假的单点计算结果。"""
    n = len(atoms)
    return {
        'structure_id': sid,
        'status': 'success' if success else 'error',
        'energy_eV': -76.5 + np.random.randn() * 0.1 if success else None,
        'forces_eV_per_A': np.random.randn(n, 3) * 0.5 if success else None,
        'natoms': n,
        'symbols': atoms.get_chemical_formula(),
        'error': None if success else 'FakeError: SCC not converged',
        'elapsed_s': 1.23,
    }


# =============================================================================
# 测试：辅助函数
# =============================================================================

class TestHelpers:
    def test_natural_key(self):
        paths = ['gen_10.xyz', 'gen_2.xyz', 'gen_1.xyz', 'gen_0.xyz']
        sorted_paths = sorted(paths, key=bdg._natural_key)
        assert sorted_paths == ['gen_0.xyz', 'gen_1.xyz', 'gen_2.xyz', 'gen_10.xyz']

    def test_structure_id_from_path(self):
        assert bdg._structure_id_from_path('/some/dir/gen_0042.xyz') == 'gen_0042'
        assert bdg._structure_id_from_path('mol_1.extxyz') == 'mol_1'


# =============================================================================
# 测试：输入加载
# =============================================================================

class TestLoadStructures:
    def test_load_from_xyz_dir(self, xyz_dir):
        structures = bdg.load_structures_from_xyz_dir(xyz_dir)
        assert len(structures) == 5
        # 检查自然排序
        ids = [s[0] for s in structures]
        assert ids == [f'gen_{i:04d}' for i in range(5)]
        # 检查返回的 Atoms
        _, atoms = structures[0]
        assert len(atoms) == 3
        assert set(atoms.get_chemical_symbols()) == {'H', 'O'}

    def test_load_from_xyz_dir_with_slice(self, xyz_dir):
        structures = bdg.load_structures_from_xyz_dir(xyz_dir, start=1, end=3)
        assert len(structures) == 2
        assert structures[0][0] == 'gen_0001'
        assert structures[1][0] == 'gen_0002'

    def test_load_from_xyz_dir_no_match(self, tmp_path):
        d = tmp_path / 'empty'
        d.mkdir()
        with pytest.raises(FileNotFoundError, match='未找到'):
            bdg.load_structures_from_xyz_dir(str(d))

    def test_load_from_traj(self, traj_file):
        structures = bdg.load_structures_from_traj(traj_file)
        assert len(structures) == 10
        assert structures[0][0] == 'frame_000000'
        assert structures[9][0] == 'frame_000009'

    def test_load_from_traj_with_slice(self, traj_file):
        structures = bdg.load_structures_from_traj(traj_file, start=5, end=8)
        assert len(structures) == 3

    def test_load_from_pkl(self, pkl_file):
        structures = bdg.load_structures_from_pkl(pkl_file)
        assert len(structures) == 3
        assert structures[0][0] == 'gen_0000'
        _, atoms = structures[0]
        assert len(atoms) == 3

    def test_load_from_pkl_with_slice(self, pkl_file):
        structures = bdg.load_structures_from_pkl(pkl_file, start=0, end=2)
        assert len(structures) == 2


# =============================================================================
# 测试：数据库创建和写入
# =============================================================================

class TestDatabaseIO:
    def test_create_database(self, tmp_path):
        db_path = str(tmp_path / 'test.db')
        bdg.create_database(db_path)
        assert os.path.exists(db_path)

        # 验证 SchNetPack metadata
        from ase.db import connect
        import sqlite3
        conn = sqlite3.connect(db_path)
        cur = conn.cursor()
        cur.execute("SELECT value FROM information WHERE name='metadata'")
        meta = json.loads(cur.fetchone()[0])
        assert '_property_unit_dict' in meta
        assert meta['_property_unit_dict']['energy_low'] == 'eV'
        assert meta['_property_unit_dict']['forces_low'] == 'eV/Ang'
        assert meta['_distance_unit'] == 'Ang'
        conn.close()

    def test_write_result_to_db(self, tmp_path, water_atoms):
        db_path = str(tmp_path / 'test.db')
        bdg.create_database(db_path)

        result = _make_fake_result('gen_0001', water_atoms, success=True)
        bdg.write_result_to_db(db_path, result, water_atoms)

        from ase.db import connect
        db = connect(db_path)
        assert db.count() == 1

        row = db.get(1)
        assert row.natoms == 3
        e_low = np.array(row.data['energy_low'])
        f_low = np.array(row.data['forces_low'])
        assert e_low.shape == (1,)
        assert f_low.shape == (3, 3)

    def test_write_error_result_skipped(self, tmp_path, water_atoms):
        db_path = str(tmp_path / 'test.db')
        bdg.create_database(db_path)

        result = _make_fake_result('gen_fail', water_atoms, success=False)
        bdg.write_result_to_db(db_path, result, water_atoms)

        from ase.db import connect
        db = connect(db_path)
        assert db.count() == 0  # 失败结果不写入

    def test_write_result_to_extxyz(self, tmp_path, water_atoms):
        extxyz_path = str(tmp_path / 'test.extxyz')
        open(extxyz_path, 'w').close()

        result = _make_fake_result('gen_0001', water_atoms, success=True)
        bdg.write_result_to_extxyz(extxyz_path, result, water_atoms)

        frames = ase_read(extxyz_path, index=':')
        assert len(frames) == 1
        assert 'energy_low_eV' in frames[0].info
        assert 'forces_low_eV_per_A' in frames[0].arrays

    def test_write_multiple_results_to_db(self, tmp_path, water_atoms):
        db_path = str(tmp_path / 'multi.db')
        bdg.create_database(db_path)

        for i in range(10):
            result = _make_fake_result(f'gen_{i:04d}', water_atoms)
            bdg.write_result_to_db(db_path, result, water_atoms)

        from ase.db import connect
        assert connect(db_path).count() == 10


# =============================================================================
# 测试：批次状态管理
# =============================================================================

class TestBatchStatus:
    def test_save_and_load_status(self, tmp_path):
        path = str(tmp_path / 'status.json')
        status = {'completed': ['gen_0001'], 'errors': [], 'total': 5}
        bdg._save_batch_status(path, status)

        loaded = bdg._load_batch_status(path)
        assert loaded['completed'] == ['gen_0001']
        assert 'updated_at' in loaded

    def test_write_summary_csv(self, tmp_path, water_atoms):
        csv_path = str(tmp_path / 'summary.csv')
        results = [
            _make_fake_result('gen_0001', water_atoms, success=True),
            _make_fake_result('gen_0002', water_atoms, success=False),
        ]
        bdg._write_summary_csv(csv_path, results)

        with open(csv_path, 'r') as f:
            reader = csv.DictReader(f)
            rows = list(reader)
        assert len(rows) == 2
        assert rows[0]['structure_id'] == 'gen_0001'
        assert rows[0]['status'] == 'success'
        assert rows[1]['status'] == 'error'


# =============================================================================
# 测试：参数解析
# =============================================================================

class TestParseArgs:
    def test_defaults(self):
        args = bdg.parse_args(['--input-dir', '/tmp/xyz'])
        assert args.input_dir == '/tmp/xyz'
        assert args.format == 'db'
        assert args.pattern == 'gen_*.xyz'
        assert args.jobs is None
        assert args.start is None
        assert args.end is None

    def test_mutually_exclusive_inputs(self):
        with pytest.raises(SystemExit):
            bdg.parse_args(['--input-dir', '/a', '--input-traj', '/b'])

    def test_all_options(self):
        args = bdg.parse_args([
            '--input-pkl', '/data/samples.pkl',
            '--start', '10', '--end', '20',
            '--max-conformers', '3',
            '--format', 'db+extxyz',
            '--jobs', '4',
            '--mixer', 'anderson',
        ])
        assert args.input_pkl == '/data/samples.pkl'
        assert args.start == 10
        assert args.end == 20
        assert args.max_conformers == 3
        assert args.format == 'db+extxyz'
        assert args.jobs == 4
        assert args.mixer == 'anderson'

    def test_resume_batch(self):
        args = bdg.parse_args(['--resume-batch', '/output/batch_dir'])
        assert args.resume_batch == '/output/batch_dir'


# =============================================================================
# 测试：compute_single_point（使用 mock）
# =============================================================================

class TestComputeSinglePoint:
    def test_success_with_mock(self, tmp_path, water_atoms, monkeypatch):
        """使用 mock 的 create_dftb_calculator 测试成功路径。"""
        fake_energy = -76.5
        fake_forces = np.random.randn(3, 3)

        class FakeCalc:
            """模拟 DFTB+D3 组合计算器。"""
            pass

        def fake_create_dftb_calculator(**kwargs):
            return FakeCalc()

        # compute_single_point 内部使用
        # from simulation.calculators import create_dftb_calculator
        # 因此 patch simulation.calculators 模块
        import simulation.calculators as calc_mod
        monkeypatch.setattr(calc_mod, 'create_dftb_calculator', fake_create_dftb_calculator)

        # Monkeypatch Atoms.get_potential_energy/get_forces
        monkeypatch.setattr(Atoms, 'get_potential_energy', lambda self, **kw: fake_energy)
        monkeypatch.setattr(Atoms, 'get_forces', lambda self, **kw: fake_forces)

        work_dir = str(tmp_path / 'work')
        os.makedirs(work_dir)

        result = bdg.compute_single_point('gen_0001', water_atoms, work_dir)
        assert result['status'] == 'success'
        assert result['energy_eV'] == pytest.approx(fake_energy)
        assert result['forces_eV_per_A'].shape == (3, 3)
        assert result['natoms'] == 3
        assert result['elapsed_s'] > 0
        assert not os.path.exists(os.path.join(work_dir, 'tmp_gen_0001'))

    def test_failure_cleanup(self, tmp_path, water_atoms, monkeypatch):
        """计算失败时应清理临时目录并返回 error 状态。"""
        import ase.calculators.dftb as dftb_mod
        import ase.calculators.dftd3 as dftd3_mod

        class FailDftb:
            def __init__(self, **kwargs):
                raise RuntimeError("SCC convergence failure")

        monkeypatch.setattr(dftb_mod, 'Dftb', FailDftb)

        work_dir = str(tmp_path / 'work')
        os.makedirs(work_dir)

        result = bdg.compute_single_point('gen_fail', water_atoms, work_dir)
        assert result['status'] == 'error'
        assert 'RuntimeError' in result['error']
        assert result['energy_eV'] is None
        assert result['forces_eV_per_A'] is None
