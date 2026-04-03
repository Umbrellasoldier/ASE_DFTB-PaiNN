"""
test_irc_helpers.py —— run_irc.py 入口与 CLI 单元测试

测试范围（不依赖 DFTB+/PaiNN）：
    - _resolve_input_file：文件存在 / 缺失 / None 三种情况
    - _load_eigenmode：缺失文件时抛出 FileNotFoundError
    - _build_arg_parser：CLI 参数解析默认值与显式参数
    - main()：参数分发到 run_irc_stage
"""

import contextlib
import sys
from pathlib import Path

import numpy as np
import pytest

import simulation.run_irc as run_irc


def test_resolve_input_file_existing(tmp_path):
    structure = tmp_path / 'ts_structure.xyz'
    structure.write_text('2\n\nH 0 0 0\nH 0 0 0.74\n', encoding='utf-8')
    result = run_irc._resolve_input_file(str(structure))
    assert result == str(structure)


def test_resolve_input_file_missing(tmp_path):
    with pytest.raises(FileNotFoundError):
        run_irc._resolve_input_file(str(tmp_path / 'missing.xyz'))


def test_resolve_input_file_none():
    with pytest.raises(FileNotFoundError):
        run_irc._resolve_input_file(None)


def test_load_eigenmode_missing_dimer_file_raises(tmp_path):
    """dimer 模式：指定了不存在的文件应抛出 FileNotFoundError"""
    from ase import Atoms
    atoms = Atoms('H2', positions=[[0, 0, 0], [0, 0, 0.74]])
    with pytest.raises(FileNotFoundError):
        run_irc._load_eigenmode(
            atoms,
            eigenmode_source='dimer',
            eigenmode_file=str(tmp_path / 'absent_eigenmode.log'),
            freq_cache_dir=None,
        )


def test_load_eigenmode_none_file_raises():
    """dimer 模式：未提供文件路径时应抛出 FileNotFoundError"""
    from ase import Atoms
    atoms = Atoms('H2', positions=[[0, 0, 0], [0, 0, 0.74]])
    with pytest.raises(FileNotFoundError):
        run_irc._load_eigenmode(
            atoms,
            eigenmode_source='dimer',
            eigenmode_file=None,
            freq_cache_dir=None,
        )


def test_load_eigenmode_auto_no_sources_raises():
    """auto 模式：两种来源均无效时应抛出 FileNotFoundError"""
    from ase import Atoms
    atoms = Atoms('H2', positions=[[0, 0, 0], [0, 0, 0.74]])
    with pytest.raises(FileNotFoundError, match='auto 模式两种来源均不可用'):
        run_irc._load_eigenmode(
            atoms,
            eigenmode_source='auto',
            eigenmode_file=None,
            freq_cache_dir=None,
        )


def test_load_eigenmode_frequency_uses_vib_basename(tmp_path, monkeypatch):
    from ase import Atoms
    import ase.vibrations as ase_vibrations

    atoms = Atoms('H2', positions=[[0, 0, 0], [0, 0, 0.74]])
    captured = {}

    class FakeVibrations:
        def __init__(self, atoms, name):
            captured['name'] = name

        def get_vibrations(self):
            class FakeData:
                @staticmethod
                def get_hessian_2d():
                    return np.diag([-1.0, 1.0, 1.0, 1.0, 1.0, 1.0])

            return FakeData()

    monkeypatch.setattr(ase_vibrations, 'Vibrations', FakeVibrations)
    eigenmode, source = run_irc._load_eigenmode(
        atoms,
        eigenmode_source='frequency',
        eigenmode_file=None,
        freq_cache_dir=str(tmp_path),
    )

    assert captured['name'] == str(tmp_path / 'vib')
    assert eigenmode.shape == (2, 3)
    assert '频率 Hessian 缓存' in source


def test_run_one_direction_records_saved_geometry_metrics():
    class FakeAtoms:
        def __init__(self, position=0.0):
            self._positions = np.array([[position, 0.0, 0.0]], dtype=float)
            self.calc = None

        def copy(self):
            copied = FakeAtoms(float(self._positions[0, 0]))
            copied.calc = self.calc
            return copied

        def get_positions(self):
            return self._positions.copy()

        def set_positions(self, positions):
            self._positions = np.array(positions, dtype=float)

        def get_forces(self):
            force_x = 1.0 if self._positions[0, 0] < 1.5 else 0.0
            return np.array([[force_x, 0.0, 0.0]], dtype=float)

        def get_potential_energy(self):
            return 10.0 - float(self._positions[0, 0])

        def get_masses(self):
            return np.array([1.0], dtype=float)

    atoms_final, traj_frames, energy_records, n_steps, converged = run_irc._run_one_direction(
        atoms_start=FakeAtoms(),
        calc=object(),
        direction_label='forward',
        eigenmode=np.array([[1.0, 0.0, 0.0]]),
        step_size=0.5,
        max_steps=4,
        force_conv=0.1,
        energy_conv=1e-8,
        initial_displacement=0.5,
        terminal_interval=1,
        verbose=True,
    )

    assert converged is True
    assert n_steps == 2
    assert len(traj_frames) == 3
    assert float(atoms_final.get_positions()[0, 0]) == pytest.approx(1.5)
    assert energy_records[-1]['energy_eV'] == pytest.approx(atoms_final.get_potential_energy())
    assert energy_records[-1]['rms_force_eV_per_ang'] == pytest.approx(
        np.sqrt((atoms_final.get_forces() ** 2).mean())
    )


def test_run_irc_stage_uses_converged_reverse_structure_for_handoff(tmp_path, monkeypatch):
    from ase import Atoms
    from ase.calculators.calculator import Calculator, all_changes
    from ase.io import write

    structure = tmp_path / 'ts.xyz'
    write(structure, Atoms('H2', positions=[[0, 0, 0], [0, 0, 0.74]]))

    @contextlib.contextmanager
    def fake_snapshot(**kwargs):
        yield {'inputs': {}, 'outputs': {}, 'status': {}}

    class DummyCalc(Calculator):
        implemented_properties = ['energy', 'forces']

        def calculate(self, atoms=None, properties=('energy', 'forces'), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            self.results = {
                'energy': 0.0,
                'forces': np.zeros((len(atoms), 3)),
            }

    def fake_run_one_direction(atoms_start, calc, direction_label, eigenmode, **kwargs):
        atoms = atoms_start.copy()
        atoms.calc = calc
        atoms.set_positions(atoms.get_positions() + kwargs['initial_displacement'] * eigenmode)
        if direction_label == 'forward':
            atoms.set_positions(atoms.get_positions() + 0.2)
            return atoms, [atoms.copy()], [{
                'step': 1,
                'direction': direction_label,
                'energy_eV': 0.3,
                'rms_force_eV_per_ang': 0.4,
                'reaction_coordinate': 0.2,
            }], 1, False

        atoms.set_positions(atoms.get_positions() - 0.1)
        return atoms, [atoms.copy()], [{
            'step': 1,
            'direction': direction_label,
            'energy_eV': 0.2,
            'rms_force_eV_per_ang': 0.05,
            'reaction_coordinate': 0.2,
        }], 1, True

    monkeypatch.setattr(run_irc, 'managed_settings_snapshot', fake_snapshot)
    monkeypatch.setattr(run_irc, 'settings_file_paths', lambda output_dir: {})
    monkeypatch.setattr(run_irc, '_load_eigenmode', lambda *args, **kwargs: (np.ones((2, 3)) / np.sqrt(6), 'fake'))
    monkeypatch.setattr(run_irc, '_run_one_direction', fake_run_one_direction)
    monkeypatch.setattr(run_irc, 'create_hybrid_calculator', lambda **kwargs: DummyCalc())
    monkeypatch.setattr(run_irc, 'working_directory', lambda path: contextlib.nullcontext())

    result = run_irc.run_irc_stage(
        input_file=str(structure),
        output_dir=tmp_path / 'irc',
        show_guidance=False,
        environment={'env': 'test'},
    )

    assert result['forward_converged'] is False
    assert result['reverse_converged'] is True
    assert result['structure_file'] == result['reverse_structure']
    assert Path(result['reverse_structure']).is_file()


def test_build_arg_parser_defaults(monkeypatch):
    monkeypatch.setattr(sys, 'argv', ['run_irc.py'])
    args = run_irc._build_arg_parser().parse_args()
    assert args.input_file is None
    assert args.output_dir is None
    assert args.eigenmode_file is None


def test_build_arg_parser_explicit(monkeypatch, tmp_path):
    structure = tmp_path / 'ts.xyz'
    structure.write_text('x', encoding='utf-8')
    eigenmode = tmp_path / 'eigenmode.log'
    eigenmode.write_text('x', encoding='utf-8')
    out_dir = str(tmp_path / 'out')
    monkeypatch.setattr(sys, 'argv', [
        'run_irc.py',
        '--input-file', str(structure),
        '--output-dir', out_dir,
        '--eigenmode-file', str(eigenmode),
    ])
    args = run_irc._build_arg_parser().parse_args()
    assert args.input_file == str(structure)
    assert args.output_dir == out_dir
    assert args.eigenmode_file == str(eigenmode)


def test_irc_main_dispatches_args(monkeypatch, tmp_path):
    structure = tmp_path / 'ts.xyz'
    structure.write_text('x', encoding='utf-8')
    eigenmode = tmp_path / 'eigenmode.log'
    eigenmode.write_text('x', encoding='utf-8')
    out_dir = str(tmp_path / 'out')
    monkeypatch.setattr(sys, 'argv', [
        'run_irc.py',
        '--input-file', str(structure),
        '--output-dir', out_dir,
        '--eigenmode-file', str(eigenmode),
    ])
    calls = []
    monkeypatch.setattr(run_irc, 'setup_environment', lambda: {'env': 'mock'})
    monkeypatch.setattr(run_irc, 'run_irc_stage', lambda **kwargs: calls.append(kwargs))
    run_irc.main()
    assert len(calls) == 1
    assert calls[0]['input_file'] == str(structure)
    assert calls[0]['output_dir'] == out_dir
    assert calls[0]['environment'] == {'env': 'mock'}
    # eigenmode-file should be injected into config
    import config as cfg
    assert cfg.IRC_EIGENMODE_FILE == str(eigenmode)


def test_irc_main_dispatches_no_args(monkeypatch):
    monkeypatch.setattr(sys, 'argv', ['run_irc.py'])
    calls = []
    monkeypatch.setattr(run_irc, 'setup_environment', lambda: {'env': 'mock'})
    monkeypatch.setattr(run_irc, 'run_irc_stage', lambda **kwargs: calls.append(kwargs))
    run_irc.main()
    assert len(calls) == 1
    assert calls[0]['input_file'] is None
    assert calls[0]['output_dir'] is None
