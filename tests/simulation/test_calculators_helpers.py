import os
import pickle
import re
import sys
import types

import numpy as np
import pytest
from ase import Atoms

import simulation.calculators as calculators


class _ScalarBox:
    def __init__(self, value):
        self._value = value

    def item(self):
        return self._value


def test_build_angular_momentum_and_hubbard_derivs():
    angular = calculators._build_angular_momentum(['O', 'H', 'C', 'H', 'X'])
    assert 'C = "p"' in angular
    assert 'H = "s"' in angular
    assert 'O = "p"' in angular
    assert 'X' not in angular

    hubbard = calculators._build_hubbard_derivs(['O', 'H', 'C'])
    assert f"H = {calculators.config.DFTB_HUBBARD_H}" in hubbard
    assert f"C = {calculators.config.DFTB_HUBBARD_C}" in hubbard
    assert f"O = {calculators.config.DFTB_HUBBARD_O}" in hubbard


def test_create_output_dir_and_working_directory(tmp_path, capsys):
    output_dir = calculators.create_output_dir('unit', base_dir=tmp_path, dir_name='custom', echo=True)
    assert output_dir == str(tmp_path / 'custom')
    assert (tmp_path / 'custom').is_dir()
    assert '输出目录' in capsys.readouterr().out

    auto_output_dir = calculators.create_output_dir('unit', base_dir=tmp_path, echo=False)
    assert os.path.dirname(os.path.dirname(auto_output_dir)) == str(tmp_path)
    assert re.fullmatch(r'\d{8}', os.path.basename(os.path.dirname(auto_output_dir)))
    assert re.fullmatch(r'\d{8}_\d{6}_unit', os.path.basename(auto_output_dir))
    assert os.path.isdir(auto_output_dir)

    before = os.getcwd()
    with calculators.working_directory(tmp_path / 'nested') as path:
        assert os.getcwd() == str(tmp_path / 'nested')
        assert path == tmp_path / 'nested'
    assert os.getcwd() == before


def test_resolve_path_and_checkpoint_basename(tmp_path, monkeypatch):
    work_file = tmp_path / 'work.xyz'
    work_file.write_text('x', encoding='utf-8')
    extra_base = tmp_path / 'extra'
    extra_base.mkdir()
    extra_file = extra_base / 'extra.xyz'
    extra_file.write_text('y', encoding='utf-8')

    monkeypatch.chdir(tmp_path)
    assert calculators.resolve_path('work.xyz') == str(work_file)
    assert calculators.resolve_path('extra.xyz', extra_bases=[str(extra_base)]) == str(extra_file)
    assert calculators.resolve_path('/tmp/does-not-exist.xyz') == '/tmp/does-not-exist.xyz'

    monkeypatch.setattr(calculators.config, 'CHECKPOINT_FILE', '/some/old/path/stage_checkpoint.pkl')
    assert calculators.checkpoint_basename() == 'stage_checkpoint.pkl'


def test_setup_environment_configures_runtime(tmp_path, monkeypatch):
    dftb_exe = tmp_path / 'dftb+'
    dftb_exe.write_text('', encoding='utf-8')
    param_dir = tmp_path / 'params'
    param_dir.mkdir()
    recorded_threads = []
    fake_torch = types.SimpleNamespace(
        cuda=types.SimpleNamespace(is_available=lambda: False),
        set_num_threads=lambda n: recorded_threads.append(n),
    )
    monkeypatch.setitem(sys.modules, 'torch', fake_torch)
    monkeypatch.setattr(calculators.config, 'DFTB_EXECUTABLE', str(dftb_exe))
    monkeypatch.setattr(calculators.config, 'DFTB_PARAMETER_SET_DIR', str(param_dir))
    monkeypatch.setattr(calculators.config, 'PAINN_MODEL_FILE', '/model.pt')
    monkeypatch.setattr(calculators.config, 'OMP_NUM_THREADS', 7)
    monkeypatch.setattr(calculators.config, 'TORCH_NUM_THREADS', 3)
    monkeypatch.setattr(calculators.config, 'USE_PAINN', True)
    monkeypatch.setattr(calculators.config, 'SYSTEM_PERIODIC', False)
    monkeypatch.setattr(calculators.config, 'DFTB_LABEL', 'unit_label')

    environment = calculators.setup_environment(echo=False)

    assert os.environ['OMP_NUM_THREADS'] == '7'
    assert os.environ['ASE_DFTB_COMMAND'] == f'{dftb_exe} > PREFIX.out'
    assert os.environ['DFTB_PREFIX'] == f'{param_dir}/'
    assert recorded_threads == [3]
    assert environment['torch_device'] == 'cpu'
    assert environment['dftb_label'] == 'unit_label'


def test_create_dftb_calculator_builds_expected_kwargs(monkeypatch):
    import ase.calculators.dftb as ase_dftb
    import ase.calculators.dftd3 as ase_dftd3

    captured = {}

    class FakeDftb:
        def __init__(self, **kwargs):
            captured['dftb'] = kwargs

    class FakeDFTD3:
        def __init__(self, **kwargs):
            captured['d3'] = kwargs
            self.kwargs = kwargs

    monkeypatch.setattr(ase_dftb, 'Dftb', FakeDftb)
    monkeypatch.setattr(ase_dftd3, 'DFTD3', FakeDFTD3)
    monkeypatch.setattr(calculators.config, 'SYSTEM_PERIODIC', True)
    monkeypatch.setattr(calculators.config, 'DFTB_EWALD_PARAMETER', 0.25)
    monkeypatch.setattr(calculators.config, 'DFTB_THIRD_ORDER_FULL', 'Yes')
    monkeypatch.setattr(calculators.config, 'DFTB_H_CORRECTION_EXPONENT', 4.0)

    calc = calculators.create_dftb_calculator(
        scc_tolerance=1e-8,
        label='unit',
        enable_stress=True,
        symbols=['O', 'H', 'C'],
    )

    assert isinstance(calc, FakeDFTD3)
    assert captured['dftb']['Hamiltonian_ThirdOrderFull'] == 'Yes'
    assert 'Exponent = 4.0' in captured['dftb']['Hamiltonian_HCorrection']
    assert 'CalculateStress = Yes' in captured['dftb']['Analysis']
    assert captured['dftb']['kpts'] == (1, 1, 1)
    assert captured['d3']['dft'] is not None


def test_create_painn_calculator_uses_fake_modules(tmp_path, monkeypatch):
    model_file = tmp_path / 'model.pt'
    model_file.write_text('stub', encoding='utf-8')

    fake_torch = types.ModuleType('torch')
    fake_torch.cuda = types.SimpleNamespace(is_available=lambda: False)
    fake_torch.device = lambda name: f'device:{name}'

    schnetpack = types.ModuleType('schnetpack')
    interfaces = types.ModuleType('schnetpack.interfaces')
    ase_interface = types.ModuleType('schnetpack.interfaces.ase_interface')
    transform = types.ModuleType('schnetpack.transform')

    def fake_spk_calculator(**kwargs):
        return kwargs

    def fake_neighbor_list(cutoff):
        return ('neighbor_list', cutoff)

    ase_interface.SpkCalculator = fake_spk_calculator
    transform.ASENeighborList = fake_neighbor_list

    monkeypatch.setitem(sys.modules, 'torch', fake_torch)
    monkeypatch.setitem(sys.modules, 'schnetpack', schnetpack)
    monkeypatch.setitem(sys.modules, 'schnetpack.interfaces', interfaces)
    monkeypatch.setitem(sys.modules, 'schnetpack.interfaces.ase_interface', ase_interface)
    monkeypatch.setitem(sys.modules, 'schnetpack.transform', transform)
    monkeypatch.setattr(calculators.config, 'PAINN_MODEL_FILE', str(model_file))
    monkeypatch.setattr(calculators.config, 'PAINN_CUTOFF_RADIUS', 5.5)

    calc = calculators.create_painn_calculator(enable_stress=True)

    assert calc['model_file'] == str(model_file)
    assert calc['neighbor_list'] == ('neighbor_list', 5.5)
    assert calc['device'] == 'device:cpu'
    assert calc['stress_key'] == 'stress'


@pytest.mark.parametrize('use_painn', [True, False])
def test_create_hybrid_calculator_selects_backend(monkeypatch, use_painn):
    import ase.calculators.mixing as mixing

    class FakeSumCalculator:
        def __init__(self, calculators_list):
            self.calculators = calculators_list

    monkeypatch.setattr(mixing, 'SumCalculator', FakeSumCalculator)
    monkeypatch.setattr(calculators, 'create_dftb_calculator', lambda **kwargs: ('dftb', kwargs))
    monkeypatch.setattr(calculators, 'create_painn_calculator', lambda enable_stress=False: ('painn', enable_stress))
    monkeypatch.setattr(calculators.config, 'USE_PAINN', use_painn)
    monkeypatch.setattr(calculators.config, 'SYSTEM_PERIODIC', True)

    calc = calculators.create_hybrid_calculator(scc_tolerance=1e-6, label='mix', enable_stress=False, symbols=['H'])

    if use_painn:
        assert isinstance(calc, FakeSumCalculator)
        assert calc.calculators[0][0] == 'dftb'
        assert calc.calculators[1] == ('painn', False)
    else:
        assert calc[0] == 'dftb'


def test_checkpoint_roundtrip_and_prepare_modes(tmp_path, sample_atoms):
    checkpoint = tmp_path / 'checkpoint.pkl'
    calculators.save_checkpoint(sample_atoms, 25, checkpoint)

    restart_atoms = sample_atoms.copy()
    restart_atoms.set_positions([[1.0, 1.0, 1.0], [2.0, 2.0, 2.0]])
    restart_atoms.set_velocities([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    restart_atoms.set_cell([8.0, 8.0, 8.0])

    restart_info = calculators.prepare_md_start(restart_atoms, restart_from=str(checkpoint))
    assert restart_info == {
        'start_mode': 'restart',
        'restart_step': 25,
        'handoff_source_step': None,
        'source_checkpoint': str(checkpoint),
    }
    np.testing.assert_allclose(restart_atoms.get_positions(), sample_atoms.get_positions())
    np.testing.assert_allclose(restart_atoms.get_velocities(), sample_atoms.get_velocities())
    np.testing.assert_allclose(restart_atoms.get_cell().array, sample_atoms.get_cell().array)

    handoff_atoms = sample_atoms.copy()
    handoff_atoms.set_positions([[3.0, 3.0, 3.0], [4.0, 4.0, 4.0]])
    handoff_info = calculators.prepare_md_start(handoff_atoms, handoff_from=str(checkpoint))
    assert handoff_info == {
        'start_mode': 'handoff',
        'restart_step': 0,
        'handoff_source_step': 25,
        'source_checkpoint': str(checkpoint),
    }
    np.testing.assert_allclose(handoff_atoms.get_positions(), sample_atoms.get_positions())


def test_prepare_md_start_rejects_conflicting_sources(tmp_path, sample_atoms):
    checkpoint = tmp_path / 'checkpoint.pkl'
    calculators.save_checkpoint(sample_atoms, 10, checkpoint)

    with pytest.raises(ValueError, match='不能同时设置'):
        calculators.prepare_md_start(
            sample_atoms,
            restart_from=str(checkpoint),
            handoff_from=str(checkpoint),
        )


def test_load_checkpoint_state_validates_required_keys(tmp_path):
    bad_checkpoint = tmp_path / 'bad.pkl'
    with bad_checkpoint.open('wb') as handle:
        pickle.dump({'positions': [], 'velocities': []}, handle)

    with pytest.raises(KeyError, match='缺少字段'):
        calculators.load_checkpoint_state(bad_checkpoint)
