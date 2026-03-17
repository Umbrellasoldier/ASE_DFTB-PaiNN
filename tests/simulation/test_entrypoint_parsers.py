from contextlib import contextmanager
import sys
from pathlib import Path

import pytest
from ase import Atoms

import simulation.run_anneal as run_anneal
import simulation.run_minimize as run_minimize
import simulation.run_npt as run_npt
import simulation.run_nve as run_nve
import simulation.run_nvt as run_nvt
import simulation.run_workflow as run_workflow


class _StopRequestedSourceResolution(Exception):
    pass


@contextmanager
def _fake_snapshot(*args, **kwargs):
    yield {'inputs': {}, 'outputs': {}, 'status': {}}


def _stage_module_name(module):
    return module.__name__.split('_')[-1]


def _run_stage_function(module):
    return getattr(module, f'run_{_stage_module_name(module)}_stage')


@pytest.mark.parametrize('module', [run_nve, run_nvt, run_npt, run_anneal])
def test_stage_file_resolvers_and_default_checkpoint(module, tmp_path):
    structure = tmp_path / 'input.xyz'
    structure.write_text('2\n\nH 0 0 0\nH 0 0 0.74\n', encoding='utf-8')
    checkpoint = tmp_path / 'restart.pkl'
    checkpoint.write_bytes(b'ckpt')

    assert module._resolve_input_file(str(structure)) == str(structure)
    assert module._resolve_restart_file(str(checkpoint)) == str(checkpoint)
    assert module._resolve_handoff_file(str(checkpoint)) == str(checkpoint)
    assert module._default_checkpoint_path(str(tmp_path), '/old/path/name.pkl') == str(tmp_path / 'name.pkl')

    with pytest.raises(FileNotFoundError):
        module._resolve_input_file(str(tmp_path / 'missing.xyz'))
    with pytest.raises(FileNotFoundError):
        module._resolve_restart_file(str(tmp_path / 'missing.pkl'))
    with pytest.raises(FileNotFoundError):
        module._resolve_handoff_file(str(tmp_path / 'missing.pkl'))


@pytest.mark.parametrize('module', [run_nve, run_nvt, run_anneal])
def test_volume_or_zero_handles_missing_volume(module):
    atoms = Atoms('H', positions=[[0.0, 0.0, 0.0]])
    assert module._volume_or_zero(atoms) == 0.0


@pytest.mark.parametrize(
    ('module', 'argv', 'expected'),
    [
        (run_nve, ['prog', '--input-file', 'a.xyz', '--restart-from', 'r.pkl'], {'input_file': 'a.xyz', 'restart_from': 'r.pkl'}),
        (run_nvt, ['prog', '--output-dir', 'out', '--handoff-from', 'h.pkl'], {'output_dir': 'out', 'handoff_from': 'h.pkl'}),
        (run_npt, ['prog', '--checkpoint-file', 'npt.pkl'], {'checkpoint_file': 'npt.pkl'}),
        (run_anneal, ['prog', '--input-file', 'anneal.xyz', '--output-dir', 'anneal_out'], {'input_file': 'anneal.xyz', 'output_dir': 'anneal_out'}),
    ],
)
def test_build_arg_parser_parses_cli(module, argv, expected, monkeypatch):
    monkeypatch.setattr(sys, 'argv', argv)
    args = module._build_arg_parser().parse_args()
    for key, value in expected.items():
        assert getattr(args, key) == value


def test_run_minimize_resolve_input_file(tmp_path):
    structure = tmp_path / 'input.xyz'
    structure.write_text('2\n\nH 0 0 0\nH 0 0 0.74\n', encoding='utf-8')
    assert run_minimize._resolve_input_file(str(structure)) == str(structure)
    with pytest.raises(FileNotFoundError):
        run_minimize._resolve_input_file(str(tmp_path / 'missing.xyz'))


@pytest.mark.parametrize(
    'module',
    [run_nve, run_nvt, run_npt, run_anneal],
)
def test_stage_main_dispatches_runner(module, monkeypatch):
    captured = {}
    monkeypatch.setattr(module, 'setup_environment', lambda: {'env': 'ok'})
    monkeypatch.setattr(module, f'run_{_stage_module_name(module)}_stage', lambda **kwargs: captured.update(kwargs))
    monkeypatch.setattr(sys, 'argv', ['prog', '--input-file', 'a.xyz', '--output-dir', 'out'])

    module.main()

    assert captured['input_file'] == 'a.xyz'
    assert captured['output_dir'] == 'out'
    assert captured['environment'] == {'env': 'ok'}


@pytest.mark.parametrize(
    ('module', 'argv', 'restart_key', 'handoff_key', 'restart_value', 'handoff_value'),
    [
        (run_nve, ['prog', '--restart-from', 'r.pkl'], 'restart_from', 'handoff_from', 'r.pkl', None),
        (run_nvt, ['prog', '--handoff-from', 'h.pkl'], 'restart_from', 'handoff_from', None, 'h.pkl'),
        (run_npt, ['prog', '--restart-from', 'r.pkl', '--handoff-from', 'h.pkl'], 'restart_from', 'handoff_from', 'r.pkl', 'h.pkl'),
        (run_anneal, ['prog', '--restart-from', 'r.pkl'], 'restart_from', 'handoff_from', 'r.pkl', None),
    ],
)
def test_stage_main_passes_restart_overrides(module, argv, restart_key, handoff_key, restart_value, handoff_value, monkeypatch):
    captured = {}
    monkeypatch.setattr(module, 'setup_environment', lambda: {'env': 'ok'})
    monkeypatch.setattr(module, f'run_{_stage_module_name(module)}_stage', lambda **kwargs: captured.update(kwargs))
    monkeypatch.setattr(sys, 'argv', argv)

    module.main()

    assert captured['environment'] == {'env': 'ok'}
    assert captured.get(restart_key) == restart_value
    assert captured.get(handoff_key) == handoff_value


@pytest.mark.parametrize(
    ('module', 'handoff_attr'),
    [
        (run_nve, 'NVE_HANDOFF_FROM'),
        (run_nvt, 'NVT_HANDOFF_FROM'),
        (run_npt, 'NPT_HANDOFF_FROM'),
        (run_anneal, 'ANNEAL_HANDOFF_FROM'),
    ],
)
def test_stage_uses_config_handoff_default(module, handoff_attr, monkeypatch, tmp_path):
    captured = {}
    monkeypatch.setattr(module.config, 'RESTART_FROM', 'resume.pkl')
    monkeypatch.setattr(module.config, handoff_attr, 'handoff.pkl')
    monkeypatch.setattr(module, 'managed_settings_snapshot', _fake_snapshot)
    monkeypatch.setattr(module, '_resolve_input_file', lambda path: str(tmp_path / 'input.xyz'))

    def fake_restart(path):
        captured['restart'] = path
        return path

    def fake_handoff(path):
        captured['handoff'] = path
        raise _StopRequestedSourceResolution

    monkeypatch.setattr(module, '_resolve_restart_file', fake_restart)
    monkeypatch.setattr(module, '_resolve_handoff_file', fake_handoff)

    with pytest.raises(_StopRequestedSourceResolution):
        _run_stage_function(module)(
            input_file='input.xyz',
            output_dir=str(tmp_path),
            environment={'env': 'ok'},
        )

    assert captured == {'restart': None, 'handoff': 'handoff.pkl'}


@pytest.mark.parametrize(
    ('module', 'handoff_attr'),
    [
        (run_nve, 'NVE_HANDOFF_FROM'),
        (run_nvt, 'NVT_HANDOFF_FROM'),
        (run_npt, 'NPT_HANDOFF_FROM'),
        (run_anneal, 'ANNEAL_HANDOFF_FROM'),
    ],
)
def test_stage_cli_handoff_overrides_config_default(module, handoff_attr, monkeypatch, tmp_path):
    captured = {}
    monkeypatch.setattr(module.config, handoff_attr, 'config_handoff.pkl')
    monkeypatch.setattr(module, 'managed_settings_snapshot', _fake_snapshot)
    monkeypatch.setattr(module, '_resolve_input_file', lambda path: str(tmp_path / 'input.xyz'))

    def fake_restart(path):
        captured['restart'] = path
        return path

    def fake_handoff(path):
        captured['handoff'] = path
        raise _StopRequestedSourceResolution

    monkeypatch.setattr(module, '_resolve_restart_file', fake_restart)
    monkeypatch.setattr(module, '_resolve_handoff_file', fake_handoff)

    with pytest.raises(_StopRequestedSourceResolution):
        _run_stage_function(module)(
            input_file='input.xyz',
            output_dir=str(tmp_path),
            handoff_from='cli_handoff.pkl',
            environment={'env': 'ok'},
        )

    assert captured == {'restart': None, 'handoff': 'cli_handoff.pkl'}


@pytest.mark.parametrize(
    ('module', 'handoff_attr'),
    [
        (run_nve, 'NVE_HANDOFF_FROM'),
        (run_nvt, 'NVT_HANDOFF_FROM'),
        (run_npt, 'NPT_HANDOFF_FROM'),
        (run_anneal, 'ANNEAL_HANDOFF_FROM'),
    ],
)
def test_stage_explicit_none_disables_config_handoff_default(module, handoff_attr, monkeypatch, tmp_path):
    captured = {}
    monkeypatch.setattr(module.config, 'RESTART_FROM', 'config_restart.pkl')
    monkeypatch.setattr(module.config, handoff_attr, 'config_handoff.pkl')
    monkeypatch.setattr(module, 'managed_settings_snapshot', _fake_snapshot)
    monkeypatch.setattr(module, '_resolve_input_file', lambda path: str(tmp_path / 'input.xyz'))

    def fake_restart(path):
        captured['restart'] = path
        return path

    def fake_handoff(path):
        captured['handoff'] = path
        raise _StopRequestedSourceResolution

    monkeypatch.setattr(module, '_resolve_restart_file', fake_restart)
    monkeypatch.setattr(module, '_resolve_handoff_file', fake_handoff)

    with pytest.raises(_StopRequestedSourceResolution):
        _run_stage_function(module)(
            input_file='input.xyz',
            output_dir=str(tmp_path),
            restart_from=None,
            handoff_from=None,
            environment={'env': 'ok'},
        )

    assert captured == {'restart': None, 'handoff': None}


def test_run_minimize_main_dispatches(monkeypatch):
    captured = {}
    monkeypatch.setattr(run_minimize, 'setup_environment', lambda: {'env': 'ok'})
    monkeypatch.setattr(run_minimize, 'run_minimize_stage', lambda **kwargs: captured.update(kwargs))

    run_minimize.main()

    assert captured['environment'] == {'env': 'ok'}


def test_workflow_main_dispatch_and_failure(monkeypatch, tmp_path):
    captured = {}
    monkeypatch.setattr(run_workflow, 'setup_environment', lambda: {'env': 'ok'})
    monkeypatch.setattr(run_workflow, 'run_workflow', lambda **kwargs: captured.update(kwargs))
    monkeypatch.setattr(sys, 'argv', ['prog', '--resume-dir', str(tmp_path), '--no-resume'])

    run_workflow.main()
    assert captured == {
        'resume_dir': str(tmp_path),
        'resume': False,
        'environment': {'env': 'ok'},
    }

    monkeypatch.setattr(run_workflow, 'run_workflow', lambda **kwargs: (_ for _ in ()).throw(RuntimeError('boom')))
    monkeypatch.setattr(sys, 'argv', ['prog'])
    with pytest.raises(SystemExit, match='1'):
        run_workflow.main()
