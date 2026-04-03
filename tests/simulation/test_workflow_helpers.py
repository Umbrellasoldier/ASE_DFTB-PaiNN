import json
import os
from pathlib import Path

import pytest

import simulation.run_workflow as workflow


def test_validate_stages_accepts_valid_order_and_rejects_invalid():
    assert workflow._validate_stages(['minimize', 'nve', 'nvt']) == ['minimize', 'nve', 'nvt']
    assert workflow._validate_stages(['minimize', 'freq', 'nve', 'nvt']) == ['minimize', 'freq', 'nve', 'nvt']
    assert workflow._validate_stages(['minimize', 'freq']) == ['minimize', 'freq']
    assert workflow._validate_stages(['minimize', 'ts', 'freq']) == ['minimize', 'ts', 'freq']
    assert workflow._validate_stages(['ts', 'freq']) == ['ts', 'freq']
    assert workflow._validate_stages(['ts', 'freq', 'irc']) == ['ts', 'freq', 'irc']
    assert workflow._validate_stages(['minimize', 'ts', 'freq', 'irc', 'nve', 'nvt']) == [
        'minimize', 'ts', 'freq', 'irc', 'nve', 'nvt'
    ]
    with pytest.raises(ValueError, match='必须遵循顺序'):
        workflow._validate_stages(['freq', 'ts'])

    with pytest.raises(ValueError, match='不能为空'):
        workflow._validate_stages([])
    with pytest.raises(ValueError, match='不能包含重复阶段'):
        workflow._validate_stages(['nve', 'nve'])
    with pytest.raises(ValueError, match='包含未知阶段'):
        workflow._validate_stages(['nve', 'xxx'])
    with pytest.raises(ValueError, match='必须遵循顺序'):
        workflow._validate_stages(['nvt', 'nve'])


def test_prepare_workflow_dir_and_status_lifecycle(tmp_path, monkeypatch):
    workflow_dir = tmp_path / 'workflow'
    workflow_dir.mkdir()
    status_path = workflow_dir / 'workflow_status.json'
    status_path.write_text('{}', encoding='utf-8')

    assert workflow._prepare_workflow_dir(resume_dir=workflow_dir, resume=True) == str(workflow_dir)

    monkeypatch.setattr(workflow, 'create_output_dir', lambda name: str(tmp_path / f'new_{name}'))
    assert workflow._prepare_workflow_dir(resume_dir=None, resume=False) == str(tmp_path / 'new_workflow')

    fresh_dir = tmp_path / 'fresh'
    fresh_dir.mkdir()
    status = workflow._load_or_init_status(str(fresh_dir), ['minimize', 'nve'])
    assert status['stage_order'] == ['minimize', 'nve']
    assert Path(fresh_dir / 'workflow_status.json').is_file()

    mismatch_path = tmp_path / 'mismatch'
    mismatch_path.mkdir()
    wrong = workflow._initial_status(str(mismatch_path), ['minimize'])
    with open(mismatch_path / 'workflow_status.json', 'w', encoding='utf-8') as handle:
        json.dump(wrong, handle)
    with pytest.raises(ValueError, match='阶段列表不一致'):
        workflow._load_or_init_status(str(mismatch_path), ['minimize', 'nve'])


def test_workflow_snapshot_outputs_and_stage_file_helpers(tmp_path):
    structure = tmp_path / 'final.xyz'
    structure.write_text('2\n\nH 0 0 0\nH 0 0 0.74\n', encoding='utf-8')
    checkpoint = tmp_path / 'checkpoint.pkl'
    checkpoint.write_bytes(b'x')

    status = workflow._initial_status(str(tmp_path), ['minimize', 'nve'])
    status['stages']['minimize']['status'] = 'completed'
    status['stages']['minimize']['start_mode'] = 'fresh'
    status['stages']['minimize']['result'] = {
        'structure_file': str(structure),
        'checkpoint_file': str(checkpoint),
    }
    outputs = workflow._workflow_snapshot_outputs(str(tmp_path / 'workflow_status.json'), status)

    assert outputs['completed_stages'] == ['minimize']
    assert outputs['stage_start_modes']['minimize'] == 'fresh'
    assert outputs['stage_checkpoint_files']['minimize'] == str(checkpoint)
    assert workflow._stage_input('nve', str(structure)) == str(structure)
    assert workflow._completed_structure(status['stages']['minimize']) == str(structure)
    assert workflow._completed_checkpoint(status['stages']['minimize']) == str(checkpoint)
    assert workflow._default_checkpoint_for(str(tmp_path)).endswith('checkpoint.pkl')


def test_resolve_stage_start_covers_fresh_restart_and_handoff(tmp_path):
    current_checkpoint = tmp_path / 'current.pkl'
    current_checkpoint.write_bytes(b'current')
    upstream_checkpoint = tmp_path / 'upstream.pkl'
    upstream_checkpoint.write_bytes(b'upstream')
    structure_file = tmp_path / 'final.xyz'
    structure_file.write_text('2\n\nH 0 0 0\nH 0 0 0.74\n', encoding='utf-8')

    assert workflow._resolve_stage_start('minimize', 'ignored', True, None, None, None) == {
        'restart_from': None,
        'handoff_from': None,
        'start_mode': 'fresh',
    }
    assert workflow._resolve_stage_start(
        stage='nvt',
        checkpoint_file=str(current_checkpoint),
        resume_enabled=True,
        previous_stage='nve',
        previous_structure=str(structure_file),
        previous_checkpoint=str(upstream_checkpoint),
    ) == {
        'restart_from': str(current_checkpoint),
        'handoff_from': None,
        'start_mode': 'restart',
    }
    assert workflow._resolve_stage_start(
        stage='nvt',
        checkpoint_file=str(tmp_path / 'missing.pkl'),
        resume_enabled=True,
        previous_stage='nve',
        previous_structure=str(structure_file),
        previous_checkpoint=str(upstream_checkpoint),
    ) == {
        'restart_from': None,
        'handoff_from': str(upstream_checkpoint),
        'start_mode': 'handoff',
    }
    assert workflow._resolve_stage_start(
        stage='nve',
        checkpoint_file=str(tmp_path / 'missing.pkl'),
        resume_enabled=False,
        previous_stage='minimize',
        previous_structure=str(structure_file),
        previous_checkpoint=None,
    ) == {
        'restart_from': None,
        'handoff_from': None,
        'start_mode': 'fresh',
    }
    # ts 始终 fresh
    assert workflow._resolve_stage_start(
        stage='ts',
        checkpoint_file=str(current_checkpoint),
        resume_enabled=True,
        previous_stage='minimize',
        previous_structure=str(structure_file),
        previous_checkpoint=str(upstream_checkpoint),
    ) == {
        'restart_from': None,
        'handoff_from': None,
        'start_mode': 'fresh',
    }
    # freq 不论 resume 开关和 checkpoint 是否存在，始终 fresh
    assert workflow._resolve_stage_start(
        stage='freq',
        checkpoint_file=str(current_checkpoint),
        resume_enabled=True,
        previous_stage='minimize',
        previous_structure=str(structure_file),
        previous_checkpoint=str(upstream_checkpoint),
    ) == {
        'restart_from': None,
        'handoff_from': None,
        'start_mode': 'fresh',
    }
    # irc 始终 fresh
    assert workflow._resolve_stage_start(
        stage='irc',
        checkpoint_file=str(current_checkpoint),
        resume_enabled=True,
        previous_stage='freq',
        previous_structure=str(structure_file),
        previous_checkpoint=str(upstream_checkpoint),
    ) == {
        'restart_from': None,
        'handoff_from': None,
        'start_mode': 'fresh',
    }
    with pytest.raises(FileNotFoundError, match='最终 checkpoint'):
        workflow._resolve_stage_start(
            stage='nvt',
            checkpoint_file=str(tmp_path / 'missing.pkl'),
            resume_enabled=True,
            previous_stage='nve',
            previous_structure=str(structure_file),
            previous_checkpoint=str(tmp_path / 'absent.pkl'),
        )


def test_evaluate_gate_for_all_stage_types(tmp_path, monkeypatch):
    structure = tmp_path / 'optimized.xyz'
    structure.write_text('x', encoding='utf-8')

    minimize_gate = workflow._evaluate_gate('minimize', {'success': True, 'structure_file': str(structure)}, None)
    assert minimize_gate['passed'] is True

    monkeypatch.setattr(workflow.config, 'WORKFLOW_NVE_MAX_R', 1e-3)
    assert workflow._evaluate_gate('nve', {}, {'r': 5e-4})['passed'] is True
    assert workflow._evaluate_gate('nve', {}, {'r': 2e-3})['passed'] is False

    monkeypatch.setattr(workflow.config, 'WORKFLOW_NVT_MAX_TEMP_DEVIATION_RATIO', 0.05)
    assert workflow._evaluate_gate('nvt', {}, {'temp_mean': 300.0, 'temp_deviation_ratio': 0.03})['passed'] is True
    assert workflow._evaluate_gate('nvt', {}, {'temp_mean': 300.0, 'temp_deviation_ratio': 0.07})['passed'] is False

    monkeypatch.setattr(workflow.config, 'WORKFLOW_NPT_MAX_TEMP_DEVIATION_RATIO', 0.05)
    monkeypatch.setattr(workflow.config, 'WORKFLOW_NPT_MAX_PRESSURE_DEVIATION_RATIO', 0.10)
    assert workflow._evaluate_gate(
        'npt',
        {},
        {'temp_mean': 300.0, 'pressure_mean': 1.0, 'temp_deviation_ratio': 0.04, 'pressure_deviation_ratio': 0.08},
    )['passed'] is True
    assert workflow._evaluate_gate(
        'npt',
        {},
        {'temp_mean': 300.0, 'pressure_mean': 1.0, 'temp_deviation_ratio': 0.06, 'pressure_deviation_ratio': 0.08},
    )['passed'] is False

    # ts 门控
    monkeypatch.setattr(workflow.config, 'WORKFLOW_TS_REQUIRE_NEGATIVE_CURVATURE', True)
    assert workflow._evaluate_gate('ts', {'converged': True, 'curvature': -0.5, 'structure_file': str(structure)}, None)['passed'] is True
    assert workflow._evaluate_gate('ts', {'converged': True, 'curvature': 0.5, 'structure_file': str(structure)}, None)['passed'] is False
    assert workflow._evaluate_gate('ts', {'converged': False, 'curvature': -0.5, 'structure_file': str(structure)}, None)['passed'] is False

    monkeypatch.setattr(workflow.config, 'WORKFLOW_TS_REQUIRE_NEGATIVE_CURVATURE', False)
    assert workflow._evaluate_gate('ts', {'converged': True, 'curvature': 0.5, 'structure_file': str(structure)}, None)['passed'] is True

    # freq 门控
    monkeypatch.setattr(workflow.config, 'WORKFLOW_FREQ_MAX_IMAGINARY_MODES', 0)
    assert workflow._evaluate_gate('freq', {'n_imaginary_modes': 0, 'success': True}, None)['passed'] is True
    assert workflow._evaluate_gate('freq', {'n_imaginary_modes': 3, 'success': True}, None)['passed'] is False

    monkeypatch.setattr(workflow.config, 'WORKFLOW_FREQ_MAX_IMAGINARY_MODES', 3)
    assert workflow._evaluate_gate('freq', {'n_imaginary_modes': 2, 'success': True}, None)['passed'] is True
    assert workflow._evaluate_gate('freq', {'n_imaginary_modes': 4, 'success': True}, None)['passed'] is False

    # irc 门控
    monkeypatch.setattr(workflow.config, 'WORKFLOW_IRC_REQUIRE_BOTH_DIRECTIONS', True)
    assert workflow._evaluate_gate(
        'irc',
        {'forward_converged': True, 'reverse_converged': True,
         'structure_file': str(structure),
         'energy_barrier_forward_eV': 0.5, 'energy_barrier_reverse_eV': 0.3},
        None,
    )['passed'] is True
    assert workflow._evaluate_gate(
        'irc',
        {'forward_converged': True, 'reverse_converged': False,
         'structure_file': str(structure)},
        None,
    )['passed'] is False
    assert workflow._evaluate_gate(
        'irc',
        {'forward_converged': True, 'reverse_converged': True,
         'structure_file': str(tmp_path / 'absent.xyz')},
        None,
    )['passed'] is False

    monkeypatch.setattr(workflow.config, 'WORKFLOW_IRC_REQUIRE_BOTH_DIRECTIONS', False)
    assert workflow._evaluate_gate(
        'irc',
        {'forward_converged': True, 'reverse_converged': False,
         'structure_file': str(structure)},
        None,
    )['passed'] is True


def test_run_stage_analysis_dispatch(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(workflow.config, 'WORKFLOW_ENABLE_ANALYSIS', True)
    monkeypatch.setattr(workflow.config, 'ANALYZE_SKIP_STEPS', 7)
    monkeypatch.setattr(workflow, 'analyze_nve', lambda log, skip, output_dir=None, generate_plots=None: calls.append(('nve', log, skip, output_dir, generate_plots)) or {'stage': 'nve'})
    monkeypatch.setattr(workflow, 'analyze_nvt', lambda log, skip, output_dir=None, generate_plots=None: calls.append(('nvt', log, skip, output_dir, generate_plots)) or {'stage': 'nvt'})
    monkeypatch.setattr(workflow, 'analyze_npt', lambda log, skip, output_dir=None, generate_plots=None: calls.append(('npt', log, skip, output_dir, generate_plots)) or {'stage': 'npt'})

    stage_result = {'log_file': 'stage.log', 'output_dir': str(tmp_path)}
    assert workflow._run_stage_analysis('minimize', stage_result) is None
    assert workflow._run_stage_analysis('ts', {'stage': 'ts', 'output_dir': str(tmp_path)}) is None
    assert workflow._run_stage_analysis('freq', {'stage': 'freq', 'csv_file': 'freq.csv', 'output_dir': str(tmp_path)}) is None
    assert workflow._run_stage_analysis('irc', {'stage': 'irc', 'energies_file': 'irc_energies.csv', 'output_dir': str(tmp_path)}) is None
    assert workflow._run_stage_analysis('nve', stage_result) == {'stage': 'nve'}
    assert workflow._run_stage_analysis('nvt', stage_result) == {'stage': 'nvt'}
    assert workflow._run_stage_analysis('npt', stage_result) == {'stage': 'npt'}
    assert calls[0][2] == 7
    assert calls[0][4] is True


def test_run_workflow_restores_irc_runtime_inputs_between_runs(tmp_path, monkeypatch):
    created_workflows = []

    def fake_create_output_dir(name):
        path = tmp_path / f'workflow_{len(created_workflows)}'
        path.mkdir()
        created_workflows.append(path)
        return str(path)

    def write_structure(path):
        Path(path).write_text('2\n\nH 0 0 0\nH 0 0 0.74\n', encoding='utf-8')

    irc_calls = []

    def run_ts_stage(input_file=None, output_dir=None, show_guidance=None, environment=None):
        structure = Path(output_dir) / 'ts.xyz'
        eigenmode = Path(output_dir) / 'eigenmode.log'
        write_structure(structure)
        eigenmode.write_text('mode', encoding='utf-8')
        return {
            'stage': 'ts',
            'converged': True,
            'curvature': -0.5,
            'structure_file': str(structure),
            'eigenmode_log_file': str(eigenmode),
            'output_dir': str(output_dir),
        }

    def run_freq_stage(input_file=None, output_dir=None, show_guidance=None, environment=None):
        return {
            'stage': 'freq',
            'success': True,
            'n_imaginary_modes': 1,
            'output_dir': str(output_dir),
        }

    def run_irc_stage(input_file=None, output_dir=None, show_guidance=None, environment=None):
        structure = Path(output_dir) / 'irc_forward.xyz'
        write_structure(structure)
        irc_calls.append((workflow.config.IRC_EIGENMODE_FILE, workflow.config.IRC_FREQ_CACHE_DIR))
        return {
            'stage': 'irc',
            'success': True,
            'structure_file': str(structure),
            'forward_converged': True,
            'reverse_converged': True,
            'energy_barrier_forward_eV': 0.5,
            'energy_barrier_reverse_eV': 0.3,
        }

    monkeypatch.setattr(workflow, 'create_output_dir', fake_create_output_dir)
    monkeypatch.setattr(workflow, 'load_settings_snapshot', lambda *args, **kwargs: None)
    monkeypatch.setattr(workflow, 'initialize_settings_snapshot', lambda *args, **kwargs: None)
    monkeypatch.setattr(workflow, 'update_settings_snapshot', lambda *args, **kwargs: None)
    monkeypatch.setattr(workflow.config, 'WORKFLOW_STAGES', ['ts', 'freq', 'irc'])
    monkeypatch.setattr(workflow.config, 'WORKFLOW_RESUME', False)
    monkeypatch.setattr(workflow.config, 'WORKFLOW_STOP_ON_FAILURE', True)
    monkeypatch.setattr(workflow.config, 'WORKFLOW_ENABLE_ANALYSIS', False)
    monkeypatch.setattr(workflow.config, 'WORKFLOW_TS_REQUIRE_NEGATIVE_CURVATURE', True)
    monkeypatch.setattr(workflow.config, 'WORKFLOW_FREQ_MAX_IMAGINARY_MODES', 2)
    monkeypatch.setattr(workflow.config, 'WORKFLOW_IRC_REQUIRE_BOTH_DIRECTIONS', True)
    monkeypatch.setattr(workflow.config, 'IRC_EIGENMODE_FILE', None)
    monkeypatch.setattr(workflow.config, 'IRC_FREQ_CACHE_DIR', None)
    monkeypatch.setitem(workflow._STAGE_RUNNERS, 'ts', run_ts_stage)
    monkeypatch.setitem(workflow._STAGE_RUNNERS, 'freq', run_freq_stage)
    monkeypatch.setitem(workflow._STAGE_RUNNERS, 'irc', run_irc_stage)

    status_1 = workflow.run_workflow(resume=False, environment={'env': 'mock'})
    status_2 = workflow.run_workflow(resume=False, environment={'env': 'mock'})

    assert irc_calls == [
        (
            status_1['stages']['ts']['result']['eigenmode_log_file'],
            status_1['stages']['freq']['result']['output_dir'],
        ),
        (
            status_2['stages']['ts']['result']['eigenmode_log_file'],
            status_2['stages']['freq']['result']['output_dir'],
        ),
    ]
    assert workflow.config.IRC_EIGENMODE_FILE is None
    assert workflow.config.IRC_FREQ_CACHE_DIR is None
