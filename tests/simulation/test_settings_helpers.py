import json
from pathlib import Path

import numpy as np
import pytest

import simulation.settings as settings


class _ScalarBox:
    def __init__(self, value):
        self._value = value

    def item(self):
        return self._value


class _BlankError(Exception):
    def __str__(self):
        return ''


def test_describe_exception_and_sanitize():
    assert settings.describe_exception(RuntimeError('boom')) == 'boom'
    assert settings.describe_exception(_BlankError()) == '_BlankError'

    sanitized = settings._sanitize(
        {
            'num': _ScalarBox(3),
            'set_value': {1, 2},
            'nested': [_ScalarBox(4), {'x': np.int64(5)}],
        }
    )
    assert sanitized['num'] == 3
    assert sorted(sanitized['set_value']) == [1, 2]
    assert sanitized['nested'][0] == 4
    assert sanitized['nested'][1]['x'] == 5


def test_merge_and_format_helpers():
    merged = settings._merge_dict({'a': 1, 'nested': {'x': 1}}, {'nested': {'y': 2}, 'b': True})
    assert merged == {'a': 1, 'nested': {'x': 1, 'y': 2}, 'b': True}

    formatted = settings._format_value({'a': 1, 'items': [2, {'x': False}]})
    assert 'a: 1' in formatted
    assert 'items:' in formatted
    assert any(line.strip() == '- 2' for line in formatted)
    assert any(line.strip() == 'x: false' for line in formatted)


def test_collect_environment_summary_and_file_paths(monkeypatch, tmp_path):
    monkeypatch.setattr(settings.config, 'DFTB_EXECUTABLE', '/bin/dftb+')
    monkeypatch.setattr(settings.config, 'DFTB_PARAMETER_SET_DIR', '/params')
    monkeypatch.setattr(settings.config, 'PAINN_MODEL_FILE', '/model')
    monkeypatch.setattr(settings.config, 'OMP_NUM_THREADS', 8)
    monkeypatch.setattr(settings.config, 'TORCH_NUM_THREADS', 2)
    monkeypatch.setattr(settings.config, 'USE_PAINN', False)
    monkeypatch.setattr(settings.config, 'SYSTEM_PERIODIC', True)
    monkeypatch.setattr(settings.config, 'DFTB_LABEL', 'unit')

    summary = settings.collect_environment_summary(torch_device='cpu')
    assert summary['torch_device'] == 'cpu'
    assert summary['dftb_label'] == 'unit'

    paths = settings.settings_file_paths(tmp_path)
    assert paths['settings_json_file'].endswith('run_settings.json')
    assert paths['settings_text_file'].endswith('run_settings.txt')


def test_initialize_update_load_and_render_snapshot(tmp_path, monkeypatch):
    times = iter(['2026-03-16T10:00:00', '2026-03-16T10:05:00', '2026-03-16T10:10:00'])
    monkeypatch.setattr(settings, '_now_iso', lambda: next(times))

    snapshot = settings.initialize_settings_snapshot(
        output_dir=tmp_path,
        task_name='unit',
        environment={'torch': 'cpu'},
        task_config={'steps': 10},
        inputs={'input': 'a.xyz'},
        outputs={'artifact': 'out.dat'},
        metadata={'source': 'test'},
    )
    assert snapshot['metadata']['task_name'] == 'unit'
    assert snapshot['outputs']['output_dir'] == str(tmp_path)

    updated = settings.update_settings_snapshot(
        tmp_path,
        outputs={'result': 'done'},
        status={'state': 'completed'},
        metadata={'extra': 'value'},
    )
    assert updated['outputs']['result'] == 'done'
    assert updated['status']['state'] == 'completed'
    assert updated['metadata']['extra'] == 'value'

    loaded = settings.load_settings_snapshot(tmp_path)
    assert loaded == updated
    rendered = settings.render_settings_text(loaded)
    assert 'Metadata' in rendered
    assert 'Task Config' in rendered


def test_managed_settings_snapshot_success_and_failure(tmp_path):
    success_dir = tmp_path / 'success'
    with settings.managed_settings_snapshot(success_dir, 'task') as runtime:
        runtime['outputs']['file'] = 'ok.txt'
        runtime['status']['detail'] = 'done'

    success = settings.load_settings_snapshot(success_dir)
    assert success['status']['state'] == 'completed'
    assert success['outputs']['file'] == 'ok.txt'

    fail_dir = tmp_path / 'failed'
    with pytest.raises(RuntimeError, match='boom'):
        with settings.managed_settings_snapshot(fail_dir, 'task') as runtime:
            runtime['inputs']['stage'] = 'x'
            raise RuntimeError('boom')

    failed = settings.load_settings_snapshot(fail_dir)
    assert failed['status']['state'] == 'failed'
    assert failed['status']['error'] == 'boom'
    assert failed['inputs']['stage'] == 'x'
