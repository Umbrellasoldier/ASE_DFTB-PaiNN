"""
settings.py —— 统一运行设置快照工具

为模拟、工作流和分析任务写入结构化运行配置：
    run_settings.txt
    run_settings.json
"""

import json
import os
import sys
import time
from contextlib import contextmanager
from datetime import datetime

import config


RUN_SETTINGS_TEXT = 'run_settings.txt'
RUN_SETTINGS_JSON = 'run_settings.json'


def _now_iso():
    return datetime.now().isoformat(timespec='seconds')


def _detect_torch_device():
    try:
        import torch
        return 'cuda' if torch.cuda.is_available() else 'cpu'
    except Exception:
        return 'unavailable'


def describe_exception(exc):
    message = str(exc).strip()
    if message:
        return message
    return exc.__class__.__name__


def _sanitize(value):
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    if isinstance(value, dict):
        return {str(key): _sanitize(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_sanitize(item) for item in value]
    item_method = getattr(value, 'item', None)
    if callable(item_method):
        try:
            return _sanitize(item_method())
        except Exception:
            pass
    return str(value)


def _merge_dict(base, updates):
    base = {} if base is None else _sanitize(base)
    if not isinstance(base, dict):
        base = {}
    if not updates:
        return dict(base)

    merged = dict(base)
    for key, value in _sanitize(updates).items():
        existing = merged.get(key)
        if isinstance(existing, dict) and isinstance(value, dict):
            merged[key] = _merge_dict(existing, value)
        else:
            merged[key] = value
    return merged


def _format_scalar(value):
    if value is None:
        return 'null'
    if isinstance(value, bool):
        return 'true' if value else 'false'
    return str(value)


def _format_value(value, indent=0):
    prefix = '  ' * indent
    if isinstance(value, dict):
        if not value:
            return [f'{prefix}(none)']
        lines = []
        for key, item in value.items():
            if isinstance(item, (dict, list)):
                lines.append(f'{prefix}{key}:')
                lines.extend(_format_value(item, indent + 1))
            else:
                lines.append(f'{prefix}{key}: {_format_scalar(item)}')
        return lines

    if isinstance(value, list):
        if not value:
            return [f'{prefix}[]']
        lines = []
        for item in value:
            if isinstance(item, (dict, list)):
                lines.append(f'{prefix}-')
                lines.extend(_format_value(item, indent + 1))
            else:
                lines.append(f'{prefix}- {_format_scalar(item)}')
        return lines

    return [f'{prefix}{_format_scalar(value)}']


def collect_environment_summary(torch_device=None):
    return _sanitize(
        {
            'python_executable': sys.executable,
            'current_working_directory': os.getcwd(),
            'dftb_executable': config.DFTB_EXECUTABLE,
            'dftb_parameter_set_dir': config.DFTB_PARAMETER_SET_DIR,
            'painn_model_file': config.PAINN_MODEL_FILE,
            'omp_num_threads': config.OMP_NUM_THREADS,
            'torch_num_threads': config.TORCH_NUM_THREADS,
            'torch_device': torch_device or _detect_torch_device(),
            'use_painn': config.USE_PAINN,
            'system_periodic': config.SYSTEM_PERIODIC,
            'dftb_label': config.DFTB_LABEL,
        }
    )


def settings_file_paths(output_dir):
    output_dir = os.path.abspath(output_dir)
    return {
        'settings_text_file': os.path.join(output_dir, RUN_SETTINGS_TEXT),
        'settings_json_file': os.path.join(output_dir, RUN_SETTINGS_JSON),
    }


def build_settings_snapshot(
    task_name,
    environment=None,
    task_config=None,
    inputs=None,
    outputs=None,
    status=None,
    metadata=None,
):
    timestamp = _now_iso()
    snapshot = {
        'metadata': _merge_dict(
            {
                'task_name': task_name,
                'snapshot_version': 1,
                'created_at': timestamp,
                'updated_at': timestamp,
            },
            metadata,
        ),
        'environment': _sanitize(environment or {}),
        'task_config': _sanitize(task_config or {}),
        'inputs': _sanitize(inputs or {}),
        'outputs': _sanitize(outputs or {}),
        'status': _merge_dict(
            {
                'state': 'running',
                'started_at': timestamp,
                'completed_at': None,
                'elapsed_seconds': None,
                'error': None,
            },
            status,
        ),
    }
    return snapshot


def render_settings_text(snapshot):
    lines = []
    for section_key, title in (
        ('metadata', 'Metadata'),
        ('environment', 'Environment'),
        ('task_config', 'Task Config'),
        ('inputs', 'Inputs'),
        ('outputs', 'Outputs'),
        ('status', 'Status'),
    ):
        lines.append(title)
        lines.append('-' * len(title))
        lines.extend(_format_value(snapshot.get(section_key, {})))
        lines.append('')
    return '\n'.join(lines).rstrip() + '\n'


def write_settings_snapshot(output_dir, snapshot):
    output_dir = os.path.abspath(output_dir)
    os.makedirs(output_dir, exist_ok=True)

    metadata = _merge_dict(snapshot.get('metadata', {}), {'updated_at': _now_iso()})
    snapshot = _sanitize(
        {
            'metadata': metadata,
            'environment': snapshot.get('environment', {}),
            'task_config': snapshot.get('task_config', {}),
            'inputs': snapshot.get('inputs', {}),
            'outputs': snapshot.get('outputs', {}),
            'status': snapshot.get('status', {}),
        }
    )

    file_paths = settings_file_paths(output_dir)
    with open(file_paths['settings_json_file'], 'w', encoding='utf-8') as handle:
        json.dump(snapshot, handle, indent=2, ensure_ascii=False)
    with open(file_paths['settings_text_file'], 'w', encoding='utf-8') as handle:
        handle.write(render_settings_text(snapshot))
    return snapshot


def load_settings_snapshot(output_dir):
    output_dir = os.path.abspath(output_dir)
    json_file = settings_file_paths(output_dir)['settings_json_file']
    if not os.path.isfile(json_file):
        return None
    with open(json_file, 'r', encoding='utf-8') as handle:
        return json.load(handle)


def initialize_settings_snapshot(
    output_dir,
    task_name,
    environment=None,
    task_config=None,
    inputs=None,
    outputs=None,
    status=None,
    metadata=None,
):
    output_dir = os.path.abspath(output_dir)
    outputs = _merge_dict({'output_dir': output_dir}, outputs)
    outputs = _merge_dict(outputs, settings_file_paths(output_dir))
    snapshot = build_settings_snapshot(
        task_name=task_name,
        environment=environment,
        task_config=task_config,
        inputs=inputs,
        outputs=outputs,
        status=status,
        metadata=metadata,
    )
    return write_settings_snapshot(output_dir, snapshot)


def update_settings_snapshot(output_dir, environment=None, task_config=None, inputs=None, outputs=None, status=None, metadata=None):
    output_dir = os.path.abspath(output_dir)
    snapshot = load_settings_snapshot(output_dir)
    if snapshot is None:
        task_name = 'unknown'
        if metadata and metadata.get('task_name'):
            task_name = metadata['task_name']
        snapshot = build_settings_snapshot(task_name=task_name)

    snapshot['metadata'] = _merge_dict(snapshot.get('metadata', {}), metadata)
    snapshot['environment'] = _merge_dict(snapshot.get('environment', {}), environment)
    snapshot['task_config'] = _merge_dict(snapshot.get('task_config', {}), task_config)
    snapshot['inputs'] = _merge_dict(snapshot.get('inputs', {}), inputs)
    snapshot['outputs'] = _merge_dict(snapshot.get('outputs', {}), outputs)
    snapshot['outputs'] = _merge_dict(snapshot['outputs'], settings_file_paths(output_dir))
    snapshot['status'] = _merge_dict(snapshot.get('status', {}), status)
    return write_settings_snapshot(output_dir, snapshot)


@contextmanager
def managed_settings_snapshot(
    output_dir,
    task_name,
    environment=None,
    task_config=None,
    inputs=None,
    outputs=None,
    status=None,
    metadata=None,
):
    output_dir = os.path.abspath(output_dir)
    initialize_settings_snapshot(
        output_dir=output_dir,
        task_name=task_name,
        environment=environment,
        task_config=task_config,
        inputs=inputs,
        outputs=outputs,
        status=status,
        metadata=metadata,
    )

    runtime = {'inputs': {}, 'outputs': {}, 'status': {}, 'task_config': {}, 'environment': {}, 'metadata': {}}
    started_at = time.time()
    try:
        yield runtime
    except Exception as exc:
        failure_status = _merge_dict(
            runtime.get('status', {}),
            {
                'state': 'failed',
                'completed_at': _now_iso(),
                'elapsed_seconds': round(time.time() - started_at, 6),
                'error': describe_exception(exc),
            },
        )
        update_settings_snapshot(
            output_dir=output_dir,
            environment=runtime.get('environment'),
            task_config=runtime.get('task_config'),
            inputs=runtime.get('inputs'),
            outputs=runtime.get('outputs'),
            status=failure_status,
            metadata=runtime.get('metadata'),
        )
        raise

    success_status = _merge_dict(
        runtime.get('status', {}),
        {
            'state': 'completed',
            'completed_at': _now_iso(),
            'elapsed_seconds': round(time.time() - started_at, 6),
            'error': None,
        },
    )
    update_settings_snapshot(
        output_dir=output_dir,
        environment=runtime.get('environment'),
        task_config=runtime.get('task_config'),
        inputs=runtime.get('inputs'),
        outputs=runtime.get('outputs'),
        status=success_status,
        metadata=runtime.get('metadata'),
    )
