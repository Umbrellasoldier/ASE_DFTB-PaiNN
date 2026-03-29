"""
test_ts_helpers.py —— run_ts.py 入口与 CLI 单元测试

测试范围（不依赖 DFTB+/PaiNN）：
    - _resolve_input_file：文件存在 / 缺失 / None 三种情况
    - _build_arg_parser：CLI 参数解析默认值与显式参数
    - main()：参数分发到 run_ts_stage
"""

import sys
from pathlib import Path

import pytest

import simulation.run_ts as run_ts


def test_resolve_input_file_existing(tmp_path):
    structure = tmp_path / 'ts_guess.xyz'
    structure.write_text('2\n\nH 0 0 0\nH 0 0 0.74\n', encoding='utf-8')
    result = run_ts._resolve_input_file(str(structure))
    assert result == str(structure)


def test_resolve_input_file_missing(tmp_path):
    with pytest.raises(FileNotFoundError):
        run_ts._resolve_input_file(str(tmp_path / 'missing.xyz'))


def test_resolve_input_file_none():
    with pytest.raises(FileNotFoundError):
        run_ts._resolve_input_file(None)


def test_build_arg_parser_defaults(monkeypatch):
    monkeypatch.setattr(sys, 'argv', ['run_ts.py'])
    args = run_ts._build_arg_parser().parse_args()
    assert args.input_file is None
    assert args.output_dir is None


def test_build_arg_parser_explicit(monkeypatch, tmp_path):
    structure = tmp_path / 'ts_guess.xyz'
    structure.write_text('x', encoding='utf-8')
    out_dir = str(tmp_path / 'out')
    monkeypatch.setattr(sys, 'argv', [
        'run_ts.py',
        '--input-file', str(structure),
        '--output-dir', out_dir,
    ])
    args = run_ts._build_arg_parser().parse_args()
    assert args.input_file == str(structure)
    assert args.output_dir == out_dir


def test_ts_main_dispatches_args(monkeypatch, tmp_path):
    structure = tmp_path / 'ts_guess.xyz'
    structure.write_text('x', encoding='utf-8')
    out_dir = str(tmp_path / 'out')
    monkeypatch.setattr(sys, 'argv', [
        'run_ts.py',
        '--input-file', str(structure),
        '--output-dir', out_dir,
    ])
    calls = []
    monkeypatch.setattr(run_ts, 'setup_environment', lambda: {'env': 'mock'})
    monkeypatch.setattr(run_ts, 'run_ts_stage', lambda **kwargs: calls.append(kwargs))
    run_ts.main()
    assert len(calls) == 1
    assert calls[0]['input_file'] == str(structure)
    assert calls[0]['output_dir'] == out_dir
    assert calls[0]['environment'] == {'env': 'mock'}


def test_ts_main_dispatches_no_args(monkeypatch):
    monkeypatch.setattr(sys, 'argv', ['run_ts.py'])
    calls = []
    monkeypatch.setattr(run_ts, 'setup_environment', lambda: {'env': 'mock'})
    monkeypatch.setattr(run_ts, 'run_ts_stage', lambda **kwargs: calls.append(kwargs))
    run_ts.main()
    assert len(calls) == 1
    assert calls[0]['input_file'] is None
    assert calls[0]['output_dir'] is None
