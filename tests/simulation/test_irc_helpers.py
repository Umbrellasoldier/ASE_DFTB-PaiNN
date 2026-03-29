"""
test_irc_helpers.py —— run_irc.py 入口与 CLI 单元测试

测试范围（不依赖 DFTB+/PaiNN）：
    - _resolve_input_file：文件存在 / 缺失 / None 三种情况
    - _load_eigenmode：缺失文件时抛出 FileNotFoundError
    - _build_arg_parser：CLI 参数解析默认值与显式参数
    - main()：参数分发到 run_irc_stage
"""

import sys
from pathlib import Path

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
