"""
test_freq_helpers.py —— run_freq.py 入口与 CLI 单元测试

测试范围（不依赖 DFTB+/PaiNN）：
    - _resolve_input_file：文件存在 / 缺失两种情况
    - _frequencies_to_signed_cm1：实频与虚频的转换正确性
    - _build_arg_parser：CLI 参数解析
    - main()：参数分发到 run_freq_stage
"""

import sys

import numpy as np
import pytest

import simulation.run_freq as run_freq


def test_resolve_input_file_existing(tmp_path):
    structure = tmp_path / 'opt.xyz'
    structure.write_text('2\n\nH 0 0 0\nO 0 0 0.96\n', encoding='utf-8')
    result = run_freq._resolve_input_file(str(structure))
    assert result == str(structure)


def test_resolve_input_file_missing(tmp_path):
    with pytest.raises(FileNotFoundError):
        run_freq._resolve_input_file(str(tmp_path / 'missing.xyz'))


def test_resolve_input_file_none():
    with pytest.raises(FileNotFoundError):
        run_freq._resolve_input_file(None)


def test_frequencies_to_signed_cm1_real_modes():
    freqs_complex = np.array([0.0 + 0.0j, 500.0 + 0.0j, 3500.0 + 0.0j])
    result = run_freq._frequencies_to_signed_cm1(freqs_complex)
    np.testing.assert_allclose(result, [0.0, 500.0, 3500.0])


def test_frequencies_to_signed_cm1_imaginary_modes():
    freqs_complex = np.array([0.0 + 200.0j, 0.0 + 50.0j, 1000.0 + 0.0j])
    result = run_freq._frequencies_to_signed_cm1(freqs_complex)
    assert result[0] == pytest.approx(-200.0)
    assert result[1] == pytest.approx(-50.0)
    assert result[2] == pytest.approx(1000.0)


def test_frequencies_to_signed_cm1_mixed():
    freqs_complex = np.array([0.0 + 100.0j, 300.0 + 0.0j, 0.0 + 1.0j, 3400.0 + 0.0j])
    result = run_freq._frequencies_to_signed_cm1(freqs_complex)
    assert result[0] == pytest.approx(-100.0)
    assert result[1] == pytest.approx(300.0)
    assert result[2] == pytest.approx(-1.0)
    assert result[3] == pytest.approx(3400.0)


def test_build_arg_parser_defaults(monkeypatch):
    monkeypatch.setattr(sys, 'argv', ['prog'])
    args = run_freq._build_arg_parser().parse_args()
    assert args.input_file is None
    assert args.output_dir is None


def test_build_arg_parser_explicit(monkeypatch):
    monkeypatch.setattr(sys, 'argv', ['prog', '--input-file', 'opt.xyz', '--output-dir', 'out/'])
    args = run_freq._build_arg_parser().parse_args()
    assert args.input_file == 'opt.xyz'
    assert args.output_dir == 'out/'


def test_freq_main_dispatches_args(monkeypatch):
    captured = {}
    monkeypatch.setattr(run_freq, 'setup_environment', lambda: {'env': 'ok'})
    monkeypatch.setattr(run_freq, 'run_freq_stage', lambda **kwargs: captured.update(kwargs))
    monkeypatch.setattr(sys, 'argv', ['prog', '--input-file', 'a.xyz', '--output-dir', 'out'])

    run_freq.main()

    assert captured['input_file'] == 'a.xyz'
    assert captured['output_dir'] == 'out'
    assert captured['environment'] == {'env': 'ok'}


def test_freq_main_dispatches_no_args(monkeypatch):
    captured = {}
    monkeypatch.setattr(run_freq, 'setup_environment', lambda: {'env': 'ok'})
    monkeypatch.setattr(run_freq, 'run_freq_stage', lambda **kwargs: captured.update(kwargs))
    monkeypatch.setattr(sys, 'argv', ['prog'])

    run_freq.main()

    assert captured['input_file'] is None
    assert captured['output_dir'] is None
    assert captured['environment'] == {'env': 'ok'}
