from pathlib import Path

import numpy as np
import pytest

import analysis.analyze as analyze


def test_basic_helper_functions(tmp_path, monkeypatch, capsys):
    assert analyze.block_average(np.array([1.0, 2.0, 3.0, 4.0]), 2) == (2.5, 1.0)
    mean_one, err_one = analyze.block_average(np.array([3.0]), 5)
    assert mean_one == 3.0
    assert err_one == 0.0
    with pytest.raises(ValueError, match='空数据'):
        analyze.block_average(np.array([]), 2)

    np.testing.assert_allclose(analyze.moving_average([1, 2, 3, 4], 2), np.array([1.5, 2.5, 3.5]))
    np.testing.assert_allclose(analyze.moving_average([1, 2], 1), np.array([1, 2]))

    log_file = tmp_path / 'test.log'
    log_file.write_text('x', encoding='utf-8')
    monkeypatch.chdir(tmp_path)
    assert analyze._resolve_log('test.log') == str(log_file)

    assert analyze._normalize_skip(4, 2) == 2
    assert analyze._normalize_skip(4, 10) == 3
    assert '自动调整为 3' in capsys.readouterr().out
    with pytest.raises(ValueError, match='skip 不能为负数'):
        analyze._normalize_skip(4, -1)
    with pytest.raises(ValueError, match='没有可用数据'):
        analyze._normalize_skip(0, 0)

    output_dir = analyze._prepare_output_dir('nve', output_dir=tmp_path / 'plots')
    assert output_dir == str(tmp_path / 'plots')
    assert (tmp_path / 'plots').is_dir()


def test_parse_log_helpers(fixtures_dir):
    nve = analyze.parse_nve_log(fixtures_dir / 'sample_nve.log')
    assert nve[0].tolist() == [0, 1, 2, 3]
    assert nve[3][0] == -1.0
    assert nve[6][-1] == 302.0

    nvt = analyze.parse_nvt_log(fixtures_dir / 'sample_nvt.log')
    assert nvt[3].tolist() == [298.0, 300.0, 302.0, 299.0]
    assert nvt[4][-1] == -0.985

    npt = analyze.parse_npt_log(fixtures_dir / 'sample_npt.log')
    assert npt[2].tolist() == [1.0, 0.8, 1.2, 1.1]
    assert npt[4][-1] == 10.12


def test_analyze_nve_and_nvt_metrics(fixtures_dir, tmp_path, monkeypatch):
    monkeypatch.setattr(analyze.config, 'BLOCK_SIZE', 2)
    monkeypatch.setattr(analyze.config, 'ANALYZE_MOVING_AVG_WINDOW', 2)
    monkeypatch.setattr(analyze.config, 'ANALYZE_DPI', 80)
    monkeypatch.setattr(analyze.config, 'NVT_TEMPERATURE_K', 300.0)

    nve_metrics = analyze.analyze_nve(
        str(fixtures_dir / 'sample_nve.log'),
        skip=1,
        output_dir=tmp_path / 'nve',
        generate_plots=False,
    )
    assert nve_metrics['analysis_type'] == 'nve'
    assert nve_metrics['frames'] == 4
    assert nve_metrics['skip'] == 1
    assert nve_metrics['r'] > 0
    assert Path(nve_metrics['output_dir']).is_dir()

    nvt_metrics = analyze.analyze_nvt(
        str(fixtures_dir / 'sample_nvt.log'),
        skip=1,
        output_dir=tmp_path / 'nvt',
        generate_plots=False,
    )
    assert nvt_metrics['analysis_type'] == 'nvt'
    assert nvt_metrics['frames'] == 4
    assert nvt_metrics['temp_mean'] == pytest.approx((300.0 + 302.0 + 299.0) / 3.0)
    assert nvt_metrics['temp_deviation_ratio'] < 0.01


def test_analyze_npt_metrics_with_compare_log(fixtures_dir, tmp_path, monkeypatch):
    monkeypatch.setattr(analyze.config, 'BLOCK_SIZE', 2)
    monkeypatch.setattr(analyze.config, 'ANALYZE_DPI', 80)
    monkeypatch.setattr(analyze.config, 'NPT_TEMPERATURE_K', 300.0)
    monkeypatch.setattr(analyze.config, 'NPT_PRESSURE_BAR', 1.0)

    metrics = analyze.analyze_npt(
        str(fixtures_dir / 'sample_npt.log'),
        skip=1,
        log_file2=str(fixtures_dir / 'compare_npt.log'),
        output_dir=tmp_path / 'npt',
        generate_plots=True,
    )

    assert metrics['analysis_type'] == 'npt'
    assert metrics['frames'] == 4
    assert metrics['temp_mean'] == pytest.approx((300.0 + 301.0 + 300.0) / 3.0)
    assert metrics['pressure_mean'] == pytest.approx((0.8 + 1.2 + 1.1) / 3.0)
    assert metrics['final_volume'] == pytest.approx(10.12)
    assert (tmp_path / 'npt' / 'npt_stability.png').is_file()


def test_main_routes_and_handles_errors(monkeypatch):
    calls = []
    monkeypatch.setattr(analyze, 'analyze_nve', lambda log_file, skip: calls.append(('nve', log_file, skip)))
    monkeypatch.setattr(analyze, '_resolve_log', lambda path: '/abs/found.log')
    monkeypatch.setattr(analyze.os.path, 'isfile', lambda path: True)
    monkeypatch.setattr(analyze.sys, 'argv', ['prog', 'nve', 'input.log', '--skip', '5'])

    analyze.main()
    assert calls == [('nve', 'input.log', 5)]

    monkeypatch.setattr(analyze.sys, 'argv', ['prog', 'nve', 'missing.log'])
    monkeypatch.setattr(analyze.os.path, 'isfile', lambda path: False)
    with pytest.raises(SystemExit, match='1'):
        analyze.main()
