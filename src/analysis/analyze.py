"""
analyze.py —— 统一分析工具

用法：
    python analysis/analyze.py nve nve_info.log
    python analysis/analyze.py nvt nvt_info.log --skip 500
    python analysis/analyze.py npt npt_info.log [second_npt_info.log]
"""

import argparse
import os
import re
import sys
import time

import numpy as np

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)

import config
from simulation.calculators import create_output_dir
from simulation.settings import collect_environment_summary, managed_settings_snapshot


def block_average(data, block_size):
    """块平均法误差估计，正确处理时间序列的自相关。"""
    if len(data) == 0:
        raise ValueError('block_average 收到空数据。')
    if len(data) == 1:
        return float(data[0]), 0.0

    n_blocks = len(data) // block_size
    if n_blocks < 2:
        return float(np.mean(data)), float(np.std(data, ddof=1) / np.sqrt(len(data)))

    block_means = [np.mean(data[index * block_size:(index + 1) * block_size]) for index in range(n_blocks)]
    return float(np.mean(block_means)), float(np.std(block_means, ddof=1) / np.sqrt(n_blocks))


def parse_nve_log(filename):
    """解析 NVE 日志文件。"""
    pattern = re.compile(
        r"Step:\s*(\d+).*?"
        r"N:\s*(\d+).*?"
        r"V:\s*([-\d.]+).*?"
        r"Etot:\s*([-\d.]+)\s*eV.*?"
        r"Epot:\s*([-\d.]+)\s*eV.*?"
        r"Ekin:\s*([-\d.]+)\s*eV"
    )
    temp_pat = re.compile(r"T:\s*([-\d.]+)\s*K")
    steps, ns, vols, etots, epots, ekins, temps = [], [], [], [], [], [], []
    with open(filename, 'r') as handle:
        for line in handle:
            match = pattern.search(line)
            if match:
                steps.append(int(match.group(1)))
                ns.append(int(match.group(2)))
                vols.append(float(match.group(3)))
                etots.append(float(match.group(4)))
                epots.append(float(match.group(5)))
                ekins.append(float(match.group(6)))
                temp_match = temp_pat.search(line)
                temps.append(float(temp_match.group(1)) if temp_match else float('nan'))
    return (
        np.array(steps), np.array(ns), np.array(vols), np.array(etots),
        np.array(epots), np.array(ekins), np.array(temps),
    )


def parse_nvt_log(filename):
    """解析 NVT 日志文件。"""
    pattern = re.compile(
        r"Step:\s*(\d+).*?"
        r"N:\s*(\d+).*?"
        r"V:\s*([-\d.]+).*?"
        r"T:\s*([-\d.]+)\s*K"
    )
    energy_pat = re.compile(
        r"Etot:\s*([-\d.]+)\s*eV.*?"
        r"Epot:\s*([-\d.]+)\s*eV.*?"
        r"Ekin:\s*([-\d.]+)\s*eV"
    )
    steps, ns, vols, temps, etots, epots, ekins = [], [], [], [], [], [], []
    with open(filename, 'r') as handle:
        for line in handle:
            match = pattern.search(line)
            if match:
                steps.append(int(match.group(1)))
                ns.append(int(match.group(2)))
                vols.append(float(match.group(3)))
                temps.append(float(match.group(4)))
                energy_match = energy_pat.search(line)
                if energy_match:
                    etots.append(float(energy_match.group(1)))
                    epots.append(float(energy_match.group(2)))
                    ekins.append(float(energy_match.group(3)))
                else:
                    etots.append(float('nan'))
                    epots.append(float('nan'))
                    ekins.append(float('nan'))
    return (
        np.array(steps), np.array(ns), np.array(vols), np.array(temps),
        np.array(etots), np.array(epots), np.array(ekins),
    )


def parse_npt_log(filename):
    """解析 NPT 日志文件。"""
    pattern = re.compile(
        r"Step:\s*(\d+).*?"
        r"N:\s*(\d+).*?"
        r"P:\s*([-\d.]+)\s*bar.*?"
        r"T:\s*([-\d.]+)\s*K"
    )
    vol_pat = re.compile(r"V:\s*([-\d.]+)\s*Å")
    energy_pat = re.compile(
        r"Etot:\s*([-\d.]+)\s*eV.*?"
        r"Epot:\s*([-\d.]+)\s*eV.*?"
        r"Ekin:\s*([-\d.]+)\s*eV"
    )
    steps, ns, press, temps, vols, etots, epots, ekins = [], [], [], [], [], [], [], []
    with open(filename, 'r') as handle:
        for line in handle:
            match = pattern.search(line)
            if match:
                steps.append(int(match.group(1)))
                ns.append(int(match.group(2)))
                press.append(float(match.group(3)))
                temps.append(float(match.group(4)))
                volume_match = vol_pat.search(line)
                vols.append(float(volume_match.group(1)) if volume_match else float('nan'))
                energy_match = energy_pat.search(line)
                if energy_match:
                    etots.append(float(energy_match.group(1)))
                    epots.append(float(energy_match.group(2)))
                    ekins.append(float(energy_match.group(3)))
                else:
                    etots.append(float('nan'))
                    epots.append(float('nan'))
                    ekins.append(float('nan'))
    return (
        np.array(steps), np.array(ns), np.array(press), np.array(temps),
        np.array(vols), np.array(etots), np.array(epots), np.array(ekins),
    )


def moving_average(data, window):
    if window <= 1:
        return np.array(data)
    weights = np.ones(window) / window
    return np.convolve(data, weights, 'valid')


def _resolve_log(log_file):
    """将日志文件路径解析为绝对路径（支持相对于 src/ 或当前 cwd）。"""
    if os.path.isabs(log_file):
        return log_file

    candidates = [
        os.path.join(os.getcwd(), log_file),
        os.path.join(_src_dir, log_file),
    ]
    for candidate in candidates:
        if os.path.isfile(candidate):
            return os.path.abspath(candidate)
    return os.path.abspath(log_file)


def _normalize_skip(total_frames, skip):
    if total_frames <= 0:
        raise ValueError('日志中没有可用数据。')
    if skip < 0:
        raise ValueError('skip 不能为负数。')
    if skip >= total_frames:
        adjusted = max(0, total_frames - 1)
        print(f'提示：skip={skip} 超过数据长度，自动调整为 {adjusted}。')
        return adjusted
    return skip


def _prepare_output_dir(task_name, output_dir=None):
    if output_dir is None:
        return create_output_dir(f'analyze_{task_name}')
    os.makedirs(output_dir, exist_ok=True)
    return os.path.abspath(output_dir)


def analyze_nve(log_file, skip, output_dir=None, generate_plots=True):
    requested_log = log_file
    skip = config.ANALYZE_SKIP_STEPS if skip is None else skip
    output_dir = _prepare_output_dir('nve', output_dir)
    environment = collect_environment_summary()
    task_config = {
        'analysis_type': 'nve',
        'skip': int(skip),
        'generate_plots': bool(generate_plots),
        'block_size': config.BLOCK_SIZE,
        'moving_average_window': config.ANALYZE_MOVING_AVG_WINDOW,
        'dpi': config.ANALYZE_DPI,
    }
    metrics = None
    plot_files = []
    started = time.time()

    with managed_settings_snapshot(
        output_dir=output_dir,
        task_name='analysis_nve',
        environment=environment,
        task_config=task_config,
        inputs={'log_file': requested_log},
        outputs={'expected_plots': ['nve_energy.png', 'nve_temperature.png'] if generate_plots else []},
        metadata={'source': 'analysis'},
    ) as snapshot:
        log_file = _resolve_log(requested_log)
        snapshot['inputs'].update({'resolved_log_file': log_file})
        print(f'读取 NVE 日志：{log_file}')
        steps, ns, vols, etots, epots, ekins, temps = parse_nve_log(log_file)

        if len(steps) == 0:
            raise ValueError('未从日志文件中提取到 NVE 数据，请检查日志格式。')

        skip = _normalize_skip(len(steps), skip)
        print(f'共读取 {len(steps)} 帧，跳过前 {skip} 帧进行统计。')

        etot_cut = etots[skip:]
        ekin_cut = ekins[skip:]
        steps_cut = steps[skip:]

        std_etot = float(np.std(etot_cut))
        std_ekin = float(np.std(ekin_cut))
        r_value = std_etot / std_ekin if std_ekin > 0 else 0.0
        slope = float(np.polyfit(steps_cut, etot_cut, 1)[0]) if len(steps_cut) >= 2 else 0.0
        block_size = config.BLOCK_SIZE
        etot_mean, etot_err = block_average(etot_cut, block_size)

        metrics = {
            'analysis_type': 'nve',
            'log_file': log_file,
            'frames': int(len(steps)),
            'skip': int(skip),
            'std_etot': std_etot,
            'std_ekin': std_ekin,
            'r': float(r_value),
            'energy_drift_per_step': slope,
            'etot_mean': etot_mean,
            'etot_error': etot_err,
            'output_dir': output_dir,
        }

        print('\n' + '=' * 50)
        print(f"{'NVE 能量守恒质量报告':^50}")
        print('=' * 50)
        print(f'统计范围：Step {steps_cut[0]} → {steps_cut[-1]}')
        print(f'总能量波动 (Std)  : {std_etot:.3e} eV')
        print(f'动能波动   (Std)  : {std_ekin:.3e} eV')
        print(f'★ 相对波动比率 R  : {r_value:.5f}  （理想值 < 1e-3）')
        print(f'★ 能量漂移率      : {slope:.3e} eV/step')
        print(f'★ 总能量均值      : {etot_mean:.6f} ± {etot_err:.3e} eV（块平均，块大小={block_size}步）')
        print('=' * 50)

        if generate_plots:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt

            dpi = config.ANALYZE_DPI
            window = config.ANALYZE_MOVING_AVG_WINDOW

            fig, axes = plt.subplots(3, 1, figsize=(10, 12), sharex=True)
            for axis, data, label, color in zip(
                axes,
                [etots, epots, ekins],
                ['Total Energy', 'Potential Energy', 'Kinetic Energy'],
                ['black', 'blue', 'red'],
            ):
                axis.plot(steps, data, color=color, linewidth=1, label=label)
                axis.set_ylabel('Energy (eV)', fontsize=11)
                axis.legend(loc='upper right')
                axis.grid(True, linestyle='--', alpha=0.5)
            axes[0].set_title('NVE Energy Conservation Check', fontsize=14, fontweight='bold')
            axes[2].set_xlabel('Simulation Step', fontsize=12)
            plt.tight_layout()
            plot_files.append(os.path.join(output_dir, 'nve_energy.png'))
            plt.savefig(plot_files[-1], dpi=dpi)
            plt.close()
            print('已保存：nve_energy.png')

            has_temp = not np.all(np.isnan(temps))
            if has_temp:
                plt.figure(figsize=(10, 5))
                plt.plot(steps, temps, color='green', linewidth=1, label='Temperature')
                if len(temps) > window:
                    plt.plot(
                        steps[window - 1:],
                        moving_average(temps, window),
                        color='orange',
                        linewidth=2,
                        label=f'Moving Avg ({window} steps)',
                    )
                mean_temp = float(np.nanmean(temps[skip:]))
                plt.axhline(mean_temp, color='gray', linestyle='--', label=f'Mean: {mean_temp:.1f} K')
                plt.xlabel('Simulation Step', fontsize=12)
                plt.ylabel('Temperature (K)', fontsize=12)
                plt.title('NVE Temperature Fluctuation', fontsize=14)
                plt.legend()
                plt.grid(True, linestyle='--', alpha=0.5)
                plt.tight_layout()
                plot_files.append(os.path.join(output_dir, 'nve_temperature.png'))
                plt.savefig(plot_files[-1], dpi=dpi)
                plt.close()
                print('已保存：nve_temperature.png')
            else:
                print('提示：日志不含温度字段（需设置 NVE_VERBOSE=True），跳过温度图。')

            print(f'\n所有图片已保存至：{output_dir}')

        snapshot['outputs'].update({'plots': plot_files, 'metrics': metrics})
        snapshot['status'].update({'elapsed_seconds': round(time.time() - started, 6)})

    return metrics


def analyze_nvt(log_file, skip, output_dir=None, generate_plots=True):
    requested_log = log_file
    skip = config.ANALYZE_SKIP_STEPS if skip is None else skip
    output_dir = _prepare_output_dir('nvt', output_dir)
    environment = collect_environment_summary()
    task_config = {
        'analysis_type': 'nvt',
        'skip': int(skip),
        'generate_plots': bool(generate_plots),
        'block_size': config.BLOCK_SIZE,
        'moving_average_window': config.ANALYZE_MOVING_AVG_WINDOW,
        'dpi': config.ANALYZE_DPI,
        'target_temperature_k': config.NVT_TEMPERATURE_K,
    }
    metrics = None
    plot_files = []
    started = time.time()

    with managed_settings_snapshot(
        output_dir=output_dir,
        task_name='analysis_nvt',
        environment=environment,
        task_config=task_config,
        inputs={'log_file': requested_log},
        outputs={'expected_plots': ['nvt_temperature.png', 'nvt_energy.png'] if generate_plots else []},
        metadata={'source': 'analysis'},
    ) as snapshot:
        log_file = _resolve_log(requested_log)
        snapshot['inputs'].update({'resolved_log_file': log_file})
        print(f'读取 NVT 日志：{log_file}')
        steps, ns, vols, temps, etots, epots, ekins = parse_nvt_log(log_file)

        if len(steps) == 0:
            raise ValueError('未从日志文件中提取到 NVT 数据，请检查日志格式。')

        skip = _normalize_skip(len(steps), skip)
        print(f'共读取 {len(steps)} 帧，跳过前 {skip} 帧进行统计。')

        block_size = config.BLOCK_SIZE
        temps_cut = temps[skip:]
        temp_mean, temp_err = block_average(temps_cut, block_size)
        has_energy = not np.all(np.isnan(etots))
        drift = 0.0
        if has_energy and len(steps) >= 2:
            valid_skip = min(skip, len(etots) - 1)
            denominator = max(1, steps[-1] - steps[valid_skip])
            drift = float((etots[-1] - etots[valid_skip]) / denominator * 1000)

        metrics = {
            'analysis_type': 'nvt',
            'log_file': log_file,
            'frames': int(len(steps)),
            'skip': int(skip),
            'temp_mean': temp_mean,
            'temp_error': temp_err,
            'target_temperature': float(config.NVT_TEMPERATURE_K),
            'temp_deviation_ratio': abs(temp_mean - config.NVT_TEMPERATURE_K) / max(config.NVT_TEMPERATURE_K, 1e-12),
            'energy_drift_per_1000steps': drift,
            'output_dir': output_dir,
        }

        print('\n' + '=' * 50)
        print(f"{'NVT 温度稳定性报告':^50}")
        print('=' * 50)
        print(f'统计范围：跳过前 {skip} 帧，共 {len(temps_cut)} 帧')
        print(f'★ 平均温度：{temp_mean:.2f} ± {temp_err:.2f} K（块平均，块大小={block_size}步）')
        if has_energy:
            print(f'★ 能量漂移：{drift:.4f} eV/1000steps')
        print('=' * 50)

        if generate_plots:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt

            dpi = config.ANALYZE_DPI
            window = config.ANALYZE_MOVING_AVG_WINDOW

            plot_files.append(os.path.join(output_dir, 'nvt_temperature.png'))
            plt.figure(figsize=(10, 5))
            plt.plot(steps, temps, color='blue', linewidth=0.8, alpha=0.8, label='Temperature')
            if len(temps) > window:
                plt.plot(
                    steps[window - 1:],
                    moving_average(temps, window),
                    color='orange',
                    linewidth=2,
                    label=f'Moving Avg ({window} steps)',
                )
            plt.axhline(config.NVT_TEMPERATURE_K, color='red', linestyle='--', label=f'Target ({config.NVT_TEMPERATURE_K} K)')
            plt.xlabel('Simulation Step', fontsize=12)
            plt.ylabel('Temperature (K)', fontsize=12)
            plt.title('NVT Temperature Stability', fontsize=14)
            plt.legend()
            plt.grid(True, linestyle='--', alpha=0.5)
            plt.tight_layout()
            plt.savefig(plot_files[-1], dpi=dpi)
            plt.close()
            print('已保存：nvt_temperature.png')

            if has_energy:
                plot_files.append(os.path.join(output_dir, 'nvt_energy.png'))
                plt.figure(figsize=(10, 5))
                plt.plot(steps, etots, color='black', linewidth=1.2, label='Total Energy')
                plt.plot(steps, epots, color='green', linewidth=0.8, alpha=0.8, label='Potential Energy')
                plt.xlabel('Simulation Step', fontsize=12)
                plt.ylabel('Energy (eV)', fontsize=12)
                plt.title('NVT Energy', fontsize=14)
                plt.legend()
                plt.grid(True, linestyle='--', alpha=0.5)
                plt.tight_layout()
                plt.savefig(plot_files[-1], dpi=dpi)
                plt.close()
                print('已保存：nvt_energy.png')
            else:
                print('提示：日志不含能量字段（需设置 NVT_VERBOSE=True），跳过能量图。')

            print(f'\n所有图片已保存至：{output_dir}')

        snapshot['outputs'].update({'plots': plot_files, 'metrics': metrics})
        snapshot['status'].update({'elapsed_seconds': round(time.time() - started, 6)})

    return metrics


def analyze_npt(log_file, skip, log_file2=None, output_dir=None, generate_plots=True):
    requested_log = log_file
    requested_log2 = log_file2
    skip = config.ANALYZE_SKIP_STEPS if skip is None else skip
    output_dir = _prepare_output_dir('npt', output_dir)
    environment = collect_environment_summary()
    task_config = {
        'analysis_type': 'npt',
        'skip': int(skip),
        'generate_plots': bool(generate_plots),
        'block_size': config.BLOCK_SIZE,
        'dpi': config.ANALYZE_DPI,
        'target_temperature_k': config.NPT_TEMPERATURE_K,
        'target_pressure_bar': config.NPT_PRESSURE_BAR,
    }
    metrics = None
    plot_files = []
    started = time.time()

    with managed_settings_snapshot(
        output_dir=output_dir,
        task_name='analysis_npt',
        environment=environment,
        task_config=task_config,
        inputs={'log_file': requested_log, 'compare_log_file': requested_log2},
        outputs={'expected_plots': ['npt_stability.png'] if generate_plots else []},
        metadata={'source': 'analysis'},
    ) as snapshot:
        log_file = _resolve_log(requested_log)
        snapshot['inputs'].update({'resolved_log_file': log_file})
        print(f'读取 NPT 日志：{log_file}')
        steps, ns, press, temps, vols, etots, epots, ekins = parse_npt_log(log_file)

        if len(steps) == 0:
            raise ValueError('未从日志文件中提取到 NPT 数据，请检查日志格式。')

        skip = _normalize_skip(len(steps), skip)
        print(f'共读取 {len(steps)} 帧，跳过前 {skip} 帧进行统计。')

        block_size = config.BLOCK_SIZE
        temps_cut = temps[skip:]
        press_cut = press[skip:]
        temp_mean, temp_err = block_average(temps_cut, block_size)
        pres_mean, pres_err = block_average(press_cut, block_size)
        has_vol = not np.all(np.isnan(vols))

        metrics = {
            'analysis_type': 'npt',
            'log_file': log_file,
            'frames': int(len(steps)),
            'skip': int(skip),
            'temp_mean': temp_mean,
            'temp_error': temp_err,
            'pressure_mean': pres_mean,
            'pressure_error': pres_err,
            'target_temperature': float(config.NPT_TEMPERATURE_K),
            'target_pressure': float(config.NPT_PRESSURE_BAR),
            'temp_deviation_ratio': abs(temp_mean - config.NPT_TEMPERATURE_K) / max(config.NPT_TEMPERATURE_K, 1e-12),
            'pressure_deviation_ratio': abs(pres_mean - config.NPT_PRESSURE_BAR) / max(abs(config.NPT_PRESSURE_BAR), 1.0),
            'final_volume': float(vols[-1]) if has_vol else None,
            'output_dir': output_dir,
        }

        print('\n' + '=' * 50)
        print(f"{'NPT 模拟稳定性报告':^50}")
        print('=' * 50)
        print(f'★ 平均温度：{temp_mean:.2f} ± {temp_err:.2f} K（块平均，块大小={block_size}步）')
        print(f'★ 平均压强：{pres_mean:.1f} ± {pres_err:.1f} bar（块平均，块大小={block_size}步）')
        if has_vol:
            print(f'★ 末态体积：{vols[-1]:.3f} Å³')
        print('=' * 50)

        if generate_plots:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt

            dpi = config.ANALYZE_DPI

            def _smart_ylim(ax, data, steps, target, unit, margin_factor=0.3):
                """裁剪 y 轴到目标区域附近，标注超出范围的极端值。"""
                lo, hi = np.percentile(data, [2, 98])
                view_lo = min(lo, target)
                view_hi = max(hi, target)
                margin = (view_hi - view_lo) * margin_factor
                view_lo -= margin
                view_hi += margin

                d_min, d_max = np.min(data), np.max(data)
                need_clip = (d_max > view_hi + margin) or (d_min < view_lo - margin)
                if not need_clip:
                    return

                ax.set_ylim(view_lo, view_hi)

                if d_max > view_hi:
                    idx = np.argmax(data)
                    ax.annotate(f'↑ {d_max:.1f} {unit} (step {int(steps[idx])})',
                                xy=(steps[idx], view_hi), fontsize=8, color='darkred',
                                ha='center', va='bottom')
                if d_min < view_lo:
                    idx = np.argmin(data)
                    ax.annotate(f'↓ {d_min:.1f} {unit} (step {int(steps[idx])})',
                                xy=(steps[idx], view_lo), fontsize=8, color='darkred',
                                ha='center', va='top')

            n_plots = 3 if has_vol else 2
            fig, axes = plt.subplots(n_plots, 1, figsize=(10, 4 * n_plots), sharex=True)
            axes = np.atleast_1d(axes)

            axes[0].plot(steps, temps, color='blue', linewidth=0.8, label='Temperature')
            axes[0].axhline(config.NPT_TEMPERATURE_K, color='red', linestyle='--', label=f'Target ({config.NPT_TEMPERATURE_K} K)')
            axes[0].set_ylabel('Temperature (K)')
            axes[0].legend()
            axes[0].grid(True, linestyle='--', alpha=0.5)
            axes[0].text(1.01, config.NPT_TEMPERATURE_K, f'{config.NPT_TEMPERATURE_K} K',
                         transform=axes[0].get_yaxis_transform(),
                         color='red', fontsize=9, va='center', clip_on=False)
            _smart_ylim(axes[0], temps, steps, config.NPT_TEMPERATURE_K, 'K')

            axes[1].plot(steps, press, color='purple', linewidth=0.8, label='Pressure')
            axes[1].axhline(config.NPT_PRESSURE_BAR, color='red', linestyle='--', label=f'Target ({config.NPT_PRESSURE_BAR} bar)')
            axes[1].set_ylabel('Pressure (bar)')
            axes[1].legend()
            axes[1].grid(True, linestyle='--', alpha=0.5)
            axes[1].text(1.01, config.NPT_PRESSURE_BAR, f'{config.NPT_PRESSURE_BAR} bar',
                         transform=axes[1].get_yaxis_transform(),
                         color='red', fontsize=9, va='center', clip_on=False)
            _smart_ylim(axes[1], press, steps, config.NPT_PRESSURE_BAR, 'bar')

            if has_vol:
                axes[2].plot(steps, vols, color='green', linewidth=0.8, label='Volume')
                axes[2].set_ylabel('Volume (Å³)')
                axes[2].set_xlabel('Simulation Step')
                axes[2].legend()
                axes[2].grid(True, linestyle='--', alpha=0.5)
            else:
                axes[-1].set_xlabel('Simulation Step')
                print('提示：日志不含体积字段（需设置 NPT_VERBOSE=True），跳过体积子图。')

            axes[0].set_title('NPT Simulation Stability (EXPERIMENTAL)', fontsize=14, fontweight='bold')

            if log_file2:
                log_file2 = _resolve_log(log_file2)
                snapshot['inputs'].update({'resolved_compare_log_file': log_file2})
                if os.path.isfile(log_file2):
                    print(f'读取对比日志：{log_file2}')
                    steps2, ns2, press2, temps2, vols2, etots2, epots2, ekins2 = parse_npt_log(log_file2)
                    axes[0].plot(steps2, temps2, color='cyan', linewidth=0.8, linestyle='--', alpha=0.7, label=f'T ({os.path.basename(log_file2)})')
                    axes[1].plot(steps2, press2, color='magenta', linewidth=0.8, linestyle='--', alpha=0.7, label=f'P ({os.path.basename(log_file2)})')
                    if has_vol and not np.all(np.isnan(vols2)):
                        axes[2].plot(steps2, vols2, color='lime', linewidth=0.8, linestyle='--', alpha=0.7, label=f'V ({os.path.basename(log_file2)})')
                    for axis in axes:
                        axis.legend()

            plt.tight_layout()
            plot_files.append(os.path.join(output_dir, 'npt_stability.png'))
            plt.savefig(plot_files[-1], dpi=dpi)
            plt.close()
            print('已保存：npt_stability.png')
            print(f'\n所有图片已保存至：{output_dir}')

        snapshot['outputs'].update({'plots': plot_files, 'metrics': metrics})
        snapshot['status'].update({'elapsed_seconds': round(time.time() - started, 6)})

    return metrics


def main():
    parser = argparse.ArgumentParser(
        description='ASE PaiNN 模拟结果分析工具',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例：
  python analysis/analyze.py nve nve_info.log
  python analysis/analyze.py nvt nvt_info.log --skip 500
  python analysis/analyze.py npt npt_info.log
  python analysis/analyze.py npt delta_npt_info.log direct_npt_info.log
        """,
    )

    subparsers = parser.add_subparsers(dest='command', metavar='子命令')

    parser_nve = subparsers.add_parser('nve', help='NVE 能量守恒分析')
    parser_nve.add_argument('log_file', help='NVE 日志文件路径（绝对或相对路径均可）')
    parser_nve.add_argument('--skip', type=int, default=None, help=f'跳过的预热步数（默认：{config.ANALYZE_SKIP_STEPS}）')

    parser_nvt = subparsers.add_parser('nvt', help='NVT 温度稳定性分析')
    parser_nvt.add_argument('log_file', help='NVT 日志文件路径（绝对或相对路径均可）')
    parser_nvt.add_argument('--skip', type=int, default=None, help=f'跳过的预热步数（默认：{config.ANALYZE_SKIP_STEPS}）')

    parser_npt = subparsers.add_parser('npt', help='NPT 稳定性分析')
    parser_npt.add_argument('log_file', help='NPT 日志文件路径（绝对或相对路径均可）')
    parser_npt.add_argument('log_file2', nargs='?', default=None, help='（可选）对比日志文件路径')
    parser_npt.add_argument('--skip', type=int, default=None, help=f'跳过的预热步数（默认：{config.ANALYZE_SKIP_STEPS}）')

    args = parser.parse_args()
    if args.command is None:
        parser.print_help()
        sys.exit(0)

    skip = args.skip if args.skip is not None else config.ANALYZE_SKIP_STEPS
    resolved = _resolve_log(args.log_file)
    if not os.path.isfile(resolved):
        print(f"错误：找不到日志文件 '{args.log_file}'")
        sys.exit(1)

    try:
        if args.command == 'nve':
            analyze_nve(args.log_file, skip)
        elif args.command == 'nvt':
            analyze_nvt(args.log_file, skip)
        elif args.command == 'npt':
            analyze_npt(args.log_file, skip, getattr(args, 'log_file2', None))
    except Exception as exc:
        print(f'分析失败：{exc}')
        sys.exit(1)


if __name__ == '__main__':
    main()
