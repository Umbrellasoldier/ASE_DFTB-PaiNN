"""
freq.py —— 振动频率谱分析与可视化

用法：
    python analysis/freq.py <frequencies.csv> [--broadening 10.0] [--no-broadening]
                            [--freq-min -200] [--freq-max 4000]

输入：
    frequencies.csv：run_freq.py 生成的频率数据
                     （CSV 格式：mode_index, frequency_cm1, is_imaginary）

输出：
    freq_spectrum.png：振动谱（stick spectrum + 可选 Lorentzian 展宽）
    freq_summary.csv：仅实频部分（frequency_cm1）
"""

import argparse
import os
import sys

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)

import config
from simulation.calculators import create_output_dir


def load_frequencies(csv_file):
    """
    读取 frequencies.csv，返回频率数组和虚频标志。

    返回：
        freqs_cm1     : ndarray，频率（cm⁻¹），虚频为负值
        is_imaginary  : ndarray[bool]，True 表示虚频
    """
    import numpy as np

    data = np.loadtxt(csv_file, delimiter=',', skiprows=1)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    freqs_cm1 = data[:, 1]
    is_imaginary = data[:, 2].astype(bool)
    return freqs_cm1, is_imaginary


def plot_freq_spectrum(freqs_cm1, is_imaginary, broadening_cm1, freq_min, freq_max, output_path):
    """
    绘制振动谱并保存为 PNG。

    实频：蓝色竖线；虚频：红色虚线（显示在负频率区域）。
    可选叠加 Lorentzian 展宽曲线（仅对非负实频）。
    """
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    real_mask = ~is_imaginary
    imag_mask = is_imaginary

    real_freqs = freqs_cm1[real_mask]
    imag_freqs = freqs_cm1[imag_mask]

    fig, ax = plt.subplots(figsize=(12, 6))

    # 实频：蓝色实线竖棒
    for freq in real_freqs:
        if freq_min <= freq <= freq_max:
            ax.axvline(x=freq, color='steelblue', linewidth=1.5, alpha=0.75)

    # 虚频：红色虚线竖棒（显示在其真实数值处，即负频率区）
    for freq in imag_freqs:
        if freq_min <= freq <= freq_max:
            ax.axvline(x=freq, color='firebrick', linewidth=1.5, alpha=0.75, linestyle='--')

    # Lorentzian 展宽（仅对非负实频）
    if broadening_cm1 > 0:
        display_freqs = real_freqs[(real_freqs >= max(0, freq_min)) & (real_freqs <= freq_max)]
        if len(display_freqs) > 0:
            x_grid = np.linspace(max(0, freq_min), freq_max, 3000)
            gamma = broadening_cm1
            spectrum = np.zeros_like(x_grid)
            for freq in display_freqs:
                spectrum += (gamma / 2) / ((x_grid - freq) ** 2 + (gamma / 2) ** 2)
            if spectrum.max() > 0:
                spectrum /= spectrum.max()
            ax.plot(x_grid, spectrum, color='navy', linewidth=1.2, alpha=0.55,
                    label=f'Lorentzian (γ={broadening_cm1:.0f} cm⁻¹)')
            ax.legend(fontsize=10, loc='upper right')

    # 零频参考线
    ax.axhline(0, color='gray', linewidth=0.6, linestyle='-')
    ax.axvline(0, color='gray', linewidth=0.6, linestyle='-', alpha=0.5)

    # 注释虚频数量
    n_imag = int(is_imaginary.sum())
    if n_imag > 0:
        ax.text(0.02, 0.95, f'虚频：{n_imag} 个（红色虚线）',
                transform=ax.transAxes, color='firebrick', fontsize=10,
                va='top', ha='left',
                bbox=dict(boxstyle='round,pad=0.3', facecolor='lightyellow', alpha=0.7))

    ax.set_xlabel('Wavenumber (cm⁻¹)', fontsize=13)
    ax.set_ylabel('Intensity (a.u.)', fontsize=13)
    ax.set_title('Vibrational Spectrum', fontsize=14, fontweight='bold')
    ax.set_xlim(freq_min, freq_max)
    ax.set_ylim(bottom=-0.05)
    ax.grid(True, linestyle='--', alpha=0.35)
    plt.tight_layout()
    plt.savefig(output_path, dpi=config.ANALYZE_DPI)
    plt.close()


def main():
    import numpy as np

    parser = argparse.ArgumentParser(description='振动频率谱可视化（读取 run_freq.py 输出）')
    parser.add_argument('csv_file', help='频率数据文件路径（frequencies.csv）')
    parser.add_argument(
        '--broadening', type=float, default=None,
        help=f'Lorentzian 展宽半宽（cm⁻¹）；默认 config.FREQ_BROADENING_CM1 = {config.FREQ_BROADENING_CM1}',
    )
    parser.add_argument(
        '--no-broadening', action='store_true',
        help='仅显示 stick spectrum，不做展宽（覆盖 --broadening）',
    )
    parser.add_argument(
        '--freq-min', type=float, default=None, dest='freq_min',
        help='频率显示下限（cm⁻¹）；默认 -200（含虚频区域）',
    )
    parser.add_argument(
        '--freq-max', type=float, default=None, dest='freq_max',
        help=f'频率显示上限（cm⁻¹）；默认 config.FREQ_SPECTRUM_MAX_CM1 = {config.FREQ_SPECTRUM_MAX_CM1}',
    )
    args = parser.parse_args()

    if not os.path.isfile(args.csv_file):
        print(f"错误：找不到频率数据文件 '{args.csv_file}'")
        sys.exit(1)

    broadening = 0.0 if args.no_broadening else (
        args.broadening if args.broadening is not None else config.FREQ_BROADENING_CM1
    )
    freq_min = args.freq_min if args.freq_min is not None else -200.0
    freq_max = args.freq_max if args.freq_max is not None else config.FREQ_SPECTRUM_MAX_CM1

    output_dir = create_output_dir('freq_analysis')
    os.chdir(output_dir)

    freqs_cm1, is_imaginary = load_frequencies(args.csv_file)

    real_freqs = freqs_cm1[~is_imaginary]
    n_total = len(freqs_cm1)
    n_imag = int(is_imaginary.sum())
    n_real = n_total - n_imag

    print(f'总模式数：{n_total}')
    print(f'实频数：{n_real}，虚频数：{n_imag}')
    if n_real > 0:
        pos_real = real_freqs[real_freqs >= 0]
        if len(pos_real) > 0:
            print(f'实频范围（正值）：{pos_real.min():.1f} ~ {pos_real.max():.1f} cm⁻¹')

    plot_freq_spectrum(freqs_cm1, is_imaginary, broadening, freq_min, freq_max, 'freq_spectrum.png')
    print('已保存：freq_spectrum.png')

    pos_real = real_freqs[real_freqs >= 0]
    np.savetxt(
        'freq_summary.csv', pos_real.reshape(-1, 1),
        header='frequency_cm1', delimiter=',', comments='',
    )
    print('已保存：freq_summary.csv')
    print(f'\n所有文件已保存至：{output_dir}')


if __name__ == '__main__':
    main()
