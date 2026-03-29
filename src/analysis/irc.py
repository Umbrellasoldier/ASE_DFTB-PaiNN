"""
irc.py —— IRC 能量曲线分析与可视化

用法：
    python analysis/irc.py <irc_energies.csv> [--output-dir DIR]

输入：
    irc_energies.csv：run_irc.py 生成的 IRC 能量数据
        CSV 格式：step, direction, energy_eV, rms_force_eV_per_ang,
                  reaction_coordinate_ang_amu05

输出：
    irc_energy_profile.png：IRC 能量曲线（ΔE vs 反应坐标）
"""

import argparse
import os
import sys

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)

import config
from simulation.calculators import create_output_dir


def load_irc_energies(csv_file):
    """
    读取 irc_energies.csv，返回各列数据。

    返回：
        steps          : ndarray (int)，步骤编号（负数 = reverse，0 = TS，正数 = forward）
        directions     : list of str，方向标签
        energies_eV    : ndarray (float)，绝对能量（eV）
        rms_forces     : ndarray (float)，RMS 力（eV/Å）
        reaction_coords: ndarray (float)，反应坐标（Å·amu^0.5）
    """
    import numpy as np

    steps = []
    directions = []
    energies = []
    rms_forces = []
    reaction_coords = []

    with open(csv_file, 'r', encoding='utf-8') as f:
        header = f.readline()  # skip header
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(',')
            steps.append(int(parts[0]))
            directions.append(parts[1])
            energies.append(float(parts[2]))
            rms_forces.append(float(parts[3]))
            reaction_coords.append(float(parts[4]))

    return (
        np.array(steps, dtype=int),
        directions,
        np.array(energies),
        np.array(rms_forces),
        np.array(reaction_coords),
    )


def plot_irc_profile(csv_file, output_dir=None, dpi=None):
    """
    绘制 IRC 能量曲线并保存为 PNG。

    曲线以 TS 为零点显示相对能量（eV 和 kcal/mol），标注能垒。

    返回输出文件路径。
    """
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    if dpi is None:
        dpi = config.ANALYZE_DPI

    steps, directions, energies_eV, rms_forces, reaction_coords = load_irc_energies(csv_file)

    if len(energies_eV) == 0:
        raise ValueError(f'IRC 能量文件为空：{csv_file}')

    # 找 TS 点（step == 0）
    ts_mask = np.array([d == 'ts' for d in directions])
    if ts_mask.sum() == 0:
        raise ValueError('IRC 数据中未找到 TS 点（step=0, direction=ts）。')
    ts_energy = float(energies_eV[ts_mask][0])

    # 相对能量（eV）
    delta_e_eV = energies_eV - ts_energy
    # kcal/mol 换算
    eV_to_kcalmol = 23.0609
    delta_e_kcal = delta_e_eV * eV_to_kcalmol

    fwd_mask = np.array([d == 'forward' for d in directions])
    rev_mask = np.array([d == 'reverse' for d in directions])

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    for ax, unit, delta_e, ylabel in [
        (axes[0], 'eV', delta_e_eV, 'ΔE (eV)'),
        (axes[1], 'kcal/mol', delta_e_kcal, 'ΔE (kcal/mol)'),
    ]:
        # 反向路径
        if rev_mask.any():
            ax.plot(reaction_coords[rev_mask], delta_e[rev_mask],
                    'o-', color='royalblue', markersize=4, linewidth=1.5,
                    label='反应物方向（reverse）')
        # TS
        ax.plot(reaction_coords[ts_mask], delta_e[ts_mask],
                '*', color='firebrick', markersize=14, zorder=5, label=f'TS（{ts_energy:.4f} eV）')
        # 正向路径
        if fwd_mask.any():
            ax.plot(reaction_coords[fwd_mask], delta_e[fwd_mask],
                    's-', color='darkorange', markersize=4, linewidth=1.5,
                    label='产物方向（forward）')

        # 标注能垒
        if fwd_mask.any():
            fwd_barrier = float(delta_e[fwd_mask][-1])
            ax.annotate(
                f'→产物: {fwd_barrier:.3f} {unit}',
                xy=(reaction_coords[fwd_mask][-1], delta_e[fwd_mask][-1]),
                xytext=(0, 12), textcoords='offset points',
                ha='center', fontsize=8, color='darkorange',
                arrowprops=dict(arrowstyle='->', color='darkorange', lw=1),
            )
        if rev_mask.any():
            rev_barrier = float(delta_e[rev_mask][-1])
            ax.annotate(
                f'→反应物: {rev_barrier:.3f} {unit}',
                xy=(reaction_coords[rev_mask][-1], delta_e[rev_mask][-1]),
                xytext=(0, -18), textcoords='offset points',
                ha='center', fontsize=8, color='royalblue',
                arrowprops=dict(arrowstyle='->', color='royalblue', lw=1),
            )

        ax.axhline(0, color='gray', linewidth=0.7, linestyle='--', alpha=0.6)
        ax.axvline(0, color='firebrick', linewidth=0.7, linestyle='--', alpha=0.5)
        ax.set_xlabel('反应坐标 s (Å·amu^0.5)', fontsize=12)
        ax.set_ylabel(ylabel, fontsize=12)
        ax.set_title('IRC 能量曲线', fontsize=13, fontweight='bold')
        ax.legend(fontsize=9, loc='best')
        ax.grid(True, linestyle='--', alpha=0.35)

    plt.tight_layout()

    output_dir = output_dir or os.path.dirname(csv_file) or '.'
    os.makedirs(output_dir, exist_ok=True)
    output_path = os.path.join(output_dir, 'irc_energy_profile.png')
    plt.savefig(output_path, dpi=dpi)
    plt.close()
    return output_path


def main():
    parser = argparse.ArgumentParser(description='IRC 能量曲线可视化（读取 run_irc.py 输出）')
    parser.add_argument('csv_file', help='IRC 能量数据文件路径（irc_energies.csv）')
    parser.add_argument(
        '--output-dir', default=None,
        help='输出目录；默认与输入文件同目录',
    )
    args = parser.parse_args()

    if not os.path.isfile(args.csv_file):
        print(f"错误：找不到 IRC 数据文件 '{args.csv_file}'")
        sys.exit(1)

    csv_file = os.path.abspath(args.csv_file)
    output_dir = os.path.abspath(args.output_dir) if args.output_dir else os.path.dirname(csv_file)

    steps, directions, energies_eV, rms_forces, reaction_coords = load_irc_energies(csv_file)

    ts_mask = [d == 'ts' for d in directions]
    fwd_mask = [d == 'forward' for d in directions]
    rev_mask = [d == 'reverse' for d in directions]

    print(f'IRC 数据：{csv_file}')
    print(f'  总点数：{len(steps)}')
    print(f'  正向步数：{sum(fwd_mask)}')
    print(f'  反向步数：{sum(rev_mask)}')
    if any(ts_mask):
        import numpy as np
        ts_e = float(energies_eV[np.array(ts_mask)][0])
        print(f'  TS 能量：{ts_e:.6f} eV')
        if any(fwd_mask):
            fwd_e = float(energies_eV[np.array(fwd_mask)][-1])
            print(f'  正向能垒（TS→产物）：{ts_e - fwd_e:.4f} eV  ({(ts_e - fwd_e) * 23.0609:.2f} kcal/mol)')
        if any(rev_mask):
            rev_e = float(energies_eV[np.array(rev_mask)][-1])
            print(f'  反向能垒（TS→反应物）：{ts_e - rev_e:.4f} eV  ({(ts_e - rev_e) * 23.0609:.2f} kcal/mol)')

    output_path = plot_irc_profile(csv_file, output_dir=output_dir)
    print(f'已保存：{output_path}')


if __name__ == '__main__':
    main()
