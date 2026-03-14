"""
msd.py —— 均方位移（MSD）+ 扩散系数分析

用法：
    python analysis/msd.py <traj_file> [--skip 100] [--max-lag 500] [--timestep 0.1]

原理：
    - 手动累积位移以处理周期性边界（PBC unwrap）
    - MSD(t) = <|r(t) - r(0)|²>（按元素分类）
    - 扩散系数 D = slope(MSD vs t) / 6（线性拟合后半段）

输出：
    msd.png（O、H MSD 随时间变化 + 线性拟合）
    msd.csv（时间, MSD_O, MSD_H）
    终端打印扩散系数 D（cm²/s）
"""

import argparse
import os
import sys

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)
import config
from simulation.calculators import create_output_dir


def unwrap_trajectory(atoms_list):
    """
    通过累积最小镜像位移对轨迹进行 PBC 解包。

    返回：
        unwrapped : shape (n_frames, n_atoms, 3) 的 numpy 数组
        symbols   : 元素列表
    """
    import numpy as np
    from ase.geometry import find_mic

    n_frames = len(atoms_list)
    n_atoms  = len(atoms_list[0])
    symbols  = atoms_list[0].get_chemical_symbols()

    unwrapped = np.zeros((n_frames, n_atoms, 3))
    unwrapped[0] = atoms_list[0].get_positions()

    for i in range(1, n_frames):
        cell = atoms_list[i].get_cell()
        pbc  = atoms_list[i].get_pbc()
        dr_raw = atoms_list[i].get_positions() - atoms_list[i-1].get_positions()
        # find_mic 返回 (displacements, distances)
        dr_mic, _ = find_mic(dr_raw, cell=cell, pbc=pbc)
        unwrapped[i] = unwrapped[i-1] + dr_mic

    return unwrapped, symbols


def compute_msd(unwrapped, symbols, max_lag):
    """
    计算各元素 MSD。

    参数：
        unwrapped : shape (n_frames, n_atoms, 3)
        symbols   : 元素列表
        max_lag   : 最大滞后步数

    返回：
        lags      : 滞后步数数组
        msd_dict  : {元素: MSD 数组}（单位 Å²）
    """
    import numpy as np

    n_frames, n_atoms, _ = unwrapped.shape
    unique_elements = list(dict.fromkeys(symbols))  # 保序去重
    lags = np.arange(1, min(max_lag + 1, n_frames))

    # 原子索引按元素分组
    elem_idx = {e: [i for i, s in enumerate(symbols) if s == e] for e in unique_elements}

    msd_dict = {e: np.zeros(len(lags)) for e in unique_elements}

    for lag_i, lag in enumerate(lags):
        for e in unique_elements:
            idx = elem_idx[e]
            # r(t+lag) - r(t)，对所有起始时间取平均
            displ = unwrapped[lag:, idx, :] - unwrapped[:n_frames - lag, idx, :]
            msd_dict[e][lag_i] = np.mean(np.sum(displ ** 2, axis=2))

    return lags, msd_dict


def fit_diffusion(lags, msd, timestep_fs, fit_frac=0.5):
    """
    对 MSD 后半段做线性拟合，返回扩散系数 D（cm²/s）。
    D = slope / 6，其中 slope 的单位是 Å²/fs。
    """
    import numpy as np

    start = int(len(lags) * (1 - fit_frac))
    t_fs  = lags[start:] * timestep_fs   # 单位：fs
    msd_s = msd[start:]
    slope, intercept = np.polyfit(t_fs, msd_s, 1)
    # slope: Å²/fs → cm²/s: 1 Å²/fs = 1e-20 m² / 1e-15 s = 1e-5 cm²/s
    D_cm2s = slope / 6.0 * 1e-5
    return D_cm2s, slope, intercept


def main():
    parser = argparse.ArgumentParser(description='均方位移（MSD）+ 扩散系数分析')
    parser.add_argument('traj_file', help='轨迹文件路径（ASE .traj 格式）')
    parser.add_argument('--skip', type=int, default=None,
                        help=f'跳过前 N 帧（默认 config.MSD_SKIP_FRAMES = {config.MSD_SKIP_FRAMES}）')
    parser.add_argument('--max-lag', type=int, default=None, dest='max_lag',
                        help=f'最大时间滞后步数（默认 config.MSD_MAX_LAG = {config.MSD_MAX_LAG}）')
    parser.add_argument('--timestep', type=float, default=None,
                        help='时间步长（fs，默认 config.NVT_TIMESTEP_FS）')
    args = parser.parse_args()

    skip     = args.skip     if args.skip     is not None else config.MSD_SKIP_FRAMES
    max_lag  = args.max_lag  if args.max_lag  is not None else config.MSD_MAX_LAG
    timestep = args.timestep if args.timestep is not None else config.NVT_TIMESTEP_FS

    if not os.path.isfile(args.traj_file):
        print(f"错误：找不到轨迹文件 '{args.traj_file}'")
        sys.exit(1)

    output_dir = create_output_dir('msd')
    os.chdir(output_dir)

    from ase.io import read
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    print(f"读取轨迹：{args.traj_file}")
    atoms_list = read(args.traj_file, index=f'{skip}:')
    print(f"已加载 {len(atoms_list)} 帧（跳过前 {skip} 帧）")

    print("PBC 解包中（可能需要一些时间）...")
    unwrapped, symbols = unwrap_trajectory(atoms_list)

    print(f"计算 MSD（最大滞后 {max_lag} 步）...")
    lags, msd_dict = compute_msd(unwrapped, symbols, max_lag)
    t_ps = lags * timestep / 1000.0  # fs → ps

    # 保存 CSV
    elem_list = list(msd_dict.keys())
    header = 'time(ps),' + ','.join(f'MSD_{e}(A^2)' for e in elem_list)
    data_cols = [t_ps] + [msd_dict[e] for e in elem_list]
    np.savetxt('msd.csv', np.column_stack(data_cols), header=header, delimiter=',', comments='')
    print("已保存：msd.csv")

    # 绘图 + 扩散系数
    fig, ax = plt.subplots(figsize=(10, 6))
    colors = ['blue', 'red', 'green', 'orange']
    print("\n" + "=" * 50)
    print(f"{'扩散系数报告':^50}")
    print("=" * 50)
    for elem, color in zip(elem_list, colors):
        msd = msd_dict[elem]
        ax.plot(t_ps, msd, color=color, linewidth=1.5, label=f'MSD {elem}')
        D, slope, intercept = fit_diffusion(lags, msd, timestep)
        # 绘制拟合线
        start = int(len(lags) * 0.5)
        t_fit = t_ps[start:]
        msd_fit = slope * (lags[start:] * timestep) + intercept
        ax.plot(t_fit, msd_fit, color=color, linewidth=1.2, linestyle='--', alpha=0.7)
        print(f"  D({elem}) = {D:.3e} cm²/s  （实验水 ≈ 2.3×10⁻⁵ cm²/s）")
    print("=" * 50)

    ax.set_xlabel('Time (ps)', fontsize=13)
    ax.set_ylabel('MSD (Å²)', fontsize=13)
    ax.set_title('Mean Square Displacement', fontsize=14, fontweight='bold')
    ax.legend(fontsize=11)
    ax.grid(True, linestyle='--', alpha=0.4)
    plt.tight_layout()
    plt.savefig('msd.png', dpi=config.ANALYZE_DPI)
    plt.close()
    print("已保存：msd.png")
    print(f"\n所有文件已保存至：{output_dir}")


if __name__ == '__main__':
    main()
