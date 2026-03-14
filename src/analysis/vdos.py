"""
vdos.py —— 速度自相关函数（VACF）+ 振动态密度（VDOS）分析

用法：
    python analysis/vdos.py <traj_file> [--skip 100] [--max-lag 200] [--timestep 0.1]

原理：
    1. 读取各帧速度（Å/fs）
    2. 计算归一化 VACF：C(t) = <v(0)·v(t)> / <v(0)·v(0)>
    3. VDOS(ω) = Re[FFT(C(t) × Hann 窗)]
    4. 频率双轴：THz 和 cm⁻¹

输出：
    vacf.png：VACF 衰减曲线
    vdos.png：VDOS 谱（标注特征峰）
    vacf.csv：(time_fs, VACF)
    vdos.csv：(freq_THz, freq_cm-1, VDOS)
"""

import argparse
import os
import sys

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)
import config
from simulation.calculators import create_output_dir


def compute_vacf(atoms_list, max_lag):
    """
    计算所有原子的归一化 VACF（对起始帧和原子取平均）。

    参数：
        atoms_list : ASE Atoms 对象列表（各帧已含速度）
        max_lag    : 截断滞后步数

    返回：
        vacf : 归一化 VACF 数组，shape (max_lag,)
    """
    import numpy as np

    n_frames = len(atoms_list)
    n_atoms  = len(atoms_list[0])
    # 提取速度矩阵 (n_frames, n_atoms, 3)
    vels = np.array([a.get_velocities() for a in atoms_list])

    max_lag = min(max_lag, n_frames - 1)
    vacf = np.zeros(max_lag)

    # v(0)·v(0) 作归一化分母（对所有帧平均）
    c0 = np.mean(np.sum(vels ** 2, axis=(1, 2)))

    for lag in range(max_lag):
        c_lag = np.mean(np.sum(vels[:n_frames - lag] * vels[lag:], axis=(1, 2)))
        vacf[lag] = c_lag / c0

    return vacf


def main():
    parser = argparse.ArgumentParser(description='速度自相关 + 振动态密度（VDOS）分析')
    parser.add_argument('traj_file', help='轨迹文件路径（ASE .traj 格式，需含速度）')
    parser.add_argument('--skip', type=int, default=None,
                        help=f'跳过前 N 帧（默认 config.VDOS_SKIP_FRAMES = {config.VDOS_SKIP_FRAMES}）')
    parser.add_argument('--max-lag', type=int, default=None, dest='max_lag',
                        help=f'VACF 截断步数（默认 config.VDOS_MAX_LAG = {config.VDOS_MAX_LAG}）')
    parser.add_argument('--timestep', type=float, default=None,
                        help='时间步长（fs，默认 config.NVT_TIMESTEP_FS）')
    args = parser.parse_args()

    skip     = args.skip     if args.skip     is not None else config.VDOS_SKIP_FRAMES
    max_lag  = args.max_lag  if args.max_lag  is not None else config.VDOS_MAX_LAG
    timestep = args.timestep if args.timestep is not None else config.NVT_TIMESTEP_FS

    if not os.path.isfile(args.traj_file):
        print(f"错误：找不到轨迹文件 '{args.traj_file}'")
        sys.exit(1)

    output_dir = create_output_dir('vdos')
    os.chdir(output_dir)

    from ase.io import read
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    print(f"读取轨迹：{args.traj_file}")
    atoms_list = read(args.traj_file, index=f'{skip}:')
    print(f"已加载 {len(atoms_list)} 帧（跳过前 {skip} 帧）")

    # 检查速度是否存在
    test_vel = atoms_list[0].get_velocities()
    if test_vel is None or np.all(test_vel == 0):
        print("警告：轨迹中速度全为零或不存在，VDOS 结果可能无意义。")
        print("请确保 MD 模拟时轨迹文件包含速度（ASE Trajectory 默认保存速度）。")

    print(f"计算 VACF（最大滞后 {max_lag} 步）...")
    vacf = compute_vacf(atoms_list, max_lag)
    n_lag = len(vacf)

    # 时间轴（fs）
    t_fs = np.arange(n_lag) * timestep

    # 保存 VACF CSV
    np.savetxt('vacf.csv', np.column_stack([t_fs, vacf]),
               header='time(fs),VACF', delimiter=',', comments='')
    print("已保存：vacf.csv")

    # 绘制 VACF
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(t_fs, vacf, color='blue', linewidth=1.5)
    ax.axhline(0, color='gray', linestyle='--', linewidth=0.8)
    ax.set_xlabel('Time (fs)', fontsize=13)
    ax.set_ylabel('VACF (normalized)', fontsize=13)
    ax.set_title('Velocity Autocorrelation Function', fontsize=14, fontweight='bold')
    ax.grid(True, linestyle='--', alpha=0.4)
    plt.tight_layout()
    plt.savefig('vacf.png', dpi=config.ANALYZE_DPI)
    plt.close()
    print("已保存：vacf.png")

    # FFT → VDOS（加 Hann 窗减少频谱泄漏）
    hann = np.hanning(n_lag)
    vacf_windowed = vacf * hann
    vdos_raw = np.abs(np.fft.rfft(vacf_windowed))
    freqs = np.fft.rfftfreq(n_lag, d=timestep)  # 单位：1/fs = PHz

    # 转换频率单位
    freq_THz  = freqs * 1e3                     # THz
    freq_cm1  = freqs * 1e3 / 0.02998           # cm⁻¹（1 THz ≈ 33.356 cm⁻¹）

    # 归一化 VDOS
    vdos = vdos_raw / np.max(vdos_raw) if np.max(vdos_raw) > 0 else vdos_raw

    # 保存 VDOS CSV
    np.savetxt('vdos.csv', np.column_stack([freq_THz, freq_cm1, vdos]),
               header='freq(THz),freq(cm-1),VDOS', delimiter=',', comments='')
    print("已保存：vdos.csv")

    # 绘制 VDOS（双轴：THz 主轴，cm⁻¹ 次轴）
    fig, ax1 = plt.subplots(figsize=(12, 6))

    # 只显示 0~200 THz 范围（涵盖水的主要振动模式）
    max_freq_THz = 200.0
    mask = freq_THz <= max_freq_THz
    ax1.plot(freq_THz[mask], vdos[mask], color='blue', linewidth=1.2)
    ax1.set_xlabel('Frequency (THz)', fontsize=13)
    ax1.set_ylabel('VDOS (a.u.)', fontsize=13)
    ax1.set_title('Vibrational Density of States', fontsize=14, fontweight='bold')
    ax1.grid(True, linestyle='--', alpha=0.4)

    # 标注特征峰（水分子）
    for freq_mark, label_txt in [(101.7, 'O-H stretch\n~3400 cm⁻¹'),
                                  (47.9, 'H-O-H bend\n~1600 cm⁻¹'),
                                  (18.0, 'libration\n~600 cm⁻¹')]:
        if freq_mark <= max_freq_THz:
            ax1.axvline(freq_mark, color='red', linestyle=':', linewidth=1.0, alpha=0.7)
            ax1.text(freq_mark + 1.0, 0.85, label_txt, fontsize=8, color='red', alpha=0.8)

    # 次 x 轴（cm⁻¹）
    ax2 = ax1.twiny()
    ax2.set_xlim(ax1.get_xlim()[0] / 0.02998, ax1.get_xlim()[1] / 0.02998)
    ax2.set_xlabel('Wavenumber (cm⁻¹)', fontsize=13)

    plt.tight_layout()
    plt.savefig('vdos.png', dpi=config.ANALYZE_DPI)
    plt.close()
    print("已保存：vdos.png")
    print(f"\n所有文件已保存至：{output_dir}")


if __name__ == '__main__':
    main()
