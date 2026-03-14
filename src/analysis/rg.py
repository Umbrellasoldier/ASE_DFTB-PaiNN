"""
rg.py —— 回旋半径与末端距离分析

用法：
    python analysis/rg.py <traj_file> [--skip 100] [--topology ref.pdb]

输出：
    rg.csv  : (frame_ps, Rg_A, Ree_A)
    rg.png  : Rg 和 Ree 随时间变化（双子图）
"""

import argparse
import os
import sys

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)
import config
from simulation.calculators import create_output_dir


def calc_rg(atoms):
    """计算回旋半径 Rg（质量加权）。返回 Rg（Å）。"""
    import numpy as np
    masses = atoms.get_masses()
    pos    = atoms.get_positions()
    total_mass = masses.sum()
    r_cm = (masses[:, None] * pos).sum(axis=0) / total_mass
    dr2  = ((pos - r_cm) ** 2).sum(axis=1)
    rg   = np.sqrt((masses * dr2).sum() / total_mass)
    return rg


def get_ca_indices(pdb_file):
    """从 PDB 文件提取 Cα 原子索引列表（按原子序号）。"""
    ca_idx = []
    atom_count = 0
    with open(pdb_file) as f:
        for line in f:
            if line.startswith(('ATOM', 'HETATM')):
                atom_name = line[12:16].strip()
                if atom_name == 'CA':
                    ca_idx.append(atom_count)
                atom_count += 1
    return ca_idx


def calc_ree(atoms, topology=None):
    """
    计算末端距离 Ree（Å）。
    - 若提供 topology PDB，取第一个和最后一个 Cα 之间的距离。
    - 否则取第一个和最后一个碳原子之间的距离（简化方案）。
    """
    import numpy as np
    pos     = atoms.get_positions()
    symbols = atoms.get_chemical_symbols()

    if topology is not None and os.path.isfile(topology):
        ca_idx = get_ca_indices(topology)
        if len(ca_idx) >= 2:
            r1 = pos[ca_idx[0]]
            r2 = pos[ca_idx[-1]]
            return np.linalg.norm(r2 - r1)

    # 回退：第一个和最后一个碳原子
    c_idx = [i for i, s in enumerate(symbols) if s == 'C']
    if len(c_idx) >= 2:
        return np.linalg.norm(pos[c_idx[-1]] - pos[c_idx[0]])

    return 0.0


def main():
    parser = argparse.ArgumentParser(description='回旋半径与末端距离分析')
    parser.add_argument('traj_file', help='轨迹文件路径（ASE .traj 格式）')
    parser.add_argument('--skip', type=int, default=None,
                        help=f'跳过前 N 帧（默认 config.RG_SKIP_FRAMES = {config.RG_SKIP_FRAMES}）')
    parser.add_argument('--topology', default=None,
                        help='PDB 拓扑文件（用于精确识别末端 Cα）')
    parser.add_argument('--timestep', type=float, default=None,
                        help='每帧时间间隔（ps），默认从 config.NVT_TIMESTEP_FS 和 NVT_LOG_INTERVAL 推算')
    args = parser.parse_args()

    skip = args.skip if args.skip is not None else config.RG_SKIP_FRAMES

    if not os.path.isfile(args.traj_file):
        print(f"错误：找不到轨迹文件 '{args.traj_file}'")
        sys.exit(1)

    output_dir = create_output_dir('rg')
    os.chdir(output_dir)

    from ase.io import read
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    print(f"读取轨迹：{args.traj_file}")
    atoms_list = read(args.traj_file, index=f'{skip}:')
    n_frames = len(atoms_list)
    print(f"已加载 {n_frames} 帧（跳过前 {skip} 帧）")

    # 推算时间轴（ps）
    if args.timestep is not None:
        dt_ps = args.timestep
    else:
        dt_ps = config.NVT_TIMESTEP_FS * config.NVT_LOG_INTERVAL / 1000.0

    rg_arr  = np.zeros(n_frames)
    ree_arr = np.zeros(n_frames)

    for i, atoms in enumerate(atoms_list):
        rg_arr[i]  = calc_rg(atoms)
        ree_arr[i] = calc_ree(atoms, topology=args.topology)
        if (i + 1) % 100 == 0:
            print(f"  处理帧 {i+1}/{n_frames}...")

    time_ps = (np.arange(n_frames) + skip) * dt_ps

    print("\n" + "=" * 50)
    print(f"{'回旋半径分析报告':^50}")
    print("=" * 50)
    print(f"★ 平均 Rg：{np.mean(rg_arr):.3f} ± {np.std(rg_arr):.3f} Å")
    if np.any(ree_arr > 0):
        print(f"★ 平均末端距离 Ree：{np.mean(ree_arr):.3f} ± {np.std(ree_arr):.3f} Å")
    print("=" * 50)

    # 保存 CSV
    np.savetxt('rg.csv',
               np.column_stack([time_ps, rg_arr, ree_arr]),
               header='time_ps,Rg_A,Ree_A',
               delimiter=',', comments='')
    print("已保存：rg.csv")

    # 绘图
    fig, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True)

    axes[0].plot(time_ps, rg_arr, color='steelblue', linewidth=0.8)
    axes[0].axhline(np.mean(rg_arr), color='red', linestyle='--',
                    label=f'Mean: {np.mean(rg_arr):.2f} Å')
    axes[0].set_ylabel('Rg (Å)', fontsize=12)
    axes[0].set_title('Radius of Gyration & End-to-End Distance', fontsize=14, fontweight='bold')
    axes[0].legend()
    axes[0].grid(True, linestyle='--', alpha=0.4)

    axes[1].plot(time_ps, ree_arr, color='darkorange', linewidth=0.8)
    if np.any(ree_arr > 0):
        axes[1].axhline(np.mean(ree_arr), color='red', linestyle='--',
                        label=f'Mean: {np.mean(ree_arr):.2f} Å')
        axes[1].legend()
    axes[1].set_xlabel('Time (ps)', fontsize=12)
    axes[1].set_ylabel('Ree (Å)', fontsize=12)
    axes[1].grid(True, linestyle='--', alpha=0.4)

    plt.tight_layout()
    plt.savefig('rg.png', dpi=config.ANALYZE_DPI)
    plt.close()
    print("已保存：rg.png")
    print(f"\n所有文件已保存至：{output_dir}")


if __name__ == '__main__':
    main()
