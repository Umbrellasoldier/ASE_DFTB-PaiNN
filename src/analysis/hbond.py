"""
hbond.py —— 氢键分析（支持水体系和多肽体系）

用法：
    python analysis/hbond.py <traj_file> [--skip 100] [--mode water|peptide]

氢键判据：
    - D···A 距离 < HBOND_OO_CUTOFF（默认 3.5 Å，D/A = 供体/受体重原子）
    - D-H···A 角度 < HBOND_ANGLE_CUTOFF（默认 30°，即 D-H···A 角 > 150°）

模式：
    water   : D/A 仅为 O（默认，向后兼容）
    peptide : D/A 为 O 和 N

输出：
    hbond.png：每帧氢键数随时间变化
    hbond.csv：(frame, n_hbonds)
    终端打印：平均氢键数统计
"""

import argparse
import os
import sys

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)
import config
from simulation.calculators import create_output_dir


def count_hbonds_frame(atoms, oo_cutoff, angle_cutoff_deg,
                        donor_elems=None, acceptor_elems=None):
    """
    统计单帧中的氢键数。

    参数：
        atoms            : ASE Atoms 对象
        oo_cutoff        : D···A 距离阈值（Å）
        angle_cutoff_deg : D-H···A 角度阈值（偏离 180° 的最大角度，度）
        donor_elems      : 供体重原子元素集合，默认 ('O',)（水模式）
        acceptor_elems   : 受体重原子元素集合，默认 ('O',)（水模式）

    返回：
        n_hbonds : 该帧氢键总数（整数）
    """
    import numpy as np
    from ase.geometry import find_mic

    if donor_elems is None:
        donor_elems = ('O',)
    if acceptor_elems is None:
        acceptor_elems = ('O',)

    symbols = atoms.get_chemical_symbols()
    pos     = atoms.get_positions()
    cell    = atoms.get_cell()
    pbc     = atoms.get_pbc()

    donor_idx    = [i for i, s in enumerate(symbols) if s in donor_elems]
    acceptor_idx = [i for i, s in enumerate(symbols) if s in acceptor_elems]
    h_idx        = [i for i, s in enumerate(symbols) if s == 'H']

    if not donor_idx or not h_idx:
        return 0

    # 找每个 H 的成键供体重原子（O-H 或 N-H，距离 < 1.2 Å）
    oh_bond_cutoff = 1.2
    h_to_donor = {}  # H 索引 → 成键供体重原子索引
    for hi in h_idx:
        min_dist = oh_bond_cutoff + 1.0
        bonded_d = None
        for di in donor_idx:
            dr, dist = find_mic(pos[hi] - pos[di], cell=cell, pbc=pbc)
            if dist < oh_bond_cutoff:
                if dist < min_dist:
                    min_dist = dist
                    bonded_d = di
        if bonded_d is not None:
            h_to_donor[hi] = bonded_d

    angle_cutoff_rad = np.deg2rad(angle_cutoff_deg)
    n_hbonds = 0

    # 遍历所有 D-H 键，寻找受体
    for hi, donor_i in h_to_donor.items():
        # H → donor 方向向量
        dr_dh, _ = find_mic(pos[donor_i] - pos[hi], cell=cell, pbc=pbc)
        dr_dh_norm = dr_dh / (np.linalg.norm(dr_dh) + 1e-12)

        for acceptor_i in acceptor_idx:
            if acceptor_i == donor_i:
                continue
            # D···A 距离
            dr_da, dist_da = find_mic(pos[acceptor_i] - pos[donor_i], cell=cell, pbc=pbc)
            if dist_da >= oo_cutoff:
                continue
            # H···A 方向（H → acceptor）
            dr_ha, _ = find_mic(pos[acceptor_i] - pos[hi], cell=cell, pbc=pbc)
            dr_ha_norm = dr_ha / (np.linalg.norm(dr_ha) + 1e-12)
            # D-H···A 角度（H 为顶点）
            cos_angle = np.clip(np.dot(dr_dh_norm, dr_ha_norm), -1.0, 1.0)
            angle = np.arccos(cos_angle)
            if angle < angle_cutoff_rad:
                n_hbonds += 1

    return n_hbonds


def main():
    parser = argparse.ArgumentParser(description='氢键分析（水体系/多肽体系）')
    parser.add_argument('traj_file', help='轨迹文件路径（ASE .traj 格式）')
    parser.add_argument('--skip', type=int, default=None,
                        help=f'跳过前 N 帧（默认 config.HBOND_SKIP_FRAMES = {config.HBOND_SKIP_FRAMES}）')
    parser.add_argument('--oo-cutoff', type=float, default=None, dest='oo_cutoff',
                        help=f'D···A 距离阈值 Å（默认 config.HBOND_OO_CUTOFF = {config.HBOND_OO_CUTOFF}）')
    parser.add_argument('--angle-cutoff', type=float, default=None, dest='angle_cutoff',
                        help=f'角度阈值 度（默认 config.HBOND_ANGLE_CUTOFF = {config.HBOND_ANGLE_CUTOFF}）')
    parser.add_argument('--mode', choices=['water', 'peptide'], default='water',
                        help='water=仅O-H···O（默认）; peptide=O/N-H···O/N')
    args = parser.parse_args()

    skip          = args.skip         if args.skip         is not None else config.HBOND_SKIP_FRAMES
    oo_cutoff     = args.oo_cutoff    if args.oo_cutoff    is not None else config.HBOND_OO_CUTOFF
    angle_cutoff  = args.angle_cutoff if args.angle_cutoff is not None else config.HBOND_ANGLE_CUTOFF

    if args.mode == 'peptide':
        donor_elems    = ('O', 'N')
        acceptor_elems = ('O', 'N')
    else:
        donor_elems    = ('O',)
        acceptor_elems = ('O',)

    if not os.path.isfile(args.traj_file):
        print(f"错误：找不到轨迹文件 '{args.traj_file}'")
        sys.exit(1)

    output_dir = create_output_dir('hbond')
    os.chdir(output_dir)

    from ase.io import read
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    print(f"读取轨迹：{args.traj_file}")
    print(f"分析模式：{args.mode}  供体={donor_elems}  受体={acceptor_elems}")
    atoms_list = read(args.traj_file, index=f'{skip}:')
    n_frames = len(atoms_list)
    print(f"已加载 {n_frames} 帧（跳过前 {skip} 帧）")
    print(f"氢键判据：D···A < {oo_cutoff} Å，D-H···A 角 < {angle_cutoff}°")

    # 统计每帧氢键数
    n_hbonds_arr = np.zeros(n_frames, dtype=int)
    for i, atoms in enumerate(atoms_list):
        n_hbonds_arr[i] = count_hbonds_frame(
            atoms, oo_cutoff, angle_cutoff,
            donor_elems=donor_elems, acceptor_elems=acceptor_elems,
        )
        if (i + 1) % 50 == 0:
            print(f"  处理帧 {i+1}/{n_frames}...")

    mean_hb = np.mean(n_hbonds_arr)
    std_hb  = np.std(n_hbonds_arr)

    print("\n" + "=" * 50)
    print(f"{'氢键分析报告':^50}")
    print("=" * 50)

    if args.mode == 'water':
        symbols = atoms_list[0].get_chemical_symbols()
        n_water = sum(1 for s in symbols if s == 'O')
        hbonds_per_mol = n_hbonds_arr / max(1, n_water)
        mean_per_mol = np.mean(hbonds_per_mol)
        std_per_mol  = np.std(hbonds_per_mol)
        print(f"水分子数：{n_water}")
        print(f"★ 平均氢键数/分子：{mean_per_mol:.2f} ± {std_per_mol:.2f}")
        print(f"  实验值（液态水，300 K）：~3.5")
    else:
        hbonds_per_mol = n_hbonds_arr.astype(float)
        print(f"★ 每帧平均总氢键数：{mean_hb:.2f} ± {std_hb:.2f}")

    print("=" * 50)

    # 保存 CSV
    np.savetxt('hbond.csv',
               np.column_stack([np.arange(n_frames), n_hbonds_arr, hbonds_per_mol]),
               header='frame,n_hbonds_total,hbonds_per_mol_or_total',
               delimiter=',', comments='')
    print("已保存：hbond.csv")

    # 绘图
    fig, axes = plt.subplots(2, 1, figsize=(10, 8))

    frames = np.arange(n_frames)
    axes[0].plot(frames, n_hbonds_arr, color='blue', linewidth=0.8, label='Total H-bonds')
    axes[0].set_ylabel('Number of H-bonds', fontsize=12)
    axes[0].set_title(f'Hydrogen Bond Analysis ({args.mode} mode)', fontsize=14, fontweight='bold')
    axes[0].legend()
    axes[0].grid(True, linestyle='--', alpha=0.4)

    axes[1].plot(frames, hbonds_per_mol, color='green', linewidth=0.8,
                 label='H-bonds/mol' if args.mode == 'water' else 'Total H-bonds')
    mean_val = np.mean(hbonds_per_mol)
    axes[1].axhline(mean_val, color='red', linestyle='--', label=f'Mean: {mean_val:.2f}')
    if args.mode == 'water':
        axes[1].axhline(3.5, color='gray', linestyle=':', label='Exp. ~3.5')
        axes[1].set_ylabel('H-bonds per molecule', fontsize=12)
    else:
        axes[1].set_ylabel('H-bonds per frame', fontsize=12)
    axes[1].set_xlabel('Frame', fontsize=12)
    axes[1].legend()
    axes[1].grid(True, linestyle='--', alpha=0.4)

    plt.tight_layout()
    plt.savefig('hbond.png', dpi=config.ANALYZE_DPI)
    plt.close()
    print("已保存：hbond.png")
    print(f"\n所有文件已保存至：{output_dir}")


if __name__ == '__main__':
    main()
