"""
secondary_structure.py —— 基于 φ/ψ 角的二级结构分析

用法：
    python analysis/secondary_structure.py <traj_file> --topology ref.pdb [--skip 100]

判断规则（简化 DSSP）：
    α-螺旋 : -100° < φ < -30°  且  -70° < ψ < -10°
    β-折叠 : (φ < -100° 或 φ > 50°)  且  (ψ > 100° 或 ψ < -150°)
    无规卷曲 : 其余

输出：
    ss_timeline.png  : 蝴蝶图（x=帧，y=残基，颜色=二级结构类型）
    ss_fraction.png  : α/β/coil 比例随时间变化折线图
    ss.csv           : (frame, residue_idx, ss_type)
"""

import argparse
import os
import sys

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)
import config
from simulation.calculators import create_output_dir
from dihedrals import parse_backbone_from_pdb, compute_phi_psi


SS_HELIX = 0    # α-螺旋
SS_SHEET = 1    # β-折叠
SS_COIL  = 2    # 无规卷曲
SS_NAMES = {SS_HELIX: 'α-Helix', SS_SHEET: 'β-Sheet', SS_COIL: 'Coil'}
SS_COLORS = {SS_HELIX: '#E74C3C', SS_SHEET: '#3498DB', SS_COIL: '#95A5A6'}


def assign_ss(phi_deg, psi_deg):
    """根据 φ/ψ 角分配二级结构类型。"""
    phi, psi = phi_deg, psi_deg
    # α-螺旋
    if -100.0 < phi < -30.0 and -70.0 < psi < -10.0:
        return SS_HELIX
    # β-折叠
    if (phi < -100.0 or phi > 50.0) and (psi > 100.0 or psi < -150.0):
        return SS_SHEET
    return SS_COIL


def main():
    parser = argparse.ArgumentParser(description='基于 φ/ψ 角的二级结构分析')
    parser.add_argument('traj_file', help='轨迹文件路径（ASE .traj 格式）')
    parser.add_argument('--topology', required=True,
                        help='PDB 拓扑文件（必须，用于识别骨架原子）')
    parser.add_argument('--skip', type=int, default=None,
                        help=f'跳过前 N 帧（默认 config.SS_SKIP_FRAMES = {config.SS_SKIP_FRAMES}）')
    args = parser.parse_args()

    skip = args.skip if args.skip is not None else config.SS_SKIP_FRAMES

    for fpath in [args.traj_file, args.topology]:
        if not os.path.isfile(fpath):
            print(f"错误：找不到文件 '{fpath}'")
            sys.exit(1)

    output_dir = create_output_dir('secondary_structure')
    os.chdir(output_dir)

    from ase.io import read
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    # 解析拓扑
    residues = parse_backbone_from_pdb(args.topology)
    n_res = len(residues)
    print(f"拓扑解析：{n_res} 个残基（来自 {args.topology}）")

    print(f"读取轨迹：{args.traj_file}")
    atoms_list = read(args.traj_file, index=f'{skip}:')
    n_frames = len(atoms_list)
    print(f"已加载 {n_frames} 帧（跳过前 {skip} 帧）")

    # ss_matrix[frame, res] = SS 类型（0/1/2），-1 表示无数据
    ss_matrix = np.full((n_frames, n_res), -1, dtype=int)
    rows = []

    for frame_i, atoms in enumerate(atoms_list):
        pos = atoms.get_positions()
        frame_angles = compute_phi_psi(pos, residues)
        for res_i, phi, psi in frame_angles:
            ss = assign_ss(phi, psi)
            ss_matrix[frame_i, res_i] = ss
            rows.append((frame_i, res_i, ss))
        if (frame_i + 1) % 100 == 0:
            print(f"  处理帧 {frame_i+1}/{n_frames}...")

    # 保存 CSV
    np.savetxt('ss.csv',
               np.array(rows, dtype=int),
               header='frame,residue_idx,ss_type',
               delimiter=',', comments='', fmt='%d')
    print("已保存：ss.csv  (ss_type: 0=alpha, 1=beta, 2=coil)")

    # 计算每帧各类型比例（仅有数据的残基）
    frac_helix = np.zeros(n_frames)
    frac_sheet = np.zeros(n_frames)
    frac_coil  = np.zeros(n_frames)

    for f in range(n_frames):
        valid = ss_matrix[f, ss_matrix[f] >= 0]
        if len(valid) == 0:
            continue
        frac_helix[f] = np.sum(valid == SS_HELIX) / len(valid)
        frac_sheet[f] = np.sum(valid == SS_SHEET) / len(valid)
        frac_coil[f]  = np.sum(valid == SS_COIL)  / len(valid)

    print("\n" + "=" * 50)
    print(f"{'二级结构分析报告':^50}")
    print("=" * 50)
    print(f"★ 平均 α-螺旋比例：{np.mean(frac_helix)*100:.1f}%")
    print(f"★ 平均 β-折叠比例：{np.mean(frac_sheet)*100:.1f}%")
    print(f"★ 平均 无规卷曲比例：{np.mean(frac_coil)*100:.1f}%")
    print("=" * 50)

    # 图1：蝴蝶图（ss_timeline）
    # 只绘制有效残基列
    valid_res = [r for r in range(n_res) if np.any(ss_matrix[:, r] >= 0)]
    if valid_res:
        cmap = ListedColormap([SS_COLORS[SS_HELIX], SS_COLORS[SS_SHEET], SS_COLORS[SS_COIL]])
        plot_data = ss_matrix[:, valid_res].astype(float)
        plot_data[plot_data < 0] = np.nan

        fig, ax = plt.subplots(figsize=(max(8, n_frames // 20), max(4, len(valid_res) // 3 + 2)))
        im = ax.imshow(plot_data.T, aspect='auto', origin='lower',
                       cmap=cmap, vmin=0, vmax=2,
                       extent=[0, n_frames, 0, len(valid_res)])
        ax.set_xlabel('Frame', fontsize=12)
        ax.set_ylabel('Residue', fontsize=12)
        ax.set_title('Secondary Structure Timeline', fontsize=14, fontweight='bold')
        legend_elems = [Patch(facecolor=SS_COLORS[k], label=SS_NAMES[k]) for k in [SS_HELIX, SS_SHEET, SS_COIL]]
        ax.legend(handles=legend_elems, loc='upper right', fontsize=9)
        plt.tight_layout()
        plt.savefig('ss_timeline.png', dpi=config.ANALYZE_DPI)
        plt.close()
        print("已保存：ss_timeline.png")

    # 图2：比例折线图
    frames_arr = np.arange(n_frames)
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(frames_arr, frac_helix * 100, color=SS_COLORS[SS_HELIX], label='α-Helix', linewidth=1.0)
    ax.plot(frames_arr, frac_sheet * 100, color=SS_COLORS[SS_SHEET], label='β-Sheet', linewidth=1.0)
    ax.plot(frames_arr, frac_coil  * 100, color=SS_COLORS[SS_COIL],  label='Coil',    linewidth=1.0)
    ax.set_xlabel('Frame', fontsize=12)
    ax.set_ylabel('Fraction (%)', fontsize=12)
    ax.set_title('Secondary Structure Fraction over Time', fontsize=14, fontweight='bold')
    ax.legend()
    ax.grid(True, linestyle='--', alpha=0.4)
    ax.set_ylim(0, 105)
    plt.tight_layout()
    plt.savefig('ss_fraction.png', dpi=config.ANALYZE_DPI)
    plt.close()
    print("已保存：ss_fraction.png")

    print(f"\n所有文件已保存至：{output_dir}")


if __name__ == '__main__':
    main()
