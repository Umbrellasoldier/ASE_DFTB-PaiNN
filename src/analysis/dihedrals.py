"""
dihedrals.py —— Ramachandran 图（φ/ψ 二面角分析）

用法：
    python analysis/dihedrals.py <traj_file> --topology ref.pdb [--skip 100]

需要提供 PDB 拓扑文件以识别骨架原子（N、CA、C）的残基归属。

输出：
    ramachandran.png : φ/ψ 散点图（点按密度着色）
    dihedrals.csv    : (frame, residue_idx, phi_deg, psi_deg)
"""

import argparse
import os
import sys

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)
import config
from simulation.calculators import create_output_dir


def dihedral(p0, p1, p2, p3):
    """
    计算 p0-p1-p2-p3 的二面角（度）。

    参数：
        p0, p1, p2, p3 : (3,) numpy arrays

    返回：
        angle_deg : 二面角（度），范围 [-180, 180]
    """
    import numpy as np
    b1 = p1 - p0
    b2 = p2 - p1
    b3 = p3 - p2

    n1 = np.cross(b1, b2)
    n2 = np.cross(b2, b3)

    n1_norm = np.linalg.norm(n1)
    n2_norm = np.linalg.norm(n2)
    if n1_norm < 1e-10 or n2_norm < 1e-10:
        return 0.0

    n1 = n1 / n1_norm
    n2 = n2 / n2_norm

    b2_unit = b2 / (np.linalg.norm(b2) + 1e-12)
    cos_a = np.clip(np.dot(n1, n2), -1.0, 1.0)
    sin_a = np.dot(np.cross(n1, n2), b2_unit)
    return float(np.degrees(np.arctan2(sin_a, cos_a)))


def parse_backbone_from_pdb(pdb_file):
    """
    从 PDB 文件解析骨架原子索引，按残基分组。

    返回：
        residues : list of dict，每个 dict 含：
            'resid'  : 残基编号（int）
            'resname': 残基名称（str）
            'N'      : N 原子全局索引（int 或 None）
            'CA'     : CA 原子全局索引（int 或 None）
            'C'      : C 骨架原子全局索引（int 或 None）
    """
    from collections import OrderedDict

    residues_dict = OrderedDict()
    atom_count = 0

    with open(pdb_file) as f:
        for line in f:
            if not line.startswith(('ATOM', 'HETATM')):
                atom_count += (1 if line.startswith('HETATM') else 0)
                continue

            atom_name = line[12:16].strip()
            res_name  = line[17:20].strip()
            chain     = line[21].strip()
            res_seq   = int(line[22:26].strip())
            key       = (chain, res_seq)

            if key not in residues_dict:
                residues_dict[key] = {
                    'resid': res_seq, 'resname': res_name, 'chain': chain,
                    'N': None, 'CA': None, 'C': None,
                }

            if atom_name == 'N':
                residues_dict[key]['N'] = atom_count
            elif atom_name == 'CA':
                residues_dict[key]['CA'] = atom_count
            elif atom_name == 'C':
                residues_dict[key]['C'] = atom_count

            atom_count += 1

    return list(residues_dict.values())


def compute_phi_psi(pos, residues):
    """
    计算所有残基的 φ/ψ 角。

    参数：
        pos      : (N_atoms, 3) numpy array
        residues : parse_backbone_from_pdb() 的返回值

    返回：
        angles : list of (res_idx, phi_deg, psi_deg)，仅包含可计算的残基。
    """
    angles = []
    n_res = len(residues)

    for i in range(n_res):
        r = residues[i]
        # 需要前一个残基的 C 来计算 φ，后一个残基的 N 来计算 ψ
        prev_C = residues[i - 1]['C'] if i > 0 else None
        next_N = residues[i + 1]['N'] if i < n_res - 1 else None

        N_i  = r['N']
        CA_i = r['CA']
        C_i  = r['C']

        if any(x is None for x in [N_i, CA_i, C_i]):
            continue

        # φ(i) = dihedral(C(i-1), N(i), CA(i), C(i))
        if prev_C is not None:
            phi = dihedral(pos[prev_C], pos[N_i], pos[CA_i], pos[C_i])
        else:
            phi = float('nan')

        # ψ(i) = dihedral(N(i), CA(i), C(i), N(i+1))
        if next_N is not None:
            psi = dihedral(pos[N_i], pos[CA_i], pos[C_i], pos[next_N])
        else:
            psi = float('nan')

        if not (phi != phi) and not (psi != psi):   # 排除 NaN
            angles.append((i, phi, psi))

    return angles


def main():
    parser = argparse.ArgumentParser(description='Ramachandran φ/ψ 二面角分析')
    parser.add_argument('traj_file', help='轨迹文件路径（ASE .traj 格式）')
    parser.add_argument('--topology', required=True,
                        help='PDB 拓扑文件（必须，用于识别骨架原子）')
    parser.add_argument('--skip', type=int, default=None,
                        help=f'跳过前 N 帧（默认 config.DIHEDRAL_SKIP_FRAMES = {config.DIHEDRAL_SKIP_FRAMES}）')
    args = parser.parse_args()

    skip = args.skip if args.skip is not None else config.DIHEDRAL_SKIP_FRAMES

    for fpath in [args.traj_file, args.topology]:
        if not os.path.isfile(fpath):
            print(f"错误：找不到文件 '{fpath}'")
            sys.exit(1)

    output_dir = create_output_dir('dihedrals')
    os.chdir(output_dir)

    from ase.io import read
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    # 解析拓扑
    residues = parse_backbone_from_pdb(args.topology)
    print(f"拓扑解析：{len(residues)} 个残基（来自 {args.topology}）")

    print(f"读取轨迹：{args.traj_file}")
    atoms_list = read(args.traj_file, index=f'{skip}:')
    n_frames = len(atoms_list)
    print(f"已加载 {n_frames} 帧（跳过前 {skip} 帧）")

    # 收集所有帧的 φ/ψ
    all_phi = []
    all_psi = []
    rows    = []

    for frame_i, atoms in enumerate(atoms_list):
        pos = atoms.get_positions()
        frame_angles = compute_phi_psi(pos, residues)
        for res_i, phi, psi in frame_angles:
            all_phi.append(phi)
            all_psi.append(psi)
            rows.append((frame_i, res_i, phi, psi))
        if (frame_i + 1) % 100 == 0:
            print(f"  处理帧 {frame_i+1}/{n_frames}...")

    all_phi = np.array(all_phi)
    all_psi = np.array(all_psi)

    print(f"\n共收集 {len(all_phi)} 个 φ/ψ 数据点")

    # 保存 CSV
    np.savetxt('dihedrals.csv',
               np.array(rows),
               header='frame,residue_idx,phi_deg,psi_deg',
               delimiter=',', comments='', fmt=['%d', '%d', '%.3f', '%.3f'])
    print("已保存：dihedrals.csv")

    # Ramachandran 图（密度着色）
    fig, ax = plt.subplots(figsize=(8, 8))

    # 背景区域标注
    ax.axhspan(-70, -10, xmin=(-100 + 180) / 360, xmax=(-30 + 180) / 360,
               alpha=0.08, color='red', label='α-helix region')
    ax.axhspan(100, 180, xmin=0, xmax=(-100 + 180) / 360,
               alpha=0.08, color='blue')
    ax.axhspan(-180, -150, xmin=0, xmax=(-100 + 180) / 360,
               alpha=0.08, color='blue', label='β-sheet region')

    # 散点图（按密度着色）
    if len(all_phi) > 0:
        from scipy.stats import gaussian_kde
        try:
            xy  = np.vstack([all_phi, all_psi])
            kde = gaussian_kde(xy)
            z   = kde(xy)
            idx = z.argsort()
            sc  = ax.scatter(all_phi[idx], all_psi[idx], c=z[idx],
                             s=2, cmap='viridis', alpha=0.6)
            plt.colorbar(sc, ax=ax, label='Density')
        except Exception:
            ax.scatter(all_phi, all_psi, s=2, alpha=0.3, color='steelblue')

    ax.axhline(0, color='gray', linewidth=0.5, linestyle='--')
    ax.axvline(0, color='gray', linewidth=0.5, linestyle='--')
    ax.set_xlim(-180, 180)
    ax.set_ylim(-180, 180)
    ax.set_xlabel('φ (degrees)', fontsize=13)
    ax.set_ylabel('ψ (degrees)', fontsize=13)
    ax.set_title('Ramachandran Plot', fontsize=15, fontweight='bold')
    ax.legend(fontsize=9)
    ax.set_aspect('equal')

    plt.tight_layout()
    plt.savefig('ramachandran.png', dpi=config.ANALYZE_DPI)
    plt.close()
    print("已保存：ramachandran.png")
    print(f"\n所有文件已保存至：{output_dir}")


if __name__ == '__main__':
    main()
