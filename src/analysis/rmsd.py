"""
rmsd.py —— 骨架 RMSD / RMSF 分析

用法：
    python analysis/rmsd.py <traj_file> [--ref ref.xyz] [--skip 100] [--topology ref.pdb]

输出：
    rmsd.csv  : (frame, RMSD_A)
    rmsf.csv  : (atom_idx, RMSF_A)
    rmsd.png  : RMSD 随时间变化
    rmsf.png  : 各原子 RMSF 柱状图
"""

import argparse
import os
import sys

import numpy as np

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)
import config
from simulation.calculators import create_output_dir

try:
    from spyrmsd.rmsd import symmrmsd as _symmrmsd
    HAS_SPYRMSD = True
except ImportError:
    HAS_SPYRMSD = False


def kabsch_align(P, Q):
    """
    Kabsch 算法：找到最小化 RMSD 的旋转矩阵，将 P 对齐到 Q。

    参数：
        P, Q : (N, 3) numpy arrays，已平移至质心。

    返回：
        P_rot : 旋转后的 P（(N, 3) array）。
    """
    H = P.T @ Q
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return P @ R.T


def calc_rmsd(P, Q):
    """计算 P 对齐到 Q 后的 RMSD（Å）。P/Q 均为 (N,3) array。"""
    # 平移至质心
    p_cm = P.mean(axis=0)
    q_cm = Q.mean(axis=0)
    P0 = P - p_cm
    Q0 = Q - q_cm
    # Kabsch 旋转
    P_rot = kabsch_align(P0, Q0)
    diff = P_rot - Q0
    return float(np.sqrt((diff ** 2).sum() / len(P)))


def get_heavy_atom_indices(atoms):
    """返回所有非氢原子的索引列表。atoms: ASE Atoms 对象。"""
    return [i for i, s in enumerate(atoms.get_chemical_symbols()) if s != 'H']


def get_heavy_atom_indices_from_numbers(atomic_numbers):
    """返回所有非氢原子的索引列表。atomic_numbers: 整数序列（原子序数）。"""
    return [i for i, z in enumerate(atomic_numbers) if z != 1]


def get_backbone_indices_from_pdb(pdb_file):
    """
    从 PDB 文件提取骨架原子索引（N、CA、C、O）。
    RMSD_BACKBONE_ONLY=True 时只返回 CA 原子。
    """
    backbone_names = {'N', 'CA', 'C', 'O'}
    ca_only = config.RMSD_BACKBONE_ONLY
    result = []
    atom_count = 0
    with open(pdb_file) as f:
        for line in f:
            if line.startswith(('ATOM', 'HETATM')):
                atom_name = line[12:16].strip()
                if ca_only:
                    if atom_name == 'CA':
                        result.append(atom_count)
                else:
                    if atom_name in backbone_names:
                        result.append(atom_count)
                atom_count += 1
    return result


def _build_adjacency(atoms, sel_idx):
    """
    用 ASE NeighborList 构建原子键连邻接矩阵（sel_idx 子集）。

    返回：(N_sel, N_sel) int numpy array，成键为 1，其余为 0。
    """
    from ase.neighborlist import NeighborList, natural_cutoffs

    cutoffs = natural_cutoffs(atoms, mult=1.2)
    nl = NeighborList(cutoffs, self_interaction=False, bothways=True)
    nl.update(atoms)

    n_all = len(atoms)
    adj_full = np.zeros((n_all, n_all), dtype=np.int8)
    for i in range(n_all):
        indices, _ = nl.get_neighbors(i)
        for j in indices:
            adj_full[i, j] = 1

    sel = np.array(sel_idx)
    return adj_full[np.ix_(sel, sel)]


def calc_rmsd_symm_batch(atoms_list, ref_atoms, sel_idx):
    """
    使用 spyrmsd 对整条轨迹批量计算对称感知 RMSD。

    对称操作只计算一次（cache=True），适合多帧同一分子的情况。

    参数：
        atoms_list : ASE Atoms 对象列表（轨迹帧）
        ref_atoms  : 参考结构 ASE Atoms 对象
        sel_idx    : 参与计算的原子索引列表

    返回：
        rmsd_arr : shape (n_frames,) 的 numpy array，单位 Å
    """
    from ase.data import atomic_numbers

    sel = np.array(sel_idx)
    ref_pos = ref_atoms.get_positions()[sel]
    ref_anum = np.array([atomic_numbers[s] for s in ref_atoms.get_chemical_symbols()])[sel]
    ref_adj = _build_adjacency(ref_atoms, sel_idx)

    coords_list = [a.get_positions()[sel] for a in atoms_list]

    results = _symmrmsd(
        ref_pos, coords_list,
        ref_anum, ref_anum,
        ref_adj, ref_adj,
        center=True, minimize=True, cache=True,
    )
    return np.array(results)


def main():
    parser = argparse.ArgumentParser(description='骨架 RMSD / RMSF 分析')
    parser.add_argument('traj_file', help='轨迹文件路径（ASE .traj 格式）')
    parser.add_argument('--ref', default=None,
                        help='参考结构文件（xyz/pdb 等），默认使用轨迹第一帧')
    parser.add_argument('--skip', type=int, default=None,
                        help=f'跳过前 N 帧（默认 config.RMSD_SKIP_FRAMES = {config.RMSD_SKIP_FRAMES}）')
    parser.add_argument('--topology', default=None,
                        help='PDB 拓扑文件（用于识别骨架原子；未提供则使用所有重原子）')
    parser.add_argument('--timestep', type=float, default=None,
                        help='每帧时间间隔（ps），默认从 config 推算')
    parser.add_argument('--symmetry', action='store_true', default=False,
                        help='启用对称感知 RMSD（需安装 spyrmsd；仅适用于单连通分子，'
                             '多分子/周期性体系请勿使用）')
    atom_group = parser.add_mutually_exclusive_group()
    atom_group.add_argument('--all-atoms', action='store_true', default=False,
                            help='使用所有原子（含 H）计算 RMSD')
    atom_group.add_argument('--heavy-only', action='store_true', default=False,
                            help='仅使用重原子（非 H）计算 RMSD')
    args = parser.parse_args()

    skip = args.skip if args.skip is not None else config.RMSD_SKIP_FRAMES

    if not os.path.isfile(args.traj_file):
        print(f"错误：找不到轨迹文件 '{args.traj_file}'")
        sys.exit(1)

    # 在 chdir 前将所有输入路径转为绝对路径
    traj_file = os.path.abspath(args.traj_file)
    ref_file = os.path.abspath(args.ref) if args.ref else None
    topo_file = os.path.abspath(args.topology) if args.topology else None

    output_dir = create_output_dir('rmsd')
    os.chdir(output_dir)

    from ase.io import read
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    print(f"读取轨迹：{traj_file}")
    atoms_list = read(traj_file, index=f'{skip}:')
    n_frames = len(atoms_list)
    print(f"已加载 {n_frames} 帧（跳过前 {skip} 帧）")

    # 确定是否仅重原子：CLI 标志优先，否则用 config
    if args.all_atoms:
        heavy_only = False
    elif args.heavy_only:
        heavy_only = True
    else:
        heavy_only = config.RMSD_HEAVY_ONLY

    # 确定用于 RMSD 的原子索引
    if topo_file is not None and os.path.isfile(topo_file):
        sel_idx = get_backbone_indices_from_pdb(topo_file)
        mode_str = f"骨架原子（从 {topo_file}，{'仅CA' if config.RMSD_BACKBONE_ONLY else 'N+CA+C+O'}）"
    elif heavy_only:
        sel_idx = get_heavy_atom_indices(atoms_list[0])
        mode_str = "所有重原子（非H）"
    else:
        sel_idx = list(range(len(atoms_list[0])))
        mode_str = "所有原子（含H）"

    if not sel_idx:
        print("警告：未找到目标原子，回退到所有原子")
        sel_idx = list(range(len(atoms_list[0])))

    print(f"原子选择：{mode_str}，共 {len(sel_idx)} 个原子")

    # 参考结构
    if ref_file is not None and os.path.isfile(ref_file):
        ref_atoms = read(ref_file)
        print(f"参考结构：{ref_file}")
    else:
        ref_atoms = atoms_list[0]
        print("参考结构：轨迹第一帧")

    ref_pos = ref_atoms.get_positions()[sel_idx]

    # 推算时间轴
    if args.timestep is not None:
        dt_ps = args.timestep
    else:
        dt_ps = config.NVT_TIMESTEP_FS * config.NVT_LOG_INTERVAL / 1000.0

    # 计算 RMSD（每帧）
    all_pos = np.array([a.get_positions()[sel_idx] for a in atoms_list])

    if args.symmetry and HAS_SPYRMSD:
        print(f"使用 spyrmsd 对称感知 RMSD（批量，cache=True）...")
        rmsd_arr = calc_rmsd_symm_batch(atoms_list, ref_atoms, sel_idx)
    else:
        if args.symmetry and not HAS_SPYRMSD:
            print("警告：--symmetry 需要 spyrmsd，未安装，回退到标准 Kabsch RMSD。")
        rmsd_arr = np.zeros(n_frames)
        for i in range(n_frames):
            rmsd_arr[i] = calc_rmsd(all_pos[i], ref_pos)
            if (i + 1) % 100 == 0:
                print(f"  RMSD 帧 {i+1}/{n_frames}...")

    # 计算 RMSF（每原子）
    # 先将所有帧 Kabsch 对齐到参考结构，消除平动/转动漂移
    q_cm = ref_pos.mean(axis=0)
    Q0 = ref_pos - q_cm
    aligned_pos = np.zeros_like(all_pos)
    for i in range(n_frames):
        P0 = all_pos[i] - all_pos[i].mean(axis=0)
        aligned_pos[i] = kabsch_align(P0, Q0) + q_cm

    mean_pos = aligned_pos.mean(axis=0)
    rmsf_arr = np.sqrt(((aligned_pos - mean_pos) ** 2).sum(axis=2).mean(axis=0))

    time_ps = (np.arange(n_frames) + skip) * dt_ps

    print("\n" + "=" * 50)
    print(f"{'RMSD / RMSF 分析报告':^50}")
    print("=" * 50)
    print(f"★ 平均 RMSD：{np.mean(rmsd_arr):.3f} ± {np.std(rmsd_arr):.3f} Å")
    print(f"★ 平均 RMSF：{np.mean(rmsf_arr):.3f} ± {np.std(rmsf_arr):.3f} Å")
    print("=" * 50)

    # 保存 CSV
    np.savetxt('rmsd.csv',
               np.column_stack([time_ps, rmsd_arr]),
               header='time_ps,RMSD_A',
               delimiter=',', comments='')
    with open('rmsf.csv', 'w') as f:
        f.write('atom_idx,RMSF_A\n')
        for idx, val in zip(sel_idx, rmsf_arr):
            f.write(f'{idx},{val:.6f}\n')
    print("已保存：rmsd.csv, rmsf.csv")

    # 绘图
    fig, axes = plt.subplots(2, 1, figsize=(10, 8))

    axes[0].plot(time_ps, rmsd_arr, color='steelblue', linewidth=0.8)
    axes[0].axhline(np.mean(rmsd_arr), color='red', linestyle='--',
                    label=f'Mean: {np.mean(rmsd_arr):.2f} Å')
    axes[0].set_xlabel('Time (ps)', fontsize=12)
    axes[0].set_ylabel('RMSD (Å)', fontsize=12)
    axes[0].set_title(f'RMSD ({mode_str})', fontsize=14, fontweight='bold')
    axes[0].legend()
    axes[0].grid(True, linestyle='--', alpha=0.4)

    axes[1].bar(range(len(rmsf_arr)), rmsf_arr, color='darkorange', alpha=0.7, width=0.8)
    axes[1].set_xlabel('Atom index (in selection)', fontsize=12)
    axes[1].set_ylabel('RMSF (Å)', fontsize=12)
    axes[1].set_title('Per-atom RMSF', fontsize=14, fontweight='bold')
    axes[1].grid(True, linestyle='--', alpha=0.4, axis='y')

    plt.tight_layout()
    plt.savefig('rmsd.png', dpi=config.ANALYZE_DPI)
    plt.close()
    print("已保存：rmsd.png")
    print(f"\n所有文件已保存至：{output_dir}")


if __name__ == '__main__':
    main()
