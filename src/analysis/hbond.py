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

try:
    from tqdm import tqdm as _tqdm
    HAS_TQDM = True
except ImportError:
    HAS_TQDM = False

try:
    import pandas as _pd
    HAS_PANDAS = True
except ImportError:
    HAS_PANDAS = False

try:
    import MDAnalysis as _mda
    from MDAnalysis.coordinates.memory import MemoryReader as _MemReader
    from MDAnalysis.analysis.hydrogenbonds import HydrogenBondAnalysis as _HBA
    HAS_MDA_HBOND = True
except ImportError:
    HAS_MDA_HBOND = False

try:
    import numpy as _np_nb  # numba 函数内部使用的 numpy 引用
    import numba as _numba

    @_numba.njit(cache=True)
    def _mic_scalar(dx, dy, dz, cell, cell_inv, use_pbc):
        """返回最小镜像位移的三个分量（标量输入/输出，numba 友好）。"""
        if not use_pbc:
            return dx, dy, dz
        s0 = cell_inv[0, 0]*dx + cell_inv[0, 1]*dy + cell_inv[0, 2]*dz
        s1 = cell_inv[1, 0]*dx + cell_inv[1, 1]*dy + cell_inv[1, 2]*dz
        s2 = cell_inv[2, 0]*dx + cell_inv[2, 1]*dy + cell_inv[2, 2]*dz
        s0 -= round(s0)
        s1 -= round(s1)
        s2 -= round(s2)
        ox = cell[0, 0]*s0 + cell[0, 1]*s1 + cell[0, 2]*s2
        oy = cell[1, 0]*s0 + cell[1, 1]*s1 + cell[1, 2]*s2
        oz = cell[2, 0]*s0 + cell[2, 1]*s1 + cell[2, 2]*s2
        return ox, oy, oz

    @_numba.njit(cache=True)
    def _count_hbonds_numba(pos, donor_arr, acceptor_arr, h_arr,
                             cell, cell_inv, use_pbc,
                             oh_cutoff, da_cutoff, angle_cutoff_rad):
        """
        JIT 编译的氢键计数内核。

        参数均为 numpy 数组（int64 索引，float64 坐标）。
        返回该帧的氢键总数（int）。
        """
        n_h = len(h_arr)
        n_d = len(donor_arr)
        n_a = len(acceptor_arr)

        # --- Step 1: 为每个 H 找最近的成键供体 ---
        h_donor = _np_nb.full(n_h, -1, dtype=_np_nb.int64)
        h_donor_dist = _np_nb.full(n_h, oh_cutoff + 1.0)

        for hi_pos in range(n_h):
            hi = h_arr[hi_pos]
            for di_pos in range(n_d):
                di = donor_arr[di_pos]
                dx, dy, dz = _mic_scalar(
                    pos[di, 0] - pos[hi, 0],
                    pos[di, 1] - pos[hi, 1],
                    pos[di, 2] - pos[hi, 2],
                    cell, cell_inv, use_pbc,
                )
                dist = (dx*dx + dy*dy + dz*dz) ** 0.5
                if dist < oh_cutoff and dist < h_donor_dist[hi_pos]:
                    h_donor_dist[hi_pos] = dist
                    h_donor[hi_pos] = di_pos

        # --- Step 2: 对每个 D-H 键搜索受体 ---
        n_hbonds = 0
        for hi_pos in range(n_h):
            if h_donor[hi_pos] < 0:
                continue
            hi = h_arr[hi_pos]
            di = donor_arr[h_donor[hi_pos]]

            # D→H 方向单位向量（原代码与此一致）
            ddx, ddy, ddz = _mic_scalar(
                pos[di, 0] - pos[hi, 0],
                pos[di, 1] - pos[hi, 1],
                pos[di, 2] - pos[hi, 2],
                cell, cell_inv, use_pbc,
            )
            norm_dh = (ddx*ddx + ddy*ddy + ddz*ddz) ** 0.5
            if norm_dh < 1e-12:
                continue
            ddx /= norm_dh
            ddy /= norm_dh
            ddz /= norm_dh

            for ai_pos in range(n_a):
                ai = acceptor_arr[ai_pos]
                if ai == di:
                    continue
                # D···A 距离
                dax, day, daz = _mic_scalar(
                    pos[ai, 0] - pos[di, 0],
                    pos[ai, 1] - pos[di, 1],
                    pos[ai, 2] - pos[di, 2],
                    cell, cell_inv, use_pbc,
                )
                dist_da = (dax*dax + day*day + daz*daz) ** 0.5
                if dist_da >= da_cutoff:
                    continue
                # H→A 方向单位向量
                hax, hay, haz = _mic_scalar(
                    pos[ai, 0] - pos[hi, 0],
                    pos[ai, 1] - pos[hi, 1],
                    pos[ai, 2] - pos[hi, 2],
                    cell, cell_inv, use_pbc,
                )
                norm_ha = (hax*hax + hay*hay + haz*haz) ** 0.5
                if norm_ha < 1e-12:
                    continue
                hax /= norm_ha
                hay /= norm_ha
                haz /= norm_ha
                # D-H···A 角度（H 为顶点）
                cos_a = ddx*hax + ddy*hay + ddz*haz
                if cos_a > 1.0:
                    cos_a = 1.0
                elif cos_a < -1.0:
                    cos_a = -1.0
                if _np_nb.arccos(cos_a) < angle_cutoff_rad:
                    n_hbonds += 1

        return n_hbonds

    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False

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

    oh_bond_cutoff = 1.2
    angle_cutoff_rad = np.deg2rad(angle_cutoff_deg)

    # --- 快速路径：numba JIT 内核 ---
    if HAS_NUMBA:
        use_pbc = bool(any(pbc))
        cell_arr = np.array(cell, dtype=np.float64)
        cell_inv = np.linalg.inv(cell_arr) if use_pbc else np.eye(3, dtype=np.float64)
        return int(_count_hbonds_numba(
            np.ascontiguousarray(pos, dtype=np.float64),
            np.array(donor_idx, dtype=np.int64),
            np.array(acceptor_idx, dtype=np.int64),
            np.array(h_idx, dtype=np.int64),
            cell_arr, cell_inv, use_pbc,
            oh_bond_cutoff, oo_cutoff, angle_cutoff_rad,
        ))

    # --- 普通路径：原始 ASE find_mic 实现 ---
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

    n_hbonds = 0
    for hi, donor_i in h_to_donor.items():
        dr_dh, _ = find_mic(pos[donor_i] - pos[hi], cell=cell, pbc=pbc)
        dr_dh_norm = dr_dh / (np.linalg.norm(dr_dh) + 1e-12)

        for acceptor_i in acceptor_idx:
            if acceptor_i == donor_i:
                continue
            dr_da, dist_da = find_mic(pos[acceptor_i] - pos[donor_i], cell=cell, pbc=pbc)
            if dist_da >= oo_cutoff:
                continue
            dr_ha, _ = find_mic(pos[acceptor_i] - pos[hi], cell=cell, pbc=pbc)
            dr_ha_norm = dr_ha / (np.linalg.norm(dr_ha) + 1e-12)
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
    if HAS_MDA_HBOND:
        # ── MDAnalysis 路径：增强输出（供体-受体对、氢键寿命）──────────────
        print("使用 MDAnalysis HydrogenBondAnalysis（增强模式）...")
        _positions = np.array([a.get_positions() for a in atoms_list], dtype=np.float32)
        _n_atoms = len(atoms_list[0])
        _symbols = atoms_list[0].get_chemical_symbols()

        u = _mda.Universe.empty(_n_atoms, trajectory=True)
        u.add_TopologyAttr('name', _symbols)
        u.add_TopologyAttr('element', _symbols)
        u.load_new(_positions, format=_MemReader)
        if atoms_list[0].get_pbc().any():
            for _ts, _a in zip(u.trajectory, atoms_list):
                _ts.dimensions = _a.get_cell_lengths_and_angles()

        _donors_sel = 'name ' + ' '.join(sorted(set(donor_elems)))
        _acceptors_sel = 'name ' + ' '.join(sorted(set(acceptor_elems)))
        # MDAnalysis 角度约定：D-H···A > cutoff（我们的 cutoff 是偏离 180° 的最大角）
        _mda_angle_cutoff = 180.0 - angle_cutoff

        hba = _HBA(
            u,
            donors_sel=_donors_sel,
            hydrogens_sel='name H',
            acceptors_sel=_acceptors_sel,
            d_h_cutoff=1.2,
            d_a_cutoff=oo_cutoff,
            d_h_a_angle_cutoff=_mda_angle_cutoff,
        )
        hba.run()

        # 每帧计数
        counts = hba.count_by_time()
        n_hbonds_arr = np.array(counts[:, 1], dtype=int) if counts.ndim == 2 else np.array(counts, dtype=int)

        # 保存供体-受体对 CSV
        if len(hba.results.hbonds) > 0:
            pairs_data = hba.results.hbonds  # [frame, donor_idx, H_idx, acceptor_idx, dist, angle]
            cols = ['frame', 'donor_idx', 'H_idx', 'acceptor_idx', 'dist_DA_A', 'angle_DHA_deg']
            if HAS_PANDAS:
                _pd.DataFrame(pairs_data[:, :len(cols)], columns=cols).to_csv(
                    'hbond_pairs.csv', index=False)
            else:
                np.savetxt('hbond_pairs.csv', pairs_data[:, :len(cols)],
                           header=','.join(cols), delimiter=',', comments='')
            print("已保存：hbond_pairs.csv（供体-受体对详情）")
        else:
            print("提示：未检测到氢键，跳过 hbond_pairs.csv。")
    else:
        # ── 原始路径：numba/pure-Python ────────────────────────────────────
        n_hbonds_arr = np.zeros(n_frames, dtype=int)
        frame_iter = _tqdm(enumerate(atoms_list), total=n_frames, desc='分析帧') if HAS_TQDM else enumerate(atoms_list)
        for i, atoms in frame_iter:
            n_hbonds_arr[i] = count_hbonds_frame(
                atoms, oo_cutoff, angle_cutoff,
                donor_elems=donor_elems, acceptor_elems=acceptor_elems,
            )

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
    if HAS_PANDAS:
        _pd.DataFrame({
            'frame': np.arange(n_frames),
            'n_hbonds_total': n_hbonds_arr,
            'hbonds_per_mol_or_total': hbonds_per_mol,
        }).to_csv('hbond.csv', index=False)
    else:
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
