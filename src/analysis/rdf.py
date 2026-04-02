"""
rdf.py —— 径向分布函数（RDF）分析

用法：
    python analysis/rdf.py <traj_file> [--skip 100] [--cutoff 8.0] [--nbins 200]

输出：
    rdf_OO.csv, rdf_OH.csv, rdf_HH.csv（距离, g(r)）
    rdf.png（三线合并图）
"""

import argparse
import os
import sys

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)
import config
from simulation.calculators import create_output_dir

try:
    import MDAnalysis as _mda
    from MDAnalysis.coordinates.memory import MemoryReader as _MemReader
    from MDAnalysis.analysis.rdf import InterRDF as _InterRDF
    HAS_MDA = True
except ImportError:
    HAS_MDA = False


def _build_mda_universe(atoms_list):
    """从 ASE 轨迹列表构建 MDAnalysis Universe（via MemoryReader）。"""
    import numpy as np

    n_atoms = len(atoms_list[0])
    symbols = atoms_list[0].get_chemical_symbols()
    positions = np.array([a.get_positions() for a in atoms_list], dtype=np.float32)

    u = _mda.Universe.empty(n_atoms, trajectory=True)
    u.add_TopologyAttr('name', symbols)
    u.add_TopologyAttr('element', symbols)
    u.load_new(positions, format=_MemReader)

    # 设置周期性边界（如有）
    if atoms_list[0].get_pbc().any():
        for ts, atoms in zip(u.trajectory, atoms_list):
            ts.dimensions = atoms.get_cell_lengths_and_angles()

    return u


def _compute_rdf_mda(atoms_list, cutoff, nbins, pairs):
    """使用 MDAnalysis InterRDF 计算各对 RDF（C 扩展，10–50x 快于 ASE）。"""
    import numpy as np

    u = _build_mda_universe(atoms_list)
    results = {}
    for elem1, elem2 in pairs:
        print(f"  计算 {elem1}-{elem2} RDF（MDAnalysis）...")
        sel1 = u.select_atoms(f'element {elem1}')
        sel2 = u.select_atoms(f'element {elem2}')
        rdf_obj = _InterRDF(sel1, sel2, range=(0.0, cutoff), nbins=nbins)
        rdf_obj.run()
        # 兼容 MDAnalysis 新旧 API（2.x 用 results 命名空间）
        try:
            distances = rdf_obj.results.bins
            rdf_vals = rdf_obj.results.rdf
        except AttributeError:
            distances = rdf_obj.bins
            rdf_vals = rdf_obj.rdf
        results[f"{elem1}{elem2}"] = (np.asarray(distances), np.asarray(rdf_vals))
    return results


def _compute_rdf_ase(atoms_list, cutoff, nbins, pairs):
    """使用 ASE Analysis 计算各对 RDF（fallback）。"""
    from ase.geometry.analysis import Analysis
    import numpy as np

    ana = Analysis(atoms_list)
    results = {}
    for elem1, elem2 in pairs:
        print(f"  计算 {elem1}-{elem2} RDF（ASE）...")
        rdf, distances = ana.get_rdf(cutoff, nbins, elements=(elem1, elem2), return_dists=True)
        results[f"{elem1}{elem2}"] = (distances, rdf)
    return results


def compute_rdf(traj_file, skip, cutoff, nbins, pairs):
    """计算各对 RDF，优先使用 MDAnalysis（快速），fallback 到 ASE。"""
    from ase.io import read

    print(f"读取轨迹：{traj_file}")
    atoms_list = read(traj_file, index=f'{skip}:')
    print(f"已加载 {len(atoms_list)} 帧（跳过前 {skip} 帧）")

    if HAS_MDA:
        return _compute_rdf_mda(atoms_list, cutoff, nbins, pairs)
    return _compute_rdf_ase(atoms_list, cutoff, nbins, pairs)


def main():
    parser = argparse.ArgumentParser(description='径向分布函数（RDF）分析')
    parser.add_argument('traj_file', help='轨迹文件路径（ASE .traj 格式）')
    parser.add_argument('--skip', type=int, default=None,
                        help=f'跳过前 N 帧（默认 config.RDF_SKIP_FRAMES = {config.RDF_SKIP_FRAMES}）')
    parser.add_argument('--cutoff', type=float, default=None,
                        help=f'截断半径 Å（默认 config.RDF_CUTOFF = {config.RDF_CUTOFF}）')
    parser.add_argument('--nbins', type=int, default=None,
                        help=f'直方图分 bin 数（默认 config.RDF_NBINS = {config.RDF_NBINS}）')
    args = parser.parse_args()

    skip   = args.skip   if args.skip   is not None else config.RDF_SKIP_FRAMES
    cutoff = args.cutoff if args.cutoff is not None else config.RDF_CUTOFF
    nbins  = args.nbins  if args.nbins  is not None else config.RDF_NBINS
    pairs  = config.RDF_PAIRS

    if not os.path.isfile(args.traj_file):
        print(f"错误：找不到轨迹文件 '{args.traj_file}'")
        sys.exit(1)

    output_dir = create_output_dir('rdf')
    os.chdir(output_dir)

    results = compute_rdf(args.traj_file, skip, cutoff, nbins, pairs)

    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    # 保存 CSV + 绘图
    colors = ['blue', 'red', 'green']
    fig, ax = plt.subplots(figsize=(10, 6))

    for (pair_key, (distances, rdf)), color in zip(results.items(), colors):
        csv_name = f'rdf_{pair_key}.csv'
        np.savetxt(csv_name, np.column_stack([distances, rdf]),
                   header='r(Angstrom),g(r)', delimiter=',', comments='')
        print(f"已保存：{csv_name}")
        ax.plot(distances, rdf, color=color, linewidth=1.5, label=f'g(r) {pair_key[0]}-{pair_key[1]}')

    ax.set_xlabel('r (Å)', fontsize=13)
    ax.set_ylabel('g(r)', fontsize=13)
    ax.set_title('Radial Distribution Functions', fontsize=14, fontweight='bold')
    ax.axhline(1.0, color='gray', linestyle='--', linewidth=0.8, alpha=0.7)
    ax.legend(fontsize=11)
    ax.grid(True, linestyle='--', alpha=0.4)
    ax.set_xlim(0, cutoff)
    plt.tight_layout()
    plt.savefig('rdf.png', dpi=config.ANALYZE_DPI)
    plt.close()
    print("已保存：rdf.png")
    print(f"\n所有文件已保存至：{output_dir}")


if __name__ == '__main__':
    main()
