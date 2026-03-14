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


def compute_rdf(traj_file, skip, cutoff, nbins, pairs):
    """使用 ASE Analysis 计算各对 RDF。"""
    from ase.io import read
    from ase.geometry.analysis import Analysis
    import numpy as np

    print(f"读取轨迹：{traj_file}")
    atoms_list = read(traj_file, index=f'{skip}:')
    print(f"已加载 {len(atoms_list)} 帧（跳过前 {skip} 帧）")

    ana = Analysis(atoms_list)
    results = {}
    for elem1, elem2 in pairs:
        print(f"  计算 {elem1}-{elem2} RDF...")
        rdf, distances = ana.get_rdf(cutoff, nbins, elements=(elem1, elem2), return_dists=True)
        results[f"{elem1}{elem2}"] = (distances, rdf)
    return results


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
