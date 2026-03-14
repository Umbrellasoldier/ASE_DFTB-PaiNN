"""
convert.py —— 轨迹格式转换工具

用法：
    python analysis/convert.py <traj_file> --format xyz --output movie.xyz
    python analysis/convert.py <traj_file> --format lammps-dump-text --output dump.lammpstrj
    python analysis/convert.py <traj_file> --format extxyz --output traj.extxyz
    python analysis/convert.py <traj_file> --format proteindatabank --output traj.pdb

支持的输出格式（ASE 内置）：
    xyz, extxyz, lammps-dump-text, proteindatabank (PDB), cif, vasp (POSCAR)
"""

import argparse
import os
import sys

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)
import config


SUPPORTED_FORMATS = {
    'xyz':              '.xyz',
    'extxyz':           '.extxyz',
    'lammps-dump-text': '.lammpstrj',
    'proteindatabank':  '.pdb',
    'cif':              '.cif',
    'vasp':             'POSCAR',
}


def main():
    parser = argparse.ArgumentParser(
        description='轨迹格式转换工具（基于 ASE）',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=f"""
支持的输出格式：
  {', '.join(SUPPORTED_FORMATS.keys())}

示例：
  python analysis/convert.py nvt_md.traj --format lammps-dump-text --output traj.lammpstrj
  python analysis/convert.py nvt_md.traj --format xyz --output movie.xyz --skip 100
        """
    )
    parser.add_argument('traj_file', help='输入轨迹文件路径（ASE .traj 格式）')
    parser.add_argument('--format', required=True, dest='output_format',
                        help=f'输出格式（见上方支持列表）')
    parser.add_argument('--output', default=None,
                        help='输出文件路径（默认与输入同名，扩展名改变）')
    parser.add_argument('--skip', type=int, default=0,
                        help='跳过前 N 帧（默认 0）')
    args = parser.parse_args()

    if not os.path.isfile(args.traj_file):
        print(f"错误：找不到轨迹文件 '{args.traj_file}'")
        sys.exit(1)

    fmt = args.output_format
    if fmt not in SUPPORTED_FORMATS:
        print(f"错误：不支持的格式 '{fmt}'")
        print(f"支持的格式：{', '.join(SUPPORTED_FORMATS.keys())}")
        sys.exit(1)

    # 确定输出文件名
    if args.output:
        output_file = args.output
    else:
        base = os.path.splitext(os.path.basename(args.traj_file))[0]
        ext = SUPPORTED_FORMATS[fmt]
        output_file = f"{base}_{fmt.replace('-', '_')}{ext}"

    from ase.io import read, write

    print(f"读取轨迹：{args.traj_file}（跳过前 {args.skip} 帧）")
    atoms_list = read(args.traj_file, index=f'{args.skip}:')
    n_frames = len(atoms_list)
    print(f"已加载 {n_frames} 帧")

    print(f"写出格式：{fmt} → {output_file}")
    write(output_file, atoms_list, format=fmt)

    file_size = os.path.getsize(output_file) / 1024
    print(f"完成！输出文件：{output_file}（{file_size:.1f} KB）")


if __name__ == '__main__':
    main()
