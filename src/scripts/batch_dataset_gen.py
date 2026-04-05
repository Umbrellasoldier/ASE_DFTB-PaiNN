#!/usr/bin/env python3
"""
批量 DFTB3+D3 单点计算 —— 生成 delta-MLFF 训练数据

对一批分子结构执行纯 DFTB3+D3 单点计算（无 PaiNN），
输出 SchNetPack 兼容的 ASE .db 和/或 extended XYZ 文件。

三种输入模式：
  1) --input-dir DIR [--pattern "gen_*.xyz"]   逐文件读取 XYZ
  2) --input-traj FILE                         读取 ASE 轨迹
  3) --input-pkl  FILE                         读取 PyG samples_all.pkl

用法（从仓库根目录或任意位置运行）：
    python src/scripts/batch_dataset_gen.py --input-dir xyz_output_0331/
    python src/scripts/batch_dataset_gen.py --input-dir xyz_output_0331/ --jobs 6
    python src/scripts/batch_dataset_gen.py --input-pkl structure/samples_all.pkl
    python src/scripts/batch_dataset_gen.py --input-traj trajectory.traj --start 0 --end 100
    python src/scripts/batch_dataset_gen.py --resume-batch output/20260406/20260406_120000_dataset
    python src/scripts/batch_dataset_gen.py --input-dir xyz/ --format db+extxyz
    python src/scripts/batch_dataset_gen.py --input-dir xyz/ --retry-errors

注意：DFTB+ 必须从 src/ 目录运行（临时文件写入 cwd）。脚本已内置处理。
"""

import argparse
import csv
import glob
import json
import os
import pickle
import re
import shutil
import sys
import tempfile
import time
import traceback
from datetime import datetime

import numpy as np

try:
    from tqdm import tqdm as _tqdm
    HAS_TQDM = True
except ImportError:
    HAS_TQDM = False

try:
    from joblib import Parallel, delayed
    HAS_JOBLIB = True
except ImportError:
    HAS_JOBLIB = False

# ── 路径设置 ─────────────────────────────────────────────────────────────────
_script_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_script_dir)
_repo_root = os.path.dirname(_src_dir)
sys.path.insert(0, _src_dir)

import config
from simulation.calculators import (
    create_output_dir,
    setup_environment,
    working_directory,
)


# =============================================================================
# 辅助函数
# =============================================================================

def _natural_key(path):
    """按文件名中的数字自然排序（gen_0 < gen_2 < gen_10）。"""
    name = os.path.basename(path)
    parts = re.split(r'(\d+)', name)
    return [int(p) if p.isdigit() else p for p in parts]


def _structure_id_from_path(path):
    """从文件路径提取 structure_id（不含扩展名）。"""
    return os.path.splitext(os.path.basename(path))[0]


# =============================================================================
# 输入加载
# =============================================================================

def load_structures_from_xyz_dir(input_dir, pattern="gen_*.xyz",
                                 start=None, end=None):
    """
    从目录中读取 XYZ 文件，返回 [(structure_id, Atoms), ...]。

    按自然排序后可选切片 [start:end]。
    """
    from ase.io import read as ase_read

    search = os.path.join(input_dir, pattern)
    paths = sorted(glob.glob(search), key=_natural_key)
    if not paths:
        raise FileNotFoundError(f"未找到匹配 '{search}' 的文件")

    paths = paths[start:end]
    structures = []
    for p in paths:
        sid = _structure_id_from_path(p)
        atoms = ase_read(p)
        structures.append((sid, atoms))
    return structures


def load_structures_from_traj(traj_path, start=None, end=None):
    """
    从 ASE 轨迹文件读取帧，返回 [(structure_id, Atoms), ...]。

    structure_id = "frame_NNNNNN"。
    """
    from ase.io import read as ase_read

    frames = ase_read(traj_path, index=':')
    frames = frames[start:end]
    structures = []
    for i, atoms in enumerate(frames):
        sid = f"frame_{i:06d}"
        structures.append((sid, atoms))
    return structures


def load_structures_from_pkl(pkl_path, start=None, end=None,
                             max_conformers=1):
    """
    从 PyG samples_all.pkl 读取结构，返回 [(structure_id, Atoms), ...]。

    每个 sample 只取前 max_conformers 个构象（默认 1）。
    structure_id = "gen_XXXX" (来自 idx 字段) 或 "gen_XXXX_confN"。
    """
    from ase import Atoms

    with open(pkl_path, 'rb') as f:
        data = pickle.load(f)

    samples = data[start:end]
    structures = []

    for i, sample in enumerate(samples):
        d = sample.__dict__ if hasattr(sample, '__dict__') else sample
        idx = d.get('idx', i)

        # 获取原子序数和坐标
        z = np.array(d['z']) if 'z' in d else np.array(d.get('atomic_numbers', []))
        pos_all = np.array(d['pos'])  # 可能是 (n_conf, n_atoms, 3) 或 (n_atoms, 3)

        if pos_all.ndim == 2:
            # 单构象
            atoms = Atoms(numbers=z, positions=pos_all)
            sid = f"gen_{idx:04d}"
            structures.append((sid, atoms))
        elif pos_all.ndim == 3:
            # 多构象
            n_conf = min(pos_all.shape[0], max_conformers) if max_conformers else pos_all.shape[0]
            for ci in range(n_conf):
                atoms = Atoms(numbers=z, positions=pos_all[ci])
                if n_conf == 1:
                    sid = f"gen_{idx:04d}"
                else:
                    sid = f"gen_{idx:04d}_conf{ci}"
                structures.append((sid, atoms))
        else:
            raise ValueError(f"Sample {i} (idx={idx}): unexpected pos shape {pos_all.shape}")

    return structures


# =============================================================================
# 核心计算
# =============================================================================

def compute_single_point(structure_id, atoms, work_dir, mixer=None):
    """
    对单个结构执行 DFTB3+D3 单点计算。

    在 work_dir 下创建临时子目录，计算完成后删除。
    返回结果字典（纯 Python 数据，可序列化）。

    参数：
        structure_id : 结构标识
        atoms        : ASE Atoms 对象
        work_dir     : 工作根目录（临时文件放在此目录下）
        mixer        : SCC mixer 设置（None=Broyden, 'Anderson {...}'）

    返回：
        dict: {
            'structure_id': str,
            'status': 'success' | 'error',
            'energy_eV': float | None,
            'forces_eV_per_A': ndarray | None,   # (n_atoms, 3)
            'natoms': int,
            'symbols': str,                        # 化学式
            'error': str | None,
            'elapsed_s': float,
        }
    """
    t0 = time.time()
    tmp_dir = os.path.join(work_dir, f"tmp_{structure_id}")
    os.makedirs(tmp_dir, exist_ok=True)

    result = {
        'structure_id': structure_id,
        'status': 'error',
        'energy_eV': None,
        'forces_eV_per_A': None,
        'natoms': len(atoms),
        'symbols': atoms.get_chemical_formula(),
        'error': None,
        'elapsed_s': 0.0,
    }

    try:
        # 确保环境变量（joblib loky 子进程可能丢失）
        os.environ['OMP_NUM_THREADS'] = str(config.OMP_NUM_THREADS)
        os.environ['ASE_DFTB_COMMAND'] = f'{config.DFTB_EXECUTABLE} > PREFIX.out'
        os.environ['DFTB_PREFIX'] = config.DFTB_PARAMETER_SET_DIR + '/'

        # 临时覆盖 DFTB_MIXER 配置
        original_mixer = config.DFTB_MIXER
        if mixer is not None:
            config.DFTB_MIXER = mixer
        else:
            config.DFTB_MIXER = None

        try:
            # 使用 working_directory 切换到临时目录
            # DFTB+ 的所有临时文件将写入此目录
            with working_directory(tmp_dir):
                from simulation.calculators import create_dftb_calculator
                symbols = list(atoms.get_chemical_symbols())
                calc = create_dftb_calculator(
                    scc_tolerance=config.SCC_TOLERANCE_NORMAL,
                    label='dftb',
                    symbols=symbols,
                )

                atoms_calc = atoms.copy()
                atoms_calc.calc = calc

                energy = atoms_calc.get_potential_energy()  # eV
                forces = atoms_calc.get_forces()            # eV/Ang, (N, 3)

            result['energy_eV'] = float(energy)
            result['forces_eV_per_A'] = forces.copy()
            result['status'] = 'success'
        finally:
            config.DFTB_MIXER = original_mixer

    except Exception as e:
        result['error'] = f"{type(e).__name__}: {e}"

    finally:
        # 清理临时目录
        try:
            shutil.rmtree(tmp_dir, ignore_errors=True)
        except Exception:
            pass
        result['elapsed_s'] = time.time() - t0

    return result


def _worker_wrapper(args):
    """joblib 工作函数包装器。"""
    sid, atoms, work_dir, mixer = args
    return compute_single_point(sid, atoms, work_dir, mixer=mixer)


# =============================================================================
# 输出写入
# =============================================================================

def create_database(db_path, property_unit_dict=None, atomrefs=None):
    """
    创建 SchNetPack 兼容的 ASE .db 文件。

    设置 metadata 中的 _property_unit_dict 和 _distance_unit，
    使 spk.data.ASEAtomsData 可直接加载。
    """
    from ase.db import connect

    if property_unit_dict is None:
        property_unit_dict = {
            'energy_low': 'eV',
            'forces_low': 'eV/Ang',
        }
    if atomrefs is None:
        atomrefs = {}

    if os.path.exists(db_path):
        os.remove(db_path)

    conn = connect(db_path)
    conn.metadata = {
        '_property_unit_dict': property_unit_dict,
        '_distance_unit': 'Ang',
        'atomrefs': atomrefs,
    }
    return db_path


def write_result_to_db(db_path, result, atoms):
    """将单个计算结果写入 ASE .db。"""
    from ase.db import connect

    if result['status'] != 'success':
        return

    energy = np.array([result['energy_eV']])        # (1,) — list-wrapped scalar
    forces = result['forces_eV_per_A']               # (N, 3)

    data = {
        'energy_low': energy,
        'forces_low': forces,
    }

    with connect(db_path) as conn:
        conn.write(atoms, data=data)


def write_result_to_extxyz(extxyz_path, result, atoms):
    """将单个计算结果追加写入 extended XYZ。"""
    from ase.io import write as ase_write

    if result['status'] != 'success':
        return

    atoms_out = atoms.copy()
    atoms_out.info['energy_low_eV'] = result['energy_eV']
    atoms_out.info['structure_id'] = result['structure_id']
    atoms_out.arrays['forces_low_eV_per_A'] = result['forces_eV_per_A']

    ase_write(extxyz_path, atoms_out, format='extxyz', append=True)


# =============================================================================
# 批次状态管理
# =============================================================================

def _save_batch_status(path, status):
    """保存批次状态到 JSON。"""
    status['updated_at'] = datetime.now().isoformat()
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(status, f, indent=2, ensure_ascii=False)


def _load_batch_status(path):
    """加载批次状态。"""
    with open(path, 'r', encoding='utf-8') as f:
        return json.load(f)


def _write_summary_csv(csv_path, results):
    """将所有结果写入汇总 CSV。"""
    fieldnames = [
        'structure_id', 'status', 'natoms', 'symbols',
        'energy_eV', 'elapsed_s', 'error',
    ]
    with open(csv_path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in results:
            row = {k: r.get(k) for k in fieldnames}
            # forces 不写入 CSV
            writer.writerow(row)


# =============================================================================
# 参数解析
# =============================================================================

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description='批量 DFTB3+D3 单点计算，生成 delta-MLFF 训练数据',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )

    # 输入源（互斥）
    input_group = parser.add_mutually_exclusive_group()
    input_group.add_argument(
        '--input-dir', type=str, default=None,
        help='输入 XYZ 文件目录',
    )
    input_group.add_argument(
        '--input-traj', type=str, default=None,
        help='输入 ASE 轨迹文件',
    )
    input_group.add_argument(
        '--input-pkl', type=str, default=None,
        help='输入 PyG PKL 文件（如 samples_all.pkl）',
    )
    input_group.add_argument(
        '--resume-batch', type=str, default=None,
        help='从已有批次目录续跑',
    )

    # 范围与过滤
    parser.add_argument('--pattern', type=str, default='gen_*.xyz',
                        help='XYZ 文件匹配模式（默认 gen_*.xyz）')
    parser.add_argument('--start', type=int, default=None,
                        help='起始索引（0-based）')
    parser.add_argument('--end', type=int, default=None,
                        help='结束索引（不含）')
    parser.add_argument('--max-conformers', type=int, default=1,
                        help='PKL 模式：每个样本最多取几个构象（默认 1）')

    # 输出格式
    parser.add_argument('--format', type=str, default='db',
                        choices=['db', 'extxyz', 'db+extxyz'],
                        help='输出格式（默认 db）')
    parser.add_argument('--output-dir', type=str, default=None,
                        help='指定输出目录（默认自动创建）')

    # 并行
    parser.add_argument('--jobs', type=int, default=None,
                        help=f'并行 worker 数（默认 ncpu/OMP_NUM_THREADS = '
                             f'{os.cpu_count() // config.OMP_NUM_THREADS}）')

    # SCC 控制
    parser.add_argument('--mixer', type=str, default=None,
                        choices=['broyden', 'anderson'],
                        help='SCC mixer（默认 Broyden）')
    parser.add_argument('--retry-errors', action='store_true',
                        help='续跑时重试之前失败的结构')

    return parser.parse_args(argv)


# =============================================================================
# 主流程
# =============================================================================

def main(argv=None):
    args = parse_args(argv)

    # ── 解析路径（在 chdir 前转为绝对路径） ──
    if args.input_dir:
        args.input_dir = os.path.abspath(args.input_dir)
    if args.input_traj:
        args.input_traj = os.path.abspath(args.input_traj)
    if args.input_pkl:
        args.input_pkl = os.path.abspath(args.input_pkl)
    if args.resume_batch:
        args.resume_batch = os.path.abspath(args.resume_batch)
    if args.output_dir:
        args.output_dir = os.path.abspath(args.output_dir)

    # ── 初始化环境 ──
    os.chdir(_src_dir)
    setup_environment(echo=True)

    # ── 确定输出目录 ──
    if args.resume_batch:
        batch_dir = os.path.abspath(args.resume_batch)
        if not os.path.isdir(batch_dir):
            raise FileNotFoundError(f"批次目录不存在：{batch_dir}")
        print(f"续跑批次：{batch_dir}")
    elif args.output_dir:
        batch_dir = os.path.abspath(args.output_dir)
        os.makedirs(batch_dir, exist_ok=True)
    else:
        batch_dir = create_output_dir('dataset', echo=True)

    # ── 批次状态 ──
    status_path = os.path.join(batch_dir, 'batch_status.json')
    csv_path = os.path.join(batch_dir, 'batch_summary.csv')

    # 已完成的 structure_id 集合（用于续跑和去重）
    completed_ids = set()
    error_ids = set()
    if args.resume_batch and os.path.exists(status_path):
        prev_status = _load_batch_status(status_path)
        completed_ids = set(prev_status.get('completed', []))
        error_ids = set(prev_status.get('errors', []))
        print(f"已完成 {len(completed_ids)} 个，失败 {len(error_ids)} 个")

    # ── 加载结构 ──
    if args.resume_batch:
        # 从 batch_status.json 中读取原始输入源
        prev_status = _load_batch_status(status_path)
        src = prev_status.get('input_source', {})
        src_type = src.get('type')
        if src_type == 'xyz_dir':
            structures = load_structures_from_xyz_dir(
                src['path'], src.get('pattern', 'gen_*.xyz'),
                start=src.get('start'), end=src.get('end'))
        elif src_type == 'traj':
            structures = load_structures_from_traj(
                src['path'], start=src.get('start'), end=src.get('end'))
        elif src_type == 'pkl':
            structures = load_structures_from_pkl(
                src['path'], start=src.get('start'), end=src.get('end'),
                max_conformers=src.get('max_conformers', 1))
        else:
            raise ValueError(f"未知输入类型: {src_type}")
        output_format = prev_status.get('format', 'db')
    elif args.input_dir:
        structures = load_structures_from_xyz_dir(
            args.input_dir, args.pattern, start=args.start, end=args.end)
        output_format = args.format
    elif args.input_traj:
        structures = load_structures_from_traj(
            args.input_traj, start=args.start, end=args.end)
        output_format = args.format
    elif args.input_pkl:
        structures = load_structures_from_pkl(
            args.input_pkl, start=args.start, end=args.end,
            max_conformers=args.max_conformers)
        output_format = args.format
    else:
        print("错误：请指定输入源（--input-dir, --input-traj, --input-pkl, 或 --resume-batch）")
        sys.exit(1)

    # ── 过滤已完成/失败 ──
    if completed_ids:
        if args.retry_errors:
            # 只跳过成功的，重试失败的
            structures = [(sid, a) for sid, a in structures if sid not in completed_ids]
            print(f"重试失败项：跳过 {len(completed_ids)} 个已成功，重试 {len(error_ids)} 个失败")
        else:
            # 跳过成功和失败的
            skip_ids = completed_ids | error_ids
            structures = [(sid, a) for sid, a in structures if sid not in skip_ids]

    total = len(structures)
    if total == 0:
        print("无需计算的结构（全部已完成或无匹配）")
        return

    print(f"待计算结构数：{total}")

    # ── 确定并行度 ──
    omp = config.OMP_NUM_THREADS
    n_jobs = args.jobs or max(1, os.cpu_count() // omp)
    if not HAS_JOBLIB:
        n_jobs = 1
        print("警告：未安装 joblib，使用串行模式")
    print(f"并行 workers：{n_jobs}（OMP_NUM_THREADS={omp}）")

    # ── 确定 mixer ──
    mixer = None
    if args.mixer == 'anderson':
        mixer = 'Anderson { History = 20 }'

    # ── 创建输出文件 ──
    db_path = os.path.join(batch_dir, 'dataset.db') if 'db' in output_format else None
    extxyz_path = os.path.join(batch_dir, 'dataset.extxyz') if 'extxyz' in output_format else None

    if db_path and not os.path.exists(db_path):
        create_database(db_path)
        print(f"创建数据库：{db_path}")
    if extxyz_path and not os.path.exists(extxyz_path):
        # 创建空文件
        open(extxyz_path, 'w').close()
        print(f"创建 extxyz：{extxyz_path}")

    # ── 保存初始批次状态 ──
    input_source = {}
    if args.input_dir:
        input_source = {'type': 'xyz_dir', 'path': args.input_dir,
                        'pattern': args.pattern, 'start': args.start, 'end': args.end}
    elif args.input_traj:
        input_source = {'type': 'traj', 'path': args.input_traj,
                        'start': args.start, 'end': args.end}
    elif args.input_pkl:
        input_source = {'type': 'pkl', 'path': args.input_pkl,
                        'start': args.start, 'end': args.end,
                        'max_conformers': args.max_conformers}

    batch_status = {
        'started_at': datetime.now().isoformat(),
        'input_source': input_source if not args.resume_batch else _load_batch_status(status_path).get('input_source', {}),
        'format': output_format,
        'total': total,
        'n_jobs': n_jobs,
        'mixer': args.mixer,
        'completed': list(completed_ids),
        'errors': list(error_ids),
        'all_results': [],
    }
    _save_batch_status(status_path, batch_status)

    # ── 工作目录（DFTB+ 临时文件） ──
    work_dir = os.path.join(batch_dir, '_work')
    os.makedirs(work_dir, exist_ok=True)

    # ── 构建任务列表 ──
    tasks = [(sid, atoms, work_dir, mixer) for sid, atoms in structures]

    # ── 执行计算 ──
    all_results = []
    n_success = len(completed_ids)
    n_error = len(error_ids)
    t_start = time.time()

    # 将 atoms 列表保留引用（worker 返回结果后需要 atoms 写 db）
    atoms_map = {sid: atoms for sid, atoms in structures}

    if n_jobs == 1:
        # 串行模式
        iterator = tasks
        if HAS_TQDM:
            iterator = _tqdm(iterator, desc='单点计算', unit='mol',
                             total=total, ncols=100)
        for task in iterator:
            result = _worker_wrapper(task)
            all_results.append(result)

            sid = result['structure_id']
            if result['status'] == 'success':
                n_success += 1
                completed_ids.add(sid)
                if db_path:
                    write_result_to_db(db_path, result, atoms_map[sid])
                if extxyz_path:
                    write_result_to_extxyz(extxyz_path, result, atoms_map[sid])
            else:
                n_error += 1
                error_ids.add(sid)

            if HAS_TQDM:
                iterator.set_postfix(ok=n_success, err=n_error)

            # 每 50 个更新状态
            if len(all_results) % 50 == 0:
                batch_status['completed'] = list(completed_ids)
                batch_status['errors'] = list(error_ids)
                _save_batch_status(status_path, batch_status)
    else:
        # 并行模式（joblib）
        print(f"启动并行计算（{n_jobs} workers × OMP={omp} = {n_jobs * omp} 线程）...")

        # 分批处理以实现增量写入和进度更新
        chunk_size = max(n_jobs * 2, 20)
        for chunk_start in range(0, total, chunk_size):
            chunk = tasks[chunk_start:chunk_start + chunk_size]
            chunk_results = Parallel(n_jobs=n_jobs, backend='loky')(
                delayed(_worker_wrapper)(t) for t in chunk
            )

            # 主进程写入结果
            for result in chunk_results:
                all_results.append(result)
                sid = result['structure_id']
                if result['status'] == 'success':
                    n_success += 1
                    completed_ids.add(sid)
                    if db_path:
                        write_result_to_db(db_path, result, atoms_map[sid])
                    if extxyz_path:
                        write_result_to_extxyz(extxyz_path, result, atoms_map[sid])
                else:
                    n_error += 1
                    error_ids.add(sid)

            # 更新状态
            batch_status['completed'] = list(completed_ids)
            batch_status['errors'] = list(error_ids)
            _save_batch_status(status_path, batch_status)

            elapsed = time.time() - t_start
            done = len(all_results)
            rate = done / elapsed if elapsed > 0 else 0
            eta = (total - done) / rate if rate > 0 else 0
            print(f"  进度：{done}/{total} ({done/total*100:.1f}%) | "
                  f"成功={n_success} 失败={n_error} | "
                  f"速率={rate:.1f}/s | ETA={eta:.0f}s")

    # ── 写入最终状态和汇总 ──
    elapsed_total = time.time() - t_start
    batch_status['completed'] = list(completed_ids)
    batch_status['errors'] = list(error_ids)
    batch_status['finished_at'] = datetime.now().isoformat()
    batch_status['elapsed_s'] = elapsed_total
    batch_status['n_success'] = n_success
    batch_status['n_error'] = n_error
    _save_batch_status(status_path, batch_status)

    # 写入 CSV
    _write_summary_csv(csv_path, all_results)

    # 清理工作目录
    try:
        shutil.rmtree(work_dir, ignore_errors=True)
    except Exception:
        pass

    # ── 打印汇总 ──
    print()
    print("=" * 60)
    print("批量单点计算完成")
    print(f"  输出目录：{batch_dir}")
    print(f"  总计：{total} 个结构")
    print(f"  成功：{n_success}（{n_success / (n_success + n_error) * 100:.1f}%）")
    print(f"  失败：{n_error}")
    print(f"  耗时：{elapsed_total:.1f}s（{elapsed_total / 60:.1f}min）")
    if n_success > 0:
        print(f"  平均：{elapsed_total / max(len(all_results), 1):.2f}s/结构")
    if db_path:
        from ase.db import connect
        try:
            n_rows = connect(db_path).count()
            print(f"  数据库：{db_path}（{n_rows} 行）")
        except Exception:
            print(f"  数据库：{db_path}")
    if extxyz_path:
        print(f"  ExtXYZ：{extxyz_path}")
    print(f"  汇总CSV：{csv_path}")
    print("=" * 60)


if __name__ == '__main__':
    main()
