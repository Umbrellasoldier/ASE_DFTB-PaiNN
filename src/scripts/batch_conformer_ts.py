#!/usr/bin/env python3
"""
批量构象TS+频率计算脚本（早停策略 + 自动并行 + 断点续跑）

对 samples_all.pkl 中每个样本的所有构象依次进行 TS+频率计算。
一旦找到一个成功的一阶鞍点（TS 收敛且恰好 1 个虚频），
立即停止该样本剩余构象的计算。

支持样本级并行处理，自动检测 CPU 核心数并设置合理的并行数。
支持断点续跑（--resume-batch），扫描已有结果后跳过已完成样本。

用法：
    python src/scripts/batch_conformer_ts.py                      # 自动并行
    python src/scripts/batch_conformer_ts.py --jobs 8              # 指定 8 个 worker
    python src/scripts/batch_conformer_ts.py --jobs 1              # 串行模式
    python src/scripts/batch_conformer_ts.py --samples 0-10        # 只处理前 10 个样本
    python src/scripts/batch_conformer_ts.py --max-conformers 5    # 每个样本最多测试 5 个构象
    python src/scripts/batch_conformer_ts.py --pkl-file structure/samples_all.pkl

    # 断点续跑（从已有批次目录恢复，跳过已完成样本，从断点构象继续）
    python src/scripts/batch_conformer_ts.py --resume-batch output/YYYYMMDD/YYYYMMDD_HHMMSS_conformer_batch

注意：必须从仓库根目录运行。脚本自动切换到 src/ 目录以满足 DFTB+ 要求。
"""

import argparse
import csv
import json
import multiprocessing
import os
import pickle
import re
import sys
import tempfile
import time
from datetime import datetime

try:
    from tqdm import tqdm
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
from simulation.calculators import create_output_dir, setup_environment
import simulation.run_workflow as wf_module


# ── 辅助函数 ──────────────────────────────────────────────────────────────────

def write_conformer_xyz(positions, atomic_numbers, xyz_file, comment=""):
    """
    将构象保存为 XYZ 文件。

    Args:
        positions: (n_atoms, 3) numpy array，原子坐标（单位：Å）
        atomic_numbers: (n_atoms,) numpy array，原子序数
        xyz_file: 输出 XYZ 文件路径
        comment: 第二行注释文本
    """
    from ase import Atoms
    from ase.io import write

    atoms = Atoms(numbers=atomic_numbers, positions=positions)
    write(xyz_file, atoms, comment=comment)


def _save_batch_status(path, status):
    """保存批次状态到 JSON 文件"""
    status['updated_at'] = datetime.now().isoformat()
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(status, f, indent=2, ensure_ascii=False)


def _write_summary_csv(batch_dir, results):
    """将结果写入汇总 CSV"""
    csv_path = os.path.join(batch_dir, 'batch_summary.csv')
    fieldnames = [
        'sample_idx', 'status', 'conformer_idx', 'n_conformers_tested',
        'ts_converged', 'ts_curvature', 'ts_steps',
        'freq_n_imaginary', 'freq_imaginary_cm1',
        'elapsed_seconds', 'workflow_dir', 'error',
    ]
    with open(csv_path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction='ignore')
        writer.writeheader()
        for r in results:
            writer.writerow({k: r.get(k, '') for k in fieldnames})
    return csv_path


def _scan_sample_status(sample_dir, total_conformers, max_conformers=None):
    """
    扫描单个样本目录，判断完成状态。

    Args:
        sample_dir: 样本目录路径（如 .../sample_0009/）
        total_conformers: 该样本的总构象数
        max_conformers: 每个样本最多测试的构象数（None = 全部）

    Returns:
        (status, max_conf_tried, result_dict_or_None)
        status: 'success' | 'failed_all' | 'incomplete' | 'not_started'
        max_conf_tried: 已尝试的最大构象编号（-1 表示未开始）
        result_dict_or_None: 成功时返回提取的结果 dict（与 _extract_success_result 格式一致）
    """
    if not os.path.isdir(sample_dir):
        return ('not_started', -1, None)

    # 扫描所有 *_confNN_workflow/ 子目录
    conf_pattern = re.compile(r'_conf(\d+)_workflow$')
    conf_indices = set()
    workflows = {}  # conf_idx -> list of workflow dirs (可能同一构象有多次尝试)

    for entry in os.listdir(sample_dir):
        m = conf_pattern.search(entry)
        if m:
            conf_idx = int(m.group(1))
            conf_indices.add(conf_idx)
            workflows.setdefault(conf_idx, []).append(
                os.path.join(sample_dir, entry)
            )

    if not conf_indices:
        return ('not_started', -1, None)

    # 检查是否有成功的（任意构象的任意尝试中 completed + n_imag==1）
    for conf_idx in sorted(conf_indices):
        for wf_dir in workflows[conf_idx]:
            status_file = os.path.join(wf_dir, 'workflow_status.json')
            if not os.path.isfile(status_file):
                continue
            try:
                with open(status_file, encoding='utf-8') as f:
                    wf = json.load(f)
                if wf.get('completed', False):
                    freq_result = wf.get('stages', {}).get('freq', {}).get('result') or {}
                    n_imag = freq_result.get('n_imaginary_modes', 0)
                    if n_imag == 1:
                        # 提取结果（与 _extract_success_result 兼容的格式）
                        ts_result = wf.get('stages', {}).get('ts', {}).get('result') or {}
                        # 读取虚频值
                        freq_dir = wf.get('stages', {}).get('freq', {}).get('directory', '')
                        imag_freqs = []
                        csv_file = os.path.join(freq_dir, 'frequencies.csv') if freq_dir else ''
                        if csv_file and os.path.isfile(csv_file):
                            try:
                                with open(csv_file) as fc:
                                    for row in csv.DictReader(fc):
                                        if row.get('is_imaginary') == '1':
                                            imag_freqs.append(float(row['frequency_cm1']))
                            except Exception:
                                pass

                        sample_idx = int(os.path.basename(sample_dir).replace('sample_', ''))
                        result = {
                            'sample_idx': sample_idx,
                            'status': 'success',
                            'conformer_idx': conf_idx,
                            'n_conformers_tested': conf_idx + 1,
                            'ts_converged': ts_result.get('converged', False),
                            'ts_curvature': round(ts_result.get('curvature', 0.0), 4) if ts_result.get('curvature') else '',
                            'ts_steps': ts_result.get('n_steps', 0),
                            'freq_n_imaginary': n_imag,
                            'freq_imaginary_cm1': ';'.join(f'{v:.1f}' for v in sorted(imag_freqs)),
                            'elapsed_seconds': '',
                            'workflow_dir': wf.get('workflow_dir', wf_dir),
                            'error': '',
                        }
                        return ('success', max(conf_indices), result)
            except (json.JSONDecodeError, OSError):
                continue

    # 无成功——判断是 failed_all 还是 incomplete
    max_conf_tried = max(conf_indices)
    n_conf_limit = min(max_conformers, total_conformers) if max_conformers else total_conformers

    if max_conf_tried >= n_conf_limit - 1:
        # 所有构象都已尝试
        sample_idx = int(os.path.basename(sample_dir).replace('sample_', ''))
        n_tested = len(conf_indices)
        result = {
            'sample_idx': sample_idx,
            'status': 'failed',
            'conformer_idx': None,
            'n_conformers_tested': n_tested,
            'elapsed_seconds': '',
            'workflow_dir': '',
            'error': f'No valid TS found in {n_tested} conformers',
        }
        return ('failed_all', max_conf_tried, result)
    else:
        return ('incomplete', max_conf_tried, None)


def _scan_existing_results(batch_dir, sample_indices, data, max_conformers=None):
    """
    扫描已有批次目录，收集已完成结果和待处理列表。

    Args:
        batch_dir: 批次根目录
        sample_indices: 样本索引范围
        data: pickle 加载的完整数据列表
        max_conformers: 每个样本最多测试的构象数

    Returns:
        completed_results: list[dict] — 已完成（success 或 failed_all）的结果
        pending: list[(sample_idx, start_conf_idx)] — 需要（继续）处理的样本及起始构象编号
    """
    completed_results = []
    pending = []

    for sample_idx in sample_indices:
        sample_dir = os.path.join(batch_dir, f'sample_{sample_idx:04d}')

        # 计算该样本的总构象数
        d = data[sample_idx].__dict__
        n_atoms = len(d['atom_type'])
        total_conformers = d['pos_gen'].shape[0] // n_atoms

        status, max_conf_tried, result = _scan_sample_status(
            sample_dir, total_conformers, max_conformers
        )

        if status == 'success':
            completed_results.append(result)
        elif status == 'failed_all':
            completed_results.append(result)
        elif status == 'incomplete':
            # 从下一个未尝试的构象开始
            pending.append((sample_idx, max_conf_tried + 1))
        else:  # not_started
            pending.append((sample_idx, 0))

    return completed_results, pending


def process_sample_worker(sample_idx, sample_data, batch_dir, max_conformers=None, verbose=True, start_conf_idx=0):
    """
    Worker 版本的 process_sample，在并行执行时使用。
    每个 worker 内部重新初始化 environment 以避免跨进程共享问题。
    并行模式下静默所有输出，避免干扰进度条。
    """
    # 必须切换到 src/ 目录（DFTB+ 要求）
    os.chdir(_src_dir)

    # 并行模式下静默所有输出
    if not verbose:
        import io
        sys.stdout = io.StringIO()
        sys.stderr = io.StringIO()

    try:
        environment = setup_environment(echo=False)
        return process_sample(sample_idx, sample_data, batch_dir, environment, max_conformers, verbose, start_conf_idx)
    finally:
        if not verbose:
            sys.stdout = sys.__stdout__
            sys.stderr = sys.__stderr__


def process_sample(sample_idx, sample_data, batch_dir, environment, max_conformers=None, verbose=True, start_conf_idx=0):
    """
    处理一个样本的所有构象（早停策略）。

    对该样本的构象依次运行 TS+freq 工作流，一旦找到一个成功的一阶鞍点
    （TS 收敛 + 恰好 1 个虚频），立即停止并返回结果。

    Args:
        sample_idx: 样本索引（0-based）
        sample_data: PyTorch Geometric Data 对象（包含 pos_gen, atom_type 等）
        batch_dir: 批次输出目录
        environment: 计算环境配置（来自 setup_environment()）
        max_conformers: 最多测试的构象数（None = 全部）
        verbose: 是否打印详细日志
        start_conf_idx: 起始构象编号（用于断点续跑，默认 0）

    Returns:
        dict: 包含 sample_idx, status, conformer_idx, n_conformers_tested 等字段
    """
    d = sample_data.__dict__
    n_atoms = len(d['atom_type'])
    total_conformers = d['pos_gen'].shape[0] // n_atoms
    n_conf = min(max_conformers, total_conformers) if max_conformers else total_conformers

    atomic_numbers = d['atom_type'].numpy()

    # 为当前样本创建独立目录
    sample_dir = os.path.join(batch_dir, f'sample_{sample_idx:04d}')
    os.makedirs(sample_dir, exist_ok=True)

    sample_t0 = time.time()
    last_wf_dir = ''

    for conf_idx in range(start_conf_idx, n_conf):
        # 提取第 conf_idx 个构象的坐标
        start = conf_idx * n_atoms
        end = start + n_atoms
        positions = d['pos_gen'][start:end].numpy()

        # 保存为临时 XYZ 文件
        tmp_xyz = tempfile.NamedTemporaryFile(
            mode='w', suffix='.xyz', delete=False,
            prefix=f'sample{sample_idx:04d}_conf{conf_idx:02d}_',
            dir=tempfile.gettempdir()
        )
        name = f"conf{conf_idx:02d}"
        write_conformer_xyz(positions, atomic_numbers, tmp_xyz.name, comment=f"sample{sample_idx:04d}_{name}")
        tmp_xyz.close()

        if verbose:
            print(f"  [{sample_idx:04d}] 构象 {conf_idx}/{n_conf} 开始...")

        # 运行 TS+freq 工作流
        config.WORKFLOW_STAGES = ['ts', 'freq']
        config.TS_INPUT_STRUCTURE = os.path.abspath(tmp_xyz.name)

        # 设置输出目录名（在样本目录下，以 conf 编号命名）
        _orig_create = wf_module.create_output_dir
        def _patched_create(task_name, base_dir=None, dir_name=None, echo=True):
            if dir_name is None:
                ts = datetime.now().strftime('%Y%m%d_%H%M%S')
                dir_name = f"{ts}_{name}_{task_name}"
            return _orig_create(task_name, base_dir=sample_dir, dir_name=dir_name, echo=echo)

        wf_module.create_output_dir = _patched_create

        try:
            wf_status = wf_module.run_workflow(resume=False, environment=environment)
            wf_dir = wf_status.get('workflow_dir', '')
            last_wf_dir = wf_dir

            # 检查是否成功找到一阶鞍点
            if wf_status.get('completed', False):
                freq_result = wf_status.get('stages', {}).get('freq', {}).get('result') or {}
                n_imag = freq_result.get('n_imaginary_modes', 0)

                if n_imag == 1:
                    # 成功！提取详细结果并返回
                    elapsed = time.time() - sample_t0
                    result = _extract_success_result(
                        sample_idx, conf_idx, n_conf, wf_status, elapsed, verbose
                    )
                    # 安全删除临时文件（可能已被 workflow 移动）
                    try:
                        os.unlink(tmp_xyz.name)
                    except FileNotFoundError:
                        pass
                    wf_module.create_output_dir = _orig_create
                    return result

            if verbose:
                status_msg = f"completed (n_imag={freq_result.get('n_imaginary_modes', '?')})" if wf_status.get('completed') else "failed"
                print(f"  [{sample_idx:04d}] 构象 {conf_idx}: {status_msg}")

        except Exception as e:
            if verbose:
                print(f"  [{sample_idx:04d}] 构象 {conf_idx}: 错误 - {str(e)}")

        finally:
            wf_module.create_output_dir = _orig_create
            # 安全删除临时文件（可能已被 workflow 移动）
            try:
                os.unlink(tmp_xyz.name)
            except FileNotFoundError:
                pass

    # 所有构象都失败
    elapsed = time.time() - sample_t0
    return {
        'sample_idx': sample_idx,
        'status': 'failed',
        'conformer_idx': None,
        'n_conformers_tested': n_conf,
        'elapsed_seconds': round(elapsed, 1),
        'workflow_dir': last_wf_dir,
        'error': f'No valid TS found in {n_conf} conformers',
    }


def _extract_success_result(sample_idx, conf_idx, n_conf, wf_status, elapsed, verbose):
    """提取成功结果的详细字段"""
    stages = wf_status.get('stages', {})

    # TS 结果
    ts_result = stages.get('ts', {}).get('result') or {}
    ts_converged = ts_result.get('converged', False)
    ts_curvature = ts_result.get('curvature', 0.0)
    ts_steps = ts_result.get('n_steps', 0)

    # 频率结果
    freq_result = stages.get('freq', {}).get('result') or {}
    freq_n_imag = freq_result.get('n_imaginary_modes', 0)

    # 读取虚频详细值（从 frequencies.csv）
    freq_dir = stages.get('freq', {}).get('directory', '')
    imag_freqs = []
    if freq_dir and os.path.isdir(freq_dir):
        csv_file = os.path.join(freq_dir, 'frequencies.csv')
        if os.path.isfile(csv_file):
            try:
                with open(csv_file) as fc:
                    for row in csv.DictReader(fc):
                        if row.get('is_imaginary') == '1':
                            imag_freqs.append(float(row['frequency_cm1']))
            except Exception:
                pass

    if verbose:
        print(f"  [{sample_idx:04d}] ✓ 成功找到一阶 TS (构象 {conf_idx}, 虚频 {imag_freqs[0]:.1f} cm⁻¹)")

    return {
        'sample_idx': sample_idx,
        'status': 'success',
        'conformer_idx': conf_idx,
        'n_conformers_tested': conf_idx + 1,
        'ts_converged': ts_converged,
        'ts_curvature': round(ts_curvature, 4) if ts_curvature else '',
        'ts_steps': ts_steps,
        'freq_n_imaginary': freq_n_imag,
        'freq_imaginary_cm1': ';'.join(f'{v:.1f}' for v in sorted(imag_freqs)),
        'elapsed_seconds': round(elapsed, 1),
        'workflow_dir': wf_status.get('workflow_dir', ''),
        'error': '',
    }


# ── 主流程 ────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description='批量构象 TS+频率计算（早停策略）',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        '--pkl-file',
        default=os.path.join(_repo_root, 'structure', 'samples_all.pkl'),
        help='输入 pickle 文件路径（默认: structure/samples_all.pkl）',
    )
    parser.add_argument(
        '--samples', default='all',
        help='样本范围，格式 "0-10" 或 "all"（默认: all）',
    )
    parser.add_argument(
        '--max-conformers', type=int, default=None,
        help='每个样本最多测试的构象数（默认: 全部）',
    )
    parser.add_argument(
        '--jobs', type=int, default=None,
        help='并行 worker 数量（默认: 自动检测 CPU 核心数 / 3，上限 16）',
    )
    parser.add_argument(
        '--verbose', action='store_true', default=True,
        help='打印详细日志（默认: True）',
    )
    parser.add_argument(
        '--resume-batch',
        default=None,
        help='从已有批次目录断点续跑（跳过已完成的样本，从断点构象继续）',
    )
    args = parser.parse_args()

    # ── 确定并行数 ────────────────────────────────────────────────────────────
    if args.jobs is None:
        n_cpus = multiprocessing.cpu_count()
        args.jobs = min(max(n_cpus // 3, 1), 16)
        print(f'自动检测到 {n_cpus} 核 CPU，将使用 {args.jobs} 个并行 worker')
    elif args.jobs < 1:
        print('错误：--jobs 必须 >= 1', file=sys.stderr)
        sys.exit(1)
    else:
        print(f'使用 {args.jobs} 个并行 worker')

    # 检查依赖
    if args.jobs > 1 and not HAS_JOBLIB:
        print('错误：并行模式需要 joblib，请运行：pip install joblib', file=sys.stderr)
        sys.exit(1)

    # ── Resume 模式：从已有批次恢复参数 ──────────────────────────────────────
    is_resume = args.resume_batch is not None
    if is_resume:
        batch_dir = os.path.abspath(args.resume_batch)
        if not os.path.isdir(batch_dir):
            print(f'错误：批次目录不存在: {batch_dir}', file=sys.stderr)
            sys.exit(1)
        status_path = os.path.join(batch_dir, 'batch_status.json')
        if not os.path.isfile(status_path):
            print(f'错误：未找到 batch_status.json: {status_path}', file=sys.stderr)
            sys.exit(1)

        with open(status_path, encoding='utf-8') as f:
            batch_status = json.load(f)

        # 从 batch_status 恢复 pkl_file 和 max_conformers（命令行可覆盖）
        if args.pkl_file == os.path.join(_repo_root, 'structure', 'samples_all.pkl'):
            args.pkl_file = batch_status.get('pkl_file', args.pkl_file)
        if args.max_conformers is None:
            args.max_conformers = batch_status.get('max_conformers')

        print(f'断点续跑模式：{batch_dir}')

    # ── 加载数据 ──────────────────────────────────────────────────────────────
    print(f'加载 {args.pkl_file}...')
    with open(args.pkl_file, 'rb') as f:
        data = pickle.load(f)
    print(f'共 {len(data)} 个样本')

    # ── 解析样本范围 ──────────────────────────────────────────────────────────
    if args.samples == 'all':
        if is_resume:
            # resume 默认使用原始批次的样本总数
            n_total = batch_status.get('n_samples', len(data))
            sample_indices = range(n_total)
        else:
            sample_indices = range(len(data))
    else:
        try:
            start, end = map(int, args.samples.split('-'))
            sample_indices = range(start, end)
        except Exception:
            print(f'错误：无效的样本范围格式 "{args.samples}"，应为 "0-10" 或 "all"', file=sys.stderr)
            sys.exit(1)

    n_samples = len(list(sample_indices))
    print(f'将处理 {n_samples} 个样本')
    if args.max_conformers:
        print(f'每个样本最多测试 {args.max_conformers} 个构象')

    # ── Resume：扫描已有结果 ─────────────────────────────────────────────────
    completed_results = []
    # pending: list of (sample_idx, start_conf_idx)
    pending = [(idx, 0) for idx in sample_indices]

    if is_resume:
        print(f'\n扫描已有结果...')
        completed_results, pending = _scan_existing_results(
            batch_dir, sample_indices, data, args.max_conformers
        )
        n_success_prev = sum(1 for r in completed_results if r.get('status') == 'success')
        n_failed_prev = len(completed_results) - n_success_prev
        n_pending = len(pending)
        print(f'  已完成: {len(completed_results)} 个（成功 {n_success_prev} / 失败 {n_failed_prev}）')
        print(f'  待处理: {n_pending} 个')
        if n_pending == 0:
            print('\n所有样本已完成，无需续跑。')
            # 仍然生成汇总文件
            all_results = sorted(completed_results, key=lambda r: r.get('sample_idx', 0))
            csv_path = _write_summary_csv(batch_dir, all_results)
            print(f'  汇总文件: {csv_path}')
            return

    # ── 创建或复用批次目录 ───────────────────────────────────────────────────
    if not is_resume:
        batch_dir = create_output_dir('conformer_batch', base_dir=os.path.join(_repo_root, 'output'), echo=False)
        print(f'批次目录：{batch_dir}')

        status_path = os.path.join(batch_dir, 'batch_status.json')
        batch_status = {
            'created_at': datetime.now().isoformat(),
            'updated_at': datetime.now().isoformat(),
            'batch_dir': batch_dir,
            'pkl_file': args.pkl_file,
            'n_samples': n_samples,
            'max_conformers': args.max_conformers,
            'n_jobs': args.jobs,
            'results': {},
        }
        _save_batch_status(status_path, batch_status)
    else:
        # 更新 batch_status 中的 n_jobs（可能这次用了不同的并行数）
        batch_status['n_jobs'] = args.jobs

    # ── 批量处理 ──────────────────────────────────────────────────────────────
    n_pending = len(pending)
    print(f'\n{"="*60}')
    if is_resume:
        print(f'续跑 {n_pending} 个样本...')
    batch_t0 = time.time()

    if args.jobs == 1:
        # 串行模式：保留原有逻辑和详细输出
        os.chdir(_src_dir)
        environment = setup_environment(echo=False)

        new_results = []
        n_success_new = 0

        for i, (sample_idx, start_conf) in enumerate(pending):
            if start_conf > 0:
                print(f'\n[{i+1}/{n_pending}] 样本 {sample_idx}（从构象 {start_conf} 继续）:')
            else:
                print(f'\n[{i+1}/{n_pending}] 样本 {sample_idx}:')

            result = process_sample(
                sample_idx,
                data[sample_idx],
                batch_dir,
                environment,
                args.max_conformers,
                args.verbose,
                start_conf
            )

            new_results.append(result)
            if result['status'] == 'success':
                n_success_new += 1

            # 实时保存状态
            batch_status['results'][str(sample_idx)] = result
            _save_batch_status(status_path, batch_status)
    else:
        # 并行模式：使用 joblib + tqdm
        print(f'启动并行处理（{args.jobs} workers）...\n')

        # 准备任务列表
        tasks = [
            delayed(process_sample_worker)(
                sample_idx,
                data[sample_idx],
                batch_dir,
                args.max_conformers,
                False,  # 并行模式下关闭详细日志
                start_conf
            )
            for sample_idx, start_conf in pending
        ]

        # 执行并行计算
        if HAS_TQDM:
            new_results = Parallel(n_jobs=args.jobs)(
                tqdm(tasks, desc='批量处理', unit='sample')
            )
        else:
            new_results = Parallel(n_jobs=args.jobs)(tasks)

        # 批量保存所有结果
        n_success_new = 0
        for result in new_results:
            if result['status'] == 'success':
                n_success_new += 1
            batch_status['results'][str(result['sample_idx'])] = result

        _save_batch_status(status_path, batch_status)

    # ── 合并结果并保存汇总 CSV ───────────────────────────────────────────────
    all_results = completed_results + new_results
    all_results.sort(key=lambda r: r.get('sample_idx', 0))
    csv_path = _write_summary_csv(batch_dir, all_results)

    # ── 最终统计 ──────────────────────────────────────────────────────────────
    n_total_results = len(all_results)
    n_success_total = sum(1 for r in all_results if r.get('status') == 'success')
    batch_elapsed = time.time() - batch_t0
    print(f'\n{"="*60}')
    print(f'批次完成')
    if is_resume:
        print(f'  本轮处理: {n_pending} 个样本（成功 {n_success_new}）')
    print(f'  总计: 成功 {n_success_total}/{n_total_results} ({100*n_success_total/max(n_total_results, 1):.1f}%)')
    print(f'  失败: {n_total_results - n_success_total}/{n_total_results} ({100*(n_total_results - n_success_total)/max(n_total_results, 1):.1f}%)')
    print(f'  本轮耗时: {batch_elapsed/3600:.2f} 小时')
    print(f'  汇总文件: {csv_path}')
    print(f'  批次目录: {batch_dir}')


if __name__ == '__main__':
    main()
