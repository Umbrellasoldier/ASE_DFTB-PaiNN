#!/usr/bin/env python3
"""
批量过渡态优化 + 频率计算脚本
对指定目录中的 gen_*.xyz 文件批量运行工作流，所有结果输出到同一个批次目录。

用法（从仓库根目录或任意位置运行）：
    python src/scripts/batch_ts_freq.py
    python src/scripts/batch_ts_freq.py --stages ts freq irc
    python src/scripts/batch_ts_freq.py --start 0 --end 10          # 只处理前 10 个
    python src/scripts/batch_ts_freq.py --resume-batch output/20260326/20260326_120000_batch
    python src/scripts/batch_ts_freq.py --input-dir /path/to/xyz --pattern "mol_*.xyz"
    python src/scripts/batch_ts_freq.py --retry-with-anderson       # 两轮策略

注意：DFTB+ 必须从 src/ 目录运行（临时文件写入 cwd）。脚本已内置处理。
"""

import argparse
import csv
import glob
import json
import os
import re
import sys
import time
import traceback
from datetime import datetime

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

# ── 路径设置 ─────────────────────────────────────────────────────────────────
_script_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_script_dir)
_repo_root = os.path.dirname(_src_dir)
sys.path.insert(0, _src_dir)

import config
from simulation.calculators import create_output_dir, setup_environment
import simulation.run_workflow as _wf_module


# ── 辅助函数 ──────────────────────────────────────────────────────────────────

# Mixer 常量
MIXER_BROYDEN = None  # 使用 DFTB+ 默认 Broyden
MIXER_ANDERSON = 'Anderson { History = 20 }'


def _natural_key(path):
    """按文件名中的数字自然排序（gen_0 < gen_2 < gen_10）。"""
    name = os.path.basename(path)
    parts = re.split(r'(\d+)', name)
    return [int(p) if p.isdigit() else p for p in parts]


def _save_batch_status(path, status):
    status['updated_at'] = datetime.now().isoformat()
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(status, f, indent=2, ensure_ascii=False)


def _create_batch_dir(repo_root, echo=True):
    """创建默认批次目录：output/YYYYMMDD/YYYYMMDD_HHMMSS_batch/。"""
    batch_root = os.path.join(repo_root, 'output')
    return create_output_dir('batch', base_dir=batch_root, echo=echo)


def _write_summary_csv(batch_dir, results):
    """将所有结果写成汇总 CSV。"""
    csv_path = os.path.join(batch_dir, 'batch_summary.csv')
    fieldnames = [
        'name', 'status', 'workflow_dir',
        'mixer_used',
        'ts_converged', 'ts_curvature', 'ts_steps',
        'freq_n_imaginary', 'freq_imaginary_cm1',
        'irc_forward_converged', 'irc_reverse_converged',
        'irc_barrier_forward_eV', 'irc_barrier_reverse_eV',
        'elapsed_seconds', 'error',
    ]
    if HAS_PANDAS:
        rows = [{k: r.get(k, '') for k in fieldnames} for r in results]
        _pd.DataFrame(rows, columns=fieldnames).to_csv(csv_path, index=False, encoding='utf-8')
    else:
        with open(csv_path, 'w', newline='', encoding='utf-8') as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction='ignore')
            writer.writeheader()
            for r in results:
                writer.writerow({k: r.get(k, '') for k in fieldnames})
    return csv_path


def _process_molecule(xyz_file, name, batch_dir, stages, src_dir, mixer_value='__default__'):
    """
    在独立进程中处理单个分子的 TS→freq→IRC 工作流。

    设计为 joblib loky worker 的顶层可序列化函数：
    - 在 worker 进程内部重新 import 模块并应用 monkey-patch
    - 返回 result dict（含 status、elapsed_seconds 等字段）

    Args:
        mixer_value: DFTB mixer 设置。'__default__' 使用 config.py 中的值，
                     None 使用 Broyden，字符串值直接使用。

    注意：os.chdir(src_dir) 在 worker 进程内安全（进程级 cwd 隔离）。
    """
    import os as _os
    import sys as _sys
    import time as _time
    from datetime import datetime as _dt

    _os.chdir(src_dir)
    if src_dir not in _sys.path:
        _sys.path.insert(0, src_dir)

    import config as _cfg
    import simulation.run_workflow as _wf
    from simulation.calculators import create_output_dir as _orig_create, setup_environment

    # 设置 mixer（在 worker 进程内）
    if mixer_value != '__default__':
        _cfg.DFTB_MIXER = mixer_value

    _current_name = [name]

    def _patched_create(task_name, base_dir=None, dir_name=None, echo=True):
        if dir_name is None and _current_name[0]:
            ts = _dt.now().strftime('%Y%m%d_%H%M%S')
            dir_name = f"{ts}_{_current_name[0]}_{task_name}"
        return _orig_create(task_name, base_dir=batch_dir, dir_name=dir_name, echo=echo)

    _wf.create_output_dir = _patched_create
    _cfg.WORKFLOW_STAGES = list(stages)
    _cfg.TS_INPUT_STRUCTURE = _os.path.abspath(xyz_file)

    t0 = _time.time()
    try:
        environment = setup_environment(echo=False)
        wf_status = _wf.run_workflow(resume=False, environment=environment)
        elapsed = _time.time() - t0
        wf_dir = wf_status.get('workflow_dir', '')
        row = _extract_result_fields(name, xyz_file, wf_dir, wf_status, elapsed)
        # 记录使用的 mixer
        row['mixer_used'] = 'broyden' if _cfg.DFTB_MIXER is None else 'anderson'
    except Exception as e:
        elapsed = _time.time() - t0
        row = {
            'name': name,
            'status': 'error',
            'workflow_dir': '',
            'elapsed_seconds': round(elapsed, 1),
            'error': str(e),
            'mixer_used': 'broyden' if mixer_value is None else ('anderson' if mixer_value else 'default'),
        }
    finally:
        _wf.create_output_dir = _orig_create

    return row


def _extract_result_fields(name, input_file, workflow_dir, wf_status, elapsed):
    """从 workflow status dict 提取汇总字段。"""
    row = {
        'name': name,
        'status': 'completed' if wf_status.get('completed') else 'failed',
        'workflow_dir': workflow_dir,
        'elapsed_seconds': round(elapsed, 1),
        'error': '',
    }
    stages = wf_status.get('stages', {})

    ts = stages.get('ts', {})
    ts_result = ts.get('result') or {}
    row['ts_converged'] = ts_result.get('converged', '')
    row['ts_curvature'] = ts_result.get('curvature', '')
    row['ts_steps'] = ts_result.get('n_steps', '')

    freq = stages.get('freq', {})
    freq_result = freq.get('result') or {}
    row['freq_n_imaginary'] = freq_result.get('n_imaginary_modes', '')

    # 读取最小虚频值
    freq_dir = freq.get('directory', '')
    if freq_dir and os.path.isdir(freq_dir):
        csv_file = os.path.join(freq_dir, 'frequencies.csv')
        if os.path.isfile(csv_file):
            try:
                import csv as _csv
                imag_freqs = []
                with open(csv_file) as fc:
                    for r2 in _csv.DictReader(fc):
                        if r2.get('is_imaginary') == '1':
                            imag_freqs.append(float(r2['frequency_cm1']))
                row['freq_imaginary_cm1'] = ';'.join(f'{v:.1f}' for v in sorted(imag_freqs))
            except Exception:
                pass

    irc = stages.get('irc', {})
    irc_result = irc.get('result') or {}
    row['irc_forward_converged'] = irc_result.get('forward_converged', '')
    row['irc_reverse_converged'] = irc_result.get('reverse_converged', '')
    row['irc_barrier_forward_eV'] = irc_result.get('energy_barrier_forward_eV', '')
    row['irc_barrier_reverse_eV'] = irc_result.get('energy_barrier_reverse_eV', '')

    return row


# ── 主流程 ────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description='批量 TS + 频率计算工作流',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        '--stages', nargs='+', default=['ts', 'freq'],
        metavar='STAGE',
        help='工作流阶段，空格分隔（默认: ts freq）',
    )
    parser.add_argument(
        '--input-dir',
        default=os.path.join(_repo_root, 'structure', 'xyz_output_0326'),
        help='输入 XYZ 文件目录',
    )
    parser.add_argument(
        '--pattern', default='gen_*.xyz',
        help='文件名匹配模式（默认: gen_*.xyz）',
    )
    parser.add_argument(
        '--start', type=int, default=0,
        help='起始索引，含（默认: 0）',
    )
    parser.add_argument(
        '--end', type=int, default=None,
        help='结束索引，不含（默认: 全部）',
    )
    parser.add_argument(
        '--resume-batch', default=None, metavar='DIR',
        help='恢复已有批次目录（例如 output/YYYYMMDD/YYYYMMDD_HHMMSS_batch），自动跳过已完成的结构',
    )
    parser.add_argument(
        '--stop-on-error', action='store_true',
        help='遇到错误时停止（默认: 跳过并继续）；仅在 --jobs 1 时有效',
    )
    parser.add_argument(
        '--jobs', type=int, default=1, metavar='N',
        help='并行 worker 数（默认: 1 = 串行；-1 = 全部 CPU；并行模式不支持 --stop-on-error）',
    )
    parser.add_argument(
        '--retry-with-anderson', action='store_true',
        help='三轮策略：第一轮 Broyden → 第二轮 Broyden 重试 → 第三轮 Anderson 重试',
    )
    args = parser.parse_args()

    # ── 收集输入文件 ────────────────────────────────────────────────────────
    all_files = sorted(
        glob.glob(os.path.join(args.input_dir, args.pattern)),
        key=_natural_key,
    )
    if not all_files:
        print(f'错误：在 {args.input_dir} 中未找到匹配 {args.pattern} 的文件', file=sys.stderr)
        sys.exit(1)
    files = all_files[args.start:args.end]
    total = len(files)

    # ── 创建或恢复批次目录 ──────────────────────────────────────────────────
    if args.resume_batch:
        batch_dir = os.path.abspath(args.resume_batch)
        if not os.path.isdir(batch_dir):
            print(f'错误：恢复目录不存在：{batch_dir}', file=sys.stderr)
            sys.exit(1)
        print(f'恢复批次：{batch_dir}')
    else:
        batch_dir = _create_batch_dir(_repo_root, echo=False)
        print(f'批次目录：{batch_dir}')

    status_path = os.path.join(batch_dir, 'batch_status.json')
    if os.path.isfile(status_path):
        with open(status_path, encoding='utf-8') as f:
            batch_status = json.load(f)
    else:
        batch_status = {
            'created_at': datetime.now().isoformat(),
            'updated_at': datetime.now().isoformat(),
            'batch_dir': batch_dir,
            'stages': args.stages,
            'input_dir': args.input_dir,
            'pattern': args.pattern,
            'total_files': total,
            'results': {},
        }
        _save_batch_status(status_path, batch_status)

    # ── 配置工作流 ──────────────────────────────────────────────────────────
    config.WORKFLOW_STAGES = list(args.stages)

    # 将 run_workflow 内部的 create_output_dir 重定向到 batch_dir，
    # 并在目录名中嵌入当前结构名（如 20260327_120000_gen_0_workflow）
    _orig_create = _wf_module.create_output_dir
    _current_name = [None]  # 可变容器，供闭包在循环中更新

    def _patched_create(task_name, base_dir=None, dir_name=None, echo=True):
        if dir_name is None and _current_name[0]:
            ts = datetime.now().strftime('%Y%m%d_%H%M%S')
            dir_name = f"{ts}_{_current_name[0]}_{task_name}"
        return _orig_create(task_name, base_dir=batch_dir, dir_name=dir_name, echo=echo)

    _wf_module.create_output_dir = _patched_create

    # 初始化计算环境（重用同一环境）
    environment = setup_environment(echo=False)

    # ── 批量运行 ────────────────────────────────────────────────────────────
    batch_t0 = time.time()

    def _run_serial_round(target_files, mixer_value, round_label):
        """串行运行一轮批处理，返回 (results_list, n_done, n_failed)"""
        results = []
        done, failed = 0, 0
        n_target = len(target_files)

        # 设置 mixer（'__default__' 表示使用 config.py 中的原始值）
        if mixer_value != '__default__':
            config.DFTB_MIXER = mixer_value
        current_mixer = config.DFTB_MIXER
        mixer_name = 'Broyden' if current_mixer is None else 'Anderson'

        file_iter = _tqdm(target_files, desc=round_label, unit='mol') if HAS_TQDM else target_files
        for i, xyz_file in enumerate(file_iter):
            name = os.path.splitext(os.path.basename(xyz_file))[0]

            prev = batch_status['results'].get(name, {})
            if prev.get('status') == 'completed':
                print(f'[{round_label} {i+1}/{n_target}] 跳过（已完成）: {name}')
                results.append(prev)
                done += 1
                continue

            print(f'\n[{round_label} {i+1}/{n_target}] 开始 ({mixer_name}): {name}')
            t0 = time.time()
            row = {'name': name, 'input_file': xyz_file}

            try:
                _current_name[0] = name
                config.TS_INPUT_STRUCTURE = os.path.abspath(xyz_file)
                wf_status = _wf_module.run_workflow(resume=False, environment=environment)
                elapsed = time.time() - t0
                wf_dir = wf_status.get('workflow_dir', '')
                row = _extract_result_fields(name, xyz_file, wf_dir, wf_status, elapsed)
                row['mixer_used'] = 'broyden' if current_mixer is None else 'anderson'
                if row['status'] == 'completed':
                    done += 1
                    print(f'[{round_label} {i+1}/{n_target}] 完成 ✓ ({elapsed:.0f}s): {name}')
                else:
                    failed += 1
                    print(f'[{round_label} {i+1}/{n_target}] 门控未通过 ({elapsed:.0f}s): {name}')
            except Exception as e:
                elapsed = time.time() - t0
                failed += 1
                row.update({
                    'status': 'error',
                    'workflow_dir': '',
                    'elapsed_seconds': round(elapsed, 1),
                    'error': str(e),
                    'mixer_used': 'broyden' if current_mixer is None else 'anderson',
                })
                print(f'[{round_label} {i+1}/{n_target}] 错误 ({elapsed:.0f}s): {name}')
                print(f'  {e}')
                if args.stop_on_error:
                    batch_status['results'][name] = row
                    _save_batch_status(status_path, batch_status)
                    _wf_module.create_output_dir = _orig_create
                    sys.exit(1)

            results.append(row)
            batch_status['results'][name] = row
            _save_batch_status(status_path, batch_status)

        return results, done, failed

    def _run_parallel_round(target_files, mixer_value, round_label):
        """并行运行一轮批处理，返回 (results_list, n_done, n_failed)"""
        from joblib import Parallel, delayed

        results = []
        done, failed = 0, 0
        mixer_name = 'Broyden' if mixer_value is None else 'Anderson'

        # 过滤已完成
        already_done = [(os.path.splitext(os.path.basename(f))[0], f)
                        for f in target_files
                        if batch_status['results'].get(
                            os.path.splitext(os.path.basename(f))[0], {}
                        ).get('status') == 'completed']
        pending = [(os.path.splitext(os.path.basename(f))[0], f)
                   for f in target_files
                   if os.path.splitext(os.path.basename(f))[0] not in
                   {n for n, _ in already_done}]

        for name, xyz_file in already_done:
            results.append(batch_status['results'][name])
            done += 1
            print(f'跳过（已完成）: {name}')

        if pending:
            n_pending = len(pending)
            print(f'\n{round_label}：并行处理 {n_pending} 个结构（{mixer_name}, jobs={args.jobs}）...')
            raw = Parallel(n_jobs=args.jobs, backend='loky', verbose=5)(
                delayed(_process_molecule)(xyz_file, name, batch_dir, args.stages, _src_dir, mixer_value)
                for name, xyz_file in pending
            )
            for row in raw:
                results.append(row)
                batch_status['results'][row['name']] = row
                if row.get('status') == 'completed':
                    done += 1
                else:
                    failed += 1
            _save_batch_status(status_path, batch_status)

        return results, done, failed

    # ── 执行批处理 ──────────────────────────────────────────────────────────
    results_list = []
    n_done = 0
    n_failed = 0

    def _get_failed_files(file_list):
        """从文件列表中筛选出失败的结构"""
        return [f for f in file_list
                if batch_status['results'].get(
                    os.path.splitext(os.path.basename(f))[0], {}
                ).get('status') != 'completed']

    def _update_results(results_list, new_results):
        """用新结果更新 results_list 中对应的条目"""
        new_dict = {r['name']: r for r in new_results}
        return [new_dict.get(r['name'], r) for r in results_list]

    if args.retry_with_anderson:
        # ── 三轮策略 ────────────────────────────────────────────────────────
        print(f'\n共 {total} 个结构，阶段：{" → ".join(args.stages)}')
        print(f'策略：三轮（第一轮 Broyden → 第二轮 Broyden 重试 → 第三轮 Anderson 重试）')
        print(f'{"="*60}')

        # 第一轮：Broyden
        print(f'\n第一轮：使用默认 Broyden mixer')
        print(f'{"-"*60}')
        if args.jobs == 1:
            r1, d1, f1 = _run_serial_round(files, MIXER_BROYDEN, '第一轮')
        else:
            r1, d1, f1 = _run_parallel_round(files, MIXER_BROYDEN, '第一轮')
        results_list.extend(r1)
        print(f'\n第一轮完成：成功 {d1}，失败 {f1}')

        # 收集失败结构
        failed_files_1 = _get_failed_files(files)
        d2, f2, d3, f3 = 0, 0, 0, 0

        if failed_files_1:
            # 第二轮：Broyden 再试一次
            print(f'\n第二轮：使用 Broyden mixer 重试 {len(failed_files_1)} 个失败结构')
            print(f'{"-"*60}')
            if args.jobs == 1:
                r2, d2, f2 = _run_serial_round(failed_files_1, MIXER_BROYDEN, '第二轮')
            else:
                r2, d2, f2 = _run_parallel_round(failed_files_1, MIXER_BROYDEN, '第二轮')
            results_list = _update_results(results_list, r2)
            print(f'\n第二轮完成：成功 {d2}，仍失败 {f2}')

            # 收集仍然失败的结构
            failed_files_2 = _get_failed_files(failed_files_1)

            if failed_files_2:
                # 第三轮：Anderson
                print(f'\n第三轮：使用 Anderson mixer 重试 {len(failed_files_2)} 个失败结构')
                print(f'{"-"*60}')
                if args.jobs == 1:
                    r3, d3, f3 = _run_serial_round(failed_files_2, MIXER_ANDERSON, '第三轮')
                else:
                    r3, d3, f3 = _run_parallel_round(failed_files_2, MIXER_ANDERSON, '第三轮')
                results_list = _update_results(results_list, r3)
                print(f'\n第三轮完成：成功 {d3}，仍失败 {f3}')

        n_done = d1 + d2 + d3
        n_failed = f3 if failed_files_1 else f1
        print(f'\n汇总：')
        print(f'  第一轮成功: {d1}')
        if failed_files_1:
            print(f'  第二轮恢复: {d2}')
            if failed_files_2:
                print(f'  第三轮恢复: {d3}')

    else:
        # ── 单轮策略（原逻辑）────────────────────────────────────────────────
        print(f'\n共 {total} 个结构，阶段：{" → ".join(args.stages)}\n{"="*60}')

        if args.jobs == 1:
            results_list, n_done, n_failed = _run_serial_round(files, '__default__', '批量计算')
        else:
            results_list, n_done, n_failed = _run_parallel_round(files, '__default__', '批量计算')

    # ── 恢复原函数（仅串行路径需要，并行路径在 worker 内部已恢复）────────────
    _wf_module.create_output_dir = _orig_create

    # ── 写汇总 CSV ──────────────────────────────────────────────────────────
    csv_path = _write_summary_csv(batch_dir, results_list)

    total_elapsed = time.time() - batch_t0
    print(f'\n{"="*60}')
    print(f'批量计算完成')
    print(f'  总结构数:   {total}')
    print(f'  成功:       {n_done}')
    print(f'  失败/错误:  {n_failed}')
    print(f'  总耗时:     {total_elapsed/60:.1f} 分钟')
    print(f'  批次目录:   {batch_dir}')
    print(f'  汇总 CSV:   {csv_path}')


if __name__ == '__main__':
    # DFTB+ 需要从 src/ 目录运行
    os.chdir(_src_dir)
    main()
