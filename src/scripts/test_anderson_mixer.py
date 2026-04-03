"""
test_anderson_mixer.py — Anderson mixer SCC 收敛性测试

对批次中 SCC 不收敛（AssertionError）的失败结构，使用 Anderson mixer 替换
默认 Broyden mixer，测试能否在 1000 次迭代内收敛，并与 Broyden 基线做对比。

用法（从仓库根目录运行）：
    python src/scripts/test_anderson_mixer.py
    python src/scripts/test_anderson_mixer.py --sample 20
    python src/scripts/test_anderson_mixer.py --sample 0   # 全部 138 个
    python src/scripts/test_anderson_mixer.py --batch-dir output/20260401/20260401_104718_batch

输出：
    - 每结构的 Broyden 基线残差 vs Anderson 残差及是否收敛
    - 汇总：总数 / 收敛数 / 残差改善中位数
    - 各结构测试目录保存在 --output-dir 下（默认 output/YYYYMMDD/YYYYMMDD_HHMMSS_anderson_test/）
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime

# ── 路径设置（支持从任意目录运行）────────────────────────────────────────────
_script_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_script_dir)
_repo_root = os.path.dirname(_src_dir)
sys.path.insert(0, _src_dir)

import config

# Anderson mixer 参数（待测试值）
ANDERSON_MIXING = 0.05
ANDERSON_HISTORY = 20

# 插入 Hamiltonian 块的 mixer 文本
ANDERSON_BLOCK = f"""\
   Mixer = Anderson {{
     MixingParameter = {ANDERSON_MIXING}
     History = {ANDERSON_HISTORY}
   }}
"""


# ── 工具函数 ─────────────────────────────────────────────────────────────────

def _find_scc_failures(batch_dir):
    """扫描 batch_dir，返回所有 SCC 不收敛（AssertionError）的 01_ts 目录列表。"""
    failures = []
    for d in sorted(os.listdir(batch_dir)):
        if not d.endswith('_workflow'):
            continue
        wdir = os.path.join(batch_dir, d)
        wf = os.path.join(wdir, 'workflow_status.json')
        if not os.path.exists(wf):
            continue
        with open(wf) as f:
            wdata = json.load(f)
        stages = wdata.get('stages') or {}
        ts = stages.get('ts') or {}
        if ts.get('error') == 'AssertionError':
            ts_dir = os.path.join(wdir, '01_ts')
            if os.path.isdir(ts_dir):
                # 提取结构名（去掉时间戳前缀和 _workflow 后缀）
                parts = d.split('_')
                # 格式：YYYYMMDD_HHMMSS_gen_N_X.XXXX_workflow
                # 结构名 = gen_N_X.XXXX
                name = '_'.join(parts[2:-1])
                failures.append({'name': name, 'ts_dir': ts_dir})
    return failures


def _insert_anderson_mixer(hsd_content):
    """在 dftb_in.hsd 的 Hamiltonian 块末尾插入 Anderson mixer 块。

    若已存在 Mixer 块（生产配置已默认写入），先移除再插入，避免重复。
    原始 Hamiltonian 块以 'ThirdOrderFull = Yes \\n   }' 结尾，
    在关闭括号前插入 mixer 块。
    """
    # 移除已有的 Mixer 块（匹配 Mixer = Xxx { ... }，支持多行）
    hsd_content = re.sub(
        r'[ \t]*Mixer\s*=\s*\w+\s*\{[^}]*\}\n?', '', hsd_content
    )
    # 匹配 ThirdOrderFull 行后的 Hamiltonian 关闭括号
    pattern = r'(ThirdOrderFull\s*=\s*\S+\s*\n)([ \t]*\})'
    replacement = r'\1' + ANDERSON_BLOCK + r'\2'
    new_content, n = re.subn(pattern, replacement, hsd_content, count=1)
    if n == 0:
        # 回退：在最后一个 } 之前插入（Hamiltonian 块通常是文件头部最大的块）
        last_brace = hsd_content.rfind('\n   }')
        if last_brace >= 0:
            new_content = hsd_content[:last_brace + 1] + ANDERSON_BLOCK + hsd_content[last_brace + 1:]
        else:
            new_content = hsd_content
    return new_content


def _parse_detailed_out(det_path):
    """解析 detailed.out，返回 (converged: bool, residual: float | None)。"""
    if not os.path.exists(det_path):
        return False, None
    with open(det_path) as f:
        content = f.read()
    converged = 'SCC is NOT converged' not in content and (
        'SCC converged' in content or
        '>> SCC converged' in content or
        'SCC is converged' in content
    )
    # 读取最后一次 SCC 残差
    m = re.search(r'iSCC\s+Total electronic.*?SCC error\s*\n\s*\d+\s+\S+\s+\S+\s+(\S+)', content, re.DOTALL)
    residual = None
    if m:
        try:
            residual = abs(float(m.group(1)))
        except ValueError:
            pass
    return converged, residual


def _run_test(entry, output_dir):
    """
    对单个 entry 执行 Anderson mixer 测试。

    参数：
        entry     : {'name': str, 'ts_dir': str}
        output_dir: 测试根目录（各结构子目录建在此下）

    返回：
        dict 包含 name, baseline_err, anderson_err, converged
    """
    name = entry['name']
    ts_dir = entry['ts_dir']

    _, baseline_err = _parse_detailed_out(os.path.join(ts_dir, 'detailed.out'))

    # 检查必需文件
    src_hsd = os.path.join(ts_dir, 'dftb_in.hsd')
    src_geo = os.path.join(ts_dir, 'geo_end.gen')
    if not os.path.exists(src_hsd) or not os.path.exists(src_geo):
        return {'name': name, 'baseline_err': baseline_err,
                'anderson_err': None, 'converged': None, 'error': 'missing files'}

    # 创建隔离测试目录
    test_dir = os.path.join(output_dir, name)
    os.makedirs(test_dir, exist_ok=True)

    # 复制几何文件
    shutil.copy2(src_geo, os.path.join(test_dir, 'geo_end.gen'))

    # 写入修改后的 dftb_in.hsd（添加 Anderson mixer）
    with open(src_hsd) as f:
        hsd_content = f.read()
    new_hsd = _insert_anderson_mixer(hsd_content)
    with open(os.path.join(test_dir, 'dftb_in.hsd'), 'w') as f:
        f.write(new_hsd)

    # 运行 DFTB+
    try:
        result = subprocess.run(
            [config.DFTB_EXECUTABLE],
            cwd=test_dir,
            capture_output=True,
            text=True,
            timeout=300,
        )
    except subprocess.TimeoutExpired:
        return {'name': name, 'baseline_err': baseline_err,
                'anderson_err': None, 'converged': False, 'error': 'timeout'}
    except Exception as e:
        return {'name': name, 'baseline_err': baseline_err,
                'anderson_err': None, 'converged': False, 'error': str(e)}

    converged, anderson_err = _parse_detailed_out(os.path.join(test_dir, 'detailed.out'))
    return {'name': name, 'baseline_err': baseline_err,
            'anderson_err': anderson_err, 'converged': converged, 'error': None}


def _fmt(val):
    if val is None:
        return '    —    '
    return f'{val:.2e}'


# ── 主程序 ───────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description='测试 Anderson mixer 对 SCC 失败结构的效果')
    parser.add_argument(
        '--batch-dir', default=None,
        help='批次目录（默认：output/20260401/20260401_104718_batch）'
    )
    parser.add_argument(
        '--sample', type=int, default=20,
        help='测试结构数；0 = 全部（默认：20）'
    )
    parser.add_argument(
        '--output-dir', default=None,
        help='测试输出根目录（默认：output/YYYYMMDD/YYYYMMDD_HHMMSS_anderson_test/）'
    )
    args = parser.parse_args()

    # 默认批次目录
    if args.batch_dir is None:
        args.batch_dir = os.path.join(
            _repo_root, 'output', '20260401', '20260401_104718_batch'
        )
    batch_dir = os.path.abspath(args.batch_dir)

    # 默认输出目录
    if args.output_dir is None:
        ts = datetime.now().strftime('%Y%m%d_%H%M%S')
        date = ts[:8]
        args.output_dir = os.path.join(_repo_root, 'output', date, f'{ts}_anderson_test')
    output_dir = os.path.abspath(args.output_dir)
    os.makedirs(output_dir, exist_ok=True)

    # 收集 SCC 失败结构
    print(f'扫描批次目录：{batch_dir}')
    failures = _find_scc_failures(batch_dir)
    print(f'找到 {len(failures)} 个 SCC 失败结构')

    if not failures:
        print('无失败结构，退出。')
        return

    # 抽样
    if args.sample > 0:
        failures = failures[:args.sample]
    print(f'本次测试：{len(failures)} 个结构')
    print(f'Anderson mixer：MixingParameter={ANDERSON_MIXING}, History={ANDERSON_HISTORY}')
    print(f'测试输出目录：{output_dir}')
    print()

    # 运行测试
    results = []
    header = f"{'结构名':<30} {'Broyden残差':>12} {'Anderson残差':>12} {'收敛':>6}"
    print(header)
    print('-' * len(header))

    for i, entry in enumerate(failures, 1):
        r = _run_test(entry, output_dir)
        results.append(r)

        conv_str = '✓' if r['converged'] else ('—' if r['converged'] is None else '✗')
        err_str = r['error'] or ''
        print(f"{r['name']:<30} {_fmt(r['baseline_err']):>12} {_fmt(r['anderson_err']):>12} {conv_str:>6}  {err_str}")

    # 汇总
    valid = [r for r in results if r['converged'] is not None]
    n_conv = sum(1 for r in valid if r['converged'])
    n_total = len(valid)

    print()
    print('=' * 65)
    pct = f'{100*n_conv/n_total:.1f}%' if n_total > 0 else '—'
    print(f'收敛结构：{n_conv} / {n_total}  ({pct})')

    # 残差改善（仅对未收敛但有双侧数据的结构）
    improvements = []
    for r in valid:
        if not r['converged'] and r['baseline_err'] and r['anderson_err']:
            if r['anderson_err'] > 0:
                improvements.append(r['baseline_err'] / r['anderson_err'])
    if improvements:
        import statistics
        print(f'未收敛结构的残差改善比（Broyden/Anderson）：'
              f'中位数={statistics.median(improvements):.1f}x, '
              f'最大={max(improvements):.1f}x')
    print(f'详细输出目录：{output_dir}')


if __name__ == '__main__':
    main()
