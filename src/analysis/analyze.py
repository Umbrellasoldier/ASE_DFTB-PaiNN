"""
analyze.py —— 统一分析工具

用法：
    # NVE 能量守恒分析
    python analysis/analyze.py nve nve_info.log
    python analysis/analyze.py nve /path/to/output/20260309_143022_nve/nve_info.log

    # NVT 温度稳定性分析
    python analysis/analyze.py nvt nvt_info.log

    # NPT 对比分析（可选第二个日志文件作对比）
    python analysis/analyze.py npt npt_info.log [second_npt_info.log]

    # 跳过前 N 步预热（覆盖 config.ANALYZE_SKIP_STEPS）
    python analysis/analyze.py nvt nvt_info.log --skip 500

    # 不指定子命令则打印帮助
    python analysis/analyze.py

输出目录：
    <project_root>/output/YYYYMMDD_HHMMSS_analyze_<type>/
    包含分析图片（.png）
"""

import argparse
import os
import re
import sys
import numpy as np

_ana_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_ana_dir)
sys.path.insert(0, _src_dir)
import config
from simulation.calculators import create_output_dir


# ==============================================================================
# 块平均误差估计
# ==============================================================================

def block_average(data, block_size):
    """
    块平均法误差估计，正确处理时间序列的自相关。

    参数：
        data       : 1D numpy 数组
        block_size : 每块的数据点数

    返回：
        (mean, error) : (均值, 统计误差)
    """
    n_blocks = len(data) // block_size
    if n_blocks < 2:
        return np.mean(data), np.std(data, ddof=1) / np.sqrt(len(data))
    block_means = [np.mean(data[i * block_size:(i + 1) * block_size]) for i in range(n_blocks)]
    return np.mean(block_means), np.std(block_means, ddof=1) / np.sqrt(n_blocks)


# ==============================================================================
# 通用解析函数
# ==============================================================================

def parse_nve_log(filename):
    """
    解析 NVE 日志文件。
    标准格式：Step: {step} | Time: {time} | N: {n} | V: {vol} Å³ | Etot: {etot} eV | Epot: {epot} eV | Ekin: {ekin} eV
    Verbose 附加：| T: {temp} K
    """
    pattern = re.compile(
        r"Step:\s*(\d+).*?"
        r"N:\s*(\d+).*?"
        r"V:\s*([\d.]+).*?"
        r"Etot:\s*([-\d.]+)\s*eV.*?"
        r"Epot:\s*([-\d.]+)\s*eV.*?"
        r"Ekin:\s*([-\d.]+)\s*eV"
    )
    temp_pat = re.compile(r"T:\s*([\d.]+)\s*K")
    steps, ns, vols, etots, epots, ekins, temps = [], [], [], [], [], [], []
    with open(filename, 'r') as f:
        for line in f:
            m = pattern.search(line)
            if m:
                steps.append(int(m.group(1)))
                ns.append(int(m.group(2)))
                vols.append(float(m.group(3)))
                etots.append(float(m.group(4)))
                epots.append(float(m.group(5)))
                ekins.append(float(m.group(6)))
                tm = temp_pat.search(line)
                temps.append(float(tm.group(1)) if tm else float('nan'))
    return (np.array(steps), np.array(ns), np.array(vols),
            np.array(etots), np.array(epots), np.array(ekins), np.array(temps))


def parse_nvt_log(filename):
    """
    解析 NVT 日志文件。
    标准格式：Step: {step} | Time: {time} | N: {n} | V: {vol} Å³ | T: {temp} K
    Verbose 附加：| Etot: {etot} eV | Epot: {epot} eV | Ekin: {ekin} eV
    """
    pattern = re.compile(
        r"Step:\s*(\d+).*?"
        r"N:\s*(\d+).*?"
        r"V:\s*([\d.]+).*?"
        r"T:\s*([\d.]+)\s*K"
    )
    energy_pat = re.compile(
        r"Etot:\s*([-\d.]+)\s*eV.*?"
        r"Epot:\s*([-\d.]+)\s*eV.*?"
        r"Ekin:\s*([-\d.]+)\s*eV"
    )
    steps, ns, vols, temps, etots, epots, ekins = [], [], [], [], [], [], []
    with open(filename, 'r') as f:
        for line in f:
            m = pattern.search(line)
            if m:
                steps.append(int(m.group(1)))
                ns.append(int(m.group(2)))
                vols.append(float(m.group(3)))
                temps.append(float(m.group(4)))
                em = energy_pat.search(line)
                if em:
                    etots.append(float(em.group(1)))
                    epots.append(float(em.group(2)))
                    ekins.append(float(em.group(3)))
                else:
                    etots.append(float('nan'))
                    epots.append(float('nan'))
                    ekins.append(float('nan'))
    return (np.array(steps), np.array(ns), np.array(vols), np.array(temps),
            np.array(etots), np.array(epots), np.array(ekins))


def parse_npt_log(filename):
    """
    解析 NPT 日志文件。
    标准格式：Step: {step} | Time: {time} | N: {n} | P: {pres} bar | T: {temp} K
    Verbose 附加：| V: {vol} Å³ | Etot: {etot} eV | Epot: {epot} eV | Ekin: {ekin} eV
    """
    pattern = re.compile(
        r"Step:\s*(\d+).*?"
        r"N:\s*(\d+).*?"
        r"P:\s*([-\d.]+)\s*bar.*?"
        r"T:\s*([\d.]+)\s*K"
    )
    vol_pat    = re.compile(r"V:\s*([\d.]+)\s*Å")
    energy_pat = re.compile(
        r"Etot:\s*([-\d.]+)\s*eV.*?"
        r"Epot:\s*([-\d.]+)\s*eV.*?"
        r"Ekin:\s*([-\d.]+)\s*eV"
    )
    steps, ns, press, temps, vols, etots, epots, ekins = [], [], [], [], [], [], [], []
    with open(filename, 'r') as f:
        for line in f:
            m = pattern.search(line)
            if m:
                steps.append(int(m.group(1)))
                ns.append(int(m.group(2)))
                press.append(float(m.group(3)))
                temps.append(float(m.group(4)))
                vm = vol_pat.search(line)
                vols.append(float(vm.group(1)) if vm else float('nan'))
                em = energy_pat.search(line)
                if em:
                    etots.append(float(em.group(1)))
                    epots.append(float(em.group(2)))
                    ekins.append(float(em.group(3)))
                else:
                    etots.append(float('nan'))
                    epots.append(float('nan'))
                    ekins.append(float('nan'))
    return (np.array(steps), np.array(ns), np.array(press), np.array(temps),
            np.array(vols), np.array(etots), np.array(epots), np.array(ekins))


def moving_average(data, window):
    weights = np.ones(window) / window
    return np.convolve(data, weights, 'valid')


def _resolve_log(log_file):
    """将日志文件路径解析为绝对路径（支持相对于 src/ 或调用时的 cwd）。"""
    if os.path.isabs(log_file):
        return log_file
    # 先尝试当前工作目录
    p = os.path.join(os.getcwd(), log_file)
    if os.path.isfile(p):
        return p
    # 再尝试 src/ 目录
    p = os.path.join(_src_dir, log_file)
    if os.path.isfile(p):
        return p
    return log_file  # 让调用方报错


# ==============================================================================
# NVE 分析
# ==============================================================================

def analyze_nve(log_file, skip):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    log_file = _resolve_log(log_file)
    print(f"读取 NVE 日志：{log_file}")
    steps, ns, vols, etots, epots, ekins, temps = parse_nve_log(log_file)

    if len(steps) == 0:
        print("错误：未从日志文件中提取到数据，请检查日志格式。")
        sys.exit(1)

    print(f"共读取 {len(steps)} 帧，跳过前 {skip} 帧进行统计。")

    # 创建输出目录
    output_dir = create_output_dir('analyze_nve')
    os.chdir(output_dir)

    # 统计
    etot_cut = etots[skip:]
    ekin_cut = ekins[skip:]
    steps_cut = steps[skip:]

    std_etot = np.std(etot_cut)
    std_ekin = np.std(ekin_cut)
    R = std_etot / std_ekin if std_ekin > 0 else 0.0
    slope, _ = np.polyfit(steps_cut, etot_cut, 1)

    block_size = config.BLOCK_SIZE
    etot_mean, etot_err = block_average(etot_cut, block_size)

    print("\n" + "=" * 50)
    print(f"{'NVE 能量守恒质量报告':^50}")
    print("=" * 50)
    print(f"统计范围：Step {steps_cut[0]} → {steps_cut[-1]}")
    print(f"总能量波动 (Std)  : {std_etot:.3e} eV")
    print(f"动能波动   (Std)  : {std_ekin:.3e} eV")
    print(f"★ 相对波动比率 R  : {R:.5f}  （理想值 < 1e-3）")
    print(f"★ 能量漂移率      : {slope:.3e} eV/step")
    print(f"★ 总能量均值      : {etot_mean:.6f} ± {etot_err:.3e} eV（块平均，块大小={block_size}步）")
    print("=" * 50)

    dpi = config.ANALYZE_DPI
    win = config.ANALYZE_MOVING_AVG_WINDOW

    # 图1：三子图能量
    fig, axes = plt.subplots(3, 1, figsize=(10, 12), sharex=True)
    for ax, data, label, color in zip(
            axes,
            [etots, epots, ekins],
            ['Total Energy', 'Potential Energy', 'Kinetic Energy'],
            ['black', 'blue', 'red']):
        ax.plot(steps, data, color=color, linewidth=1, label=label)
        ax.set_ylabel('Energy (eV)', fontsize=11)
        ax.legend(loc='upper right')
        ax.grid(True, linestyle='--', alpha=0.5)
    axes[0].set_title('NVE Energy Conservation Check', fontsize=14, fontweight='bold')
    axes[2].set_xlabel('Simulation Step', fontsize=12)
    plt.tight_layout()
    plt.savefig('nve_energy.png', dpi=dpi)
    plt.close()
    print("已保存：nve_energy.png")

    # 图2：温度（仅当日志包含温度字段时，即 VERBOSE=True）
    has_temp = not np.all(np.isnan(temps))
    if has_temp:
        plt.figure(figsize=(10, 5))
        plt.plot(steps, temps, color='green', linewidth=1, label='Temperature')
        if len(temps) > win:
            plt.plot(steps[win-1:], moving_average(temps, win),
                     color='orange', linewidth=2, label=f'Moving Avg ({win} steps)')
        mean_t = np.nanmean(temps[skip:])
        plt.axhline(mean_t, color='gray', linestyle='--', label=f'Mean: {mean_t:.1f} K')
        plt.xlabel('Simulation Step', fontsize=12)
        plt.ylabel('Temperature (K)', fontsize=12)
        plt.title('NVE Temperature Fluctuation', fontsize=14)
        plt.legend()
        plt.grid(True, linestyle='--', alpha=0.5)
        plt.tight_layout()
        plt.savefig('nve_temperature.png', dpi=dpi)
        plt.close()
        print("已保存：nve_temperature.png")
    else:
        print("提示：日志不含温度字段（需设置 NVE_VERBOSE=True），跳过温度图。")

    print(f"\n所有图片已保存至：{output_dir}")


# ==============================================================================
# NVT 分析
# ==============================================================================

def analyze_nvt(log_file, skip):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    log_file = _resolve_log(log_file)
    print(f"读取 NVT 日志：{log_file}")
    steps, ns, vols, temps, etots, epots, ekins = parse_nvt_log(log_file)

    if len(steps) == 0:
        print("错误：未从日志文件中提取到数据，请检查日志格式。")
        sys.exit(1)

    print(f"共读取 {len(steps)} 帧，跳过前 {skip} 帧进行统计。")

    # 创建输出目录
    output_dir = create_output_dir('analyze_nvt')
    os.chdir(output_dir)

    # 统计（块平均）
    block_size = config.BLOCK_SIZE
    temps_cut = temps[skip:]
    temp_mean, temp_err = block_average(temps_cut, block_size)

    print("\n" + "=" * 50)
    print(f"{'NVT 温度稳定性报告':^50}")
    print("=" * 50)
    print(f"统计范围：跳过前 {skip} 帧，共 {len(temps_cut)} 帧")
    print(f"★ 平均温度：{temp_mean:.2f} ± {temp_err:.2f} K（块平均，块大小={block_size}步）")
    has_energy = not np.all(np.isnan(etots))
    if has_energy:
        valid_skip = min(skip, len(etots) - 1)
        drift = (etots[-1] - etots[valid_skip]) / max(1, steps[-1] - steps[valid_skip]) * 1000
        print(f"★ 能量漂移：{drift:.4f} eV/1000steps")
    print("=" * 50)

    dpi = config.ANALYZE_DPI
    win = config.ANALYZE_MOVING_AVG_WINDOW

    # 图1：温度
    plt.figure(figsize=(10, 5))
    plt.plot(steps, temps, color='blue', linewidth=0.8, alpha=0.8, label='Temperature')
    if len(temps) > win:
        plt.plot(steps[win-1:], moving_average(temps, win),
                 color='orange', linewidth=2, label=f'Moving Avg ({win} steps)')
    plt.axhline(config.NVT_TEMPERATURE_K, color='red', linestyle='--',
                label=f'Target ({config.NVT_TEMPERATURE_K} K)')
    plt.xlabel('Simulation Step', fontsize=12)
    plt.ylabel('Temperature (K)', fontsize=12)
    plt.title('NVT Temperature Stability', fontsize=14)
    plt.legend()
    plt.grid(True, linestyle='--', alpha=0.5)
    plt.tight_layout()
    plt.savefig('nvt_temperature.png', dpi=dpi)
    plt.close()
    print("已保存：nvt_temperature.png")

    # 图2：能量（仅当日志包含能量字段时，即 VERBOSE=True）
    if has_energy:
        plt.figure(figsize=(10, 5))
        plt.plot(steps, etots, color='black', linewidth=1.2, label='Total Energy')
        plt.plot(steps, epots, color='green', linewidth=0.8, alpha=0.8, label='Potential Energy')
        plt.xlabel('Simulation Step', fontsize=12)
        plt.ylabel('Energy (eV)', fontsize=12)
        plt.title('NVT Energy', fontsize=14)
        plt.legend()
        plt.grid(True, linestyle='--', alpha=0.5)
        plt.tight_layout()
        plt.savefig('nvt_energy.png', dpi=dpi)
        plt.close()
        print("已保存：nvt_energy.png")
    else:
        print("提示：日志不含能量字段（需设置 NVT_VERBOSE=True），跳过能量图。")

    print(f"\n所有图片已保存至：{output_dir}")


# ==============================================================================
# NPT 分析
# ==============================================================================

def analyze_npt(log_file, skip, log_file2=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    log_file = _resolve_log(log_file)
    print(f"读取 NPT 日志：{log_file}")
    steps, ns, press, temps, vols, etots, epots, ekins = parse_npt_log(log_file)

    if len(steps) == 0:
        print("错误：未从日志文件中提取到数据，请检查日志格式。")
        sys.exit(1)

    print(f"共读取 {len(steps)} 帧，跳过前 {skip} 帧进行统计。")

    # 创建输出目录
    output_dir = create_output_dir('analyze_npt')
    os.chdir(output_dir)

    # 统计（块平均）
    block_size = config.BLOCK_SIZE
    temps_cut = temps[skip:]
    press_cut = press[skip:]
    temp_mean, temp_err = block_average(temps_cut, block_size)
    pres_mean, pres_err = block_average(press_cut, block_size)
    has_vol = not np.all(np.isnan(vols))

    print("\n" + "=" * 50)
    print(f"{'NPT 模拟稳定性报告':^50}")
    print("=" * 50)
    print(f"★ 平均温度：{temp_mean:.2f} ± {temp_err:.2f} K（块平均，块大小={block_size}步）")
    print(f"★ 平均压强：{pres_mean:.1f} ± {pres_err:.1f} bar（块平均，块大小={block_size}步）")
    if has_vol:
        print(f"★ 末态体积：{vols[-1]:.3f} Å³")
    print("=" * 50)

    dpi = config.ANALYZE_DPI

    n_plots = 3 if has_vol else 2
    fig, axes = plt.subplots(n_plots, 1, figsize=(10, 4 * n_plots), sharex=True)
    if n_plots == 2:
        axes = list(axes)  # ensure indexable

    # 子图0：温度
    axes[0].plot(steps, temps, color='blue', linewidth=0.8, label='Temperature')
    axes[0].axhline(config.NPT_TEMPERATURE_K, color='red', linestyle='--',
                    label=f'Target ({config.NPT_TEMPERATURE_K} K)')
    axes[0].set_ylabel('Temperature (K)')
    axes[0].legend()
    axes[0].grid(True, linestyle='--', alpha=0.5)

    # 子图1：压强
    axes[1].plot(steps, press, color='purple', linewidth=0.8, label='Pressure')
    axes[1].axhline(config.NPT_PRESSURE_BAR, color='red', linestyle='--',
                    label=f'Target ({config.NPT_PRESSURE_BAR} bar)')
    axes[1].set_ylabel('Pressure (bar)')
    axes[1].legend()
    axes[1].grid(True, linestyle='--', alpha=0.5)

    # 子图2：体积（仅 VERBOSE=True 时）
    if has_vol:
        axes[2].plot(steps, vols, color='green', linewidth=0.8, label='Volume')
        axes[2].set_ylabel('Volume (Å³)')
        axes[2].set_xlabel('Simulation Step')
        axes[2].legend()
        axes[2].grid(True, linestyle='--', alpha=0.5)
    else:
        axes[-1].set_xlabel('Simulation Step')
        print("提示：日志不含体积字段（需设置 NPT_VERBOSE=True），跳过体积子图。")

    axes[0].set_title('NPT Simulation Stability (EXPERIMENTAL)', fontsize=14, fontweight='bold')

    # 叠加对比数据（如果提供）
    if log_file2:
        log_file2 = _resolve_log(log_file2)
        if os.path.isfile(log_file2):
            print(f"读取对比日志：{log_file2}")
            s2, n2, p2, t2, v2, et2, ep2, ek2 = parse_npt_log(log_file2)
            axes[0].plot(s2, t2, color='cyan', linewidth=0.8, linestyle='--', alpha=0.7,
                         label=f'T ({os.path.basename(log_file2)})')
            axes[1].plot(s2, p2, color='magenta', linewidth=0.8, linestyle='--', alpha=0.7,
                         label=f'P ({os.path.basename(log_file2)})')
            if has_vol and not np.all(np.isnan(v2)):
                axes[2].plot(s2, v2, color='lime', linewidth=0.8, linestyle='--', alpha=0.7,
                             label=f'V ({os.path.basename(log_file2)})')
            for ax in axes:
                ax.legend()

    plt.tight_layout()
    plt.savefig('npt_stability.png', dpi=dpi)
    plt.close()
    print("已保存：npt_stability.png")

    print(f"\n所有图片已保存至：{output_dir}")


# ==============================================================================
# 主入口
# ==============================================================================

def main():
    parser = argparse.ArgumentParser(
        description='ASE PaiNN 模拟结果分析工具',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例：
  python analysis/analyze.py nve nve_info.log
  python analysis/analyze.py nve /path/to/output/20260309_143022_nve/nve_info.log
  python analysis/analyze.py nvt nvt_info.log --skip 500
  python analysis/analyze.py npt npt_info.log
  python analysis/analyze.py npt delta_npt_info.log direct_npt_info.log
        """
    )

    subparsers = parser.add_subparsers(dest='command', metavar='子命令')

    # NVE 子命令
    p_nve = subparsers.add_parser('nve', help='NVE 能量守恒分析')
    p_nve.add_argument('log_file', help='NVE 日志文件路径（绝对或相对路径均可）')
    p_nve.add_argument('--skip', type=int, default=None,
                       help=f'跳过的预热步数（默认：config.ANALYZE_SKIP_STEPS = {config.ANALYZE_SKIP_STEPS}）')

    # NVT 子命令
    p_nvt = subparsers.add_parser('nvt', help='NVT 温度稳定性分析')
    p_nvt.add_argument('log_file', help='NVT 日志文件路径（绝对或相对路径均可）')
    p_nvt.add_argument('--skip', type=int, default=None,
                       help=f'跳过的预热步数（默认：config.ANALYZE_SKIP_STEPS = {config.ANALYZE_SKIP_STEPS}）')

    # NPT 子命令
    p_npt = subparsers.add_parser('npt', help='NPT 稳定性分析')
    p_npt.add_argument('log_file', help='NPT 日志文件路径（绝对或相对路径均可）')
    p_npt.add_argument('log_file2', nargs='?', default=None,
                       help='（可选）对比日志文件路径')
    p_npt.add_argument('--skip', type=int, default=None,
                       help=f'跳过的预热步数（默认：config.ANALYZE_SKIP_STEPS = {config.ANALYZE_SKIP_STEPS}）')

    args = parser.parse_args()

    if args.command is None:
        parser.print_help()
        sys.exit(0)

    skip = args.skip if args.skip is not None else config.ANALYZE_SKIP_STEPS

    # 检查主日志文件存在性（在 _resolve_log 之前给出友好提示）
    resolved = _resolve_log(args.log_file)
    if not os.path.isfile(resolved):
        print(f"错误：找不到日志文件 '{args.log_file}'")
        sys.exit(1)

    if args.command == 'nve':
        analyze_nve(args.log_file, skip)
    elif args.command == 'nvt':
        analyze_nvt(args.log_file, skip)
    elif args.command == 'npt':
        analyze_npt(args.log_file, skip, getattr(args, 'log_file2', None))


if __name__ == '__main__':
    main()
