"""
run_minimize.py —— 几何优化入口

用途：
    对给定结构进行力场几何优化（DFTB3+D3 + PaiNN Delta），
    将优化后的结构保存为 optimized_structure.xyz，供后续 MD 模拟使用。

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python simulation/run_minimize.py

输入：
    config.MINIMIZE_INPUT_STRUCTURE（默认 structure.xyz，相对于 src/ 或绝对路径）

输出目录：
    <project_root>/output/YYYYMMDD_HHMMSS_minimize/
    包含：optimized_structure.xyz、minimize.traj、h2o.* (DFTB+ 临时文件)

>>> 用户参数请在 config/config.py 第5部分修改 <<<
"""

import os
import sys
import time
import datetime
import logging

_sim_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_sim_dir)
sys.path.insert(0, _src_dir)

import config
from simulation.calculators import setup_environment, create_output_dir, create_hybrid_calculator


def main():
    # 1. 将输入路径解析为绝对路径（在 chdir 之前完成）
    input_file = config.MINIMIZE_INPUT_STRUCTURE
    if not os.path.isabs(input_file):
        input_file = os.path.join(_src_dir, input_file)

    if not os.path.isfile(input_file):
        print(f"错误：找不到输入结构文件 '{input_file}'")
        print("请将结构文件放置在 src/ 目录下，或在 config.py 第5部分修改路径。")
        sys.exit(1)

    # 2. 创建带时间戳的输出目录并进入
    output_dir = create_output_dir('minimize')
    os.chdir(output_dir)

    # 3. 配置日志
    logging.basicConfig(
        filename=config.MINIMIZE_LOG_FILE,
        filemode='w',
        format='%(message)s',
        level=logging.INFO,
        force=True,
    )

    # 4. 打印配置摘要
    print("=" * 60)
    print("几何优化配置")
    print(f"  输入结构:   {input_file}")
    print(f"  输出目录:   {output_dir}")
    print(f"  力收敛阈值: {config.MINIMIZE_FORCE_CONVERGENCE} eV/Å")
    print(f"  优化器:     {config.MINIMIZE_OPTIMIZER}")
    print(f"  SCC 精度:   {config.MINIMIZE_SCC_TOLERANCE:.0e}")
    print(f"  日志文件:   {config.MINIMIZE_LOG_FILE}（每 {config.MINIMIZE_LOG_INTERVAL} 步记录）")
    print("=" * 60)

    # 5. 读入结构
    from ase.io import read, write
    import numpy as np

    atoms = read(input_file)
    atoms.pbc = config.SYSTEM_PERIODIC

    # 6. 创建计算器
    calc = create_hybrid_calculator(
        scc_tolerance=config.MINIMIZE_SCC_TOLERANCE,
        label=config.DFTB_LABEL,
        symbols=atoms.get_chemical_symbols(),
    )
    atoms.calc = calc

    # 7. 创建优化器
    if config.MINIMIZE_OPTIMIZER == 'LBFGS':
        from ase.optimize import LBFGS
        optimizer = LBFGS(atoms, trajectory=config.MINIMIZE_TRAJECTORY_FILE)
    else:
        from ase.optimize import BFGS
        optimizer = BFGS(atoms, trajectory=config.MINIMIZE_TRAJECTORY_FILE)

    # 8. 每步日志回调
    def log_minimize():
        step = optimizer.nsteps
        forces = atoms.get_forces()
        fmax = float(np.sqrt((forces ** 2).sum(axis=1).max()))
        now = datetime.datetime.now().strftime('%H:%M:%S')
        s = f"Step: {step:6d} | Time: {now} | Fmax: {fmax:.6f} eV/Å"
        if config.MINIMIZE_VERBOSE:
            epot = atoms.get_potential_energy()
            s += f" | Epot: {epot:.6f} eV"
        logging.info(s)
        if step % max(1, config.MINIMIZE_TERMINAL_INTERVAL) == 0:
            print(s)

    optimizer.attach(log_minimize, interval=config.MINIMIZE_LOG_INTERVAL)

    print(f"\n开始几何优化（{config.MINIMIZE_OPTIMIZER}）...")
    t0 = time.time()
    optimizer.run(fmax=config.MINIMIZE_FORCE_CONVERGENCE)
    elapsed = time.time() - t0

    # 9. 保存结果（输出到当前目录，即 output_dir）
    write(config.MINIMIZE_OUTPUT_STRUCTURE, atoms)

    print("\n" + "=" * 60)
    print(f"优化完成！耗时：{elapsed:.1f} 秒")
    print(f"结果已保存至：{output_dir}/{config.MINIMIZE_OUTPUT_STRUCTURE}")
    print("下一步：运行 python simulation/run_nve.py 进行 NVE 验证")
    print(f"  （请在 config.py 中将 NVE_INPUT_STRUCTURE 更新为上述路径）")
    print("=" * 60)


if __name__ == '__main__':
    setup_environment()
    main()
