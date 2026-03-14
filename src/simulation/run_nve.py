"""
run_nve.py —— NVE 微正则系综 MD 入口

用途：
    运行 NVE（能量守恒）MD 模拟，用于验证混合计算器的数值稳定性。
    能量守恒质量指标：R = std(Etot) / std(Ekin)，理想值 < 1e-3。
    支持断点续算：在 config.py 中设置 RESTART_FROM 路径后重新运行即可续算。

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python simulation/run_nve.py

输入：
    config.NVE_INPUT_STRUCTURE（默认 optimized_structure.xyz，相对于 src/ 或绝对路径）

输出目录：
    <project_root>/output/YYYYMMDD_HHMMSS_nve/
    包含：nve_info.log、nve_md.traj、checkpoint.pkl、h2o_nve.* (DFTB+ 临时文件)

>>> 用户参数请在 config/config.py 第6部分修改 <<<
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
from simulation.calculators import (
    setup_environment, create_output_dir, create_hybrid_calculator,
    save_checkpoint, load_checkpoint,
)


def main():
    # 1. 解析输入文件绝对路径
    input_file = config.NVE_INPUT_STRUCTURE
    if not os.path.isabs(input_file):
        input_file = os.path.join(_src_dir, input_file)

    if not os.path.isfile(input_file):
        print(f"错误：找不到输入结构文件 '{input_file}'")
        print("请先运行 python simulation/run_minimize.py 并将输出路径填入 config.py NVE_INPUT_STRUCTURE。")
        sys.exit(1)

    # 2. 创建带时间戳的输出目录并进入
    output_dir = create_output_dir('nve')
    os.chdir(output_dir)

    # 3. 判断是否为续算模式
    restart_step = 0
    restart_from = config.RESTART_FROM
    if restart_from and os.path.isfile(restart_from):
        log_mode = 'a'
        traj_mode = 'a'
    else:
        log_mode = 'w'
        traj_mode = 'w'
        restart_from = None

    # 4. 配置日志（在 chdir 后，日志文件直接写入 output_dir）
    logging.basicConfig(
        filename=config.NVE_LOG_FILE,
        filemode=log_mode,
        format='%(message)s',
        level=logging.INFO,
        force=True,
    )

    # 5. 打印配置摘要
    print("=" * 60)
    print("NVE 模拟配置（能量守恒验证）")
    print(f"  输入结构:   {input_file}")
    print(f"  输出目录:   {output_dir}")
    print(f"  时间步长:   {config.NVE_TIMESTEP_FS} fs")
    print(f"  总步数:     {config.NVE_TOTAL_STEPS}  ({config.NVE_TOTAL_STEPS * config.NVE_TIMESTEP_FS / 1000:.3f} ps)")
    print(f"  初始温度:   {config.NVE_INITIAL_TEMPERATURE_K} K")
    print(f"  日志间隔:   每 {config.NVE_LOG_INTERVAL} 步（终端每 {config.NVE_TERMINAL_INTERVAL} 步）")
    print(f"  SCC 精度:   {config.NVE_SCC_TOLERANCE:.0e}")
    print(f"  Checkpoint: 每 {config.CHECKPOINT_INTERVAL} 步")
    if restart_from:
        print(f"  续算模式:   从 {restart_from} 恢复")
    print("=" * 60)

    # 6. 读入结构
    from ase.io import read
    from ase import units
    from ase.md.verlet import VelocityVerlet
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary

    atoms = read(input_file)
    atoms.pbc = config.SYSTEM_PERIODIC

    # 7. 创建计算器
    calc = create_hybrid_calculator(
        scc_tolerance=config.NVE_SCC_TOLERANCE,
        label=f'{config.DFTB_LABEL}_nve',
        symbols=atoms.get_chemical_symbols(),
    )
    atoms.calc = calc

    # 8. 初始化或恢复速度
    if restart_from:
        restart_step = load_checkpoint(atoms, restart_from)
        print(f"从 checkpoint 恢复，已完成 {restart_step} 步")
    else:
        MaxwellBoltzmannDistribution(atoms, temperature_K=config.NVE_INITIAL_TEMPERATURE_K)
        Stationary(atoms)

    # 9. 创建积分器
    dyn = VelocityVerlet(
        atoms,
        timestep=config.NVE_TIMESTEP_FS * units.fs,
        trajectory=config.NVE_TRAJECTORY_FILE,
    )

    # 10. 日志函数
    def log_status():
        step   = dyn.get_number_of_steps() + restart_step
        n      = len(atoms)
        volume = atoms.get_volume()
        epot   = atoms.get_potential_energy()
        ekin   = atoms.get_kinetic_energy()
        etot   = epot + ekin
        now    = datetime.datetime.now().strftime('%H:%M:%S')
        s = (f"Step: {step:6d} | Time: {now} | N: {n} | "
             f"V: {volume:.3f} Å³ | "
             f"Etot: {etot:.6f} eV | Epot: {epot:.6f} eV | Ekin: {ekin:.6f} eV")
        if config.NVE_VERBOSE:
            temp = atoms.get_temperature()
            s += f" | T: {temp:.2f} K"
        logging.info(s)
        if step % config.NVE_TERMINAL_INTERVAL == 0:
            print(s)

    dyn.attach(log_status, interval=config.NVE_LOG_INTERVAL)

    # 11. Checkpoint 回调
    def save_ckpt():
        step = dyn.get_number_of_steps() + restart_step
        if step % config.CHECKPOINT_INTERVAL == 0:
            save_checkpoint(atoms, step, config.CHECKPOINT_FILE)

    dyn.attach(save_ckpt, interval=config.CHECKPOINT_INTERVAL)

    # 12. 运行模拟（只运行剩余步数）
    remaining = config.NVE_TOTAL_STEPS - restart_step
    print(f"\n开始 NVE 模拟（剩余 {remaining} 步）...")
    t0 = time.time()
    dyn.run(max(0, remaining))
    elapsed = time.time() - t0

    log_path = os.path.join(output_dir, config.NVE_LOG_FILE)
    print("\n" + "=" * 60)
    print(f"NVE 模拟完成！耗时：{elapsed:.1f} 秒")
    print(f"输出目录：{output_dir}")
    print("下一步：运行以下命令分析能量守恒质量：")
    print(f"  python analysis/analyze.py nve {log_path}")
    print("  （R < 1e-3 表示计算器稳定）")
    print("=" * 60)


if __name__ == '__main__':
    setup_environment()
    main()
