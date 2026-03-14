"""
run_npt.py —— NPT 等温等压 MD 入口（实验性功能）

用途：
    运行 NPT MD 模拟，允许体积随压强弛豫。
    【警告】当前 PaiNN Delta 模型未训练应力数据，结果在物理上不可靠！
    本脚本仅用于方法验证，生产模拟请使用 run_nvt.py。
    支持断点续算：在 config.py 中设置 RESTART_FROM 路径后重新运行即可续算。

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python simulation/run_npt.py

输入：
    config.NPT_INPUT_STRUCTURE（默认 optimized_structure.xyz，相对于 src/ 或绝对路径）

输出目录：
    <project_root>/output/YYYYMMDD_HHMMSS_npt/
    包含：npt_info.log、npt_md.traj、checkpoint.pkl、final_npt.xyz、h2o_npt.* (DFTB+ 临时文件)

>>> 用户参数请在 config/config.py 第8部分修改 <<<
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
    # 醒目警告
    print("!" * 60)
    print("警告：NPT 模拟（实验性功能）")
    print("当前 PaiNN Delta 模型未训练应力数据，压强预测不可靠！")
    print("建议仅用于方法验证，生产模拟请使用 run_nvt.py")
    print("!" * 60)
    print()

    # 1. 解析输入文件绝对路径
    input_file = config.NPT_INPUT_STRUCTURE
    if not os.path.isabs(input_file):
        input_file = os.path.join(_src_dir, input_file)

    if not os.path.isfile(input_file):
        print(f"错误：找不到输入结构文件 '{input_file}'")
        print("请先运行 python simulation/run_minimize.py 并将输出路径填入 config.py NPT_INPUT_STRUCTURE。")
        sys.exit(1)

    # 2. 创建带时间戳的输出目录并进入
    output_dir = create_output_dir('npt')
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

    # 4. 配置日志
    logging.basicConfig(
        filename=config.NPT_LOG_FILE,
        filemode=log_mode,
        format='%(message)s',
        level=logging.INFO,
        force=True,
    )

    # 5. 打印配置摘要
    print("=" * 60)
    print("NPT 模拟配置（实验性）")
    print(f"  输入结构:   {input_file}")
    print(f"  输出目录:   {output_dir}")
    print(f"  目标温度:   {config.NPT_TEMPERATURE_K} K")
    print(f"  目标压强:   {config.NPT_PRESSURE_BAR} bar")
    print(f"  时间步长:   {config.NPT_TIMESTEP_FS} fs")
    print(f"  总步数:     {config.NPT_TOTAL_STEPS}  ({config.NPT_TOTAL_STEPS * config.NPT_TIMESTEP_FS / 1000:.3f} ps)")
    print(f"  恒温时间常数: {config.NPT_TTIME_FS} fs")
    print(f"  压强弛豫常数: {config.NPT_PFACTOR_FS2} fs²")
    print(f"  日志间隔:   每 {config.NPT_LOG_INTERVAL} 步（终端每 {config.NPT_TERMINAL_INTERVAL} 步）")
    print(f"  Checkpoint: 每 {config.CHECKPOINT_INTERVAL} 步")
    if restart_from:
        print(f"  续算模式:   从 {restart_from} 恢复")
    print("=" * 60)

    # 6. 读入结构
    from ase.io import read, write
    from ase import units
    from ase.md.npt import NPT
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
    import numpy as np

    atoms = read(input_file)
    atoms.pbc = config.SYSTEM_PERIODIC

    # 7. 创建计算器（开启应力计算）
    calc = create_hybrid_calculator(
        scc_tolerance=config.NPT_SCC_TOLERANCE,
        label=f'{config.DFTB_LABEL}_npt',
        enable_stress=True,
        symbols=atoms.get_chemical_symbols(),
    )
    atoms.calc = calc

    # 8. 初始化或恢复速度
    if restart_from:
        restart_step = load_checkpoint(atoms, restart_from)
        print(f"从 checkpoint 恢复，已完成 {restart_step} 步")
    else:
        MaxwellBoltzmannDistribution(atoms, temperature_K=config.NPT_TEMPERATURE_K)
        Stationary(atoms)

    # 9. 创建 NPT 动力学
    dyn = NPT(
        atoms,
        timestep=config.NPT_TIMESTEP_FS * units.fs,
        temperature_K=config.NPT_TEMPERATURE_K,
        externalstress=config.NPT_PRESSURE_BAR * units.bar,
        ttime=config.NPT_TTIME_FS * units.fs,
        pfactor=config.NPT_PFACTOR_FS2 * units.fs**2,
        mask=None,
        trajectory=config.NPT_TRAJECTORY_FILE,
    )

    # 10. 日志函数
    def log_status():
        step   = dyn.get_number_of_steps() + restart_step
        n      = len(atoms)
        temp   = atoms.get_temperature()
        stress = atoms.get_stress()
        pres   = -np.mean(stress[:3]) / units.bar
        now    = datetime.datetime.now().strftime('%H:%M:%S')
        s = (f"Step: {step:6d} | Time: {now} | N: {n} | "
             f"P: {pres:.1f} bar | T: {temp:.2f} K")
        if config.NPT_VERBOSE:
            volume = atoms.get_volume()
            epot   = atoms.get_potential_energy()
            ekin   = atoms.get_kinetic_energy()
            etot   = epot + ekin
            s += (f" | V: {volume:.3f} Å³ | "
                  f"Etot: {etot:.6f} eV | Epot: {epot:.6f} eV | Ekin: {ekin:.6f} eV")
        logging.info(s)
        if step % config.NPT_TERMINAL_INTERVAL == 0:
            print(s)

    dyn.attach(log_status, interval=config.NPT_LOG_INTERVAL)

    # 11. Checkpoint 回调
    def save_ckpt():
        step = dyn.get_number_of_steps() + restart_step
        if step % config.CHECKPOINT_INTERVAL == 0:
            save_checkpoint(atoms, step, config.CHECKPOINT_FILE)

    dyn.attach(save_ckpt, interval=config.CHECKPOINT_INTERVAL)

    # 12. 运行模拟（只运行剩余步数）
    remaining = config.NPT_TOTAL_STEPS - restart_step
    print(f"\n开始 NPT 模拟（目标 T={config.NPT_TEMPERATURE_K} K，P={config.NPT_PRESSURE_BAR} bar，剩余 {remaining} 步）...")
    t0 = time.time()
    dyn.run(max(0, remaining))
    elapsed = time.time() - t0

    # 13. 保存末态
    write('final_npt.xyz', atoms)

    log_path = os.path.join(output_dir, config.NPT_LOG_FILE)
    print("\n" + "=" * 60)
    print(f"NPT 模拟完成！耗时：{elapsed:.1f} 秒")
    print(f"输出目录：{output_dir}")
    print("下一步：运行以下命令分析模拟结果：")
    print(f"  python analysis/analyze.py npt {log_path}")
    print("=" * 60)


if __name__ == '__main__':
    setup_environment()
    main()
