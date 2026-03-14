"""
run_anneal.py —— 退火/升降温模拟入口（Langevin 线性控温）

用途：
    运行温度线性变化的 MD 模拟（升温退火或降温淬火）。
    使用 Langevin 恒温器，每步线性插值更新目标温度：
        T(step) = T_start + (T_end - T_start) * step / total_steps

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python simulation/run_anneal.py

输入：
    config.ANNEAL_INPUT_STRUCTURE

输出目录：
    <project_root>/output/YYYYMMDD_HHMMSS_anneal/
    包含：anneal_info.log、anneal_md.traj、final_anneal.xyz

>>> 用户参数请在 config/config.py 第11部分修改 <<<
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
    # 1. 解析输入文件绝对路径
    input_file = config.ANNEAL_INPUT_STRUCTURE
    if not os.path.isabs(input_file):
        input_file = os.path.join(_src_dir, input_file)

    if not os.path.isfile(input_file):
        print(f"错误：找不到输入结构文件 '{input_file}'")
        print("请在 config.py 第11部分修改 ANNEAL_INPUT_STRUCTURE 路径。")
        sys.exit(1)

    # 2. 创建带时间戳的输出目录并进入
    output_dir = create_output_dir('anneal')
    os.chdir(output_dir)

    # 3. 配置日志
    logging.basicConfig(
        filename=config.ANNEAL_LOG_FILE,
        filemode='w',
        format='%(message)s',
        level=logging.INFO,
        force=True,
    )

    # 4. 打印配置摘要
    t_start = config.ANNEAL_T_START_K
    t_end   = config.ANNEAL_T_END_K
    total   = config.ANNEAL_TOTAL_STEPS
    direction = "升温" if t_end > t_start else "降温"
    print("=" * 60)
    print(f"退火模拟配置（{direction}：{t_start} K → {t_end} K）")
    print(f"  输入结构:   {input_file}")
    print(f"  输出目录:   {output_dir}")
    print(f"  起始温度:   {t_start} K")
    print(f"  目标温度:   {t_end} K")
    print(f"  时间步长:   {config.ANNEAL_TIMESTEP_FS} fs")
    print(f"  总步数:     {total}  ({total * config.ANNEAL_TIMESTEP_FS / 1000:.3f} ps)")
    print(f"  摩擦系数:   {config.ANNEAL_FRICTION} /fs")
    print(f"  日志间隔:   每 {config.ANNEAL_LOG_INTERVAL} 步（终端每 {config.ANNEAL_TERMINAL_INTERVAL} 步）")
    print(f"  SCC 精度:   {config.ANNEAL_SCC_TOLERANCE:.0e}")
    print("=" * 60)

    # 5. 读入结构
    from ase.io import read, write
    from ase import units
    from ase.md.langevin import Langevin
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary

    atoms = read(input_file)
    atoms.pbc = config.SYSTEM_PERIODIC

    # 6. 创建计算器
    calc = create_hybrid_calculator(
        scc_tolerance=config.ANNEAL_SCC_TOLERANCE,
        label=f'{config.DFTB_LABEL}_anneal',
        symbols=atoms.get_chemical_symbols(),
    )
    atoms.calc = calc

    # 7. 初始化速度
    MaxwellBoltzmannDistribution(atoms, temperature_K=t_start)
    Stationary(atoms)

    # 8. 创建 Langevin 动力学（初始温度为起始温度）
    dyn = Langevin(
        atoms,
        timestep=config.ANNEAL_TIMESTEP_FS * units.fs,
        temperature_K=t_start,
        friction=config.ANNEAL_FRICTION,
        trajectory=config.ANNEAL_TRAJECTORY_FILE,
    )

    # 9. 日志 + 控温回调（每步线性更新目标温度）
    def log_and_set_temp():
        step = dyn.get_number_of_steps()
        # 线性插值目标温度
        frac = step / max(1, total)
        t_target = t_start + (t_end - t_start) * frac
        dyn.set_temperature(Temperature=t_target * units.kB)

        n      = len(atoms)
        volume = atoms.get_volume()
        temp   = atoms.get_temperature()
        now    = datetime.datetime.now().strftime('%H:%M:%S')
        s = (f"Step: {step:6d} | Time: {now} | N: {n} | "
             f"V: {volume:.3f} Å³ | T: {temp:.2f} K | T_target: {t_target:.1f} K")
        if config.ANNEAL_VERBOSE:
            epot = atoms.get_potential_energy()
            ekin = atoms.get_kinetic_energy()
            etot = epot + ekin
            s += f" | Etot: {etot:.6f} eV | Epot: {epot:.6f} eV | Ekin: {ekin:.6f} eV"
        logging.info(s)
        if step % config.ANNEAL_TERMINAL_INTERVAL == 0:
            print(s)

    dyn.attach(log_and_set_temp, interval=config.ANNEAL_LOG_INTERVAL)

    # 10. 运行模拟
    print(f"\n开始退火模拟（{direction}：{t_start} → {t_end} K，共 {total} 步）...")
    t0 = time.time()
    dyn.run(total)
    elapsed = time.time() - t0

    # 11. 保存末态
    write('final_anneal.xyz', atoms)

    log_path = os.path.join(output_dir, config.ANNEAL_LOG_FILE)
    print("\n" + "=" * 60)
    print(f"退火模拟完成！耗时：{elapsed:.1f} 秒")
    print(f"末态温度：{atoms.get_temperature():.2f} K（目标：{t_end} K）")
    print(f"输出目录：{output_dir}")
    print(f"日志：{log_path}")
    print("=" * 60)


if __name__ == '__main__':
    setup_environment()
    main()
