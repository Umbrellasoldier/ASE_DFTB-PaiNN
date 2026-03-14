"""
run_npt.py —— NPT 等温等压 MD 入口（实验性功能）

用途：
    运行 NPT MD 模拟，允许体积随压强弛豫。
    【警告】当前 PaiNN Delta 模型未训练应力数据，结果在物理上不可靠！
    本脚本仅用于方法验证，生产模拟请使用 run_nvt.py。

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python run_npt.py

输入：
    config.NPT_INPUT_STRUCTURE（默认 optimized_structure.xyz，相对于 src/ 或绝对路径）

输出目录：
    <project_root>/output/YYYYMMDD_HHMMSS_npt/
    包含：npt_info.log、npt_md.traj、final_npt.xyz、h2o_npt.* (DFTB+ 临时文件)

>>> 用户参数请在 config.py 第8部分修改 <<<
"""

import os
import sys
import time
import datetime
import logging

_src_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _src_dir)

import config
from calculators import setup_environment, create_output_dir, create_hybrid_calculator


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
        print("请先运行 python run_minimize.py 并将输出路径填入 config.py NPT_INPUT_STRUCTURE。")
        sys.exit(1)

    # 2. 创建带时间戳的输出目录并进入
    output_dir = create_output_dir('npt')
    os.chdir(output_dir)

    # 3. 配置日志
    logging.basicConfig(
        filename=config.NPT_LOG_FILE,
        filemode='w',
        format='%(message)s',
        level=logging.INFO,
        force=True,
    )

    # 4. 打印配置摘要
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
    print("=" * 60)

    # 5. 创建计算器（开启应力计算）
    calc = create_hybrid_calculator(
        scc_tolerance=config.NPT_SCC_TOLERANCE,
        label='h2o_npt',
        enable_stress=True,
    )

    # 6. 读入结构
    from ase.io import read, write
    from ase import units
    from ase.md.npt import NPT
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
    import numpy as np

    atoms = read(input_file)
    atoms.pbc = True
    atoms.calc = calc

    # 7. 初始化速度
    MaxwellBoltzmannDistribution(atoms, temperature_K=config.NPT_TEMPERATURE_K)
    Stationary(atoms)

    # 8. 创建 NPT 动力学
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

    # 9. 日志函数
    def log_status():
        step   = dyn.get_number_of_steps()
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

    # 10. 运行模拟
    print(f"\n开始 NPT 模拟（目标 T={config.NPT_TEMPERATURE_K} K，P={config.NPT_PRESSURE_BAR} bar）...")
    t0 = time.time()
    dyn.run(config.NPT_TOTAL_STEPS)
    elapsed = time.time() - t0

    # 11. 保存末态
    write('final_npt.xyz', atoms)

    log_path = os.path.join(output_dir, config.NPT_LOG_FILE)
    print("\n" + "=" * 60)
    print(f"NPT 模拟完成！耗时：{elapsed:.1f} 秒")
    print(f"输出目录：{output_dir}")
    print("下一步：运行以下命令分析模拟结果：")
    print(f"  python analyze.py npt {log_path}")
    print("=" * 60)


if __name__ == '__main__':
    setup_environment()
    main()
