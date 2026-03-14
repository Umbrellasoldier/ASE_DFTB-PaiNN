"""
run_nvt.py —— NVT 正则系综 MD 入口（Langevin 恒温器）

用途：
    运行 NVT MD 模拟（生产模拟推荐方案）。
    使用 Langevin 恒温器将系统温度稳定在目标温度附近。

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python run_nvt.py

输入：
    config.NVT_INPUT_STRUCTURE（默认 optimized_structure.xyz，相对于 src/ 或绝对路径）

输出目录：
    <project_root>/output/YYYYMMDD_HHMMSS_nvt/
    包含：nvt_info.log、nvt_md.traj、final_nvt.xyz、h2o_nvt.* (DFTB+ 临时文件)

>>> 用户参数请在 config.py 第7部分修改 <<<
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
    # 1. 解析输入文件绝对路径
    input_file = config.NVT_INPUT_STRUCTURE
    if not os.path.isabs(input_file):
        input_file = os.path.join(_src_dir, input_file)

    if not os.path.isfile(input_file):
        print(f"错误：找不到输入结构文件 '{input_file}'")
        print("请先运行 python run_minimize.py 并将输出路径填入 config.py NVT_INPUT_STRUCTURE。")
        sys.exit(1)

    # 2. 创建带时间戳的输出目录并进入
    output_dir = create_output_dir('nvt')
    os.chdir(output_dir)

    # 3. 配置日志
    logging.basicConfig(
        filename=config.NVT_LOG_FILE,
        filemode='w',
        format='%(message)s',
        level=logging.INFO,
        force=True,
    )

    # 4. 打印配置摘要
    print("=" * 60)
    print("NVT 模拟配置（Langevin 恒温器）")
    print(f"  输入结构:   {input_file}")
    print(f"  输出目录:   {output_dir}")
    print(f"  目标温度:   {config.NVT_TEMPERATURE_K} K")
    print(f"  时间步长:   {config.NVT_TIMESTEP_FS} fs")
    print(f"  总步数:     {config.NVT_TOTAL_STEPS}  ({config.NVT_TOTAL_STEPS * config.NVT_TIMESTEP_FS / 1000:.3f} ps)")
    print(f"  摩擦系数:   {config.NVT_FRICTION} /fs")
    print(f"  日志间隔:   每 {config.NVT_LOG_INTERVAL} 步（终端每 {config.NVT_TERMINAL_INTERVAL} 步）")
    print(f"  SCC 精度:   {config.NVT_SCC_TOLERANCE:.0e}")
    print("=" * 60)

    # 5. 创建计算器
    calc = create_hybrid_calculator(
        scc_tolerance=config.NVT_SCC_TOLERANCE,
        label='h2o_nvt',
    )

    # 6. 读入结构
    from ase.io import read, write
    from ase import units
    from ase.md.langevin import Langevin
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary

    atoms = read(input_file)
    atoms.pbc = True
    atoms.calc = calc

    # 7. 初始化速度
    MaxwellBoltzmannDistribution(atoms, temperature_K=config.NVT_TEMPERATURE_K)
    Stationary(atoms)

    # 8. 创建 Langevin 动力学
    dyn = Langevin(
        atoms,
        timestep=config.NVT_TIMESTEP_FS * units.fs,
        temperature_K=config.NVT_TEMPERATURE_K,
        friction=config.NVT_FRICTION,
        trajectory=config.NVT_TRAJECTORY_FILE,
    )

    # 9. 日志函数
    def log_status():
        step   = dyn.get_number_of_steps()
        n      = len(atoms)
        volume = atoms.get_volume()
        temp   = atoms.get_temperature()
        now    = datetime.datetime.now().strftime('%H:%M:%S')
        s = (f"Step: {step:6d} | Time: {now} | N: {n} | "
             f"V: {volume:.3f} Å³ | T: {temp:.2f} K")
        if config.NVT_VERBOSE:
            epot = atoms.get_potential_energy()
            ekin = atoms.get_kinetic_energy()
            etot = epot + ekin
            s += f" | Etot: {etot:.6f} eV | Epot: {epot:.6f} eV | Ekin: {ekin:.6f} eV"
        logging.info(s)
        if step % config.NVT_TERMINAL_INTERVAL == 0:
            print(s)

    dyn.attach(log_status, interval=config.NVT_LOG_INTERVAL)

    # 10. 运行模拟
    print(f"\n开始 NVT 模拟（Langevin，目标温度 {config.NVT_TEMPERATURE_K} K）...")
    t0 = time.time()
    dyn.run(config.NVT_TOTAL_STEPS)
    elapsed = time.time() - t0

    # 11. 保存末态
    write('final_nvt.xyz', atoms)

    log_path = os.path.join(output_dir, config.NVT_LOG_FILE)
    print("\n" + "=" * 60)
    print(f"NVT 模拟完成！耗时：{elapsed:.1f} 秒")
    print(f"输出目录：{output_dir}")
    print("下一步：运行以下命令分析温度稳定性：")
    print(f"  python analyze.py nvt {log_path}")
    print("=" * 60)


if __name__ == '__main__':
    setup_environment()
    main()
