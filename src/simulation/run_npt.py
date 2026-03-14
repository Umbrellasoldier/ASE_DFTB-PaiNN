"""
run_npt.py —— NPT 等温等压 MD 入口（实验性功能）

用途：
    运行 NPT MD 模拟，允许体积随压强弛豫。
    【警告】当前 PaiNN Delta 模型未训练应力数据，结果在物理上不可靠。
    支持断点续算：设置 RESTART_FROM 或复用工作流阶段 checkpoint。

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python simulation/run_npt.py

>>> 用户参数请在 config/config.py 第9部分修改 <<<
"""

import datetime
import logging
import os
import sys
import time

_sim_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_sim_dir)
sys.path.insert(0, _src_dir)

import config
from simulation.calculators import (
    checkpoint_basename,
    create_hybrid_calculator,
    create_output_dir,
    load_checkpoint,
    resolve_path,
    save_checkpoint,
    setup_environment,
    working_directory,
)
from simulation.settings import managed_settings_snapshot, settings_file_paths


def _resolve_input_file(input_file):
    resolved = resolve_path(input_file)
    if not os.path.isfile(resolved):
        raise FileNotFoundError(
            f"找不到输入结构文件 '{resolved}'\n"
            '请先运行 python simulation/run_minimize.py，或在 config/config.py 第9部分修改 NPT_INPUT_STRUCTURE。'
        )
    return resolved


def _resolve_restart_file(restart_from):
    if not restart_from:
        return None
    resolved = resolve_path(restart_from)
    return resolved if os.path.isfile(resolved) else None


def _default_checkpoint_path(output_dir, checkpoint_file=None):
    filename = checkpoint_basename() if checkpoint_file is None else os.path.basename(checkpoint_file)
    return os.path.join(output_dir, filename)


def run_npt_stage(input_file=None, output_dir=None, restart_from=None, checkpoint_file=None, show_guidance=True, environment=None):
    from ase import units
    from ase.io import read, write
    from ase.md.npt import NPT
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
    import numpy as np

    print('!' * 60)
    print('警告：NPT 模拟（实验性功能）')
    print('当前 PaiNN Delta 模型未训练应力数据，压强预测不可靠！')
    print('建议仅用于方法验证，生产模拟请使用 run_nvt.py')
    print('!' * 60)
    print()

    requested_input = input_file or config.NPT_INPUT_STRUCTURE
    requested_restart = restart_from if restart_from is not None else config.RESTART_FROM
    output_dir = os.path.abspath(output_dir) if output_dir else create_output_dir('npt')
    os.makedirs(output_dir, exist_ok=True)
    environment = environment or setup_environment(echo=False)

    restart_from = None
    checkpoint_file = _default_checkpoint_path(output_dir, checkpoint_file)
    restart_step = 0

    log_file = os.path.join(output_dir, config.NPT_LOG_FILE)
    trajectory_file = os.path.join(output_dir, config.NPT_TRAJECTORY_FILE)
    structure_file = os.path.join(output_dir, config.NPT_OUTPUT_STRUCTURE)
    task_config = {
        'timestep_fs': config.NPT_TIMESTEP_FS,
        'total_steps': config.NPT_TOTAL_STEPS,
        'target_temperature_k': config.NPT_TEMPERATURE_K,
        'target_pressure_bar': config.NPT_PRESSURE_BAR,
        'ttime_fs': config.NPT_TTIME_FS,
        'pfactor_fs2': config.NPT_PFACTOR_FS2,
        'log_interval_steps': config.NPT_LOG_INTERVAL,
        'terminal_interval_steps': config.NPT_TERMINAL_INTERVAL,
        'checkpoint_interval_steps': config.CHECKPOINT_INTERVAL,
        'scc_tolerance': config.NPT_SCC_TOLERANCE,
        'verbose_logging': config.NPT_VERBOSE,
        'experimental': True,
    }
    result = None

    with managed_settings_snapshot(
        output_dir=output_dir,
        task_name='npt',
        environment=environment,
        task_config=task_config,
        inputs={
            'input_structure': requested_input,
            'restart_from': requested_restart,
        },
        outputs={
            'log_file': log_file,
            'trajectory_file': trajectory_file,
            'structure_file': structure_file,
            'checkpoint_file': checkpoint_file,
        },
        metadata={'source': 'simulation'},
    ) as snapshot:
        input_file = _resolve_input_file(requested_input)
        restart_from = _resolve_restart_file(requested_restart)
        log_mode = 'a' if restart_from else 'w'
        snapshot['inputs'].update(
            {
                'resolved_input_structure': input_file,
                'resolved_restart_from': restart_from,
            }
        )

        logging.basicConfig(
            filename=log_file,
            filemode=log_mode,
            format='%(message)s',
            level=logging.INFO,
            force=True,
        )

        print('=' * 60)
        print('NPT 模拟配置（实验性）')
        print(f'  输入结构:   {input_file}')
        print(f'  输出目录:   {output_dir}')
        print(f'  目标温度:   {config.NPT_TEMPERATURE_K} K')
        print(f'  目标压强:   {config.NPT_PRESSURE_BAR} bar')
        print(f'  时间步长:   {config.NPT_TIMESTEP_FS} fs')
        print(f'  总步数:     {config.NPT_TOTAL_STEPS}  ({config.NPT_TOTAL_STEPS * config.NPT_TIMESTEP_FS / 1000:.3f} ps)')
        print(f'  恒温时间常数: {config.NPT_TTIME_FS} fs')
        print(f'  压强弛豫常数: {config.NPT_PFACTOR_FS2} fs²')
        print(f'  日志间隔:   每 {config.NPT_LOG_INTERVAL} 步（终端每 {config.NPT_TERMINAL_INTERVAL} 步）')
        print(f'  Checkpoint: 每 {config.CHECKPOINT_INTERVAL} 步 -> {checkpoint_file}')
        if restart_from:
            print(f'  续算模式:   从 {restart_from} 恢复')
        print('=' * 60)

        atoms = read(input_file)
        atoms.pbc = config.SYSTEM_PERIODIC

        with working_directory(output_dir):
            calc = create_hybrid_calculator(
                scc_tolerance=config.NPT_SCC_TOLERANCE,
                label=f'{config.DFTB_LABEL}_npt',
                enable_stress=True,
                symbols=atoms.get_chemical_symbols(),
            )
            atoms.calc = calc

            if restart_from:
                restart_step = load_checkpoint(atoms, restart_from)
                print(f'从 checkpoint 恢复，已完成 {restart_step} 步')
            else:
                MaxwellBoltzmannDistribution(atoms, temperature_K=config.NPT_TEMPERATURE_K)
                Stationary(atoms)

            dyn = NPT(
                atoms,
                timestep=config.NPT_TIMESTEP_FS * units.fs,
                temperature_K=config.NPT_TEMPERATURE_K,
                externalstress=config.NPT_PRESSURE_BAR * units.bar,
                ttime=config.NPT_TTIME_FS * units.fs,
                pfactor=config.NPT_PFACTOR_FS2 * units.fs ** 2,
                mask=None,
                trajectory=trajectory_file,
            )

            def log_status():
                step = dyn.get_number_of_steps() + restart_step
                n_atoms = len(atoms)
                temp = atoms.get_temperature()
                stress = atoms.get_stress()
                pressure = -np.mean(stress[:3]) / units.bar
                now = datetime.datetime.now().strftime('%H:%M:%S')
                message = f'Step: {step:6d} | Time: {now} | N: {n_atoms} | P: {pressure:.1f} bar | T: {temp:.2f} K'
                if config.NPT_VERBOSE:
                    volume = atoms.get_volume()
                    epot = atoms.get_potential_energy()
                    ekin = atoms.get_kinetic_energy()
                    etot = epot + ekin
                    message += f' | V: {volume:.3f} Å³ | Etot: {etot:.6f} eV | Epot: {epot:.6f} eV | Ekin: {ekin:.6f} eV'
                logging.info(message)
                if step % config.NPT_TERMINAL_INTERVAL == 0:
                    print(message)

            def save_ckpt():
                step = dyn.get_number_of_steps() + restart_step
                if step > 0 and step % config.CHECKPOINT_INTERVAL == 0:
                    save_checkpoint(atoms, step, checkpoint_file)

            dyn.attach(log_status, interval=config.NPT_LOG_INTERVAL)
            dyn.attach(save_ckpt, interval=config.CHECKPOINT_INTERVAL)

            remaining = max(0, config.NPT_TOTAL_STEPS - restart_step)
            print(f'\n开始 NPT 模拟（目标 T={config.NPT_TEMPERATURE_K} K，P={config.NPT_PRESSURE_BAR} bar，剩余 {remaining} 步）...')
            start_time = time.time()
            dyn.run(remaining)
            elapsed = time.time() - start_time
            write(structure_file, atoms)

        result = {
            'stage': 'npt',
            'success': True,
            'input_file': input_file,
            'output_dir': output_dir,
            'structure_file': structure_file,
            'trajectory_file': trajectory_file,
            'log_file': log_file,
            'checkpoint_file': checkpoint_file,
            'restart_from': restart_from,
            'restart_step': restart_step,
            'elapsed_seconds': elapsed,
            **settings_file_paths(output_dir),
        }
        snapshot['outputs'].update(result)
        snapshot['status'].update({'elapsed_seconds': elapsed, 'restart_step': restart_step})

    print('\n' + '=' * 60)
    print(f'NPT 模拟完成！耗时：{elapsed:.1f} 秒')
    print(f'输出目录：{output_dir}')
    print(f'末态结构：{structure_file}')
    if show_guidance:
        print('下一步：')
        print(f'  python analysis/analyze.py npt {log_file}')
    print('=' * 60)

    return result


def main():
    environment = setup_environment()
    run_npt_stage(environment=environment)


if __name__ == '__main__':
    main()
