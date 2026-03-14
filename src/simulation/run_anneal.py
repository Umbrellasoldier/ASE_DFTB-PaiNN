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
    create_hybrid_calculator,
    create_output_dir,
    resolve_path,
    setup_environment,
    working_directory,
)
from simulation.settings import managed_settings_snapshot, settings_file_paths


def _resolve_input_file(input_file):
    resolved = resolve_path(input_file)
    if not os.path.isfile(resolved):
        raise FileNotFoundError(
            f"找不到输入结构文件 '{resolved}'\n"
            '请在 config/config.py 第11部分修改 ANNEAL_INPUT_STRUCTURE 路径。'
        )
    return resolved


def _volume_or_zero(atoms):
    try:
        return float(atoms.get_volume())
    except Exception:
        return 0.0


def run_anneal_stage(input_file=None, output_dir=None, show_guidance=True, environment=None):
    from ase import units
    from ase.io import read, write
    from ase.md.langevin import Langevin
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary

    requested_input = input_file or config.ANNEAL_INPUT_STRUCTURE
    output_dir = os.path.abspath(output_dir) if output_dir else create_output_dir('anneal')
    os.makedirs(output_dir, exist_ok=True)
    environment = environment or setup_environment(echo=False)

    log_file = os.path.join(output_dir, config.ANNEAL_LOG_FILE)
    trajectory_file = os.path.join(output_dir, config.ANNEAL_TRAJECTORY_FILE)
    structure_file = os.path.join(output_dir, 'final_anneal.xyz')

    t_start = config.ANNEAL_T_START_K
    t_end = config.ANNEAL_T_END_K
    total = config.ANNEAL_TOTAL_STEPS
    direction = '升温' if t_end > t_start else '降温'
    task_config = {
        'start_temperature_k': t_start,
        'end_temperature_k': t_end,
        'direction': direction,
        'timestep_fs': config.ANNEAL_TIMESTEP_FS,
        'total_steps': total,
        'friction_per_fs': config.ANNEAL_FRICTION,
        'log_interval_steps': config.ANNEAL_LOG_INTERVAL,
        'terminal_interval_steps': config.ANNEAL_TERMINAL_INTERVAL,
        'scc_tolerance': config.ANNEAL_SCC_TOLERANCE,
        'verbose_logging': config.ANNEAL_VERBOSE,
    }
    result = None

    with managed_settings_snapshot(
        output_dir=output_dir,
        task_name='anneal',
        environment=environment,
        task_config=task_config,
        inputs={'input_structure': requested_input},
        outputs={
            'log_file': log_file,
            'trajectory_file': trajectory_file,
            'structure_file': structure_file,
        },
        metadata={'source': 'simulation'},
    ) as snapshot:
        input_file = _resolve_input_file(requested_input)
        snapshot['inputs'].update({'resolved_input_structure': input_file})

        logging.basicConfig(
            filename=log_file,
            filemode='w',
            format='%(message)s',
            level=logging.INFO,
            force=True,
        )

        print('=' * 60)
        print(f'退火模拟配置（{direction}：{t_start} K → {t_end} K）')
        print(f'  输入结构:   {input_file}')
        print(f'  输出目录:   {output_dir}')
        print(f'  起始温度:   {t_start} K')
        print(f'  目标温度:   {t_end} K')
        print(f'  时间步长:   {config.ANNEAL_TIMESTEP_FS} fs')
        print(f'  总步数:     {total}  ({total * config.ANNEAL_TIMESTEP_FS / 1000:.3f} ps)')
        print(f'  摩擦系数:   {config.ANNEAL_FRICTION} /fs')
        print(f'  日志间隔:   每 {config.ANNEAL_LOG_INTERVAL} 步（终端每 {config.ANNEAL_TERMINAL_INTERVAL} 步）')
        print(f'  SCC 精度:   {config.ANNEAL_SCC_TOLERANCE:.0e}')
        print('=' * 60)

        atoms = read(input_file)
        atoms.pbc = config.SYSTEM_PERIODIC

        with working_directory(output_dir):
            calc = create_hybrid_calculator(
                scc_tolerance=config.ANNEAL_SCC_TOLERANCE,
                label=f'{config.DFTB_LABEL}_anneal',
                symbols=atoms.get_chemical_symbols(),
            )
            atoms.calc = calc

            MaxwellBoltzmannDistribution(atoms, temperature_K=t_start)
            Stationary(atoms)

            dyn = Langevin(
                atoms,
                timestep=config.ANNEAL_TIMESTEP_FS * units.fs,
                temperature_K=t_start,
                friction=config.ANNEAL_FRICTION,
                trajectory=trajectory_file,
            )

            def log_and_set_temp():
                step = dyn.get_number_of_steps()
                frac = step / max(1, total)
                t_target = t_start + (t_end - t_start) * frac
                dyn.set_temperature(Temperature=t_target * units.kB)

                n_atoms = len(atoms)
                volume = _volume_or_zero(atoms)
                temp = atoms.get_temperature()
                now = datetime.datetime.now().strftime('%H:%M:%S')
                message = (
                    f'Step: {step:6d} | Time: {now} | N: {n_atoms} | '
                    f'V: {volume:.3f} Å³ | T: {temp:.2f} K | T_target: {t_target:.1f} K'
                )
                if config.ANNEAL_VERBOSE:
                    epot = atoms.get_potential_energy()
                    ekin = atoms.get_kinetic_energy()
                    etot = epot + ekin
                    message += f' | Etot: {etot:.6f} eV | Epot: {epot:.6f} eV | Ekin: {ekin:.6f} eV'
                logging.info(message)
                if step % config.ANNEAL_TERMINAL_INTERVAL == 0:
                    print(message)

            dyn.attach(log_and_set_temp, interval=config.ANNEAL_LOG_INTERVAL)

            print(f'\n开始退火模拟（{direction}：{t_start} → {t_end} K，共 {total} 步）...')
            start_time = time.time()
            dyn.run(total)
            elapsed = time.time() - start_time
            write(structure_file, atoms)

        final_temperature = float(atoms.get_temperature())
        result = {
            'stage': 'anneal',
            'success': True,
            'input_file': input_file,
            'output_dir': output_dir,
            'structure_file': structure_file,
            'trajectory_file': trajectory_file,
            'log_file': log_file,
            'elapsed_seconds': elapsed,
            'final_temperature_k': final_temperature,
            **settings_file_paths(output_dir),
        }
        snapshot['outputs'].update(result)
        snapshot['status'].update({'elapsed_seconds': elapsed})

    print('\n' + '=' * 60)
    print(f'退火模拟完成！耗时：{elapsed:.1f} 秒')
    print(f'末态温度：{final_temperature:.2f} K（目标：{t_end} K）')
    print(f'输出目录：{output_dir}')
    print(f'日志：{log_file}')
    if show_guidance:
        print('下一步：可将末态结构作为 NVE/NVT/NPT 的输入继续运行。')
    print('=' * 60)
    return result


def main():
    environment = setup_environment()
    try:
        run_anneal_stage(environment=environment)
    except Exception as exc:
        print(f'退火模拟失败：{exc}')
        sys.exit(1)


if __name__ == '__main__':
    main()
