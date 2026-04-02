"""
run_anneal.py —— 退火/升降温模拟入口（Langevin 线性控温）

用途：
    运行温度线性变化的 MD 模拟（升温退火或降温淬火）。
    使用 Langevin 恒温器，每步线性插值更新目标温度：
        T(step) = T_start + (T_end - T_start) * step / total_steps
    支持同阶段断点续算（restart_from）与跨阶段接力（handoff_from）。

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python simulation/run_anneal.py

输入：
    config.ANNEAL_INPUT_STRUCTURE

输出目录：
    <project_root>/output/YYYYMMDD/YYYYMMDD_HHMMSS_anneal/
    包含：anneal_info.log、anneal_md.traj、final_anneal.xyz

>>> 用户参数请在 config/config.py 的“退火模拟参数”部分修改 <<<
"""

import argparse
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
    prepare_md_start,
    resolve_path,
    save_checkpoint,
    setup_environment,
    working_directory,
)
from simulation.settings import managed_settings_snapshot, settings_file_paths

_USE_CONFIG_RESTART = object()
_USE_CONFIG_HANDOFF = object()


def _resolve_input_file(input_file):
    resolved = resolve_path(input_file)
    if not os.path.isfile(resolved):
        raise FileNotFoundError(
            f"找不到输入结构文件 '{resolved}'\n"
            '请在 config/config.py 的“退火模拟参数”部分修改 ANNEAL_INPUT_STRUCTURE。'
        )
    return resolved


def _resolve_restart_file(restart_from):
    if not restart_from:
        return None
    resolved = resolve_path(restart_from)
    if not os.path.isfile(resolved):
        raise FileNotFoundError(f"找不到续算 checkpoint 文件 '{resolved}'")
    return resolved


def _resolve_handoff_file(handoff_from):
    if not handoff_from:
        return None
    resolved = resolve_path(handoff_from)
    if not os.path.isfile(resolved):
        raise FileNotFoundError(f"找不到接力 checkpoint 文件 '{resolved}'")
    return resolved


def _default_checkpoint_path(output_dir, checkpoint_file=None):
    filename = checkpoint_basename() if checkpoint_file is None else os.path.basename(checkpoint_file)
    return os.path.join(output_dir, filename)


def _volume_or_zero(atoms):
    try:
        return float(atoms.get_volume())
    except Exception:
        return 0.0


def run_anneal_stage(
    input_file=None,
    output_dir=None,
    restart_from=_USE_CONFIG_RESTART,
    handoff_from=_USE_CONFIG_HANDOFF,
    checkpoint_file=None,
    show_guidance=True,
    environment=None,
):
    from ase import units
    from ase.io import read, write
    from ase.md.langevin import Langevin
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary

    requested_input = input_file or config.ANNEAL_INPUT_STRUCTURE
    if handoff_from is _USE_CONFIG_HANDOFF:
        requested_handoff = config.ANNEAL_HANDOFF_FROM
    else:
        requested_handoff = handoff_from
    if restart_from is _USE_CONFIG_RESTART:
        requested_restart = None if requested_handoff else config.RESTART_FROM
    else:
        requested_restart = restart_from
    output_dir = os.path.abspath(output_dir) if output_dir else create_output_dir('anneal')
    os.makedirs(output_dir, exist_ok=True)
    environment = environment or setup_environment(echo=False)

    log_file = os.path.join(output_dir, config.ANNEAL_LOG_FILE)
    trajectory_file = os.path.join(output_dir, config.ANNEAL_TRAJECTORY_FILE)
    structure_file = os.path.join(output_dir, 'final_anneal.xyz')
    checkpoint_file = _default_checkpoint_path(output_dir, checkpoint_file)
    restart_from = None
    handoff_from = None
    start_mode = 'fresh'
    restart_step = 0
    handoff_source_step = None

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
        'friction_ase_time_units_inverse': config.ANNEAL_FRICTION / units.fs,
        'log_interval_steps': config.ANNEAL_LOG_INTERVAL,
        'terminal_interval_steps': config.ANNEAL_TERMINAL_INTERVAL,
        'checkpoint_interval_steps': config.CHECKPOINT_INTERVAL,
        'scc_tolerance': config.ANNEAL_SCC_TOLERANCE,
        'verbose_logging': config.ANNEAL_VERBOSE,
    }
    result = None

    with managed_settings_snapshot(
        output_dir=output_dir,
        task_name='anneal',
        environment=environment,
        task_config=task_config,
        inputs={
            'input_structure': requested_input,
            'restart_from': requested_restart,
            'handoff_from': requested_handoff,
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
        handoff_from = _resolve_handoff_file(requested_handoff)
        if restart_from and handoff_from:
            raise ValueError('restart_from 和 handoff_from 不能同时设置。')
        start_mode = 'restart' if restart_from else ('handoff' if handoff_from else 'fresh')
        snapshot['inputs'].update(
            {
                'resolved_input_structure': input_file,
                'resolved_restart_from': restart_from,
                'resolved_handoff_from': handoff_from,
            }
        )
        snapshot['status'].update({'start_mode': start_mode})

        logging.basicConfig(
            filename=log_file,
            filemode='a' if start_mode == 'restart' else 'w',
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
        print(f'  Checkpoint: 每 {config.CHECKPOINT_INTERVAL} 步 -> {checkpoint_file}')
        print(f'  SCC 精度:   {config.ANNEAL_SCC_TOLERANCE:.0e}')
        if restart_from:
            print(f'  续算模式:   从 {restart_from} 恢复')
        elif handoff_from:
            print(f'  接力模式:   从 {handoff_from} 接入（当前阶段从 0 步开始）')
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

            start_info = prepare_md_start(atoms, restart_from=restart_from, handoff_from=handoff_from)
            start_mode = start_info['start_mode']
            restart_step = start_info['restart_step']
            handoff_source_step = start_info['handoff_source_step']
            snapshot['status'].update(
                {
                    'start_mode': start_mode,
                    'restart_step': restart_step,
                    'handoff_source_step': handoff_source_step,
                }
            )

            if start_mode == 'restart':
                print(f'从 checkpoint 恢复，已完成 {restart_step} 步')
            elif start_mode == 'handoff':
                print(f'从上游 checkpoint 接力，继承速度/晶胞；上游已完成 {handoff_source_step} 步，当前阶段从 0 步开始')
            else:
                MaxwellBoltzmannDistribution(atoms, temperature_K=t_start)
                Stationary(atoms)

            dyn = Langevin(
                atoms,
                timestep=config.ANNEAL_TIMESTEP_FS * units.fs,
                temperature_K=t_start,
                friction=config.ANNEAL_FRICTION / units.fs,
                trajectory=trajectory_file,
            )

            def log_and_set_temp():
                step = dyn.get_number_of_steps() + restart_step
                frac = step / max(1, total)
                t_target = t_start + (t_end - t_start) * frac
                dyn.set_temperature(temperature_K=t_target)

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

            def save_ckpt():
                step = dyn.get_number_of_steps() + restart_step
                if step > 0 and step % config.CHECKPOINT_INTERVAL == 0:
                    save_checkpoint(atoms, step, checkpoint_file)

            dyn.attach(log_and_set_temp, interval=config.ANNEAL_LOG_INTERVAL)
            dyn.attach(save_ckpt, interval=config.CHECKPOINT_INTERVAL)

            remaining = max(0, total - restart_step)
            print(f'\n开始退火模拟（{direction}：{t_start} → {t_end} K，剩余 {remaining} 步）...')
            start_time = time.time()
            dyn.run(remaining)
            elapsed = time.time() - start_time
            final_step = dyn.get_number_of_steps() + restart_step
            save_checkpoint(atoms, final_step, checkpoint_file)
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
            'checkpoint_file': checkpoint_file,
            'restart_from': restart_from,
            'handoff_from': handoff_from,
            'start_mode': start_mode,
            'restart_step': restart_step,
            'handoff_source_step': handoff_source_step,
            'final_step': final_step,
            'elapsed_seconds': elapsed,
            'final_temperature_k': final_temperature,
            **settings_file_paths(output_dir),
        }
        snapshot['outputs'].update(result)
        snapshot['status'].update(
            {
                'elapsed_seconds': elapsed,
                'restart_step': restart_step,
                'handoff_source_step': handoff_source_step,
                'final_step': final_step,
                'start_mode': start_mode,
            }
        )

    print('\n' + '=' * 60)
    print(f'退火模拟完成！耗时：{elapsed:.1f} 秒')
    print(f'末态温度：{final_temperature:.2f} K（目标：{t_end} K）')
    print(f'输出目录：{output_dir}')
    print(f'日志：{log_file}')
    if show_guidance:
        print('下一步：可将末态结构作为 NVE/NVT/NPT 的输入继续运行。')
    print('=' * 60)
    return result


def _build_arg_parser():
    parser = argparse.ArgumentParser(description='退火/升降温 MD 入口')
    parser.add_argument('--input-file', default=None, help='输入结构文件；默认读取 config.ANNEAL_INPUT_STRUCTURE')
    parser.add_argument(
        '--output-dir',
        default=None,
        help='输出目录；默认自动创建 output/YYYYMMDD/YYYYMMDD_HHMMSS_anneal/',
    )
    parser.add_argument('--restart-from', default=None, help='同一 anneal 阶段的 checkpoint 续跑文件')
    parser.add_argument('--handoff-from', default=None, help='上游阶段 checkpoint；恢复状态但当前 anneal 从 0 步开始')
    parser.add_argument('--checkpoint-file', default=None, help='当前阶段 checkpoint 输出文件名或路径')
    return parser


def main():
    args = _build_arg_parser().parse_args()
    environment = setup_environment()
    try:
        kwargs = {
            'input_file': args.input_file,
            'output_dir': args.output_dir,
            'checkpoint_file': args.checkpoint_file,
            'environment': environment,
        }
        if args.restart_from is not None or args.handoff_from is not None:
            kwargs['restart_from'] = args.restart_from
            kwargs['handoff_from'] = args.handoff_from
        run_anneal_stage(**kwargs)
    except Exception as exc:
        print(f'退火模拟失败：{exc}')
        sys.exit(1)


if __name__ == '__main__':
    main()
