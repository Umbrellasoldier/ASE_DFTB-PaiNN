"""
run_npt.py —— NPT 等温等压 MD 入口（实验性功能）

用途：
    运行 NPT MD 模拟，允许体积随压强弛豫。
    【警告】当前 PaiNN Delta 模型未训练应力数据，结果在物理上不可靠。
    支持同阶段断点续算（restart_from）与跨阶段接力（handoff_from）。

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python simulation/run_npt.py

>>> 用户参数请在 config/config.py 的“NPT 参数”部分修改 <<<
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
            '请先运行 python simulation/run_minimize.py，或在 config/config.py 的“NPT 参数”部分修改 NPT_INPUT_STRUCTURE。'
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


def run_npt_stage(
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
    if handoff_from is _USE_CONFIG_HANDOFF:
        requested_handoff = config.NPT_HANDOFF_FROM
    else:
        requested_handoff = handoff_from
    if restart_from is _USE_CONFIG_RESTART:
        requested_restart = None if requested_handoff else config.RESTART_FROM
    else:
        requested_restart = restart_from
    output_dir = os.path.abspath(output_dir) if output_dir else create_output_dir('npt')
    os.makedirs(output_dir, exist_ok=True)
    environment = environment or setup_environment(echo=False)

    checkpoint_file = _default_checkpoint_path(output_dir, checkpoint_file)
    restart_from = None
    handoff_from = None
    start_mode = 'fresh'
    restart_step = 0
    handoff_source_step = None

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
        log_mode = 'a' if start_mode == 'restart' else 'w'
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
        elif handoff_from:
            print(f'  接力模式:   从 {handoff_from} 接入（当前阶段从 0 步开始）')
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
            final_step = dyn.get_number_of_steps() + restart_step
            save_checkpoint(atoms, final_step, checkpoint_file)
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
            'handoff_from': handoff_from,
            'start_mode': start_mode,
            'restart_step': restart_step,
            'handoff_source_step': handoff_source_step,
            'final_step': final_step,
            'elapsed_seconds': elapsed,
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
    print(f'NPT 模拟完成！耗时：{elapsed:.1f} 秒')
    print(f'输出目录：{output_dir}')
    print(f'末态结构：{structure_file}')
    if show_guidance:
        print('下一步：')
        print(f'  python analysis/analyze.py npt {log_file}')
    print('=' * 60)

    return result


def _build_arg_parser():
    parser = argparse.ArgumentParser(description='NPT 等温等压 MD 入口（实验性）')
    parser.add_argument('--input-file', default=None, help='输入结构文件；默认读取 config.NPT_INPUT_STRUCTURE')
    parser.add_argument(
        '--output-dir',
        default=None,
        help='输出目录；默认自动创建 output/YYYYMMDD/YYYYMMDD_HHMMSS_npt/',
    )
    parser.add_argument('--restart-from', default=None, help='同一 NPT 阶段的 checkpoint 续跑文件')
    parser.add_argument('--handoff-from', default=None, help='上游阶段 checkpoint；恢复状态但当前 NPT 从 0 步开始')
    parser.add_argument('--checkpoint-file', default=None, help='当前阶段 checkpoint 输出文件名或路径')
    return parser


def main():
    args = _build_arg_parser().parse_args()
    environment = setup_environment()
    kwargs = {
        'input_file': args.input_file,
        'output_dir': args.output_dir,
        'checkpoint_file': args.checkpoint_file,
        'environment': environment,
    }
    if args.restart_from is not None or args.handoff_from is not None:
        kwargs['restart_from'] = args.restart_from
        kwargs['handoff_from'] = args.handoff_from
    run_npt_stage(**kwargs)


if __name__ == '__main__':
    main()
