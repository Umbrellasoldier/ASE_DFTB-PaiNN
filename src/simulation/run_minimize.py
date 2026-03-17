"""
run_minimize.py —— 几何优化入口

用途：
    对给定结构进行力场几何优化（DFTB3+D3 + PaiNN Delta），
    将优化后的结构保存为 optimized_structure.xyz，供后续 MD 或工作流使用。

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python simulation/run_minimize.py

>>> 用户参数请在 config/config.py 的“几何优化参数”部分修改 <<<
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
from simulation.calculators import create_hybrid_calculator, create_output_dir, resolve_path, setup_environment, working_directory
from simulation.settings import managed_settings_snapshot, settings_file_paths


def _resolve_input_file(input_file):
    resolved = resolve_path(input_file)
    if not os.path.isfile(resolved):
        raise FileNotFoundError(
            f"找不到输入结构文件 '{resolved}'\n"
            '请将结构文件放置在 src/ 目录下，或在 config/config.py 的“几何优化参数”部分修改 MINIMIZE_INPUT_STRUCTURE。'
        )
    return resolved


def run_minimize_stage(input_file=None, output_dir=None, show_guidance=True, environment=None):
    from ase.io import read, write
    import numpy as np

    requested_input = input_file or config.MINIMIZE_INPUT_STRUCTURE
    output_dir = os.path.abspath(output_dir) if output_dir else create_output_dir('minimize')
    os.makedirs(output_dir, exist_ok=True)
    environment = environment or setup_environment(echo=False)

    log_file = os.path.join(output_dir, config.MINIMIZE_LOG_FILE)
    trajectory_file = os.path.join(output_dir, config.MINIMIZE_TRAJECTORY_FILE)
    structure_file = os.path.join(output_dir, config.MINIMIZE_OUTPUT_STRUCTURE)
    task_config = {
        'optimizer': config.MINIMIZE_OPTIMIZER,
        'force_convergence_ev_per_angstrom': config.MINIMIZE_FORCE_CONVERGENCE,
        'scc_tolerance': config.MINIMIZE_SCC_TOLERANCE,
        'log_interval_steps': config.MINIMIZE_LOG_INTERVAL,
        'terminal_interval_steps': config.MINIMIZE_TERMINAL_INTERVAL,
        'verbose_logging': config.MINIMIZE_VERBOSE,
    }
    result = None

    with managed_settings_snapshot(
        output_dir=output_dir,
        task_name='minimize',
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
        print('几何优化配置')
        print(f'  输入结构:   {input_file}')
        print(f'  输出目录:   {output_dir}')
        print(f'  力收敛阈值: {config.MINIMIZE_FORCE_CONVERGENCE} eV/Å')
        print(f'  优化器:     {config.MINIMIZE_OPTIMIZER}')
        print(f'  SCC 精度:   {config.MINIMIZE_SCC_TOLERANCE:.0e}')
        print(f'  日志文件:   {log_file}（每 {config.MINIMIZE_LOG_INTERVAL} 步记录）')
        print('=' * 60)

        atoms = read(input_file)
        atoms.pbc = config.SYSTEM_PERIODIC

        with working_directory(output_dir):
            calc = create_hybrid_calculator(
                scc_tolerance=config.MINIMIZE_SCC_TOLERANCE,
                label=config.DFTB_LABEL,
                symbols=atoms.get_chemical_symbols(),
            )
            atoms.calc = calc

            if config.MINIMIZE_OPTIMIZER == 'LBFGS':
                from ase.optimize import LBFGS
                optimizer = LBFGS(atoms, trajectory=trajectory_file)
            else:
                from ase.optimize import BFGS
                optimizer = BFGS(atoms, trajectory=trajectory_file)

            def log_minimize():
                step = optimizer.nsteps
                forces = atoms.get_forces()
                fmax = float(np.sqrt((forces ** 2).sum(axis=1).max()))
                now = datetime.datetime.now().strftime('%H:%M:%S')
                message = f'Step: {step:6d} | Time: {now} | Fmax: {fmax:.6f} eV/Å'
                if config.MINIMIZE_VERBOSE:
                    epot = atoms.get_potential_energy()
                    message += f' | Epot: {epot:.6f} eV'
                logging.info(message)
                if step % max(1, config.MINIMIZE_TERMINAL_INTERVAL) == 0:
                    print(message)

            optimizer.attach(log_minimize, interval=config.MINIMIZE_LOG_INTERVAL)

            print(f"\n开始几何优化（{config.MINIMIZE_OPTIMIZER}）...")
            start_time = time.time()
            optimizer.run(fmax=config.MINIMIZE_FORCE_CONVERGENCE)
            elapsed = time.time() - start_time
            write(structure_file, atoms)

        result = {
            'stage': 'minimize',
            'success': True,
            'input_file': input_file,
            'output_dir': output_dir,
            'structure_file': structure_file,
            'trajectory_file': trajectory_file,
            'log_file': log_file,
            'elapsed_seconds': elapsed,
            'optimizer': config.MINIMIZE_OPTIMIZER,
            **settings_file_paths(output_dir),
        }
        snapshot['outputs'].update(result)
        snapshot['status'].update({'elapsed_seconds': elapsed})

    print('\n' + '=' * 60)
    print(f'优化完成！耗时：{elapsed:.1f} 秒')
    print(f'结果已保存至：{structure_file}')
    if show_guidance:
        print('下一步：运行 python simulation/run_nve.py 进行 NVE 验证')
        print(f'  （请在 config/config.py 中将 NVE_INPUT_STRUCTURE 更新为 {structure_file}）')
    print('=' * 60)

    return result


def main():
    environment = setup_environment()
    run_minimize_stage(environment=environment)


if __name__ == '__main__':
    main()
