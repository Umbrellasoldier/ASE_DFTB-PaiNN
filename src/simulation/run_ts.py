"""
run_ts.py —— 过渡态搜索入口（Dimer 方法）

用途：
    使用 ASE Dimer 方法在势能面上搜索一阶鞍点（过渡态）。
    输入应为接近过渡态的猜测构型。收敛后输出过渡态结构，
    可接续 run_freq.py 验证（预期恰好 1 个虚频）。

注意：
    - 若 USE_PAINN=True，PaiNN 模型在远离平衡构型处可能不可靠（见下方警告）
    - Dimer 方法的收敛质量依赖初始猜测的精度
    - 收敛标准：最大力分量 < TS_FORCE_CONVERGENCE 且曲率 < 0（一阶鞍点）

参考文献：
    Henkelman & Jonsson, JCP 111, 7010 (1999) — 原始 Dimer 方法
    Heyden, Bell & Keil, JCP 123, 224101 (2005) — 改进旋转算法

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python simulation/run_ts.py [--input-file X] [--output-dir DIR]

>>> 用户参数请在 config/config.py 的"过渡态搜索参数"部分修改 <<<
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
    create_hybrid_calculator,
    create_output_dir,
    resolve_path,
    setup_environment,
    working_directory,
)
from simulation.settings import managed_settings_snapshot, settings_file_paths


def _resolve_input_file(input_file):
    if input_file is None:
        raise FileNotFoundError(
            '未指定输入结构文件。\n'
            '请在 config/config.py 的"过渡态搜索参数"部分设置 TS_INPUT_STRUCTURE，'
            '或通过 --input-file 参数指定。'
        )
    resolved = resolve_path(input_file)
    if not os.path.isfile(resolved):
        raise FileNotFoundError(
            f'输入结构文件不存在：{resolved}\n'
            '请检查 config/config.py 中的 TS_INPUT_STRUCTURE 路径是否正确。'
        )
    return resolved


def run_ts_stage(input_file=None, output_dir=None, show_guidance=True, environment=None):
    from ase.io import read, write
    from ase.mep.dimer import DimerControl, MinModeAtoms, MinModeTranslate
    import numpy as np

    requested_input = input_file or config.TS_INPUT_STRUCTURE
    output_dir = os.path.abspath(output_dir) if output_dir else create_output_dir('ts')
    os.makedirs(output_dir, exist_ok=True)
    environment = environment or setup_environment(echo=False)

    log_file = os.path.join(output_dir, config.TS_LOG_FILE)
    trajectory_file = os.path.join(output_dir, config.TS_TRAJECTORY_FILE)
    structure_file = os.path.join(output_dir, config.TS_OUTPUT_STRUCTURE)
    dimer_log_file = os.path.join(output_dir, config.TS_DIMER_LOG_FILE)
    eigenmode_log_file = os.path.join(output_dir, config.TS_EIGENMODE_LOG_FILE)

    task_config = {
        'method': 'dimer',
        'force_convergence_ev_per_angstrom': config.TS_FORCE_CONVERGENCE,
        'max_steps': config.TS_MAX_STEPS,
        'scc_tolerance': config.TS_SCC_TOLERANCE,
        'dimer_separation': config.TS_DIMER_SEPARATION,
        'initial_eigenmode_method': config.TS_DIMER_INITIAL_EIGENMODE_METHOD,
        'gauss_std': config.TS_DIMER_GAUSS_STD,
        'max_translation': config.TS_DIMER_MAX_TRANSLATION,
        'max_num_rot': config.TS_DIMER_MAX_NUM_ROT,
        'cg_translation': config.TS_DIMER_CG_TRANSLATION,
        'random_seed': config.TS_DIMER_RANDOM_SEED,
        'terminal_interval_steps': config.TS_TERMINAL_INTERVAL,
        'verbose_logging': config.TS_VERBOSE,
    }
    result = None

    with managed_settings_snapshot(
        output_dir=output_dir,
        task_name='ts',
        environment=environment,
        task_config=task_config,
        inputs={'input_structure': requested_input},
        outputs={
            'log_file': log_file,
            'trajectory_file': trajectory_file,
            'structure_file': structure_file,
            'dimer_log_file': dimer_log_file,
            'eigenmode_log_file': eigenmode_log_file,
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

        if config.USE_PAINN:
            print('=' * 60)
            print('警告：USE_PAINN=True')
            print('  PaiNN Delta 模型基于近平衡构型训练，在过渡态几何（远离平衡）')
            print('  处的能量/力修正可能不可靠，可能导致搜索发散或收敛到假极值。')
            print('  建议：先用 USE_PAINN=False（纯 DFTB3+D3）进行 TS 搜索，')
            print('  确认收敛后再将结果与 PaiNN 模型进行单点能验证。')
            print('=' * 60)

        atoms = read(input_file)
        atoms.pbc = config.SYSTEM_PERIODIC

        print('=' * 60)
        print('过渡态搜索配置（Dimer 方法）')
        print(f'  输入结构:      {input_file}')
        print(f'  输出目录:      {output_dir}')
        print(f'  力收敛阈值:    {config.TS_FORCE_CONVERGENCE} eV/Å')
        print(f'  最大步数:      {config.TS_MAX_STEPS}')
        print(f'  SCC 精度:      {config.TS_SCC_TOLERANCE:.0e}')
        print(f'  Dimer 分离距:  {config.TS_DIMER_SEPARATION} Å')
        print(f'  初始模式方法:  {config.TS_DIMER_INITIAL_EIGENMODE_METHOD}')
        print(f'  随机种子:      {config.TS_DIMER_RANDOM_SEED}')
        print(f'  原子数:        {len(atoms)}')
        print('=' * 60)

        elapsed = 0.0
        converged = False
        curvature = 0.0
        n_steps = 0

        with working_directory(output_dir):
            calc = create_hybrid_calculator(
                scc_tolerance=config.TS_SCC_TOLERANCE,
                label=f'{config.DFTB_LABEL}_ts',
                symbols=atoms.get_chemical_symbols(),
            )
            atoms.calc = calc

            control = DimerControl(
                logfile=dimer_log_file,
                eigenmode_logfile=eigenmode_log_file,
                initial_eigenmode_method=config.TS_DIMER_INITIAL_EIGENMODE_METHOD,
                displacement_method=config.TS_DIMER_INITIAL_EIGENMODE_METHOD,
                dimer_separation=config.TS_DIMER_SEPARATION,
                gauss_std=config.TS_DIMER_GAUSS_STD,
                maximum_translation=config.TS_DIMER_MAX_TRANSLATION,
                max_num_rot=config.TS_DIMER_MAX_NUM_ROT,
                cg_translation=config.TS_DIMER_CG_TRANSLATION,
            )

            dimer_atoms = MinModeAtoms(
                atoms,
                control,
                random_seed=config.TS_DIMER_RANDOM_SEED,
            )

            opt = MinModeTranslate(
                dimer_atoms,
                logfile=log_file,
                trajectory=trajectory_file,
            )

            def log_ts():
                step = opt.nsteps
                if step % max(1, config.TS_TERMINAL_INTERVAL) == 0:
                    forces = atoms.get_forces()
                    fmax = float(np.sqrt((forces ** 2).sum(axis=1).max()))
                    curv = dimer_atoms.get_curvature()
                    now = datetime.datetime.now().strftime('%H:%M:%S')
                    message = (
                        f'Step: {step:6d} | Time: {now} | '
                        f'Fmax: {fmax:.6f} eV/Å | Curvature: {curv:.6f}'
                    )
                    if config.TS_VERBOSE:
                        epot = atoms.get_potential_energy()
                        message += f' | Epot: {epot:.6f} eV'
                    logging.info(message)
                    print(message)

            opt.attach(log_ts, interval=1)

            print(f'\n开始 Dimer 过渡态搜索（最大 {config.TS_MAX_STEPS} 步）...')
            start_time = time.time()
            converged = opt.run(fmax=config.TS_FORCE_CONVERGENCE, steps=config.TS_MAX_STEPS)
            elapsed = time.time() - start_time
            curvature = dimer_atoms.get_curvature()
            n_steps = opt.nsteps

        write(structure_file, atoms)

        result = {
            'stage': 'ts',
            'success': bool(converged),
            'converged': bool(converged),
            'input_file': input_file,
            'output_dir': output_dir,
            'structure_file': structure_file,
            'trajectory_file': trajectory_file,
            'log_file': log_file,
            'dimer_log_file': dimer_log_file,
            'eigenmode_log_file': eigenmode_log_file,
            'curvature': float(curvature),
            'n_steps': n_steps,
            'elapsed_seconds': elapsed,
            **settings_file_paths(output_dir),
        }
        snapshot['outputs'].update(result)
        snapshot['status'].update({'elapsed_seconds': elapsed})

    print('\n' + '=' * 60)
    print(f'过渡态搜索完成！耗时：{elapsed:.1f} 秒')
    if converged:
        print(f'  收敛状态：已收敛（{n_steps} 步）')
    else:
        print(f'  收敛状态：未收敛（已达最大步数 {config.TS_MAX_STEPS}）')
    curv_flag = '（负值 = 一阶鞍点 ✓）' if curvature < 0 else '（正值 = 非鞍点，需检查 ✗）'
    print(f'  最终曲率：{curvature:.6f} {curv_flag}')
    print(f'结果已保存至：{structure_file}')
    if show_guidance:
        print(f'下一步：运行 python simulation/run_freq.py --input-file {structure_file}')
        print('  验证虚频数（过渡态预期恰好 1 个虚频）')
        print('  可在 config/config.py 中设置 WORKFLOW_FREQ_MAX_IMAGINARY_MODES = 1')
    print('=' * 60)

    return result


def _build_arg_parser():
    parser = argparse.ArgumentParser(
        description='过渡态搜索入口（ASE Dimer 方法）'
    )
    parser.add_argument(
        '--input-file', default=None,
        help='输入结构文件路径；默认读取 config.TS_INPUT_STRUCTURE',
    )
    parser.add_argument(
        '--output-dir', default=None,
        help='输出目录；默认自动创建 output/YYYYMMDD/YYYYMMDD_HHMMSS_ts/',
    )
    return parser


def main():
    args = _build_arg_parser().parse_args()
    environment = setup_environment()
    run_ts_stage(
        input_file=args.input_file,
        output_dir=args.output_dir,
        environment=environment,
    )


if __name__ == '__main__':
    main()
