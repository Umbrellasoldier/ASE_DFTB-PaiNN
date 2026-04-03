"""
run_irc.py —— 内禀反应坐标（IRC）追踪入口

用途：
    从收敛的过渡态沿虚频本征模方向，使用质量加权最速下降法（MW-SD）
    双向追踪最小能量路径，分别到达产物侧（正向）和反应物侧（反向）。

输入：
    - 收敛的过渡态结构文件（来自 run_ts.py 输出）
    - 虚频本征模方向（来自 Dimer 本征模日志或频率计算 Hessian）

输出：
    - irc_forward.xyz    正向终点（产物侧极小点附近）
    - irc_reverse.xyz    反向终点（反应物侧极小点附近）
    - irc_path.traj      完整 IRC 路径轨迹（反向 + TS + 正向）
    - irc_energies.csv   能量 vs 反应坐标数据
    - irc_info.log       追踪日志

算法：质量加权最速下降法（Mass-Weighted Steepest Descent, MW-SD）
    - 质量加权坐标：q_i = sqrt(m_i) × x_i
    - 在质量加权空间中沿梯度方向以固定步长 IRC_STEP_SIZE 前进
    - 原子坐标更新：Δx_i = -(IRC_STEP_SIZE / sqrt(m_i)) × g_i / |g|_mw
    - 收敛条件：RMS(F) < IRC_FORCE_CONVERGENCE 或 |ΔE| < IRC_ENERGY_CONVERGENCE

注意：
    - 若 USE_PAINN=True，PaiNN 模型在 IRC 路径上的非平衡构型处可能不可靠
    - IRC 步长 IRC_STEP_SIZE 和最大步数 IRC_MAX_STEPS 影响路径精度和计算量
    - structure_file 优先使用正向终点；若仅反向收敛，则交接反向终点

参考文献：
    Gonzalez & Schlegel, JCP 90, 2154 (1989) — GS2 IRC
    Fukui, Acc. Chem. Res. 14, 363 (1981) — IRC 概念

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python simulation/run_irc.py [--input-file X] [--eigenmode-file Y] [--output-dir DIR]

>>> 用户参数请在 config/config.py 的"IRC 参数"部分修改 <<<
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
            '请在 config/config.py 的"IRC 参数"部分设置 IRC_INPUT_STRUCTURE，'
            '或通过 --input-file 参数指定。'
        )
    resolved = resolve_path(input_file)
    if not os.path.isfile(resolved):
        raise FileNotFoundError(
            f'输入结构文件不存在：{resolved}\n'
            '请检查 config/config.py 中的 IRC_INPUT_STRUCTURE 路径是否正确。'
        )
    return resolved


def _load_eigenmode(atoms, eigenmode_source, eigenmode_file, freq_cache_dir):
    """
    加载虚频本征模向量。

    按 eigenmode_source 选择来源：
      'dimer'     — 从 Dimer 本征模日志文件读取
      'frequency' — 从 ASE Vibrations Hessian 缓存提取最负特征值的特征向量
      'auto'      — 依次尝试 dimer 和 frequency，首先成功者被采用

    返回 (eigenmode, source_desc)
      eigenmode: ndarray shape (n_atoms, 3)，已归一化
      source_desc: 字符串，说明来源
    """
    import numpy as np

    def _try_dimer():
        if not eigenmode_file:
            raise FileNotFoundError('IRC_EIGENMODE_FILE 未设置。')
        resolved = resolve_path(eigenmode_file)
        if not os.path.isfile(resolved):
            raise FileNotFoundError(f'Dimer 本征模日志不存在：{resolved}')
        from ase.mep.dimer import read_eigenmode
        mode = read_eigenmode(resolved, index=-1)
        mode = np.array(mode).reshape(-1, 3)
        norm = np.linalg.norm(mode)
        if norm < 1e-10:
            raise ValueError('读取的 Dimer 本征模向量范数为零，文件可能损坏。')
        return mode / norm, f'dimer 本征模日志（{resolved}）'

    def _try_frequency():
        if not freq_cache_dir:
            raise FileNotFoundError('IRC_FREQ_CACHE_DIR 未设置。')
        resolved = resolve_path(freq_cache_dir)
        if not os.path.isdir(resolved):
            raise FileNotFoundError(f'频率缓存目录不存在：{resolved}')
        from ase.vibrations import Vibrations
        # run_freq.py 固定使用 vib 作为 ASE 缓存 basename。
        vib = Vibrations(atoms, name=os.path.join(resolved, 'vib'))
        try:
            hessian = vib.get_vibrations().get_hessian_2d()
        except Exception as exc:
            raise FileNotFoundError(
                f'无法从频率缓存目录重建 Hessian：{exc}\n'
                f'  缓存目录：{resolved}'
            ) from exc
        # 质量加权 Hessian
        masses = atoms.get_masses()
        mass_vec = np.repeat(masses, 3)
        inv_sqrt_m = 1.0 / np.sqrt(mass_vec)
        mw_hessian = hessian * np.outer(inv_sqrt_m, inv_sqrt_m)
        eigenvalues, eigenvectors = np.linalg.eigh(mw_hessian)
        # 最负特征值对应虚频模式
        idx_min = np.argmin(eigenvalues)
        if eigenvalues[idx_min] >= 0:
            raise ValueError(
                f'Hessian 最小特征值 {eigenvalues[idx_min]:.6f} >= 0，'
                '未找到虚频模式。请确认输入结构为真正的过渡态。'
            )
        mode_mw = eigenvectors[:, idx_min]
        # 转换回笛卡尔坐标
        mode = (mode_mw * inv_sqrt_m).reshape(-1, 3)
        norm = np.linalg.norm(mode)
        return mode / norm, f'频率 Hessian 缓存（{resolved}，特征值={eigenvalues[idx_min]:.6f}）'

    if eigenmode_source == 'dimer':
        return _try_dimer()
    if eigenmode_source == 'frequency':
        return _try_frequency()
    # auto: 先 dimer，再 frequency
    errors = []
    for loader, name in [(_try_dimer, 'dimer'), (_try_frequency, 'frequency')]:
        try:
            return loader()
        except Exception as exc:
            errors.append(f'  [{name}] {exc}')
    raise FileNotFoundError(
        'IRC 本征模加载失败（auto 模式两种来源均不可用）：\n' + '\n'.join(errors) + '\n'
        '请设置 IRC_EIGENMODE_FILE（指向 dimer 本征模日志）或 '
        'IRC_FREQ_CACHE_DIR（指向 run_freq.py 输出目录），'
        '或通过 --eigenmode-file 参数指定本征模日志文件。'
    )


def _mass_weighted_step(atoms, step_size):
    """
    在质量加权坐标中沿负梯度方向执行一步最速下降。

    更新 atoms 坐标，返回位移后几何的 (rms_force, energy, delta_x_max)。
    """
    import numpy as np

    forces = atoms.get_forces()
    energy = atoms.get_potential_energy()
    masses = atoms.get_masses()

    # 质量加权梯度：g_i = -F_i / sqrt(m_i)（per component）
    inv_sqrt_m = 1.0 / np.sqrt(masses)
    grad_mw = (-forces * inv_sqrt_m[:, None])  # shape (n_atoms, 3)

    # 质量加权梯度范数
    grad_mw_norm = np.linalg.norm(grad_mw)
    if grad_mw_norm < 1e-10:
        return 0.0, energy, 0.0

    # 归一化质量加权梯度方向
    grad_mw_unit = grad_mw / grad_mw_norm

    # 笛卡尔位移：Δx_i = -step_size * g_unit_mw_i / sqrt(m_i)
    delta_x = -step_size * grad_mw_unit * inv_sqrt_m[:, None]

    atoms.set_positions(atoms.get_positions() + delta_x)

    forces = atoms.get_forces()
    energy = atoms.get_potential_energy()
    rms_force = float(np.sqrt((forces ** 2).mean()))
    delta_x_max = float(np.abs(delta_x).max())
    return rms_force, energy, delta_x_max


def _select_handoff_structure(forward_structure_file, reverse_structure_file, forward_converged, reverse_converged):
    if reverse_converged and not forward_converged:
        return reverse_structure_file
    return forward_structure_file


def _run_one_direction(atoms_start, calc, direction_label, eigenmode, step_size,
                       max_steps, force_conv, energy_conv, initial_displacement,
                       terminal_interval, verbose, log_prefix=''):
    """
    从 TS 沿 eigenmode 方向追踪 IRC。

    步骤：
      1. 沿 eigenmode 方向做初始偏移（离开鞍点）
      2. 迭代质量加权最速下降，直到收敛或达到最大步数

    返回 (atoms_final, traj_frames, energy_records, n_steps, converged)
      traj_frames: list of Atoms（含初始偏移后的第一个点）
      energy_records: list of dict（对应实际保存几何的 step, direction, energy_eV, rms_force, reaction_coordinate）
    """
    import numpy as np

    atoms = atoms_start.copy()
    atoms.calc = calc

    # 初始位移：沿本征模方向偏移，离开鞍点
    atoms.set_positions(atoms.get_positions() + initial_displacement * eigenmode)

    traj_frames = []
    energy_records = []
    converged = False
    n_steps = 0
    reaction_coord = initial_displacement  # 从初始偏移开始累积

    # 计算初始点（偏移后）
    forces_init = atoms.get_forces()
    energy_init = atoms.get_potential_energy()
    rms_init = float(np.sqrt((forces_init ** 2).mean()))
    traj_frames.append(atoms.copy())
    energy_records.append({
        'step': 0,
        'direction': direction_label,
        'energy_eV': float(energy_init),
        'rms_force_eV_per_ang': rms_init,
        'reaction_coordinate': reaction_coord,
    })

    now = datetime.datetime.now().strftime('%H:%M:%S')
    msg = (f'{log_prefix}[{direction_label}] Step:   0 | Time: {now} | '
           f'RMS-F: {rms_init:.6f} eV/Å | S: {reaction_coord:.4f} Å·amu^0.5 | '
           f'E: {energy_init:.6f} eV')
    logging.info(msg)
    print(msg)

    prev_energy = energy_init
    for step in range(1, max_steps + 1):
        rms_force, energy, _delta_x_max = _mass_weighted_step(atoms, step_size)
        reaction_coord += step_size
        n_steps = step

        traj_frames.append(atoms.copy())
        energy_records.append({
            'step': step,
            'direction': direction_label,
            'energy_eV': float(energy),
            'rms_force_eV_per_ang': rms_force,
            'reaction_coordinate': reaction_coord,
        })

        delta_e = abs(energy - prev_energy)

        if step % max(1, terminal_interval) == 0 or step == 1:
            now = datetime.datetime.now().strftime('%H:%M:%S')
            msg = (
                f'{log_prefix}[{direction_label}] Step: {step:3d} | Time: {now} | '
                f'RMS-F: {rms_force:.6f} eV/Å | S: {reaction_coord:.4f} Å·amu^0.5'
            )
            if verbose:
                msg += f' | E: {energy:.6f} eV | ΔE: {delta_e:.2e} eV'
            logging.info(msg)
            print(msg)

        prev_energy = energy

        if rms_force < force_conv:
            converged = True
            now = datetime.datetime.now().strftime('%H:%M:%S')
            msg = (f'{log_prefix}[{direction_label}] 收敛（RMS-F = {rms_force:.6f} < {force_conv}），'
                   f'步数 = {step}，S = {reaction_coord:.4f} Å·amu^0.5')
            logging.info(msg)
            print(msg)
            break

        if delta_e < energy_conv and step > 1:
            converged = True
            now = datetime.datetime.now().strftime('%H:%M:%S')
            msg = (f'{log_prefix}[{direction_label}] 收敛（|ΔE| = {delta_e:.2e} < {energy_conv} eV），'
                   f'步数 = {step}，S = {reaction_coord:.4f} Å·amu^0.5')
            logging.info(msg)
            print(msg)
            break

    if not converged:
        msg = (f'{log_prefix}[{direction_label}] 未收敛（已达最大步数 {max_steps}），'
               f'最终 RMS-F = {rms_force:.6f} eV/Å')
        logging.info(msg)
        print(msg)

    return atoms, traj_frames, energy_records, n_steps, converged


def run_irc_stage(input_file=None, output_dir=None, show_guidance=True, environment=None):
    from ase.io import read, write, Trajectory
    import numpy as np

    requested_input = input_file or config.IRC_INPUT_STRUCTURE
    eigenmode_file = config.IRC_EIGENMODE_FILE
    freq_cache_dir = config.IRC_FREQ_CACHE_DIR

    output_dir = os.path.abspath(output_dir) if output_dir else create_output_dir('irc')
    os.makedirs(output_dir, exist_ok=True)
    environment = environment or setup_environment(echo=False)

    log_file = os.path.join(output_dir, config.IRC_LOG_FILE)
    forward_structure_file = os.path.join(output_dir, config.IRC_FORWARD_STRUCTURE)
    reverse_structure_file = os.path.join(output_dir, config.IRC_REVERSE_STRUCTURE)
    path_trajectory_file = os.path.join(output_dir, config.IRC_PATH_TRAJECTORY)
    energies_file = os.path.join(output_dir, config.IRC_ENERGIES_FILE)

    task_config = {
        'method': 'mass_weighted_steepest_descent',
        'eigenmode_source': config.IRC_EIGENMODE_SOURCE,
        'eigenmode_file': eigenmode_file,
        'freq_cache_dir': freq_cache_dir,
        'scc_tolerance': config.IRC_SCC_TOLERANCE,
        'step_size': config.IRC_STEP_SIZE,
        'max_steps_per_direction': config.IRC_MAX_STEPS,
        'force_convergence_ev_per_ang': config.IRC_FORCE_CONVERGENCE,
        'energy_convergence_ev': config.IRC_ENERGY_CONVERGENCE,
        'initial_displacement_ang': config.IRC_INITIAL_DISPLACEMENT,
        'terminal_interval_steps': config.IRC_TERMINAL_INTERVAL,
        'verbose_logging': config.IRC_VERBOSE,
    }
    result = None

    with managed_settings_snapshot(
        output_dir=output_dir,
        task_name='irc',
        environment=environment,
        task_config=task_config,
        inputs={'input_structure': requested_input},
        outputs={
            'log_file': log_file,
            'forward_structure_file': forward_structure_file,
            'reverse_structure_file': reverse_structure_file,
            'trajectory_file': path_trajectory_file,
            'energies_file': energies_file,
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

        def _log_print(msg):
            """同时输出到终端和日志文件。"""
            logging.info(msg)
            print(msg)

        if config.USE_PAINN:
            _log_print('=' * 60)
            _log_print('警告：USE_PAINN=True')
            _log_print('  PaiNN Delta 模型基于近平衡构型训练，IRC 路径上的中间体')
            _log_print('  可能超出训练分布，能量/力修正可能不可靠，可能导致路径偏离。')
            _log_print('  建议：先用 USE_PAINN=False（纯 DFTB3+D3）进行 IRC 追踪，')
            _log_print('  确认路径合理后再进行单点能验证。')
            _log_print('=' * 60)

        atoms_ts = read(input_file)
        atoms_ts.pbc = config.SYSTEM_PERIODIC
        n_atoms = len(atoms_ts)

        # 加载本征模
        eigenmode, eigenmode_source_desc = _load_eigenmode(
            atoms_ts,
            config.IRC_EIGENMODE_SOURCE,
            eigenmode_file,
            freq_cache_dir,
        )
        snapshot['inputs'].update({'eigenmode_source': eigenmode_source_desc})

        _log_print('=' * 60)
        _log_print('IRC 追踪配置（质量加权最速下降法）')
        _log_print(f'  输入 TS 结构:   {input_file}')
        _log_print(f'  输出目录:       {output_dir}')
        _log_print(f'  本征模来源:     {eigenmode_source_desc}')
        _log_print(f'  步长:           {config.IRC_STEP_SIZE} Å·amu^0.5')
        _log_print(f'  最大步数/方向:  {config.IRC_MAX_STEPS}')
        _log_print(f'  力收敛阈值:     {config.IRC_FORCE_CONVERGENCE} eV/Å（RMS）')
        _log_print(f'  能量收敛阈值:   {config.IRC_ENERGY_CONVERGENCE} eV')
        _log_print(f'  初始偏移:       {config.IRC_INITIAL_DISPLACEMENT} Å')
        _log_print(f'  SCC 精度:       {config.IRC_SCC_TOLERANCE:.0e}')
        _log_print(f'  原子数:         {n_atoms}')
        _log_print('=' * 60)

        elapsed = 0.0
        fwd_steps = rev_steps = 0
        fwd_conv = rev_conv = False
        ts_energy = fwd_energy = rev_energy = 0.0
        fwd_traj = rev_traj = []
        fwd_records = rev_records = []

        with working_directory(output_dir):
            calc = create_hybrid_calculator(
                scc_tolerance=config.IRC_SCC_TOLERANCE,
                label=f'{config.DFTB_LABEL}_irc',
                symbols=atoms_ts.get_chemical_symbols(),
            )

            # TS 点能量（重新计算，作为能量基准）
            atoms_ts_eval = atoms_ts.copy()
            atoms_ts_eval.calc = calc
            ts_energy = float(atoms_ts_eval.get_potential_energy())
            ts_forces = atoms_ts_eval.get_forces()
            ts_rms_force = float(np.sqrt((ts_forces ** 2).mean()))

            _log_print(f'\nTS 点：E = {ts_energy:.6f} eV，RMS-F = {ts_rms_force:.6f} eV/Å')

            start_time = time.time()

            # --- 正向 IRC（+eigenmode） ---
            _log_print('\n--- 正向 IRC（+本征模方向）---')
            logging.info('=== 正向 IRC ===')
            fwd_atoms_final, fwd_traj, fwd_records, fwd_steps, fwd_conv = _run_one_direction(
                atoms_start=atoms_ts,
                calc=calc,
                direction_label='forward',
                eigenmode=eigenmode,
                step_size=config.IRC_STEP_SIZE,
                max_steps=config.IRC_MAX_STEPS,
                force_conv=config.IRC_FORCE_CONVERGENCE,
                energy_conv=config.IRC_ENERGY_CONVERGENCE,
                initial_displacement=config.IRC_INITIAL_DISPLACEMENT,
                terminal_interval=config.IRC_TERMINAL_INTERVAL,
                verbose=config.IRC_VERBOSE,
            )
            fwd_energy = fwd_records[-1]['energy_eV'] if fwd_records else ts_energy

            # --- 反向 IRC（-eigenmode） ---
            _log_print('\n--- 反向 IRC（-本征模方向）---')
            logging.info('=== 反向 IRC ===')
            rev_atoms_final, rev_traj, rev_records, rev_steps, rev_conv = _run_one_direction(
                atoms_start=atoms_ts,
                calc=calc,
                direction_label='reverse',
                eigenmode=-eigenmode,
                step_size=config.IRC_STEP_SIZE,
                max_steps=config.IRC_MAX_STEPS,
                force_conv=config.IRC_FORCE_CONVERGENCE,
                energy_conv=config.IRC_ENERGY_CONVERGENCE,
                initial_displacement=config.IRC_INITIAL_DISPLACEMENT,
                terminal_interval=config.IRC_TERMINAL_INTERVAL,
                verbose=config.IRC_VERBOSE,
            )
            rev_energy = rev_records[-1]['energy_eV'] if rev_records else ts_energy

            elapsed = time.time() - start_time

        # 写出结构文件
        write(forward_structure_file, fwd_atoms_final)
        write(reverse_structure_file, rev_atoms_final)
        handoff_structure_file = _select_handoff_structure(
            forward_structure_file,
            reverse_structure_file,
            fwd_conv,
            rev_conv,
        )

        # 写出完整轨迹（reverse 反转 + TS + forward）
        traj_all = list(reversed(rev_traj)) + [atoms_ts] + fwd_traj
        traj_writer = Trajectory(path_trajectory_file, 'w')
        for frame in traj_all:
            traj_writer.write(frame)
        traj_writer.close()

        # 写出能量 CSV
        # 反向路径：step 为负（从 -rev_steps 到 -1），正向：step 1..fwd_steps，TS：step 0
        csv_rows = []
        for i, rec in enumerate(reversed(rev_records)):
            s = -(len(rev_records) - i)
            csv_rows.append((s, 'reverse', rec['energy_eV'],
                             rec['rms_force_eV_per_ang'],
                             -rec['reaction_coordinate']))
        csv_rows.append((0, 'ts', ts_energy, ts_rms_force, 0.0))
        for rec in fwd_records:
            csv_rows.append((rec['step'], 'forward', rec['energy_eV'],
                             rec['rms_force_eV_per_ang'],
                             rec['reaction_coordinate']))

        with open(energies_file, 'w', encoding='utf-8') as f_csv:
            f_csv.write('step,direction,energy_eV,rms_force_eV_per_ang,reaction_coordinate_ang_amu05\n')
            for row in csv_rows:
                f_csv.write(f'{row[0]},{row[1]},{row[2]:.8f},{row[3]:.8f},{row[4]:.6f}\n')

        result = {
            'stage': 'irc',
            'success': fwd_conv and rev_conv,
            'input_file': input_file,
            'output_dir': output_dir,
            'structure_file': handoff_structure_file,
            'forward_structure': forward_structure_file,
            'reverse_structure': reverse_structure_file,
            'trajectory_file': path_trajectory_file,
            'energies_file': energies_file,
            'log_file': log_file,
            'forward_steps': fwd_steps,
            'reverse_steps': rev_steps,
            'forward_converged': fwd_conv,
            'reverse_converged': rev_conv,
            'ts_energy': ts_energy,
            'forward_energy': fwd_energy,
            'reverse_energy': rev_energy,
            'energy_barrier_forward_eV': ts_energy - fwd_energy,
            'energy_barrier_reverse_eV': ts_energy - rev_energy,
            'elapsed_seconds': elapsed,
            **settings_file_paths(output_dir),
        }
        snapshot['outputs'].update(result)
        snapshot['status'].update({'elapsed_seconds': elapsed})

    def _log(msg):
        logging.info(msg)
        print(msg)

    _log('\n' + '=' * 60)
    _log(f'IRC 追踪完成！耗时：{elapsed:.1f} 秒')
    fwd_status = '已收敛' if fwd_conv else '未收敛（达最大步数）'
    rev_status = '已收敛' if rev_conv else '未收敛（达最大步数）'
    _log(f'  正向（产物侧）：{fwd_steps} 步，{fwd_status}')
    _log(f'  反向（反应物侧）：{rev_steps} 步，{rev_status}')
    _log(f'  TS 能量：{ts_energy:.6f} eV')
    _log(f'  正向能垒：{ts_energy - fwd_energy:.4f} eV（TS → 产物）')
    _log(f'  反向能垒：{ts_energy - rev_energy:.4f} eV（TS → 反应物）')
    _log(f'结果已保存至：{output_dir}')
    if show_guidance:
        _log('下一步：')
        _log(f'  查看能量曲线：python analysis/irc.py {energies_file}')
        _log(f'  正向终点结构（产物）：{forward_structure_file}')
        _log(f'  反向终点结构（反应物）：{reverse_structure_file}')
    _log('=' * 60)

    return result


def _build_arg_parser():
    parser = argparse.ArgumentParser(
        description='IRC 追踪入口（质量加权最速下降法）'
    )
    parser.add_argument(
        '--input-file', default=None,
        help='输入 TS 结构文件路径；默认读取 config.IRC_INPUT_STRUCTURE',
    )
    parser.add_argument(
        '--output-dir', default=None,
        help='输出目录；默认自动创建 output/YYYYMMDD/YYYYMMDD_HHMMSS_irc/',
    )
    parser.add_argument(
        '--eigenmode-file', default=None,
        help='Dimer 本征模日志文件路径（覆盖 config.IRC_EIGENMODE_FILE）',
    )
    return parser


def main():
    args = _build_arg_parser().parse_args()
    environment = setup_environment()
    # CLI --eigenmode-file 参数覆盖 config 设置
    if args.eigenmode_file is not None:
        config.IRC_EIGENMODE_FILE = args.eigenmode_file
    run_irc_stage(
        input_file=args.input_file,
        output_dir=args.output_dir,
        environment=environment,
    )


if __name__ == '__main__':
    main()
