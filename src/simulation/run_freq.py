"""
run_freq.py —— 频率计算入口（有限差分 Hessian）

用途：
    对已优化结构进行有限差分 Hessian 矩阵计算（FREQ_NFREE × 3N 次力评估），
    对角化得到振动频率（cm⁻¹）和简正模式，可选计算热力学量（ZPE、亥姆霍兹自由能）。
    输入结构必须已充分优化（建议 Fmax < 0.01 eV/Å，至少 < 0.05 eV/Å）。

注意：
    - 若 USE_PAINN=True，建议输入结构处于 PaiNN 模型的训练域内（近平衡构型）
    - 若 SYSTEM_PERIODIC=True（周期盒），频率为 Γ 点近似，不含声子色散
    - 计算中途中断后，ASE 自动从已有缓存续算，无需手动设置 checkpoint

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python simulation/run_freq.py [--input-file X] [--output-dir DIR]

>>> 用户参数请在 config/config.py 的"频率计算参数"部分修改 <<<
"""

import argparse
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
            '请在 config/config.py 的"频率计算参数"部分设置 FREQ_INPUT_STRUCTURE，'
            '或通过 --input-file 参数指定。'
        )
    resolved = resolve_path(input_file)
    if not os.path.isfile(resolved):
        raise FileNotFoundError(
            f"找不到输入结构文件 '{resolved}'\n"
            '请先运行 run_minimize.py，或在 config/config.py 的"频率计算参数"部分修改 FREQ_INPUT_STRUCTURE，'
            '或通过 --input-file 参数指定。'
        )
    return resolved


def _frequencies_to_signed_cm1(freqs_complex):
    """
    将 ASE vib.get_frequencies() 返回的复数 cm⁻¹ 数组转换为带符号实数数组。

    约定：
        实频（imag ≈ 0）→ 保持正值
        虚频（imag > 0）→ 转换为负值（-abs(imag)）

    这是振动谱分析的行业惯例，虚频以负数表示。
    """
    import numpy as np
    result = np.zeros(len(freqs_complex))
    for i, freq in enumerate(freqs_complex):
        if abs(freq.imag) > 1e-8:
            result[i] = -abs(freq.imag)
        else:
            result[i] = freq.real
    return result


def _compute_thermochemistry(vib, atoms, temperature_k, threshold_mev, log_file):
    """
    可选热力学量计算（HarmonicThermo）。

    注意：
        - 若 SYSTEM_PERIODIC=True，此函数返回空 dict（周期体系热力学无意义）
        - 过滤近零模式（平动/转动），阈值由 threshold_mev 控制
    """
    from ase.thermochemistry import HarmonicThermo

    if config.SYSTEM_PERIODIC:
        msg = '警告：SYSTEM_PERIODIC=True，HarmonicThermo 对周期体系无物理意义，跳过热力学计算。'
        print(msg)
        logging.warning(msg)
        return {}

    energies_complex = vib.get_energies()
    threshold_ev = threshold_mev * 1e-3
    energies_filtered = [e for e in energies_complex if abs(e) > threshold_ev]
    n_zero_filtered = len(energies_complex) - len(energies_filtered)

    pot_energy = atoms.get_potential_energy()
    thermo = HarmonicThermo(
        vib_energies=energies_filtered,
        potentialenergy=pot_energy,
    )

    zpe = thermo.get_ZPE_correction()
    internal_energy = thermo.get_internal_energy(temperature=temperature_k, verbose=False)
    entropy = thermo.get_entropy(temperature=temperature_k, verbose=False)
    helmholtz = thermo.get_helmholtz_energy(temperature=temperature_k, verbose=False)

    lines = [
        f'\n热力学性质（T = {temperature_k} K，过滤 {n_zero_filtered} 个近零模式）：',
        f'  ZPE = {zpe:.4f} eV',
        f'  U   = {internal_energy:.4f} eV',
        f'  T·S = {entropy * temperature_k:.4f} eV',
        f'  F   = {helmholtz:.4f} eV（亥姆霍兹自由能）',
    ]
    for line in lines:
        print(line)
        logging.info(line)

    return {
        'thermo_temperature_k': temperature_k,
        'zpe_ev': float(zpe),
        'internal_energy_ev': float(internal_energy),
        'entropy_ev_per_k': float(entropy),
        'helmholtz_energy_ev': float(helmholtz),
        'n_zero_modes_filtered': n_zero_filtered,
    }


def run_freq_stage(input_file=None, output_dir=None, show_guidance=True, environment=None):
    from ase.io import read
    from ase.vibrations import Vibrations
    import numpy as np

    requested_input = input_file or config.FREQ_INPUT_STRUCTURE
    output_dir = os.path.abspath(output_dir) if output_dir else create_output_dir('freq')
    os.makedirs(output_dir, exist_ok=True)
    environment = environment or setup_environment(echo=False)

    log_file = os.path.join(output_dir, config.FREQ_LOG_FILE)
    csv_file = os.path.join(output_dir, config.FREQ_OUTPUT_CSV)

    task_config = {
        'delta_angstrom': config.FREQ_DELTA,
        'nfree': config.FREQ_NFREE,
        'scc_tolerance': config.FREQ_SCC_TOLERANCE,
        'enable_thermo': config.FREQ_ENABLE_THERMO,
        'thermo_temperature_k': config.FREQ_THERMO_TEMPERATURE_K,
        'zero_mode_threshold_mev': config.FREQ_ZERO_MODE_THRESHOLD_MEV,
    }
    result = None

    with managed_settings_snapshot(
        output_dir=output_dir,
        task_name='freq',
        environment=environment,
        task_config=task_config,
        inputs={'input_structure': requested_input},
        outputs={
            'log_file': log_file,
            'csv_file': csv_file,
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

        atoms = read(input_file)
        atoms.pbc = config.SYSTEM_PERIODIC
        n_atoms = len(atoms)
        n_dof = 3 * n_atoms
        n_displacements = config.FREQ_NFREE * n_dof

        print('=' * 60)
        print('频率计算配置')
        print(f'  输入结构:   {input_file}')
        print(f'  输出目录:   {output_dir}')
        print(f'  原子数:     {n_atoms}，自由度：{n_dof}，力评估次数：{n_displacements}')
        print(f'  位移步长:   {config.FREQ_DELTA} Å  （nfree={config.FREQ_NFREE}）')
        print(f'  SCC 精度:   {config.FREQ_SCC_TOLERANCE:.0e}')
        print(f'  热力学:     {"开启" if config.FREQ_ENABLE_THERMO else "关闭"}')
        print(f'  PBC:        {"是（Γ 点近似，无声子色散）" if config.SYSTEM_PERIODIC else "否（分子/真空）"}')
        print('=' * 60)

        if config.SYSTEM_PERIODIC:
            logging.info('注意：SYSTEM_PERIODIC=True，频率为 Γ 点近似，不含声子色散。')

        elapsed = 0.0
        n_imaginary = 0
        thermo_result = {}

        with working_directory(output_dir):
            calc = create_hybrid_calculator(
                scc_tolerance=config.FREQ_SCC_TOLERANCE,
                label=f'{config.DFTB_LABEL}_freq',
                symbols=atoms.get_chemical_symbols(),
            )
            atoms.calc = calc

            vib = Vibrations(atoms, name='vib', delta=config.FREQ_DELTA, nfree=config.FREQ_NFREE)

            print(f'\n开始有限差分频率计算（{n_displacements} 次力评估）...')
            print('（中断后重启可自动从已完成的位移续算）')
            start_time = time.time()
            vib.run()
            elapsed = time.time() - start_time

            freqs_complex = vib.get_frequencies()
            freqs_signed = _frequencies_to_signed_cm1(freqs_complex)
            imag_threshold = config.FREQ_IMAGINARY_THRESHOLD_CM1
            n_imaginary = int(np.sum(freqs_signed < -imag_threshold))

            vib.summary(log=log_file)
            vib.summary()

        data = np.column_stack([
            np.arange(len(freqs_signed)),
            freqs_signed,
            (freqs_signed < -imag_threshold).astype(int),
        ])
        np.savetxt(
            csv_file, data,
            header='mode_index,frequency_cm1,is_imaginary',
            delimiter=',',
            comments='',
            fmt=['%d', '%.4f', '%d'],
        )
        print(f'\n已保存频率数据：{csv_file}')

        if config.FREQ_ENABLE_THERMO:
            try:
                thermo_result = _compute_thermochemistry(
                    vib, atoms,
                    config.FREQ_THERMO_TEMPERATURE_K,
                    config.FREQ_ZERO_MODE_THRESHOLD_MEV,
                    log_file,
                )
            except Exception as exc:
                msg = f'警告：热力学性质计算失败：{exc}'
                print(msg)
                logging.warning(msg)

        result = {
            'stage': 'freq',
            'success': True,
            'input_file': input_file,
            'output_dir': output_dir,
            'log_file': log_file,
            'csv_file': csv_file,
            'n_atoms': n_atoms,
            'n_modes': n_dof,
            'n_imaginary_modes': n_imaginary,
            'elapsed_seconds': elapsed,
            **thermo_result,
            **settings_file_paths(output_dir),
        }
        snapshot['outputs'].update(result)
        snapshot['status'].update({
            'elapsed_seconds': elapsed,
            'n_imaginary_modes': n_imaginary,
        })

    print('\n' + '=' * 60)
    print(f'频率计算完成！耗时：{elapsed:.1f} 秒')
    print(f'  总模式数：{n_dof}，虚频数：{n_imaginary}（阈值 |freq| > {config.FREQ_IMAGINARY_THRESHOLD_CM1:.0f} cm⁻¹）')
    if n_imaginary > 6:
        print('  警告：虚频数 > 6，结构可能未充分优化或为过渡态！')
    elif n_imaginary > 0:
        print(f'  注意：{n_imaginary} 个虚频（绝对值 > {config.FREQ_IMAGINARY_THRESHOLD_CM1:.0f} cm⁻¹，已过滤数值噪声）。')
    print(f'结果已保存至：{output_dir}')
    if show_guidance:
        print(f'下一步：python analysis/freq.py {csv_file}')
    print('=' * 60)

    return result


def _build_arg_parser():
    parser = argparse.ArgumentParser(
        description='频率计算入口（有限差分 Hessian，基于 ASE Vibrations）'
    )
    parser.add_argument(
        '--input-file', default=None,
        help='输入结构文件路径；默认读取 config.FREQ_INPUT_STRUCTURE',
    )
    parser.add_argument(
        '--output-dir', default=None,
        help='输出目录；默认自动创建 output/YYYYMMDD/YYYYMMDD_HHMMSS_freq/',
    )
    return parser


def main():
    args = _build_arg_parser().parse_args()
    environment = setup_environment()
    run_freq_stage(
        input_file=args.input_file,
        output_dir=args.output_dir,
        environment=environment,
    )


if __name__ == '__main__':
    main()
