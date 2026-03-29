import argparse
import datetime
import logging
import os
import sys
import time
from pathlib import Path

import numpy as np
import torch
from ase import units
from ase.io import read, write
from ase.md.npt import NPT
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
from schnetpack.interfaces.ase_interface import SpkCalculator
import schnetpack.transform as trn


THIS_FILE = Path(__file__).resolve()
PROJECT_ROOT = THIS_FILE.parents[3]
SRC_DIR = PROJECT_ROOT / 'src'
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from simulation.calculators import create_output_dir, prepare_md_start, save_checkpoint
from simulation.settings import managed_settings_snapshot, settings_file_paths


RUNS_DIR = THIS_FILE.parent / 'runs'

DEFAULT_MODEL_FILE = Path(
    '/home/caoxiangyu/delta_painn_lammps/train_stress_0122/dset_2000_direct/best_inference_model'
)
DEFAULT_INPUT_FILE = Path(
    '/home/caoxiangyu/delta_painn_lammps/ase_painn/output/20260315_204624_nvt/final_nvt.xyz'
)
DEFAULT_HANDOFF_FILE = Path(
    '/home/caoxiangyu/delta_painn_lammps/ase_painn/output/20260315_204624_nvt/checkpoint.pkl'
)

TARGET_TEMPERATURE_K = 300.0
TARGET_PRESSURE_BAR = 1.01325
TIMESTEP_FS = 0.05
TOTAL_STEPS = 100000
TTIME_FS = 200.0
PFACTOR_FS2 = 50000.0
LOG_INTERVAL_STEPS = 10
TERMINAL_INTERVAL_STEPS = 100
CHECKPOINT_INTERVAL_STEPS = 500
TORCH_NUM_THREADS = 4
PAINN_CUTOFF_ANGSTROM = 5.0
ENERGY_KEY = 'energy_high'
FORCE_KEY = 'forces_high'
STRESS_KEY = 'stress'

TASK_NAME = 'pure_painn_handoff_npt'
LOG_FILE_NAME = 'info.log'
TRAJECTORY_FILE_NAME = 'md_npt.traj'
STRUCTURE_FILE_NAME = 'final_npt.xyz'
CHECKPOINT_FILE_NAME = 'checkpoint.pkl'


def _resolve_existing_file(path_value, label):
    resolved = Path(path_value).expanduser().resolve()
    if not resolved.is_file():
        raise FileNotFoundError(f"找不到{label}文件: {resolved}")
    return resolved


def _build_output_dir(output_dir=None):
    if output_dir:
        return str(Path(output_dir).expanduser().resolve())
    return create_output_dir(
        TASK_NAME,
        base_dir=str(RUNS_DIR),
        echo=False,
    )


def _build_environment_summary(model_file, device):
    return {
        'python_executable': sys.executable,
        'current_working_directory': os.getcwd(),
        'painn_model_file': str(model_file),
        'torch_num_threads': TORCH_NUM_THREADS,
        'torch_device': str(device),
        'calculator_mode': 'pure_painn_direct',
        'system_periodic': True,
        'energy_key': ENERGY_KEY,
        'force_key': FORCE_KEY,
        'stress_key': STRESS_KEY,
        'neighbor_cutoff_angstrom': PAINN_CUTOFF_ANGSTROM,
    }


def _build_arg_parser():
    parser = argparse.ArgumentParser(description='纯 PaiNN direct stress 模型 NVT-handoff NPT 脚本')
    parser.add_argument('--model-file', default=str(DEFAULT_MODEL_FILE), help='PaiNN direct stress 模型路径')
    parser.add_argument('--input-file', default=str(DEFAULT_INPUT_FILE), help='输入结构文件路径')
    parser.add_argument('--handoff-from', default=str(DEFAULT_HANDOFF_FILE), help='上游 NVT checkpoint 路径')
    parser.add_argument('--output-dir', default=None, help='输出目录；默认创建时间戳目录')
    parser.add_argument('--steps', type=int, default=TOTAL_STEPS, help='本次 NPT 总步数，默认 20000')
    return parser


def run_pure_painn_handoff_npt(
    model_file=DEFAULT_MODEL_FILE,
    input_file=DEFAULT_INPUT_FILE,
    handoff_from=DEFAULT_HANDOFF_FILE,
    output_dir=None,
    steps=TOTAL_STEPS,
):
    model_file = _resolve_existing_file(model_file, '模型')
    input_file = _resolve_existing_file(input_file, '输入结构')
    handoff_from = _resolve_existing_file(handoff_from, 'handoff checkpoint')
    if steps <= 0:
        raise ValueError('steps 必须为正整数。')

    torch.set_num_threads(TORCH_NUM_THREADS)
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')

    output_dir = _build_output_dir(output_dir)
    os.makedirs(output_dir, exist_ok=True)
    log_file = os.path.join(output_dir, LOG_FILE_NAME)
    trajectory_file = os.path.join(output_dir, TRAJECTORY_FILE_NAME)
    structure_file = os.path.join(output_dir, STRUCTURE_FILE_NAME)
    checkpoint_file = os.path.join(output_dir, CHECKPOINT_FILE_NAME)

    environment = _build_environment_summary(model_file, device)
    task_config = {
        'timestep_fs': TIMESTEP_FS,
        'total_steps': steps,
        'target_temperature_k': TARGET_TEMPERATURE_K,
        'target_pressure_bar': TARGET_PRESSURE_BAR,
        'ttime_fs': TTIME_FS,
        'pfactor_fs2': PFACTOR_FS2,
        'log_interval_steps': LOG_INTERVAL_STEPS,
        'terminal_interval_steps': TERMINAL_INTERVAL_STEPS,
        'checkpoint_interval_steps': CHECKPOINT_INTERVAL_STEPS,
        'experimental': True,
    }

    result = None
    with managed_settings_snapshot(
        output_dir=output_dir,
        task_name=TASK_NAME,
        environment=environment,
        task_config=task_config,
        inputs={
            'input_structure': str(input_file),
            'restart_from': None,
            'handoff_from': str(handoff_from),
        },
        outputs={
            'log_file': log_file,
            'trajectory_file': trajectory_file,
            'structure_file': structure_file,
            'checkpoint_file': checkpoint_file,
        },
        metadata={
            'source': 'test_dynamic',
            'script_path': str(THIS_FILE),
        },
    ) as snapshot:
        logging.basicConfig(
            filename=log_file,
            filemode='w',
            format='%(message)s',
            level=logging.INFO,
            force=True,
        )

        print('=' * 60)
        print('纯 PaiNN handoff NPT 配置')
        print(f'  模型路径:   {model_file}')
        print(f'  输入结构:   {input_file}')
        print(f'  handoff:    {handoff_from}')
        print(f'  输出目录:   {output_dir}')
        print(f'  目标温度:   {TARGET_TEMPERATURE_K} K')
        print(f'  目标压强:   {TARGET_PRESSURE_BAR} bar')
        print(f'  时间步长:   {TIMESTEP_FS} fs')
        print(f'  总步数:     {steps}  ({steps * TIMESTEP_FS / 1000:.3f} ps)')
        print(f'  恒温时间常数: {TTIME_FS} fs')
        print(f'  压强弛豫常数: {PFACTOR_FS2} fs²')
        print(f'  日志间隔:   每 {LOG_INTERVAL_STEPS} 步（终端每 {TERMINAL_INTERVAL_STEPS} 步）')
        print(f'  Checkpoint: 每 {CHECKPOINT_INTERVAL_STEPS} 步 -> {checkpoint_file}')
        print('=' * 60)

        atoms = read(str(input_file))
        atoms.pbc = True
        atoms.calc = SpkCalculator(
            model_file=str(model_file),
            neighbor_list=trn.ASENeighborList(cutoff=PAINN_CUTOFF_ANGSTROM),
            energy_key=ENERGY_KEY,
            force_key=FORCE_KEY,
            stress_key=STRESS_KEY,
            energy_unit='eV',
            position_unit='Angstrom',
            device=device,
        )

        start_info = prepare_md_start(atoms, handoff_from=str(handoff_from))
        start_mode = start_info['start_mode']
        restart_step = start_info['restart_step']
        handoff_source_step = start_info['handoff_source_step']
        snapshot['inputs'].update(
            {
                'resolved_input_structure': str(input_file),
                'resolved_restart_from': None,
                'resolved_handoff_from': str(handoff_from),
            }
        )
        snapshot['status'].update(
            {
                'start_mode': start_mode,
                'restart_step': restart_step,
                'handoff_source_step': handoff_source_step,
            }
        )

        if start_mode == 'handoff':
            print(f'从上游 checkpoint 接力，继承速度/晶胞；上游已完成 {handoff_source_step} 步，当前阶段从 0 步开始')
        else:
            MaxwellBoltzmannDistribution(atoms, temperature_K=TARGET_TEMPERATURE_K)
            Stationary(atoms)

        dyn = NPT(
            atoms,
            timestep=TIMESTEP_FS * units.fs,
            temperature_K=TARGET_TEMPERATURE_K,
            externalstress=TARGET_PRESSURE_BAR * units.bar,
            ttime=TTIME_FS * units.fs,
            pfactor=PFACTOR_FS2 * units.fs ** 2,
            mask=None,
            trajectory=trajectory_file,
        )

        def log_status():
            step = dyn.get_number_of_steps() + restart_step
            epot = atoms.get_potential_energy()
            temp = atoms.get_temperature()
            stress = atoms.get_stress()
            press_bar = -np.mean(stress[:3]) / units.bar
            now = datetime.datetime.now().strftime('%H:%M:%S')
            message = (
                f'Step: {step:5d} | Time: {now} | '
                f'T: {temp:7.2f} K | P: {press_bar:9.1f} bar | Epot: {epot:12.4f} eV'
            )
            logging.info(message)
            if step % TERMINAL_INTERVAL_STEPS == 0:
                print(message)

        def save_ckpt():
            step = dyn.get_number_of_steps() + restart_step
            if step > 0 and step % CHECKPOINT_INTERVAL_STEPS == 0:
                save_checkpoint(atoms, step, checkpoint_file)

        dyn.attach(log_status, interval=LOG_INTERVAL_STEPS)
        dyn.attach(save_ckpt, interval=CHECKPOINT_INTERVAL_STEPS)

        print(
            f'\n开始 NPT 模拟（目标 T={TARGET_TEMPERATURE_K} K，'
            f'P={TARGET_PRESSURE_BAR} bar，剩余 {steps - restart_step} 步）...'
        )
        start_time = time.time()
        dyn.run(steps - restart_step)
        elapsed = time.time() - start_time
        final_step = dyn.get_number_of_steps() + restart_step
        save_checkpoint(atoms, final_step, checkpoint_file)
        write(structure_file, atoms)

        result = {
            'stage': 'npt',
            'success': True,
            'input_file': str(input_file),
            'output_dir': output_dir,
            'structure_file': structure_file,
            'trajectory_file': trajectory_file,
            'log_file': log_file,
            'checkpoint_file': checkpoint_file,
            'restart_from': None,
            'handoff_from': str(handoff_from),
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
    print(f'纯 PaiNN handoff NPT 完成！耗时：{elapsed:.1f} 秒')
    print(f'输出目录：{output_dir}')
    print(f'末态结构：{structure_file}')
    print(f'运行设置：{os.path.join(output_dir, "run_settings.json")}')
    print('=' * 60)
    return result


def main():
    args = _build_arg_parser().parse_args()
    run_pure_painn_handoff_npt(
        model_file=args.model_file,
        input_file=args.input_file,
        handoff_from=args.handoff_from,
        output_dir=args.output_dir,
        steps=args.steps,
    )


if __name__ == '__main__':
    main()
