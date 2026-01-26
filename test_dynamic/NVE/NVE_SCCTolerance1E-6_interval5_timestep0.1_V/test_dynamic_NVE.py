import os
os.environ['OMP_NUM_THREADS'] = '24'
os.environ['ASE_DFTB_COMMAND'] = '/home/caoxiangyu/miniconda3/envs/ase_painn/bin/dftb+ > PREFIX.out'
os.environ['DFTB_PREFIX'] = '/home/caoxiangyu/3ob-3-1/'

import torch
torch.set_num_threads(4)

from ase.io import read, write

from ase.calculators.dftb import Dftb
from ase.calculators.dftd3 import DFTD3

from schnetpack.interfaces.ase_interface import SpkCalculator
import schnetpack.transform as trn

from ase.calculators.mixing import SumCalculator

from ase.md.verlet import VelocityVerlet
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
from ase import units

import time

import logging

logging.basicConfig(filename='info.log',
                    filemode='w',
                    format='%(asctime)s - %(levelname)s - %(name)s - %(message)s',
                    level=logging.INFO,
                    force=True)

dftb_calc = Dftb(
    label='h2o_nve',
    ParserOptions_ParserVersion=9,
    Hamiltonian_SCC='Yes',
    Hamiltonian_SCCTolerance=1e-6,
    Hamiltonian_MaxSCCIterations=1000,
    Hamiltonian_ThirdOrder='Yes',
    Hamiltonian_HCorrection='Damping { Exponent = 3.501 }',
    Hamiltonian_HubbardDerivs='''{
        H = -0.1857
        O = -0.1575
    }''',
    Hamiltonian_EwaldParameter='0.35',
    Hamiltonian_MaxAngularMomentum='''{
        H = "s"
        O = "p"
    }''',
    Analysis='''{
        CalculateForces = Yes
    }''',
    Options_WriteDetailedOut='Yes',
    Options_WriteResultsTag='Yes',
    kpts=(1, 1, 1)
)

dftb_d3_calc = DFTD3(
    dft=dftb_calc,
    damping='bj',
    a1=0.746,
    a2=4.191,
    s8=3.209,
    s6=1.000,
    alpha6=14
)

painn_calc = SpkCalculator(
    model_file='/home/caoxiangyu/delta_painn_lammps/dset_1600_delta/best_inference_model',
    neighbor_list=trn.ASENeighborList(cutoff=5.0),
    energy_key='energy',
    force_key='forces',
    energy_unit="eV",
    position_unit="Angstrom",
)

calc=SumCalculator([dftb_d3_calc,painn_calc])

atoms = read('structure.xyz')

atoms.calc = calc

# 按 300K 初始化麦克斯韦分布
MaxwellBoltzmannDistribution(atoms, temperature_K=300)
# 移除质心平动 (防止整个水球飘走)
Stationary(atoms)

dyn = VelocityVerlet(atoms, timestep=0.1 * units.fs)

def print_status():
    """打印当前信息"""
    epot = atoms.get_potential_energy()
    ekin = atoms.get_kinetic_energy()
    etot = epot + ekin
    temp = atoms.get_temperature()
    step = dyn.get_number_of_steps()
    natoms = len(atoms)          # 获取原子数量
    volume = atoms.get_volume()  # 获取体积 (单位通常是 Angstrom^3)

    current_time = time.strftime("%H:%M:%S")
    
    s = (f"Step: {step:4d} | Time: {current_time} | "
         f"Natoms: {natoms:3d} | Vol: {volume:8.3f} A^3 | "
         f"T: {temp:6.3f} K | Etot: {etot:10.5f} eV | "
         f"Epot: {epot:10.5f} eV | Ekin: {ekin:10.5f} eV")
    logging.info(s)

# interval=5 表示每跑 5 步打印一次
dyn.attach(print_status, interval=5)

# interval=5 表示每 5 步保存一帧
dyn.attach(lambda: write('md_nve.traj', atoms, append=True), interval=5)

print("开始 NVE 模拟 (DFTB + PaiNN)...")

dyn.run(steps=2000)

print("模拟完成！")