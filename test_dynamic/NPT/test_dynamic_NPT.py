import os
import numpy as np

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

from ase.md.npt import NPT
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
    label='h2o_npt',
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
    # 【必须修改】NPT 模拟必须计算应力 (Stress)，否则无法调节压强
    Analysis='''{
        CalculateForces = Yes
        CalculateStress = Yes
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
    # stress_key='stress',
    # 注意：如果 PaiNN 模型没训练应力，这里的应力计算将只包含 DFTB+D3 的贡献
    energy_unit="eV",
    position_unit="Angstrom",
)

calc = SumCalculator([dftb_d3_calc, painn_calc])

atoms = read('structure.xyz')

atoms.pbc = True

atoms.calc = calc

# 初始化温度
TEMP_K = 300.0
MaxwellBoltzmannDistribution(atoms, temperature_K=TEMP_K)
Stationary(atoms)

# ==========================================
# NPT 模拟设置区域
# ==========================================
# 1. 设置目标压强 (1 bar)
PRESSURE = 1.01325 * units.bar

# 2. 设置时间步长
TIMESTEP = 0.5 * units.fs

# 3. 计算 pfactor (压强耦合常数)
# 估算水的体积模量 B ~ 2.2 GPa
B_modulus = 2.2 * units.GPa 
# ASE 推荐公式: pfactor = 75 * BulkModulus * timestep^2
pfactor = 75 * B_modulus * (TIMESTEP)**2

# 4. 初始化 NPT 动力学
# mask=None 表示各向同性变形 (isotropic)，适合液态水
dyn = NPT(
    atoms,
    timestep=TIMESTEP,
    temperature_K=TEMP_K,
    externalstress=PRESSURE,
    ttime=25 * units.fs,    # 温度恒温器的时间常数
    pfactor=pfactor,        # 压强恒压器的时间常数
    mask=None,
    trajectory='md_npt.traj',
    logfile='md_npt.log'
)

def print_status():
    """打印当前信息 (包含压强)"""
    epot = atoms.get_potential_energy()
    ekin = atoms.get_kinetic_energy()
    temp = atoms.get_temperature()
    step = dyn.get_number_of_steps()
    
    # 获取应力并转换为压强 (Stress返回 Voigt 形式，前三项为 xx, yy, zz)
    # P = -(S_xx + S_yy + S_zz) / 3
    stress = atoms.get_stress()
    press_bar = -np.mean(stress[:3]) / units.bar
    
    current_time = time.strftime("%H:%M:%S")
    
    # 打印格式：步数 | 时间 | 温度 | 压强 | 势能
    s = f"Step: {step:4d} | Time: {current_time} | T: {temp:6.1f} K | P: {press_bar:8.1f} bar | Epot: {epot:10.3f} eV"
    
    # 同时打印到屏幕和文件
    logging.info(s)
    

# 每 10 步打印一次
dyn.attach(print_status, interval=10)

print(f"开始 NPT 模拟 (T={TEMP_K}K, P={PRESSURE/units.bar:.3f} bar)...")

# 运行 2000 步
dyn.run(steps=2000)

print("NPT 模拟完成！结果已保存至 md_npt.traj")
write('final_npt.xyz', atoms)