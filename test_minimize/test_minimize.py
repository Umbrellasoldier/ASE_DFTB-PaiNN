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
from ase.optimize import BFGS, LBFGS

dftb_calc = Dftb(
    label='h2o',
    ParserOptions_ParserVersion=9,
    Hamiltonian_SCC='Yes',
    Hamiltonian_SCCTolerance=1e-8,
    Hamiltonian_MaxSCCIterations=100,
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

print("开始几何优化 (DFTB + PaiNN)...")

opt = LBFGS(atoms, trajectory='minimize.traj')
opt.run(fmax=0.05)

write('final.xyz', atoms)
print("优化完成，结果已保存至 final.xyz")
