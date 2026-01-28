import os
import numpy as np
import warnings
import torch
torch.set_num_threads(4)

from schnetpack.interfaces.ase_interface import SpkCalculator
import schnetpack.transform as trn

os.environ['OMP_NUM_THREADS'] = '24'
os.environ['ASE_DFTB_COMMAND'] = '/home/caoxiangyu/miniconda3/envs/ase_painn/bin/dftb+ > PREFIX.out'
os.environ['DFTB_PREFIX'] = '/home/caoxiangyu/3ob-3-1/'

from ase.io import read, write
from ase.calculators.dftb import Dftb
from ase.calculators.dftd3 import DFTD3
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

# ==============================================================================
# Calculator Setup for Delta-Learning
# ==============================================================================

# 1. Define the DFTB+D3 baseline calculator
dftb_calc = Dftb(
    label='h2o_dftb',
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

# 2. Define the path to the DELTA model.
MODEL_PATH = '/home/caoxiangyu/delta_painn_lammps/train_stress_0122/dset_2000_delta/best_inference_model'

# 3. Initialize SpkCalculator for the delta model.
print(f"Initializing SpkCalculator with delta model: {MODEL_PATH}")
painn_delta_calc = SpkCalculator(
    model_file=MODEL_PATH,
    neighbor_list=trn.ASENeighborList(cutoff=5.0),
    energy_key='energy',   # This model predicts the delta-level energy
    force_key='forces',     # This model predicts the delta-level forces
    stress_key='stress',         # Activate stress calculation
    energy_unit="eV",
    position_unit="Angstrom",
    device=torch.device("cuda" if torch.cuda.is_available() else "cpu"),
)

# 4. Combine calculators
# The total energy/force is the sum of the DFTB+D3 baseline and the PaiNN delta prediction.
calc = SumCalculator([dftb_d3_calc, painn_delta_calc])


# Load the previously optimized structure for a stable start
atoms = read('optimized_structure.xyz')
atoms.pbc = True
atoms.calc = calc

# Initialize temperature for the dynamics run
TEMP_K = 300.0
MaxwellBoltzmannDistribution(atoms, temperature_K=TEMP_K)
Stationary(atoms) # Ensure no net momentum

# ==============================================================================
# NPT Simulation Setup
# ==============================================================================

# ##############################################################################
# WARNING: The PaiNN delta model used was NOT trained with stress data.
#
# The NPT simulation will run, but the results are physically unreliable because
# the delta model does not provide a meaningful stress correction. This will
# lead to large, unstable oscillations in pressure and temperature.
#
# For physically meaningful results, an NVT simulation is STRONGLY recommended.
# ##############################################################################

# 1. Set simulation parameters
PRESSURE = 1.01325 * units.bar
TIMESTEP = 0.1 * units.fs

# 2. Use "gentle" NPT parameters to prevent numerical crashes
ttime_constant = 200 * units.fs
pfactor_time_constant_squared = 50000 * units.fs**2

# 3. Clean up previous run files
log_file = 'md_npt.log'
traj_file = 'md_npt.traj'
for f in [log_file, traj_file]:
    if os.path.exists(f):
        os.remove(f)

# 4. Initialize NPT dynamics
dyn = NPT(
    atoms,
    timestep=TIMESTEP,
    temperature_K=TEMP_K,
    externalstress=PRESSURE,
    ttime=ttime_constant,
    pfactor=pfactor_time_constant_squared,
    mask=None,
    trajectory=traj_file,
    logfile=log_file
)

def print_status():
    """Prints the current simulation status, including pressure."""
    epot = atoms.get_potential_energy()
    ekin = atoms.get_kinetic_energy()
    temp = atoms.get_temperature()
    step = dyn.get_number_of_steps()
    
    stress = atoms.get_stress()
    press_bar = -np.mean(stress[:3]) / units.bar
    
    current_time = time.strftime("%H:%M:%S")
    
    s = f"Step: {step:5d} | Time: {current_time} | T: {temp:7.2f} K | P: {press_bar:9.1f} bar | Epot: {epot:12.4f} eV"
    logging.info(s)
    

# Attach the logger to the dynamics.
dyn.attach(print_status, interval=10)

print(f"Starting Delta-NPT simulation (T={TEMP_K}K, P={PRESSURE/units.bar:.3f} bar)...")
print("WARNING: NPT results are expected to be physically unreliable. See script comments.")

# Run the simulation
dyn.run(steps=2000)

print("Delta-NPT simulation finished!")
write('final_npt.xyz', atoms)