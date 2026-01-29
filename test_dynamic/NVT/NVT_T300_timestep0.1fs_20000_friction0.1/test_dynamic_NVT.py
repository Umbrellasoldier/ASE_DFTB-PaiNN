import os
import numpy as np
import torch
from ase import units
from ase.io import read, write
from ase.calculators.dftb import Dftb
from ase.calculators.dftd3 import DFTD3
from ase.calculators.mixing import SumCalculator
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
import schnetpack.transform as trn
from schnetpack.interfaces.ase_interface import SpkCalculator
import logging
import time

# ==============================================================================
# Environment & Configuration
# ==============================================================================
os.environ['OMP_NUM_THREADS'] = '24'
os.environ['ASE_DFTB_COMMAND'] = '/home/caoxiangyu/miniconda3/envs/ase_painn/bin/dftb+ > PREFIX.out'
os.environ['DFTB_PREFIX'] = '/home/caoxiangyu/3ob-3-1/'

torch.set_num_threads(4)

# Setup Logging
logging.basicConfig(filename='info.log',
                    filemode='w',
                    format='%(message)s',
                    level=logging.INFO,
                    force=True)

# ==============================================================================
# Calculator Setup (DFTB+ + PaiNN Delta)
# ==============================================================================

# 1. DFTB+ Baseline
dftb_calc = Dftb(
    label='h2o_nvt',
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

# 2. DFT-D3 Dispersion Correction
dftb_d3_calc = DFTD3(
    dft=dftb_calc,
    damping='bj',
    a1=0.746,
    a2=4.191,
    s8=3.209,
    s6=1.000,
    alpha6=14
)

# 3. PaiNN Delta Model
# Using the model path from the NPT script
MODEL_PATH = '/home/caoxiangyu/delta_painn_lammps/dset_1600_delta/best_inference_model'
print(f"Initializing SpkCalculator with delta model: {MODEL_PATH}")
painn_delta_calc = SpkCalculator(
    model_file=MODEL_PATH,
    neighbor_list=trn.ASENeighborList(cutoff=5.0),
    energy_key='energy',    # Delta energy
    force_key='forces',     # Delta forces
    energy_unit="eV",
    position_unit="Angstrom",
    device=torch.device("cuda" if torch.cuda.is_available() else "cpu"),
)

# 4. Hybrid Calculator
calc = SumCalculator([dftb_d3_calc, painn_delta_calc])

# ==============================================================================
# Structure & Dynamics Setup
# ==============================================================================

# Load structure
atoms = read('optimized_structure.xyz')
atoms.pbc = True
atoms.calc = calc

# Simulation Parameters
TEMP_K = 300.0
TIMESTEP = 0.1 * units.fs  # Stable step for NVT
FRICTION = 0.01            # Friction coefficient (atomic units), typical range 0.01-0.02

# Initialize Velocities
MaxwellBoltzmannDistribution(atoms, temperature_K=TEMP_K)
Stationary(atoms) # Remove center of mass translation

# Setup Langevin Dynamics
dyn = Langevin(
    atoms,
    timestep=TIMESTEP,
    temperature_K=TEMP_K,
    friction=FRICTION,
    trajectory='md_nvt.traj'
)

# ==============================================================================
# Reporting
# ==============================================================================

def print_status():
    """Logs simulation status to file and console."""
    step = dyn.get_number_of_steps()
    
    epot = atoms.get_potential_energy()
    ekin = atoms.get_kinetic_energy()
    etot = epot + ekin
    temp = atoms.get_temperature()
    natoms = len(atoms)          # Get number of atoms
    volume = atoms.get_volume()  # Get volume (A^3)
    
    current_time = time.strftime("%H:%M:%S")
    
    # Format: Step | Time | Natoms | Vol | T | Etot | Epot | Ekin
    s = (f"Step: {step:5d} | Time: {current_time} | "
         f"Natoms: {natoms:3d} | Vol: {volume:8.3f} A^3 | "
         f"T: {temp:7.2f} K | Etot: {etot:12.4f} eV | "
         f"Epot: {epot:12.4f} eV | Ekin: {ekin:12.4f} eV")
    
    logging.info(s)
    if step % 100 == 0:
        print(s)

# Attach logger (every 10 steps)
dyn.attach(print_status, interval=10)

# ==============================================================================
# Run Simulation
# ==============================================================================

print(f"Starting NVT simulation (Langevin)...")
print(f"Target Temp: {TEMP_K} K")
print(f"Timestep:    {TIMESTEP/units.fs:.2f} fs")
print(f"Friction:    {FRICTION}")
print("-" * 60)

# Run for 2000 steps (1 ps)
dyn.run(steps=2000)

print("-" * 60)
print("NVT simulation finished!")
write('final_nvt.xyz', atoms)
