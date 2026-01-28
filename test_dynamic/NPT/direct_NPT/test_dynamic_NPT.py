import os
import numpy as np
import warnings
import torch
torch.set_num_threads(4)

from schnetpack.interfaces.ase_interface import SpkCalculator
import schnetpack.transform as trn

from ase.io import read, write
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
# Simplified Calculator Setup
# ==============================================================================

# 1. Define the path to the direct model.
# This calculator setup uses the direct loading method, which has been verified to run.
MODEL_PATH = '/home/caoxiangyu/delta_painn_lammps/train_stress_0122/dset_2000_direct/best_inference_model'

# 2. Initialize SpkCalculator directly.
print(f"Initializing SpkCalculator with model: {MODEL_PATH}")
painn_calc = SpkCalculator(
    model_file=MODEL_PATH,
    neighbor_list=trn.ASENeighborList(cutoff=5.0),
    energy_key='energy_high',
    force_key='forces_high',
    stress_key='stress',  # Activate stress calculation
    energy_unit="eV",
    position_unit="Angstrom",
    device=torch.device("cuda" if torch.cuda.is_available() else "cpu"),
)

# Set the final calculator
calc = painn_calc

# Load the previously optimized structure for a stable start
atoms = read('optimized_structure.xyz')
atoms.pbc = True
atoms.calc = calc

# Initialize temperature for the dynamics run
TEMP_K = 300.0
MaxwellBoltzmannDistribution(atoms, temperature_K=TEMP_K)
Stationary(atoms)

# ==============================================================================
# NPT Simulation Setup
# ==============================================================================

# ##############################################################################
# WARNING: The PaiNN model used was NOT trained with stress data.
#
# While the simulation may run without software errors, the NPT ensemble relies
# on accurate stress predictions to control the pressure. Using a model that
# cannot predict stress correctly will lead to physically meaningless results,
# characterized by large, unstable oscillations in pressure and temperature.
#
# For physically meaningful results with this model, it is STRONGLY
# recommended to use an NVT (Langevin) simulation, which does not require stress.
# ##############################################################################

# 1. Set simulation parameters
PRESSURE = 1.01325 * units.bar
TIMESTEP = 0.1 * units.fs

# 2. Use "gentle" NPT parameters to prevent numerical crashes
ttime_constant = 200 * units.fs
pfactor_time_constant_squared = 50000 * units.fs**2

# 3. Clean up previous run files for a fresh start
log_file = 'md_npt.log'
traj_file = 'md_npt.traj'
try:
    if os.path.exists(log_file):
        os.remove(log_file)
    if os.path.exists(traj_file):
        os.remove(traj_file)
except OSError as e:
    print(f"Error removing old output files: {e}")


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
dyn.attach(print_status, interval=100)

print(f"Starting NPT simulation (T={TEMP_K}K, P={PRESSURE/units.bar:.3f} bar)...")
print("WARNING: NPT results are expected to be physically unreliable. See script comments.")

# Run the simulation
dyn.run(steps=20000)

print("NPT simulation finished!")
write('final_npt.xyz', atoms)