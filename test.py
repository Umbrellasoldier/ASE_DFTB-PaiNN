import os

from ase import Atoms
from ase.io import read,write

from ase import units
from ase.units import Rydberg

from ase.calculators.cp2k import CP2K
os.environ["CP2K_DATA_DIR"] = "/home/caoxiangyu/delta_painn_lammps/ase_painn/3ob-3-1" 
from ase.calculators.mixing import SumCalculator

from ase.md.verlet import VelocityVerlet

from schnetpack.interfaces.ase_interface import SpkCalculator
import schnetpack.transform as trn

from ase.calculators.cp2k import CP2K
from ase.units import Rydberg



# painn_calc = SpkCalculator(
#     model_file='/home/caoxiangyu/delta_painn_lammps/ase_painn/best_inference_model',
#     neighbor_list=trn.ASENeighborList(cutoff=5.0),
#     energy_key='energy',
#     force_key='forces',
#     energy_unit="eV",
#     position_unit="Angstrom",
#     )

# delta_painn_calc=SumCalculator([cp2k_calc,painn_calc])

atoms=read('/home/caoxiangyu/delta_painn_lammps/ase_painn/structure.xyz')

atoms.calc=cp2k_calc

dyn = VelocityVerlet(atoms, timestep=5.0 * units.fs,
                     trajectory='md.traj', logfile='md.log')
dyn.run(1)  # take 1000 steps

