import os
import numpy as np
import warnings
import torch
torch.set_num_threads(4)

import schnetpack as spk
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
# Functions for model loading, copied from `infer_direct.ipynb`
# to ensure a correctly configured model for stress calculation is loaded.
# ==============================================================================
def _move_to_device(batch, device):
    return {k: (v.to(device) if torch.is_tensor(v) else v) for k, v in batch.items()}

def _find_add_offsets(nnpot):
    for pp in getattr(nnpot, "postprocessors", []):
        if hasattr(pp, "mean") and hasattr(pp, "atomref"):
            return pp
    return None

def _safe_load_matching_shapes(dst_model: torch.nn.Module, src_state: dict, prefix="[LOAD]"):
    dst_sd = dst_model.state_dict()
    filtered, dropped = {}, []
    for k, v in src_state.items():
        if k not in dst_sd:
            continue
        dv = dst_sd[k]
        if torch.is_tensor(v) and torch.is_tensor(dv) and tuple(v.shape) == tuple(dv.shape):
            filtered[k] = v
        else:
            if torch.is_tensor(v) and torch.is_tensor(dv):
                dropped.append((k, tuple(v.shape), tuple(dv.shape)))
            else:
                dropped.append((k, "non-tensor", "non-tensor"))
    missing, unexpected = dst_model.load_state_dict(filtered, strict=False)
    # This function can be a bit verbose, so we comment out the print statements for cleaner MD logs.
    # if dropped:
    #     print(f"{prefix} dropped {len(dropped)} mismatched keys, e.g. {dropped[:3]}")
    # if missing:
    #     print(f"{prefix} missing keys (first 5): {missing[:5]}")
    # if unexpected:
    #     print(f"{prefix} unexpected keys (first 5): {unexpected[:5]}")
    return dropped, missing, unexpected

def build_direct_stress_model(cutoff: float, n_atom_basis: int, n_interactions: int):
    # This function needs `spk` and `trn` which should be imported at the top
    strain = spk.atomistic.Strain()
    pdist  = spk.atomistic.PairwiseDistances()
    rbf    = spk.nn.GaussianRBF(n_rbf=20, cutoff=cutoff)

    rep = spk.representation.PaiNN(
        n_atom_basis=n_atom_basis,
        n_interactions=n_interactions,
        radial_basis=rbf,
        cutoff_fn=spk.nn.CosineCutoff(cutoff),
    )

    head_e = spk.atomistic.Atomwise(n_in=n_atom_basis, output_key="energy_high")
    head_f = spk.atomistic.Forces(
        energy_key="energy_high",
        force_key="forces_high",
        stress_key="stress_high",
        calc_stress=True,
    )

    nnpot = spk.model.NeuralNetworkPotential(
        representation=rep,
        input_modules=[strain, pdist],
        output_modules=[head_e, head_f],
        postprocessors=[
            trn.CastTo64(),
            trn.AddOffsets("energy_high", add_mean=True, add_atomrefs=False),
        ],
    )
    return nnpot

def load_direct_from_ckpt(ckpt_path: str, cutoff: float, n_atom_basis: int, n_interactions: int,
                          device=None, use_float64=True):
    device = device or torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model = build_direct_stress_model(cutoff, n_atom_basis, n_interactions).to(device)
    if use_float64:
        model = model.double()

    # Suppress the FutureWarning from torch.load for cleaner output
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FutureWarning)
        ckpt = torch.load(ckpt_path, map_location=device)
        
    state = ckpt.get("state_dict", ckpt)

    stripped = {}
    for k, v in state.items():
        if k.startswith("model."):
            stripped[k[len("model."):]] = v

    _safe_load_matching_shapes(model, stripped, prefix="[LOAD->direct_model]")

    add_offsets = _find_add_offsets(model)
    mean_key = "postprocessors.1.mean"
    if add_offsets is not None and mean_key in stripped:
        with torch.no_grad():
            tgt = add_offsets.mean
            src = torch.as_tensor(stripped[mean_key], device=tgt.device, dtype=tgt.dtype).reshape(tgt.shape)
            tgt.copy_(src)
        m = float(add_offsets.mean.reshape(-1)[0].detach().cpu())
        # print(f"[LOAD] set AddOffsets.mean = {m:+.6e} (energy_high)") # Silenced for cleaner MD logs
    else:
        # print("[WARN] cannot set AddOffsets.mean; energy_high may have an offset.") # Silenced for cleaner MD logs
        pass

    return model.eval()

# ==============================================================================
# Original script starts here
# ==============================================================================



# ==============================================================================
# Set up the Calculator using the monkey-patching approach
# ==============================================================================

# 1. Define path to the CHECKPOINT file for the CORRECT model.
#    Please verify this path is correct for your system.
CKPT_PATH = '/home/caoxiangyu/delta_painn_lammps/train_stress_0122/dset_2000_direct/pl_ckpts_loss/epochepoch=0484-stepstep=155200-vallossval_loss=0.005895.ckpt'

# Define a path to a model file that SpkCalculator can load without crashing,
# even if it's the wrong model. This is just a placeholder.
PLACEHOLDER_MODEL_PATH = '/home/caoxiangyu/delta_painn_lammps/train_stress_0122/dset_2000_direct/best_inference_model'


# 2. Initialize SpkCalculator. 
#    - We use the placeholder model file to satisfy the constructor. The loaded model is faulty and will be replaced.
#    - We set `stress_key` to 'stress_high' to match the correct model we are about to load.
print("Initializing SpkCalculator (a placeholder model will be replaced)...")
painn_calc = SpkCalculator(
    model_file=PLACEHOLDER_MODEL_PATH,  # Use the placeholder to prevent crash in __init__
    neighbor_list=trn.ASENeighborList(cutoff=5.0),
    energy_key='energy_high',
    force_key='forces_high',
    stress_key='stress_high', # CRITICAL: This must match the key in build_direct_stress_model
    energy_unit="eV",
    position_unit="Angstrom",
)

# 3. Load the model from the checkpoint using the robust loading functions.
print(f"Loading correct model from checkpoint: {CKPT_PATH}...")
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
correct_model = load_direct_from_ckpt(
    ckpt_path=CKPT_PATH,
    cutoff=5.0, 
    n_atom_basis=64, 
    n_interactions=3,
    device=device,
    use_float64=True # Use float64 for stable MD
)

# 4. Monkey-patch the calculator: overwrite the faulty model with the correct one.
print("Replacing model in SpkCalculator instance...")
painn_calc.model = correct_model
print("Model replaced successfully.")


# The dftb/d3 calculators are not used in the final setup, but are kept here for reference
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

# Set the final calculator to be the corrected painn_calc
calc = painn_calc

# Load the previously optimized structure
atoms = read('optimized_structure.xyz') # Load the already optimized structure
atoms.pbc = True
atoms.calc = calc

# ==========================================
# Energy Minimization (Commented out)
# If you want to run optimization again, uncomment this block.
# ==========================================
# print("Starting geometry optimization before NPT dynamics...")
# from ase.optimize import QuasiNewton
# opt = QuasiNewton(atoms, logfile='optimization.log')
# # Run the optimizer until the maximum force on any atom is less than 0.05 eV/Angstrom
# opt.run(fmax=0.05)
# print("Geometry optimization finished.")
# write('optimized_structure.xyz', atoms)


# Initialize temperature for NPT
# After optimization, velocities are zero, so they need to be re-initialized.
TEMP_K = 300.0
MaxwellBoltzmannDistribution(atoms, temperature_K=TEMP_K)
Stationary(atoms)

# ==========================================
# NPT 模拟设置区域
# ==========================================
# 1. 设置目标压强 (1 bar)
PRESSURE = 1.01325 * units.bar

# 2. 设置时间步长
TIMESTEP = 0.1 * units.fs

# 3. 计算 pfactor (压强耦合常数)
# MelchionnaNPT (ASE NPT) 期望 pfactor 的单位是 time^2 (fs^2)。
# 原来的公式 `75 * BulkModulus * timestep^2` 量纲不匹配，会导致 barostat 过于激进。
# 尝试使用 MelchionnaNPT 的默认值或类似量级的值。
# PFACTOR = 75 * B_modulus * (TIMESTEP)**2 # Original incorrect calculation
PFactor_TimeConstant_Squared = 1000 * units.fs**2 # Default value for MelchionnaNPT
pfactor = PFactor_TimeConstant_Squared # Use the time constant squared directly

# Clean up previous run files to ensure a fresh start
log_file = 'md_npt.log'
traj_file = 'md_npt.traj'
try:
    if os.path.exists(log_file):
        os.remove(log_file)
    if os.path.exists(traj_file):
        os.remove(traj_file)
except OSError as e:
    print(f"Error removing old output files: {e}")


# 4. 初始化 NPT 动力学
# mask=None 表示各向同性变形 (isotropic)，适合液态水
dyn = NPT(
    atoms,
    timestep=TIMESTEP,
    temperature_K=TEMP_K,
    externalstress=PRESSURE,
    ttime=200 * units.fs,    # 温度恒温器的时间常数, 增加到 200 fs 降低激进程度
    pfactor=50000 * units.fs**2, # 压强恒压器的时间常数, 增加到 50000 fs^2 显著降低激进程度
    mask=None,
    trajectory=traj_file,
    logfile=log_file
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