# ==============================================================================
# config.py —— 唯一用户配置入口
#
# 说明：修改此文件中的参数即可控制所有模拟行为。
#       各运行脚本（run_minimize.py / run_nve.py 等）均从此处读取配置，
#       无需再进入子目录逐文件修改。
# ==============================================================================

# ==============================================================================
# 第1部分：路径配置
# ==============================================================================

# DFTB+ 可执行文件完整路径
DFTB_EXECUTABLE = '/home/caoxiangyu/miniconda3/envs/ase_painn/bin/dftb+'

# DFTB+ 计算标签（临时文件前缀，如 'h2o' → h2o_nvt.hsd / h2o_nvt.out）
# 多肽模拟建议改为 'peptide' 或体系名称
DFTB_LABEL = 'h2o'

# DFTB+ 3ob-3-1 参数集目录（末尾不要加斜杠）
DFTB_PARAMETER_SET_DIR = '/home/caoxiangyu/3ob-3-1'

# PaiNN Delta 模型文件路径（best_inference_model 目录）
PAINN_MODEL_FILE = '/home/caoxiangyu/delta_painn_lammps/dset_1600_delta/best_inference_model'

# PaiNN 截断半径（单位：Angstrom）
PAINN_CUTOFF_RADIUS = 5.0

# ==============================================================================
# 第2部分：并行线程数
# ==============================================================================

# OpenMP 线程数（控制 DFTB+ 并行）
OMP_NUM_THREADS = 24

# PyTorch 线程数（控制 PaiNN 推理）
TORCH_NUM_THREADS = 4

# ==============================================================================
# 第3部分：DFTB3 参数
# ==============================================================================

# --- SCC 收敛精度三档 ---
# 高精度（几何优化用）
SCC_TOLERANCE_TIGHT  = 1e-8
# 标准精度（MD 模拟用，推荐）
SCC_TOLERANCE_NORMAL = 1e-6
# 低精度（快速测试用）
SCC_TOLERANCE_LOOSE  = 1e-5

# 最大 SCC 迭代次数
DFTB_MAX_SCC_ITERATIONS = 1000

# 是否开启第三阶修正（DFTB3）
DFTB_THIRD_ORDER = 'Yes'

# H-X 短程阻尼指数（3OB 参数集推荐 zeta = 4.0）
DFTB_H_CORRECTION_EXPONENT = 4.0

# Hubbard 导数（H 和 O）
DFTB_HUBBARD_H = -0.1857
DFTB_HUBBARD_O = -0.1575

# Ewald 参数
DFTB_EWALD_PARAMETER = '0.35'

# ==============================================================================
# 第4部分：D3 色散修正参数
# ==============================================================================

# 阻尼方案（'bj' = Becke-Johnson 阻尼，适合 DFTB3-D3(BJ)）
D3_DAMPING = 'bj'
D3_S6     = 1.0
D3_S8     = 3.209
D3_A1     = 0.746
D3_A2     = 4.191
D3_ALPHA6 = 14

# ==============================================================================
# 第5部分：几何优化参数
# ==============================================================================

# 输入结构文件（相对于 src/ 目录，或绝对路径）
MINIMIZE_INPUT_STRUCTURE  = '/home/caoxiangyu/delta_painn_lammps/ase_painn/structure/structure.xyz'

# 优化后输出结构文件名
MINIMIZE_OUTPUT_STRUCTURE = 'optimized_structure.xyz'

# 力收敛阈值（eV/Å）
MINIMIZE_FORCE_CONVERGENCE = 0.05

# 优化器类型：'LBFGS' 或 'BFGS'
MINIMIZE_OPTIMIZER = 'LBFGS'

# 优化轨迹文件名
MINIMIZE_TRAJECTORY_FILE = 'minimize.traj'

# 日志文件名（记录每步力收敛情况）
MINIMIZE_LOG_FILE = 'minimize_info.log'

# 输出到日志文件的间隔（步数，建议每步都记录）
MINIMIZE_LOG_INTERVAL = 1

# 输出到终端的间隔（步数，应为 MINIMIZE_LOG_INTERVAL 的整数倍）
MINIMIZE_TERMINAL_INTERVAL = 10

# 是否输出全部信息（True 时额外输出当前势能）
MINIMIZE_VERBOSE = False

# SCC 精度（优化时使用高精度）
MINIMIZE_SCC_TOLERANCE = SCC_TOLERANCE_TIGHT

# ==============================================================================
# 第6部分：NVE 参数
# ==============================================================================

# 输入结构文件（应为优化后的结构）
NVE_INPUT_STRUCTURE = '/home/caoxiangyu/delta_painn_lammps/ase_painn/output/20260310_151844_minimize/optimized_structure.xyz'

# 时间步长（单位：fs）
NVE_TIMESTEP_FS = 0.1

# 模拟总步数（2000 步 = 0.2 ps）
NVE_TOTAL_STEPS = 2000

# 初始温度（用于 Maxwell-Boltzmann 分布，单位：K）
NVE_INITIAL_TEMPERATURE_K = 300.0

# 输出到日志文件的间隔（步数）
NVE_LOG_INTERVAL = 5

# 输出到终端的间隔（步数，应为 NVE_LOG_INTERVAL 的整数倍）
NVE_TERMINAL_INTERVAL = 50

# 是否输出全部信息（True 时额外输出温度）
NVE_VERBOSE = False

# 日志文件名
NVE_LOG_FILE = 'nve_info.log'

# 轨迹文件名
NVE_TRAJECTORY_FILE = 'nve_md.traj'

# SCC 精度（MD 使用标准精度）
NVE_SCC_TOLERANCE = SCC_TOLERANCE_NORMAL

# ==============================================================================
# 第7部分：NVT 参数（Langevin 恒温器）
# ==============================================================================

# 输入结构文件
NVT_INPUT_STRUCTURE = '/home/caoxiangyu/delta_painn_lammps/ase_painn/output/20260310_151844_minimize/optimized_structure.xyz'

# 时间步长（单位：fs）
NVT_TIMESTEP_FS = 0.1

# 模拟总步数（20000 步 = 2 ps）
NVT_TOTAL_STEPS = 20000

# 目标温度（单位：K）
NVT_TEMPERATURE_K = 300.0

# Langevin 摩擦系数（单位：1/fs，越大控温越强，但可能影响动力学）
NVT_FRICTION = 0.05

# 输出到日志文件的间隔（步数）
NVT_LOG_INTERVAL = 10

# 输出到终端的间隔（步数，应为 NVT_LOG_INTERVAL 的整数倍）
NVT_TERMINAL_INTERVAL = 100

# 是否输出全部信息（True 时额外输出 Etot、Epot、Ekin）
NVT_VERBOSE = False

# 日志文件名
NVT_LOG_FILE = 'nvt_info.log'

# 轨迹文件名
NVT_TRAJECTORY_FILE = 'nvt_md.traj'

# SCC 精度
NVT_SCC_TOLERANCE = SCC_TOLERANCE_NORMAL

# ==============================================================================
# 第8部分：NPT 参数（实验性功能）
#
# ！！！警告！！！
# 当前 PaiNN Delta 模型未训练应力数据，压强预测不可靠！
# NPT 模拟结果在物理上没有意义，仅用于方法验证。
# 生产模拟请使用 run_nvt.py。
# ==============================================================================

# 输入结构文件
NPT_INPUT_STRUCTURE = '/home/caoxiangyu/delta_painn_lammps/ase_painn/output/20260310_151844_minimize/optimized_structure.xyz'

# 时间步长（单位：fs）
NPT_TIMESTEP_FS = 0.1

# 模拟总步数
NPT_TOTAL_STEPS = 20000

# 目标温度（单位：K）
NPT_TEMPERATURE_K = 300.0

# 目标压强（单位：bar）
NPT_PRESSURE_BAR = 1.01325

# 恒温器时间常数（单位：fs，控制温度弛豫速度）
NPT_TTIME_FS = 200.0

# 压强弛豫时间常数平方（单位：fs²，控制体积弛豫速度）
NPT_PFACTOR_FS2 = 50000.0

# 输出到日志文件的间隔（步数）
NPT_LOG_INTERVAL = 10

# 输出到终端的间隔（步数，应为 NPT_LOG_INTERVAL 的整数倍）
NPT_TERMINAL_INTERVAL = 100

# 是否输出全部信息（True 时额外输出 V、Etot、Epot、Ekin）
NPT_VERBOSE = False

# 日志文件名
NPT_LOG_FILE = 'npt_info.log'

# 轨迹文件名
NPT_TRAJECTORY_FILE = 'npt_md.traj'

# SCC 精度（NPT 需开启应力计算）
NPT_SCC_TOLERANCE = SCC_TOLERANCE_NORMAL

# ==============================================================================
# 第9部分：分析参数
# ==============================================================================

# 跳过的预热步数（不参与统计计算，仅影响统计输出，不影响图形显示）
ANALYZE_SKIP_STEPS = 300

# 移动平均窗口大小（步数）
ANALYZE_MOVING_AVG_WINDOW = 100

# 输出图片 DPI
ANALYZE_DPI = 300

# ==============================================================================
# 第10部分：Restart / Checkpoint 参数
# ==============================================================================

# 每多少步保存一次 checkpoint
CHECKPOINT_INTERVAL = 500

# checkpoint 文件名
CHECKPOINT_FILE = '/home/caoxiangyu/delta_painn_lammps/ase_painn/output/20260313_192842_npt/checkpoint.pkl'

# None = 新模拟；填路径则从断点续算
RESTART_FROM = CHECKPOINT_FILE

# ==============================================================================
# 第11部分：退火模拟参数
# ==============================================================================

# 输入结构文件
ANNEAL_INPUT_STRUCTURE = '/home/caoxiangyu/delta_painn_lammps/ase_painn/output/20260310_151844_minimize/optimized_structure.xyz'

# 起始温度（K）
ANNEAL_T_START_K = 300.0

# 目标温度（K）
ANNEAL_T_END_K = 600.0

# 总步数
ANNEAL_TOTAL_STEPS = 20000

# 时间步长（fs）
ANNEAL_TIMESTEP_FS = 0.1

# Langevin 摩擦系数（1/fs）
ANNEAL_FRICTION = 0.05

# 日志间隔（步数）
ANNEAL_LOG_INTERVAL = 10

# 终端输出间隔（步数）
ANNEAL_TERMINAL_INTERVAL = 100

# 是否输出详细信息（True 时额外输出 Etot、Epot、Ekin）
ANNEAL_VERBOSE = False

# 日志文件名
ANNEAL_LOG_FILE = 'anneal_info.log'

# 轨迹文件名
ANNEAL_TRAJECTORY_FILE = 'anneal_md.traj'

# SCC 精度
ANNEAL_SCC_TOLERANCE = SCC_TOLERANCE_NORMAL

# ==============================================================================
# 第12部分：后处理分析参数
# ==============================================================================

# --- RDF（径向分布函数）---
RDF_CUTOFF      = 8.0      # Å
RDF_NBINS       = 200
RDF_SKIP_FRAMES = 100      # 跳过前 N 帧（预热）
RDF_PAIRS       = [('O', 'O'), ('O', 'H'), ('H', 'H')]

# --- MSD（均方位移）---
MSD_MAX_LAG     = 500      # 最大时间滞后（步数）
MSD_SKIP_FRAMES = 100

# --- VDOS（振动态密度）---
VDOS_MAX_LAG    = 200      # VACF 截断长度（步数）
VDOS_SKIP_FRAMES = 100

# --- H-bond（氢键分析）---
HBOND_OO_CUTOFF    = 3.5   # O···O 距离阈值（Å）
HBOND_ANGLE_CUTOFF = 30.0  # O-H···O 角度阈值（度）
HBOND_SKIP_FRAMES  = 100

# --- Block averaging（误差估计）---
BLOCK_SIZE = 50            # 分块大小（步数）


# ==============================================================================
# 第13部分：多肽体系参数
# ==============================================================================

# 是否使用 PaiNN Delta 修正（True = DFTB3+D3+PaiNN，False = 纯 DFTB3+D3）
USE_PAINN = False

# 体系周期性（True = PBC+Ewald+kpts，False = 真空，关闭 Ewald 和 kpts）
SYSTEM_PERIODIC = True

# DFTB3 Hubbard 导数补充（3ob-3-1 标准值）
# 第3部分已有 H=-0.1857, O=-0.1575
DFTB_HUBBARD_C = -0.1492     # 碳
DFTB_HUBBARD_N = -0.1535     # 氮
DFTB_HUBBARD_S = -0.11       # 硫（Met、Cys 等含硫氨基酸）

# 多肽分析工具参数
RMSD_SKIP_FRAMES     = 100   # 跳过预热帧
DIHEDRAL_SKIP_FRAMES = 100
RG_SKIP_FRAMES       = 100
SS_SKIP_FRAMES       = 100   # 二级结构分析预热帧

# RMSD 骨架原子选择
# True = 仅 Cα 原子（需 PDB 拓扑确认位置），False = N+CA+C+O 四原子骨架
RMSD_BACKBONE_ONLY = True


if __name__ == '__main__':
    print("配置加载正常")
    print(f"  DFTB 可执行文件: {DFTB_EXECUTABLE}")
    print(f"  DFTB 参数集目录: {DFTB_PARAMETER_SET_DIR}")
    print(f"  PaiNN 模型路径:  {PAINN_MODEL_FILE}")
    print(f"  OMP 线程数: {OMP_NUM_THREADS}, Torch 线程数: {TORCH_NUM_THREADS}")
    print(f"  USE_PAINN: {USE_PAINN}  |  SYSTEM_PERIODIC: {SYSTEM_PERIODIC}")
