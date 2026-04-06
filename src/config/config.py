# ==============================================================================
# config.py —— 唯一用户配置入口
#
# 说明：修改此文件中的参数即可控制所有模拟行为。
#       各运行脚本（run_minimize.py / run_nve.py 等）均从此处读取配置，
#       无需再进入子目录逐文件修改。
#       本文件按用途划分为稳定的命名部分，便于长期维护与查找。
# ==============================================================================

# ==============================================================================
# 全局参数
# ==============================================================================

# 是否使用 PaiNN Delta 修正（True = DFTB3+D3+PaiNN，False = 纯 DFTB3+D3）
# 对所有体系、所有模拟脚本全局生效。
USE_PAINN = False

# 体系周期性（True = PBC+Ewald+kpts，False = 真空，关闭 Ewald 和 kpts）
# 对所有结构读取、计算器构建和 MD 任务全局生效。
SYSTEM_PERIODIC = False

# DFTB+ 计算标签（临时文件前缀，如 'h2o' → h2o_nvt.hsd / h2o_nvt.out）
# 建议按体系名称设置；同样对所有 DFTB+ 任务全局生效。
DFTB_LABEL = 'gen_0'

# ==============================================================================
# 路径与模型
# ==============================================================================

# DFTB+ 可执行文件完整路径
DFTB_EXECUTABLE = '/home/caoxiangyu/miniconda3/envs/ase_painn/bin/dftb+'

# DFTB+ 3ob-3-1 参数集目录（末尾不要加斜杠）
DFTB_PARAMETER_SET_DIR = '/home/caoxiangyu/3ob-3-1'

# PaiNN Delta 模型文件路径（best_inference_model 目录）
PAINN_MODEL_FILE = '/home/caoxiangyu/delta_painn_lammps/dset_1600_delta/best_inference_model'

# PaiNN 截断半径（单位：Angstrom）
PAINN_CUTOFF_RADIUS = 5.0

# ==============================================================================
# 并行与运行环境
# ==============================================================================

# OpenMP 线程数（控制 DFTB+ 并行）
OMP_NUM_THREADS = 4

# PyTorch 线程数（控制 PaiNN 推理）
TORCH_NUM_THREADS = 4

# ==============================================================================
# DFTB3 / 3OB / D3 方法参数
# ==============================================================================

# --- SCC 收敛精度三档 ---
# 高精度（几何优化用）
SCC_TOLERANCE_TIGHT = 1e-8
# 标准精度（MD 模拟用，推荐）
SCC_TOLERANCE_NORMAL = 1e-6
# 低精度（快速测试用）
SCC_TOLERANCE_LOOSE = 1e-5

# 最大 SCC 迭代次数
DFTB_MAX_SCC_ITERATIONS = 1000

# SCC Mixer（可选，None 使用 DFTB+ 默认 Broyden）
# Anderson 可抑制电荷振荡，测试表明对批次失败结构收敛率 65.9%（138 中 91 个）
# 设为 None 禁用自定义 mixer，使用默认值
DFTB_MIXER = None  # 或 'Anderson { History = 20 }'

# 是否开启完整第三阶修正（标准 DFTB3）
DFTB_THIRD_ORDER_FULL = 'Yes'

# H-X 短程阻尼指数（3OB 参数集推荐 zeta = 4.0）
DFTB_H_CORRECTION_EXPONENT = 4.0

# 3ob-3-1 参数集对应的 Hubbard 导数
DFTB_HUBBARD_H = -0.1857
DFTB_HUBBARD_C = -0.1492
DFTB_HUBBARD_N = -0.1535
DFTB_HUBBARD_O = -0.1575
DFTB_HUBBARD_S  = -0.11
DFTB_HUBBARD_Br = -0.0573
DFTB_HUBBARD_Ca = -0.0340
DFTB_HUBBARD_Cl = -0.0697
DFTB_HUBBARD_F  = -0.1623
DFTB_HUBBARD_I  = -0.0433
DFTB_HUBBARD_K  = -0.0339
DFTB_HUBBARD_Mg = -0.02
DFTB_HUBBARD_Na = -0.0454
DFTB_HUBBARD_P  = -0.14
DFTB_HUBBARD_Zn = -0.03

# 周期体系 Ewald 参数（仅 SYSTEM_PERIODIC=True 时生效）
DFTB_EWALD_PARAMETER = '0.35'

# D3 色散修正参数（BJ 阻尼，适配 DFTB3-D3(BJ)）
D3_DAMPING = 'bj'
D3_S6 = 1.0
D3_S8 = 3.209
D3_A1 = 0.746
D3_A2 = 4.191
D3_ALPHA6 = 14

# ==============================================================================
# 共享运行参数（Checkpoint / Restart / Handoff）
# ==============================================================================

# 每多少步保存一次 checkpoint
CHECKPOINT_INTERVAL = 100

# checkpoint 文件名（单阶段运行时写入当前输出目录；工作流模式写入各阶段子目录）
CHECKPOINT_FILE = 'checkpoint.pkl'

# None = 新模拟；填绝对路径或相对路径则从指定 checkpoint 做“同一阶段续算”
# 跨阶段接力请使用各阶段的 *_HANDOFF_FROM，或运行脚本/工作流的 handoff_from 接口。
RESTART_FROM = None

# ==============================================================================
# 工作流参数
# ==============================================================================

# 默认工作流阶段。推荐：['minimize', 'nve', 'nvt']
# 含频率验证：['minimize', 'freq', 'nve', 'nvt']（minimize 后验证结构为真极小）
# 如需在 NVT 后继续做实验性 NPT，请显式加入 'npt'

# WORKFLOW_STAGES = ['minimize', 'freq']
WORKFLOW_STAGES = ['ts', 'freq', 'irc']

# 工作流根目录名；实际输出目录格式为 output/YYYYMMDD/YYYYMMDD_HHMMSS_workflow/
WORKFLOW_ROOT_NAME = 'workflow'

# True = 允许从已有 workflow_status.json 继续；新工作流不受影响
WORKFLOW_RESUME = True

# 指定已有 workflow 根目录后，可直接从该目录继续运行；None = 新建工作流目录
WORKFLOW_RESUME_DIRECTORY = None

# True = 工作流中自动生成各阶段分析图；False = 仅计算门控指标，不画图
WORKFLOW_ENABLE_ANALYSIS = True

# 工作流失败策略。推荐保持 True，任一关键阶段失败后立即停止下游阶段。
WORKFLOW_STOP_ON_FAILURE = True

# 频率计算门控：允许的最大虚频数。0 = 要求真极小（无虚频）；> 0 宽松
WORKFLOW_FREQ_MAX_IMAGINARY_MODES = 1

# 过渡态门控：要求曲率为负（true saddle point）且输出结构存在
WORKFLOW_TS_REQUIRE_NEGATIVE_CURVATURE = True

# IRC 门控：要求正反方向均收敛且正向终点结构存在
WORKFLOW_IRC_REQUIRE_BOTH_DIRECTIONS = True

# NVE 门控：R = std(Etot) / std(Ekin) 必须小于该阈值
WORKFLOW_NVE_MAX_R = 1e-3

# NVT 门控：平均温度相对偏差不得超过该比例（10%）
WORKFLOW_NVT_MAX_TEMP_DEVIATION_RATIO = 0.10

# NPT 门控：平均温度/压强相对偏差不得超过该比例
WORKFLOW_NPT_MAX_TEMP_DEVIATION_RATIO = 0.10
WORKFLOW_NPT_MAX_PRESSURE_DEVIATION_RATIO = 0.20

# ==============================================================================
# 几何优化参数
# ==============================================================================

# 输入结构文件（相对于 src/ 目录，或绝对路径）
MINIMIZE_INPUT_STRUCTURE = '/home/caoxiangyu/delta_painn_lammps/ase_painn/structure/structure.xyz'

# 力收敛阈值（eV/Å）
MINIMIZE_FORCE_CONVERGENCE = 0.01

# 优化器类型：'LBFGS' 或 'BFGS'
MINIMIZE_OPTIMIZER = 'LBFGS'

# 输出到日志文件的间隔（步数，建议每步都记录）
MINIMIZE_LOG_INTERVAL = 1

# 输出到终端的间隔（步数，应为 MINIMIZE_LOG_INTERVAL 的整数倍）
MINIMIZE_TERMINAL_INTERVAL = 10

# 是否输出全部信息（True 时额外输出当前势能）
MINIMIZE_VERBOSE = False

# 优化后输出结构文件名
MINIMIZE_OUTPUT_STRUCTURE = 'optimized_structure.xyz'

# 优化轨迹文件名
MINIMIZE_TRAJECTORY_FILE = 'minimize.traj'

# 日志文件名（记录每步力收敛情况）
MINIMIZE_LOG_FILE = 'minimize_info.log'

# SCC 精度（优化时使用高精度）
MINIMIZE_SCC_TOLERANCE = SCC_TOLERANCE_TIGHT

# ==============================================================================
# NVE 参数
# ==============================================================================

# 输入结构文件（应为优化后的结构）
NVE_INPUT_STRUCTURE = '/home/caoxiangyu/delta_painn_lammps/ase_painn/output/20260310_151844_minimize/optimized_structure.xyz'

# 跨阶段接力 checkpoint。None = fresh 启动；填写路径后恢复位置/速度/晶胞，但当前 NVE 仍从 0 步计数。
NVE_HANDOFF_FROM = None

# 初始温度（用于 Maxwell-Boltzmann 分布，单位：K）
NVE_INITIAL_TEMPERATURE_K = 300.0

# 时间步长（单位：fs）
NVE_TIMESTEP_FS = 0.1

# 模拟总步数（20000 步 = 2.0 ps）
NVE_TOTAL_STEPS = 20000

# 输出到日志文件的间隔（步数）
NVE_LOG_INTERVAL = 5

# 输出到终端的间隔（步数，应为 NVE_LOG_INTERVAL 的整数倍）
NVE_TERMINAL_INTERVAL = 50

# 是否输出全部信息（True 时额外输出温度）
NVE_VERBOSE = False

# NVE 结束时保存的末态结构文件名
NVE_OUTPUT_STRUCTURE = 'final_nve.xyz'

# 轨迹文件名
NVE_TRAJECTORY_FILE = 'nve_md.traj'

# 日志文件名
NVE_LOG_FILE = 'nve_info.log'

# SCC 精度（MD 使用标准精度）
NVE_SCC_TOLERANCE = SCC_TOLERANCE_NORMAL

# ==============================================================================
# NVT 参数（Langevin 恒温器）
# ==============================================================================

# 输入结构文件
NVT_INPUT_STRUCTURE = '/home/caoxiangyu/delta_painn_lammps/ase_painn/output/20260310_151844_minimize/optimized_structure.xyz'

# 跨阶段接力 checkpoint。None = fresh 启动；填写路径后恢复位置/速度/晶胞，但当前 NVT 仍从 0 步计数。
NVT_HANDOFF_FROM = None

# 目标温度（单位：K）
NVT_TEMPERATURE_K = 300.0

# 时间步长（单位：fs）
NVT_TIMESTEP_FS = 0.05

# 模拟总步数（20000 步 = 1.0 ps）
NVT_TOTAL_STEPS = 20000

# Langevin 摩擦系数（单位：1/fs，越大控温越强，但可能影响动力学）
NVT_FRICTION = 0.05

# 输出到日志文件的间隔（步数）
NVT_LOG_INTERVAL = 10

# 输出到终端的间隔（步数，应为 NVT_LOG_INTERVAL 的整数倍）
NVT_TERMINAL_INTERVAL = 100

# 是否输出全部信息（True 时额外输出 Etot、Epot、Ekin）
NVT_VERBOSE = False

# NVT 结束时保存的末态结构文件名
NVT_OUTPUT_STRUCTURE = 'final_nvt.xyz'

# 轨迹文件名
NVT_TRAJECTORY_FILE = 'nvt_md.traj'

# 日志文件名
NVT_LOG_FILE = 'nvt_info.log'

# SCC 精度
NVT_SCC_TOLERANCE = SCC_TOLERANCE_NORMAL

# ==============================================================================
# NPT 参数（实验性功能）
#
# ！！！警告！！！
# 当前 PaiNN Delta 模型未训练应力数据，压强预测不可靠！
# NPT 模拟结果在物理上没有意义，仅用于方法验证。
# 生产模拟请使用 run_nvt.py。
# ==============================================================================

# 输入结构文件
NPT_INPUT_STRUCTURE = '/home/caoxiangyu/delta_painn_lammps/ase_painn/output/20260315_204624_nvt/final_nvt.xyz'

# 跨阶段接力 checkpoint。None = fresh 启动；填写路径后恢复位置/速度/晶胞，但当前 NPT 仍从 0 步计数。
NPT_HANDOFF_FROM = None

# 目标温度（单位：K）
NPT_TEMPERATURE_K = 300.0

# 目标压强（单位：bar）
NPT_PRESSURE_BAR = 1.01325

# 时间步长（单位：fs）
NPT_TIMESTEP_FS = 0.05

# 模拟总步数
NPT_TOTAL_STEPS = 20000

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

# NPT 结束时保存的末态结构文件名
NPT_OUTPUT_STRUCTURE = 'final_npt.xyz'

# 轨迹文件名
NPT_TRAJECTORY_FILE = 'npt_md.traj'

# 日志文件名
NPT_LOG_FILE = 'npt_info.log'

# SCC 精度（NPT 需开启应力计算）
NPT_SCC_TOLERANCE = SCC_TOLERANCE_NORMAL

# ==============================================================================
# 退火模拟参数
# ==============================================================================

# 输入结构文件
ANNEAL_INPUT_STRUCTURE = '/home/caoxiangyu/delta_painn_lammps/ase_painn/output/20260310_151844_minimize/optimized_structure.xyz'

# 跨阶段接力 checkpoint。None = fresh 启动；填写路径后恢复位置/速度/晶胞，但当前 anneal 仍从 0 步计数。
ANNEAL_HANDOFF_FROM = None

# 起始温度（K）
ANNEAL_T_START_K = 300.0

# 目标温度（K）
ANNEAL_T_END_K = 600.0

# 时间步长（fs）
ANNEAL_TIMESTEP_FS = 0.1

# 总步数
ANNEAL_TOTAL_STEPS = 20000

# Langevin 摩擦系数（1/fs）
ANNEAL_FRICTION = 0.05

# 日志间隔（步数）
ANNEAL_LOG_INTERVAL = 10

# 终端输出间隔（步数）
ANNEAL_TERMINAL_INTERVAL = 100

# 是否输出详细信息（True 时额外输出 Etot、Epot、Ekin）
ANNEAL_VERBOSE = False

# 轨迹文件名
ANNEAL_TRAJECTORY_FILE = 'anneal_md.traj'

# 日志文件名
ANNEAL_LOG_FILE = 'anneal_info.log'

# SCC 精度
ANNEAL_SCC_TOLERANCE = SCC_TOLERANCE_NORMAL

# ==============================================================================
# 频率计算参数（有限差分 Hessian，基于 ASE Vibrations）
# ==============================================================================

# 输入结构文件（应为充分优化的结构，建议 Fmax < 0.01 eV/Å）
FREQ_INPUT_STRUCTURE = '/home/caoxiangyu/delta_painn_lammps/ase_painn/output/20260325_113403_workflow/01_minimize/optimized_structure.xyz'

# SCC 精度（频率计算需要高精度力，建议使用 TIGHT）
FREQ_SCC_TOLERANCE = SCC_TOLERANCE_TIGHT

# 有限差分位移步长（Å，ASE 默认 0.01）
FREQ_DELTA = 0.01

# 每个方向位移次数（2 = 中心差分 ±δ；4 = 高阶差分 ±δ, ±2δ）
FREQ_NFREE = 2

# 是否计算热力学量（ZPE、亥姆霍兹自由能）。仅对孤立分子有效（SYSTEM_PERIODIC=False）
FREQ_ENABLE_THERMO = False

# 热力学计算温度（K）
FREQ_THERMO_TEMPERATURE_K = 300.0

# 近零模式过滤阈值（meV）。低于此值的模式不参与热力学计算（分子有 6 个平动/转动近零模）
FREQ_ZERO_MODE_THRESHOLD_MEV = 5.0

# 频率输出文件名（CSV：mode_index, frequency_cm1, is_imaginary）
FREQ_OUTPUT_CSV = 'frequencies.csv'

# 振动摘要日志文件名
FREQ_LOG_FILE = 'freq_info.log'

# 虚频判定阈值（cm⁻¹）。仅 |freq| > 此值的负频率计为真正虚频，计入 n_imaginary_modes。
# 小于此值的负频率视为平动/转动数值噪声，不计入统计。
# 典型值：50 cm⁻¹（可区分 -788 cm⁻¹ 真实虚频与 -12 cm⁻¹ 数值噪声）
FREQ_IMAGINARY_THRESHOLD_CM1 = 50.0

# 振动谱 Lorentzian 展宽半宽（cm⁻¹）。0 = 仅 stick spectrum
FREQ_BROADENING_CM1 = 10.0

# 振动谱显示上限（cm⁻¹）
FREQ_SPECTRUM_MAX_CM1 = 4000.0

# ==============================================================================
# 过渡态搜索参数（Dimer 方法，基于 ASE MinModeTranslate）
#
# 注意：PaiNN Delta 模型基于近平衡构型训练，在过渡态几何处可能不可靠。
# 建议先用 USE_PAINN=False 进行 TS 搜索，确认后再用 PaiNN 验证。
# ==============================================================================

# 输入结构文件（应接近过渡态的猜测构型）
TS_INPUT_STRUCTURE = '/home/caoxiangyu/delta_painn_lammps/ase_painn/structure/xyz_output_0326/gen_0.xyz'

# SCC 精度（TS 搜索需要高精度力，建议使用 TIGHT）
TS_SCC_TOLERANCE = SCC_TOLERANCE_TIGHT

# 力收敛阈值（eV/Å，TS 通常不需要与 minimize 一样严格）
TS_FORCE_CONVERGENCE = 0.05

# 最大优化步数
TS_MAX_STEPS = 500

# 输出到终端的间隔（步数）
TS_TERMINAL_INTERVAL = 10

# 是否输出详细信息（True 时附加势能输出）
TS_VERBOSE = False

# 输出结构文件名（收敛后的过渡态构型）
TS_OUTPUT_STRUCTURE = 'ts_structure.xyz'

# 优化轨迹文件名
TS_TRAJECTORY_FILE = 'ts_search.traj'

# 优化日志文件名（MinModeTranslate 格式：步数、能量、Fmax、步长、曲率）
TS_LOG_FILE = 'ts_info.log'

# Dimer 控制参数日志（旋转细节）
TS_DIMER_LOG_FILE = 'dimer_control.log'

# Dimer 本征模日志
TS_EIGENMODE_LOG_FILE = 'dimer_eigenmode.log'

# --- Dimer 方法参数 ---

# 半 dimer 分离距离（Å）
TS_DIMER_SEPARATION = 0.0001

# 初始本征模方法：'gauss'（高斯随机位移）或 'displacement'（指定位移方向）
TS_DIMER_INITIAL_EIGENMODE_METHOD = 'gauss'

# 高斯随机位移标准差（Å，仅 initial_eigenmode_method='gauss' 时生效）
TS_DIMER_GAUSS_STD = 0.1

# 最大平移步长（Å）
TS_DIMER_MAX_TRANSLATION = 0.1

# 每步最大旋转次数
TS_DIMER_MAX_NUM_ROT = 1

# 是否使用共轭梯度法平移
TS_DIMER_CG_TRANSLATION = True

# 随机种子（None = 不固定；设为整数可复现初始本征模）
TS_DIMER_RANDOM_SEED = None

# ==============================================================================
# IRC（内禀反应坐标）参数
#
# 从过渡态沿虚频方向追踪最小能量路径到反应物和产物。
# 使用质量加权最速下降法（Mass-Weighted Steepest Descent）。
# 需要收敛的 TS 结构和虚频本征模（来自 Dimer 日志或频率计算）。
#
# 注意：PaiNN Delta 模型基于近平衡构型训练，IRC 路径上的中间体可能超出
# 训练分布，能量/力修正可能不可靠。建议先用 USE_PAINN=False 进行 IRC 追踪。
# ==============================================================================

# 输入过渡态结构文件（默认从工作流 handoff 获取；单独运行时需显式指定）
IRC_INPUT_STRUCTURE = None

# 本征模来源：
#   'auto'      — 优先使用 dimer 本征模日志，其次使用 freq Hessian 缓存
#   'dimer'     — 仅使用 dimer 本征模日志（需提供 IRC_EIGENMODE_FILE）
#   'frequency' — 仅使用频率计算的 Hessian（需提供 IRC_FREQ_CACHE_DIR）
IRC_EIGENMODE_SOURCE = 'auto'

# Dimer 本征模日志文件路径（IRC_EIGENMODE_SOURCE='dimer' 或 'auto' 时使用）
# 在工作流模式下由 workflow 自动从 ts 阶段结果中提取；单独运行时需手动指定
IRC_EIGENMODE_FILE = None

# 频率计算缓存目录（IRC_EIGENMODE_SOURCE='frequency' 或 'auto' 时使用）
# 通常为 run_freq.py 输出目录；工作流模式下自动从 freq 阶段结果提取
IRC_FREQ_CACHE_DIR = None

# SCC 精度（IRC 需要高精度力，建议使用 TIGHT）
IRC_SCC_TOLERANCE = SCC_TOLERANCE_TIGHT

# 每步质量加权位移大小（Å·amu^0.5）
IRC_STEP_SIZE = 0.02

# 每个方向的最大步数
IRC_MAX_STEPS = 500

# 力收敛阈值（eV/Å，RMS 力 < 此值时视为到达极小点）
IRC_FORCE_CONVERGENCE = 0.05

# 能量变化收敛阈值（eV，连续两步 |ΔE| < 此值时额外终止）
IRC_ENERGY_CONVERGENCE = 1e-4

# 初始沿本征模方向的偏移距离（Å），用于离开鞍点奇点
IRC_INITIAL_DISPLACEMENT = 0.05

# 输出到终端的间隔（步数，每方向）
IRC_TERMINAL_INTERVAL = 5

# 是否输出详细信息（True 时附加势能输出）
IRC_VERBOSE = False

# 正向终点结构文件名（产物侧，workflow handoff 使用此文件）
IRC_FORWARD_STRUCTURE = 'irc_forward.xyz'

# 反向终点结构文件名（反应物侧）
IRC_REVERSE_STRUCTURE = 'irc_reverse.xyz'

# 完整 IRC 路径轨迹文件名（反向路径 + TS + 正向路径）
IRC_PATH_TRAJECTORY = 'irc_path.traj'

# IRC 能量数据文件名（CSV：step, direction, energy_eV, rms_force, reaction_coordinate）
IRC_ENERGIES_FILE = 'irc_energies.csv'

# IRC 日志文件名
IRC_LOG_FILE = 'irc_info.log'

# ==============================================================================
# 通用分析参数
# ==============================================================================

# 跳过的预热步数（不参与统计计算，仅影响统计输出，不影响图形显示）
ANALYZE_SKIP_STEPS = 300

# 移动平均窗口大小（步数）
ANALYZE_MOVING_AVG_WINDOW = 100

# 输出图片 DPI
ANALYZE_DPI = 300

# ==============================================================================
# 专项分析参数
# ==============================================================================

# --- RDF（径向分布函数）---
RDF_CUTOFF = 8.0
RDF_NBINS = 200
RDF_SKIP_FRAMES = 100
RDF_PAIRS = [('O', 'O'), ('O', 'H'), ('H', 'H')]

# --- MSD（均方位移）---
MSD_MAX_LAG = 500
MSD_SKIP_FRAMES = 100

# --- VDOS（振动态密度）---
VDOS_MAX_LAG = 200
VDOS_SKIP_FRAMES = 100

# --- H-bond（氢键分析）---
HBOND_OO_CUTOFF = 3.5
HBOND_ANGLE_CUTOFF = 30.0
HBOND_SKIP_FRAMES = 100

# --- Block averaging（误差估计）---
BLOCK_SIZE = 50

# --- 适用于多肽/大分子体系的专项分析参数 ---
RMSD_SKIP_FRAMES = 100
DIHEDRAL_SKIP_FRAMES = 100
RG_SKIP_FRAMES = 100
SS_SKIP_FRAMES = 100

# True = 仅 Cα 原子（需 PDB 拓扑确认位置），False = N+CA+C+O 四原子骨架
RMSD_BACKBONE_ONLY = True

# True = 仅重原子（非H），False = 所有原子（含H）
RMSD_HEAVY_ONLY = True


if __name__ == '__main__':
    print('配置加载正常')
    print(f'  USE_PAINN: {USE_PAINN}  |  SYSTEM_PERIODIC: {SYSTEM_PERIODIC}')
    print(f'  DFTB_LABEL: {DFTB_LABEL}')
    print(f'  DFTB 可执行文件: {DFTB_EXECUTABLE}')
    print(f'  DFTB 参数集目录: {DFTB_PARAMETER_SET_DIR}')
    print(f'  PaiNN 模型路径:  {PAINN_MODEL_FILE}')
    print(f'  OMP 线程数: {OMP_NUM_THREADS}, Torch 线程数: {TORCH_NUM_THREADS}')
