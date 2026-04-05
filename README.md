# 半经验 + Delta 机器学习势 MD 框架使用文档

## 目录

- [1. 项目定位](#1-项目定位)
- [2. 方法论](#2-方法论)
  - [2.1 Delta Learning 策略](#21-delta-learning-策略)
  - [2.2 计算器架构](#22-计算器架构)
  - [2.3 参数选择依据](#23-参数选择依据)
  - [2.4 代码架构](#24-代码架构)
  - [2.5 标准工作流程](#25-标准工作流程)
- [3. 配置文件详解](#3-配置文件详解srcconfigconfigpy)
- [4. 模拟功能](#4-模拟功能)
  - [4.1 首次配置](#41-首次配置)
  - [4.2 几何优化](#42-几何优化simulationrun_minimizepy)
  - [4.3 NVE 微正则系综](#43-nve-微正则系综simulationrun_nvepy)
  - [4.4 NVT 正则系综](#44-nvt-正则系综simulationrun_nvtpy推荐)
  - [4.5 NPT 等温等压系综](#45-npt-等温等压系综simulationrun_nptpy实验性)
  - [4.6 退火模拟](#46-退火模拟simulationrun_annealpy)
  - [4.7 断点续算](#47-断点续算checkpoint--restart)
  - [4.8 频率计算](#48-频率计算simulationrun_freqpy)
  - [4.9 过渡态搜索](#49-过渡态搜索simulationrun_tspy)
  - [4.10 内禀反应坐标](#410-内禀反应坐标simulationrun_ircpy)
  - [4.11 批量数据集生成](#411-批量数据集生成scriptsbatch_dataset_genpy)
- [5. 后处理分析](#5-后处理分析)
  - [5.1 能量 / 温度 / 压强统计](#51-能量--温度--压强统计analysisanalyzepy)
  - [5.2 径向分布函数](#52-径向分布函数analysisrdfpy)
  - [5.3 均方位移](#53-均方位移analysismsdpy)
  - [5.4 振动态密度](#54-振动态密度analysisvdospy)
  - [5.5 氢键分析](#55-氢键分析analysishbondpy)
  - [5.6 骨架 RMSD / RMSF](#56-骨架-rmsd--rmsfanalysisrmsdpy)
  - [5.7 Ramachandran 图](#57-ramachandran-图analysisdihedralspy)
  - [5.8 回旋半径与末端距离](#58-回旋半径与末端距离analysisrgpy)
  - [5.9 二级结构时序](#59-二级结构时序analysissecondary_structurepy)
  - [5.10 振动频率谱](#510-振动频率谱analysisfreqpy)
- [6. 已验证实验记录](#6-已验证实验记录)
  - [6.1 NVE 数值稳定性测试](#61-nve-数值稳定性测试)
  - [6.2 NVT Langevin 摩擦系数扫描](#62-nvt-langevin-摩擦系数扫描)
  - [6.3 NPT 应力模型验证](#63-npt-应力模型验证)
- [附录：完整目录结构](#附录完整目录结构)

## 1. 项目定位

本项目是一套**通用的半经验量子化学 + Delta 机器学习势分子动力学框架**，核心目标是：

> 以半经验方法（DFTB3+D3）提供可扩展的量子力学基准，用机器学习势（PaiNN）学习其与高精度参考方法之间的能量/力残差，在接近第一性原理精度的同时，将计算代价控制在可用于纳秒尺度 MD 的水平。

框架本身对体系没有限制。当前已配置并验证的体系包括液态水和多肽；通过修改配置文件和替换 PaiNN 模型，可扩展至任意包含 H/C/N/O/S 元素的分子体系。

**依赖环境**：ASE · DFTB+ · SchNetPack · PyTorch

---

## 2. 方法论

### 2.1 Delta Learning 策略

Delta learning 的核心思想是将势能面分解为**半经验基准**与**神经网络残差修正**两部分：

```
E_total = E_base  +  ΔE_ML
F_total = F_base  +  ΔF_ML
```

ML 模型的训练目标仅为两种方法之间的残差：

```
ΔE = E_参考（高精度）  -  E_base（DFTB3+D3）
ΔF = F_参考（高精度）  -  F_base（DFTB3+D3）
```

相比直接拟合势能面，这一策略有以下优势：

| 优势 | 机制 |
|------|------|
| 训练数据需求量少 | 残差曲面比绝对势能面更平滑，方差更小 |
| 外推稳健性强 | 半经验基准覆盖了主要物理先验（键合、电荷分布、色散） |
| 精度上限高 | 残差可逼近任意高精度参考方法（CCSD(T)、杂化 DFT 等） |
| 计算代价可控 | DFTB3 预因子极小（小基组 + 参数化积分），ML 推理开销远低于 DFT |

### 2.2 计算器架构

混合计算器由三层叠加，通过 ASE `SumCalculator` 组合，由 `src/simulation/calculators.py` 的 `create_hybrid_calculator()` 统一封装：

| 层 | 工具 | 职责 |
|----|------|------|
| L1：DFTB3 基准 | DFTB+ + `3ob-3-1` 参数集 | 半经验量化基准，提供电子结构、键合与电荷描述 |
| L2：色散修正 | ASE DFTD3（BJ 阻尼） | 补偿 DFTB3 缺失的长程 London 色散（vdW 相互作用） |
| L3：Delta ML | SchNetPack `SpkCalculator`（PaiNN） | 神经网络修正 L1+L2 与高精度参考之间的残差 |

当 `USE_PAINN=False` 时，L3 被跳过，退化为纯 DFTB3+D3 模式，用于基准测试或无 ML 模型的新体系探索。

### 2.3 参数选择依据

#### DFTB3 核心参数（`config.py` 的“DFTB3 / 3OB / D3 方法参数”部分）

| 参数 | 取值 | 选择依据 |
|------|------|---------|
| 参数集 | `3ob-3-1` | 专为有机/生物体系（H/C/N/O/S）设计的第三阶参数集 |
| `ThirdOrderFull` | `Yes` | 启用完整三阶 SCC 修正；这是 DFTB+ 手册所对应的标准 DFTB3 路线 |
| `HCorrection Exponent` | `4.0` | 3OB 参数集 README 推荐的 H-X 短程阻尼指数（zeta），用于稳定 O-H/N-H 短程相互作用 |
| `EwaldParameter` | `0.35` | 周期体系 Ewald 实/倒空间分配系数（`SYSTEM_PERIODIC=True` 时生效） |
| `SCCTolerance` | `1e-6`（MD）/ `1e-8`（优化） | SCC 自洽迭代的电荷密度收敛阈值（eV），决定每步电子结构求解的精度。框架定义三档：**TIGHT**（`1e-8`）用于几何优化，确保力/能量梯度精确；**NORMAL**（`1e-6`）用于 MD 模拟，平衡精度与速度；**LOOSE**（`1e-5`）仅用于快速功能测试。NVE 实测（192 原子水盒）表明，在 0.1 fs 步长下从 `1e-6` 提升至 `1e-8` 对能量守恒（R 值）改善有限，而计算耗时显著增加，因此 MD 推荐 `1e-6`。最大 SCC 迭代次数固定为 1000（`DFTB_MAX_SCC_ITERATIONS`），对正常体系绑定足够 |

> **单步耗时参考**（192 原子水盒，DFTB3+D3+PaiNN，OMP=24）：
>
> | SCCTolerance | 任务类型 | 每步耗时 | 说明 |
> |-------------|---------|---------|------|
> | `1e-5` | NVE（0.5 fs） | ~3.96 s | 能量守恒差（R > 1e-2） |
> | `1e-6` | NVE（0.5 fs） | ~4.35 s | 可用（R ~1e-3） |
> | `1e-6` | NVE（0.1 fs） | ~4.82 s | **推荐**（R < 1e-3） |
> | `1e-8` | Minimize（LBFGS） | ~2.8 s | 几何优化用 |
>
> 从 `1e-5` → `1e-6` 每步仅增加 ~10%，但 R 值改善一个数量级；详见 [§6.1 NVE 数值稳定性测试](#61-nve-数值稳定性测试)。
> Minimize 每步耗时反而低于 NVE，是因为 LBFGS 优化过程中结构始终接近平衡态，SCC 迭代收敛快（迭代次数少）；而 MD 模拟中每步构型偏离平衡较远，SCC 需要更多迭代才能收敛。

#### Hubbard 导数（来源：3ob-3-1 参数集 skf 文件，Gaus et al. JCTC 2011–2014）

这些值是 DFTB3 第三阶修正的必要参数，描述 Hubbard U 对局域电荷的响应速率，**必须与 3ob-3-1 的 skf 文件配套使用**（DFTB+ 手册第49页说明了该关键字用途，具体数值由参数集文档提供）：

| 元素 | 值（a.u.） |
|------|-----------|
| H    | −0.1857   |
| C    | −0.1492   |
| N    | −0.1535   |
| O    | −0.1575   |
| S    | −0.1100   |

#### D3 色散修正参数（`config.py` 的“DFTB3 / 3OB / D3 方法参数”部分）

BJ 阻尼方案，参数值来自 DFTB+ 手册附录 F 中针对 3ob-3-1 的专用拟合：

| 参数 | 取值 | 含义 |
|------|------|------|
| `s6` | 1.0 | C₆ 项缩放（DFT-D3 框架下绝大多数方法的标准值） |
| `s8` | 3.209 | C₈ 项缩放，控制中程色散强度 |
| `a1` | 0.746 | BJ 阻尼中 R₀ 的缩放系数 |
| `a2` | 4.191 | BJ 阻尼偏移量（Bohr） |

#### PaiNN 模型

- 截断半径：5.0 Å（需与训练时保持一致）
- 输出：能量（eV）与力（eV/Å）
- 当前模型未包含应力（stress）训练，NPT 系综下压强预测不可靠

### 2.4 代码架构

`src/` 目录按职责分为三个子包：

`src/` 根目录不再保留 Python 脚本；所有入口与工具均放在 `config/`、`simulation/`、`analysis/` 内。

```
src/
├── config/
│   ├── config.py            ← 唯一配置入口，所有参数在此修改
│   └── __init__.py
├── simulation/
│   ├── calculators.py       ← 计算器工厂（动态元素支持、USE_PAINN 开关）
│   ├── run_minimize.py      ← 几何优化
│   ├── run_nve.py           ← NVE 能量守恒验证
│   ├── run_nvt.py           ← NVT 生产模拟（推荐）
│   ├── run_npt.py           ← NPT 等温等压模拟（实验性）
│   ├── run_anneal.py        ← 退火/淬火模拟
│   └── run_workflow.py      ← 统一工作流入口
└── analysis/
    ├── analyze.py           ← 能量/温度/压强统计
    ├── rdf.py               ← 径向分布函数
    ├── msd.py               ← 均方位移与扩散系数
    ├── vdos.py              ← 振动态密度（VACF-FFT）
    ├── hbond.py             ← 氢键分析（通用，支持 O/N 供受体）
    ├── convert.py           ← 轨迹格式转换
    ├── rmsd.py              ← 骨架 RMSD/RMSF（Kabsch 对齐）
    ├── dihedrals.py         ← φ/ψ 二面角与 Ramachandran 图
    ├── rg.py                ← 回旋半径与末端距离
    └── secondary_structure.py  ← 二级结构时序分析
```

每次运行自动输出到带时间戳的独立目录，历史结果不被覆盖：

```
output/YYYYMMDD/YYYYMMDD_HHMMSS_<task>/
```

### 2.5 标准工作流程

```
1. 修改 config/config.py
   - 全局参数：`USE_PAINN`、`SYSTEM_PERIODIC`、`DFTB_LABEL`
   - 路径与模型：DFTB 可执行、参数集、PaiNN 模型
        ↓
2. python simulation/run_workflow.py
   → 自动执行 minimize -> nve -> nvt
   → 每个阶段自动写入独立子目录和 workflow_status.json
   → NVE/NVT 自动分析并执行门控
        ↓
3. 若需中断后继续：
   python simulation/run_workflow.py --resume-dir output/YYYYMMDD/YYYYMMDD_HHMMSS_workflow
        ↓
4. 如需手动逐阶段控制，仍可分别运行：
   python simulation/run_minimize.py
   python simulation/run_nve.py
   python simulation/run_nvt.py

可选：
   python simulation/run_anneal.py    退火/构象搜索
   python simulation/run_freq.py      频率计算（优化后验证 / 热力学量）
   python simulation/run_ts.py        过渡态搜索（Dimer 方法，单端 TS）
   python simulation/run_irc.py       IRC 追踪（从 TS 追踪最小能量路径）
   python simulation/run_npt.py       体积弛豫（需应力训练模型）
   或将 'freq' / 'ts' / 'irc' / 'npt' 加入 WORKFLOW_STAGES 交给统一工作流执行
   含频率验证：WORKFLOW_STAGES = ['minimize', 'freq', 'nve', 'nvt']
   过渡态工作流：WORKFLOW_STAGES = ['ts', 'freq']
   完整反应路径工作流：WORKFLOW_STAGES = ['ts', 'freq', 'irc']
```

---

## 3. 配置文件详解（`src/config/config.py`）

所有参数按 14 个命名部分组织，用户只需编辑此文件：

| 部分 | 内容 |
|------|------|
| 全局参数 | `USE_PAINN`、`SYSTEM_PERIODIC`、`DFTB_LABEL` |
| 路径与模型 | DFTB 可执行、参数集目录、PaiNN 模型、截断半径 |
| 并行与运行环境 | OMP 控制 DFTB+，Torch 控制 PaiNN |
| DFTB3 / 3OB / D3 方法参数 | SCC、Hubbard、Ewald、色散 |
| 共享运行参数（Checkpoint / Restart） | checkpoint 频率、文件名、同阶段续跑 |
| 工作流参数 | 阶段顺序、自动分析、门控阈值、恢复目录 |
| 几何优化参数 | 几何优化输入、优化器、输出与 SCC |
| NVE 参数 | NVE 输入、积分步长、温度初始化、输出与 SCC |
| NVT 参数 | NVT 输入、目标温度、Langevin 参数、输出与 SCC |
| NPT 参数 | NPT 输入、目标温压、弛豫参数、输出与 SCC |
| 退火模拟参数 | 退火输入、温度程序、Langevin 参数、输出与 SCC |
| 频率计算参数 | 输入结构、SCC精度、位移步长、热力学开关、输出 |
| 过渡态搜索参数 | TS 输入、Dimer 方法参数、力阈值、本征模日志 |
| IRC 参数 | TS 输入、本征模来源、步长、收敛阈值、双向输出 |
| 通用分析参数 | 跳帧数、移动平均窗口、输出 DPI |
| 专项分析参数 | RDF/MSD/VDOS/氢键/多肽专项分析 |

### 关键开关

```python
# 全局参数
USE_PAINN       = True   # False → 退化为纯 DFTB3+D3，用于基准测试或无模型探索
SYSTEM_PERIODIC = True   # False → 真空边界，关闭 Ewald 和 kpts，适用于孤立分子

# 全局参数
DFTB_LABEL = 'h2o'       # DFTB+ 临时文件前缀，建议与体系名一致
```

| 场景 | `USE_PAINN` | `SYSTEM_PERIODIC` |
|------|-------------|-------------------|
| 周期性液体（水、离子液体等） | True | True |
| 孤立分子（多肽、团簇等） | True | False |
| 纯半经验基准测试 | False | 按需 |
| 新体系无 ML 模型时的初步模拟 | False | 按需 |

---

## 4. 模拟功能

> 所有脚本位于 `src/` 下的 `config/`、`simulation/`、`analysis/` 子目录中。

### 4.1 首次配置

```python
# config/config.py 的“全局参数”部分
USE_PAINN       = True
SYSTEM_PERIODIC = True
DFTB_LABEL      = 'sys'    # 替换为体系名称

# config/config.py 的“路径与模型”部分
DFTB_EXECUTABLE        = '/path/to/dftb+'
DFTB_PARAMETER_SET_DIR = '/path/to/3ob-3-1'
PAINN_MODEL_FILE       = '/path/to/best_inference_model'
```

```bash
cd src/
python config/config.py    # 输出"配置加载正常"即可
```

推荐完整流程：

```bash
python simulation/run_workflow.py
```

如需从已有工作流目录继续：

```bash
python simulation/run_workflow.py --resume-dir /path/to/output/YYYYMMDD_HHMMSS_workflow
```

工作流会在根目录下生成 `01_minimize/`、`02_nve/`、`03_nvt/` 等阶段子目录，并写入 `workflow_status.json` 用于续跑。

---

### 4.2 几何优化（`simulation/run_minimize.py`）

使用混合计算器作为能量函数，LBFGS/BFGS 优化至力收敛。用于生成 MD 初始构型。

| 参数（几何优化参数） | 默认值 | 说明 |
|--------------|--------|------|
| `MINIMIZE_INPUT_STRUCTURE` | `structure.xyz` | 输入结构路径 |
| `MINIMIZE_FORCE_CONVERGENCE` | `0.05` eV/Å | 力收敛阈值 |
| `MINIMIZE_OPTIMIZER` | `'LBFGS'` | 可选 `'BFGS'` |
| `MINIMIZE_SCC_TOLERANCE` | `1e-8` | 优化阶段高精度 |

```bash
python simulation/run_minimize.py
```

输出：`optimized_structure.xyz`、`minimize.traj`

---

### 4.3 NVE 微正则系综（`simulation/run_nve.py`）

能量守恒 MD，用于**验证计算器配置的数值稳定性**。核心指标：

```
R = std(E_tot) / std(E_kin)    目标：R < 1e-3
```

| 参数（NVE 参数） | 默认值 | 说明 |
|--------------|--------|------|
| `NVE_TIMESTEP_FS` | `0.1` fs | 时间步长 |
| `NVE_TOTAL_STEPS` | `20000` | 总步数（2.0 ps） |
| `NVE_INITIAL_TEMPERATURE_K` | `300.0` K | Maxwell-Boltzmann 初始化温度 |
| `NVE_SCC_TOLERANCE` | `1e-6` | 标准精度 |

```bash
python simulation/run_nve.py
python analysis/analyze.py nve output/.../nve_info.log
```

---

### 4.4 NVT 正则系综（`simulation/run_nvt.py`，推荐）

Langevin 恒温器，生产模拟的标准入口。

| 参数（NVT 参数） | 默认值 | 说明 |
|--------------|--------|------|
| `NVT_TEMPERATURE_K` | `300.0` K | 目标温度 |
| `NVT_TIMESTEP_FS` | `0.05` fs | 时间步长 |
| `NVT_TOTAL_STEPS` | `20000` | 总步数（1.0 ps） |
| `NVT_FRICTION` | `0.05` /fs | Langevin 摩擦系数（见 §6.2） |
| `NVT_SCC_TOLERANCE` | `1e-6` | 标准精度 |

```bash
python simulation/run_nvt.py
python analysis/analyze.py nvt output/.../nvt_info.log [--skip N]
```

---

### 4.5 NPT 等温等压系综（`simulation/run_npt.py`，实验性）

允许晶胞体积弛豫。

> **警告**：NPT 要求计算器能提供准确的应力张量。若当前 PaiNN 模型未经应力数据训练，压强预测将不可靠，不应用于生产模拟。

| 参数（NPT 参数） | 默认值 | 说明 |
|--------------|--------|------|
| `NPT_TEMPERATURE_K` | `300.0` K | 目标温度 |
| `NPT_PRESSURE_BAR` | `1.01325` bar | 目标压强（1 标准大气压） |
| `NPT_TIMESTEP_FS` | `0.05` fs | 时间步长 |
| `NPT_TTIME_FS` | `200.0` fs | 恒温器时间常数 |
| `NPT_PFACTOR_FS2` | `50000.0` fs² | 恒压器惯性参数（有效弛豫时间取决于体弹性模量） |
| `NPT_SCC_TOLERANCE` | `1e-6` | 标准精度 |

```bash
python simulation/run_npt.py
python analysis/analyze.py npt output/.../npt_info.log
```

---

### 4.6 退火模拟（`simulation/run_anneal.py`）

温度线性变化的 Langevin MD，用于构象搜索、升温退火或淬火：

```
T(step) = T_start + (T_end − T_start) × step / total_steps
```

| 参数（退火模拟参数） | 默认值 | 说明 |
|---------------|--------|------|
| `ANNEAL_T_START_K` | `300.0` K | 起始温度 |
| `ANNEAL_T_END_K` | `600.0` K | 终止温度（< start 为淬火） |
| `ANNEAL_TOTAL_STEPS` | `20000` | 总步数 |

```bash
python simulation/run_anneal.py
```

---

### 4.8 频率计算（`simulation/run_freq.py`）

对已优化结构进行有限差分 Hessian 计算，输出振动频率（cm⁻¹）和可选热力学量：

- **输入结构**：应为充分优化的结构（建议 Fmax < 0.01 eV/Å）
- **计算代价**：`FREQ_NFREE × 3N` 次力评估（默认 6N；192 原子体系约 1152 次）
- **内建续算**：ASE 自动缓存已完成位移，中断后可从断点继续，无需手动 checkpoint

| 参数（频率计算参数） | 默认值 | 说明 |
|-------------------|--------|------|
| `FREQ_DELTA` | `0.01` Å | 有限差分位移步长 |
| `FREQ_SCC_TOLERANCE` | `1e-8` | 高精度 SCC（TIGHT） |
| `FREQ_ENABLE_THERMO` | `False` | 是否计算 ZPE/亥姆霍兹自由能（仅孤立分子） |
| `FREQ_THERMO_TEMPERATURE_K` | `300.0` K | 热力学计算温度 |

```bash
python simulation/run_freq.py --input-file output/.../optimized_structure.xyz
```

**注意**：若 `SYSTEM_PERIODIC=True`（周期盒），频率为 Γ 点近似，不含声子色散。
**虚频判断**：`n_imaginary_modes > 6` 表明结构未充分收敛或为过渡态。

**工作流集成**：将 `'freq'` 加入 `WORKFLOW_STAGES` 的 minimize 之后即可自动运行。门控条件由 `WORKFLOW_FREQ_MAX_IMAGINARY_MODES`（默认 0）控制——虚频数超过该值则工作流停止，避免在未收敛结构上继续 MD。

```python
# config/config.py
WORKFLOW_STAGES = ['minimize', 'freq', 'nve', 'nvt']
WORKFLOW_FREQ_MAX_IMAGINARY_MODES = 0   # 要求真极小；> 0 宽松
```

---

### 4.9 过渡态搜索（`simulation/run_ts.py`）

使用 ASE Dimer 方法（`ase.mep.dimer`）搜索势能面上的一阶鞍点（过渡态）：

- **输入结构**：接近过渡态的猜测构型（不需要产物端点）
- **Dimer 方法**：维护一对原子像，不断旋转使其对齐最低曲率方向，沿该方向上坡行走、其余方向下坡
- **收敛标准**：最大力分量 < `TS_FORCE_CONVERGENCE` **且** 最终曲率 < 0（一阶鞍点）
- **验证**：搜索后接 `run_freq.py`，预期恰好 1 个虚频

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `TS_FORCE_CONVERGENCE` | `0.05` eV/Å | 力收敛阈值 |
| `TS_MAX_STEPS` | `500` | 最大步数 |
| `TS_SCC_TOLERANCE` | `1e-8` | TIGHT 精度 |
| `TS_DIMER_SEPARATION` | `0.0001` Å | 半 Dimer 距离 |
| `TS_DIMER_INITIAL_EIGENMODE_METHOD` | `'gauss'` | 初始本征模（随机高斯） |
| `TS_DIMER_RANDOM_SEED` | `None` | 随机种子（设整数可复现） |

```bash
python simulation/run_ts.py --input-file output/.../ts_guess.xyz
```

**PaiNN 警告**：PaiNN 模型基于近平衡构型训练，在 TS 几何处的 delta 修正可能不可靠。建议先用 `USE_PAINN=False` 完成搜索。

**工作流集成**：

```python
# config/config.py
WORKFLOW_STAGES = ['ts', 'freq']          # TS 搜索 + 频率验证
TS_INPUT_STRUCTURE = '/path/to/ts_guess.xyz'
WORKFLOW_FREQ_MAX_IMAGINARY_MODES = 1     # 过渡态预期恰好 1 个虚频
WORKFLOW_TS_REQUIRE_NEGATIVE_CURVATURE = True  # 要求曲率 < 0
```

---

### 4.10 内禀反应坐标（`simulation/run_irc.py`）

使用**质量加权最速下降法（MW-SD）**从过渡态双向追踪最小能量路径（MEP）：

- **输入**：收敛的 TS 结构 + 虚频本征模方向
- **算法**：在质量加权坐标 $q_i = \sqrt{m_i}\, x_i$ 中，每步沿负梯度方向前进固定步长 `IRC_STEP_SIZE`
- **双向追踪**：正向（+本征模）→ 产物侧；反向（-本征模）→ 反应物侧
- **收敛条件**：RMS 力 < `IRC_FORCE_CONVERGENCE` 或相邻步能量变化 < `IRC_ENERGY_CONVERGENCE`

#### 本征模来源（`IRC_EIGENMODE_SOURCE`）

| 值 | 来源 |
|----|------|
| `'auto'`（默认）| 优先 Dimer 本征模日志，其次 freq Hessian 缓存 |
| `'dimer'` | 仅读取 `IRC_EIGENMODE_FILE`（Dimer 本征模日志） |
| `'frequency'` | 仅从 `IRC_FREQ_CACHE_DIR`（ASE Vib 缓存）重建 Hessian |

在工作流模式下，若前序阶段包含 `ts`，IRC 自动继承其 `dimer_eigenmode.log` 文件，无需手动配置。

#### 关键参数

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `IRC_STEP_SIZE` | `0.1` Å·amu^0.5 | 质量加权坐标步长 |
| `IRC_MAX_STEPS` | `100` | 每方向最大步数 |
| `IRC_FORCE_CONVERGENCE` | `0.05` eV/Å | RMS 力收敛阈值 |
| `IRC_INITIAL_DISPLACEMENT` | `0.05` Å | 初始沿本征模偏移（离开鞍点） |
| `IRC_SCC_TOLERANCE` | `1e-8` | TIGHT 精度 |

#### 输出文件

| 文件 | 说明 |
|------|------|
| `irc_forward.xyz` | 正向终点（产物侧）— 参与工作流 handoff |
| `irc_reverse.xyz` | 反向终点（反应物侧） |
| `irc_path.traj` | 完整路径轨迹（反向 + TS + 正向） |
| `irc_energies.csv` | step, direction, energy_eV, rms_force, reaction_coordinate |
| `irc_info.log` | 追踪日志（每步 RMS 力和反应坐标） |

```bash
# 独立运行（需 TS 结构和本征模文件）
python simulation/run_irc.py \
    --input-file output/.../ts_structure.xyz \
    --eigenmode-file output/.../dimer_eigenmode.log

# IRC 能量曲线可视化
python analysis/irc.py output/.../irc_energies.csv
```

**PaiNN 警告**：IRC 路径经过远离平衡构型的中间体，PaiNN delta 修正可能不可靠。建议先用 `USE_PAINN=False` 追踪路径。

**工作流集成**：

```python
# config/config.py
WORKFLOW_STAGES = ['ts', 'freq', 'irc']   # TS → 频率验证 → IRC
TS_INPUT_STRUCTURE = '/path/to/ts_guess.xyz'
WORKFLOW_FREQ_MAX_IMAGINARY_MODES = 1     # TS 预期 1 个虚频
WORKFLOW_IRC_REQUIRE_BOTH_DIRECTIONS = True  # 要求正反向均收敛
```

---

### 4.7 断点续算（Checkpoint / Restart）

所有 MD 脚本均支持自动保存和恢复：

```python
# config/config.py 的“共享运行参数（Checkpoint / Restart）”部分
CHECKPOINT_INTERVAL = 500   # 每 N 步保存一次位置/速度/晶胞
RESTART_FROM = None         # 填写 checkpoint.pkl 路径即从同一阶段续跑
```

跨阶段接力有两种等价入口：

```python
# 各阶段参数部分
NVE_HANDOFF_FROM = None
NVT_HANDOFF_FROM = None
NPT_HANDOFF_FROM = None
ANNEAL_HANDOFF_FROM = None
```

- 填写某个 `*_HANDOFF_FROM`：该阶段默认从上游 checkpoint 接力
- 传 `--handoff-from <checkpoint.pkl>`：命令行覆盖 config 默认值
- 不要把上游阶段 checkpoint 填到 `RESTART_FROM`；`RESTART_FROM` 只用于同一阶段续跑

示例：将 NPT 直接接到已完成的 NVT 之后

```python
NPT_INPUT_STRUCTURE = '/path/to/last_nvt/final_nvt.xyz'
NPT_HANDOFF_FROM = '/path/to/last_nvt/checkpoint.pkl'
RESTART_FROM = None
```

---

### 4.11 批量数据集生成（`scripts/batch_dataset_gen.py`）

批量执行 DFTB3+D3 单点计算，为 delta-MLFF 模型生成训练数据。输出 SchNetPack 兼容的 ASE `.db` 文件（字段：`energy_low`、`forces_low`）和/或 extended XYZ。

| 输入模式 | 参数 | 说明 |
|---------|------|------|
| XYZ 目录 | `--input-dir DIR` | 逐文件读取（自然排序） |
| ASE 轨迹 | `--input-traj FILE` | 读取所有帧 |
| PyG PKL | `--input-pkl FILE` | 读取 `samples_all.pkl` |

```bash
# 基本用法
python src/scripts/batch_dataset_gen.py --input-dir xyz_output/ --jobs 6

# 输出 db + extxyz 双格式
python src/scripts/batch_dataset_gen.py --input-dir xyz_output/ --format db+extxyz

# 续跑中断的批次
python src/scripts/batch_dataset_gen.py --resume-batch output/.../dataset --retry-errors
```

支持 joblib 并行、断点续跑、Anderson mixer 回退。详细使用方法见 [`docs/batch_dataset_gen_guide.md`](docs/batch_dataset_gen_guide.md)。

---

## 5. 后处理分析

所有工具在 `src/` 目录下运行，输出到独立带时间戳目录。

### 5.1 能量 / 温度 / 压强统计（`analysis/analyze.py`）

```bash
python analysis/analyze.py nve <log>               # 能量守恒质量
python analysis/analyze.py nvt <log> [--skip N]    # 温度稳定性
python analysis/analyze.py npt <log> [<log2>]      # 压强/体积，支持双轨迹对比
```

NVE 关键指标：R 值 = `std(E_tot)/std(E_kin)`，< 1e-3 为合格。

---

### 5.2 径向分布函数（`analysis/rdf.py`）

```bash
python analysis/rdf.py <traj> [--skip 100]
```

原子对由 `config.py` 的“专项分析参数”部分中的 `RDF_PAIRS` 指定（默认 O-O/O-H/H-H，可自定义为任意元素对）。输出 `rdf.png`、`rdf.csv`。

---

### 5.3 均方位移（`analysis/msd.py`）

```bash
python analysis/msd.py <traj> [--skip 100]
```

计算 MSD(t) 并线性拟合扩散系数 D（适用于液相体系）。输出 `msd.png`、`msd.csv`。

---

### 5.4 振动态密度（`analysis/vdos.py`）

```bash
python analysis/vdos.py <traj> [--skip 100]
```

通过速度自相关函数（VACF）的傅里叶变换计算振动谱密度，可与实验 IR/Raman 谱对比。输出 `vdos.png`。

---

### 5.5 氢键分析（`analysis/hbond.py`）

```bash
python analysis/hbond.py <traj> [--skip 100] [--mode water|peptide]
```

| 模式 | 供体/受体元素 | 适用场景 |
|------|------------|---------|
| `water`（默认） | O | 液态水、醇类等 |
| `peptide` | O 和 N | 蛋白质骨架及侧链氢键 |

判据：D···A 距离 < `HBOND_OO_CUTOFF`（3.5 Å），D-H···A 角度 < `HBOND_ANGLE_CUTOFF`（30°）。输出 `hbond.png`、`hbond.csv`。

---

### 5.6 骨架 RMSD / RMSF（`analysis/rmsd.py`）

```bash
python analysis/rmsd.py <traj> [--ref ref.xyz] [--topology ref.pdb] [--skip 100]
```

- 提供 `--topology` PDB：按 `RMSD_BACKBONE_ONLY` 选取 Cα（True）或 N+CA+C+O（False）
- 不提供拓扑：使用全部重原子（非 H）
- 使用 Kabsch 算法对齐参考结构

输出：`rmsd.csv`、`rmsf.csv`、`rmsd.png`（RMSD 时序 + RMSF 柱状图）

---

### 5.7 Ramachandran 图（`analysis/dihedrals.py`）

```bash
python analysis/dihedrals.py <traj> --topology ref.pdb [--skip 100]
```

从 PDB 拓扑解析残基骨架原子，计算每帧每残基的 φ/ψ 二面角：

```
φ(i) = dihedral( C(i−1), N(i),  CA(i), C(i)  )
ψ(i) = dihedral( N(i),   CA(i), C(i),  N(i+1) )
```

输出：`ramachandran.png`（密度着色散点，标注 α/β 区域）、`dihedrals.csv`

---

### 5.8 回旋半径与末端距离（`analysis/rg.py`）

```bash
python analysis/rg.py <traj> [--topology ref.pdb] [--skip 100]
```

```
Rg(t) = sqrt( Σ mᵢ|rᵢ − r_cm|² / Σ mᵢ )
```

提供 `--topology` 时末端距离 Ree 取首尾 Cα；否则取首尾碳原子。输出 `rg.csv`（time_ps, Rg_Å, Ree_Å）、`rg.png`。

---

### 5.9 二级结构时序（`analysis/secondary_structure.py`）

```bash
python analysis/secondary_structure.py <traj> --topology ref.pdb [--skip 100]
```

基于 φ/ψ 二面角区域的简化二级结构判据：

| 类型 | φ | ψ |
|------|---|---|
| α-螺旋 | −100° ~ −30° | −70° ~ −10° |
| β-折叠 | < −100° 或 > 50° | > 100° 或 < −150° |
| 无规卷曲 | 其余 | 其余 |

输出：`ss_timeline.png`（蝴蝶图）、`ss_fraction.png`（比例折线图）、`ss.csv`

---

### 5.10 振动频率谱（`analysis/freq.py`）

```bash
python analysis/freq.py <frequencies.csv> [--broadening 10] [--freq-max 4000]
```

读取 `run_freq.py` 输出的 `frequencies.csv`，绘制振动谱：

- 蓝色竖线：实频（stable modes）；红色虚线：虚频（imaginary modes）
- `--broadening`：Lorentzian 展宽半宽（cm⁻¹），0 = 仅 stick spectrum
- `--no-broadening`：完全关闭展宽
- `--freq-min`：频率显示下限（默认 −200，含虚频区）

输出：`freq_spectrum.png`、`freq_summary.csv`（仅正值实频）

---

### 5.11 IRC 能量曲线（`analysis/irc.py`）

```bash
python analysis/irc.py <irc_energies.csv> [--output-dir DIR]
```

读取 `run_irc.py` 输出的 `irc_energies.csv`，绘制 IRC 能量曲线：

- X 轴：反应坐标 s（Å·amu^0.5）；Y 轴：相对能量 ΔE（同时显示 eV 和 kcal/mol）
- 标注 TS 点（五角星）、正向/反向能垒数值
- 蓝色：反应物方向（reverse）；橙色：产物方向（forward）

输出：`irc_energy_profile.png`

---

## 6. 已验证实验记录

以下记录基于液态水体系（192 原子，64 个 H₂O，12.33 Å 周期性立方盒）的参数扫描结果，供调参参考。

### 6.1 NVE 数值稳定性测试

> **推荐配置运行参数**：初始温度 300 K，时间步长 0.1 fs，SCC 精度 1e-6，总步数 20000（总模拟时间 2.0 ps），R = 0.000509。

| SCCTolerance | 时间步长 | 步数 | R 值 | 实际耗时 | 结论 |
|-------------|---------|------|------|---------|------|
| 1e-5 | 0.5 fs | 2000 | > 1e-2 | ~2h 12m | 能量守恒差 |
| 1e-6 | 0.5 fs | 2000 | ~1e-3 | ~2h 25m | 有改善 |
| **1e-6** | **0.1 fs** | **2000** | **< 1e-3** | **~2h 41m** | **推荐配置** |
| **1e-6** | **0.1 fs** | **20000** | **0.000509** | **~12h 39m** | **工作流验证值** |

时间步长是影响能量守恒的主要因素；在 0.1 fs 基础上进一步提升 SCC 精度收益有限。工作流实测（192 原子，20000 步）R=0.000509，通过 < 1e-3 门控。

**推荐配置（0.1 fs / SCC 1e-6 / 20000 步）能量守恒图**：

<img src="output/20260314_213848_workflow/02_nve/analysis/nve_energy.png" alt="NVE Energy Conservation" width="720">

### 6.2 NVT Langevin 摩擦系数扫描

> **推荐配置运行参数**：目标温度 300 K，时间步长 0.05 fs，friction 0.05 /fs，SCC 精度 1e-6，总步数 20000（总模拟时间 1.0 ps），平均温度 300.06 ± 1.89 K。

| friction (/fs) | timestep | 步数 | 平均温度（末段 20%） | 实际耗时 | 结论 |
|----------------|----------|------|----------------|---------|------|
| 0.1 | 0.1 fs | 2000 | 313.06 ± 16.45 K | ~1h 15m | 系统偏高 |
| 0.05 | 0.1 fs | 20000 | 311.65 ± 14.47 K | ~12h 27m | 偏高，步长过大 |
| **0.05** | **0.05 fs** | **20000** | **300.06 ± 1.89 K** | **~12h 12m** | **推荐** |

> **警告**：`timestep=0.1 fs + friction=0.05` 在实际工作流 NVT 中于步 13080 发生数值爆炸（T→7243 K）。确认 **0.05 fs 是 NVT 的安全时间步长上限**。

**推荐配置（0.05 fs / friction 0.05 / 20000 步）温度稳定性图**：

<img src="output/20260316_093005_analyze_nvt/nvt_temperature.png" alt="NVT Temperature Stability" width="720">

### 6.3 NPT 应力模型验证

> **共同参数**：目标温度 300 K，目标压强 1.01325 bar，时间步长 0.05 fs，SCC 精度 1e-6，总步数 20000（总模拟时间 1.0 ps）。PaiNN 配置在步 6370（0.32 ps）发生热爆炸。

| 配置 | use_painn | 应力来源 | 运行结果 | 温度 | 压强 | 实际耗时 |
|------|-----------|---------|---------|------|------|---------|
| DFTB3+D3 only | False | 无 ML 修正 | 完成（20000 步） | 288.6 K（−3.8%） | −9668 bar | ~11h 25m |
| DFTB3+D3+PaiNN（NVT handoff） | True | delta 模型（无应力训练） | 步 6370 爆炸 | → 10701 K | → −462824 bar | ~4h 17m |

- 无 PaiNN：20000 步（1.0 ps）结束时压强仍在 −7000 ~ −14000 bar 间振荡，远未收敛至目标值（1 bar），需延长模拟。
- 有 PaiNN（delta 模型）：delta 模型未包含应力训练数据；同一模型在 NVT（固定体积）下稳定运行 20000 步，但 NPT 在步 6370 发生热爆炸（T → 10701 K）。
- **现有条件下 NPT 不可用于生产模拟**；需训练包含应力数据的模型，并延长模拟时间以评估 NPT 稳定性。

> **根因分析**：两次 NPT 起步压强差异巨大（DFTB-only: −26443 bar vs PaiNN: +13161 bar）。
> 原因是 `SumCalculator`（`calculators.py:281`）在 NPT 模式下将 PaiNN delta 模型的
> **未训练应力**与 DFTB 应力直接相加——PaiNN 模型从未学习过应力数据，输出的应力张量
> 是垃圾值，导致合成压强符号翻转、恒压器根据错误压强调整体积，最终触发热爆炸。
> 两次运行的初始结构坐标相同（均来自 `output/20260315_204624_nvt/final_nvt.xyz`），
> 启动模式不同（DFTB: fresh 重采样速度；PaiNN: handoff 继承 NVT 速度）。
> 将 Step 0 压强分解为动能项（$P_{kin}=Nk_BT/V$）和 virial 项可定量确认：
>
> | 分量 | PaiNN (handoff) | DFTB-only (fresh) | 差值 | 占比 |
> |------|-----------------|-------------------|------|------|
> | P_kin | +4265 bar | +4354 bar | −89 bar | 0.23% |
> | P_virial | +8897 bar | −30797 bar | +39694 bar | **99.77%** |
> | **P_total** | **+13161 bar** | **−26443 bar** | **+39604 bar** | 100% |
>
> 两次运行原子位置完全相同，virial 差异 100% 来自计算器——即 PaiNN 未训练应力的垃圾值。
> 速度采样仅影响动能项（89 bar / 0.23%），可忽略。
>
> **修复方向**：训练包含应力数据的 PaiNN 模型。

**DFTB3+D3 only（20000 步）稳定性图**：

<img src="output/20260317_193714_analyze_npt/npt_stability.png" alt="NPT Stability - DFTB3+D3 only" width="720">

**DFTB3+D3+PaiNN（步 6370 热爆炸）稳定性图**：

<img src="output/20260317_193719_analyze_npt/npt_stability.png" alt="NPT Stability - PaiNN explosion" width="720">

---

## 附录：完整目录结构

```
ase_painn/
├── src/
│   ├── config/
│   │   ├── config.py                  # 唯一配置文件
│   │   └── __init__.py
│   ├── simulation/
│   │   ├── calculators.py             # 计算器工厂
│   │   ├── run_minimize.py
│   │   ├── run_nve.py
│   │   ├── run_nvt.py
│   │   ├── run_npt.py
│   │   ├── run_anneal.py
│   │   ├── run_freq.py              ← 频率/Hessian 计算
│   │   ├── run_ts.py               ← 过渡态搜索（Dimer 方法）
│   │   ├── run_irc.py              ← IRC 追踪（质量加权最速下降法）
│   │   └── run_workflow.py
│   ├── scripts/
│   │   ├── batch_ts_freq.py        ← 批量 TS→Freq→IRC 工作流
│   │   ├── batch_conformer_ts.py   ← 多构象 TS 搜索（早停策略）
│   │   └── batch_dataset_gen.py    ← 批量 DFTB3+D3 单点（训练数据生成）
│   └── analysis/
│       ├── analyze.py
│       ├── rdf.py
│       ├── msd.py
│       ├── vdos.py
│       ├── hbond.py
│       ├── convert.py
│       ├── rmsd.py
│       ├── dihedrals.py
│       ├── rg.py
│       ├── secondary_structure.py
│       ├── freq.py                  ← 振动频率谱可视化
│       └── irc.py                   ← IRC 能量曲线可视化
├── output/                            # 运行输出（自动创建，按时间戳隔离）
├── structure/                         # 输入结构文件
├── test_minimize/                     # 历史实验（参考）
├── test_dynamic/
│   ├── NVE/
│   ├── NVT/
│   └── NPT/
├── TECHNICAL_DOC.md
└── DFTB+ Version 19.1 User Manual.pdf
```
