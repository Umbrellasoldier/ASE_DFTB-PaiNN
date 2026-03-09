# ASE + Delta-PaiNN 分子动力学使用文档

## 1. 简介

本项目是一套基于 ASE 框架的液态水分子动力学模拟工具，结合了 DFTB3+D3 半经验方法与 PaiNN 神经网络势的差值学习（delta learning）策略。目标体系为 192 原子（64 个 H₂O 分子），周期性立方盒子边长 12.33 Å。

**核心动机**：纯 DFTB3 计算效率高但精度有限，纯 DFT 或 CCSD 精度高但计算代价极大，delta learning 作为折中方案——以低成本的 DFTB3 提供物理基准，用神经网络学习其与高精度方法的能量/力残差，在保持合理计算速度的同时显著提升模拟精度。

**支持功能**：
- 几何优化（energy minimization）
- NVE 微正则系综分子动力学
- NVT 正则系综分子动力学
- NPT 等温等压系综分子动力学（实验性）
- 轨迹后处理与能量守恒分析

**依赖环境**：ASE、DFTB+、SchNetPack、PyTorch

---

## 2. 设计思路与技术路线

### 2.1 Delta Learning 原理

Delta learning 策略的核心思想是让神经网络只学习两种方法之间的能量/力残差，而非直接拟合高精度势能面：

```
E_total = E_DFTB3+D3  +  ΔE_PaiNN
F_total = F_DFTB3+D3  +  ΔF_PaiNN
```

其中 PaiNN 模型训练目标是：

```
ΔE = E_高精度DFT  -  E_DFTB3+D3
ΔF = F_高精度DFT  -  F_DFTB3+D3
```

**优势**：
- 训练数据需求量少（残差曲面比绝对势能面更平滑，更易拟合）
- 保留了 DFTB3 的物理先验（键级描述、电荷分布、色散修正）
- 神经网络只需补偿残差，外推稳健性优于纯 MLP 势

### 2.2 计算器架构

混合计算器由三层叠加，通过 ASE `SumCalculator` 组合：

| 层次 | 工具 | 作用 |
|------|------|------|
| L1：DFTB3 基准 | DFTB+ + `3ob-3-1` 参数集 | 半经验量化基准，提供电子结构与键合描述 |
| L2：色散修正 | ASE DFTD3（BJ 阻尼） | 修正弱相互作用（水分子氢键与 vdW） |
| L3：PaiNN delta | SchNetPack `SpkCalculator` | 神经网络修正 DFTB3+D3 与高精度 DFT 的残差 |

三层计算器的能量与力向量直接相加，ASE 在每一步 MD 或优化中自动调用。

### 2.3 关键参数选择

**DFTB3 核心参数**：

| 参数 | 取值 | 选择理由 |
|------|------|---------|
| 参数集 | `3ob-3-1` | 专为有机/生物体系（含 O、H）优化的第三阶参数集 |
| ThirdOrder | `Full` | 启用三阶修正，改善极性键描述 |
| HCorrection | `Damping (Exponent=4.0)` | 修正 N-H、O-H 键的过短问题 |
| Hubbard Derivatives | H: -0.1857, O: -0.1575 | 3OB 参数集配套值 |
| SCCTolerance | `1e-6` ~ `1e-8` | 精度与速度权衡，MD 中 1e-6，优化中 1e-8 |

**D3 色散修正参数（BJ 阻尼，适配 DFTB3-D3）**：

| 参数 | 取值 |
|------|------|
| s6 | 1.0 |
| s8 | 0.5883 |
| a1 | 0.5719 |
| a2 | 3.6017 |

**PaiNN 模型**：
- 截断半径：5.0 Å
- 模型输出：能量（energy）与力（forces）
- 当前模型未含应力（stress）训练，NPT 系综下压强不准确

### 2.4 计算流程

推荐的标准工作流程：

```
原始结构 (structure.xyz)
        ↓
   几何优化 (LBFGS, fmax=0.05 eV/Å)
        ↓
   final.xyz (稳定初始构型)
        ↓
   NVE 验证 (2000 步, 0.1 fs)     ← 验证能量守恒 R < 1e-3
        ↓
   NVT 生产模拟 (20000 步, 0.1 fs, friction=0.05)
        ↓
   轨迹后处理 & 性质分析

   NPT (可选，需含应力训练的模型)
```

---

## 3. 具体功能

### 3.1 几何优化（`test_minimize/`）

**功能**：以混合计算器为能量函数，使用 LBFGS 算法将结构优化至力收敛阈值，为后续 MD 模拟提供稳定的初始构型。若直接从随机或未弛豫结构运行 MD，容易因初始力过大导致模拟崩溃。

**关键参数**：

| 参数 | 取值 |
|------|------|
| 优化器 | LBFGS |
| 力收敛阈值 `fmax` | 0.05 eV/Å |
| DFTB3 SCCTolerance | `1e-8`（优化阶段提升精度） |
| 最大步数 | 无限制（由收敛控制） |

**使用方式**：

```bash
cd test_minimize/
python test_minimize.py
```

**输入 / 输出**：

| 类型 | 文件 | 说明 |
|------|------|------|
| 输入 | `structure.xyz` | 初始原子结构（XYZ 格式，含晶格参数） |
| 输出 | `final.xyz` | 优化后结构，供 MD 使用 |
| 输出 | `minimize.traj` | 完整优化轨迹（ASE trajectory 格式） |

---

### 3.2 NVE 微正则系综（`test_dynamic/NVE/`）

**功能**：在能量守恒条件下运行 MD，总能量（动能 + 势能）应保持恒定。NVE 模拟主要用于**验证混合计算器的数值稳定性**——若能量守恒质量良好（R 值 < 1e-3），说明时间步长与 SCC 精度配置合理，可进一步运行 NVT/NPT。

**关键参数**：

| 参数 | 取值 |
|------|------|
| 积分器 | VelocityVerlet |
| 时间步长 | 0.5 fs（初步）或 0.1 fs（推荐） |
| 总步数 | 2000 步（对应 0.2 ps @ 0.1 fs） |
| 初始温度 | 300 K（Maxwell-Boltzmann 随机速度分布） |
| DFTB3 SCCTolerance | `1e-6` |

**使用方式**：

```bash
cd test_dynamic/NVE/
python test_dynamic_NVE.py    # 运行 NVE MD
python post_process.py        # 后处理分析
```

**后处理输出**：

| 指标 / 文件 | 说明 |
|------------|------|
| R 值 | 能量守恒质量：`std(E_tot) / std(E_kin)`，< 1e-3 为优 |
| 能量漂移率 | 线性拟合 E_tot(t) 的斜率（eV/step） |
| `Energy_Subplots.png` | 势能、动能、总能量随时间变化图 |
| `Temperature_Curve.png` | 瞬时温度随时间变化图 |

---

### 3.3 NVT 正则系综（`test_dynamic/NVT/`）

**功能**：在 Langevin 恒温器下运行 MD，通过随机力与摩擦力将体系维持在目标温度（300 K）附近，为液态水结构与动力学性质研究提供正则系综轨迹。

**关键参数**：

| 参数 | 取值 | 说明 |
|------|------|------|
| 积分器 | Langevin | ASE 内置 Langevin 恒温器 |
| 时间步长 | 0.1 fs | 保守选取，确保数值稳定 |
| 目标温度 | 300 K | |
| 摩擦系数 `friction` | 0.05 | 经参数扫描确定（见 §4.2） |
| 总步数 | 20000 步（2 ps） | |
| DFTB3 SCCTolerance | `1e-6` | |

**使用方式**：

```bash
cd test_dynamic/NVT/NVT_T300_timestep0.1fs_20000_friction0.05/
python test_dynamic_NVT.py    # 运行 NVT MD
python analyze_nvt.py         # 后处理分析
```

**后处理输出**：

| 指标 / 文件 | 说明 |
|------------|------|
| 平均温度 ± 标准差 | 统计最后 20% 步（平衡段） |
| 能量漂移 | 势能时间序列的线性趋势 |
| `nvt_analysis_temperature.png` | 温度随时间演化图 |
| `nvt_analysis_energy.png` | 势能随时间演化图 |

**摩擦系数调优说明**：Langevin friction 参数控制恒温器与热浴的耦合强度。friction 过大会导致温度系统性偏高（过阻尼），过小则温控效果差。当前推荐 friction=0.05，详见 §4.2。

---

### 3.4 NPT 等温等压系综（`test_dynamic/NPT/`，实验性）

**功能**：在恒温恒压条件下运行 MD，允许晶胞体积随压强反馈而变化，可用于研究液态水密度与体积响应。

> **重要警告**：当前 PaiNN delta 模型**未经应力（stress）数据训练**，导致压强预测严重不准确（震荡范围约 -716 ~ +19,144 bar）。**暂不推荐用于生产模拟**，建议仅用于方法验证，或等待包含应力训练的新模型后再使用。

**关键参数**：

| 参数 | 取值 |
|------|------|
| 积分器 | ASE NPT（Parrinello-Rahman 风格） |
| 时间步长 | 0.1 fs |
| 总步数 | 2000 步 |
| 目标温度 | 300 K |
| 目标压力 | 1.01325 bar |
| ttime（温度弛豫时间） | 200 fs |
| pfactor（压力耦合因子） | 50000 fs² |

**使用方式**：

```bash
cd test_dynamic/NPT/
python test_dynamic_NPT.py
```

---

## 4. 实例测试

本章记录实际运行的参数扫描实验及其结论，供配置参考。

### 4.1 NVE 参数敏感性测试

测试 SCC 精度与时间步长对能量守恒质量（R 值）的影响：

| 实验 | SCCTolerance | 时间步长 | R 值（std(E_tot)/std(E_kin)） | 结论 |
|------|-------------|---------|--------------------------|------|
| 基准 | 1e-5 | 0.5 fs | > 1e-2 | 能量守恒较差 |
| 提升 SCC 精度 | 1e-6 | 0.5 fs | ~1e-3 | 有改善 |
| **缩短时间步长** | **1e-6** | **0.1 fs** | **< 1e-3** | **推荐，能量守恒良好** |

**结论**：时间步长从 0.5 fs 缩短至 0.1 fs 是改善能量守恒的关键手段；在此基础上提升 SCC 精度（1e-6 → 1e-8）对 R 值的额外提升效果有限，但可作为优化阶段的选项。

### 4.2 NVT 摩擦系数扫描

对比不同 friction 参数下 Langevin 恒温器的温控效果：

| 实验 | friction | 时间步长 | 总步数 | 平均温度（末段20%） | 结论 |
|------|----------|---------|--------|----------------|------|
| A | 0.1 | 0.1 fs | 2000 | 313.06 ± 16.45 K | 温度系统偏高 |
| B（推荐） | **0.05** | **0.1 fs** | **20000** | **311.65 ± 14.47 K** | **更接近目标 300 K** |
| C | 0.1 | 0.1 fs | 20000 | ~313 K | 仍偏高，步数增加无显著改善 |

**结论**：friction=0.1 时 Langevin 恒温器引入过强的随机力，导致有效温度系统性偏高约 13 K；将 friction 降至 0.05 后偏差缩小至 ~12 K，统计标准差也略有降低。**推荐配置**：`dt=0.1 fs，friction=0.05，steps=20000`。

> 注：若需进一步压低温度偏差，可尝试 friction=0.01~0.02，但温控响应会变慢，需要更长的平衡时间。

### 4.3 NPT 模型对比（Delta vs Direct）

分别测试了以 delta 差值模型和 direct 直接势为计算器的 NPT 模拟：

| 对比项 | Delta 模型 | Direct 模型 |
|--------|-----------|------------|
| 压强范围（bar） | -716 ~ +19,144 | 类似剧烈震荡 |
| 温度稳定性 | 基本维持 ~300 K | 基本维持 ~300 K |
| 体积稳定性 | 异常波动 | 异常波动 |

**结论**：两种模型在 NPT 下均因缺乏应力训练而压强振荡剧烈，NPT 系综暂不可用。对于液态水性质研究，**当前建议使用固定盒子的 NVT 系综**；NPT 功能待模型补充应力训练数据后再重新评估。

---

## 附录：目录结构

```
ase_painn/
├── test_minimize/
│   ├── test_minimize.py          # 几何优化主脚本
│   ├── structure.xyz             # 输入结构
│   ├── final.xyz                 # 优化输出结构
│   └── minimize.traj             # 优化轨迹
├── test_dynamic/
│   ├── NVE/
│   │   ├── test_dynamic_NVE.py   # NVE MD 主脚本
│   │   └── post_process.py       # 能量守恒后处理
│   ├── NVT/
│   │   └── NVT_T300_timestep0.1fs_20000_friction0.05/
│   │       ├── test_dynamic_NVT.py   # NVT MD 主脚本
│   │       └── analyze_nvt.py        # NVT 后处理分析
│   └── NPT/
│       └── test_dynamic_NPT.py   # NPT MD 主脚本（实验性）
└── TECHNICAL_DOC.md              # 本文档
```
