# 候选体系深度文献调研：DFTB3+Delta_PaiNN

> 筛选条件：3ob-3-1 参数集（H, C, N, O, S, ...） · < 200 原子 · 非 PBC · 限域/界面 · 有实验验证 · DFTB3 优势（质子转移、氢键、水解离） · 模拟时间尽可能短

---

## 体系一：限域水链在短碳纳米管中的质子转移

### 体系描述

| 项目 | 内容 |
|------|------|
| 结构 | (5,5) 或 (6,6) armchair CNT 片段 + 3–5 H₂O 单列水链 + H 端帽 |
| 原子数 | ~72–162 |
| 元素 | C, H, O |
| 限域 | 水分子单列排列在 ~0.8 nm 直径管道内 |
| 非 PBC | 有限长 CNT，端口氢饱和 |
| 反应 | Grotthuss 质子传递：H₃O⁺ 沿限域水链跳跃 |

### 物理图像

CNT 内径 ~0.8 nm 时，水分子被迫形成单列链（single-file chain），氢键网络呈一维拓扑。质子通过 Zundel (H₅O₂⁺) 中间态沿链传递，速率比体相水高 ~40 倍。DFTB3 的第三阶修正专门优化了质子转移势垒，是模拟此反应的理想半经验方法；delta 修正可进一步校正 CNT 壁–水色散相互作用和势垒高度。

### 建模方案

| 方案 | CNT | 水分子 | 端帽 | 总原子数 | 特点 |
|------|-----|--------|------|----------|------|
| **A（推荐）** | (5,5), 4 环 | 3 H₂O + 1 H₃O⁺ | 10 H | **~72** | 最小可行系统，模拟速度最快 |
| B（标准） | (6,6), 4 环 | 4 H₂O + 1 H₃O⁺ | 12 H | ~117 | 平衡精度与速度 |
| C（大） | (6,6), 6 环 | 5 H₂O + 1 H₃O⁺ | 12 H | ~162 | 更长水链，更好统计 |

**构建步骤**：

1. 用 ASE `nanotube()` 生成有限长 CNT 片段
2. 端口悬挂键加氢饱和
3. 管内放置单列水链（O–O 间距 ~2.7 Å）
4. 一个水替换为 H₃O⁺（加一个质子）以研究质子传递

### 核心文献

#### 理论/计算

| 文献 | 期刊/年份 | 核心内容 |
|------|-----------|----------|
| [Dellago et al., "Mechanism of Fast Proton Transport along 1D Water Chains Confined in CNTs"](https://doi.org/10.1021/ja1046704) | *JACS* **132**, 2010 | 路径积分 MD 揭示限域水链中无势垒 Zundel–Zundel 质子传递，迁移率超体相 40 倍 |
| [Cao et al., "Nature of proton transport in a water-filled CNT and in liquid water"](https://doi.org/10.1039/c3cp50218j) | *PCCP* **15**, 2013 | 对比限域 vs 体相质子动力学，鉴定畸变 Zundel 水合结构 |
| [Goyal et al., "Ab Initio MD Simulation of Water Transport through Short CNTs"](https://doi.org/10.1021/acsomega.2c05588) | *ACS Omega* **7**, 2022 | **非周期短 CNT 的 AIMD**，直接处理端口边界条件问题 |
| [Elstner et al., "Molecular Simulation of Water: DFTB Based Models"](https://doi.org/10.1021/jp503372v) | *JPCB* **118**, 2014 | DFTB3/3ob-3-1 对水和质子化的系统验证 |
| [Dynamics and vibrational spectroscopy of quasi-1D water wires in CNTs](https://doi.org/10.1038/s41598-025-85874-z) | *Scientific Reports*, 2025 | 最新 AIMD：(6,2)/(6,4)/(6,6) CNT 中限域水振动频率蓝移 200–300 cm⁻¹ |

#### 实验

| 文献 | 期刊/年份 | 核心内容 |
|------|-----------|----------|
| [Hummer, Rasaiah & Noworyta](https://doi.org/10.1038/35102535) | *Nature* **414**, 188 (2001) | 经典 MD 预测 CNT 中水的突发性填充与传输 |
| [Kolesnikov et al.](https://doi.org/10.1103/PhysRevLett.93.035503) | *Phys. Rev. Lett.* **93**, 035503 (2004) | **INS 实验**证实 CNT 内限域水异常低频模式 |
| [Tunuguntla et al.](https://doi.org/10.1126/science.aan2438) | *Science* **357**, 792 (2017) | 0.8 nm CNT 中超快水/质子传输 |
| [Noy et al.](https://doi.org/10.1038/nnano.2016.43) | *Nature Nanotech.* **11**, 2016 | 亚纳米 CNT 中质子传输速率超体相一个数量级 |

#### Delta 学习方法学

| 文献 | 期刊/年份 | 核心内容 |
|------|-----------|----------|
| [Implicit Delta Learning of High Fidelity NNPs](https://arxiv.org/abs/2412.06064) | arXiv:2412.06064, 2024 | Delta learning 利用廉价 QM（如 DFTB）基线降低高精度标签需求 |
| [Paesani et al., Δ-ML for MB-pol water potential](https://doi.org/10.1021/acs.jctc.2c00151) | *JCTC* **18**, 2022 | Delta-ML 修正水势函数至 CCSD(T) 精度的范例 |

### 可比对的实验观测量

1. **INS 光谱**（Kolesnikov 2004）→ 从 VDOS 模拟计算
2. **质子传输速率**（Tunuguntla 2017）→ 从 MSD 提取扩散系数
3. **O–H 振动频率蓝移**（Sci. Rep. 2025）→ 从 VDOS 峰位比较
4. **水链翻转动力学** → 从轨迹分析氢键取向自相关函数

---

## 体系二：水在 g-C₃N₄ 纳米片上的吸附与解离

### 体系描述

| 项目 | 内容 |
|------|------|
| 结构 | 庚嗪 (heptazine) 基 g-C₃N₄ 纳米片 (2×2 或 3×3 单元) + 2–4 H₂O |
| 原子数 | ~25–150 |
| 元素 | C, N, H, O |
| 限域 | 水在三嗪/庚嗪孔道或表面 |
| 非 PBC | 有限纳米片，边缘加氢饱和 |
| 反应 | 水在碱性 N 位点的解离：H₂O → OH⁻ + H⁺(→N) |

### 物理图像

g-C₃N₄ 由庚嗪 (C₆N₇) 单元通过桥连 N 原子构成二维网络。表面存在大量碱性 N 位点（桥连 N 和庚嗪环 N），可与水形成强氢键并催化质子转移。光催化水分解的关键步骤之一就是水中 O–H 键的活化与质子向 N 位点的转移。DFTB3 对 N 杂环体系的电荷分布描述存在系统偏差，delta 修正价值极高。

### 建模方案

| 方案 | g-C₃N₄ 片段 | 水分子 | 边缘饱和 | 总原子数 | 特点 |
|------|-------------|--------|----------|----------|------|
| **A（最快）** | 单个庚嗪 C₆N₇H₃ | 2 H₂O | — | **~25** | 最小模型，验证吸附/解离，极快 |
| **B（推荐）** | 3 庚嗪单元 | 3 H₂O | ~6 H | **~80** | 含桥连 N 位点，可研究质子转移 |
| C（大） | 7 庚嗪单元 (花状) | 4 H₂O | ~12 H | ~150 | 含多个孔道，更真实表面 |

**构建步骤**：

1. 从 g-C₃N₄ 晶体结构切出有限片段
2. 边缘悬挂键加 H 饱和
3. 在桥连 N 位点上方放置水分子（H 指向 N，O–N 距离 ~2.8 Å）
4. 几何优化后做 NVT MD

### 核心文献

#### 理论/计算（直接相关）

| 文献 | 期刊/年份 | 核心内容 |
|------|-----------|----------|
| [Computational study of water adsorption and dissociative mechanisms impacting g-C₃N₄](https://doi.org/10.1016/j.ijhydene.2024.11.353) | *Int. J. Hydrogen Energy*, 2025 | **同时使用 DFT、SCC-DFTB 和 ReaxFF** 研究水在 g-C₃N₄ 上的解离 |
| [Cheng et al., "Adsorption and photocatalytic splitting of water on g-C₃N₄"](https://doi.org/10.1039/C4CP02567A) | *PCCP* **16**, 2014 | **DFT + DFTB 联合方法**研究水氧化和 H⁺ 还原 |
| [Ehrmaier et al., "Mechanism of Photocatalytic Water Splitting with g-C₃N₄"](https://doi.org/10.1021/acs.jpca.7b04594) | *J. Phys. Chem. A* **121**, 2017 | 庚嗪–水氢键复合物中的电子/质子转移 |
| [Kwan et al., "Carbon Nitride Photocatalysts: A Computational Perspective"](https://doi.org/10.1021/jp210266b) | *J. Phys. Chem. C* **116**, 2012 | DFT/TD-DFT 对三嗪/庚嗪簇模型水分解热力学 |
| [Zhu et al., "Review on DFT calculation of s-triazine-based carbon nitride"](https://doi.org/10.1002/cey2.19) | *Carbon Energy* **1**, 2019 | DFT 方法在 g-C₃N₄ 体系的系统综述 |

#### 实验（机理验证）

| 文献 | 期刊/年份 | 核心内容 |
|------|-----------|----------|
| [Wang et al.](https://doi.org/10.1038/nmat2317) | *Nature Mater.* **8**, 76 (2009) | **里程碑**：首次报道 g-C₃N₄ 无金属光催化产氢 |
| [Giusto et al. (MPI)](https://doi.org/10.1038/s41586-025-08775-1) | *Nature*, 2025 | 逐步捕获 C₃N₄–水界面的质子耦合电子转移 |
| [Breaking through water-splitting bottlenecks with fluorination](https://doi.org/10.1038/s41467-022-33420-8) | *Nature Commun.* **13**, 2022 | F 掺杂修饰 OER 路径 |
| [Promoting Proton Donation through H-bond Breaking on C₃N₄](https://doi.org/10.1021/acsnano.4c05765) | *ACS Nano* **18**, 2024 | 暴露 N 原子与水形成氢键促进质子转移 |

#### ML 势函数

| 文献 | 期刊/年份 | 核心内容 |
|------|-----------|----------|
| [Integrating ML Potential and XAS for Disordered Carbon Nitrides](https://doi.org/10.1021/acs.chemmater.3c01958) | *Chem. Mater.* **35**, 2023 | ML 势函数用于碳氮化物结构探索 |
| [Deep NN Potential for Multilayer g-C₃N₄](https://doi.org/10.1021/acs.jpclett.4c00595) | *J. Phys. Chem. Lett.*, 2024 | 深度神经网络势函数用于 g-C₃N₄ MD |

### 可比对的实验观测量

1. **水吸附能**（DFT 基准 + 实验 TPD）→ 从优化能量计算
2. **O–H 键活化程度**（红外光谱红移）→ 从 VDOS 分析
3. **质子转移势垒**（Ehrmaier 2017 的 DFT 值）→ NEB 或约束 MD
4. **水–N 氢键几何**（X 射线衍射）→ 从 RDF 分析 O–N 距离

---

## 模拟时间估算与优化策略

### 关键瓶颈分析

| 因素 | CNT 方案 A (72 atoms) | g-C₃N₄ 方案 B (80 atoms) | 当前水盒子 (参考) |
|------|----------------------|--------------------------|-------------------|
| DFTB+ SCF/步 | ~0.5–1 s | ~0.5–1 s | ~1–2 s |
| PaiNN 推理/步 | ~0.05 s | ~0.05 s | ~0.05 s |
| 估算每步总耗时 | ~1 s | ~1 s | ~2 s |

### 最短模拟方案

| 阶段 | 步数 | 时间步 | 物理时间 | 壁钟时间估算 | 目的 |
|------|------|--------|----------|-------------|------|
| 优化 | ~100 步 | — | — | ~2 min | 结构弛豫 |
| NVE 测试 | 2000 步 | 0.5 fs | 1 ps | ~30 min | 能量守恒验证 |
| NVT 采样 | 5000 步 | 0.5 fs | 2.5 ps | ~1.5 h | 平衡态采样 |
| **总计** | | | **~3.5 ps** | **~2 h** | |

**关键优化**：

- 时间步用 **0.5 fs**（非周期小体系，0.5 fs 足够稳定），比当前 0.05–0.1 fs 大 5–10 倍
- 非周期体系无 Ewald 求和，DFTB+ 每步更快

### 质子转移观测时间（CNT 体系）

- 限域水链中质子传递是**近乎无势垒**的（Dellago 2010），皮秒级即可观测到多次质子跳跃
- 2.5 ps 的 NVT 模拟足以捕捉 3–5 次质子转移事件
- 如果观测不到，可升温至 400 K 加速

### 水解离观测时间（g-C₃N₄ 体系）

- 水 O–H 解离有势垒（~0.5–1.0 eV），300 K 下热激活困难
- **解决方案**：
  - **方案 1**：退火模拟（`run_anneal.py`），从 300 K 加热到 600–800 K，5000 步
  - **方案 2**：直接高温（600 K）NVT，加速解离采样
  - **方案 3**：几何优化比较解离前后能量差（无需 MD，几分钟出结果）

### Delta 训练数据准备（时间优化）

| 步骤 | 方法 | 估算时间 |
|------|------|----------|
| DFTB3 采样 MD | 5000 步 NVT (纯 DFTB3) | ~1 h |
| 等间隔抽帧 | 每 10 步取 1 帧 → 500 构型 | 即时 |
| DFT 单点（标准） | revPBE-D3/def2-SVP via ORCA | ~5–10 min/帧 → 500 帧 ≈ **40–80 h** |
| **DFT 单点（推荐）** | **PBE-D3/def2-SVP**（纯 GGA） | **200 帧 ≈ 3–6 h** |
| SchNetPack 训练 | ~100 epoch | ~1–2 h (GPU) |

> 推荐使用 **PBE-D3/def2-SVP**（纯 GGA）而非杂化泛函。对 delta 修正而言，GGA 级别已足够捕获 DFTB3 的系统偏差。

---

## 综合对比与推荐

| 维度 | CNT 水链质子转移 | g-C₃N₄ 水解离 |
|------|-----------------|---------------|
| 推荐原子数 | **72**（方案 A） | **80**（方案 B） |
| 元素 | C, H, O | C, H, N, O |
| 限域强度 | 极强（一维管道） | 中等（表面/孔道） |
| 反应类型 | 质子跳跃（Grotthuss） | 水 O–H 断裂 + 质子→N |
| 反应时间尺度 | **皮秒级（近无势垒）** | 需高温或退火辅助 |
| 最短有意义模拟 | ~2.5 ps NVT | ~2.5 ps NVT@600K 或退火 |
| 估算壁钟时间 | **~2 h** | **~2 h**（+ 退火） |
| DFTB3 匹配度 | 极高 | 高 |
| Delta 价值 | 高 | 极高 |
| 发表潜力 | 高 | 极高 |
| 建模难度 | 低（ASE 内置 CNT 生成器） | 中（需手工切片段） |

### 建议执行策略

**第一步：CNT 体系**（方案 A, 72 atoms）

- 建模最简单（ASE 内置 `nanotube()`），模拟最快
- 质子转移皮秒级即可观测，无需长时间模拟
- 用此体系 2–3 天走通完整流程：建模 → DFTB3 采样 → DFT 训练数据 → PaiNN 训练 → hybrid MD → 分析
- 对比 INS 实验数据（Kolesnikov 2004）验证

**第二步：g-C₃N₄ 体系**（方案 B, 80 atoms）

- 用退火模拟观测水解离，避免长时间等待稀有事件
- 催化方向发表价值高
- 可在 CNT 经验基础上快速复制流程

### Delta 训练数据准备流程（两体系通用）

1. 纯 DFTB3+D3 跑 NVT（300 K, 5000 步, 0.5 fs）→ 采样构型
2. 等间隔抽 **200 帧**
3. DFT 单点：**PBE-D3/def2-SVP** via ORCA
4. delta = E_DFT − E_DFTB3, F_DFT − F_DFTB3
5. SchNetPack 训练 PaiNN（~100 epoch, ~1 h GPU）
6. 验证：DFTB3+delta_PaiNN vs 纯 DFTB3，对比 RDF/VDOS
