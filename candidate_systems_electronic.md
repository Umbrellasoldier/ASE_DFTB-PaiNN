# 候选体系深度调研：电子结构驱动的界面水行为

> 筛选条件：3ob-3-1 参数集 · < 200 原子 · 非 PBC · **NQE 为小量修正**（见末尾说明） · **经典力场做不了（电荷转移/极化驱动）** · DFTB3+delta_PaiNN 有本质优势 · 有实验验证

> **核心定位**：选择经典固定电荷力场**无法描述**的体系，使 DFTB3+delta_PaiNN 的电子结构优势（SCC 自洽电荷 + PaiNN 修正）成为不可替代的方法选择。

---

## 体系一：水在 g-C₃N₄ 纳米片上的电荷转移驱动吸附

### 为什么经典力场做不了

| 经典力场局限 | 具体问题 | 文献依据 |
|-------------|---------|----------|
| **无 g-C₃N₄–水力场参数** | g-C₃N₄ 不是标准生物/有机分子，AMBER/OPLS 等无适用参数 | — |
| **固定电荷** | g-C₃N₄ 中桥连 N（孤对电子富集）和环 N（共轭缺电子）的电子密度差异大，固定电荷无法区分 | Wirth 2014 PCCP |
| **缺乏电荷转移** | 水吸附在 N 位点时发生 N→H（水）电荷转移，改变水的偶极矩和 H-bond 强度 | Ehrmaier 2017 JPC A |
| **ReaxFF 不足** | ReaxFF 可做反应 MD 但"缺乏量子力学严格性，无法预测电子性质" | IJHE 2025（原文） |

### DFTB3+delta_PaiNN 的独特价值

| 方法 | 能力 | 局限 |
|------|------|------|
| **经典力场** | 无法使用 | 无参数，无电荷转移 |
| **ReaxFF** | 可做反应 MD | 电子性质不可靠 |
| **DFTB3 (SCC)** | 自洽电荷描述 N–水电荷转移 | 对 N 杂环电荷分布有系统偏差（~0.05–0.1 e） |
| **DFTB3+delta_PaiNN** | 修正 DFTB3 偏差至 DFT 精度 | 需 ~200 帧 DFT 训练数据 |
| **DFT (PBE-D3)** | 最准确参考 | 太慢，无法做 ps 级 MD |

**价值链**：经典力场（不可用）→ DFTB3（可用但有偏差）→ DFTB3+delta（DFT 精度，DFTB3 速度）→ DFT（验证参考）

### 体系描述

| 项目 | g-C₃N₄ 表面（界面水） | 自由水簇（对照） |
|------|----------------------|----------------|
| 水的 H-bond | H 指向 N 位点，定向吸附 | 各向同性 3D 网络 |
| 电荷转移 | N 孤对电子 → 水 H（~0.05 e） | 无 |
| 水的偶极矩 | 因极化而增大 | 自由态 ~1.85 D |
| H-bond 强度 | 因电荷转移而增强 | 标准 H-bond |

| 项目 | 内容 |
|------|------|
| 结构 | 庚嗪 (heptazine) 基 g-C₃N₄ 纳米片 + 2–3 H₂O |
| 原子数 | **~25–80**（方案 A/B） |
| 元素 | C, H, N, O |
| 对照组 | 相同数量的自由 H₂O 簇（无 g-C₃N₄） |
| 非 PBC | 有限纳米片，边缘加氢饱和 |
| 关键 N 位点 | 桥连 N（sp² 孤对电子，最强碱性）、环 N（共轭体系内） |

### 建模方案

| 方案 | g-C₃N₄ 片段 | 水分子 | 总原子数 | 特点 |
|------|-------------|--------|----------|------|
| **A（最快）** | 单个庚嗪 C₆N₇H₃ | 2 H₂O | **~25** | 最小模型，单一 N 环境，极快 |
| **B（推荐）** | 3 庚嗪单元 | 3 H₂O | **~80** | 含桥连 N 位点，多种 N 环境对比 |
| C（大） | 7 庚嗪单元 (花状) | 4 H₂O | ~150 | 含三嗪孔道，更真实表面 |
| **对照** | 无 | 3 H₂O | ~9 | 自由簇基线 |

**构建步骤**：

1. 从 g-C₃N₄ 晶体结构切出有限片段（3 庚嗪单元）
2. 边缘悬挂键加 H 饱和
3. 在桥连 N 位点上方放置水分子（H 指向 N，O–N 距离 ~2.8 Å）
4. 几何优化后做 NVT MD（300 K）
5. 对照组：相同 3 H₂O 自由簇，同条件 NVT

**对比分析设计**：

| 分析项 | g-C₃N₄ + 水 | 自由水簇 | 经典力场能做？ |
|--------|------------|---------|-------------|
| O–N RDF | 有明确峰（~2.8 Å） | 无 O–N 峰 | **不能**（无参数） |
| H-bond 统计 | 水→N H-bond | 仅水–水 H-bond | **不能** |
| 水取向分布 | H 朝向 N 定向排列 | 随机 | **不能** |
| Mulliken 电荷 | N 电荷减少（电荷转移） | 标准 | **不能**（无电子结构） |
| 吸附能 | 可计算 E_ads | 无吸附 | **不能** |

### 核心文献

#### 理论/计算（直接相关）

| 文献 | 期刊/年份 | 核心内容 | 与本项目的关系 |
|------|-----------|----------|-------------|
| [Water adsorption and dissociation on g-C₃N₄](https://doi.org/10.1016/j.ijhydene.2024.12.515) | *IJHE* **102**, 2025 | **同时使用 DFT、SCC-DFTB 和 ReaxFF**；明确指出 ReaxFF 缺乏电子性质预测能力 | 直接验证 DFTB 方法适用性 |
| [Adsorption and splitting of water on g-C₃N₄](https://doi.org/10.1039/C4CP02021A) | *PCCP* **16**, 2014 | **DFT + DFTB 联合方法**研究水在 g-C₃N₄ 上的吸附和光催化分解 | DFTB 用于 g-C₃N₄–水体系的先例 |
| [Photocatalytic Water Splitting with g-C₃N₄](https://doi.org/10.1021/acs.jpca.7b04594) | *JPC A* **121**, 2017 | 庚嗪–水复合物的电子/质子转移 | 水在 N 位点的吸附几何参考 |
| [DFT on s-triazine-based carbon nitride](https://doi.org/10.1002/cey2.1) | *Carbon Energy* **1**, 2019 | DFT 方法在 g-C₃N₄ 体系的系统综述 | 方法学参考 |
| [Deep NN Potential for g-C₃N₄](https://doi.org/10.1016/j.icheatmasstransfer.2024.108354) | *Int. Commun. Heat Mass Transf.*, 2024 | 深度 NN 势函数用于 g-C₃N₄ 热输运和力学性质 MD | ML 势函数先例（我们用 delta-learning 替代） |

#### 实验

| 文献 | 期刊/年份 | 核心内容 | 可比对量 |
|------|-----------|----------|---------|
| [Wang et al.](https://doi.org/10.1038/nmat2317) | *Nature Mater.* **8**, 2009 | 首次报道 g-C₃N₄ 光催化产氢 | 水–g-C₃N₄ 相互作用的实验背景 |
| [Giusto et al.](https://doi.org/10.1038/s41467-024-55518-x) | *Nature Commun.* **16**, 374, 2025 | 逐步捕获 C₃N₄–水界面的质子耦合电子转移 | 界面水行为的最新实验证据 |
| [Proton Donation via H-bond Breaking on C₃N₄](https://doi.org/10.1021/acsnano.4c04797) | *ACS Nano* **18**, 20435–20448, 2024 | 暴露 N 原子与水形成 H-bond 促进质子转移 | N–水 H-bond 的实验证据 |

#### Delta 学习适用性

| DFTB3 偏差来源 | 具体表现 | Delta 修正价值 |
|---------------|---------|---------------|
| N 杂环电荷分布 | 桥连 N vs 环 N 的 Mulliken 电荷偏差 ~0.05–0.1 e | PaiNN 学习位点特异性电荷修正 |
| N–水 H-bond 能 | DFTB3 对 N···H–O H-bond 强度低估 ~1–2 kcal/mol | 修正吸附能至 DFT 精度 |
| 色散（D3） | 庚嗪 π 体系与水的色散精度有限 | 改善水在表面的位置和取向 |

### 可比对的实验/理论观测量

1. **水吸附能**（DFT 基准 + TPD 实验）→ 从优化能量计算 E_ads = E(g-C₃N₄+水) − E(g-C₃N₄) − E(水)
2. **O–N 距离**（DFT 文献值 ~2.8 Å）→ 从 RDF (O–N) 提取
3. **水取向分布** → 从轨迹分析水 H 原子相对于 N 位点的角度分布
4. **H-bond 统计** → 水→N H-bond 数量和寿命
5. **Mulliken 电荷变化** → DFTB3 直接输出，对比 DFT 单点值

---

## 体系二：N 掺杂 vs 原始石墨烯纳米片的水吸附对比

### 为什么经典力场做不了

| 经典力场局限 | 具体问题 |
|-------------|---------|
| **无 N-graphene–水力场参数** | N 掺杂石墨烯不是标准 OPLS/AMBER 支持的分子类型 |
| **固定电荷无法区分 C/N** | N 替代 C 后，周围 C 原子的电子密度重新分布；固定电荷方案无法捕捉 |
| **缺乏极化响应** | 水吸附在 N 位点时诱导局部极化，固定电荷不响应 |
| **同一力场无法同时描述** | 原始石墨烯（疏水）和 N 掺杂石墨烯（局部亲水）的差异 |

### DFTB3+delta_PaiNN 的独特价值

- **同一个 SCC-DFTB3 哈密顿量**自然处理 C 和 N 原子的电子结构差异
- **同一个 delta_PaiNN 模型**（训练集含 C, H, N, O）同时覆盖掺杂和非掺杂体系
- 无需为每种掺杂构型开发新力场 → **天然可转移性**

### 体系描述

| 项目 | N-掺杂石墨烯 + 水 | 原始石墨烯 + 水（对照） |
|------|-------------------|----------------------|
| 表面极性 | N 位点局部亲水（孤对电子） | 均匀疏水 |
| 水的吸附位点 | 优先在 N 原子上方 | 无优先位点（弱物理吸附） |
| 电荷转移 | N → 水 H（~0.03–0.05 e） | 极小（~0.01 e） |
| 水取向 | H 指向 N | 随机/平行于表面 |

| 项目 | 内容 |
|------|------|
| 结构 | 石墨烯纳米片 (~C₅₄H₁₈, 六角形) + 2–3 N 替代 + 3 H₂O |
| 原子数 | **~80–90** |
| 元素 | C, H, N, O |
| 对照组 | 相同石墨烯片但无 N 掺杂 + 3 H₂O |
| 非 PBC | 有限纳米片，边缘 H 饱和 |
| N 掺杂类型 | graphitic N（替代晶格 C）或 pyridinic N（边缘） |

### 建模方案

| 方案 | 石墨烯片 | N 掺杂 | 水 | 总原子数 | 特点 |
|------|---------|--------|-----|----------|------|
| **A（推荐）** | C₅₄H₁₈ (冠烯大小) | 2 graphitic N | 3 H₂O | **~83** | 最小完整模型，含内部 N 位点 |
| B（边缘 N） | C₅₄H₁₈ | 2 pyridinic N (边缘) | 3 H₂O | **~83** | 边缘 N 更碱性，吸附更强 |
| **对照** | C₅₄H₁₈ | 无 | 3 H₂O | **~81** | 原始石墨烯基线 |

**构建步骤**：

1. 用 ASE 生成六角形石墨烯纳米片（如 `graphene_nanoflake` 或手动构建冠烯结构）
2. 边缘加 H 饱和
3. 选择 2 个内部 C 原子替换为 N（graphitic N）
4. 在 N 位点上方 ~3 Å 放置水分子
5. 几何优化后做 NVT MD（300 K）
6. 对照组：相同纳米片不做 N 替换，同条件

**对比分析设计**：

| 分析项 | N-石墨烯 + 水 | 原始石墨烯 + 水 | 差异来源 |
|--------|-------------|---------------|---------|
| 水–表面距离 | 更近（~2.8 Å at N site） | 较远（~3.2 Å） | N 的电荷转移吸引 |
| H-bond 数 | 水→N H-bond 出现 | 仅水–水 H-bond | 电荷转移 |
| 水取向 | H 朝向 N | H 平行于表面 | 极化效应 |
| 停留时间 | 水在 N 位点附近停留更久 | 快速扩散离开 | 吸附增强 |

### 核心文献

#### 理论/计算

| 文献 | 期刊/年份 | 核心内容 |
|------|-----------|----------|
| [N-doped SWCNT: DFT and MD](https://doi.org/10.1016/j.jmgm.2021.108111) | *J. Mol. Graph. Model.* **111**, 108111, 2022 | N 掺杂 CNT 的电子和力学性质 DFT 研究 |
| [Heteroatom-doped carbon allotropes](https://doi.org/10.1021/bk-2024-1491.ch007) | ACS Symp. Ser., 2024 | 杂原子掺杂碳材料的合成、表征及催化应用 |
| [Heterogeneous charge polarization and friction at water-graphene interfaces](https://doi.org/10.1021/acs.jpclett.4c01274) | *JPC Lett.* **15**, 2024 | DFT-ML 揭示石墨烯–水界面非均匀电荷极化及其对摩擦的影响 |
| [Wettability of Tetrahexcarbon: MD, DFT, and AIMD](https://doi.org/10.1021/acs.langmuir.3c00750) | *Langmuir*, 2023 | MD/DFT/AIMD 方法评估 tetrahexcarbon 碳同素异形体润湿性 |

#### 实验

| 文献 | 期刊/年份 | 核心内容 |
|------|-----------|----------|
| N-doped graphene contact angle measurements | 多篇 2018–2024 | N 掺杂显著降低接触角（疏水→亲水转变） |
| XPS 表征 N 掺杂位点 | 多篇 | 确认 graphitic N vs pyridinic N 的电子结构差异 |

#### Delta 学习适用性

| DFTB3 偏差来源 | 具体表现 | Delta 修正价值 |
|---------------|---------|---------------|
| N 掺杂位点电荷 | graphitic N 周围 C 的电荷偏差 | 修正局部电荷分布 |
| 水–N 相互作用 | DFTB3 对 N···H–O 弱 H-bond 能量偏差 | 改善吸附能和几何 |
| 水–石墨烯色散 | D3 对 π–水相互作用精度有限 | 改善水–表面距离 |

### 可比对的实验/理论观测量

1. **水吸附能差值** → E_ads(N-石墨烯) − E_ads(原始石墨烯)，对比 DFT 文献值
2. **水–表面距离** → 从轨迹提取水 O 到最近表面原子的距离分布
3. **水取向分布** → 水 OH 键方向相对于表面法线的角度分布
4. **H-bond 统计** → 水→N H-bond 出现频率（N-石墨烯独有）
5. **接触角趋势** → 定性对比：N 掺杂使表面更亲水（实验已验证）

---

## 模拟时间估算

### 关键瓶颈分析

| 因素 | 体系一 B (g-C₃N₄, ~80 atoms) | 体系二 A (N-graphene, ~83 atoms) |
|------|------------------------------|----------------------------------|
| DFTB+ SCF/步 | ~0.5–1 s | ~0.5–1 s |
| PaiNN 推理/步 | ~0.05 s | ~0.05 s |
| 估算每步总耗时 | ~1 s | ~1 s |

### 最短模拟方案

| 阶段 | 步数 | 时间步 | 物理时间 | 壁钟时间 | 目的 |
|------|------|--------|----------|---------|------|
| 优化 | ~200 | — | — | ~3 min | 结构弛豫 |
| NVE 测试 | 2000 | 0.5 fs | 1 ps | ~30 min | 能量守恒验证 |
| NVT 采样 | 5000 | 0.5 fs | 2.5 ps | ~1.5 h | 吸附/H-bond 采样 |
| **总计** | | | **~3.5 ps** | **~2 h** | |

**注意**：水在 g-C₃N₄ 表面的吸附是热力学有利过程（无势垒），NVT 中水分子会自发定位到 N 位点附近。2.5 ps 足够采样平衡吸附构型。

---

## 综合对比与推荐

| 维度 | 体系一：g-C₃N₄ + 水 | 体系二：N-graphene + 水 |
|------|---------------------|----------------------|
| 推荐原子数 | **~80**（方案 B） | **~83**（方案 A） |
| 元素 | C, H, N, O | C, H, N, O |
| 电子结构效应 | 极强（多种 N 位点，电荷转移驱动） | 强（N 掺杂创建极性位点） |
| 经典力场可行性 | **不可行**（无参数 + 无电荷转移） | **不可行**（无参数） |
| DFTB 文献先例 | **有**（IJHE 2025, PCCP 2014） | 无直接先例 |
| 实验数据 | **极丰富**（Nature 级别多篇） | 丰富（接触角、XPS） |
| 限域 vs 非限域对比 | 表面水 vs 自由水簇 | N-掺杂 vs 原始表面 |
| Delta 价值 | **极高**（N 杂环电荷偏差大） | 高 |
| 建模难度 | 中（需从晶体切片段） | 低（石墨烯片 + 替换 C→N） |
| 发表潜力 | **极高**（光催化热门方向） | 高（掺杂碳材料） |

### 建议执行策略

**第一步：体系一 方案 A（单庚嗪 + 2 H₂O，~25 原子）**

- 最小模型，几分钟出结果
- 验证 DFTB3 对庚嗪–水 H-bond 的描述
- 对比 DFT 单点验证 delta 修正效果
- 确认水自发定位到 N 位点

**第二步：体系一 方案 B（3 庚嗪 + 3 H₂O，~80 原子）**

- 含桥连 N 和环 N 两种位点
- NVT 采样水在不同 N 位点的吸附偏好
- 对比自由水簇（对照组）的 H-bond 统计差异

**第三步：体系二（N-graphene vs pristine graphene）**

- 在体系一验证方法后，扩展到石墨烯体系
- 直接对比掺杂 vs 非掺杂，展示电子结构效应

### Delta 训练数据准备流程

1. 纯 DFTB3+D3 跑 NVT（300 K, 5000 步, 0.5 fs）→ 采样构型
2. 等间隔抽 **200 帧**
3. DFT 单点：**PBE-D3/def2-SVP** via ORCA
4. delta = E_DFT − E_DFTB3, F_DFT − F_DFTB3
5. SchNetPack 训练 PaiNN（~100 epoch, ~1 h GPU）
6. 验证：对比 DFTB3 vs DFTB3+delta_PaiNN 的吸附能、O–N 距离、H-bond 统计

---

## 具体模拟流程

> 以**体系一 方案 A（单庚嗪 + 2 H₂O，~25 原子）**为例，验证通过后扩展到方案 B 和体系二。

### 总体流程

```
阶段 0: 结构构建 ─── ASE Python 脚本 → initial_structure.xyz
    │
阶段 1: DFTB3+D3 采样 MD ─── run_workflow.py (USE_PAINN=False) → NVT 轨迹
    │
阶段 2: DFT 单点 ─── ORCA PBE-D3(BJ)/def2-SVP → delta 训练集
    │
阶段 3: PaiNN 训练 ─── SchNetPack → best_inference_model
    │
阶段 4: 生产 MD + 分析 ─── run_workflow.py (USE_PAINN=True) → 对比结果
```

---

### 阶段 0：结构构建

#### 体系一 方案 A — 单庚嗪 C₆N₇H₃ + 2 H₂O

庚嗪（heptazine / tri-s-triazine）骨架为 C₆N₇ 平面环，3 个边缘 N 用 H 饱和 → C₆N₇H₃（16 原子）+ 2 H₂O（6 原子）= **22 原子**。

```python
# build_heptazine_water.py
from ase import Atoms
from ase.io import write
import numpy as np

# === 庚嗪 C6N7H3 坐标（平面，从 DFT 优化结构） ===
# 中心 N 原子在原点，三重对称
# 参考：Ehrmaier 2017 JPC A 支持信息
heptazine = Atoms(
    symbols='C6N7H3',
    positions=[
        # 6 个 C 原子（三嗪环连接处）
        # 7 个 N 原子（3 环内 + 3 桥连 + 1 中心）
        # 3 个 H 原子（边缘 N 饱和）
        # 具体坐标从文献或 DFT 优化获取
    ]
)

# === 放置水分子 ===
# 水 1：O 在桥连 N₁ 上方 2.8 Å，一个 H 指向 N
water1_O  = bridging_N1_pos + np.array([0, 0, 2.8])
water1_H1 = water1_O + np.array([0, 0.76, -0.59])  # H 朝向 N
water1_H2 = water1_O + np.array([0, -0.76, 0.59])   # H 朝外

# 水 2：O 在另一桥连 N₂ 上方
water2_O  = bridging_N2_pos + np.array([0, 0, 2.8])
# ... 同理

# === 对照组：自由水簇 ===
free_water = Atoms('OH2OH2', positions=[...])

# === 写出 ===
write('heptazine_2water.xyz', system)
write('free_2water.xyz', free_water)
```

**关键几何参数**：
| 参数 | 值 | 来源 |
|------|-----|------|
| C–N (环内) | 1.32–1.34 Å | DFT 优化 |
| C–N (桥连) | 1.39 Å | DFT 优化 |
| N–H (边缘) | 1.01 Å | 标准值 |
| O···N (吸附) | ~2.8 Å | Wirth 2014 PCCP |
| O–H···N 角度 | ~170° | 近线性 H-bond |

#### 体系一 方案 B — 3 庚嗪单元 + 3 H₂O

从 g-C₃N₄ 晶体（空间群 P6̄m2, a=b=7.13 Å）切 3 个庚嗪的有限片段：

1. 加载 g-C₃N₄ bulk CIF（如 ICSD/COD 数据库）
2. 沿 ab 面切出 3 个相邻庚嗪单元
3. 切割面悬挂键 → N 加 H 饱和，C 加 H 饱和
4. 真空间距 > 10 Å（非 PBC 不需要，但确保水不飞太远）
5. 在 3 个桥连 N 位点上方放水分子

总原子数：~60 (骨架) + ~9 (3×H₂O) + ~10 (饱和 H) ≈ **~80 原子**

#### 体系二 — N-掺杂石墨烯

```python
from ase.build import graphene_nanoribbon
# 或手动构建 C54H18 六角形纳米片
# 选择 2 个非相邻内部 C 原子 → 替换为 N
# 在 N 位点上方 ~3 Å 放 3 个 H2O
```

---

### 阶段 1：纯 DFTB3+D3 采样 MD

#### config.py 修改清单

```python
# ===== 体系切换（修改这些） =====
SYSTEM_PERIODIC = False              # 有限纳米片，非 PBC
USE_PAINN = False                    # 纯 DFTB3+D3（采样阶段）
DFTB_LABEL = 'gcn_water'             # 输出文件前缀

# ===== 输入结构 =====
MINIMIZE_INPUT_STRUCTURE = '/path/to/heptazine_2water.xyz'

# ===== MD 参数（重原子体系，时间步可放大） =====
NVE_TIMESTEP = 0.5                   # fs（原 0.1 fs 用于纯水，含 C-N 可用 0.5）
NVE_STEPS = 2000                     # 1 ps NVE 测试
NVT_TIMESTEP = 0.5                   # fs
NVT_STEPS = 5000                     # 2.5 ps NVT 采样
NVT_TEMPERATURE = 300                # K
NVT_FRICTION = 0.01                  # 1/fs（Langevin，较小值减少扰动）
CHECKPOINT_INTERVAL = 100            # 每 100 步存检查点

# ===== SCC 精度 =====
DFTB_SCC_TOLERANCE = 1e-6            # NORMAL 精度，MD 足够
DFTB_MAX_SCC_ITERATIONS = 1000

# ===== 非 PBC 设置 =====
# 移除或注释 Ewald/k-points 相关配置
# calculators.py 已通过 SYSTEM_PERIODIC 自动切换
```

#### 执行

```bash
cd src
python simulation/run_workflow.py
# 工作流自动执行：
#   01_minimize/ → 结构优化（BFGS, fmax=0.05 eV/Å）
#   02_nve/      → 2000 步 NVE（能量守恒验证 R < 1e-3）
#   03_nvt/      → 5000 步 NVT（300 K Langevin 采样）
```

#### 训练帧提取

```python
# extract_training_frames.py
from ase.io import read, write
traj = read('output/.../03_nvt/nvt_md.traj', index=':')
# 等间隔抽 200 帧
indices = np.linspace(0, len(traj)-1, 200, dtype=int)
for i, idx in enumerate(indices):
    write(f'training_configs/frame_{i:04d}.xyz', traj[idx])
```

---

### 阶段 2：DFT 单点计算（ORCA）

#### ORCA 输入模板

```
# orca_singlepoint.inp
! PBE D3BJ def2-SVP TightSCF
%pal nprocs 12 end
%scf
  MaxIter 300
end
* xyzfile 0 1 frame_0000.xyz
```

**参数选择**：
| 参数 | 选择 | 理由 |
|------|------|------|
| 泛函 | PBE | 与 DFTB3 训练集一致；性价比最优 |
| 色散 | D3BJ | 与 DFTB3+D3 参数一致（s6=1.0, s8=0.722, a1=0.429, a2=4.440） |
| 基组 | def2-SVP | ~25 原子可快速完成；方案 B 用 def2-SVP 或升级 def2-TZVP |
| 电荷/自旋 | 0 / 1 | 闭壳层中性体系 |

**注意**：D3 参数在 PBE 和 DFTB3 中**不同**。PBE-D3(BJ) 使用 PBE 专用参数（s8=0.722），DFTB3-D3(BJ) 使用 3ob 参数（s8=3.209）。这个差异是 delta 修正的一部分。

#### 批量计算脚本

```bash
# run_orca_batch.sh
for xyz in training_configs/frame_*.xyz; do
    name=$(basename $xyz .xyz)
    mkdir -p dft_calcs/$name
    sed "s|frame_0000.xyz|$xyz|" orca_template.inp > dft_calcs/$name/calc.inp
    cd dft_calcs/$name
    /path/to/orca calc.inp > calc.out
    cd ../..
done
```

#### Delta 计算

```python
# compute_delta.py
import numpy as np
from ase.io import read
from ase.calculators.dftb import Dftb

for frame_file in sorted(glob('training_configs/frame_*.xyz')):
    atoms = read(frame_file)

    # ORCA 能量/力（从 .out 提取）
    E_dft, F_dft = parse_orca_output(...)

    # DFTB3 能量/力（相同构型）
    atoms.calc = create_dftb_calculator()
    E_dftb = atoms.get_potential_energy()
    F_dftb = atoms.get_forces()

    # Delta
    delta_E = E_dft - E_dftb
    delta_F = F_dft - F_dftb

    # 存入 ASE database
    db.write(atoms, data={'energy': delta_E, 'forces': delta_F})
```

#### 预期 Delta 量级

| 性质 | 预期 delta 量级 | 来源 |
|------|----------------|------|
| 能量 | ~0.5–2 eV (总体系) | PBE vs DFTB3 系统偏差 |
| 能量/原子 | ~20–80 meV/atom | 取决于 N 杂环偏差大小 |
| 力 | ~0.1–0.5 eV/Å | N 位点附近最大 |

---

### 阶段 3：SchNetPack PaiNN 训练

#### 数据集准备

```python
# prepare_schnetpack_db.py
import schnetpack as spk
from schnetpack.data import ASEAtomsData

# 创建 SchNetPack 数据库
new_dataset = ASEAtomsData.create(
    'delta_gcn_water.db',
    distance_unit='Ang',
    property_unit_dict={
        'energy': 'eV',
        'forces': 'eV/Ang'
    }
)

# 写入 delta 数据
for atoms, delta_E, delta_F in delta_data:
    new_dataset.add_systems(
        [atoms],
        [{'energy': np.array([delta_E]),
          'forces': delta_F}]
    )
```

#### 训练配置

```yaml
# train_painn.yaml
model:
  representation:
    type: PaiNN
    n_atom_basis: 128
    n_interactions: 3
    radial_basis:
      type: GaussianRBF
      n_rbf: 20
    cutoff: 5.0  # Å
  output:
    energy:
      type: Atomwise
      output_key: energy
    forces:
      type: Forces
      calc_forces: true

training:
  batch_size: 10
  num_train: 180
  num_val: 20
  max_epochs: 100
  lr: 1e-3
  loss:
    energy_weight: 0.01
    forces_weight: 0.99  # 力为主要训练目标
```

#### 训练命令

```bash
spktrain experiment=train_painn \
  data.datapath=delta_gcn_water.db \
  data.num_train=180 data.num_val=20 \
  model.representation.cutoff=5.0
```

#### 验证指标

| 指标 | 目标值 | 不可接受 |
|------|--------|---------|
| MAE(E) | < 1 meV/atom | > 5 meV/atom |
| MAE(F) | < 50 meV/Å | > 200 meV/Å |
| 力相关系数 R² | > 0.95 | < 0.8 |

---

### 阶段 4：生产 MD + 分析对比

#### config.py 切换到 hybrid 模式

```python
USE_PAINN = True
PAINN_MODEL_PATH = '/path/to/best_inference_model'  # 阶段 3 输出
```

#### 运行矩阵

| 编号 | config 设置 | 输入结构 | 物理意义 |
|------|------------|---------|---------|
| **Run 1** | `USE_PAINN=False` | heptazine + 2H₂O | DFTB3 基线（g-C₃N₄+水） |
| **Run 2** | `USE_PAINN=True` | heptazine + 2H₂O | DFTB3+delta（g-C₃N₄+水） |
| **Run 3** | `USE_PAINN=False` | 自由 2H₂O 簇 | DFTB3 对照 |
| **Run 4** | `USE_PAINN=True` | 自由 2H₂O 簇 | DFTB3+delta 对照 |

每个 Run 执行：`python simulation/run_workflow.py`（minimize → nve → nvt）

#### 分析项与工具

| 分析项 | 工具 | 修改需求 | 命令 |
|--------|------|---------|------|
| **O–N RDF** | `analysis/rdf.py` | 添加 `RDF_PAIRS = [('O','N')]` 到 config | `python analysis/rdf.py <traj> --skip 100` |
| **O–O RDF** | `analysis/rdf.py` | 已有 | 同上 |
| **H-bond 统计** | `analysis/hbond.py` | 扩展 acceptor 定义含 N | `python analysis/hbond.py <traj> --mode water` |
| **吸附能** | 手动计算 | 无 | `E_ads = E(体系) - E(g-C₃N₄) - E(水)` |
| **Mulliken 电荷** | DFTB+ 输出 | 在 `detailed.out` 中 | 解析 DFTB+ 输出文件 |
| **水取向分布** | 新脚本 | 需编写 | 分析 O-H 向量相对 N 位点方向的角度分布 |

#### 预期结果对比

| 量 | DFTB3 (Run 1) | DFTB3+delta (Run 2) | DFT 参考 | 自由水 |
|----|---------------|---------------------|---------|--------|
| O–N 距离 | ~2.9 Å | **~2.8 Å** | 2.8 Å | — |
| 水→N H-bond | 有，偏弱 | **有，强度正确** | 参考 | 无 |
| N Mulliken 电荷变化 | ΔQ ~-0.03 e | **ΔQ ~-0.05 e** | -0.05 e | 0 |
| 吸附能 | 低估 ~1-2 kcal/mol | **接近 DFT** | 基准 | — |

---

### 阶段扩展：方案 B（3 庚嗪 + 3H₂O）和体系二

方案 A 验证通过后：

1. **方案 B**：将相同流程应用于 ~80 原子体系
   - 需要更多 DFT 训练帧（仍为 200 帧，但每帧计算更慢）
   - def2-SVP 对 80 原子仍可行（每帧 ~10-30 min）
   - 新增分析：桥连 N vs 环 N 位点的吸附偏好对比

2. **体系二（N-graphene）**：
   - 需训练新的 delta 模型（含石墨烯 C-C 键环境）
   - 或在方案 B 训练集基础上扩展（如果原子种类和化学环境足够覆盖）
   - 新增分析：N-掺杂 vs 原始石墨烯的水–表面距离分布差异

---

### DFT 验证点

在关键节点进行 DFT 单点验证（非训练集构型）：

| 验证点 | 方法 | 构型来源 | 比较 |
|--------|------|---------|------|
| 优化后结构 | PBE-D3/def2-TZVP | minimize 输出 | 几何参数 vs DFTB3 vs DFTB3+delta |
| NVT 快照 ×5 | PBE-D3/def2-SVP | NVT 等间隔抽取 | 能量/力误差 vs 训练集精度 |
| 吸附能 | PBE-D3/def2-TZVP | 优化结构 | E_ads(DFT) vs E_ads(DFTB3) vs E_ads(delta) |

---

### NQE 局限性说明

本项目采用**经典核动力学**（Born-Oppenheimer MD），未包含核量子效应（NQE）。对于涉及 O-H···N 氢键的体系，NQE 的影响如下：

| NQE 效应 | 量级 | 对本项目的影响 |
|----------|------|--------------|
| O-H 伸缩 ZPE | ~4.6 kcal/mol | 系统偏差，在 g-C₃N₄+水 和自由水中**同等存在**，相对比较时**部分抵消** |
| H-bond 能量 ZPE 修正 | ~0.5–1 kcal/mol | 与电荷转移效应（~1–2 kcal/mol）**同量级**；影响绝对吸附能 |
| H 量子离域 | O-H···N 距离偏移 ~0.03–0.05 Å | 影响 RDF 峰位精度，不改变定性趋势 |

**应对策略**：
1. **聚焦相对比较**：DFTB3 vs DFTB3+delta 的差异不受 NQE 影响（两者共享同一经典核近似）
2. **聚焦定性趋势**：水是否优先吸附在 N 位点、H-bond 有/无、取向偏好等不受 NQE 定性影响
3. **静态 ZPE 修正**：对吸附能进行谐振分析 ZPE 修正（∆ZPE = ZPE(吸附态) − ZPE(分离态)），无需 PIMD
4. **避免 NQE 敏感量**：不比较振动光谱（VDOS/IR），不讨论质子转移速率

> **总结**：经典 MD 是 AIMD 领域研究水–表面相互作用的标准做法。NQE 是已知局限但非致命缺陷，通过相对比较和静态修正可有效缓解。本项目的核心价值在于展示 delta-learning 对 DFTB3 电子结构偏差的修正能力，这一目标不受 NQE 影响。
