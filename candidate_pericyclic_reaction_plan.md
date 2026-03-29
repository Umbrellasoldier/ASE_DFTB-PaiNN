# 周环反应与多构象控制环化/重排体系研究计划

> 状态：计划文档
>
> 说明：本文件只整理当前已讨论并收敛的研究与实现计划，不执行代码实现。

---

## 1. 计划摘要

本项目拟将现有 `DFTB3+D3 / delta-PaiNN / ASE` 分子动力学框架，从“通用结构优化与 MD 框架”扩展为“可用于周环反应路径与多构象控制研究”的平台。

当前建议的 **v1 主线** 不是直接做通用平台，而是先围绕一个单一、可控、文献扎实的中性周环反应建立完整工作流，然后再扩展到更一般的环化/重排体系。

v1 的默认标杆体系为：

- **主体系**：`furan + maleic anhydride`
- **辅助 sanity case**：`cyclopentadiene + maleic anhydride`

选择原则是：

- 中性、主族元素体系，不依赖显著核量子效应
- 具有明确的 `endo/exo` 通道和多构象控制问题
- 有充分的实验与高水平理论/计算文献
- 适合用 `DFTB3` 做低成本路径粗搜索，再用 `CP2K/DFT` 做参考标签，并训练 reaction-specific `delta-PaiNN`

v1 不把“无偏 MD 直接跨越势垒并统计速率”作为主要目标，而是把以下内容作为核心交付：

1. 预反应复合物构象集合与 `endo/exo` 通道分群
2. 约束扫描、NEB、TS 与下坡连接验证
3. `DFTB3`、`CP2K`、`DFTB3+delta` 的对比
4. 预反应盆地与产物盆地的短程动力学采样
5. 一份可复现实验/文献趋势的 barrier/selectivity 报告

---

## 2. 研究目标与科学问题

### 2.1 总目标

建立一个适用于周环反应的反应工作流，使本项目能够在“低成本路径探索”与“高精度关键点校正”之间取得平衡，并形成一套后续可扩展到其他周环反应的模板。

### 2.2 v1 核心科学问题

1. `DFTB3+D3` 能否正确给出 `furan + maleic anhydride` 的预反应复合物几何、`endo/exo` 通道排序和 TS 拓扑。
2. 预反应构象集合而不是单一最低能构象，是否决定了 `endo/exo` 通道的有效入口分布。
3. reaction-specific `delta-PaiNN` 能否显著修正 `DFTB3` 在路径、TS 邻域与 stationary points 上的误差。
4. 文献中常用的 `activation strain` / `distortion-interaction` 与 secondary orbital interaction 图像，能否在本项目工作流中重现并量化。

### 2.3 主要观测量

- 预反应复合物的构象簇、权重与关键几何参数
- 两根 forming bond 距离及其异步性
- `endo/exo` 两条路径的扫描面、NEB 曲线与 TS 结构
- `endo/exo` 两条通道的活化能与产物相对稳定性
- `DFTB3`、`CP2K`、`DFTB3+delta` 三层结果的误差对比
- 300 K 下预反应盆地的短程动力学与构象重分布

---

## 3. 标杆体系选择

### 3.1 主体系：`furan + maleic anhydride`

推荐将 `furan + maleic anhydride` 作为 v1 主体系，原因如下：

- 是经典中性 Diels-Alder 反应，元素只含 `H/C/O`
- 存在明确的 `endo/exo` 竞争与多构象入口问题
- 文献中已有实验速率、理论机理和预反应中间体直接观测
- 不涉及显著质子转移、PCET 或 NQE 主导问题
- 在当前项目的元素能力、真空模型和反应路径目标下最稳妥

### 3.2 辅助 sanity case：`cyclopentadiene + maleic anhydride`

保留 `cyclopentadiene + maleic anhydride` 作为辅助验证体系，只用于检查：

- 新工作流是否能恢复经典 `endo rule`
- secondary orbital interaction 的定性趋势是否存在
- `DFTB3` 与 `delta-PaiNN` 是否至少能在简单经典体系上给出合理排序

该体系不作为 v1 主数据集中心，也不承担主要方法学叙事。

### 3.3 v1 不纳入的体系

以下体系不进入 v1 主线：

- 催化不对称 Diels-Alder
- 分子内 Diels-Alder
- Cope 重排 / electrocyclization
- 显式溶剂周环反应自由能面

这些内容保留为后续扩展方向。

---

## 4. 参考文献

### 4.1 理论框架与机理解释

1. Fernández, I.; Bickelhaupt, F. M. **The Activation Strain Model and Molecular Orbital Theory: Understanding and Designing Chemical Reactions.** *Chem. Soc. Rev.* 2014, 43, 4953-4967.  
   DOI: https://doi.org/10.1039/C4CS00055B
   内容简介：这是一篇关于 activation strain model, ASM 的综述，核心思想是把反应势能沿反应坐标分解为反应物形变代价 `strain` 与片段相互作用 `interaction` 两部分，并结合分子轨道图像解释反应活性与选择性来源。  
   对本课题的作用：它提供了后续解释 `endo/exo` 势垒差、异步性和取向效应的统一分析框架，适合作为 barrier/selectivity report 的理论主线。

2. Fernández, I.; Bickelhaupt, F. M. **The Activation Strain Model of Chemical Reactivity.** *Chem. Asian J.* 2016, 11, 328-342.  
   DOI: https://doi.org/10.1002/asia.201601203
   内容简介：这篇 focus review 更聚焦于 Diels-Alder 等环加成反应，系统展示 ASM 如何解释 `endo rule`、反应物形变对势垒的影响，以及 fullerene、PAH、nanotube 等不同体系中的反应趋势。  
   对本课题的作用：它把 ASM 直接连接到周环反应语境，可为本项目在 `furan + maleic anhydride` 和后续周环体系中的机理解释提供更贴近问题本身的模板。

3. Arrieta, A.; Cossío, F. P.; Lecea, B. **Direct Evaluation of Secondary Orbital Interactions in the Diels-Alder Reaction between Cyclopentadiene and Maleic Anhydride.** *J. Org. Chem.* 2001, 66, 6178-6180.  
   DOI: https://doi.org/10.1021/jo0158478
   内容简介：该文以 `cyclopentadiene + maleic anhydride` 为代表体系，直接讨论 secondary orbital interactions, SOI 与 endo 选择性的关系，属于经典 `endo rule` 讨论中的代表性短文。  
   对本课题的作用：它为本计划中的辅助 sanity case 提供机理参照，也帮助判断后续是否需要把 SOI/轨道相互作用作为选择性分析的一部分。

### 4.2 主体系实验与机理文献

1. Dewar, M. J. S.; Pierini, A. B. **Mechanism of the Diels-Alder Reaction. Studies of the Addition of Maleic Anhydride to Furan and Methylfurans.** *J. Am. Chem. Soc.* 1984, 106, 203-208.  
   DOI: https://doi.org/10.1021/ja00313a041
   内容简介：这是一篇较早但非常经典的主体系机理研究，围绕 `maleic anhydride` 与 `furan / methylfurans` 的 Diels-Alder 反应讨论反应机理与取代效应，是该体系历史上重要的理论锚点。  
   对本课题的作用：它说明 `furan + maleic anhydride` 不是随意选择的例子，而是一个长期被反复研究的标准体系，可作为本项目标杆反应的历史和机理背景。

2. Rulíšek, L.; Šebek, P.; Havlas, Z.; Hrabal, R.; Čapek, P.; Svatoš, A. **An Experimental and Theoretical Study of Stereoselectivity of Furan-Maleic Anhydride and Furan-Maleimide Diels-Alder Reactions.** *J. Org. Chem.* 2005, 70, 6295-6302.  
   DOI: https://doi.org/10.1021/jo050759z
   内容简介：该文把实验速率常数、产物分布与高水平理论计算结合起来，说明 `furan + maleic anhydride` 中宏观上常见的 `exo` 优势并不只是简单的动力学问题，而与产物热稳定性和 retro-Diels-Alder 通道有关。  
   对本课题的作用：它直接告诉我们，本项目不能只比较单个 TS 势垒，还需要同时看 prereactive minima、`endo/exo` 势垒以及产物稳定性，这正是本计划设计完整工作流的原因。

3. Zhang, X.; Yang, Z.; Xu, C.; et al. **Insights into the Diels-Alder Reaction of Furan with Maleic Anhydride from Its Prereactive Intermediate.** *J. Phys. Chem. Lett.* 2023, 14, 604-608.  
   DOI: https://doi.org/10.1021/acs.jpclett.2c03560
   内容简介：该文通过傅里叶变换微波光谱在脉冲喷流中直接捕获并表征了 `furan + maleic anhydride` 的 prereactive intermediate，指出其稳定化与 `pi-pi*` 相互作用及有利于 `endo` 通道的次级相互作用有关。  
   对本课题的作用：这篇文献给“预反应复合物不是虚构概念，而是可实验观测对象”提供了最直接证据，因此非常适合作为本项目把 prereactive ensemble 作为研究对象的实验依据。

### 4.3 计算参考与方法学选择

1. Mezei, P. D.; Csonka, G. I.; Kállay, M. **Accurate Diels-Alder Reaction Energies from Efficient Density Functional Calculations.** *J. Chem. Theory Comput.* 2015, 11, 2879-2888.  
   DOI: https://doi.org/10.1021/acs.jctc.5b00223
   内容简介：该文以 CCSD(T)/CBS 为参考，对一批 Diels-Alder 反应能进行方法基准测试，比较了多类 DFT、色散修正和更高层级方法在反应能描述上的表现。  
   对本课题的作用：它为本项目选择 DFT 参考层提供基准思路，也提醒我们 reaction energy、noncovalent interaction 与方法误差之间的关系不能凭经验假设。

2. Loco, D.; Chataigner, I.; Piquemal, J.-P.; Spezia, R. **Efficient and Accurate Description of Diels-Alder Reactions Using Density Functional Theory.** *ChemPhysChem* 2022, 23, e202200349.  
   DOI: https://doi.org/10.1002/cphc.202200349
   内容简介：该文针对 6 个复杂度逐步提高的 Diels-Alder 反应测试了中低成本量化方案，指出带色散修正的 range-separated functionals 配合较小基组，也能以较低成本给出较可靠的势垒。  
   对本课题的作用：它支持本项目采用“关键点 DFT 校正而非全程高精度”的策略，也说明选择一个可负担但稳定的参考层，比盲目追求最贵方法更符合实际。

### 4.4 `xTB` 与路径探索相关文献

1. Grimme, S. **Exploration of Chemical Compound, Conformer, and Reaction Space with Meta-Dynamics Simulations Based on Tight-Binding Quantum Chemical Calculations.** *J. Chem. Theory Comput.* 2019, 15, 2847-2862.  
   DOI: https://doi.org/10.1021/acs.jctc.9b00143
   内容简介：这篇文章提出把 `GFN2-xTB` 与 RMSD-based meta-dynamics 结合，用于构象搜索、反应空间探索和反应路径初猜，强调其速度极快，但结果通常仍需更高层方法再精修。  
   对本课题的作用：它清楚界定了 `xTB` 路线的价值和边界，也正好衬托本项目的定位，即先用低成本方法探索，再用 DFT 与 `delta-PaiNN` 做局部高精度修正。

2. Zheng, T.; Wang, Z.; et al.; List, B. **Pericyclic Umpolung in a Catalytic Asymmetric Diels-Alder Reaction of Tropone with Enol Ethers.** *J. Am. Chem. Soc.* 2025, 147, 25489-25497.  
   DOI: https://doi.org/10.1021/jacs.5c05709
   内容简介：该文报道了 confined acid 催化下 tropone 与 enol ethers 的不对称 Diels-Alder 反应，展示了通过多重非共价相互作用和受限环境实现非常规 regioselectivity 的“pericyclic umpolung”。  
   对本课题的作用：它不是 v1 直接要做的体系，但它说明周环反应的选择性可以被预组织、非共价相互作用与构象控制显著改变，因此可作为本项目后续从中性基准体系扩展到更复杂选择性问题的远期参照。

以上文献中，理论综述用于机理解释，主体系实验文献用于定义和验证标杆对象，计算基准文献用于选择参考层，`xTB` 与现代周环案例文献用于界定方法定位和后续扩展方向。

---
## 5. 本项目的优势与当前边界

### 5.1 本项目可利用的优势

当前项目的核心优势不在于直接替代高精度电子结构，而在于三层分工：

1. **`DFTB3+D3` 基线**  
   适合做低成本构象筛选、扫描面、NEB 粗路径和短程动力学采样。

2. **`CP2K DFT` 关键点参考标签**  
   适合对 stationary points、scan/NEB 路径关键点、TS 邻域做高精度校正。

3. **`delta-PaiNN` 残差修正**  
   适合将 `DFTB3` 在反应路径局部的误差压低到更接近 DFT 的水平，从而避免对每个构型都做高精度计算。

### 5.2 相对 `xTB-only` 的优势

本项目相对 `xTB-only` 路线的价值在于：

- 不把构象集合与 barrier 结论直接建立在 `xTB` 上
- 保留比全程 DFT 更低的路径搜索和短程动力学成本
- 用 reaction-specific `delta-PaiNN` 显式修正 `DFTB3` 误差，而不是隐式信任低保真方法

### 5.3 当前项目的边界

当前仓库已有：

- `minimize`
- `NVE`
- `NVT`
- `anneal`
- 通用 `analysis`

当前仓库还没有：

- 约束优化 / 约束扫描
- NEB / string / growing-string
- TS 优化
- IRC 或下坡连接验证
- 反应专用构象集合生成与去重
- 反应坐标分析
- 反应路径专用 delta 数据流程

因此，v1 研究计划的核心不是直接跑一个现成脚本，而是先补齐这些反应工作流所需模块。

---

## 6. v1 技术路线

### 6.1 总体技术路线

v1 的技术路线为：

1. 用 benchmark registry 固定主体系与原子映射
2. 用 `DFTB3+D3` 生成并优化预反应构象集合
3. 对 `endo/exo` 通道分别做约束扫描与 NEB
4. 对候选最高点做 TS 优化与有限差分频率验证
5. 用 `CP2K DFT` 对关键点和路径局部做参考标签
6. 训练 reaction-specific `delta-PaiNN`
7. 用 `DFTB3+delta` 回放路径、stationary points 与短程 basin dynamics
8. 自动汇总生成 barrier/selectivity 报告

### 6.2 参考层默认选择

v1 默认参考层选择为：

- **`CP2K PBE0-D3(BJ)`**

当前环境中已经检测到 `cp2k.psmp`，因此 v1 不假设 `ORCA` 或 `Psi4` 可用，也不依赖这些程序。

### 6.3 溶剂效应策略

v1 默认采用：

- **气相主线 + 后验溶剂修正**

即：

- 主工作流全部在非 PBC 气相模型中完成
- 只对关键 stationary points 做后验溶剂修正、或与文献 solution-phase 趋势做对照
- 不在 v1 中引入显式溶剂动力学与自由能面

---

## 7. 需要新增的功能模块

### 7.1 benchmark registry

新增反应标杆注册表，固定：

- 体系名称
- 原子顺序与 forming bond 定义
- `endo/exo` 通道标签
- 预反应、产物、路径分析所需的几何指标

v1 默认至少内置两个 benchmark：

- `furan_maleic_anhydride`
- `cyclopentadiene_maleic_anhydride`

### 7.2 反应专用 simulation 模块

建议新增以下入口：

- `simulation/run_reaction_ensemble.py`
- `simulation/run_reaction_scan.py`
- `simulation/run_reaction_neb.py`
- `simulation/run_reaction_ts.py`
- `simulation/run_reaction_workflow.py`

这些模块的职责分别为：

- 生成与优化预反应构象集合
- 进行 1D/2D 约束扫描
- 自动从扫描谷生成 NEB 路径
- 对 TS 候选进行 dimer 优化和频率验证
- 管理完整反应工作流

### 7.3 反应专用 analysis 模块

建议新增：

- `analysis/reaction_coordinates.py`
- `analysis/reaction_barrier_report.py`

功能包括：

- 提取两根 forming bond 距离
- 提取 approach geometry 和异步性指标
- 输出 scan 热图、NEB 曲线、TS 摘要、误差表
- 自动生成 barrier/selectivity Markdown 或 PDF 报告

### 7.4 config 扩展

在 `config.py` 中新增一组反应专用配置项，例如：

- `REACTION_BENCHMARK`
- `REACTION_CHANNELS`
- `REACTION_ENSEMBLE_SETTINGS`
- `REACTION_SCAN_SETTINGS`
- `REACTION_NEB_SETTINGS`
- `REACTION_TS_SETTINGS`
- `REACTION_LABEL_SETTINGS`
- `REACTION_DELTA_SETTINGS`

原则上仍保持“单一配置入口”，不引入额外 YAML。

---

## 8. 具体实施步骤流程

### 阶段 A：标杆体系与基线结构

1. 生成 `furan + maleic anhydride` 的单体、预反应复合物模板、`endo/exo` 产品模板。
2. 生成约 `20-30` 个预反应 seed，离散枚举以下自由度：
   - `endo / exo`
   - 分子间相对平移距离
   - approach 旋转角
   - 两个分子平面的扭转关系
3. 用 `DFTB3+D3` 对所有 seed 优化并去重。
4. 保留最低能的 `6-10` 个 prereactive minima。
5. 用 `cyclopentadiene + maleic anhydride` 生成 `8-12` 个 seed，作为 sanity check。

### 阶段 B：路径搜索

1. 对主体系的 `endo` 与 `exo` 最低能 prereactive minima 分别做 2D constrained scan。
2. 扫描坐标定义为两根 forming bond 距离。
3. 采用“先粗后细”网格：
   - 粗网格：`0.15 Å`
   - 精网格：在低能谷附近加密到 `0.05 Å`
4. 从 scan 谷自动生成 `9-image CI-NEB`。
5. 取最高能图像作为 dimer 初猜。
6. dimer 收敛后做有限差分频率验证。
7. 沿虚频正负方向做微扰下坡，检查是否分别回到预反应盆地与产物盆地。

### 阶段 C：CP2K 参考标签

参考标签建议分三批生成：

1. **stationary points**  
   单体、prereactive minima、`endo/exo` TS、`endo/exo` 产物。

2. **path points**  
   scan 低能谷点与 NEB 图像，预计约 `120-180` 个构型。

3. **ensemble points**  
   300 K prereactive basin 的短程 restrained NVT 中等间隔抽帧，约 `40-60` 帧。

规则：

- 路径点默认只做 single-point energy + forces
- 关键 stationary points 需要在 CP2K 层重新优化
- v1 不要求对每一个路径点都做高精度重优化

### 阶段 D：reaction-specific delta-PaiNN

1. 训练一个仅针对该体系的 `H/C/O` 小型 delta 模型。
2. 训练集组成建议为：
   - `40%` prereactive basin
   - `40%` path / TS 邻域
   - `20%` 产品 basin
3. 训练目标为：
   - `CP2K - DFTB3+D3` 的能量残差
   - `CP2K - DFTB3+D3` 的力残差
4. 首轮训练后回放以下对象：
   - prereactive minima 排序
   - 2D scan
   - NEB
   - TS 邻域
   - 短程 basin NVT
5. 若 barrier 排序或通道排序仍有误，再做第二轮主动补点。

### 阶段 E：动力学与构象控制分析

v1 不以直接跨越势垒为目标，只围绕两个 basin 做短程动力学分析：

1. **prereactive basin**  
   - `300 K NVT`，`5 ps`
   - 时间步 `0.25 fs`
   - 必要时加入 `450 -> 250 K` 的短程 anneal，再回到 `300 K`

2. **product basin**  
   - `endo` 与 `exo` 产物各做 `300 K NVT`，约 `3 ps`
   - 观察几何稳定性和短程振动行为

3. 输出 barrier/selectivity report：
   - prereactive cluster 权重
   - `endo/exo` barrier
   - 产物相对稳定性
   - 异步性指标
   - `DFTB`、`delta`、`CP2K` 三层结果对比

---

## 9. 预期产出

v1 预期至少产出以下结果：

1. 一个可复用的中性 Diels-Alder 反应 benchmark 工作流
2. 主体系的 prereactive minima、scan、NEB、TS、products 数据集
3. 一个反应专用 `delta-PaiNN` 模型
4. 一份 barrier/selectivity 自动汇总报告
5. 一组后续可扩展到其他周环反应的模块化脚本与配置模板

---

## 10. 测试与验收标准

### 10.1 单元测试

需要新增单元测试以验证：

- benchmark registry 的原子映射和 forming bond 定义一致
- ensemble generator 能产生 `endo/exo` 两组种子并支持去重
- constrained scan 的输入/输出格式稳定
- NEB builder 能从 scan 谷自动生成路径图像
- TS validator 能识别无虚频、多虚频和合格 TS

### 10.2 集成测试

建议增加两类集成测试：

1. mocked calculator 下的完整 workflow dry run
2. 真实 DFTB 下的轻量 smoke test，只跑主体系单通道粗扫描与小规模 NEB

### 10.3 科学验收标准

1. 主体系必须得到稳定的 prereactive minima，且可区分 `endo/exo` 两类入口。
2. `endo/exo` 两条路径都应得到单虚频 TS，并可下坡连到目标 basin。
3. `DFTB3+delta` 相对 `DFTB3` 在 path/stationary points 上的误差应显著下降。
4. `DFTB3+delta` 至少要恢复与 `CP2K` 一致的 `endo/exo` barrier 排序。
5. `cyclopentadiene + maleic anhydride` sanity case 应恢复文献预期的 `endo` 优势。

---

## 11. v1 明确不做的内容

v1 不将以下内容纳入核心交付：

- 显式溶剂自由能面
- 无偏 reactive MD 速率统计
- 催化不对称 Diels-Alder
- 通用周环反应大平台
- NQE 主导问题

这些内容可作为 phase 2 以后再扩展。

---

## 12. 后续扩展方向

v1 完成后，优先扩展顺序建议为：

1. 分子内 Diels-Alder
2. Cope 重排 / electrocyclization
3. `xTB` 或 `CREST` 作为更大构象空间的 seed 生成器
4. 显式溶剂与更完整的自由能面
5. 催化体系与不对称选择性

其中，若要进一步加强“多构象控制”的研究故事，最优先的是 **分子内 Diels-Alder**，而不是直接跳到催化不对称体系。

---

## 13. 当前默认假设

本计划基于以下默认假设整理：

- v1 主体系为 `furan + maleic anhydride`
- `cyclopentadiene + maleic anhydride` 只作为辅助 sanity case
- 主工作流采用非 PBC 气相模型
- 高精度参考层采用本机可用的 `CP2K PBE0-D3(BJ)`
- 不将无偏 reactive MD 作为主要证据
- 只训练反应专用而非通用的 `delta-PaiNN`

如后续需要改变体系选择、参考层级、是否引入显式溶剂或是否扩展到通用平台，可在此计划基础上继续修订。
