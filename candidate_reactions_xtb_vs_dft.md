# xTB 已经常用于探索、但全程 DFT 仍然昂贵的反应类型

> 写作目标：基于外部文献，整理几类“`xTB` 常被拿来做初筛/路径探索，但若用 `DFT` 全程做长时间采样、网络探索或大规模构象搜索会明显过贵”的反应，并结合当前项目的能力边界给出可行性判断。
>
> 额外边界：本说明**有意排除**强依赖核量子效应的质子转移、PCET、水解离等问题。

---

## 0. 先说结论

有，而且不少。最典型的不是“单一步、单路径、单过渡态”的小分子反应，而是下面这些会迅速把 `DFT` 成本推高的场景：

1. **重复基本步的聚合 / 寡聚化反应**  
   典型如烯烃聚合、金属催化链增长、终止/转移并存的网络。
2. **复杂有机金属催化循环中的插入 / 消除 / 迁移步骤**  
   典型难点是过渡态多、构象多、金属配位模式多。
3. **周环反应与多构象控制的环化 / 重排**  
   典型如 Diels-Alder 及其催化变体；难点常常不是单个 TS，而是**需要先找到对的构象簇**。
4. **多分子缩合与反应网络探索**  
   典型如 `HCHO + NH3`、胺-甲醛网络、以及更一般的 nanoreactor 问题。

这几类反应里，`xTB` 的角色通常是：

- 生成大量候选构型
- 跑 metadynamics / nanoreactor / 初始 TS 猜测
- 在低成本层面筛掉明显不合理的路径

而 `DFT` 的角色通常是：

- 复核关键构象排序
- 精修 TS / IRC
- 给关键路径做最终能垒和选择性判断

`GFN2-xTB` 的原始设计目标也更接近这个定位：它主要面向**大体系的快速结构、非共价相互作用和构象空间探索**，不是为高精度动力学结论单独设计的。[Bannwarth et al., 2019](https://doi.org/10.1021/acs.jctc.8b01176)  
最近一个 TS-refinement 工作里，`xTB CI-NEB` 的反应势垒中位绝对误差仍有 `2.673 kcal/mol`；这是把它当作“起点”很合理、当作“终局答案”就偏冒险的直接证据。[Darouich et al., 2026](https://doi.org/10.1021/acs.jcim.5c02902)

---

## 1. 方法学总判断：为什么这些反应会出现“xTB 能做、DFT 太贵”

### 1.1 `xTB` 为什么常被用来开路

- `GFN2-xTB` 面向约 `10^3` 原子量级体系的快速结构和非共价相互作用计算，并带解析梯度，适合大规模采样与长轨迹初筛。[Bannwarth et al., 2019](https://doi.org/10.1021/acs.jctc.8b01176)
- Grimme 在 2019 年直接把 `GFN2-xTB + metadynamics` 用于三类任务：构象搜索、虚拟 nanoreactor 反应空间探索、以及反应路径猜测。[Grimme, 2019](https://doi.org/10.1021/acs.jctc.9b00143)
- 2023 年的自动反应网络工作继续沿用这一路线：先用 `GFN2-xTB` 在 nanoreactor 中生成反应事件，再把候选事件送去 `DFT` 做 TS 搜索和路径确认。[Zhang et al., 2023](https://doi.org/10.1021/acs.jctc.3c00752)

### 1.2 为什么又不能直接停在 `xTB`

- 对 TS 和势垒，`xTB` 仍然常常只够“半定量”甚至只够“找路”。  
  在 organometallic benchmark 上，`GFN2-xTB` 势垒平均误差约 `8.2 kcal/mol`，虽然比 PM6/PM7 好，但仍不足以直接做定量动力学结论。[Dohm et al., 2020](https://doi.org/10.1021/acs.jctc.9b01266)
- 对强选择性问题，错误可能来自**构象集合本身**而不只是单点能。  
  2025 年一个催化 Diels-Alder 工作里，作者明确指出：常规 `GFN2-xTB` 给出了**定性错误**的催化剂构象簇，导致重要 TS 构象在起始阶段就被漏掉，不经重参数化无法复现实验选择性。[Zheng et al., 2025](https://doi.org/10.1021/jacs.5c05709)

### 1.3 对当前项目的总边界

按当前仓库配置，项目更像：

- `DFTB3/3ob-3-1 + D3` 基线
- 可选 `PaiNN delta` 修正
- 已有 `minimize / NVE / NVT / anneal`
- 但**没有**现成 `NEB`、umbrella、metadynamics、nanoreactor、自动反应网络探索

因此，下文里的“可行性”不是在问“理论上能不能算”，而是在问：

1. 当前元素覆盖是否够
2. 是否会落入你已经排除的 NQE 主导问题
3. 当前工作流能否在不大改代码的前提下得到有意义结果

---

## 2. 反应类型一：烯烃聚合 / 寡聚化

### 2.1 为什么这类反应典型地会用 `xTB`

聚合最麻烦的地方不只是一个 TS，而是：

- 单体不断变长导致体系尺寸增长
- 每次链增长都要重新搜索插入路径
- 还会并存终止、链转移、副反应和对离子效应

这正是“`xTB` 先扫网络、`DFT` 再精修关键步”的标准场景。

### 2.2 代表性实验文献

1. **Yang, Stern, Marks, JACS 1994**  
   `10.1021/ja00101a022`  
   这篇工作系统研究了阳离子 zirconocene olefin polymerization catalysts，是 metallocene 烯烃聚合的经典实验基础之一。  
   链接：https://doi.org/10.1021/ja00101a022

2. **Wu, Dorresteijn, Weckhuysen, ACS Catalysis 2024**  
   `10.1021/acscatal.4c01061`  
   这篇实验工作讨论了 MOF 负载 zirconocene 乙烯聚合，说明这类聚合问题今天仍然有活跃实验背景。  
   链接：https://doi.org/10.1021/acscatal.4c01061

### 2.3 代表性计算文献

1. **Ghorai et al., ChemRxiv 2025, preprint**  
   `10.26434/chemrxiv-2025-5vj39`  
   用 `[ZrCp2CH3]+` 催化乙烯聚合作为模型，先用廉价半经验方法探索，再用 `ΔNNP` 学习 `DFT - semiempirical` 的差值，覆盖 initiation / propagation / termination。  
   这篇的价值不是“最终精度已经盖棺”，而是非常直接地说明：**全程 DFT 反应网络探索太贵，所以必须先用低成本方法开路。**  
   链接：https://doi.org/10.26434/chemrxiv-2025-5vj39

2. **Grimme, JCTC 2019**  
   `10.1021/acs.jctc.9b00143`  
   反应空间 metadynamics 总方法论文，直接把聚合/寡聚化类问题放进 `GFN2-xTB` 的适用场景。  
   链接：https://doi.org/10.1021/acs.jctc.9b00143

### 2.4 对当前项目的可行性

**结论：当前项目下基本不可行。**

原因：

- 主流实验体系大多依赖 `Zr / Ti / Al / B` 等元素；这超出当前项目现成 `DFTB3/3ob-3-1` 覆盖与当前代码的已验证范围。
- 即使忽略元素问题，这类问题也天然需要：
  - 自动路径探索
  - 多步反应网络管理
  - 至少半自动 TS/MEP 工具
- 当前项目更偏“给定体系做 MD/退火”，而不是“自动发现不断增长的聚合网络”。

**本项目建议评级：`不推荐`。**

---

## 3. 反应类型二：复杂有机金属催化基本步

这里指的是一类比“完整聚合”稍小、但仍然很典型的对象：

- 氧化加成
- 迁移插入
- β-H 消除
- 还原消除
- 配位体解离/重排

### 3.1 为什么这类反应会卡在 `DFT`

难点通常不是单个化学式，而是：

- 金属中心配位模式多
- 自旋/配位数/构象竞争多
- 过渡态定位强依赖初始猜测

所以文献里经常把 `xTB` 用作 TS 猜测器、路径扫描器或大规模预筛层。

### 3.2 代表性实验文献

1. **Duckett, Newell, Eisenberg, JACS 1994**  
   `10.1021/ja00102a023`  
   在 Wilkinson 催化氢化中直接观察到新的中间体，是 organometallic catalytic cycle 里“中间体丰富、机理复杂”的经典实验例子。  
   链接：https://doi.org/10.1021/ja00102a023

2. **Sarkar et al., J. Mol. Catal. 1983**  
   `10.1016/0304-5102(83)80092-3`  
   对 `RhCl(PPh3)3` 催化烯丙醇氢化做了动力学研究，并给出活化能与底物抑制等实验机理信息。  
   链接：https://doi.org/10.1016/0304-5102(83)80092-3

### 3.3 代表性计算文献

1. **Koga et al., JACS 1987**  
   `10.1021/ja00245a044`  
   这篇是经典的“整个 Wilkinson 氢化循环势能剖面”计算工作，能说明：哪怕只是一套看似熟悉的有机金属循环，全流程量化也并不便宜。  
   链接：https://doi.org/10.1021/ja00245a044

2. **Dohm et al., JCTC 2020**  
   `10.1021/acs.jctc.9b01266`  
   用 `GFNn-xTB + mGSM` 做 organometallic TS 半自动定位，在 29 个反应上展示了高成功率，但也明确给出 `GFN2-xTB` 势垒平均误差约 `8.2 kcal/mol`。  
   这篇非常适合作为“为什么 `xTB` 适合找路、不适合直接做最终动力学”的核心参考。  
   链接：https://doi.org/10.1021/acs.jctc.9b01266

### 3.4 对当前项目的可行性

**结论：当前项目下几乎不可行。**

原因：

- 这类机理通常依赖 `Rh / Pd / Ni / Ir / Zr / Ti` 等过渡金属；不在当前项目的现成元素能力内。
- 当前项目也没有 TS 搜索和 IRC/MEP 基础设施。
- 即便强行替换成某些 `Zn` 体系，工作流仍然缺少 organometallic reaction exploration 所需工具链。

**本项目建议评级：`强烈不推荐`。**

---

## 4. 反应类型三：周环反应与多构象控制的环化 / 重排

这一类比 organometallic 更接近当前项目潜在可做的方向，因为很多体系只含：

- `C, H, N, O`
- 有时再加 `S, P, halogens`

并且关键成键/断键通常由**重原子重排**主导，不像质子转移那样一上来就踩进 NQE 主区。

### 4.1 代表性实验文献

1. **Corey, Shibata, Lee, JACS 2002**  
   `10.1021/ja025848x`  
   经典高对映选择性 Diels-Alder 实验工作，展示了这类反应在实验上对立体和构象高度敏感。  
   链接：https://doi.org/10.1021/ja025848x

2. **Zheng et al., JACS 2025**  
   `10.1021/jacs.5c05709`  
   实现了 tropone 与 enol ethers 的 catalytic asymmetric Umpolung Diels-Alder，并给出详细实验与计算机理。  
   链接：https://doi.org/10.1021/jacs.5c05709

### 4.2 代表性计算文献

1. **Grimme, JCTC 2019**  
   `10.1021/acs.jctc.9b00143`  
   `GFN2-xTB + MTD` 可用于反应路径猜测，周环反应正属于这类“需要先把路径和构象大致摸出来”的对象。  
   链接：https://doi.org/10.1021/acs.jctc.9b00143

2. **Zheng et al., JACS 2025**  
   `10.1021/jacs.5c05709`  
   这篇的计算部分尤其重要：作者明确指出，常规 `GFN2-xTB` 对该 `P/S` 富集催化体系给出了**定性错误**的构象集合，漏掉了关键 TS 构象，导致连对映选择性的符号都可能错。最后他们不得不对 `GFN2-xTB` 的相关参数做重参数化，并在大约 `900` 个 TS 构象上对接 DFT。  
   这非常直接地说明了一个事实：**周环反应很多时候不是“xTB 不能跑”，而是“xTB 生成的构象簇未必可靠到足以直接给选择性结论”。**

### 4.3 对当前项目的可行性

**结论：这是四类里最接近当前项目可做的方向，但仍需要补工具。**

优点：

- 元素上更容易落在当前项目支持范围内。
- 若挑选**中性、无显著质子转移**的 Diels-Alder / electrocyclization / Cope 类模型，与你划定的边界基本兼容。

限制：

- 多数周环反应势垒仍不低，通常不适合靠几皮秒无偏 `NVT` 直接观察。
- 真正关键的是：
  - 构象采样
  - TS 搜索
  - 约束扫描 / MEP
- 当前项目没有现成 `NEB`、umbrella、metadynamics、自动 TS 搜索。

**本项目建议评级：`中等偏低，但最值得保留`。**

如果后续要扩展本项目，周环反应是我最推荐保留的“非 NQE 主导”方向之一。

---

## 5. 反应类型四：多分子缩合与反应网络探索

这里最典型的是：

- `HCHO + NH3`
- 胺 + 甲醛
- 更一般的多分子缩合 / 聚合前体网络

这类问题的核心难点不是单个势垒，而是：

- 多分子碰撞与配比变化
- 中间体多
- 水/溶剂辅助路径多
- 网络分支多

### 5.1 代表性实验文献

1. **Ogata, Kawasaki, BCSJ 1964**  
   `10.1246/bcsj.37.514`  
   研究了甲醛与氨生成 hexamethylenetetramine 的动力学，给出反应级数与 pH 依赖，并提出逐步形成中间体的机理。  
   链接：https://doi.org/10.1246/bcsj.37.514

2. **Jones et al., Organic Letters 2014**  
   `10.1021/ol502840k`  
   对胺与甲醛形成 poly(hexahydrotriazine) / hemiaminal 网络做了实验和计算联合研究，指出实际更偏向**水促进的逐步加成**机理。  
   链接：https://doi.org/10.1021/ol502840k

### 5.2 代表性计算文献

1. **Zhang, Xu, Lan, JCTC 2023**  
   `10.1021/acs.jctc.3c00752`  
   用 `GFN2-xTB` nanoreactor 生成 `HCHO + NH3` 以及多分子 `HCN + H2O` 反应事件，再对事件做 DFT 层面的 TS 搜索并构建完整网络。  
   这篇几乎就是“为什么这类体系适合 `xTB` 初筛、但不能全靠 `xTB` 收尾”的教科书式案例。  
   链接：https://doi.org/10.1021/acs.jctc.3c00752

2. **Grimme, JCTC 2019**  
   `10.1021/acs.jctc.9b00143`  
   给出 `GFN2-xTB` 在虚拟 nanoreactor 里的通用出发点。  
   链接：https://doi.org/10.1021/acs.jctc.9b00143

### 5.3 对当前项目的可行性

**结论：元素上可行，但按你给的边界，整体不推荐作为近期主线。**

优点：

- `C/H/N/O` 完全在当前项目元素舒适区。
- 体系本身确实是“xTB 常做、DFT 全程太贵”的典型。

问题：

- 多数关键步都包含显著的**质子转移 / 质子中继 / 水辅助加成**。
- 你已经明确不想把 NQE 重要的问题放进本项目主线。
- 即使暂时忽略 NQE，当前项目也没有 nanoreactor / metadynamics / 自动网络构建能力。

因此，这类体系在方法学上很典型，但在你当前的项目边界下，更适合作为**远期方法学扩展对象**，而不是当前直接上手的首选。

**本项目建议评级：`低`。**

---

## 6. 按本项目现实条件重新排序

### 6.1 若目标是“先挑一个将来可落地的非 NQE 主导方向”

推荐顺序：

1. **周环反应 / 金属自由 cycloaddition**
2. **小型中性重原子重排反应**
3. **多分子缩合网络**
4. **有机金属催化 / 聚合**

### 6.2 若目标是“严格不改当前工具栈，近期就要算”

推荐顺序会更保守：

1. **周环反应中的静态构象-路径 benchmark**
2. **少数约束扫描可描述的中性重原子成键/断键模型**
3. 其余类别都不建议直接开题

---

## 7. 最后的实用判断

如果你的真实问题是：

> “有没有那种文献里已经有人拿 `xTB` 做过探索，但如果全程换成 `DFT` 会贵得不现实，因此很适合 `DFTB/ML-delta` 这一路线去接手的反应？”

答案是：**有，而且上面四类都属于这一范畴。**

但如果再加上你当前的项目边界：

- 不想碰 NQE 主导问题
- 当前仓库没有反应网络探索 / TS 搜索 / 偏置采样
- 当前元素能力更偏主族轻元素

那么最值得保留的只有一类：

> **金属自由、主族元素组成、重原子主导的周环反应 / 环化反应。**

它们比聚合和 organometallic 体系更贴近当前元素能力，又比多分子缩合网络更少受质子转移支配。

---

## 参考文献

### 方法与 `xTB` 角色

1. Bannwarth, C.; Ehlert, S.; Grimme, S. **GFN2-xTB-An Accurate and Broadly Parametrized Self-Consistent Tight-Binding Quantum Chemical Method with Multipole Electrostatics and Density-Dependent Dispersion Contributions.** *J. Chem. Theory Comput.* 2019, 15, 1652-1671.  
   https://doi.org/10.1021/acs.jctc.8b01176
2. Grimme, S. **Exploration of Chemical Compound, Conformer, and Reaction Space with Meta-Dynamics Simulations Based on Tight-Binding Quantum Chemical Calculations.** *J. Chem. Theory Comput.* 2019, 15, 2847-2862.  
   https://doi.org/10.1021/acs.jctc.9b00143
3. Darouich, S.; Tong, V.; Bien, T.; Kästner, J.; Niepert, M. **Adaptive Transition-State Refinement with Learned Equilibrium Flows.** *J. Chem. Inf. Model.* 2026.  
   https://doi.org/10.1021/acs.jcim.5c02902

### 烯烃聚合 / 寡聚化

4. Yang, X.; Stern, C. L.; Marks, T. J. **Cationic Zirconocene Olefin Polymerization Catalysts Based on the Organo-Lewis Acid Tris(pentafluorophenyl)borane.** *J. Am. Chem. Soc.* 1994, 116, 10015-10031.  
   https://doi.org/10.1021/ja00101a022
5. Wu, Y.; Dorresteijn, J. M.; Weckhuysen, B. M. **Ethylene Polymerization over Metal-Organic Framework-Supported Zirconocene Complexes.** *ACS Catal.* 2024, 14, 9093-9103.  
   https://doi.org/10.1021/acscatal.4c01061
6. Ghorai, S.; Staub, R.; Harabuchi, Y.; Nakano, T.; Varnek, A.; Maeda, S. **Towards Reaction Vessel Mimicry: Machine Learning Assisted Automated Exploration of Alkene and Alkyne Polymerization.** *ChemRxiv* 2025, preprint.  
   https://doi.org/10.26434/chemrxiv-2025-5vj39

### 有机金属催化基本步

7. Duckett, S. B.; Newell, C. L.; Eisenberg, R. **Observation of New Intermediates in Hydrogenation Catalyzed by Wilkinson's Catalyst, RhCl(PPh3)3, Using Parahydrogen-Induced Polarization.** *J. Am. Chem. Soc.* 1994, 116, 10548-10556.  
   https://doi.org/10.1021/ja00102a023
8. Sarkar, S.; et al. **Homogeneous Catalytic Hydrogenation of Allyl Alcohol Using RhCl(PPh3)3 Catalyst: a Kinetic Study.** *J. Mol. Catal.* 1983, 22, 103-116.  
   https://doi.org/10.1016/0304-5102(83)80092-3
9. Koga, N.; Daniel, C.; Han, J.; Fu, X. Y.; Morokuma, K. **Potential Profile of a Full Catalytic Cycle of Olefin Hydrogenation by the Wilkinson Catalyst.** *J. Am. Chem. Soc.* 1987, 109.  
   https://doi.org/10.1021/ja00245a044
10. Dohm, S.; Bursch, M.; Hansen, A.; Grimme, S. **Semiautomated Transition State Localization for Organometallic Complexes with Semiempirical Quantum Chemical Methods.** *J. Chem. Theory Comput.* 2020, 16, 2002-2012.  
   https://doi.org/10.1021/acs.jctc.9b01266

### 周环反应 / 环化

11. Corey, E. J.; Shibata, T.; Lee, T. W. **Asymmetric Diels-Alder Reactions Catalyzed by a Triflic Acid Activated Chiral Oxazaborolidine.** *J. Am. Chem. Soc.* 2002, 124, 3808-3809.  
   https://doi.org/10.1021/ja025848x
12. Zheng, T.; Wang, Z.; et al.; List, B. **Pericyclic Umpolung in a Catalytic Asymmetric Diels-Alder Reaction of Tropone with Enol Ethers.** *J. Am. Chem. Soc.* 2025, 147, 25489-25497.  
   https://doi.org/10.1021/jacs.5c05709

### 多分子缩合 / 反应网络

13. Ogata, Y.; Kawasaki, A. **The Kinetics of the Reaction of Formaldehyde with Ammonia.** *Bull. Chem. Soc. Jpn.* 1964, 37, 514-519.  
   https://doi.org/10.1246/bcsj.37.514
14. Jones, G. O.; García, J. M.; Horn, H. W.; Hedrick, J. L. **Computational and Experimental Studies on the Mechanism of Formation of Poly(hexahydrotriazine)s and Poly(hemiaminal)s from the Reactions of Amines with Formaldehyde.** *Org. Lett.* 2014, 16, 5502-5505.  
   https://doi.org/10.1021/ol502840k
15. Zhang, Y.; Xu, C.; Lan, Z. **Automated Exploration of Reaction Networks and Mechanisms Based on Metadynamics Nanoreactor Simulations.** *J. Chem. Theory Comput.* 2023, 19, 8718-8731.  
   https://doi.org/10.1021/acs.jctc.3c00752
