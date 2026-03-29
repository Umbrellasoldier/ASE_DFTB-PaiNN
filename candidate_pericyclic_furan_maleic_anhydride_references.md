# `furan + maleic anhydride` 主体系文献分层整理

> 目的：把当前主体系 `furan + maleic anhydride` 的关键文献，按“DFT/量子化学研究”“高于 DFT 的参考”“实验+计算结合”分别整理，方便后续写计划书、方法学 benchmark 和结果讨论。
>
> 结论先行：这个反应**已经有较充分的量子化学研究**，并且不仅限于 DFT，还包括 **CCSD(T)** 级别参考和**实验直接观测预反应中间体**的工作。因此它适合作为本项目的标杆体系，不是因为“没人做过”，而是因为“已经有可靠参照，可以拿来检验本项目路线”。

---

## 1. 最推荐优先使用的文献

如果只保留 3 篇最关键的主参考，建议优先保留下面这 3 篇：

1. **Rulíšek et al., 2005, J. Org. Chem.**  
   DOI: https://doi.org/10.1021/jo050759z  
   定位：**高层量子化学 + 实验结合的核心参考**。  
   作用：说明 `furan + maleic anhydride` 的 `endo/exo` 问题不能只看单个过渡态，还要同时看产物热稳定性和回逆反应。

2. **Yadav et al., 2021, J. Phys. Org. Chem.**  
   DOI: https://doi.org/10.1002/poc.4131  
   定位：**现代量子化学机理研究**。  
   作用：说明该体系的表观选择性会受到溶剂和温度影响，气相和溶液相的结论不能简单混用。

3. **Zhang et al., 2023, J. Phys. Chem. Lett.**  
   DOI: https://doi.org/10.1021/acs.jpclett.2c03560  
   定位：**实验 + 量子化学分析的直接证据**。  
   作用：证明预反应中间体是真实可观测对象，因此本项目把 prereactive ensemble 作为研究对象是有实验支撑的。

---

## 2. DFT / 量子化学研究

### 2.1 Yadav et al., 2021

**文献信息**  
Veejendra K. Yadav, Dasari L. V. K. Prasad, Arpita Yadav, Kedar Yadav.  
**On the solvent- and temperature-driven stereoselectivity of the Diels-Alder cycloaddition reactions of furan with maleic anhydride and maleimide.**  
*Journal of Physical Organic Chemistry* **34** (2021).  
DOI: https://doi.org/10.1002/poc.4131

**主要内容**  
这篇文章用量子化学计算讨论 `furan + maleic anhydride` 与 `furan + maleimide` 的 `endo/exo` 选择性如何随着溶剂和温度变化。摘要明确指出：

- 在气相中，`furan + maleic anhydride` 动力学上更偏向 `endo`。
- 加入溶剂效应后，偏好可能转向 `exo`。
- 产物可逆回到反应物的速度差异，也会改变最终观察到的宏观选择性。

**对本项目的作用**  
这篇文献最适合用于支撑下面这件事：

- 本项目第一阶段采用“气相主线 + 后验溶剂修正”是合理的，但不能把气相势垒直接当成溶液实验结果。

也就是说，这篇文章提醒我们：

- 气相 benchmark 很有必要。
- 但最终解释实验时，必须谨慎看待溶剂和温度效应。

### 2.2 Calvo-Losada & Suárez, 2000

**文献信息**  
Saturnino Calvo-Losada, Dimas Suárez.  
**Stereochemistry of the Furan-Maleic Anhydride Cycloaddition: A Theoretical Study.**  
*Journal of the American Chemical Society* **122** (2000) 390-391.  
DOI: https://doi.org/10.1021/ja9913028

**主要内容**  
这是一篇专门围绕 `furan-maleic anhydride cycloaddition` 立体化学进行讨论的早期理论研究。它的重要性在于：

- 研究对象就是本项目主体系本身。
- 说明这个体系很早就已经被拿来做理论机理分析。

**分类说明**  
这篇文章可以作为**早期理论锚点**使用，但不建议把它当作本项目最主要的“现代 DFT benchmark”文献。原因是：

- 公开页面没有直接给出摘要。  
- 从 ACS 页面可直接看到 supporting information 中包含 `HF/6-31G*` 数据。  
- 因此我们可以确认它是“理论研究”，但如果要严格区分“现代 DFT benchmark”与“早期理论工作”，它更适合作为后者。

上面这条判断中，“更适合作为早期理论锚点”属于**基于网页可见信息的推断**。

**对本项目的作用**  
- 适合放在“该体系已有长期理论研究历史”的位置。  
- 适合说明本项目的选择并非偶然。  
- 不建议把它单独作为高精度参考层选择的主要依据。

---

## 3. 高于 DFT 的关键参考

### 3.1 Rulíšek et al., 2005

**文献信息**  
Lubomír Rulíšek, Pavel Šebek, Zdeněk Havlas, Richard Hrabal, Pavel Čapek, Aleš Svatoš.  
**An Experimental and Theoretical Study of Stereoselectivity of Furan-Maleic Anhydride and Furan-Maleimide Diels-Alder Reactions.**  
*Journal of Organic Chemistry* **70** (2005) 6295-6302.  
DOI: https://doi.org/10.1021/jo050759z

**主要内容**  
这篇文章同时给出实验速率常数和理论分析。PubMed 摘要明确写到：

- 该体系的能量学比较使用了 **CCSD(T)** 水平。
- `furan + maleic anhydride` 并不是典型的“最终一定以 `endo` 为主”的 Diels-Alder 反应。
- 虽然初始形成时可能仍有轻微 `endo` 动力学优势，但由于加成产物热稳定性低、回逆反应较快，最后宏观上更稳定的 `exo` 产物可能占优。

**对本项目的作用**  
这是本项目最重要的参考之一，因为它直接告诉我们：

1. 不能只比较单个过渡态。  
2. 需要同时比较：
   - 预反应入口
   - `endo/exo` 势垒
   - 产物稳定性
   - 回逆通道可能性
3. 该体系已经有高于 DFT 的量子化学参照，可以作为本项目 benchmark 的外部锚点。

**使用建议**  
如果后续论文或计划书里只能重点引用一篇“该体系高层量子化学参考”，优先选这篇。

---

## 4. 实验 + 计算结合文献

### 4.1 Rulíšek et al., 2005

虽然上面已经把它放在“高于 DFT 的参考”里，但它同样也是一篇重要的“实验 + 计算结合”文章。

**实验层面给出的信息**  
- 直接测量了速率常数。  
- 可以把理论势垒讨论和实验观察联系起来。

**对本项目的作用**  
- 可以支撑“本项目做的不只是理论路径图，而是有实验锚点的 benchmark”。

### 4.2 Zhang et al., 2023

**文献信息**  
Xinyue Zhang, Xiao Tian, Jiayi Li, Meng Li, Tianyue Gao, Siyu Zou, Junhua Chen, Xuefang Xu, Qian Gou, Jens-Uwe Grabow.  
**Insights into the Diels-Alder Reaction of Furan with Maleic Anhydride from Its Prereactive Intermediate.**  
*Journal of Physical Chemistry Letters* **14** (2023) 604-608.  
DOI: https://doi.org/10.1021/acs.jpclett.2c03560

**主要内容**  
这篇文章通过脉冲喷流中的傅里叶变换微波光谱，首次直接捕获并表征了 `furan-maleic anhydride cycloaddition` 的 prereactive intermediate。摘要明确指出：

- 观测到的预反应中间体由 `pi-pi*` 相互作用稳定。  
- 该中间体连向 `endo` 通道。  
- `C=C` 与 `C=O` 之间的次级相互作用会进一步稳定观测到的异构体。

**对本项目的作用**  
这是本项目“研究 prereactive ensemble”最直接的实验依据，因为它说明：

- 预反应复合物不是纯理论假设。  
- 预反应结构本身就可能携带决定立体选择性的重要信息。  
- 因此，本项目把“预反应复合物构象集合”列为核心研究对象是合理的。

---

## 5. 这些文献在本项目里分别放到哪里最合适

### 5.1 写计划书 / 开题时

优先放：

- Rulíšek 2005  
- Zhang 2023  
- Yadav 2021

原因：

- 这三篇组合起来，已经能覆盖：
  - 高层理论参考
  - 实验锚点
  - 溶剂/温度影响

### 5.2 写方法学 benchmark 部分时

优先放：

- Rulíšek 2005  
- Yadav 2021

原因：

- 前者适合说明“该体系不能只看单个 TS，且已有高层参考”。  
- 后者适合说明“气相和溶液相解释需要区分”。

### 5.3 写结果讨论部分时

优先放：

- Zhang 2023  
- Rulíšek 2005

原因：

- Zhang 2023 适合支撑 prereactive complex 的讨论。  
- Rulíšek 2005 适合支撑 `endo/exo` 势垒与产物稳定性的综合解释。

### 5.4 写“该体系已有研究基础”时

优先放：

- Calvo-Losada & Suárez 2000

原因：

- 它适合作为历史上的理论研究锚点，说明这个体系长期以来就被用来讨论立体化学和机理。

---

## 6. 面向本项目的最简结论

如果从本项目的角度，只保留最重要的判断，可以概括为下面几句：

1. `furan + maleic anhydride` 不是一个“没人研究过”的体系，相反，它已经有充足的理论和实验基础。  
2. 这个体系已经有 **DFT/量子化学研究**，也有 **CCSD(T)** 级别参考，因此适合作为 benchmark。  
3. `Rulíšek 2005` 是最关键的一篇，因为它同时连接了实验、理论和高层能量学。  
4. `Zhang 2023` 的价值在于直接证明 prereactive intermediate 可以被实验捕获，这对本项目研究 prereactive ensemble 非常关键。  
5. `Yadav 2021` 说明溶剂和温度会影响表观选择性，因此本项目的“气相主线 + 后验修正”路线是合理但需要谨慎解释的。  
6. `Calvo-Losada 2000` 更适合作为早期理论背景，而不是现代 benchmark 的主文献。

---

## 7. 参考链接

1. Calvo-Losada, S.; Suárez, D. *Stereochemistry of the Furan-Maleic Anhydride Cycloaddition: A Theoretical Study.* J. Am. Chem. Soc. 2000, 122, 390-391.  
   DOI: https://doi.org/10.1021/ja9913028

2. Rulíšek, L.; Šebek, P.; Havlas, Z.; Hrabal, R.; Čapek, P.; Svatoš, A. *An Experimental and Theoretical Study of Stereoselectivity of Furan-Maleic Anhydride and Furan-Maleimide Diels-Alder Reactions.* J. Org. Chem. 2005, 70, 6295-6302.  
   DOI: https://doi.org/10.1021/jo050759z

3. Yadav, V. K.; Prasad, D. L. V. K.; Yadav, A.; Yadav, K. *On the solvent- and temperature-driven stereoselectivity of the Diels-Alder cycloaddition reactions of furan with maleic anhydride and maleimide.* J. Phys. Org. Chem. 2021, 34.  
   DOI: https://doi.org/10.1002/poc.4131

4. Zhang, X.; Tian, X.; Li, J.; Li, M.; Gao, T.; Zou, S.; Chen, J.; Xu, X.; Gou, Q.; Grabow, J.-U. *Insights into the Diels-Alder Reaction of Furan with Maleic Anhydride from Its Prereactive Intermediate.* J. Phys. Chem. Lett. 2023, 14, 604-608.  
   DOI: https://doi.org/10.1021/acs.jpclett.2c03560
