# 候选体系：CO2 在 g-C3N4 上的限域吸附

> 当前定位：**第一阶段主线体系**
>
> 约束条件：非 PBC · 中性体系 · 原子数 < 100 · 以静态电子结构为主 · NQE 可忽略 · 可直接复用当前 DFTB3+D3 / delta-PaiNN 工作流

> **核心结论**：如果目标是尽快在当前仓库里做出一个“文献扎实、代码可承接、NQE 风险低”的体系，`CO2@g-C3N4` 比限域水、带电 host-guest、或需要反应路径搜索的体系更适合作为第一优先级。

---

## 为什么它适合作为第一阶段主线

### 1. 它满足当前项目的硬约束

- **中性**：不需要先给 DFTB 输入层补总电荷支持。
- **非 PBC**：可直接用有限尺寸、H 饱和的 g-C3N4 纳米片建模。
- **NQE 可忽略**：关键相互作用是 `N lone pair -> CO2`，由 `C/N/O` 重原子主导，不涉及质子转移。
- **原子数可控**：有限 heptazine-based flake + 1 CO2 可以压在 `~50` 原子量级。
- **与现有工作流兼容**：先做 optimize / adsorption-energy / charge-transfer，对当前仓库比“反应路径”或“带电主客体”更自然。

### 2. 它和那篇 2026 JCTC 论文的方法论是“弱同构”的

Ghorai et al. 的重点不是聚合本身，而是：

- 先用**小而可控**的模型学会局部相互作用。
- 再把同一种局部模式迁移到更复杂的系统。

在本项目里，对应的“可迁移局部模式”不是链增长，而是：

- `N2c -> CO2` 的吸附基元
- 从孔内吸附扩展到表面吸附
- 再扩展到更小孔径的 triazine-like 模型或双 `CO2` 共吸附

这条线没有 polymerization 那么强的“重复基本步”，但比一次性上 `Menshutkin@CNT` 或 `bambusuril·X-` 更符合当前仓库的能力边界。

---

## 文献直接支持什么

| 文献 | 直接支持的内容 | 对本项目的用法 |
|------|----------------|----------------|
| [Zhu et al., 2017, *J. CO2 Util.*](https://doi.org/10.1016/j.jcou.2017.07.021) | `CO2` 在 `g-C3N4` 上的 DFT 吸附研究；支持 `N` 位点驱动的吸附与较弱的物理吸附能量尺度 | 第一性原理吸附能与位点选择参考 |
| [He et al., 2019, *Appl. Surf. Sci.*](https://doi.org/10.1016/j.apsusc.2019.03.079) | heptazine-based `g-C3N4` 的表面电子结构与 `CO2` 转化相关性质 | 支撑 heptazine 骨架作为主模型，而不是只看 triazine |
| [Ma et al., 2019, *Catal. Today*](https://doi.org/10.1016/j.cattod.2018.09.038) | `s-triazine` 型 `g-C3N4` 上 `CO2/O2/NO/CO` 吸附；较小孔径会显著增强 `CO2` 吸附 | 第二阶段“小孔径对照”最关键来源 |
| [Qu et al., 2021, *Materials*](https://doi.org/10.3390/ma14154110) | `CO2` 吸附后 `g-C3N4` 的结构和电子性质响应 | 作为几何与电子结构变化的补充参考 |
| [Ghorai et al., 2026, *JCTC*](https://doi.org/10.1021/acs.jctc.5c02120) | 迭代 delta-learning 更适合小模型起步、再向更复杂体系扩展 | 提供本项目的“先小后大”路线，而不是直接提供本体系数据 |

**边界说明**：

- 对 pristine `g-C3N4`，文献支持的是**弱到中等的物理吸附**，不是金属掺杂表面那种强化学吸附。
- 因此第一阶段的核心 observable 应该是**吸附能梯度、位点选择性和电荷转移**，而不是显著的 `O-C-O` 弯曲或反应活化。

---

## 第一阶段固定模型

### M1：heptazine-based finite flake + pore CO2

- 目标：作为**主训练 / 主 benchmark** 构型
- 模型：有限尺寸、H 饱和的 `g-C3N4` 纳米片，包含一个完整可识别孔洞
- 尺度：`~45-55` 原子（含 1 个 `CO2`）
- 作用：测试“孔内限域 + N 位点电子效应”是否同时存在

### M2：同一 flake + surface CO2

- 目标：和 `M1` 做最直接对照
- 模型：保持同一骨架，只把 `CO2` 从孔内移到 `N2c` 上方的表面位点
- 尺度：与 `M1` 基本相同
- 作用：分离“孔内限域”与“单位点吸附”两部分贡献

### M3：free CO2

- 目标：吸附能参考态
- 模型：孤立 `CO2`
- 尺度：3 原子
- 作用：参与 `E_ads = E(host+CO2) - E(host) - E(CO2)`

### M4：graphene nanoflake + CO2

- 目标：几何对照
- 模型：H 饱和石墨烯纳米片 + 1 个 `CO2`
- 尺度：`~70-80` 原子
- 作用：区分“氮位点电子效应”与“纯 π 面弱吸附”

### 第二阶段再考虑的扩展

- **M5**：更小孔径的 `s-triazine`-like `g-C3N4` 模型
- **M6**：同一中性 flake 上的双 `CO2` 共吸附

这两个模型都不应先于 `M1-M4` 开始。

---

## 第一阶段只看哪些量

### 主判据

1. **吸附能 `E_ads`**
   - 第一优先级
   - 要比较 `M1 > M2 > M4` 的相对吸附强度，而不是只看单个绝对值

2. **最近 `N2c-C(CO2)` 距离**
   - 直接判断 `CO2` 是否被特定位点锚定

3. **电荷转移**
   - 先看 DFTB3 的 Mulliken 趋势
   - 后续再用 DFT 做点验证

4. **`O-C-O` 角与 `C=O` 键长变化**
   - 只作为辅助量
   - 预期不会像金属掺杂体系那样发生大幅弯曲

### 第一阶段不作为核心 go/no-go 指标的量

- 长时间 NVT 下的停留时间
- 质心概率密度热图
- 频谱型 observable
- 任何需要强统计采样才能稳定的动力学量

原因很简单：你已经把第一阶段目标锁定为**静态电子结构**，而不是“先用短 MD 找故事”。

---

## 与当前仓库的对接方式

### 阶段 A：先做静态 DFTB3 基线

- `SYSTEM_PERIODIC = False`
- `USE_PAINN = False`
- 分别优化 `M1`、`M2`、`M4`
- 记录总能、几何、最近 `N2c-C` 距离和 Mulliken 电荷

### 阶段 B：补最小 DFT 参考

第一批 DFT 只需要覆盖：

- `M1` 优化构型
- `M2` 优化构型
- `M4` 优化构型
- 如有必要，再加几个人为扰动的 `M1/M2` 构型

这一阶段的目标不是训练完整 NNP，而是先回答：

- DFTB3 是否给对了位点排序？
- 吸附能偏差是否值得引入 delta？
- `M1 -> M2 -> M4` 的趋势是否保真？

### 阶段 C：再决定是否进入 delta 训练

只有在下面两个条件都满足时，才进入 delta：

- DFTB3 的相对趋势基本正确，但定量偏差明显
- 偏差集中在同一类局部相互作用上，适合小样本修正

这样更符合那篇 2026 JCTC 论文的精神：**不要一开始就为复杂体系训练模型，先确认局部模式值得学。**

### 阶段 D：静态 benchmark 通过后，再做短 NVT

如果前三阶段顺利，再用当前工作流做可选短 NVT：

- `MINIMIZE_INPUT_STRUCTURE` 指向优化后结构
- `NVT_INPUT_STRUCTURE` 指向最小化输出
- 使用真实变量名：`NVT_TEMPERATURE_K`、`NVT_TIMESTEP_FS`、`NVT_TOTAL_STEPS`、`NVT_FRICTION`

但这里的 NVT 只用于回答“吸附位点是否稳定”，不用于做第一阶段主结论。

---

## 为什么另外两条线先不做主线

### `bambusuril·X-`

- 科学故事很好，确实更像“反应容器”。
- 但体系整体带电，而当前计算器封装里还没有显式总电荷入口。
- 这意味着它更适合作为**二期：代码能力扩展后的主客体体系**。

### `Menshutkin@CNT`

- 反应科学性强，文献也不错。
- 但它本质上是**反应路径**问题，而不是静态吸附问题。
- 当前仓库还没有现成的 `NEB`、约束扫描或其他路径搜索入口。
- 因此它更适合作为**二期：补路径工具后的反应 benchmark**。

---

## 当前建议的执行顺序

1. 先把 `M1-M4` 的文献数值、模型尺寸和对照定义固定下来。
2. 用 DFTB3 做 `M1/M2/M4` 三个优化与静态比较。
3. 只补一小批 DFT 单点/优化参考，判断 DFTB3 的趋势误差。
4. 若误差集中且可学，再开始构造 `CO2@g-C3N4` 的第一版 delta 数据集。
5. 第一版 delta 成功后，再扩展到 `M5/M6`，而不是直接跳去带电 host-guest 或反应路径体系。

---

## 核心参考文献

1. [Zhu et al. *Adsorption investigation of CO2 on g-C3N4 surface by DFT calculation*. *Journal of CO2 Utilization* 21 (2017) 327-335.](https://doi.org/10.1016/j.jcou.2017.07.021)
2. [He et al. *The favorable surface properties of heptazine based g-C3N4 (001) in promoting the catalytic performance towards CO2 conversion*. *Applied Surface Science* 481 (2019) 604-610.](https://doi.org/10.1016/j.apsusc.2019.03.079)
3. [Ma et al. *Adsorption of CO2, O2, NO and CO on s-triazine-based g-C3N4 surface*. *Catalysis Today* 335 (2019) 117-127.](https://doi.org/10.1016/j.cattod.2018.09.038)
4. [Qu et al. *Mechanical, Structural and Electronic Properties of CO2 Adsorbed Graphitic Carbon Nitride (g-C3N4) under Biaxial Tensile Strain*. *Materials* 14 (2021) 4110.](https://doi.org/10.3390/ma14154110)
5. [Ghorai et al. *Toward Reaction Vessel Mimicry: Machine-Learning-Assisted Automated Exploration of Alkene Polymerization and Its Transferability*. *Journal of Chemical Theory and Computation* (2026).](https://doi.org/10.1021/acs.jctc.5c02120)
