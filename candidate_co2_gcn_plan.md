# CO2@g-C3N4 第一阶段实现计划

## 项目目标

第一阶段只做 **pristine、非 PBC、中性** 的 `CO2@g-C3N4` 静态 benchmark，用当前仓库的 `DFTB3+D3 + delta-PaiNN` 路线回答三个问题：`CO2` 在 `g-C3N4` 上是否存在可分辨的孔内/表面吸附差异，`DFTB3` 是否给对了位点排序，以及这个偏差是否值得用小样本 `delta` 学习去修正。

本阶段**不做**缺陷 `g-C3N4`、不做带电 host-guest、不做反应路径搜索。

## 模型定义

### M1：heptazine-based finite flake + pore CO2

- 目标：主 benchmark 构型。
- 模型：有限尺寸、H 饱和的 `g-C3N4` 纳米片，包含一个完整可识别孔洞，`CO2` 放在孔中心上方。
- 原子数：`~45-55`。
- 角色：检验“孔内限域 + N 位点电子效应”。

### M2：同一 flake + surface CO2

- 目标：和 `M1` 做直接对照。
- 模型：保持同一骨架，只把 `CO2` 放到 `N2c` 上方的表面位点。
- 原子数：与 `M1` 基本相同。
- 角色：分离“孔内限域”与“单位点表面吸附”。

### M3：free CO2

- 目标：吸附能参考态。
- 模型：孤立 `CO2` 分子。
- 原子数：`3`。
- 角色：参与 `E_ads = E(host+CO2) - E(host) - E(CO2)`。

### M4：graphene nanoflake + CO2

- 目标：几何对照。
- 模型：H 饱和石墨烯纳米片 + `CO2`。
- 原子数：`~70-80`。
- 角色：区分“氮位点电子效应”与“纯 π 面弱吸附”。

## 计算方法

### DFTB3/3OB-D3：第一轮静态筛选

- 用途：快速扫描种子构型、完成 `M1/M2/M4` 几何优化、给出初步吸附能排序和 Mulliken 电荷趋势。
- 仓库接口：
  - `SYSTEM_PERIODIC = False`
  - `USE_PAINN = False`
  - `MINIMIZE_INPUT_STRUCTURE`
- 本阶段不先跑 NVE/NVT；静态优化优先。

### CP2K / PBE-D3(BJ)：DFT 参考层

- 后端固定：`cp2k.popt`。
- 目标：复核 `M1/M2/M4` 的最优构型、吸附能、关键几何和电荷转移方向。
- 建议设置：
  - 泛函：`PBE-D3(BJ)`
  - 基组：`DZVP-MOLOPT-SR-GTH`
  - 赝势：`GTH-PBE`
  - `CUTOFF 500 Ry`
  - `REL_CUTOFF 60 Ry`
  - `EPS_SCF 1e-6`
  - 非周期真空：各方向至少 `12 Å`
  - 泊松解法：`MT`

### delta 学习：条件触发

- 只在以下条件同时满足时启动：
  - `DFTB3` 给对了 `M1/M2/M4` 的位点排序。
  - 吸附能或关键几何存在稳定的定量偏差。
- 第一批 `delta` 数据只围绕 `M1/M2` 生成，不把 `M4`、缺陷模型、双 `CO2` 共吸附一起拉进来。

## 实现步骤

### 阶段 A：种子构型生成

- `M1`：
  - `z = 2.6 / 3.0 / 3.4 Å`
  - 朝向：平行面、垂直面、沿孔中心法向
- `M2`：
  - `z = 2.8 / 3.2 / 3.6 Å`
  - 朝向：平行面、垂直面、沿 `N2c -> C(CO2)` 方向
- 每个位点先做 DFTB3 单点筛选，保留最低的 `2` 个种子进入 optimize。

### 阶段 B：DFTB3 optimize

- 对 `M1/M2/M4` 最低能种子分别做几何优化。
- 同时优化 `M1_host`、`M2_host`、`M3`，用于吸附能。
- 本阶段只记录静态量：
  - 总能
  - 最近 `N2c-C(CO2)` 距离
  - 两条 `C=O` 键长
  - `O-C-O` 角
  - DFTB Mulliken 电荷

### 阶段 C：吸附能汇总

- 对 `M1/M2/M4` 统一计算：
  - `E_ads`
  - host-guest 最短距离
  - `CO2` 总电荷
  - `N2c` 位点电荷变化
- 主判据：
  - `E_ads(M1) < E_ads(M2) < E_ads(M4)`，数值越负吸附越强。

### 阶段 D：CP2K 复核

- 至少复核：
  - `M1` 最优构型
  - `M2` 最优构型
  - `M4` 最优构型
- 若 DFTB3 最优和次优种子能差 `< 0.03 eV`，则把次优也送去 CP2K。
- 复核指标：
  - 吸附能排序
  - `N2c-C` 距离
  - `O-C-O` 角
  - 电荷转移方向

### 阶段 E：是否进入 delta

- 如果 `DFTB3` 只是在数值上偏弱/偏强，但趋势正确，则围绕 `M1/M2` 做 `40-60` 个小扰动结构，生成第一版 `delta` 数据。
- 如果 `DFTB3` 连位点排序都给错，则先不训练 `delta`，先回头修模型定义或 DFT 参考。

### 阶段 F：可选短 NVT

- 只有静态 benchmark 通过后才做。
- 目的：验证吸附位点是否稳定。
- 使用真实变量名：
  - `NVT_INPUT_STRUCTURE`
  - `NVT_TEMPERATURE_K`
  - `NVT_TIMESTEP_FS`
  - `NVT_TOTAL_STEPS`
  - `NVT_FRICTION`
- 不把 NVT 结果作为第一阶段主结论。

## 需要补的小工具

### `src/simulation/run_static_benchmark.py`

- 用途：批量跑 `M1/M2/M4` 的静态 benchmark。
- 行为：
  - 调用现有 minimize 逻辑
  - 自动创建输出目录
  - 为每个 case 写 `run_settings.txt` / `run_settings.json`

### `src/analysis/adsorption_benchmark.py`

- 用途：汇总静态 benchmark 结果。
- 输出：`benchmark_summary.csv`
- 必须包含：
  - `E_ads`
  - 最近 `N2c-C` 距离
  - 两条 `C=O` 键长
  - `O-C-O` 角
  - host-guest 最短距离

### `src/analysis/dftb_charges.py`

- 用途：解析 `detailed.out` 或 `results.tag` 中的最终原子电荷。
- 输出：`charges.csv`
- 必须汇总：
  - `N2c` 电荷
  - `CO2` 总电荷
  - `C(CO2)` 电荷
  - 两个氧的平均电荷

现有 `rdf.py`、`vdos.py`、`msd.py` 在第一阶段都不是核心工具。

## 实验比对

### 主比对：吸附 / 谱学

#### CO2 吸附等温线

- 比对对象：`g-C3N4` 粉体或纳米片的 `CO2` 吸附容量与相对吸附强弱。
- 计算量：`E_ads(M1/M2/M4)`。
- 解释方式：第一阶段只做“弱/中等吸附的量级判断”和构型排序，不把单分子吸附能直接换算成 `mmol g^-1`。

#### CO2-TPD

- 比对对象：表面碱性位点对 `CO2` 的吸附强弱排序。
- 计算量：`E_ads` 与位点稳定性。
- 解释方式：如果 `M1` 比 `M2`、`M4` 更稳，应对应更强的局域吸附位点。

#### DRIFTS / FTIR

- 比对对象：吸附态 `CO2` 是否保持近线性，是否只是弱活化。
- 计算量：
  - `O-C-O` 角
  - `C=O` 键长变化
  - 后续可选简谐频率
- 预期：pristine `g-C3N4` 上应是**近线性、弱扰动** `CO2`，而不是强 bent carbonate。

#### XPS

- 比对对象：吸附前后 `N 1s / C 1s / O 1s` 的变化趋势。
- 计算量：`N2c -> CO2` 电荷转移方向与相对大小。
- 解释方式：只对比“电子是否从 N 位点流向 `CO2`”和“孔内是否比表面更强”，不直接比绝对 core-level shift。

### 副比对：光催化

- 第一阶段只保留和光催化结果的**定性联系**。
- 如果 pristine 模型给出的是弱吸附、近线性 `CO2`，这是合理结果，不应强行解释实验中 defect-rich 样品的高活化中间体。
- 真正和 `CO/CH4` 选择性强相关的缺陷位、官能化位、`N-O-CO` 吸附模式，放到第二阶段。

### 参考文献

- Zhu et al., *Journal of CO2 Utilization* 21 (2017) 327-335  
  DOI: [10.1016/j.jcou.2017.07.021](https://doi.org/10.1016/j.jcou.2017.07.021)
- He et al., *Applied Surface Science* 481 (2019) 604-610  
  DOI: [10.1016/j.apsusc.2019.03.079](https://doi.org/10.1016/j.apsusc.2019.03.079)
- Ma et al., *Catalysis Today* 335 (2019) 117-127  
  DOI: [10.1016/j.cattod.2018.09.038](https://doi.org/10.1016/j.cattod.2018.09.038)
- Qu et al., *Materials* 14 (2021) 4110  
  DOI: [10.3390/ma14154110](https://doi.org/10.3390/ma14154110)
- Ghorai et al., *Journal of Chemical Theory and Computation* (2026)  
  DOI: [10.1021/acs.jctc.5c02120](https://doi.org/10.1021/acs.jctc.5c02120)
- Qin et al., *Environmental Research* 197 (2021) 110880  
  DOI: [10.1016/j.envres.2021.110880](https://doi.org/10.1016/j.envres.2021.110880)
- Xu et al., *Molecular Catalysis* 496 (2020) 110979  
  DOI: [10.1016/j.mcat.2020.110979](https://doi.org/10.1016/j.mcat.2020.110979)

## 阶段性验收标准

1. `M1/M2/M4` 都能稳定优化，骨架不塌陷，`CO2` 不发生非物理断裂。
2. `E_ads(M1) < E_ads(M2) < E_ads(M4)` 的排序清晰，且 `M1/M2` 都明显强于石墨烯对照。
3. `CO2` 保持近线性，`O-C-O > 176°`，说明 pristine 模型仍处于弱活化区间。
4. `DFTB3` 与 `CP2K` 的位点排序一致；如果不一致，本阶段不进入 `delta`。
5. 只有在偏差集中且可学时，才开始构建第一版 `delta` 数据集。

## 附录：本阶段不做什么

- 不做缺陷 `g-C3N4`
- 不做带电 `bambusuril·X-`
- 不做 `Menshutkin@CNT`
- 不做 `NEB` / umbrella / 反应路径
