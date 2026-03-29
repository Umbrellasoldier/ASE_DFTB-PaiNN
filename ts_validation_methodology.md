# 扩散模型生成 TS 初猜结构的验证方法论

## 背景

扩散模型以反应物（R）和产物（P）为条件生成过渡态（TS）初猜。验证分四个层次，从"初猜本身的几何质量"到"优化后的化学正确性"逐层递进。

---

## 四层验证框架

### Layer 1 — 初猜几何质量（优化前）

**问题**：扩散模型生成的 `gen_N.xyz` 在几何上与参考 TS `ref_N.xyz` 有多接近？

**方法**：
- 用 `ase.io.read()` 读入 `gen_N.xyz` 和 `ref_N.xyz`
- 用 `src/analysis/rmsd.py` 中已有的 `kabsch_align()` + `calc_rmsd()` 做最优旋转对齐后计算 RMSD
- 须按元素种类匹配原子，防止相同元素编号不同导致 RMSD 虚高

**阈值（经验）**：

| RMSD | 解读 |
|------|------|
| < 0.2 Å | 极好的初猜，极可能收敛到正确 TS |
| 0.2–0.5 Å | 可接受，优化有机会成功 |
| > 0.5 Å | 初猜偏离较大，收敛风险高 |

**局限**：仅说明几何接近度，不保证生成结构具有 TS 的化学特征。

---

### Layer 2 — 化学有效性（TS 优化后）

**问题**：优化后的结构是否是真正的一阶鞍点（first-order saddle point）？

**工具链**：`run_ts.py` → `run_freq.py`（现有流程，工作流门控已实现）

#### 2a. Dimer 收敛（`run_ts.py`）

- **Fmax < `TS_FORCE_CONVERGENCE`**（默认 0.05 eV/Å）
- **`dimer.get_curvature() < 0`**（负曲率 = 一阶鞍点）
- 工作流门控：`WORKFLOW_TS_REQUIRE_NEGATIVE_CURVATURE = True`
- 日志：`ts_info.log` 记录每步 Fmax 和曲率

#### 2b. 频率验证（`run_freq.py`）

- **`n_imaginary_modes == 1`**（恰好 1 个虚频）
- **`|ν_imag| > 100 cm⁻¹`**（排除数值噪声；代码阈值 `FREQ_IMAGINARY_THRESHOLD_CM1 = 50`）
- 工作流门控：`WORKFLOW_FREQ_MAX_IMAGINARY_MODES = 1`
- 虚频本征模方向应对应目标键（断裂/形成键）的运动

**判断规则**：

| 结果 | 结论 |
|------|------|
| 收敛 + 曲率 < 0 + 虚频 = 1 | 合法 TS，通过化学有效性检验 |
| 收敛 + 曲率 < 0 + 虚频 = 0 | 收敛到极小点，初猜落错位置 |
| 收敛 + 虚频 > 1 | 高阶鞍点，需检查结构 |
| 未收敛 | 初猜质量不足或势能面复杂 |

---

### Layer 3 — 几何精度（优化后对比参考）

**问题**：优化后的 TS 与参考 TS（`ref_N.xyz`）在几何上有多接近？

**方法**：
- 将优化输出 `ts_structure.xyz` 与 `ref_N.xyz` 做 Kabsch 对齐后计算 RMSD
- 复用 `src/analysis/rmsd.py` 的函数

**解读**：

| RMSD | 解读 |
|------|------|
| < 0.1 Å | 与参考 TS 几乎一致，扩散模型质量极高 |
| 0.1–0.3 Å | 同一条反应路径，关键几何已捕获 |
| > 0.5 Å | 可能是不同反应路径上的另一 TS |

**注意**：高 RMSD 不一定意味着错误——若 IRC 也连通正确的 R→P，则该 TS 化学上仍合法（只是与参考 TS 不同）。

---

### Layer 4 — IRC 连通性（反应路径验证）

**问题**：该 TS 是否确实连接了预期的反应物（R）和产物（P）？

**工具**：`run_irc.py`（现有，工作流门控已实现）

**方法**：以质量加权最速下降法（MW-SD）从 TS 沿虚频本征模方向双向追踪：
- 正向终点 `irc_forward.xyz` → 应对应产物
- 反向终点 `irc_reverse.xyz` → 应对应反应物
- 工作流门控：`WORKFLOW_IRC_REQUIRE_BOTH_DIRECTIONS = True`

**连通性验证**：
1. 计算 `RMSD(irc_forward.xyz, expected_product)` 和 `RMSD(irc_reverse.xyz, expected_reactant)`，阈值建议 < 0.3 Å
2. 或对比 SMILES（`structure/xyz_output_0326/smiles_N.txt` 已存在）判断分子图连通性

**能量一致性**（来自 `irc_energies.csv`）：
- 正向势垒 `energy_barrier_forward_eV` > 0
- 反向势垒 `energy_barrier_reverse_eV` > 0
- IRC 路径能量单调下降（无中间极大值）

---

## 当前代码库支持情况

| 验证层 | 指标 | 工具 | 状态 |
|--------|------|------|------|
| Layer 1：初猜 RMSD | gen vs ref | `rmsd.py` Kabsch | 函数已有，未自动化 |
| Layer 2a：Dimer 收敛 | Fmax、曲率 | `run_ts.py` + workflow gate | ✓ 已实现 |
| Layer 2b：虚频数 | n_imaginary == 1 | `run_freq.py` + workflow gate | ✓ 已实现 |
| Layer 3：优化后 RMSD | opt_TS vs ref | `rmsd.py` Kabsch | 函数已有，未自动化 |
| Layer 4：IRC 双向收敛 | 双向门控 | `run_irc.py` + workflow gate | ✓ 已实现 |
| Layer 4+：端点 vs R/P | irc endpoint vs R/P | `rmsd.py` | 未自动化 |

批量自动化入口：`src/scripts/batch_ts_freq.py`，输出 `batch_summary.csv`（已含 Layer 2 + Layer 4 全部指标）。Layer 1 和 Layer 3 需在后处理阶段手动添加 RMSD 计算。

---

## 实践建议

1. **快速筛选**：先只跑 `ts + freq`（跳过 IRC），用 Layer 2 门控快速过滤不合法结构。
2. **深度验证**：对通过 Layer 2 的结构补跑 IRC（Layer 4），确认连通正确的 R→P 对。
3. **模型评估**：对所有结构计算 Layer 1（gen vs ref，优化前）和 Layer 3（opt vs ref，优化后）RMSD，得到扩散模型生成质量的统计分布。
4. **USE_PAINN=False**：TS 和 IRC 计算建议关闭 PaiNN（`config.py` 中 `USE_PAINN = False`）；PaiNN 在远离平衡构型处不可靠。

---

## 相关代码路径

| 文件 | 用途 |
|------|------|
| `src/simulation/run_ts.py` | Dimer TS 搜索，输出曲率 + 结构 |
| `src/simulation/run_freq.py` | 有限差分 Hessian，统计虚频数 |
| `src/simulation/run_irc.py` | MW-SD IRC 追踪，双向收敛门控 |
| `src/analysis/irc.py` | IRC 能量曲线可视化 |
| `src/analysis/rmsd.py` | Kabsch 对齐 + RMSD 计算（可复用于 Layer 1/3/4+） |
| `src/scripts/batch_ts_freq.py` | 批量运行 ts/freq/irc，输出 batch_summary.csv |
| `src/simulation/run_workflow.py` | 工作流门控逻辑（L222–325） |
| `src/config/config.py` | 所有 TS_\*、FREQ_\*、IRC_\*、WORKFLOW_\* 参数 |
| `structure/xyz_output_0326/` | gen_N.xyz（881 个初猜）+ ref_N.xyz（881 个参考） |
