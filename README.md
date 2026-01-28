# ASE_DFTB-PaiNN

## 2026年1月28日：Delta-Learning NPT 模拟设置与分析

### 1. 模拟设置 (Simulation Settings)
针对 Delta-Learning 策略配置了混合计算器并运行了 NPT 模拟，详细设置如下：

*   **混合计算器 (SumCalculator)**:
    *   **基线部分 (Baseline)**: 使用 `DFTB+` 结合 `DFTD3` 修正。
        *   **Hamiltonian 设置**: 开启 SCC (`SCCTolerance=1e-6`)、三阶修正 (`ThirdOrder='Yes'`)、Hubbard 导数修正、Ewald 参数 (`0.35`) 以及特定的最大角动量设置 (H:s, O:p)。
        *   **K点设置**: 明确指定 `kpts=(1, 1, 1)` (Gamma点)，确保周期性体系计算的稳定性。
        *   **输出控制**: 激活了 `Options_WriteDetailedOut` 和 `Options_WriteResultsTag`。
    *   **修正部分 (Delta Model)**: 加载了 `dset_2000_delta` 版 PaiNN 模型。
        *   **键名映射**: 设置 `energy_key='energy'` 和 `force_key='forces'`，对接该模型的 Delta 修正项。
        *   **应力计算**: 在 `SpkCalculator` 中激活了 `stress_key='stress'`。
*   **MD 系综设置**:
    *   使用 `ase.md.npt.NPT` 恒温恒压器。
    *   **环境参数**: 目标温度 `300.0 K`，目标压力 `1.01325 bar`。
    *   **动力学控制**: 
        *   时间步长 **`0.1 fs`**。
        *   恒温器耦合常数 `ttime=200 fs`。
        *   恒压器耦合常数 `pfactor=50000 fs^2` (采用温和参数以防止数值崩溃)。
    *   **初始状态**: 读取之前优化的 `optimized_structure.xyz`。

### 2. 模拟结果分析
*   **执行情况**: 模拟顺利运行并完成了预设的 2000 步演化。
*   **热力学表现**: 
    *   **压力振荡**: 系统压力在 **-716.2 bar** 至 **19,144.8 bar** 之间发生剧烈非物理震荡，完全无法稳定在目标大气压附近。
    *   **温度失控**: 初始温度由 313.2 K 迅速跌落，最终维持在 **191.4 K** 左右，未能达到 300 K 的目标平衡态。
*   **核心结论**: 结果再次定量验证了：由于 PaiNN 模型（含 Delta 模型）**未经过应力 (stress) 数据训练**，其输出的应力张量不具备物理意义，导致基于该信号的 NPT 系综调节失效。

---

## 2026年1月27日：NPT模拟调试与修复纪要

今日围绕 `ase_painn/test_dynamic/NPT/test_dynamic_NPT.py` 脚本的 NPT 动力学模拟进行了深入的调试，解决了一系列从软件配置到物理模拟稳定性的问题。

### 1. 模型加载与版本不兼容问题

*   **问题现象**: 模拟在启动时因 `AttributeError: 'dict' object has no attribute 'spk_version'` 错误而崩溃。
*   **问题诊断**: 经查明，`SpkCalculator` 的 `model_file` 参数被直接指向了 PyTorch Lightning 保存的检查点文件 (`.ckpt`)。`SpkCalculator` 内部的模型加载器无法直接解析这种包含权重、优化器状态等多种信息的字典格式文件，期望的是一个纯粹的模型对象，因此在尝试获取版本信息时出错。
*   **解决方案 (核心步骤：“猴子补丁”)**:
    1.  **占位加载**: 首先，让 `SpkCalculator` 在初始化时加载一个它可以识别但功能不正确的旧模型文件 (`best_inference_model`) 作为“占位符”。此举的唯一目的是为了让 `painn_calc` 这个计算器对象能够被成功创建，避免在构造函数中直接崩溃。
    2.  **正确加载**: 从 `infer_direct.ipynb` 笔记本中，提取并整合了能够正确处理 `.ckpt` 文件的 `load_direct_from_ckpt` 系列函数到当前脚本中。
    3.  **动态替换**: 在 `painn_calc` 对象成功创建后，立即调用 `load_direct_from_ckpt` 函数从 `.ckpt` 文件中手动构建出一个完全正确、且配置为可计算应力的模型实例。
    4.  最后，用这个正确构建的模型实例，**替换** `painn_calc` 对象内部的 `.model` 属性。通过这一系列操作，我们成功绕开了 `SpkCalculator` 内部加载器的版本兼容性缺陷。

### 2. NPT 动力学模拟稳定性问题

*   **问题现象**: 在解决了模型加载问题后，模拟可以开始，但在几个或几百个步长后，因 `numpy.linalg.LinAlgError: SVD did not converge` 或 `ValueError` 而崩溃。日志显示，系统的压强和温度出现剧烈振荡，最终导致模拟盒子几何形状变为奇异（体积塌陷或过度形变），在计算邻居列表时数学计算失败。
*   **解决方案**:
    1.  **增加几何优化**: 在 NPT 模拟正式开始前，增加了一个结构优化步骤。利用 `ase.optimize.QuasiNewton` 优化器，将初始结构弛豫到一个力和应力都非常小的稳定状态，并保存为 `optimized_structure.xyz`。这为后续的动力学模拟提供了一个平缓、稳定的起点，避免了因初始应力过大导致的模拟爆炸。
    2.  **修正恒压器参数 (`pfactor`)**: 诊断发现 `pfactor` 参数的计算公式存在量纲错误。ASE 的 `MelchionnaNPT` 恒压器期望 `pfactor` 的单位是**时间平方 (fs²)**，而脚本中误用了包含体积模量的公式。这导致 `pfactor` 的值过大，使恒压器对压强变化的响应过于剧烈。已将其修正为一个符合量纲的、更“温和”的固定值。
    3.  **调整 NPT 耦合强度**: 为了进一步抑制振荡，对恒温器和恒压器的时间常数进行了调整，增大了 `ttime` 和 `pfactor` 的值，使得温度和压力的调节过程更加平缓。

### 3. 文件管理与工作流程优化

*   **归档整理**: 为了便于管理，将此次 NPT 模拟的脚本 (`test_dynamic_NPT.py`) 及所有相关输出文件 (`info.log`, `md_npt.log`, `md_npt.traj` 等) 移动到了新建的 `ase_painn/test_dynamic/NPT/direct_NPT/` 子目录中。
*   **清洁输出**: 修改了脚本，在每次运行前自动检测并删除旧的日志和轨迹文件，确保每次模拟的输出都是全新的，避免了数据追加导致的混淆。

通过以上一系列的调试与修复，成功解决了程序层面的所有崩溃问题，并基本定位了物理层面不稳定的原因。