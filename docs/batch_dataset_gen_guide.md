# batch_dataset_gen.py 使用指南

批量 DFTB3+D3 单点计算脚本，用于生成 delta-MLFF 训练数据（SchNetPack 兼容格式）。

---

## 目录

- [1. 环境安装](#1-环境安装)
- [2. DFTB+ 参数文件](#2-dftb-参数文件)
- [3. 配置文件修改](#3-配置文件修改)
- [4. 使用方法](#4-使用方法)
- [5. 输出格式](#5-输出格式)
- [6. SchNetPack 加载示例](#6-schnetpack-加载示例)
- [7. 并行度建议](#7-并行度建议)
- [8. 故障排除](#8-故障排除)

---

## 1. 环境安装

### 方法 A：conda 一键安装（推荐）

```bash
# 克隆仓库
git clone <repo_url>
cd ase_painn

# 创建 conda 环境（含 DFTB+ 可执行文件）
conda env create -f environment.yml
conda activate ase_painn

# 验证安装
python src/config/config.py       # 输出"配置加载正常"
which dftb+                       # 应显示 conda 环境下的路径
python src/scripts/batch_dataset_gen.py --help
```

### 方法 B：手动安装

```bash
conda create -n ase_painn python=3.10
conda activate ase_painn

# 安装 DFTB+（指定兼容 CentOS 8 的版本）
conda install -c conda-forge dftbplus=20.2.1 simple-dftd3

# 安装 Python 包
pip install -r requirements.txt

# 若只需 CPU 版本 PyTorch：
pip install torch --index-url https://download.pytorch.org/whl/cpu
```

### 安装原始 dftd3 CLI（必需）

ASE 的 `DFTD3` calculator 需要 Grimme 实验室的原始 Fortran `dftd3` 命令行程序。这个程序**不在** conda 或 pip 包中，需要单独安装：

1. 从 [Grimme 实验室网站](https://www.chemie.uni-bonn.de/grimme/de/software/dft-d3) 下载 `dftd3` 程序
2. 将可执行文件放到 conda 环境的 bin 目录中：

```bash
# 下载后
cp dftd3 $CONDA_PREFIX/bin/
chmod +x $CONDA_PREFIX/bin/dftd3

# 验证
which dftd3
dftd3 -h
```

> **注意**：`pip install dftd3` 和 `conda install simple-dftd3` 提供的是 Python API 和 `s-dftd3` 命令，不是 ASE 所需的原始 `dftd3` CLI。

### 仅使用 batch_dataset_gen.py 的最小依赖

如果不需要 PaiNN delta 修正（`USE_PAINN=False`），最小依赖为：

```bash
pip install numpy ase torch dftd3 joblib tqdm
conda install -c conda-forge dftbplus=20.2.1 simple-dftd3
# 还需要安装原始 Grimme dftd3 CLI，见上方"安装原始 dftd3 CLI"
```

> **注意**：`pip install dftd3` 只安装 Python API。ASE 的 `DFTD3` calculator 需要调用原始 Grimme Fortran `dftd3` CLI 程序，必须单独安装并放入 PATH。

---

## 2. DFTB+ 参数文件

脚本使用 3ob-3-1 参数集，支持 15 种元素：H, C, N, O, S, F, P, Cl, Br, I, Na, K, Ca, Mg, Zn。

### 下载

从 DFTB.org 官方下载 3ob-3-1 Slater-Koster 文件：

```bash
# 下载并解压
wget https://dftb.org/fileadmin/DFTB/public/slako/3ob/3ob-3-1.tar.xz
tar xf 3ob-3-1.tar.xz

# 放置到合适位置（例如）
mv 3ob-3-1 /home/your_user/3ob-3-1/
```

解压后目录结构：

```
3ob-3-1/
├── C-C.skf
├── C-H.skf
├── C-N.skf
├── C-O.skf
├── H-H.skf
├── H-O.skf
├── ...
└── wfc.3ob-3-1.hsd
```

---

## 3. 配置文件修改

编辑 `src/config/config.py`，修改以下 3 个路径：

```python
# ── 路径与模型 ──
DFTB_EXECUTABLE        = '/path/to/your/dftb+'           # which dftb+ 的输出
DFTB_PARAMETER_SET_DIR = '/path/to/your/3ob-3-1'         # 3ob-3-1 解压目录
PAINN_MODEL_FILE       = '/path/to/best_inference_model'  # PaiNN 模型（可选）
```

**查找路径的方法**：

```bash
# DFTB+ 可执行文件路径
which dftb+
# 输出示例：/home/user/miniconda3/envs/ase_painn/bin/dftb+

# 3ob-3-1 参数集目录
ls /path/to/3ob-3-1/*.skf | head -3
```

验证配置：

```bash
cd src/
python config/config.py
# 输出"配置加载正常"即可
```

---

## 4. 使用方法

### 4.1 基本用法

脚本支持三种输入模式，从仓库根目录或任意位置运行：

```bash
# 模式 1：从 XYZ 文件目录读取
python src/scripts/batch_dataset_gen.py --input-dir /path/to/xyz_files/

# 模式 2：从 ASE 轨迹文件读取
python src/scripts/batch_dataset_gen.py --input-traj trajectory.traj

# 模式 3：从 PyG PKL 文件读取
python src/scripts/batch_dataset_gen.py --input-pkl structure/samples_all.pkl
```

### 4.2 完整 CLI 参数表

| 参数 | 类型 | 默认值 | 说明 |
|------|------|--------|------|
| **输入源（互斥）** | | | |
| `--input-dir` | str | — | 输入 XYZ 文件目录 |
| `--input-traj` | str | — | 输入 ASE 轨迹文件 |
| `--input-pkl` | str | — | 输入 PyG PKL 文件 |
| `--resume-batch` | str | — | 从已有批次目录续跑 |
| **范围与过滤** | | | |
| `--pattern` | str | `gen_*.xyz` | XYZ 文件匹配模式 |
| `--start` | int | — | 起始索引（0-based） |
| `--end` | int | — | 结束索引（不含） |
| `--max-conformers` | int | 1 | PKL 模式：每样本最多取几个构象 |
| **输出** | | | |
| `--format` | str | `db` | 输出格式：`db`、`extxyz`、`db+extxyz` |
| `--output-dir` | str | 自动创建 | 指定输出目录 |
| **并行** | | | |
| `--jobs` | int | ncpu/OMP | 并行 worker 数 |
| **SCC 控制** | | | |
| `--mixer` | str | broyden | SCC mixer：`broyden` 或 `anderson` |
| `--retry-errors` | flag | — | 续跑时重试之前失败的结构 |

### 4.3 常用示例

```bash
# 计算前 100 个分子，输出到 db + extxyz，6 个并行 worker
python src/scripts/batch_dataset_gen.py \
    --input-dir xyz_output/ \
    --end 100 \
    --format db+extxyz \
    --jobs 6

# 计算 PKL 中每个样本的前 3 个构象
python src/scripts/batch_dataset_gen.py \
    --input-pkl structure/samples_all.pkl \
    --max-conformers 3

# 指定输出目录
python src/scripts/batch_dataset_gen.py \
    --input-dir xyz_output/ \
    --output-dir /data/training_data/run1

# 续跑中断的批次
python src/scripts/batch_dataset_gen.py \
    --resume-batch output/20260406/20260406_120000_dataset

# 续跑并重试之前失败的结构
python src/scripts/batch_dataset_gen.py \
    --resume-batch output/20260406/20260406_120000_dataset \
    --retry-errors

# 对 SCC 收敛困难的体系使用 Anderson mixer
python src/scripts/batch_dataset_gen.py \
    --input-dir xyz_output/ \
    --mixer anderson

# 从轨迹文件中取第 500~1000 帧
python src/scripts/batch_dataset_gen.py \
    --input-traj md_trajectory.traj \
    --start 500 --end 1000
```

---

## 5. 输出格式

默认输出目录结构：

```
output/YYYYMMDD/YYYYMMDD_HHMMSS_dataset/
├── dataset.db              # SchNetPack 兼容的 ASE 数据库
├── dataset.extxyz          # Extended XYZ（若 --format 含 extxyz）
├── batch_summary.csv       # 每个结构一行的汇总
└── batch_status.json       # 批次状态（用于续跑）
```

### 5.1 ASE .db（SchNetPack 格式）

数据库 metadata：

```json
{
    "_property_unit_dict": {
        "energy_low": "eV",
        "forces_low": "eV/Ang"
    },
    "_distance_unit": "Ang",
    "atomrefs": {}
}
```

每条记录包含：

| 字段 | 形状 | 单位 | 说明 |
|------|------|------|------|
| `energy_low` | `(1,)` | eV | DFTB3+D3 单点能量 |
| `forces_low` | `(N, 3)` | eV/Ang | DFTB3+D3 原子力 |

字段名 `energy_low` / `forces_low` 对应 delta learning 中的 "low level"（半经验基准），与 SchNetPack 训练配置中的 property key 对应。

### 5.2 Extended XYZ

每帧的 `info` 和 `arrays` 字段：

| 字段 | 位置 | 说明 |
|------|------|------|
| `energy_low_eV` | `atoms.info` | 单点能量 (eV) |
| `structure_id` | `atoms.info` | 结构标识 |
| `forces_low_eV_per_A` | `atoms.arrays` | 原子力 (eV/Ang)，(N, 3) |

### 5.3 汇总 CSV

```csv
structure_id,status,natoms,symbols,energy_eV,elapsed_s,error
gen_0000,success,15,C6H8O,-442.332,0.201,
gen_0001,success,12,C4H5NO2,-479.002,0.289,
gen_0002,error,11,C4H4N2O,,,SCC convergence failure
```

---

## 6. SchNetPack 加载示例

### 加载 .db 用于训练

```python
import schnetpack as spk
from schnetpack.data import ASEAtomsData

# 加载数据集
dataset = ASEAtomsData(
    'output/.../dataset.db',
    load_properties=['energy_low', 'forces_low'],
)

print(f"数据集大小：{len(dataset)}")
print(f"属性：{dataset.available_properties}")

# 查看单条数据
sample = dataset[0]
print(f"能量：{sample['energy_low']} eV")
print(f"力形状：{sample['forces_low'].shape}")  # (N, 3)
print(f"原子数：{sample['_n_atoms']}")

# 创建 DataLoader
train_loader = spk.data.AtomsLoader(dataset, batch_size=32, shuffle=True)
```

### Delta learning 训练数据准备

Delta learning 需要两级数据：

```python
# 假设已有高精度参考计算的数据库 high_level.db
# 和本脚本生成的 DFTB3+D3 低精度数据库 dataset.db

# 训练目标：
# ΔE = E_high - E_low   （能量残差）
# ΔF = F_high - F_low   （力残差）
```

在 SchNetPack 训练脚本中，将 `energy_low` / `forces_low` 与高精度参考值相减即可得到 delta 训练标签。

### 加载 .extxyz 用于检查

```python
from ase.io import read

frames = read('output/.../dataset.extxyz', index=':')
for atoms in frames[:5]:
    print(f"{atoms.info['structure_id']}: "
          f"E = {atoms.info['energy_low_eV']:.4f} eV, "
          f"N = {len(atoms)}")
```

---

## 7. 并行度建议

脚本使用 joblib 进行进程级并行，每个 worker 独立运行 DFTB+ 计算。DFTB+ 内部通过 OpenMP 使用 `OMP_NUM_THREADS` 个线程。

### 计算公式

```
最优 --jobs = 物理核心数 / OMP_NUM_THREADS
```

### 典型配置

| 硬件 | OMP_NUM_THREADS | 推荐 --jobs | 总线程数 |
|------|-----------------|------------|---------|
| 24 核（2×12 Xeon E5-2680v3） | 4 | 6 | 24 |
| 8 核笔记本 | 2 | 4 | 8 |
| 64 核服务器 | 4 | 16 | 64 |

### 注意事项

- `OMP_NUM_THREADS` 在 `src/config/config.py` 中设置
- 不要超订（总线程 > 物理核心数），否则性能严重退化
- 实测：24 核节点上 `--jobs 16` (64 线程) 比 `--jobs 6` (24 线程) 慢约 5 倍
- 未安装 joblib 时自动退化为串行模式

---

## 8. 故障排除

### 8.1 "配置加载正常" 报错

```
FileNotFoundError: DFTB+ executable not found
```

**解决**：检查 `src/config/config.py` 中 `DFTB_EXECUTABLE` 路径是否正确。运行 `which dftb+` 确认可执行文件位置。

### 8.2 dftd3 可执行文件找不到

```
FileNotFoundError: [Errno 2] No such file or directory: 'dftd3'
```

**原因**：ASE 的 `DFTD3` calculator 需要原始 Grimme Fortran `dftd3` CLI 程序。`pip install dftd3` 和 `conda install simple-dftd3` 提供的是 Python API 和 `s-dftd3` 命令，不是 ASE 需要的 `dftd3`。

**解决**：

1. 从 [Grimme 实验室](https://www.chemie.uni-bonn.de/grimme/de/software/dft-d3) 下载 `dftd3` 程序
2. 放到 conda 环境 bin 目录：`cp dftd3 $CONDA_PREFIX/bin/ && chmod +x $CONDA_PREFIX/bin/dftd3`
3. 验证：`which dftd3`

### 8.3 SCC 收敛失败

```
error: RuntimeError: SCC convergence failure
```

**解决**：
1. 使用 Anderson mixer：`--mixer anderson`
2. 续跑重试：`--resume-batch <dir> --retry-errors`
3. 检查输入结构是否合理（原子距离过近、键断裂等）

### 8.4 DFTB+ 找不到参数文件

```
error: FileNotFoundError: ./results.tag
```

**解决**：检查 `src/config/config.py` 中 `DFTB_PARAMETER_SET_DIR` 路径。确保目录下有 `.skf` 文件且覆盖输入分子中的所有元素对。

### 8.5 PKL 文件加载报错

```
RuntimeError: ... created by older version of PyG
```

**解决**：脚本已通过 `sample.__dict__` 方式绕过 PyG 版本兼容问题。如仍报错，确认 PKL 文件中的样本包含 `z`（原子序数）和 `pos`（坐标）字段。

### 8.6 并行模式下内存不足

```
MemoryError / killed
```

**解决**：减少 `--jobs` 数值。每个 worker 会加载完整的 DFTB+ 计算器，内存占用约 200-500 MB/worker。

### 8.7 续跑时 "无需计算的结构"

```
无需计算的结构（全部已完成或无匹配）
```

**解决**：如需重试失败项，添加 `--retry-errors` 标志。否则说明所有结构已处理完毕。
