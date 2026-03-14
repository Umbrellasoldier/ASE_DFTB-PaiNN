# ==============================================================================
# calculators.py —— 共享计算器工厂
#
# 提供以下公共函数：
#   create_output_dir(task_name)  —— 创建带时间戳的输出目录
#   setup_environment()           —— 检查路径、设置环境变量
#   create_dftb_calculator(...)   —— 创建 DFTB+D3 计算器
#   create_painn_calculator(...)  —— 创建 PaiNN 计算器
#   create_hybrid_calculator(...) —— 创建混合计算器（DFTB+D3+PaiNN）
# ==============================================================================

import os
import sys

# 将 src/ 父目录加入 sys.path，确保能正确找到同级的 config.py
_src_dir = os.path.dirname(os.path.abspath(__file__))
if _src_dir not in sys.path:
    sys.path.insert(0, _src_dir)

import config


def create_output_dir(task_name):
    """
    在项目根目录下创建带时间戳的输出目录，并返回其绝对路径。

    目录结构：<project_root>/output/YYYYMMDD_HHMMSS_<task_name>/

    参数：
        task_name : 任务名称字符串，如 'minimize'、'nve'、'nvt'、'npt'、'analyze_nvt'

    返回：
        output_dir : 已创建目录的绝对路径字符串
    """
    import datetime
    timestamp = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    dir_name = f"{timestamp}_{task_name}"
    project_root = os.path.dirname(_src_dir)
    output_dir = os.path.join(project_root, 'output', dir_name)
    os.makedirs(output_dir, exist_ok=True)
    print(f"输出目录：{output_dir}")
    return output_dir


def setup_environment():
    """
    检查必要路径是否存在，配置 ASE/DFTB+/PyTorch 运行环境，并打印环境摘要。

    调用时机：每个运行脚本的最顶部（导入之后，创建计算器之前）。
    """
    import torch

    # 1. 检查 DFTB+ 可执行文件
    if not os.path.isfile(config.DFTB_EXECUTABLE):
        raise FileNotFoundError(
            f"找不到 DFTB+ 可执行文件：{config.DFTB_EXECUTABLE}\n"
            "请在 config.py 第1部分修改 DFTB_EXECUTABLE 路径。"
        )

    # 2. 检查 DFTB+ 参数集目录
    if not os.path.isdir(config.DFTB_PARAMETER_SET_DIR):
        raise FileNotFoundError(
            f"找不到 DFTB+ 参数集目录：{config.DFTB_PARAMETER_SET_DIR}\n"
            "请在 config.py 第1部分修改 DFTB_PARAMETER_SET_DIR 路径。"
        )

    # 3. 设置环境变量
    os.environ['OMP_NUM_THREADS'] = str(config.OMP_NUM_THREADS)
    os.environ['ASE_DFTB_COMMAND'] = f'{config.DFTB_EXECUTABLE} > PREFIX.out'
    os.environ['DFTB_PREFIX'] = config.DFTB_PARAMETER_SET_DIR + '/'

    # 4. 设置 PyTorch 线程数
    torch.set_num_threads(config.TORCH_NUM_THREADS)

    # 5. 打印环境摘要
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    print("=" * 60)
    print("环境初始化完成")
    print(f"  DFTB+:      {config.DFTB_EXECUTABLE}")
    print(f"  参数集:     {config.DFTB_PARAMETER_SET_DIR}")
    print(f"  PaiNN 模型: {config.PAINN_MODEL_FILE}")
    print(f"  OMP 线程:   {config.OMP_NUM_THREADS}")
    print(f"  Torch 线程: {config.TORCH_NUM_THREADS}  (设备: {device})")
    print("=" * 60)


def create_dftb_calculator(scc_tolerance=None, label='h2o', enable_stress=False):
    """
    创建 DFTB+D3 计算器。

    参数：
        scc_tolerance  : SCC 收敛精度；默认使用 config.SCC_TOLERANCE_NORMAL。
        label          : DFTB+ 工作目录前缀。
        enable_stress  : True 时在 Analysis 块添加 CalculateStress = Yes（NPT 用）。

    返回：
        dftb_d3_calc   : DFTB3+D3(BJ) 的 DFTD3 计算器对象。
    """
    from ase.calculators.dftb import Dftb
    from ase.calculators.dftd3 import DFTD3

    if scc_tolerance is None:
        scc_tolerance = config.SCC_TOLERANCE_NORMAL

    # 构建 Analysis 块
    if enable_stress:
        analysis_block = '{\n    CalculateForces = Yes\n    CalculateStress = Yes\n}'
    else:
        analysis_block = '{\n    CalculateForces = Yes\n}'

    dftb_calc = Dftb(
        label=label,
        ParserOptions_ParserVersion=9,
        Hamiltonian_SCC='Yes',
        Hamiltonian_SCCTolerance=scc_tolerance,
        Hamiltonian_MaxSCCIterations=config.DFTB_MAX_SCC_ITERATIONS,
        Hamiltonian_ThirdOrder=config.DFTB_THIRD_ORDER,
        Hamiltonian_HCorrection=f'Damping {{ Exponent = {config.DFTB_H_CORRECTION_EXPONENT} }}',
        Hamiltonian_HubbardDerivs=f'''\u007b
    H = {config.DFTB_HUBBARD_H}
    O = {config.DFTB_HUBBARD_O}
\u007d''',
        Hamiltonian_EwaldParameter=config.DFTB_EWALD_PARAMETER,
        Hamiltonian_MaxAngularMomentum='''{
    H = "s"
    O = "p"
}''',
        Analysis=analysis_block,
        Options_WriteDetailedOut='Yes',
        Options_WriteResultsTag='Yes',
        kpts=(1, 1, 1)
    )

    dftb_d3_calc = DFTD3(
        dft=dftb_calc,
        damping=config.D3_DAMPING,
        s6=config.D3_S6,
        s8=config.D3_S8,
        a1=config.D3_A1,
        a2=config.D3_A2,
        alpha6=config.D3_ALPHA6,
    )

    return dftb_d3_calc


def create_painn_calculator(enable_stress=False):
    """
    创建 PaiNN Delta 计算器。

    参数：
        enable_stress : True 时添加 stress_key（注意：当前模型未训练应力，结果不可靠）。

    返回：
        painn_calc    : SpkCalculator 对象。
    """
    import torch
    from schnetpack.interfaces.ase_interface import SpkCalculator
    import schnetpack.transform as trn

    if not os.path.exists(config.PAINN_MODEL_FILE):
        raise FileNotFoundError(
            f"找不到 PaiNN 模型文件：{config.PAINN_MODEL_FILE}\n"
            "请在 config.py 第1部分修改 PAINN_MODEL_FILE 路径。"
        )

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    kwargs = dict(
        model_file=config.PAINN_MODEL_FILE,
        neighbor_list=trn.ASENeighborList(cutoff=config.PAINN_CUTOFF_RADIUS),
        energy_key='energy',
        force_key='forces',
        energy_unit="eV",
        position_unit="Angstrom",
        device=device,
    )

    if enable_stress:
        print("警告：enable_stress=True，当前 PaiNN 模型未训练应力数据，应力预测不可靠！")
        kwargs['stress_key'] = 'stress'

    painn_calc = SpkCalculator(**kwargs)
    return painn_calc


def create_hybrid_calculator(scc_tolerance=None, label='h2o', enable_stress=False):
    """
    创建混合计算器：DFTB3+D3(BJ) + PaiNN Delta = SumCalculator。

    参数：
        scc_tolerance : SCC 收敛精度；默认 config.SCC_TOLERANCE_NORMAL。
        label         : DFTB+ 标签。
        enable_stress : 传递给 DFTB 和 PaiNN 计算器（NPT 用）。

    返回：
        calc          : SumCalculator([dftb_d3, painn]) 对象。
    """
    from ase.calculators.mixing import SumCalculator

    if scc_tolerance is None:
        scc_tolerance = config.SCC_TOLERANCE_NORMAL

    dftb_d3 = create_dftb_calculator(
        scc_tolerance=scc_tolerance,
        label=label,
        enable_stress=enable_stress,
    )
    painn = create_painn_calculator(enable_stress=enable_stress)

    calc = SumCalculator([dftb_d3, painn])

    print(f"混合计算器初始化完成：DFTB3+D3(BJ) + PaiNN Delta")
    print(f"  SCC 精度: {scc_tolerance:.0e}  |  应力计算: {'开启' if enable_stress else '关闭'}")

    return calc
