# ==============================================================================
# calculators.py —— 共享计算器工厂
#
# 提供以下公共函数：
#   create_output_dir(...)            —— 创建输出目录
#   working_directory(path)           —— 临时切换工作目录
#   resolve_path(path)                —— 解析相对/绝对路径
#   setup_environment()               —— 检查路径、设置环境变量
#   create_dftb_calculator(...)       —— 创建 DFTB+D3 计算器
#   create_painn_calculator(...)      —— 创建 PaiNN 计算器
#   create_hybrid_calculator(...)     —— 创建混合计算器（DFTB+D3+PaiNN）
#   save_checkpoint(atoms, step, ...) —— 保存断点
#   load_checkpoint(atoms, ...)       —— 从断点恢复（同阶段续跑）
#   load_handoff_checkpoint(...)      —— 从断点接力（跨阶段接续）
#   prepare_md_start(...)             —— 统一解析 fresh/restart/handoff 启动模式
# ==============================================================================

import datetime
import os
import sys
from contextlib import contextmanager

# 将 src/ 目录加入 sys.path（simulation/ 的上级目录）
_sim_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_sim_dir)
if _src_dir not in sys.path:
    sys.path.insert(0, _src_dir)

import config
from simulation.settings import collect_environment_summary


def _build_angular_momentum(symbols):
    """根据实际元素动态生成 MaxAngularMomentum 块（3ob-3-1 约定）。"""
    mapping = {
        'H': '"s"',  'C': '"p"',  'N': '"p"',  'O': '"p"',  'S': '"d"',
        'F': '"p"',  'P': '"d"',  'Cl': '"d"', 'Br': '"d"', 'I': '"d"',
        'Na': '"p"', 'K': '"p"',  'Ca': '"p"', 'Mg': '"p"', 'Zn': '"d"',
    }
    unique = sorted(set(symbols))
    lines = '\n'.join(f'    {element} = {mapping[element]}' for element in unique if element in mapping)
    return '{\n' + lines + '\n}'


def _build_hubbard_derivs(symbols):
    """根据实际元素动态生成 HubbardDerivs 块（3ob-3-1 标准值）。"""
    values = {
        'H': config.DFTB_HUBBARD_H,   'C': config.DFTB_HUBBARD_C,
        'N': config.DFTB_HUBBARD_N,   'O': config.DFTB_HUBBARD_O,
        'S': config.DFTB_HUBBARD_S,   'F': config.DFTB_HUBBARD_F,
        'P': config.DFTB_HUBBARD_P,   'Cl': config.DFTB_HUBBARD_Cl,
        'Br': config.DFTB_HUBBARD_Br, 'I': config.DFTB_HUBBARD_I,
        'Na': config.DFTB_HUBBARD_Na, 'K': config.DFTB_HUBBARD_K,
        'Ca': config.DFTB_HUBBARD_Ca, 'Mg': config.DFTB_HUBBARD_Mg,
        'Zn': config.DFTB_HUBBARD_Zn,
    }
    unique = sorted(set(symbols))
    lines = '\n'.join(f'    {element} = {values[element]}' for element in unique if element in values)
    return '{\n' + lines + '\n}'


def create_output_dir(task_name, base_dir=None, dir_name=None, echo=True):
    """
    创建输出目录并返回其绝对路径。

    默认目录结构：<project_root>/output/YYYYMMDD/YYYYMMDD_HHMMSS_<task_name>/
    当传入 dir_name 时，直接创建 <base_dir>/<dir_name>/。
    """
    if base_dir is None:
        project_root = os.path.dirname(_src_dir)
        base_dir = os.path.join(project_root, 'output')

    if dir_name is None:
        now = datetime.datetime.now()
        date_dir = now.strftime('%Y%m%d')
        timestamp = now.strftime('%Y%m%d_%H%M%S')
        output_dir = os.path.abspath(os.path.join(base_dir, date_dir, f"{timestamp}_{task_name}"))
    else:
        output_dir = os.path.abspath(os.path.join(base_dir, dir_name))
    os.makedirs(output_dir, exist_ok=True)
    if echo:
        print(f"输出目录：{output_dir}")
    return output_dir


@contextmanager
def working_directory(path):
    """在 with 代码块中临时切换工作目录，退出时自动恢复。"""
    previous_dir = os.getcwd()
    os.makedirs(path, exist_ok=True)
    os.chdir(path)
    try:
        yield path
    finally:
        os.chdir(previous_dir)


def resolve_path(path, extra_bases=None):
    """
    解析相对/绝对路径。

    搜索顺序：绝对路径 -> 当前工作目录 -> src/ -> extra_bases。
    未找到时返回规范化后的原始路径，交由调用方报错。
    """
    if path is None:
        return None

    candidates = []
    if os.path.isabs(path):
        candidates.append(path)
    else:
        candidates.append(os.path.join(os.getcwd(), path))
        candidates.append(os.path.join(_src_dir, path))
        if extra_bases:
            candidates.extend(os.path.join(base, path) for base in extra_bases)

    for candidate in candidates:
        normalized = os.path.abspath(candidate)
        if os.path.exists(normalized):
            return normalized

    if os.path.isabs(path):
        return os.path.abspath(path)
    return os.path.abspath(os.path.join(os.getcwd(), path))


def checkpoint_basename():
    """返回 checkpoint 文件名，忽略历史配置里的旧绝对路径。"""
    checkpoint_file = getattr(config, 'CHECKPOINT_FILE', None)
    if not checkpoint_file:
        return 'checkpoint.pkl'
    return os.path.basename(checkpoint_file)


def setup_environment(echo=True):
    """
    检查必要路径是否存在，配置 ASE/DFTB+/PyTorch 运行环境，并打印环境摘要。

    调用时机：每个运行脚本的最顶部（导入之后，创建计算器之前）。
    """
    import torch

    if not os.path.isfile(config.DFTB_EXECUTABLE):
        raise FileNotFoundError(
            f"找不到 DFTB+ 可执行文件：{config.DFTB_EXECUTABLE}\n"
            "请在 config/config.py 的“路径与模型”部分修改 DFTB_EXECUTABLE。"
        )

    if not os.path.isdir(config.DFTB_PARAMETER_SET_DIR):
        raise FileNotFoundError(
            f"找不到 DFTB+ 参数集目录：{config.DFTB_PARAMETER_SET_DIR}\n"
            "请在 config/config.py 的“路径与模型”部分修改 DFTB_PARAMETER_SET_DIR。"
        )

    os.environ['OMP_NUM_THREADS'] = str(config.OMP_NUM_THREADS)
    os.environ['ASE_DFTB_COMMAND'] = f'{config.DFTB_EXECUTABLE} > PREFIX.out'
    os.environ['DFTB_PREFIX'] = config.DFTB_PARAMETER_SET_DIR + '/'

    torch.set_num_threads(config.TORCH_NUM_THREADS)

    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    environment = collect_environment_summary(torch_device=device)

    if echo:
        print("=" * 60)
        print("环境初始化完成")
        print(f"  DFTB+:      {config.DFTB_EXECUTABLE}")
        print(f"  参数集:     {config.DFTB_PARAMETER_SET_DIR}")
        print(f"  PaiNN 模型: {config.PAINN_MODEL_FILE}")
        print(f"  OMP 线程:   {config.OMP_NUM_THREADS}")
        print(f"  Torch 线程: {config.TORCH_NUM_THREADS}  (设备: {device})")
        print(f"  USE_PAINN:  {config.USE_PAINN}  |  SYSTEM_PERIODIC: {config.SYSTEM_PERIODIC}")
        print("=" * 60)

    return environment


def create_dftb_calculator(scc_tolerance=None, label='h2o', enable_stress=False, symbols=None):
    """
    创建 DFTB+D3 计算器。

    参数：
        scc_tolerance  : SCC 收敛精度；默认使用 config.SCC_TOLERANCE_NORMAL。
        label          : DFTB+ 工作目录前缀。
        enable_stress  : True 时在 Analysis 块添加 CalculateStress = Yes（NPT 用）。
        symbols        : 体系中的元素列表；默认 ['H', 'O']（水体系向后兼容）。
    """
    from ase.calculators.dftb import Dftb
    from ase.calculators.dftd3 import DFTD3

    if scc_tolerance is None:
        scc_tolerance = config.SCC_TOLERANCE_NORMAL

    if symbols is None:
        symbols = ['H', 'O']

    if enable_stress:
        analysis_block = '{\n    CalculateForces = Yes\n    CalculateStress = Yes\n}'
    else:
        analysis_block = '{\n    CalculateForces = Yes\n}'

    periodic_kwargs = {}
    if config.SYSTEM_PERIODIC:
        periodic_kwargs['Hamiltonian_EwaldParameter'] = config.DFTB_EWALD_PARAMETER
        periodic_kwargs['kpts'] = (1, 1, 1)

    # 可选 mixer 参数
    mixer_kwargs = {}
    if config.DFTB_MIXER is not None:
        mixer_kwargs['Hamiltonian_Mixer'] = config.DFTB_MIXER

    dftb_calc = Dftb(
        label=label,
        ParserOptions_ParserVersion=9,
        Hamiltonian_SCC='Yes',
        Hamiltonian_SCCTolerance=scc_tolerance,
        Hamiltonian_MaxSCCIterations=config.DFTB_MAX_SCC_ITERATIONS,
        Hamiltonian_ThirdOrderFull=config.DFTB_THIRD_ORDER_FULL,
        Hamiltonian_HCorrection=f'Damping {{ Exponent = {config.DFTB_H_CORRECTION_EXPONENT} }}',
        Hamiltonian_HubbardDerivs=_build_hubbard_derivs(symbols),
        Hamiltonian_MaxAngularMomentum=_build_angular_momentum(symbols),
        Analysis=analysis_block,
        Options_WriteDetailedOut='Yes',
        Options_WriteResultsTag='Yes',
        **mixer_kwargs,
        **periodic_kwargs,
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
    """
    import torch
    from schnetpack.interfaces.ase_interface import SpkCalculator
    import schnetpack.transform as trn

    if not os.path.exists(config.PAINN_MODEL_FILE):
        raise FileNotFoundError(
            f"找不到 PaiNN 模型文件：{config.PAINN_MODEL_FILE}\n"
            "请在 config/config.py 的“路径与模型”部分修改 PAINN_MODEL_FILE。"
        )

    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')

    kwargs = dict(
        model_file=config.PAINN_MODEL_FILE,
        neighbor_list=trn.ASENeighborList(cutoff=config.PAINN_CUTOFF_RADIUS),
        energy_key='energy',
        force_key='forces',
        energy_unit='eV',
        position_unit='Angstrom',
        device=device,
    )

    if enable_stress:
        print('警告：enable_stress=True，当前 PaiNN 模型未训练应力数据，应力预测不可靠！')
        kwargs['stress_key'] = 'stress'

    return SpkCalculator(**kwargs)


def create_hybrid_calculator(scc_tolerance=None, label='h2o', enable_stress=False, symbols=None):
    """
    创建混合计算器：DFTB3+D3(BJ) + PaiNN Delta = SumCalculator（或纯 DFTB3+D3）。
    """
    from ase.calculators.mixing import SumCalculator

    if scc_tolerance is None:
        scc_tolerance = config.SCC_TOLERANCE_NORMAL

    dftb_d3 = create_dftb_calculator(
        scc_tolerance=scc_tolerance,
        label=label,
        enable_stress=enable_stress,
        symbols=symbols,
    )

    if config.USE_PAINN:
        painn = create_painn_calculator(enable_stress=enable_stress)
        calc = SumCalculator([dftb_d3, painn])
        print('混合计算器：DFTB3+D3(BJ) + PaiNN Delta')
    else:
        calc = dftb_d3
        print('纯 DFTB3+D3(BJ) 计算器（USE_PAINN=False）')

    print(
        f"  SCC 精度: {scc_tolerance:.0e}  |  应力: {'开' if enable_stress else '关'}  |  "
        f"PBC: {'是' if config.SYSTEM_PERIODIC else '否'}"
    )
    return calc


def save_checkpoint(atoms, step, checkpoint_file):
    """保存原子位置、速度、晶胞和步数到 pickle 文件。"""
    import pickle

    state = {
        'positions': atoms.get_positions().copy(),
        'velocities': atoms.get_velocities().copy(),
        'cell': atoms.get_cell().array.copy(),
        'step': step,
    }
    with open(checkpoint_file, 'wb') as handle:
        pickle.dump(state, handle)


def load_checkpoint_state(checkpoint_file):
    """读取 checkpoint 状态字典并做最小字段校验。"""
    import pickle

    with open(checkpoint_file, 'rb') as handle:
        state = pickle.load(handle)

    required = ('positions', 'velocities', 'cell', 'step')
    missing = [key for key in required if key not in state]
    if missing:
        raise KeyError(f"checkpoint 文件缺少字段：{missing}")
    return state


def _apply_checkpoint_state(atoms, state):
    atoms.set_positions(state['positions'])
    atoms.set_velocities(state['velocities'])
    atoms.set_cell(state['cell'])


def load_checkpoint(atoms, checkpoint_file):
    """从 checkpoint 恢复原子状态，返回已完成步数。"""
    state = load_checkpoint_state(checkpoint_file)
    _apply_checkpoint_state(atoms, state)
    return int(state['step'])


def load_handoff_checkpoint(atoms, checkpoint_file):
    """从上游 checkpoint 恢复原子状态，返回上游阶段已完成步数。"""
    state = load_checkpoint_state(checkpoint_file)
    _apply_checkpoint_state(atoms, state)
    return int(state['step'])


def prepare_md_start(atoms, restart_from=None, handoff_from=None):
    """
    统一处理 MD 阶段的 fresh/restart/handoff 启动模式。

    restart_from:
        同一阶段续跑，恢复状态并继承已完成步数。
    handoff_from:
        跨阶段接力，恢复状态但当前阶段从第 0 步开始计数。
    """
    if restart_from and handoff_from:
        raise ValueError('restart_from 和 handoff_from 不能同时设置。')

    if restart_from:
        restart_step = load_checkpoint(atoms, restart_from)
        return {
            'start_mode': 'restart',
            'restart_step': restart_step,
            'handoff_source_step': None,
            'source_checkpoint': restart_from,
        }

    if handoff_from:
        handoff_source_step = load_handoff_checkpoint(atoms, handoff_from)
        return {
            'start_mode': 'handoff',
            'restart_step': 0,
            'handoff_source_step': handoff_source_step,
            'source_checkpoint': handoff_from,
        }

    return {
        'start_mode': 'fresh',
        'restart_step': 0,
        'handoff_source_step': None,
        'source_checkpoint': None,
    }
