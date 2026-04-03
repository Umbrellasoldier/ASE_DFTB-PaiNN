"""
run_workflow.py —— 统一工作流入口

默认工作流：minimize -> nve -> nvt
可选阶段：npt（需在 WORKFLOW_STAGES 中显式加入）

运行方式：
    cd /home/caoxiangyu/delta_painn_lammps/ase_painn/src/
    python simulation/run_workflow.py
    python simulation/run_workflow.py --resume-dir /path/to/output/YYYYMMDD/YYYYMMDD_HHMMSS_workflow
"""

import argparse
import json
import os
import sys
import time
from datetime import datetime

_sim_dir = os.path.dirname(os.path.abspath(__file__))
_src_dir = os.path.dirname(_sim_dir)
sys.path.insert(0, _src_dir)

import config
from analysis.analyze import analyze_npt, analyze_nve, analyze_nvt
from simulation.calculators import checkpoint_basename, create_output_dir, setup_environment
from simulation.settings import describe_exception, initialize_settings_snapshot, load_settings_snapshot, update_settings_snapshot
from simulation.run_minimize import run_minimize_stage
from simulation.run_ts import run_ts_stage
from simulation.run_freq import run_freq_stage
from simulation.run_irc import run_irc_stage
from simulation.run_npt import run_npt_stage
from simulation.run_nve import run_nve_stage
from simulation.run_nvt import run_nvt_stage

_STAGE_ORDER = ['minimize', 'ts', 'freq', 'irc', 'nve', 'nvt', 'npt']
_STATUS_FILE_NAME = 'workflow_status.json'
_STAGE_RUNNERS = {
    'minimize': run_minimize_stage,
    'ts': run_ts_stage,
    'freq': run_freq_stage,
    'irc': run_irc_stage,
    'nve': run_nve_stage,
    'nvt': run_nvt_stage,
    'npt': run_npt_stage,
}
_STAGE_DEFAULT_INPUTS = {
    'minimize': lambda: config.MINIMIZE_INPUT_STRUCTURE,
    'ts': lambda: config.TS_INPUT_STRUCTURE,
    'freq': lambda: config.FREQ_INPUT_STRUCTURE,
    'irc': lambda: config.IRC_INPUT_STRUCTURE,
    'nve': lambda: config.NVE_INPUT_STRUCTURE,
    'nvt': lambda: config.NVT_INPUT_STRUCTURE,
    'npt': lambda: config.NPT_INPUT_STRUCTURE,
}


def _now_iso():
    return datetime.now().isoformat(timespec='seconds')


def _status_file(workflow_dir):
    return os.path.join(workflow_dir, _STATUS_FILE_NAME)


def _stage_dir_name(index, stage):
    return f'{index:02d}_{stage}'


def _validate_stages(stages):
    if not stages:
        raise ValueError('WORKFLOW_STAGES 不能为空。')
    if len(set(stages)) != len(stages):
        raise ValueError(f'WORKFLOW_STAGES 不能包含重复阶段：{stages}')
    unknown = [stage for stage in stages if stage not in _STAGE_ORDER]
    if unknown:
        raise ValueError(f'WORKFLOW_STAGES 包含未知阶段：{unknown}')
    indices = [_STAGE_ORDER.index(stage) for stage in stages]
    if indices != sorted(indices):
        raise ValueError(f'WORKFLOW_STAGES 必须遵循顺序 {_STAGE_ORDER}，当前为 {stages}')
    return stages


def _load_status(status_path):
    with open(status_path, 'r', encoding='utf-8') as handle:
        return json.load(handle)


def _save_status(status_path, status):
    status['updated_at'] = _now_iso()
    with open(status_path, 'w', encoding='utf-8') as handle:
        json.dump(status, handle, indent=2, ensure_ascii=False)


def _initial_status(workflow_dir, stages):
    stage_records = {}
    for index, stage in enumerate(stages, start=1):
        stage_records[stage] = {
            'index': index,
            'directory': os.path.join(workflow_dir, _stage_dir_name(index, stage)),
            'status': 'pending',
            'start_mode': None,
            'result': None,
            'analysis': None,
            'gate': None,
            'error': None,
            'started_at': None,
            'completed_at': None,
        }

    timestamp = _now_iso()
    return {
        'workflow_dir': workflow_dir,
        'workflow_name': config.WORKFLOW_ROOT_NAME,
        'created_at': timestamp,
        'updated_at': timestamp,
        'completed': False,
        'current_stage': None,
        'stage_order': stages,
        'stages': stage_records,
    }


def _load_or_init_status(workflow_dir, stages):
    status_path = _status_file(workflow_dir)
    if os.path.isfile(status_path):
        status = _load_status(status_path)
        existing = status.get('stage_order', [])
        if existing != stages:
            raise ValueError(
                f'恢复工作流时发现阶段列表不一致：状态文件为 {existing}，当前配置为 {stages}'
            )
        return status
    status = _initial_status(workflow_dir, stages)
    _save_status(status_path, status)
    return status


def _prepare_workflow_dir(resume_dir=None, resume=True):
    if resume and resume_dir:
        workflow_dir = os.path.abspath(resume_dir)
        if not os.path.isdir(workflow_dir):
            raise FileNotFoundError(f'指定的恢复目录不存在：{workflow_dir}')
        status_path = _status_file(workflow_dir)
        if not os.path.isfile(status_path):
            raise FileNotFoundError(f'恢复目录中未找到状态文件：{status_path}')
        return workflow_dir
    return create_output_dir(config.WORKFLOW_ROOT_NAME)


def _analysis_output_dir(stage_dir):
    return os.path.join(stage_dir, 'analysis')


def _default_input_for(stage):
    return _STAGE_DEFAULT_INPUTS[stage]()


def _default_checkpoint_for(stage_dir):
    return os.path.join(stage_dir, checkpoint_basename())


def _workflow_snapshot_outputs(status_path, status):
    return {
        'workflow_status_file': status_path,
        'stage_directories': {stage: info['directory'] for stage, info in status['stages'].items()},
        'stage_statuses': {stage: info['status'] for stage, info in status['stages'].items()},
        'stage_start_modes': {stage: info.get('start_mode') for stage, info in status['stages'].items()},
        'stage_checkpoint_files': {stage: (info.get('result') or {}).get('checkpoint_file') for stage, info in status['stages'].items()},
        'completed_stages': [stage for stage, info in status['stages'].items() if info['status'] == 'completed'],
        'failed_stages': [stage for stage, info in status['stages'].items() if info['status'] == 'failed'],
    }


def _run_stage_analysis(stage, stage_result):
    if stage in ('minimize', 'ts', 'freq', 'irc'):
        return None

    log_file = stage_result.get('log_file')
    if not log_file:
        return None

    analysis_dir = _analysis_output_dir(stage_result['output_dir'])
    generate_plots = bool(config.WORKFLOW_ENABLE_ANALYSIS)
    skip = config.ANALYZE_SKIP_STEPS

    if stage == 'nve':
        return analyze_nve(log_file, skip, output_dir=analysis_dir, generate_plots=generate_plots)
    if stage == 'nvt':
        return analyze_nvt(log_file, skip, output_dir=analysis_dir, generate_plots=generate_plots)
    if stage == 'npt':
        return analyze_npt(log_file, skip, output_dir=analysis_dir, generate_plots=generate_plots)
    return None


def _evaluate_gate(stage, stage_result, analysis_result):
    if stage == 'ts':
        curvature = stage_result.get('curvature', 0.0)
        converged = bool(stage_result.get('converged', False))
        structure_file = stage_result.get('structure_file')
        structure_exists = bool(structure_file) and os.path.isfile(structure_file)
        require_negative = config.WORKFLOW_TS_REQUIRE_NEGATIVE_CURVATURE
        passed = converged and structure_exists and (curvature < 0 if require_negative else True)
        if not converged:
            reason = f'TS 搜索未收敛（达到最大步数），曲率 = {curvature:.6f}'
        elif not structure_exists:
            reason = '未找到 TS 输出结构文件。'
        elif require_negative and curvature >= 0:
            reason = f'曲率 {curvature:.6f} >= 0，非一阶鞍点（可能收敛到极小或肩点）'
        else:
            reason = f'TS 收敛，曲率 = {curvature:.6f}（一阶鞍点）'
        return {
            'passed': passed,
            'criterion': f'收敛 + 输出结构存在{" + 曲率 < 0" if require_negative else ""}',
            'observed': {'curvature': curvature, 'converged': converged},
            'reason': reason,
        }

    if stage == 'freq':
        n_imag = stage_result.get('n_imaginary_modes', 0)
        max_imag = config.WORKFLOW_FREQ_MAX_IMAGINARY_MODES
        passed = n_imag <= max_imag
        return {
            'passed': passed,
            'criterion': f'n_imaginary_modes <= {max_imag}',
            'observed': n_imag,
            'reason': (
                f'虚频数 {n_imag}，阈值 ≤ {max_imag}，通过'
                if passed else
                f'虚频数 {n_imag} > {max_imag}，结构可能未充分优化或为过渡态'
            ),
        }

    if stage == 'irc':
        fwd_conv = bool(stage_result.get('forward_converged', False))
        rev_conv = bool(stage_result.get('reverse_converged', False))
        require_both = config.WORKFLOW_IRC_REQUIRE_BOTH_DIRECTIONS
        structure_file = stage_result.get('structure_file')
        structure_exists = bool(structure_file) and os.path.isfile(structure_file)

        if require_both:
            passed = fwd_conv and rev_conv and structure_exists
        else:
            passed = (fwd_conv or rev_conv) and structure_exists

        directions_desc = '双向均收敛' if (fwd_conv and rev_conv) else (
            '正向已收敛' if fwd_conv else ('反向已收敛' if rev_conv else '双向均未收敛')
        )
        if not structure_exists:
            reason = '未找到 IRC 交接终点结构文件。'
        elif require_both and not (fwd_conv and rev_conv):
            reason = f'IRC 追踪未完全收敛（{directions_desc}），要求双向均收敛。'
        else:
            fwd_barrier = stage_result.get('energy_barrier_forward_eV', float('nan'))
            rev_barrier = stage_result.get('energy_barrier_reverse_eV', float('nan'))
            reason = (
                f'IRC 完成（{directions_desc}），'
                f'正向能垒 {fwd_barrier:.4f} eV，反向能垒 {rev_barrier:.4f} eV'
            )
        return {
            'passed': passed,
            'criterion': f'结构存在 + {"双向均收敛" if require_both else "至少一向收敛"}',
            'observed': {'forward_converged': fwd_conv, 'reverse_converged': rev_conv},
            'reason': reason,
        }

    if stage == 'minimize':
        structure_file = stage_result.get('structure_file')
        passed = bool(stage_result.get('success')) and bool(structure_file) and os.path.isfile(structure_file)
        reason = f'输出结构存在：{structure_file}' if passed else '未找到优化后的结构文件。'
        return {
            'passed': passed,
            'criterion': '优化成功且输出结构存在',
            'observed': structure_file,
            'reason': reason,
        }

    if stage == 'nve':
        r_value = analysis_result['r']
        passed = r_value < config.WORKFLOW_NVE_MAX_R
        return {
            'passed': passed,
            'criterion': f'R < {config.WORKFLOW_NVE_MAX_R:.1e}',
            'observed': r_value,
            'reason': f"R = {r_value:.5f}",
        }

    if stage == 'nvt':
        temp_mean = analysis_result['temp_mean']
        deviation = analysis_result['temp_deviation_ratio']
        passed = deviation <= config.WORKFLOW_NVT_MAX_TEMP_DEVIATION_RATIO
        return {
            'passed': passed,
            'criterion': f'平均温度偏差 <= {config.WORKFLOW_NVT_MAX_TEMP_DEVIATION_RATIO:.0%}',
            'observed': temp_mean,
            'reason': f"T_avg = {temp_mean:.2f} K，偏差 = {deviation:.2%}",
        }

    if stage == 'npt':
        temp_mean = analysis_result['temp_mean']
        pressure_mean = analysis_result['pressure_mean']
        temp_deviation = analysis_result['temp_deviation_ratio']
        pressure_deviation = analysis_result['pressure_deviation_ratio']
        passed = (
            temp_deviation <= config.WORKFLOW_NPT_MAX_TEMP_DEVIATION_RATIO
            and pressure_deviation <= config.WORKFLOW_NPT_MAX_PRESSURE_DEVIATION_RATIO
        )
        return {
            'passed': passed,
            'criterion': (
                f'平均温度偏差 <= {config.WORKFLOW_NPT_MAX_TEMP_DEVIATION_RATIO:.0%} 且 '
                f'平均压强偏差 <= {config.WORKFLOW_NPT_MAX_PRESSURE_DEVIATION_RATIO:.0%}'
            ),
            'observed': {
                'temp_mean': temp_mean,
                'pressure_mean': pressure_mean,
            },
            'reason': (
                f'T_avg = {temp_mean:.2f} K（偏差 {temp_deviation:.2%}），'
                f'P_avg = {pressure_mean:.2f} bar（偏差 {pressure_deviation:.2%}）'
            ),
        }

    raise ValueError(f'未知阶段：{stage}')


def _stage_input(stage, previous_structure):
    if previous_structure and os.path.isfile(previous_structure):
        return previous_structure
    return _default_input_for(stage)


def _completed_structure(stage_info):
    result = stage_info.get('result') or {}
    structure_file = result.get('structure_file')
    if structure_file and os.path.isfile(structure_file):
        return structure_file
    return None


def _completed_checkpoint(stage_info):
    result = stage_info.get('result') or {}
    checkpoint_file = result.get('checkpoint_file')
    if checkpoint_file and os.path.isfile(checkpoint_file):
        return checkpoint_file
    return None


def _prepare_irc_runtime_inputs(status):
    original_eigenmode = config.IRC_EIGENMODE_FILE
    original_freq_cache = config.IRC_FREQ_CACHE_DIR

    ts_info = status['stages'].get('ts') or {}
    ts_result = ts_info.get('result') or {}
    ts_eigenmode = ts_result.get('eigenmode_log_file')
    if ts_eigenmode and os.path.isfile(ts_eigenmode) and not config.IRC_EIGENMODE_FILE:
        config.IRC_EIGENMODE_FILE = ts_eigenmode
        print(f'  IRC 本征模：自动使用 ts 阶段输出 <- {ts_eigenmode}')

    freq_info = status['stages'].get('freq') or {}
    freq_result = freq_info.get('result') or {}
    freq_output_dir = freq_result.get('output_dir')
    if freq_output_dir and os.path.isdir(freq_output_dir) and not config.IRC_FREQ_CACHE_DIR:
        config.IRC_FREQ_CACHE_DIR = freq_output_dir
        print(f'  IRC Hessian 缓存：自动使用 freq 阶段输出 <- {freq_output_dir}')

    return original_eigenmode, original_freq_cache


def _resolve_stage_start(stage, checkpoint_file, resume_enabled, previous_stage, previous_structure, previous_checkpoint):
    if stage in ('minimize', 'ts', 'freq', 'irc'):
        return {'restart_from': None, 'handoff_from': None, 'start_mode': 'fresh'}

    restart_from = checkpoint_file if resume_enabled and os.path.isfile(checkpoint_file) else None
    if restart_from:
        return {'restart_from': restart_from, 'handoff_from': None, 'start_mode': 'restart'}

    if previous_stage and previous_stage != 'minimize' and previous_structure:
        if not previous_checkpoint or not os.path.isfile(previous_checkpoint):
            raise FileNotFoundError(
                f"阶段 {stage} 需要从上游阶段 {previous_stage} 的最终 checkpoint 接力，但未找到文件：{previous_checkpoint}"
            )
        return {'restart_from': None, 'handoff_from': previous_checkpoint, 'start_mode': 'handoff'}

    return {'restart_from': None, 'handoff_from': None, 'start_mode': 'fresh'}


def _run_stage(stage, input_file, stage_dir, checkpoint_file, restart_from, handoff_from, environment):
    if stage in ('minimize', 'ts', 'freq', 'irc'):
        return _STAGE_RUNNERS[stage](
            input_file=input_file,
            output_dir=stage_dir,
            show_guidance=False,
            environment=environment,
        )
    return _STAGE_RUNNERS[stage](
        input_file=input_file,
        output_dir=stage_dir,
        restart_from=restart_from,
        handoff_from=handoff_from,
        checkpoint_file=checkpoint_file,
        show_guidance=False,
        environment=environment,
    )


def run_workflow(resume_dir=None, resume=None, environment=None):
    environment = environment or setup_environment(echo=False)
    workflow_started = time.time()
    stages = _validate_stages(list(config.WORKFLOW_STAGES))
    resume_enabled = config.WORKFLOW_RESUME if resume is None else resume
    workflow_dir = _prepare_workflow_dir(resume_dir=resume_dir, resume=resume_enabled)
    status = _load_or_init_status(workflow_dir, stages)
    status_path = _status_file(workflow_dir)
    snapshot_task_config = {
        'stages': stages,
        'resume_enabled': resume_enabled,
        'stop_on_failure': config.WORKFLOW_STOP_ON_FAILURE,
        'enable_analysis': config.WORKFLOW_ENABLE_ANALYSIS,
        'nve_max_r': config.WORKFLOW_NVE_MAX_R,
        'nvt_max_temp_deviation_ratio': config.WORKFLOW_NVT_MAX_TEMP_DEVIATION_RATIO,
        'npt_max_temp_deviation_ratio': config.WORKFLOW_NPT_MAX_TEMP_DEVIATION_RATIO,
        'npt_max_pressure_deviation_ratio': config.WORKFLOW_NPT_MAX_PRESSURE_DEVIATION_RATIO,
    }
    snapshot_inputs = {
        'resume_dir': resume_dir,
        'configured_resume_dir': config.WORKFLOW_RESUME_DIRECTORY,
    }
    snapshot_outputs = _workflow_snapshot_outputs(status_path, status)
    if load_settings_snapshot(workflow_dir):
        update_settings_snapshot(
            workflow_dir,
            environment=environment,
            task_config=snapshot_task_config,
            inputs=snapshot_inputs,
            outputs=snapshot_outputs,
            status={
                'state': 'running',
                'current_stage': status.get('current_stage'),
                'completed': status.get('completed', False),
                'completed_at': None,
                'error': None,
            },
            metadata={'task_name': 'workflow', 'source': 'workflow'},
        )
    else:
        initialize_settings_snapshot(
            output_dir=workflow_dir,
            task_name='workflow',
            environment=environment,
            task_config=snapshot_task_config,
            inputs=snapshot_inputs,
            outputs=snapshot_outputs,
            status={
                'state': 'running',
                'current_stage': status.get('current_stage'),
                'completed': status.get('completed', False),
            },
            metadata={'source': 'workflow'},
        )

    print('=' * 60)
    print('工作流配置')
    print(f'  工作流目录: {workflow_dir}')
    print(f'  阶段顺序:   {" -> ".join(stages)}')
    print(f'  自动分析:   {config.WORKFLOW_ENABLE_ANALYSIS}')
    print(f'  断点续跑:   {resume_enabled}')
    print(f'  失败即停:   {config.WORKFLOW_STOP_ON_FAILURE}')
    print('=' * 60)

    previous_stage = None
    previous_structure = None
    previous_checkpoint = None
    for stage in stages:
        stage_info = status['stages'][stage]
        if stage_info['status'] == 'completed':
            structure_file = _completed_structure(stage_info)
            if structure_file:
                previous_structure = structure_file
                previous_checkpoint = _completed_checkpoint(stage_info)
                previous_stage = stage
                print(f'[SKIP] {stage} 已完成：{stage_info["directory"]}')
                update_settings_snapshot(
                    workflow_dir,
                    outputs=_workflow_snapshot_outputs(status_path, status),
                    status={
                        'state': 'running',
                        'current_stage': None,
                        'completed': status.get('completed', False),
                    },
                )
                continue
            if stage in ('freq',):
                # freq 无 structure_file 属于正常，直接接受跳过
                print(f'[SKIP] {stage} 已完成：{stage_info["directory"]}')
                update_settings_snapshot(
                    workflow_dir,
                    outputs=_workflow_snapshot_outputs(status_path, status),
                    status={
                        'state': 'running',
                        'current_stage': None,
                        'completed': status.get('completed', False),
                    },
                )
                continue
            stage_info['status'] = 'pending'
            stage_info['error'] = '状态文件显示已完成，但输出结构缺失，已重置为 pending。'

    _save_status(status_path, status)

    for stage in stages:
        stage_info = status['stages'][stage]
        if stage_info['status'] == 'completed':
            completed_structure = _completed_structure(stage_info)
            if completed_structure:
                previous_structure = completed_structure
                previous_checkpoint = _completed_checkpoint(stage_info)
                previous_stage = stage
            continue

        stage_dir = stage_info['directory']
        os.makedirs(stage_dir, exist_ok=True)
        checkpoint_file = _default_checkpoint_for(stage_dir)
        input_file = _stage_input(stage, previous_structure)
        irc_runtime_inputs = None
        if stage == 'irc':
            irc_runtime_inputs = _prepare_irc_runtime_inputs(status)

        stage_start = _resolve_stage_start(
            stage=stage,
            checkpoint_file=checkpoint_file,
            resume_enabled=resume_enabled,
            previous_stage=previous_stage,
            previous_structure=previous_structure,
            previous_checkpoint=previous_checkpoint,
        )
        restart_from = stage_start['restart_from']
        handoff_from = stage_start['handoff_from']
        launch_mode = stage_start['start_mode']

        print(f'\n[RUN] {stage} -> {stage_dir}')
        if restart_from:
            print(f'  启动模式: restart <- {restart_from}')
        elif handoff_from:
            print(f'  启动模式: handoff <- {handoff_from}')
        stage_info['status'] = 'running'
        stage_info['started_at'] = _now_iso()
        stage_info['completed_at'] = None
        stage_info['error'] = None
        stage_info['result'] = None
        stage_info['analysis'] = None
        stage_info['gate'] = None
        stage_info['start_mode'] = launch_mode
        status['current_stage'] = stage
        _save_status(status_path, status)
        update_settings_snapshot(
            workflow_dir,
            outputs=_workflow_snapshot_outputs(status_path, status),
            status={
                'state': 'running',
                'current_stage': stage,
                'completed': False,
            },
        )

        try:
            stage_result = _run_stage(
                stage,
                input_file,
                stage_dir,
                checkpoint_file,
                restart_from,
                handoff_from,
                environment,
            )
            analysis_result = _run_stage_analysis(stage, stage_result)
            gate_result = _evaluate_gate(stage, stage_result, analysis_result)

            stage_result['analysis'] = analysis_result
            stage_result['gate'] = gate_result
            stage_info['result'] = stage_result
            stage_info['analysis'] = analysis_result
            stage_info['gate'] = gate_result
            stage_info['completed_at'] = _now_iso()
            stage_info['status'] = 'completed' if gate_result['passed'] else 'failed'
            _save_status(status_path, status)
            update_settings_snapshot(
                stage_dir,
                outputs={
                    'analysis_output_dir': analysis_result.get('output_dir') if analysis_result else None,
                    'analysis': analysis_result,
                    'gate': gate_result,
                    'workflow_stage_directory': stage_dir,
                    'workflow_checkpoint_file': checkpoint_file,
                },
                status={
                    'state': 'completed' if gate_result['passed'] else 'failed',
                    'completed_at': stage_info['completed_at'],
                    'workflow_gate_passed': gate_result['passed'],
                    'workflow_gate_reason': gate_result['reason'],
                    'workflow_error': None,
                },
            )
            update_settings_snapshot(
                workflow_dir,
                outputs=_workflow_snapshot_outputs(status_path, status),
                status={
                    'state': 'running',
                    'current_stage': stage if not gate_result['passed'] and config.WORKFLOW_STOP_ON_FAILURE else None,
                    'completed': False,
                },
            )

            if not gate_result['passed']:
                message = f"阶段 {stage} 未通过门控：{gate_result['reason']}"
                if config.WORKFLOW_STOP_ON_FAILURE:
                    update_settings_snapshot(
                        workflow_dir,
                        outputs=_workflow_snapshot_outputs(status_path, status),
                        status={
                            'state': 'failed',
                            'current_stage': stage,
                            'completed': False,
                            'elapsed_seconds': round(time.time() - workflow_started, 6),
                            'error': message,
                        },
                    )
                    raise RuntimeError(message)
                print(f'[FAIL] {message}')
                continue

            if stage_result.get('structure_file'):
                previous_stage = stage
                previous_structure = stage_result['structure_file']
                previous_checkpoint = stage_result.get('checkpoint_file')
            print(f'[PASS] {stage}: {gate_result["reason"]}')
        except Exception as exc:
            error_message = describe_exception(exc)
            stage_info['status'] = 'failed'
            stage_info['completed_at'] = _now_iso()
            stage_info['error'] = error_message
            _save_status(status_path, status)
            update_settings_snapshot(
                stage_dir,
                outputs={
                    'workflow_stage_directory': stage_dir,
                    'workflow_checkpoint_file': checkpoint_file,
                },
                status={
                    'state': 'failed',
                    'completed_at': stage_info['completed_at'],
                    'workflow_error': error_message,
                },
            )
            if config.WORKFLOW_STOP_ON_FAILURE:
                status['current_stage'] = stage
                _save_status(status_path, status)
                update_settings_snapshot(
                    workflow_dir,
                    outputs=_workflow_snapshot_outputs(status_path, status),
                    status={
                        'state': 'failed',
                        'current_stage': stage,
                        'completed': False,
                        'elapsed_seconds': round(time.time() - workflow_started, 6),
                        'error': error_message,
                    },
                )
                raise
            print(f'[FAIL] {stage}: {error_message}')
            status['current_stage'] = None
            _save_status(status_path, status)
            update_settings_snapshot(
                workflow_dir,
                outputs=_workflow_snapshot_outputs(status_path, status),
                status={
                    'state': 'running',
                    'current_stage': None,
                    'completed': False,
                    'error': None,
                },
            )
            continue
        finally:
            if irc_runtime_inputs is not None:
                config.IRC_EIGENMODE_FILE, config.IRC_FREQ_CACHE_DIR = irc_runtime_inputs

    status['completed'] = all(status['stages'][stage]['status'] == 'completed' for stage in stages)
    status['current_stage'] = None
    _save_status(status_path, status)
    update_settings_snapshot(
        workflow_dir,
        outputs=_workflow_snapshot_outputs(status_path, status),
        status={
            'state': 'completed' if status['completed'] else 'failed',
            'current_stage': None,
            'completed': status['completed'],
            'completed_at': _now_iso(),
            'elapsed_seconds': round(time.time() - workflow_started, 6),
            'error': None if status['completed'] else '存在失败阶段，请查看 workflow_status.json',
        },
    )

    print('\n' + '=' * 60)
    print('工作流完成' if status['completed'] else '工作流结束（存在失败阶段）')
    print(f'状态文件：{status_path}')
    print('=' * 60)
    return status


def main():
    parser = argparse.ArgumentParser(description='统一工作流入口：minimize -> nve -> nvt -> [npt]')
    parser.add_argument(
        '--resume-dir',
        default=None,
        help='已有 workflow 根目录（例如 output/YYYYMMDD/YYYYMMDD_HHMMSS_workflow）；提供后从其中的 workflow_status.json 续跑',
    )
    parser.add_argument('--no-resume', action='store_true', help='忽略 WORKFLOW_RESUME，强制从新工作流开始')
    args = parser.parse_args()

    try:
        environment = setup_environment()
        run_workflow(
            resume_dir=args.resume_dir or config.WORKFLOW_RESUME_DIRECTORY,
            resume=not args.no_resume,
            environment=environment,
        )
    except Exception as exc:
        print(f'工作流失败：{exc}')
        if args.resume_dir or config.WORKFLOW_RESUME_DIRECTORY:
            print(f'可检查状态文件：{_status_file(os.path.abspath(args.resume_dir or config.WORKFLOW_RESUME_DIRECTORY))}')
        sys.exit(1)


if __name__ == '__main__':
    main()
