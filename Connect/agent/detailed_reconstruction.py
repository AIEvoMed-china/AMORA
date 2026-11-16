"""Restore readable records from saved evidence; never run scientific tools."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Mapping

from .detailed_record import DetailedRecorder, material_role, relative_path


LIMITATION = '历史任务没有启动详细记录器；本报告从已保存的日志、参数和阶段材料重建。未保存的内部事件、逐步起止时间和材料无法追补，本次未重新运行分析。'


def load(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def compact(value):
    """Keep factual metadata readable; original JSON/tables retain full values."""
    if isinstance(value, Mapping):
        if len(value) > 80:
            return {'entry_count': len(value), 'preview': {str(k): compact(v) for k, v in list(value.items())[:8]}, 'full_values': '见已链接的原始 JSON/表格'}
        return {str(k): compact(v) for k, v in value.items() if not str(k).startswith('_')}
    if isinstance(value, list):
        if len(value) > 32:
            return {'item_count': len(value), 'preview': [compact(v) for v in value[:8]], 'full_values': '见已链接的原始 JSON/表格'}
        return [compact(v) for v in value]
    return value


def inside(root, name):
    path = (root / str(name)).resolve()
    if not path.is_relative_to(root):
        raise ValueError('Saved stage path escapes its task root: ' + str(name))
    return path


def stage_role(name, path, kind):
    if kind != 'table':
        return kind or 'saved_evidence'
    role = material_role(path)
    if role != 'tool_output':
        return role
    if name.endswith(('model_inputs', 'effective_inputs')):
        return 'model_input'
    return 'intermediate_table'


def reconstruct_saved_evidence(task_dir, *, output_root=None, request=''):
    source = Path(task_dir).resolve()
    destination = Path(output_root).resolve() if output_root else source
    summary_file = source / '04_parameters/task_summary.json'
    if not summary_file.is_file():
        summary_file = source / 'task_summary.json'
    if not summary_file.is_file():
        raise FileNotFoundError('No saved task_summary.json is available: ' + str(source))
    summary = load(summary_file)
    request_file = source / '04_parameters/request.json'
    original_request = load(request_file).get('user_request', '') if request_file.is_file() else ''
    original_request = original_request or (summary.get('reproducibility') or {}).get('user_request', '')
    recorder = DetailedRecorder(destination, request or original_request or '根据原始任务记录补充报告', question_id=summary.get('task_id') or source.name)
    recorder.record['reconstruction'] = {'source': str(source), 'summary_file': str(summary_file), 'limitation': LIMITATION, 'analysis_rerun': False, 'original_request': original_request}
    recorder.record['understanding'] = compact(summary.get('analysis_spec') or {})
    method = summary.get('method') or '见原始任务参数'
    manifest_file = source / '05_reports/artifact_manifest.json'
    manifest = load(manifest_file) if manifest_file.is_file() else {}
    stages = manifest.get('steps') or []
    recorder.plan(summary.get('plan') or {'summary': '从原始科学阶段的材料清单重建步骤，保留实际方法：' + str(method), 'steps': [{'id': item['id'], 'tool': 'saved_scientific_stage', 'goal': item.get('name') or item['id']} for item in stages]})
    recorder.record['historical_analysis_status'] = summary.get('status')
    recorder.record['historical_method'] = method
    entries = manifest.get('artifacts') or []
    saved_events = []
    journal = source / '06_logs/steps.jsonl'
    if journal.is_file():
        for line in journal.read_text(encoding='utf-8-sig').splitlines():
            try:
                saved_events.append(json.loads(line))
            except ValueError:
                recorder.errors.append('原始阶段日志存在无法解析的行。')
    for item in stages:
        step = recorder.start_step('saved_scientific_stage', goal=item.get('name') or item['id'], planned_id=item['id'], reasoning='依据该阶段的原始 stage.json 和材料清单恢复实际方法、参数与结果。')
        step['record_origin'] = 'reconstructed_from_saved_stage；本步起止时间指报告重建，历史事件时间另外列出'
        step['summary'] = {'historical_status': item.get('status'), 'method': method}
        stage_files = [entry for entry in entries if entry.get('step') == item['id']]
        stage_record = item.get('record') or next((e['path'] for e in stage_files if e.get('kind') == 'stage_record'), '')
        if stage_record:
            path = inside(source, stage_record)
            if path.is_file():
                metadata = load(path)
                recorder.parameters(step, compact(metadata), source='saved_stage_json')
                recorder.decision('采用原始阶段记录中的实际配置；未重新选择或改变统计方法和阈值。', evidence={'method': method, 'stage_record': str(path)})
            else:
                step['material_gaps'].append('原始阶段记录文件缺失：' + stage_record)
        for entry in stage_files:
            path = inside(source, entry['path'])
            artifact = recorder.artifact(path, role=stage_role(item.get('name') or '', path, entry.get('kind')), rows=entry.get('rows'), columns=compact(entry.get('columns') or []), historical_step_id=item['id'])
            if artifact and entry.get('sha256') and artifact['sha256'] != entry['sha256']:
                step['material_gaps'].append('材料 SHA256 与原始清单不一致：' + entry['path'])
        for event in saved_events:
            if event.get('stage') == item['id']:
                recorder.process(step, '历史已保存事件：' + str(event.get('time') or event.get('timestamp') or '') + ' ' + str(event.get('event') or ''))
        recorder.finish_step(step, 'reconstructed', {'message': f'已恢复 {len(stage_files)} 个原始材料索引；历史状态 {item.get("status")}。'})
    if not stages:
        for old in summary.get('results') or []:
            specification = old.get('step') or {}
            tool = old.get('tool') or specification.get('tool') or 'saved_result'
            step = recorder.start_step(tool, goal=old.get('goal') or tool, requested=specification.get('args'), planned_id=str(old.get('step_id') or ''))
            step['record_origin'] = 'reconstructed_from_saved_result；本步起止时间指报告重建'
            old_result = old.get('result') or {}
            recorder.tool_result(step, {k: compact(v) if k not in {'files', 'state_updates'} else v for k, v in old_result.items() if k in {'status', 'message', 'data', 'files', 'state_updates', 'unmet_items'}}, specification.get('args'))
            step['summary']['historical_timing'] = old_result.get('timing') or {}
            recorder.finish_step(step, old_result.get('status', 'completed'), old_result)
    context_step = recorder.start_step('saved_run_context', goal='原始任务、方法参数、运行日志和最终答案')
    context_step['record_origin'] = 'reconstructed_from_saved_context'
    for relative in ('04_parameters/task_summary.json', '04_parameters/request.json', '04_parameters/analysis_spec.json', '04_parameters/effective_parameters.json', '04_parameters/ai_reproducibility.json', '01_inputs/question.txt', '01_inputs/input_manifest.json', '02_results/answer.txt', '05_reports/artifact_manifest.json', '05_reports/analysis_report.md', '06_logs/run_log.txt', '06_logs/run_timing.json', '06_logs/steps.jsonl'):
        path = source / relative
        if path.is_file():
            recorder.artifact(path, role='saved_context', consumed=True)
    recorder.parameters(context_step, {'method': method, 'answer': summary.get('answer'), 'elapsed_seconds': summary.get('elapsed_seconds'), 'limitations': compact(summary.get('limitations') or [])}, source='saved_task_summary')
    recorder.finish_step(context_step, 'reconstructed', {'message': '原始答案和参数保持其已保存的值。'})
    children = source / '07_tasks'
    if children.is_dir():
        for child in sorted(children.iterdir()):
            if child.is_dir() and (child / '04_parameters/task_summary.json').is_file():
                child_destination = destination / '07_tasks' / child.name if destination != source else child
                result = reconstruct_saved_evidence(child, output_root=child_destination, request=request)
                recorder.record['child_reports'].append({'question_id': child.name, 'path': relative_path(result['detailed_report_path'], destination), 'status': result['detail_record_status']})
    recorder.errors.extend(manifest.get('errors') or [])
    recorder.errors.append('Legacy run: ' + LIMITATION)
    result = recorder.finalize({k: compact(summary[k]) for k in ('status', 'answer', 'completion', 'limitations', 'cache_source') if k in summary})
    return {'status': 'completed', 'message': '已从原始阶段材料补充详细报告，本次没有重新运行分析。', 'files': result['detail_output_files'], 'reconstruction_source': str(source), **result}
