"""Explain saved facts in prose, with one independent account per question.

This renderer never executes analysis or invents a tool-selection decision.
"""
from __future__ import annotations

import csv
import html
import json
import re
from pathlib import Path

TITLE = '分析过程说明'
STATUS = {'completed': '已完成', 'answered': '已给出答案', 'answered_with_assumptions': '已给出带假设的答案', 'partially_completed': '部分完成', 'failed': '失败', 'cancelled': '已取消', 'interrupted': '已中断', 'restored': '已恢复缓存材料', 'reconstructed': '已从历史材料重建', 'complete': '记录齐全', 'incomplete': '记录存在缺项', 'unsupported': '当前能力不支持', 'needs_clarification': '需要补充条件'}
LABELS = {
    'model_design': '模型公式', 'design': '模型公式', 'contrasts': '比较方向', 'numerator': '比较组', 'denominator': '参照组',
    'fdr_threshold': '富集结果的 FDR 阈值', 'adjusted_pvalue': '校正后 p 值阈值', 'significance_threshold': '显著性阈值',
    'absolute_log2_fold_change': '绝对 log2 倍数变化阈值', 'abs_log2fc_threshold': '绝对 log2 倍数变化阈值', 'base_mean_threshold': '平均表达量阈值',
    'similarity_cutoff': 'GO 语义相似度阈值', 'min_size': '基因集最小大小', 'max_size': '基因集最大大小',
    'pydeseq2_version': 'PyDESeq2 版本', 'analysis_engine': '实际计算引擎', 'engine': '实际计算引擎', 'engine_version': '计算引擎版本', 'method': '方法',
    'sample_count': '参与模型的样本数', 'gene_count': '参与模型的基因数', 'total_gene_count': '原始基因数',
    'genes_after_expression_filter': '表达量预筛选后基因数', 'control_sample_count': 'Control 样本数',
    'significant_deg_count': '筛选出的差异基因数', 'significant_total': '显著差异基因总数', 'significant_upregulated': '上调差异基因数',
    'mapped_background_count': '成功映射的背景基因数', 'mapped_foreground_count': '成功映射的待富集基因数',
    'significant_go_term_count': '显著 GO 条目数', 'simplified_go_term_count': '去冗余后 GO 条目数',
    'grik5_gene_id': 'GRIK5 对应的基因编号', 'grik5_padj': 'GRIK5 的校正后 p 值', 'grik5_shrunk_log2fc': 'GRIK5 收缩后的 log2 倍数变化',
    'anova_category_f_statistic': 'Category 的 ANOVA F 统计量', 'anova_category_p_value': 'Category 的 ANOVA p 值',
    'specific_dentate_vs_baseline_count': '齿状回与基线血液比较中特有的差异基因数', 'common_all_comparisons_count': '三个比较共有的差异基因数',
    'excluded_samples': '排除的样本', 'requested_shrinkage': '题目要求的效应值收缩方法', 'executed_shrinkage': '实际执行的效应值收缩方法',
    'shrinkage_method': '效应值收缩方法', 'shrinkage_note': '效应值收缩说明', 'enrichment_background': '富集背景定义',
    'method_note': '实际处理说明', 'go_method': 'GO 富集实现说明', 'result_lfc_source': '用于结果的效应值来源',
    'tissue': '分析组织', 'cache_status': '模型缓存状态', 'model_cache': '模型缓存状态', 'analysis_cache_status': '分析材料缓存状态',
    'filter_rule': '实际筛选条件', 'comparison': '本次比较名称', 'category': '组织与响应组合', 'threshold': '筛选阈值',
}
METHODS = {'local_go_bp_ora_wang_simplification': 'DESeq2 差异分析、GO 生物过程富集与 Wang 语义去冗余', 'recovered_excel_control_tissue_deseq2': '工作表数据恢复、整数伪计数转换与 Control 样本的 DESeq2 组织比较', 'local_asxl1_sex_adjusted_deseq2': '包含性别变量的 DESeq2 疾病组与对照组比较', 'local_asxl1_sex_adjusted_pydeseq2': '包含性别变量的 PyDESeq2 疾病组与对照组比较', 'multi_subgroup_tissue_response_deseq2': '组织和响应组的 DESeq2 分组比较及 Category 的 ANOVA 检验'}
STAGES = {
    'deseq_model_inputs': ('准备差异分析的输入', '检查计数矩阵与样本资料，并把模型公式和比较方向一起保存。'),
    'deseq_effective_inputs': ('保存真正进入模型的数据', '保存处理后的计数矩阵与样本资料，以便核对实际参与分析的基因和样本。'),
    'deseq_model_results': ('取得差异分析的完整统计结果', '保存各个基因的模型结果，以及效应值收缩结果和离散度诊断材料。'),
    'differential_contrast': ('完成一组差异比较并筛选基因', '按照记录的比较方向取得统计表，再保存筛选后的基因表。'),
    'go_mapped_inputs': ('准备 GO 富集的基因集合', '将待富集基因和背景基因映射到 GO 注释使用的标识体系，并保存映射前后的集合。'),
    'go_overrepresentation': ('计算 GO 过度代表富集', '比较待富集集合与背景集合，保存全部 GO 统计结果和按显著性筛选的结果。'),
    'go_simplification': ('合并含义相近的 GO 条目', '使用记录的语义相似度方法与阈值去除冗余条目，保存最终保留的富集结果。'),
    'control_tissue_deseq_analysis': ('汇总 Control 样本的组织比较', '把不同组织比较的差异基因集合及数量放在一起，供当前问题提取计数、交集或比例。'),
    'tissue_response_deseq_analysis': ('汇总组织与响应组合的分析', '保存各个组织和响应组的比较集合，以及用于 Category 统计的数值。'),
    'solve_control_tissue_deseq': ('从组织比较结果回答本题', '根据当前问题提取相应比较的计数、交集或置信区间，并保存答案依据。'),
    'solve_tissue_response_deseq': ('从组织与响应分析结果回答本题', '根据当前问题提取目标统计量，保留比较数量与 ANOVA 结果作为核对依据。'),
    'solve_asxl1_go_enrichment': ('定位目标 GO 条目并回答本题', '从保存的富集与去冗余结果中提取目标条目的校正后 p 值。'),
    'solve_asxl1_deseq': ('从差异基因统计表回答本题', '提取当前问题需要的目标基因统计量或差异基因数量。'),
    'cache_restore': ('恢复已保存的共同分析材料', '校验缓存材料后恢复本题所需的分析阶段和文件。复用共同计算时，仍为本题保留独立步骤说明。'),
    'understand_user_request': ('确定任务范围', '读取用户要求，确定需要处理的问题和输出位置。'),
    'inspect_task_collection': ('发现每个问题及其数据', '检查子目录中的题目文件和数据文件，确定逐题处理的清单。'),
    'solve_task_collection': ('逐题执行并保存各自的结果', '逐个处理发现的问题，为每题保存独立的步骤、参数、材料和答案；下方按题展开全过程。'),
    'inspect_question_inputs': ('理解本题并登记输入', '读取本题的题目文件，登记发现的数据；发现的数据不一定都被后续计算使用。'),
    'answer_derivation': ('汇总本题的答案与依据', '保存本题答案、实际方法和已经记录的结果依据，同时说明假设和未完成事项。'),
    'saved_run_context': ('核对原始任务与最终答案', '连接原始题目、有效参数、历史日志与答案文件，保留历史运行的来源。'),
    'solve_methylation_expression_categories': ('统计甲基化与表达状态', '读取已经标注的甲基化和差异表达状态，按题目需要统计类别数量、比例或列联表；这里统计的是输入标签。'),
    'multiple_testing': ('计算并校正多个统计检验', '保存各项检验的原始统计量和多重检验校正结果，供显著性筛选使用。'),
    'run_pvalue_analysis': ('完成差异分析与统计检验', '使用实际记录的统计方法分析指定比较，并保存每个基因的完整统计结果。'),
    'run_pathway_enrichment': ('分析基因集合的功能富集', '按实际配置使用过度代表富集或排序富集，保存前景、背景或排序输入，以及富集结果。'),
    'expression_pca': ('用主成分分析检查样本结构', '根据保存的预处理矩阵计算主成分，查看样本间的主要变化及各主成分解释的变异。'),
    'condition_enrichment': ('对当前条件进行富集', '保存该条件的待富集基因和背景集合，再取得对应的功能富集结果。'),
    'replicate_foreground': ('从重复样本筛选待分析基因', '保存重复样本的对应关系与实际筛选结果，得到后续富集使用的基因集合。'),
    'expression_distribution': ('检查表达数值的分布', '记录表达数据的分布统计量，为理解数据与结果提供依据。'),
}
ROLES = {'counts': '计数矩阵', 'metadata': '样本资料', 'control_counts': 'Control 计数矩阵', 'control_metadata': 'Control 样本资料',
         'results': '完整统计结果', 'raw_results': '收缩前的完整统计结果', 'shrunk_results': '收缩后的完整统计结果', 'selected': '筛选后的基因表',
         'full_results': '全部富集统计结果', 'significant_results': '显著结果表', 'simplified_results': '去冗余后的结果表',
         'foreground': '待富集基因表', 'background': '背景基因表', 'mapped_foreground': '映射后的待富集基因表', 'mapped_background': '映射后的背景基因表',
         'dispersion_table': '模型离散度诊断', 'significant': '显著差异基因表', 'model_frame': '模型结果表',
         'contrasts': '比较方向', 'coefficient_names': '模型系数名称', 'analysis_warnings': '模型警告', 'analysis_contract': '模型配置',
         'comparison_sets': '各组比较的基因集合', 'deg_sets': '各组比较的差异基因集合', 'category_logfc': '各个组合的效应值'}


def load(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def context_for(root, record):
    context = {}
    path = root / '04_parameters/task_summary.json'
    if path.is_file():
        context.update(load(path))
    path = root / '04_parameters/effective_parameters.json'
    if path.is_file():
        context.update(load(path))
    context.update(record.get('execution_result') or {})
    for key in ('method', 'analysis_spec'):
        if record.get(key):
            context[key] = record[key]
    return context


def facts(value, prefix=''):
    """Traverse small metadata, excluding table payloads and large sequences."""
    if isinstance(value, dict):
        if 'artifact' in value:
            return
        for key, child in value.items():
            if key in {'columns', 'files', 'inputs', 'outputs', 'cache_key', 'sha256'}:
                continue
            path = prefix + '.' + key if prefix else key
            if isinstance(child, dict):
                yield from facts(child, path)
            elif isinstance(child, list):
                if len(child) <= 8 and all(isinstance(x, (str, int, float)) for x in child):
                    yield path, key, '、'.join(str(x) for x in child)
            elif child is not None and isinstance(child, (str, int, float, bool)):
                yield path, key, child


def plain(value):
    text = str(value)
    if text in {'disk_hit', 'memory_hit', 'computed'}:
        return {'disk_hit': '命中磁盘缓存', 'memory_hit': '命中内存缓存', 'computed': '本次计算'}[text]
    substitutions = {
        'The model design is not traceable to the request, input schema, or a declared standard.': '模型公式的来源不能追溯到题目、输入结构或已声明的标准。',
        'The sample-exclusion rule has no approved parameter source.': '样本排除规则缺少已确认的参数来源。',
        'Sample exclusions used by the analysis are not specified in the question.': '本次分析排除了部分样本，但题目没有说明这种排除。',
        'PyDESeq2 MAP shrinkage is used locally; it is not the R apeglm estimator.': '本地使用 PyDESeq2 的 MAP 效应值收缩；与题目要求的 R apeglm 估计器存在差异。',
        'The question requests apeglm shrinkage, but the active Python backend executed pydeseq2_adaptive_map.': '题目要求 apeglm 收缩，实际 Python 后端执行的是 PyDESeq2 adaptive MAP。',
        'Compatibility mode retained the computed candidate answer; unresolved parameter or resource-version differences are recorded above.': '兼容模式保留了计算得到的候选答案；上述参数或资源版本差异仍未解决。',
        'Model covariates are not fully specified in the question: ': '题目未完整说明模型中的协变量：',
    }
    for old, new in substitutions.items():
        text = text.replace(old, new)
    text = text.replace('Recovered the hidden NormCount header, retained the 90 sample columns, removed genes with total normalized expression <10, scaled each gene to integer pseudo-counts, and fit DESeq2 on Control samples with design ~Tissue.', '从工作表恢复隐藏的 NormCount 表头，保留 90 个样本列，去除总标准化表达量小于 10 的基因，再把每个基因的数值缩放为整数伪计数。随后在 Control 样本中使用 ~Tissue 模型进行 DESeq2 分析。')
    text = text.replace('Recovered all 90 samples from the multi-level worksheet, scaled normalized values to integer pseudo-counts, fit six DESeq2 subgroup models, and applied padj<0.05, |log2FC|>0.5, baseMean>=10.', '从多层工作表恢复全部 90 个样本，把标准化数值缩放为整数伪计数，拟合六个 DESeq2 子组模型；实际筛选条件为 padj<0.05、|log2FC|>0.5、baseMean≥10。')
    text = text.replace('Human org.Hs.eg.db GOALL annotations were matched to the supplied Ensembl background; hypergeometric p-values were BH-adjusted and redundant BP terms were reduced with Wang semantic similarity >0.7. This local Python implementation does not claim exact clusterProfiler/GOSemSim parity.', '将人类 org.Hs.eg.db 的 GOALL 注释与提供的 Ensembl 背景基因匹配，计算超几何检验 p 值并进行 BH 多重检验校正，再按 Wang 语义相似度大于 0.7 去除冗余的生物过程条目。这是本地 Python 实现，未验证与 clusterProfiler/GOSemSim 完全一致。')
    return text


def task_summary(question, context):
    lower = question.casefold()
    method = context.get('method', '')
    if method == 'local_go_bp_ora_wang_simplification':
        return '本题要求从 RNA-seq 数据筛选显著差异基因，进行 GO 富集并合并相近条目，再报告“regulation of T cell activation”（T 细胞激活的调控）条目的校正后 p 值。'
    if method == 'recovered_excel_control_tissue_deseq2':
        if 'wilson' in lower or 'confidence interval' in lower:
            return '本题要在 Control 样本的组织比较结果中，计算题目所指差异基因比例的 Wilson 置信区间。'
        if 'specific' in lower:
            return '本题要找出齿状回与基线血液比较中特有的差异基因，即从该比较集合中排除其他比较也出现的基因，再报告数量。'
        if 'common' in lower or 'all three' in lower:
            return '本题要对三个组织比较的差异基因集合取交集，报告共同出现的基因数量。'
        return '本题要求在 Control 样本中比较终点血液与基线血液，按照题目给出的显著性、效应大小和平均表达量条件筛选，再报告差异基因数。'
    if method in ('local_asxl1_sex_adjusted_deseq2', 'local_asxl1_sex_adjusted_pydeseq2'):
        if 'grik5' in lower:
            return '本题要求比较 ASXL1 疾病组与对照组，并报告 GRIK5 的校正后 p 值。实际计算引擎与收缩方法保存在分析记录中。'
        if 'upregulat' in lower:
            return '本题要求在 ASXL1 疾病组与对照组的差异分析中，统计显著且效应值为正的上调基因数量。'
        return '本题要求统计 ASXL1 疾病组与对照组比较中显著差异基因的总数。'
    if method == 'multi_subgroup_tissue_response_deseq2' and 'category' in lower and 'p-value' in lower:
        return '本题将组织 Tissue 和响应 Response 组合为 Category，要求报告单因素 ANOVA 中 Category 效应的 p 值，并用科学计数法表示。'
    return ''


def stage_name(step):
    params = {p['name']: p.get('actual') for p in step.get('parameters', [])}
    name = params.get('stage') or (step['tool'] if step['tool'] in STAGES else step.get('goal') or step['tool'])
    return str(name).removeprefix('缓存阶段：'), params


def explain_step(step, root=None):
    name, params = stage_name(step)
    title, objective = STAGES.get(name, (str(step.get('goal') or step['tool']), '执行记录中列出的工具动作，并保存该步骤的输入、参数和输出供核对。'))
    paragraphs = [objective]
    origin = step.get('record_origin', '')
    if 'cache' in origin or step['tool'].startswith('cached:'):
        paragraphs.append('这个阶段复用了已校验的缓存材料，本题没有重新执行原始计算；下面的参数与表格来自恢复的分析阶段。')
    elif 'reconstructed' in origin:
        paragraphs.append('这个阶段的说明根据历史保存材料整理；所显示的重建耗时不能作为原始计算耗时。')
    design = params.get('design')
    if design:
        paragraphs.append('实际模型公式为 ' + str(design) + '。' + ('模型同时包含性别 sex 和分组 condition；分组比较的效应在控制性别变量后估计。' if design == '~sex+condition' else '后续统计结果对应这个已记录的公式。'))
    if params.get('numerator') is not None and params.get('denominator') is not None:
        paragraphs.append(f"本步比较 {params['numerator']} 与 {params['denominator']}，后者为参照组；应按这个方向解读效应值。")
    contrasts = params.get('contrasts') or {}
    for label, contrast in contrasts.items() if isinstance(contrasts, dict) else []:
        if root and isinstance(contrast, dict) and contrast.get('artifact'):
            path = (Path(root) / contrast['artifact']).resolve()
            if path.is_relative_to(Path(root).resolve()) and path.suffix == '.csv' and path.is_file() and contrast.get('rows') == 3:
                with path.open(encoding='utf-8-sig', newline='') as source:
                    contrast = [row.get('value') for row in csv.DictReader(source)]
        if isinstance(contrast, (list, tuple)) and len(contrast) == 3:
            paragraphs.append(f'比较 {label} 使用分组变量 {contrast[0]}，比较组为 {contrast[1]}，参照组为 {contrast[2]}。')
    reason = step.get('reasoning', '')
    if reason and not reason.startswith(('依据本次任务要求调用', '依据该阶段的原始')):
        paragraphs.append('记录的工具选择依据：' + reason)
    rows = []
    for path, key, value in facts(params):
        if key in LABELS:
            rows.append((LABELS[key], plain(value)))
    tables = []
    def table_refs(value, label=''):
        if isinstance(value, dict):
            if 'artifact' in value:
                tables.append((str(value['artifact']), ROLES.get(label, label.replace('_', ' ')), value.get('rows')))
            else:
                for key, child in value.items():
                    table_refs(child, key if key in ROLES else label or key)
    table_refs(params)
    for path, label, count in tables:
        if count is not None and label in ROLES.values():
            descriptor = next((v for v in params.values() if isinstance(v, dict) and v.get('artifact') == path), {})
            columns = descriptor.get('columns')
            shape = f'{count} 行、{len(columns)} 个数据列' if isinstance(columns, list) and label in {'计数矩阵', 'Control 计数矩阵'} else f'{count} 行'
            paragraphs.append(f'{label}保存了 {shape}；完整内容可通过下面的材料链接查看。')
    for message in step.get('process', []):
        if message and message not in paragraphs:
            paragraphs.append(plain(message))
    if step.get('error'):
        paragraphs.append('本步异常：' + plain(step['error']))
    for gap in step.get('material_gaps', []):
        paragraphs.append('本步材料缺项：' + plain(gap))
    return {'title': title, 'paragraphs': list(dict.fromkeys(paragraphs)), 'parameters': list(dict.fromkeys(rows)), 'tables': tables}


def unique_children(record):
    seen, result = set(), []
    for item in record.get('child_reports', []):
        key = (item.get('question_id'), item.get('path'))
        if key not in seen:
            seen.add(key)
            result.append(item)
    return result


def document(root, record):
    context = context_for(root, record)
    sections = []
    question = record.get('request') or (record.get('understanding') or {}).get('question') or ''
    summary = task_summary(question, context)
    sections.append({'title': '本题需要解决什么', 'paragraphs': ([summary, '原始题目：'] if summary else []) + [question]})
    method = context.get('method') or record.get('method')
    intro = [f"本题保存了 {len(record['steps'])} 个实际步骤。" ]
    if method:
        intro.append('已记录的分析方法为 ' + METHODS.get(method, str(method)) + '。实际计算引擎、公式和筛选参数在后续步骤中说明。')
    intro.append('以下说明依据实际参数与材料整理；未保存的工具选择理由或中间事件不会补写为已经发生的操作。')
    details = context.get('details') or {}
    for key in ('method_note', 'shrinkage_note', 'go_method'):
        if details.get(key):
            intro.append(plain(details[key]))
    sections.append({'title': '处理方案与方法依据', 'paragraphs': intro})
    specs = (context.get('analysis_spec') or record.get('analysis_spec') or {}).get('fields', {})
    sources = {'explicit_user': '题目明确指定', 'solver_default': '程序默认，需结合限制说明', 'inferred_from_data': '从数据推定', 'dataset_adapter_rule': '数据适配规则', 'execution_trace': '实际执行记录'}
    rows = []
    for name, descriptor in specs.items():
        value = descriptor.get('value')
        if isinstance(value, dict):
            text = '；'.join(k + '：' + '、'.join(map(str, v)) if isinstance(v, list) else k + '：' + str(v) for k, v in value.items())
        elif isinstance(value, list):
            text = '、'.join(map(str, value))
        else:
            text = str(value)
        rows.append((LABELS.get(name, name), text + '（来源：' + sources.get(descriptor.get('source'), descriptor.get('source', '未说明')) + '）'))
    if rows:
        sections.append({'title': '题目要求和参数来源', 'paragraphs': ['以下区分题目明确给出的条件与程序推定或默认的条件。实际执行情况需结合各步骤和最后的限制说明判断。'], 'parameters': rows})
    artifacts = {a['id']: a for a in record['artifacts']}
    for index, step in enumerate(record['steps'], 1):
        section = explain_step(step, root)
        section['title'] = f"第 {index} 步：{section['title']}"
        section['step_id'] = step['id']
        section['paragraphs'].append('该步状态：' + STATUS.get(step['status'], step['status']) + '。')
        section['files'] = []
        labels = {path: (label, count) for path, label, count in section['tables']}
        # Collection steps link independent reports instead of listing hundreds of child files.
        if step['tool'] != 'solve_task_collection':
            for key in dict.fromkeys(step['inputs'] + step['outputs']):
                if key in artifacts:
                    item = artifacts[key]
                    label, count = labels.get(item['path'], (Path(item['path']).name, item.get('rows')))
                    section['files'].append((root / item['path'], label + (f'（{count} 行）' if count is not None else ''), item['external']))
        if index < len(record['steps']):
            section['paragraphs'].append('接下来的已记录动作是“' + explain_step(record['steps'][index])['title'] + '”。')
        else:
            section['paragraphs'].append('完成以上步骤后，汇总本题答案与需要说明的限制。')
        sections.append(section)
    conclusion = []
    answer = context.get('answer')
    if answer is not None and str(answer):
        conclusion.append('本题保存的答案为：' + str(answer) + '。')
    else:
        conclusion.append('请结合下列逐题结果查看答案；该记录没有单独保存一个总答案。' if record.get('child_reports') else '本题尚未保存可直接给出的最终答案。请结合完成状态与限制说明查看原因。')
    conclusion.append('任务状态：' + STATUS.get(context.get('status', record['status']), context.get('status', record['status'])) + '。')
    result_rows = [(LABELS[key], plain(value)) for _, key, value in facts(details) if key in LABELS and key not in {'method_note', 'shrinkage_note', 'go_method'}]
    for name, count in (details.get('comparison_counts') or {}).items():
        result_rows.append(('比较 ' + name + ' 的差异基因数', str(count)))
    if 'wilson' in question.casefold() and details.get('total_gene_count') and details.get('comparison_counts', {}).get('final_blood_vs_baseline_blood') is not None:
        conclusion.append(f"本题所用的终点血液与基线血液差异基因数为 {details['comparison_counts']['final_blood_vs_baseline_blood']}，原始基因总数为 {details['total_gene_count']}。保存的最终答案对应这个比例的 Wilson 置信区间，而不是基因数量本身。")
    sections.append({'title': '结果如何对应本题', 'paragraphs': conclusion, 'parameters': result_rows})
    limits = [plain(x) for x in context.get('limitations', [])]
    reconstruction = record.get('reconstruction') or {}
    if reconstruction.get('limitation'):
        limits.append(reconstruction['limitation'])
    validation = record.get('validation') or {}
    if validation.get('status') == 'incomplete':
        limits.append('运行记录存在缺项；保存了报告并不表示分析已满足所有要求。')
        limits.extend(plain(x) for x in validation.get('missing', []) + validation.get('errors', []))
    if limits:
        sections.append({'title': '需要怎样理解这些结果', 'paragraphs': list(dict.fromkeys(limits))})
    return sections


def render_sections(sections, base, *, level=2):
    from .detailed_report import _link
    md, page = [], []
    for section in sections:
        md.extend(['#' * level + ' ' + section['title'], ''])
        page.append(f'<section><h{level}>{html.escape(section["title"])}</h{level}>')
        for paragraph in section.get('paragraphs', []):
            md.extend([paragraph, ''])
            page.append('<p>' + html.escape(str(paragraph)).replace('\n', '<br>') + '</p>')
        rows = section.get('parameters', [])
        if rows:
            md.extend(['|说明项|已记录的值|', '|---|---|'])
            page.append('<table><thead><tr><th>说明项</th><th>已记录的值</th></tr></thead><tbody>')
            for label, value in rows:
                md.append('|' + str(label).replace('|', '\\|') + '|' + str(value).replace('|', '\\|').replace('\n', ' ') + '|')
                page.append('<tr><td>' + html.escape(str(label)) + '</td><td>' + html.escape(str(value)) + '</td></tr>')
            md.append('')
            page.append('</tbody></table>')
        files = section.get('files', [])
        if files:
            md.extend(['本步保存的材料：', ''])
            page.append('<details class="files"><summary>查看本步保存的材料（' + str(len(files)) + ' 个）</summary><ul>')
            for path, label, external in files:
                url = _link(path, base, absolute=external)
                md.append(f'- [{label}]({url})')
                page.append('<li><a href="' + html.escape(url, quote=True) + '">' + html.escape(label) + '</a></li>')
            md.append('')
            page.append('</ul></details>')
        page.append('</section>')
    return '\n'.join(md), ''.join(page)


def write_readable_reports(root, record, *, standalone_steps=True):
    from .task_artifacts import atomic_text
    from .detailed_report import _link
    root = Path(root).resolve()
    directory = root / '08_detailed_record'
    directory.mkdir(parents=True, exist_ok=True)
    sections = document(root, record)
    md, page = render_sections(sections, directory)
    children = unique_children(record)
    md = '# ' + TITLE + '\n\n' + md
    heading = '<header><p class="eyebrow">Gene2DiseaseTools · 逐题过程说明</p><h1>' + TITLE + '</h1><p>问题：' + html.escape(str(record['question_id'])) + '。本说明根据已保存的执行记录与参数编写。</p></header>'
    nav = []
    child_pages = []
    for index, child in enumerate(children, 1):
        original = root / child['path']
        saved = original.parent / 'workflow_record.json'
        title = f"问题 {index}：{child['question_id']}"
        nav.append('<li><a href="#question-' + str(index) + '">' + html.escape(title) + '</a></li>')
        md += '\n## ' + title + '\n\n'
        child_pages.append('<article id="question-' + str(index) + '"><h2>' + html.escape(title) + '</h2>')
        if saved.is_file():
            child_record = load(saved)
            child_md, child_page = render_sections(document(saved.parent.parent, child_record), directory, level=3)
            readable = original.parent / (TITLE + '.html')
            target = readable if readable.is_file() else original
            url = _link(target, directory, absolute=not target.resolve().is_relative_to(root))
            md += '[打开本题独立说明](' + url + ')\n\n' + child_md
            child_pages.append('<p><a href="' + html.escape(url, quote=True) + '">打开本题独立说明</a></p>' + child_page)
        else:
            md += '本题的独立执行记录缺失，无法据此展开全过程。\n\n'
            child_pages.append('<p>本题的独立执行记录缺失，无法据此展开全过程。</p>')
        child_pages.append('</article>')
    if children:
        heading += '<nav><h2>逐题目录</h2><p>共 ' + str(len(children)) + ' 个问题；每题均在下方独立展开。</p><ol>' + ''.join(nav) + '</ol></nav>'
    technical = directory / '完整分析记录.html'
    footer = '<footer><a href="' + _link(technical, directory) + '">查看原始参数与技术记录</a> · <a href="分析过程说明.md">下载文字版说明</a></footer>'
    css = 'body{font:16px/1.85 system-ui,"Microsoft YaHei",sans-serif;background:#f5f7fa;color:#253247;margin:0}main{max-width:960px;margin:32px auto;padding:32px 42px;background:white;border-radius:14px}h1{font-size:32px}h2{font-size:23px;margin-top:32px}h3{font-size:20px;margin-top:28px}p,td{overflow-wrap:anywhere}.eyebrow{color:#64748b}nav{background:#edf5fc;padding:14px 24px;border-radius:10px}a{color:#1d5a9b}table{border-collapse:collapse;width:100%;font-size:14px;margin:16px 0}th,td{border:1px solid #dce4ee;text-align:left;padding:9px 12px}th{background:#f1f5f9}details{background:#f8fafc;border:1px solid #dce4ee;border-radius:8px;padding:10px 16px}summary{cursor:pointer}article{border-top:3px solid #c4d5e9;margin-top:44px}footer{border-top:1px solid #dce4ee;margin-top:32px;padding-top:16px}@media print{body{background:white}main{padding:0;margin:0}article{break-before:page}details{display:block}}'
    atomic_text(directory / (TITLE + '.md'), md)
    atomic_text(directory / (TITLE + '.txt'), md)
    atomic_text(directory / (TITLE + '.html'), '<!doctype html><html lang="zh"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>' + TITLE + '</title><style>' + css + '</style><main>' + heading + page + ''.join(child_pages) + footer + '</main></html>')
    if standalone_steps:
        for section in sections:
            if section.get('step_id'):
                folder = directory / 'steps' / section['step_id']
                folder.mkdir(parents=True, exist_ok=True)
                body, _ = render_sections([section], folder)
                atomic_text(folder / '自然语言说明.md', body)
    return {'readable_report_path': str(directory / (TITLE + '.html')), 'readable_report_markdown_path': str(directory / (TITLE + '.md'))}


def write_saved_readable_reports(task_dir):
    """Add prose reports only; original evidence and numerical results stay intact."""
    root = Path(task_dir).resolve()
    record = load(root / '08_detailed_record/workflow_record.json')
    children = unique_children(record)
    # Include each on-disk question, even if an old root index omitted it.
    indexed = {str((root / c['path']).resolve()) for c in children}
    questions = root / '07_tasks'
    if questions.is_dir():
        for child in sorted(questions.iterdir()):
            if child.is_dir():
                path = child / '08_detailed_record/完整分析记录.html'
                if str(path.resolve()) not in indexed:
                    children.append({'question_id': child.name, 'path': str(path.relative_to(root)), 'status': 'unknown'})
    record['child_reports'] = children
    for child in children:
        source = (root / child['path']).parent / 'workflow_record.json'
        if source.is_file():
            write_saved_readable_reports(source.parent.parent)
    result = write_readable_reports(root, record)
    result.update(question_count=len(children), analysis_rerun=False)
    return result
