"""Method-specific exports of existing calculations; no alternative fitting."""
from __future__ import annotations

import numpy as np
import pandas as pd
import functools


def material_export(function):
    @functools.wraps(function)
    def wrapped(recorder, *args, **kwargs):
        if recorder is None:
            return None
        return recorder._guard(lambda: function(recorder, *args, **kwargs))
    return wrapped


@material_export
def differential(recorder, data, results, parameters, *, diagnostics=None):
    if recorder is None:
        return
    recorder.parameters(recorder.current, parameters)
    if parameters.get('test_method') == 'limma':
        recorder.parameters(recorder.current, {'implementation': 'Python limma-style: Connect.page.MainWindow.PValueCalculationWorker'})
    recorder.decision(parameters.get('method_selection_reason', '使用实际运行的统计方法。'), evidence=parameters.get('detected_profile'))
    recorder.table('all_gene_statistics', results, role='full_statistics')
    recorder.table('analysis_input_matrix', data, role='model_input')
    groups = parameters.get('conditions') or {}
    recorder.table('sample_groups', pd.DataFrame([{'sample': sample, 'group': group} for group, samples in groups.items() for sample in samples], columns=['sample', 'group']), role='sample_groups')
    detail = diagnostics or results.attrs.get('detail_materials') or {}
    for name, value in detail.items():
        if isinstance(value, pd.DataFrame):
            recorder.table(name, value, role='model_diagnostics', index=True)
        else:
            recorder.parameters(recorder.current, {name: value})
    source_col = next((c for c in ('GeneID', 'geneid', 'gene_id', 'feature_id') if c in data), None)
    target_col = next((c for c in ('geneid', 'GeneID', 'gene_id', 'feature_id') if c in results), None)
    if source_col and target_col:
        original = data[[source_col]].copy()
        original.insert(0, 'source_row', np.arange(len(original)))
        original['in_result'] = original[source_col].astype(str).isin(results[target_col].astype(str))
        original['reason'] = np.where(original['in_result'], 'included_in_result', 'excluded_before_result_export; see method/input audit')
        recorder.table('input_feature_audit', original, role='fit_exclusions')
    recorder.process(recorder.current, f"完整逐基因结果已保存：{len(results)} 行；方法 {parameters.get('test_method')}；比较方向 {parameters.get('contrast')}。")


@material_export
def filter_genes(recorder, frame, filtered, *, gene_col, effect_col, significance_col, threshold, effect_threshold=None, label='gene_filter'):
    if recorder is None:
        return
    step = recorder.start_step('filter_genes', goal=f'{label}：逐基因筛选', requested={'significance_col': significance_col, 'threshold': threshold, 'effect_col': effect_col, 'effect_threshold': effect_threshold})
    work = frame.copy()
    work.insert(0, 'source_row_number', np.arange(len(work)))
    scores = pd.to_numeric(frame[significance_col], errors='coerce') if significance_col in frame else pd.Series(np.nan, index=frame.index)
    effect = pd.to_numeric(frame[effect_col], errors='coerce') if effect_col in frame else pd.Series(np.nan, index=frame.index)
    sig_pass = scores.le(threshold)
    effect_pass = effect.abs().ge(effect_threshold) if effect_threshold is not None else pd.Series(True, index=frame.index)
    mask = sig_pass & effect_pass
    work['valid_significance'] = np.isfinite(scores)
    work['passes_significance'] = sig_pass.to_numpy()
    work['passes_effect_threshold'] = effect_pass.to_numpy()
    work['retained'] = mask.to_numpy()
    work['direction'] = np.select([effect.gt(0), effect.lt(0)], ['up', 'down'], default='zero_or_unavailable')
    work['exclusion_reason'] = [(';'.join(reason for flag, reason in ((not np.isfinite(p), 'missing_or_nonfinite_significance'), (not s, 'significance_threshold_not_met'), (not f, 'effect_threshold_not_met')) if flag) if not kept else '') for p, s, f, kept in zip(scores, sig_pass, effect_pass, mask)]
    recorder.parameters(step, {'significance_operator': '<=', 'effect_operator': '>=' if effect_threshold is not None else 'not_applied', 'input_rows': len(frame), 'output_rows': len(filtered)})
    recorder.table('gene_filter_audit', work, role='filter_audit')
    recorder.table('significant_genes', filtered, role='significant_results')
    if effect_col in filtered:
        selected_effects = pd.to_numeric(filtered[effect_col], errors='coerce')
        recorder.table('upregulated_genes', filtered.loc[selected_effects.gt(0)], role='significant_results')
        recorder.table('downregulated_genes', filtered.loc[selected_effects.lt(0)], role='significant_results')
    if int(mask.sum()) != len(filtered):
        step['material_gaps'].append('Recorded threshold mask differs from the returned table; additional tool-specific filtering must be reviewed.')
    recorder.process(step, f"输入 {len(frame)} 行；显著性条件通过 {int(sig_pass.sum())} 行；全部条件通过 {len(filtered)} 行。")
    recorder.finish_step(step, 'completed', {'message': f'保存筛选结果与全部 {len(work)} 行去留明细。'})


@material_export
def ora_inputs(recorder, frame, gene_col, foregrounds, background, audit, resolver, *, significance_col=None, threshold=None, effect_col=None, effect_threshold=None, base_mean_col=None, base_mean_threshold=None):
    if recorder is None:
        return
    recorder.decision('使用本次工具实际构造的 ORA 前景和背景；各方向分别保留。', evidence=audit)
    recorder.table('tested_gene_universe', frame, role='tested_gene_universe')
    mapped = frame.copy()
    mapped.insert(0, 'input_id', frame[gene_col])
    mapped.insert(0, 'source_row_number', np.arange(len(mapped)))
    try:
        from Connect.function.enrichment import _clean_gene
    except ImportError:
        from function.enrichment import _clean_gene
    mapped['resolved_id'] = mapped['input_id'].map(lambda value: _clean_gene(value, resolver=resolver))
    mapped['in_background'] = mapped['resolved_id'].isin(background)
    if significance_col in frame:
        mapped['passes_significance'] = pd.to_numeric(frame[significance_col], errors='coerce').le(threshold).to_numpy()
    if effect_col in frame and effect_threshold is not None:
        mapped['passes_effect_threshold'] = pd.to_numeric(frame[effect_col], errors='coerce').abs().ge(effect_threshold).to_numpy()
    if audit.get('apply_gene_filter', True) and base_mean_col in frame and base_mean_threshold is not None:
        mapped['passes_base_mean'] = pd.to_numeric(frame[base_mean_col], errors='coerce').gt(base_mean_threshold).to_numpy()
    row_pass = mapped['in_background'].copy()
    for column in ('passes_significance', 'passes_effect_threshold', 'passes_base_mean'):
        if column in mapped:
            row_pass &= mapped[column]
    # An empty foreground is a valid result. Save its header and zero rows.
    for direction, genes in (foregrounds or {'none': []}).items():
        mapped[f'foreground_{direction}'] = mapped['resolved_id'].isin(genes)
        recorder.table(f'ora_foreground_{direction}', pd.DataFrame({'gene_name': genes}), role='foreground')
        selected_mask = mapped[f'foreground_{direction}'] & row_pass
        if effect_col in frame and direction in {'up', 'down'}:
            values = pd.to_numeric(frame[effect_col], errors='coerce')
            selected_mask &= (values.gt(0) if direction == 'up' else values.lt(0)).to_numpy()
        selected = frame.loc[selected_mask.to_numpy()]
        recorder.table(f'significant_genes_{direction}', selected, role='significant_results')
    mapped['in_foreground'] = mapped['resolved_id'].isin({gene for genes in foregrounds.values() for gene in genes})
    mapped['passes_statistical_row_filters'] = row_pass
    mapped['exclusion_reason'] = [';'.join(reason for flag, reason in ((not row['in_background'], 'outside_background'), (not row.get('passes_significance', True), 'significance_threshold_not_met'), (not row.get('passes_effect_threshold', True), 'effect_threshold_not_met'), (not row.get('passes_base_mean', True), 'base_mean_threshold_not_met')) if flag) or ('' if row['in_foreground'] else 'not_selected_by_tool; see duplicate/direction audit') for row in mapped.to_dict('records')]
    mapped['status'] = np.where(mapped['input_id'].astype(str).eq(mapped['resolved_id']), 'unchanged; validation depends on gene-set overlap', 'resolved_by_tool')
    recorder.table('gene_filter_audit', mapped, role='filter_audit')
    recorder.table('ora_background_genes', pd.DataFrame({'gene_name': background}), role='background')
    recorder.parameters(recorder.current, {'ora_input_audit': audit, 'foreground_counts': {name: len(values) for name, values in foregrounds.items()}, 'background_count': len(background), 'significance_operator': '<=' if significance_col in frame else 'not_applied', 'effect_operator': '>=' if effect_threshold is not None else 'not_applied', 'base_mean_operator': '>' if 'passes_base_mean' in mapped else 'not_applied'})


@material_export
def enrichment_mapping(recorder, frame, original_ids, analysis_data, *, gene_col, score_col):
    audit = pd.DataFrame({'source_row_number': np.arange(len(frame)), 'input_id': original_ids.to_numpy(), 'tool_resolved_id': frame[gene_col].map(str).str.strip().map(lambda value: value)})
    prepared = analysis_data['gene_name'].reindex(frame.index)
    audit['gsea_prepared_id'] = prepared.to_numpy()
    audit['valid_gsea_row'] = prepared.notna().to_numpy()
    audit['exclusion_reason'] = np.where(audit['valid_gsea_row'], '', 'missing_id_or_score_or_empty_resolved_id; see source table')
    recorder.table('identifier_preparation_audit', audit, role='identifier_mapping')
    recorder.parameters(recorder.current, {'gene_col_actual': gene_col, 'score_col_actual': score_col})


@material_export
def gene_set_audit(recorder, gmt_file, universe, *, min_size, max_size, results=None, method='ora'):
    if recorder is None:
        return
    def save():
        from .task_artifacts import atomic_text
        import csv
        step = recorder.current
        path = recorder.directory / 'steps' / step['id'] / 'gene_set_coverage_audit.csv'
        path.parent.mkdir(parents=True, exist_ok=True)
        tested = set()
        if isinstance(results, pd.DataFrame) and 'Term' in results:
            tested = set(results['Term'].astype(str))
        universe_set = {str(gene).casefold() if method == 'ora' else str(gene) for gene in universe}
        lower_lookup = {}
        for gene in universe:
            lower_lookup.setdefault(str(gene).casefold(), str(gene))
        with open(gmt_file, encoding='utf-8-sig') as source, path.open('w', encoding='utf-8-sig', newline='') as target:
            writer = csv.writer(target)
            writer.writerow(['term', 'library_size', 'effective_overlap_size', 'passes_size', 'returned_by_engine', 'reason'])
            for line in source:
                parts = line.rstrip('\r\n').split('\t')
                if len(parts) < 3:
                    continue
                members = set(g.strip() for g in parts[2:] if g.strip())
                if method == 'ora':
                    effective = {gene.casefold() for gene in members} & universe_set
                else:
                    effective = {gene if gene in universe_set else lower_lookup.get(gene.casefold()) for gene in members}
                    effective.discard(None)
                size_pass = min_size <= len(effective) <= max_size
                returned = parts[0] in tested
                reason = 'returned_result' if returned else 'no_universe_overlap' if not effective else 'effective_size_outside_bounds' if not size_pass else 'not_returned; see engine and collection audit'
                writer.writerow([parts[0], len(members), len(effective), size_pass, returned, reason])
        recorder.artifact(path, role='gene_set_exclusions')
    recorder._guard(save)


@material_export
def ranked_input(recorder, analysis_data, *, actual_ranked=None):
    if recorder is None:
        return
    original = analysis_data[['gene_name', 'log2fc']].copy()
    scores, selected_rows = {}, {}
    for row, (gene, value) in enumerate(zip(original['gene_name'], original['log2fc'])):
        gene = gene.strip()
        if gene and not pd.isna(value) and (gene not in scores or abs(value) > abs(scores[gene])):
            scores[gene], selected_rows[gene] = value, row
    ranked = actual_ranked if actual_ranked is not None else sorted(scores.items(), key=lambda item: item[1], reverse=True)
    recorder.table('gsea_actual_ranked_input', pd.DataFrame(ranked, columns=['gene_name', 'rank_score']), role='ranked_input')
    audit = original.copy()
    audit.insert(0, 'source_row_number', np.arange(len(audit)))
    audit['resolved_id'] = audit['gene_name'].str.strip()
    audit['retained'] = [selected_rows.get(gene) == row for row, gene in enumerate(audit['resolved_id'])]
    audit['exclusion_reason'] = ['' if keep else 'empty_gene_id' if not gene else 'missing_rank_score' if pd.isna(value) else 'duplicate_smaller_absolute_score_or_later_tie' for gene, value, keep in zip(audit['resolved_id'], audit['log2fc'], audit['retained'])]
    recorder.table('gsea_rank_input_audit', audit, role='rank_audit')
    recorder.parameters(recorder.current, {'rank_order': 'descending', 'rank_col_actual': 'log2fc (prepared from the requested score column)', 'duplicate_id_policy': 'maximum absolute score; first on equal absolute score', 'ranked_gene_count': len(ranked)})
