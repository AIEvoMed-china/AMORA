"""Agent result adapter for the native R limma-voom bridge."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from function.covariate_design import prepare_covariates, build_linear_design
    from function.r_voom import run_r_voom
except ImportError:
    from Connect.function.covariate_design import prepare_covariates, build_linear_design
    from Connect.function.r_voom import run_r_voom


VOOM_DEFAULTS = {
    'voom_normalization': 'TMM', 'voom_normalize_method': 'none',
    'voom_span': 0.5, 'voom_adaptive_span': True, 'voom_filter_by_expr': True,
    'voom_min_count': 10, 'voom_min_total_count': 15,
    'voom_large_n': 10, 'voom_min_prop': 0.7,
    'voom_robust': False, 'voom_trend': False, 'voom_timeout': 1800,
}


def run_voom_analysis(data, conditions, test_group, control_group, *, args,
                      batch_info=None, metadata=None, metadata_sample_col=None,
                      continuous_covariates=None, categorical_covariates=None,
                      standardize_covariates=True, p_adjust_method='BH',
                      diagnostics_dir=None):
    if test_group == control_group or test_group not in conditions or control_group not in conditions:
        raise ValueError('voom requires distinct test_group and control_group present in conditions.')
    if 'GeneID' not in data:
        raise ValueError('voom requires a GeneID identifier column.')
    if data['GeneID'].isna().any() or data['GeneID'].astype(str).str.strip().eq('').any():
        raise ValueError('voom feature identifiers cannot be missing or blank.')
    samples, labels = [], []
    for group, members in conditions.items():
        if not members:
            raise ValueError(f'voom group {group!r} has no samples.')
        samples.extend(members)
        labels.extend([str(group)] * len(members))
    if len(samples) != len(set(samples)):
        raise ValueError('Each voom sample must occur in exactly one group.')
    missing = [sample for sample in samples if sample not in data]
    if missing:
        raise ValueError(f'voom samples are missing from the matrix: {missing}')
    batch_method = str(args.get('batch_correction_method') or ('design' if batch_info else 'none'))
    if batch_method not in {'design', 'none'}:
        raise ValueError('voom supports batch adjustment in the design; use batch_correction_method="design" or "none".')
    prepared = prepare_covariates(
        metadata, samples, continuous_covariates=continuous_covariates,
        categorical_covariates=categorical_covariates,
        sample_column=metadata_sample_col, standardize=standardize_covariates,
        batch_info=batch_info if batch_method == 'design' else None)
    design = build_linear_design(prepared, labels, reference_group=control_group)
    matrix = pd.DataFrame(design.matrix, index=samples, columns=design.column_names)
    counts = data.set_index('GeneID')[samples]
    options = {key.removeprefix('voom_'): args.get(key, default) for key, default in VOOM_DEFAULTS.items()}
    fitted = run_r_voom(counts, matrix, design.group_columns[str(test_group)],
                        p_adjust_method=p_adjust_method, rscript_path=args.get('rscript_path'), **options)
    result = fitted['results'].copy()
    result['log2fc_raw'] = result['log2fc']
    result['lfcSE_raw'] = result['se']
    result['lfc_shrinkage_requested'] = 'none'
    result['lfc_shrinkage_method'] = 'none'
    result['lfc_shrinkage_status'] = 'not_requested'
    result['analysis_method'] = 'limma_voom_covariate' if prepared.terms else 'limma_voom'
    result['analysis_engine'] = 'r_limma_voom'
    result['model_formula'] = '~ ' + ' + '.join(design.column_names[1:])
    result['design_rank'] = design.report['design_rank']
    result['pvalue_source'] = 'native R limma-voom weighted moderated t-test'
    result['log2fc_source'] = 'unshrunk R limma-voom weighted linear-model coefficient'
    for sample in samples:
        result[f'{sample}_original'] = counts[sample]
        result[f'{sample}_processed'] = fitted['log_cpm'][sample].reindex(counts.index)
    runtime = {**fitted['runtime'], 'design': design.report,
               'test_group': str(test_group), 'control_group': str(control_group),
               'contrast_direction': 'test_group - control_group',
               'lfc_shrinkage': 'none', 'observation_weights_used': True,
               'missing_value_policy': 'reject', 'filtered_pvalues': 'NA',
               'p_adjust_scope': 'retained features only'}
    files = []
    if diagnostics_dir is not None:
        folder = Path(diagnostics_dir)
        folder.mkdir(parents=True, exist_ok=True)
        tables = {
            'voom_weights.csv': fitted['weights'], 'voom_log2cpm.csv': fitted['log_cpm'],
            'voom_sample_normalization.csv': fitted['sample_normalization'],
            'voom_filter_status.csv': fitted['filter_status'], 'voom_design_matrix.csv': matrix,
            'voom_trend_points.csv': fitted['trend_points'], 'voom_trend_line.csv': fitted['trend_line'],
        }
        for name, table in tables.items():
            path = folder / name
            table.to_csv(path, encoding='utf-8-sig', index_label='id')
            files.append(str(path))
        path = folder / 'voom_runtime.json'
        path.write_text(json.dumps(runtime, ensure_ascii=False, indent=2,
                        default=lambda value: value.item() if isinstance(value, np.generic) else str(value)),
                        encoding='utf-8')
        files.append(str(path))
    result.attrs['voom_runtime'] = runtime
    result.attrs['voom_files'] = files
    return result
