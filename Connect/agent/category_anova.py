"""ANOVA for a metadata category, keeping biological samples as observations."""
from __future__ import annotations

import warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


def analyze_category_expression(expression, metadata, factors):
    """Return a sample-summary omnibus and separate per-feature tests.

    expression is samples x features, on a nonnegative normalized linear scale.
    An unspecified scalar response is resolved as each sample's mean log2(x+1).
    This is an explicit descriptive assumption, not a genome-wide DEG p-value.
    """
    if not factors or any(column not in metadata for column in factors):
        raise ValueError('Category factors must be present in sample metadata.')
    if expression.index.has_duplicates or expression.columns.has_duplicates or metadata.index.has_duplicates:
        raise ValueError('Category ANOVA requires unique sample and feature identifiers.')
    if set(expression.index) != set(metadata.index):
        raise ValueError('Category ANOVA sample metadata must match expression samples.')
    metadata = metadata.loc[expression.index, list(factors)].copy()
    if metadata.isna().any().any():
        raise ValueError('Category ANOVA factors contain missing labels.')
    values = expression.apply(pd.to_numeric, errors='coerce').to_numpy(dtype=float)
    if not values.size or not np.isfinite(values).all() or (values < 0).any():
        raise ValueError('Category expression must contain finite nonnegative normalized values.')
    # Group by tuples rather than concatenated strings to avoid label collisions.
    keys = list(metadata.astype(str).itertuples(index=False, name=None))
    levels = list(dict.fromkeys(keys))
    indices = [np.array([i for i, key in enumerate(keys) if key == level]) for level in levels]
    if len(levels) < 2 or any(len(index) < 2 for index in indices):
        raise ValueError('Category ANOVA needs at least two categories and two samples per category.')
    logged = np.log2(values + 1.0)
    sample_mean = logged.mean(axis=1)
    groups = [sample_mean[index] for index in indices]
    if not np.var(sample_mean) > 0:
        raise ValueError('The sample-level expression summary has zero variance.')
    omnibus = stats.f_oneway(*groups)
    grand_mean = float(sample_mean.mean())
    between = float(sum(len(group) * (group.mean() - grand_mean) ** 2 for group in groups))
    within = float(sum(np.square(group - group.mean()).sum() for group in groups))
    df_between, df_within = len(levels) - 1, len(values) - len(levels)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', stats.ConstantInputWarning)
        features = stats.f_oneway(*[logged[index] for index in indices], axis=0)
    per_feature = pd.DataFrame({'F': features.statistic, 'pvalue': features.pvalue}, index=expression.columns)
    finite = np.isfinite(per_feature['pvalue'])
    per_feature['padj'] = np.nan
    if finite.any():
        per_feature.loc[finite, 'padj'] = multipletests(per_feature.loc[finite, 'pvalue'], method='fdr_bh')[1]
    per_feature.index.name = expression.columns.name or 'feature'
    sample_table = metadata.copy()
    sample_table['Category'] = [' | '.join(key) for key in keys]
    sample_table['mean_log2_normalized_expression'] = sample_mean
    category_table = pd.DataFrame([
        {**dict(zip(factors, level)), 'Category': ' | '.join(level),
         'samples': len(index), 'mean': float(sample_mean[index].mean()),
         'sd': float(sample_mean[index].std(ddof=1))}
        for level, index in zip(levels, indices)])
    anova_table = pd.DataFrame([
        {'effect': 'Category', 'sum_sq': between, 'df': df_between,
         'mean_sq': between / df_between, 'F': float(omnibus.statistic), 'pvalue': float(omnibus.pvalue)},
        {'effect': 'Residual', 'sum_sq': within, 'df': df_within,
         'mean_sq': within / df_within, 'F': np.nan, 'pvalue': np.nan},
    ])
    return {'f_statistic': float(omnibus.statistic), 'p_value': float(omnibus.pvalue),
            'sample_count': len(values), 'feature_count': values.shape[1], 'category_count': len(levels),
            'factors': list(factors), 'response': 'per-sample mean log2(normalized expression + 1)',
            'response_policy': 'sample_mean_log2_v1',
            'assumptions': ['The question did not specify a scalar response. The Agent selected the per-sample mean log2(normalized expression + 1) for the single overall p-value.',
                            'The overall p-value tests this sample summary, not the number of differentially expressed genes. Separate per-feature ANOVA p-values and BH adjustments are supplied.',
                            'One-way ANOVA assumes independent samples and equal residual variances; pairing and covariates are not modeled.'],
            'samples': sample_table, 'categories': category_table,
            'anova_table': anova_table, 'per_feature': per_feature}
