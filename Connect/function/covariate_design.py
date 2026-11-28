"""Shared covariate preparation and design-matrix helpers for AMORA.

The GUI, Agent, PyDESeq2, and linear-model paths all use this module so that
sample alignment, missing-value handling, scaling, and rank checks are
consistent.  Covariates are opt-in; an empty selection reproduces the legacy
group-only design.
"""

from dataclasses import dataclass
import re

import numpy as np
import pandas as pd


@dataclass
class PreparedCovariates:
    metadata: pd.DataFrame
    terms: list
    continuous_terms: list
    categorical_terms: list
    source_columns: dict
    report: dict


@dataclass
class LinearDesign:
    matrix: np.ndarray
    reduced_matrix: np.ndarray
    column_names: list
    group_columns: dict
    reference_group: str
    report: dict


def _string_list(values):
    if values is None:
        return []
    if isinstance(values, str):
        values = [item.strip() for item in values.split(',')]
    return list(dict.fromkeys(str(item).strip() for item in values if str(item).strip()))


def _metadata_index(metadata, sample_column=None):
    if metadata is None:
        return None
    frame = metadata.copy()
    if sample_column:
        if sample_column not in frame.columns:
            raise ValueError(f'Metadata sample column is missing: {sample_column}')
        samples = frame[sample_column]
    else:
        samples = frame.index
    if pd.isna(samples).any():
        raise ValueError('Metadata sample identifiers cannot be empty.')
    # Treat common sample-ID punctuation variants as equivalent.  Metadata
    # exports often use ``3-1`` while expression matrices use ``3_1``.
    samples = pd.Index(
        [re.sub(r"[-\s]+", "_", str(value).strip()) for value in samples],
        name='sample',
    )
    if (samples == '').any():
        raise ValueError('Metadata sample identifiers cannot be blank.')
    if samples.duplicated().any():
        duplicates = samples[samples.duplicated(keep=False)].unique().tolist()
        raise ValueError('Metadata contains duplicate sample identifiers: ' + ', '.join(duplicates[:20]))
    frame.index = samples
    return frame


def _batch_labels(sample_order, batch_info):
    if not batch_info:
        return None
    sample_to_batch = {}
    for batch, members in batch_info.items():
        for sample in members:
            sample = str(sample)
            if sample in sample_to_batch and sample_to_batch[sample] != str(batch):
                raise ValueError(f'Sample {sample} occurs in more than one batch.')
            sample_to_batch[sample] = str(batch)
    missing = [sample for sample in sample_order if str(sample) not in sample_to_batch]
    if missing:
        raise ValueError('Samples missing from batch configuration: ' + ', '.join(map(str, missing[:20])))
    return pd.Series([sample_to_batch[str(sample)] for sample in sample_order], index=sample_order)


def prepare_covariates(
    metadata,
    sample_order,
    *,
    continuous_covariates=None,
    categorical_covariates=None,
    sample_column=None,
    standardize=True,
    batch_info=None,
):
    """Align and validate selected covariates for the requested samples.

    Missing selected values are rejected rather than imputed. Continuous
    variables use sample-SD z-scaling, matching R's ``scale`` convention.
    Internal safe names keep formula parsing independent of user column names.
    """
    samples = [re.sub(r"[-\s]+", "_", str(sample).strip()) for sample in sample_order]
    if len(samples) != len(set(samples)):
        raise ValueError('Each analysis sample must occur exactly once.')
    continuous = _string_list(continuous_covariates)
    categorical = _string_list(categorical_covariates)
    overlap = sorted(set(continuous) & set(categorical))
    if overlap:
        raise ValueError('A covariate cannot be both continuous and categorical: ' + ', '.join(overlap))

    frame = _metadata_index(metadata, sample_column=sample_column)
    selected = continuous + categorical
    if selected and frame is None:
        raise ValueError('Selected covariates require a sample metadata/group file.')
    if frame is not None:
        missing_columns = [column for column in selected if column not in frame.columns]
        if missing_columns:
            raise ValueError('Metadata covariate columns are missing: ' + ', '.join(missing_columns))
        missing_samples = [sample for sample in samples if sample not in frame.index]
        if missing_samples:
            raise ValueError('Metadata is missing analysis samples: ' + ', '.join(missing_samples[:20]))
        aligned = frame.reindex(samples)
    else:
        aligned = pd.DataFrame(index=pd.Index(samples, name='sample'))

    prepared = pd.DataFrame(index=pd.Index(samples, name='sample'))
    terms = []
    continuous_terms = []
    categorical_terms = []
    source_columns = {}
    scaling = {}
    categorical_levels = {}

    for position, column in enumerate(continuous, 1):
        values = pd.to_numeric(aligned[column], errors='coerce')
        invalid = values.isna() | ~np.isfinite(values.to_numpy(dtype=float))
        if invalid.any():
            bad = values.index[invalid].tolist()
            raise ValueError(f'Continuous covariate {column!r} has missing/non-numeric values for: ' + ', '.join(bad[:20]))
        mean = float(values.mean())
        sd = float(values.std(ddof=1))
        if not np.isfinite(sd) or sd <= np.finfo(float).eps:
            raise ValueError(f'Continuous covariate {column!r} has zero variance.')
        internal = f'cov_cont_{position}'
        prepared[internal] = (values - mean) / sd if standardize else values.astype(float)
        terms.append(internal)
        continuous_terms.append(internal)
        source_columns[internal] = column
        scaling[column] = {
            'standardized': bool(standardize),
            'mean': mean,
            'sample_sd': sd,
        }

    for position, column in enumerate(categorical, 1):
        values = aligned[column]
        if values.isna().any():
            bad = values.index[values.isna()].tolist()
            raise ValueError(f'Categorical covariate {column!r} has missing values for: ' + ', '.join(bad[:20]))
        values = values.astype(str).str.strip()
        if (values == '').any():
            bad = values.index[values == ''].tolist()
            raise ValueError(f'Categorical covariate {column!r} has blank values for: ' + ', '.join(bad[:20]))
        levels = sorted(values.unique().tolist(), key=lambda value: value.casefold())
        if len(levels) < 2:
            raise ValueError(f'Categorical covariate {column!r} has only one level.')
        internal = f'cov_cat_{position}'
        prepared[internal] = pd.Categorical(values, categories=levels)
        terms.append(internal)
        categorical_terms.append(internal)
        source_columns[internal] = column
        categorical_levels[column] = levels

    batch_values = _batch_labels(samples, batch_info)
    if batch_values is not None:
        if any(re.search(r'batch', column, re.IGNORECASE) for column in categorical):
            raise ValueError(
                'Batch is selected both in Batch Correction and as a categorical covariate. '
                'Use only one model-design batch setting.'
            )
        levels = sorted(batch_values.unique().tolist(), key=lambda value: value.casefold())
        if len(levels) < 2:
            raise ValueError('Batch design requires at least two batches.')
        internal = 'cov_batch'
        prepared[internal] = pd.Categorical(batch_values, categories=levels)
        terms.append(internal)
        categorical_terms.append(internal)
        source_columns[internal] = 'batch'
        categorical_levels['batch'] = levels

    report = {
        'samples_used': samples,
        'continuous_covariates': continuous,
        'categorical_covariates': categorical,
        'standardize_continuous': bool(standardize),
        'scaling': scaling,
        'categorical_levels': categorical_levels,
        'internal_term_mapping': dict(source_columns),
        'batch_in_design': batch_values is not None,
    }
    return PreparedCovariates(
        metadata=prepared,
        terms=terms,
        continuous_terms=continuous_terms,
        categorical_terms=categorical_terms,
        source_columns=source_columns,
        report=report,
    )


def build_linear_design(prepared, group_labels, *, reference_group):
    """Build full and covariate-only matrices for OLS/ANCOVA."""
    labels = pd.Series([str(value) for value in group_labels], index=prepared.metadata.index)
    reference = str(reference_group)
    levels = sorted(labels.unique().tolist(), key=lambda value: value.casefold())
    if reference not in levels:
        raise ValueError(f'Reference group {reference!r} is absent from the selected samples.')
    levels = [reference] + [level for level in levels if level != reference]
    if len(levels) < 2:
        raise ValueError('At least two groups are required.')

    columns = [np.ones(len(labels), dtype=float)]
    names = ['Intercept']
    for term in prepared.continuous_terms:
        columns.append(prepared.metadata[term].to_numpy(dtype=float))
        names.append(prepared.source_columns[term])
    for term in prepared.categorical_terms:
        series = prepared.metadata[term]
        categories = list(series.cat.categories)
        for level in categories[1:]:
            columns.append((series.astype(str).to_numpy() == str(level)).astype(float))
            names.append(f'{prepared.source_columns[term]}[{level}]')

    reduced_count = len(columns)
    group_columns = {}
    for level in levels[1:]:
        group_columns[level] = len(columns)
        columns.append((labels.to_numpy() == level).astype(float))
        names.append(f'condition[{level}]')

    matrix = np.column_stack(columns)
    reduced = matrix[:, :reduced_count]
    rank = int(np.linalg.matrix_rank(matrix))
    reduced_rank = int(np.linalg.matrix_rank(reduced))
    if rank < matrix.shape[1]:
        raise ValueError(
            'The covariate design matrix is rank deficient. A covariate may be '
            'confounded with group, batch, or another covariate.'
        )
    residual_df = int(matrix.shape[0] - rank)
    if residual_df <= 0:
        raise ValueError(
            f'Not enough residual degrees of freedom: {matrix.shape[0]} samples '
            f'for {matrix.shape[1]} model coefficients.'
        )
    report = dict(prepared.report)
    report.update({
        'reference_group': reference,
        'group_levels': levels,
        'design_columns': names,
        'design_rank': rank,
        'reduced_rank': reduced_rank,
        'residual_df': residual_df,
        'condition_number': float(np.linalg.cond(matrix)),
    })
    return LinearDesign(
        matrix=matrix,
        reduced_matrix=reduced,
        column_names=names,
        group_columns=group_columns,
        reference_group=reference,
        report=report,
    )


def covariate_formula(prepared, condition_term='condition'):
    terms = list(prepared.terms) + [str(condition_term)]
    return '~ ' + ' + '.join(terms)
