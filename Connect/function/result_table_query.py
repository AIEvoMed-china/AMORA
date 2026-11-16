"""Deterministic result-table queries shared by local Agent callers.

Only declarative operations on saved columns are accepted. Queries never refit
models, change correction methods, or impose implicit significance cutoffs.
"""
from __future__ import annotations

import re
from typing import Any

import numpy as np
import pandas as pd


_ALIASES = (
    ('padj', 'fdr', 'qvalue', 'q_value', 'qval', 'adj.p.val', 'p.adjust', 'adjusted_pvalue',
     'adjusted_p_value', 'adj_p_value', 'fdr q-val', 'fdr q-value', 'bh'),
    ('pvalue', 'p_value', 'p.value', 'pval', 'p_val', 'p-value', 'raw_pvalue', 'nom p-val'),
    ('log2fc', 'logfc', 'log2foldchange', 'log2_fold_change', 'lfc'),
    ('basemean', 'base_mean'),
    ('gene_name', 'gene', 'symbol'),
    ('gene_id', 'geneid'),
)


def resolve_column(frame: pd.DataFrame, name: str) -> str:
    """Exact names win; aliases never silently resolve ambiguous columns."""
    if name in frame.columns:
        return name
    target = str(name).strip().casefold()
    candidates = [c for c in frame if str(c).strip().casefold() == target]
    if not candidates:
        for group in _ALIASES:
            if target in group:
                candidates = [c for c in frame if str(c).strip().casefold() in group]
                break
    if len(candidates) != 1:
        raise ValueError(f'Column {name!r} is missing or ambiguous; available columns: {list(frame.columns)}')
    return candidates[0]


def _numeric(series: pd.Series, column: str) -> pd.Series:
    values = pd.to_numeric(series, errors='coerce')
    bad = series.notna() & values.isna()
    if bad.any():
        raise ValueError(f'Column {column!r} contains {int(bad.sum())} non-numeric values; numeric query was not applied.')
    return values


def _integer(value: Any, name: str, *, default=None):
    if value is None:
        return default
    if isinstance(value, bool) or not str(value).isdigit():
        raise ValueError(f'{name} must be a non-negative integer.')
    return int(value)


def _boolean(value: Any, name: str, default=False):
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    raise ValueError(f'{name} must be true or false.')


def _predicate(frame: pd.DataFrame, clause: dict, audit: list) -> pd.Series:
    if not isinstance(clause, dict):
        raise ValueError('Each filter must be an object.')
    groups = [key for key in ('all', 'any') if key in clause]
    if groups:
        if len(groups) != 1 or len(clause) != 1 or not isinstance(clause[groups[0]], list):
            raise ValueError('A filter group must contain only all:[...] or any:[...].')
        masks = [_predicate(frame, c, audit) for c in clause[groups[0]]]
        result = pd.Series(groups[0] == 'all', index=frame.index)
        for mask in masks:
            result = result & mask if groups[0] == 'all' else result | mask
        return result
    column = resolve_column(frame, clause.get('column', ''))
    op = clause.get('operator', clause.get('op', '=='))
    aliases = {'=': '==', 'eq': '==', 'ne': '!=', 'lt': '<', 'le': '<=', 'gt': '>', 'ge': '>=',
               'is_null': 'isna', 'not_null': 'notna'}
    op = aliases.get(op, op)
    series = frame[column]
    value = clause.get('value')
    absolute = _boolean(clause.get('absolute'), 'absolute')
    kind = clause.get('type', 'auto')
    if kind not in ('auto', 'number', 'text'):
        raise ValueError('Filter type must be auto, number, or text.')
    numeric = absolute or kind == 'number' or (kind == 'auto' and (
        op in ('<', '<=', '>', '>=', 'between') or
        isinstance(value, (int, float)) and not isinstance(value, bool)))
    if numeric:
        series = _numeric(series, column)
        if absolute:
            series = series.abs()
        if op not in ('isna', 'notna'):
            try:
                value = [float(v) for v in value] if op in ('in', 'not_in', 'between') else float(value)
            except (TypeError, ValueError):
                raise ValueError(f'Filter {column} {op} requires numeric values.') from None
    elif kind == 'text' or op in ('contains', 'starts_with', 'ends_with') or (
        kind == 'auto' and (isinstance(value, str) or
                            isinstance(value, list) and all(isinstance(v, str) for v in value))
    ):
        series = series.astype('string')
        if not _boolean(clause.get('case_sensitive'), 'case_sensitive', True):
            series = series.str.casefold()
            value = [str(v).casefold() for v in value] if isinstance(value, list) else str(value).casefold()
    comparisons = {'==': lambda: series == value, '!=': lambda: series != value,
                   '<': lambda: series < value, '<=': lambda: series <= value,
                   '>': lambda: series > value, '>=': lambda: series >= value}
    if op in comparisons:
        mask = comparisons[op]() & series.notna()
    elif op in ('in', 'not_in'):
        if not isinstance(value, list):
            raise ValueError('in / not_in requires a list of values.')
        mask = series.isin(value)
        mask = (mask if op == 'in' else ~mask) & series.notna()
    elif op == 'between':
        if not isinstance(value, list) or len(value) != 2:
            raise ValueError('between requires [lower, upper].')
        mask = series.between(*value, inclusive=clause.get('inclusive', 'both'))
    elif op == 'contains':
        mask = series.str.contains(str(value), regex=False, na=False)
    elif op in ('starts_with', 'ends_with'):
        mask = getattr(series.str, 'startswith' if op == 'starts_with' else 'endswith')(str(value), na=False)
    elif op in ('isna', 'notna'):
        mask = series.isna() if op == 'isna' else series.notna()
    else:
        raise ValueError(f'Unsupported filter operator: {op}')
    audit.append({**clause, 'resolved_column': column, 'effective_operator': op,
                  'matched_rows_in_input': int(mask.fillna(False).sum())})
    return mask.fillna(False)


def query_result_frame(frame: pd.DataFrame, args: dict) -> tuple[pd.DataFrame, dict]:
    """Filter -> aggregate/deduplicate -> sort -> slice -> project, with audit."""
    if not frame.columns.is_unique:
        raise ValueError('Duplicate column names must be disambiguated before querying.')
    work = frame.copy().reset_index(drop=True)
    audit = {'input_rows': len(work), 'input_columns': list(frame.columns),
             'implicit_significance_filter': False, 'filters': []}
    clauses = args.get('filters', [])
    if isinstance(clauses, list):
        clauses = {'all': clauses}
    mask = _predicate(work, clauses, audit['filters'])
    work = work.loc[mask].copy()
    policy = args.get('significance_policy')
    if policy:
        from .significance_policy import select_rows
        work, policy_audit = select_rows(work, policy)
        audit['significance_policy'] = policy_audit
    audit['filtered_rows'] = len(work)
    distinct = args.get('distinct', False)
    if distinct:
        subset = [resolve_column(work, c) for c in distinct] if isinstance(distinct, list) else None
        if distinct is not True and not isinstance(distinct, list):
            raise ValueError('distinct must be true or a list of columns.')
        work = work.drop_duplicates(subset=subset)
    aggregates = args.get('aggregations') or []
    if aggregates:
        group_by = [resolve_column(work, c) for c in args.get('group_by', [])]
        named = {}
        for item in aggregates:
            op = item.get('operator', item.get('op'))
            if op not in ('count', 'size', 'min', 'max', 'mean', 'median', 'sum', 'nunique'):
                raise ValueError(f'Unsupported aggregation: {op}')
            column = resolve_column(work, item.get('column', work.columns[0]))
            if op in ('mean', 'median', 'sum'):
                work[column] = _numeric(work[column], column)
            name = item.get('name') or f'{op}_{column}'
            if name in named or name in group_by:
                raise ValueError(f'Duplicate aggregation output name: {name}')
            named[name] = (column, op)
        if group_by:
            work = work.groupby(group_by, dropna=False, sort=False).agg(**named).reset_index()
        else:
            work = pd.DataFrame([{name: len(work) if op == 'size' else getattr(work[c], op)()
                                  for name, (c, op) in named.items()}])
    sort_spec = args.get('sort_by') or []
    if isinstance(sort_spec, str):
        sort_spec = [sort_spec]
    if isinstance(sort_spec, dict):
        sort_spec = [sort_spec]
    keys = pd.DataFrame(index=work.index)
    ascending = []
    resolved_sort = []
    for i, item in enumerate(sort_spec):
        item = {'column': item} if isinstance(item, str) else item
        column = resolve_column(work, item.get('column', ''))
        series = work[column]
        kind = item.get('type', 'auto')
        absolute = _boolean(item.get('absolute'), 'absolute')
        if kind not in ('auto', 'number', 'text'):
            raise ValueError('Sort type must be auto, number, or text.')
        if kind == 'number' or absolute:
            series = _numeric(series, column)
        elif kind == 'text':
            series = series.astype('string')
        elif pd.api.types.is_object_dtype(series):
            numeric = pd.to_numeric(series, errors='coerce')
            if (series.notna() & numeric.isna()).sum() == 0:
                series = numeric
        keys[i] = series.abs() if absolute else series
        ascending.append(_boolean(item.get('ascending'), 'ascending', _boolean(args.get('ascending'), 'ascending', True)))
        resolved_sort.append({**item, 'resolved_column': column, 'ascending': ascending[-1]})
    if len(keys.columns):
        # The original input position is the last key, preserving ties exactly.
        keys[len(keys.columns)] = np.arange(len(keys))
        order = keys.sort_values(list(keys.columns), ascending=ascending + [True], na_position='last').index
        work = work.loc[order]
    offset = _integer(args.get('offset'), 'offset', default=0)
    limit = _integer(args.get('top_n', args.get('limit')), 'top_n / limit')
    audit.update({'sort_by': resolved_sort, 'tie_policy': 'original row order',
                  'offset': offset, 'limit': limit, 'rows_before_slice': len(work)})
    work = work.iloc[offset:] if limit is None else work.iloc[offset:offset + limit]
    columns = args.get('columns')
    if columns is not None:
        if not isinstance(columns, list):
            raise ValueError('columns must be a list.')
        work = work[[resolve_column(work, c) for c in columns]]
    work = work.reset_index(drop=True)
    audit.update({'output_rows': len(work), 'output_columns': list(work.columns)})
    return work, audit


def infer_significance_ranking(text: str) -> dict | None:
    """Conservative recovery for an omitted standard significance Top-N step.

    Other table operations are specified declaratively by the model, not guessed
    from arbitrary prose. This recovery never overrides a supplied query step.
    """
    text = str(text or '')
    if re.search(r'不要排序|不用排序|do\s+not\s+(?:sort|rank)', text, re.I):
        return None
    if not re.search(r'最显著|most\s+significant|(?:前|top\s*)\s*[0-9一二三四五六七八九十百两]+.{0,24}(?:显著|significant|padj|fdr)|(?:显著|significant).{0,12}(?:前|top\s*)\s*[0-9一二三四五六七八九十百两]+|(?:padj|fdr|pvalue|p[- _]value|p值).{0,30}(?:排序|排名|sort|rank)|(?:排序|排名|sort|rank).{0,30}(?:padj|fdr|pvalue|p[- _]value|p值)', text, re.I):
        return None
    match = re.search(r'(?:前|top)\s*(\d+|[零一二三四五六七八九十百千两]+)', text, re.I)
    top_n = None
    if match:
        value = match[1]
        if value.isdigit():
            top_n = int(value)
        else:
            digits = dict(zip('零一二三四五六七八九两', (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 2)))
            top_n, digit = 0, 0
            for character in value:
                if character in digits:
                    digit = digits[character]
                else:
                    top_n += (digit or 1) * {'十': 10, '百': 100, '千': 1000}[character]
                    digit = 0
            top_n += digit
    elif re.search(r'最显著|most\s+significant', text, re.I):
        top_n = 1
    from .significance_policy import policy_from_question
    scope = 'pathway' if re.search(r'通路|pathway|GO\s+term', text, re.I) and not re.search(r'基因|genes?', text, re.I) else 'gene'
    policy = policy_from_question(text, scope=scope)
    raw = bool(re.search(r'原始\s*p|raw\s+p|按\s*p(?:值|value)|by\s+p[- _]?value', text, re.I))
    if not re.search(r'padj|fdr|\bbh\b|adjusted', text, re.I):
        raw = raw or any(c['kind'] == 'raw' for c in policy.get('constraints', []))
    metric = 'pvalue' if raw else 'padj'
    ascending = not bool(re.search(r'降序|从大到小|descending', text, re.I))
    args = {'sort_by': [{'column': metric, 'type': 'number', 'ascending': ascending}],
            'significance_policy': policy}
    if top_n is not None:
        args['top_n'] = top_n
    return args
