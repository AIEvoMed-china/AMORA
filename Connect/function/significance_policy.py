"""Question-directed row selection shared by Agent queries and ORA inputs.

Explicit thresholds are never relaxed. An unspecified significance requirement
uses BH, raw P, then the complete candidate set, retaining all non-P filters.
Ranking alone does not impose a significance cutoff.
"""
from __future__ import annotations

import re
from typing import Any, Mapping

import numpy as np
import pandas as pd

POLICY_VERSION = 1
ALIASES = {
    'adjusted': ('padj', 'fdr', 'p.adjust', 'qvalue', 'q_value', 'q.value', 'adj_p_value',
                 'adjusted_pvalue', 'adjusted_p_value', 'adjusted p-value', 'adj.p.val', '_q'),
    'raw': ('pvalue', 'p_value', 'p.value', 'pval', 'p-value', 'p-value', 'pval', '_p'),
    'lfc': ('log2foldchange', 'log2fc', 'log2_fold_change', 'log2(fold_change)', 'logfc', '_effect'),
    'base_mean': ('basemean', 'base_mean', 'base mean'),
}
_NUMBER = r'(?:\d*\.)?\d+(?:e[-+]?\d+)?'
_METRIC = (r'bh(?:[- ]adjusted)?(?:\s+p(?:[-_ ]?value)?)?|p[._]?adj(?:ust(?:ed)?)?|'
           r'adjusted[-_ ]*p(?:[-_. ]?(?:val(?:ue)?))?|adj[._ ]*p(?:[._ ]?val(?:ue)?)?|'
           r'padj|fdr|q[-_ .]?value|校正(?:后)?\s*p(?:值)?|调整(?:后)?\s*p(?:值)?|'
           r'raw\s+p(?:[-_ ]?value)?|原始\s*p(?:值)?|p[-_ .]?val(?:ue)?|p(?:值)?|'
           r'base\s*mean|log\s*2\s*fold\s*change|log2foldchange|log\s*2\s*fc|logfc|lfc|'
           r'表达量|表达均值')
_COMPARISON = re.compile(
    rf'(?<![A-Za-z0-9_])(?P<metric>{_METRIC})\s*(?:\||\))?\s*(?:value\s*)?'
    rf'(?P<op><=|>=|<|>|≤|≥|=|less\s+than(?:\s+or\s+equal\s+to)?|'
    rf'greater\s+than(?:\s+or\s+equal\s+to)?|below|above|小于(?:等于)?|大于(?:等于)?)\s*'
    rf'(?P<value>{_NUMBER})', re.I)
_ENTITIES = re.compile(r'\b(?:genes?|degs?|pathways?|terms?|process(?:es)?|go)\b|基因|通路|条目|本体', re.I)


def _scope(text: str, start: int, end: int, *, adjective: bool = False) -> str | None:
    nearby = []
    if adjective:
        following = _ENTITIES.search(text, end, min(len(text), end+65))
        if following and not re.search(r'[;!?。；]', text[end:following.start()]):
            return 'gene' if re.fullmatch(r'genes?|degs?|基因', following.group(), re.I) else 'pathway'
    for m in _ENTITIES.finditer(text, max(0, start-80), min(len(text), end+65)):
        distance = start-m.end() if m.end() <= start else m.start()-end
        # A parenthetical threshold immediately after a gene noun is common.
        if distance >= 0:
            entity = 'gene' if re.fullmatch(r'genes?|degs?|基因', m.group(), re.I) else 'pathway'
            nearby.append((distance, entity))
    return min(nearby)[1] if nearby else None


def _operator(value: str) -> str:
    value = value.casefold()
    if value in ('≤', '<=') or ('less' in value and 'equal' in value) or value == '小于等于': return '<='
    if value in ('≥', '>=') or ('greater' in value and 'equal' in value) or value == '大于等于': return '>='
    if value in ('<', 'below', '小于') or 'less' in value: return '<'
    if value in ('>', 'above', '大于') or 'greater' in value: return '>'
    return '='


def policy_from_question(question: str, *, scope: str = 'gene',
                         default_significant: bool = False) -> dict[str, Any]:
    """Parse only the requested population's thresholds, separately per stage."""
    text = str(question or '').casefold().replace('＜', '<').replace('＞', '>')
    text = re.sub(r'(?<=\w)[−–](?=\d)', '-', text)
    constraints = []
    for m in _COMPARISON.finditer(text):
        metric = m['metric']
        if re.search(r'base\s*mean|表达', metric): kind = 'base_mean'
        elif re.search(r'lfc|log.*(?:fc|fold)', metric): kind = 'lfc'
        elif re.search(r'bh|padj|adjust|adj|fdr|q|校正|调整', metric): kind = 'adjusted'
        else: kind = 'raw'
        local_scope = 'gene' if kind in ('lfc', 'base_mean') else (_scope(text, m.start(), m.end()) or 'gene')
        if local_scope and local_scope != scope: continue
        prefix = text[max(0, m.start()-65):m.start()]
        if re.search(r'(?:without\s+filtering\s+(?:by|on)|do\s+not\s+filter\s+(?:by|on)|不按|不要按)\s*$', prefix):
            continue
        absolute = kind == 'lfc' and bool(re.search(
            r'absolute\s*$|abs[.(\s]*$|绝对值\s*$|\|\s*$', prefix)
            or '|' in m.group())
        constraints.append({'kind': kind, 'operator': _operator(m['op']),
                            'threshold': float(m['value']), 'absolute': absolute})
    requires = False
    for m in re.finditer(r'\bsignificant(?:ly)?\b|显著', text):
        before = text[max(0, m.start()-60):m.start()]
        if re.search(r'(?:most\s+(?:statistically\s+)?|最(?:为)?)$', before): continue
        if re.search(r'(?:non[- ]?|not\s+|without\s+requiring\s+|不要求|无需|不必|非)$', before): continue
        context = text[max(0, m.start()-60):min(len(text), m.end()+65)]
        if re.search(r'(?:without\s+(?:restricting|filtering)|do\s+not\s+restrict|包括不显著|不限于显著|不(?:要)?(?:只|仅|限|局限).{0,12}显著)', context): continue
        local_scope = _scope(text, m.start(), m.end(), adjective=True)
        if local_scope in (None, scope): requires = True
    p_constraints = [c for c in constraints if c['kind'] in ('raw', 'adjusted')]
    # A named statistic without a number still fixes the metric: no fallback.
    named_metric = None
    if requires and not p_constraints:
        for m in re.finditer(r'\b(?:bh|fdr|padj)\b|adjusted\s+p|raw\s+p|原始\s*p|校正(?:后)?\s*p', text):
            if _scope(text, m.start(), m.end()) not in (None, scope): continue
            named_metric = 'raw' if re.search(r'raw|原始', m.group()) else 'adjusted'
        if named_metric:
            constraints.append({'kind': named_metric, 'operator': '<', 'threshold': .05, 'absolute': False})
    if scope == 'gene':
        up = bool(re.search(r'\bup[-\s]?regulated\b|上调', text))
        down = bool(re.search(r'\bdown[-\s]?regulated\b|下调', text))
        if up != down:
            constraints.append({'kind':'lfc', 'operator':'>' if up else '<', 'threshold':0., 'absolute':False})
    mode = 'explicit' if any(c['kind'] in ('raw','adjusted') for c in constraints) else (
        'prefer_bh' if requires or default_significant else 'none')
    return {'schema_version': POLICY_VERSION, 'scope': scope, 'mode': mode,
            'constraints': constraints, 'requires_significance': requires,
            'default_significant': bool(default_significant), 'default_threshold': .05,
            'fallback_order': ['adjusted', 'raw', 'none'] if mode == 'prefer_bh' else [],
            'source': 'question' if requires or constraints else ('foreground_definition' if default_significant else 'no_significance_restriction')}


def numeric_column(frame: pd.DataFrame, kind: str, preferred: Mapping[str, str] | None = None):
    lookup = {str(c).strip().casefold(): c for c in frame.columns}
    names = ([preferred[kind]] if preferred and preferred.get(kind) else []) + list(ALIASES[kind])
    return next((lookup[str(name).casefold()] for name in names if str(name).casefold() in lookup), None)


def _compare(values: pd.Series, operator: str, threshold: float) -> pd.Series:
    methods = {'<':'lt','<=':'le','>':'gt','>=':'ge','=':'eq','==':'eq'}
    if operator not in methods: raise ValueError(f'Unsupported filter operator: {operator}')
    finite = pd.Series(np.isfinite(values.to_numpy(dtype=float)), index=values.index)
    return finite & getattr(values, methods[operator])(float(threshold))


def select_rows(frame: pd.DataFrame, policy: Mapping[str, Any], *,
                base_mask: pd.Series | None = None,
                columns: Mapping[str, str] | None = None) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Apply hard constraints first; fallback can relax only an implicit P filter."""
    mode = policy.get('mode', 'none')
    if mode not in ('none','explicit','prefer_bh'): raise ValueError(f'Unknown significance mode: {mode}')
    mask = pd.Series(True, index=frame.index) if base_mask is None else base_mask.reindex(frame.index).fillna(False).astype(bool)
    audit = {'policy': dict(policy), 'input_rows': len(frame), 'fallback_used': False, 'stages': []}
    constraints = list(policy.get('constraints') or [])
    def values(kind):
        col = numeric_column(frame, kind, columns)
        if col is None: raise ValueError(f'The requested {kind} filter has no matching column.')
        return pd.to_numeric(frame[col], errors='coerce'), str(col)
    for c in constraints:
        if c['kind'] in ('raw','adjusted'): continue
        v,col = values(c['kind'])
        mask &= _compare(v.abs() if c.get('absolute') else v, c['operator'], c['threshold'])
    audit['candidate_rows_after_non_p_filters'] = int(mask.sum())
    if mode == 'explicit':
        for c in constraints:
            if c['kind'] not in ('raw','adjusted'): continue
            v,col = values(c['kind'])
            mask &= _compare(v,c['operator'],c['threshold'])
            audit['stages'].append({'metric':c['kind'],'column':col,'operator':c['operator'],
                                    'threshold':c['threshold'],'selected_rows':int(mask.sum())})
        audit['effective_metric'] = 'explicit'
        audit['effective_columns'] = [stage['column'] for stage in audit['stages']]
        audit['effective_column'] = audit['effective_columns'][0] if len(audit['effective_columns']) == 1 else None
    elif mode == 'prefer_bh':
        threshold = float(policy.get('default_threshold',.05))
        for kind in ('adjusted','raw','none'):
            col = numeric_column(frame,kind,columns) if kind != 'none' else None
            if kind != 'none' and col is None:
                audit['stages'].append({'metric':kind,'column':None,'selected_rows':0,'missing_column':True})
                continue
            selected = mask if kind == 'none' else mask & _compare(pd.to_numeric(frame[col],errors='coerce'),'<',threshold)
            audit['stages'].append({'metric':kind,'column':str(col) if col is not None else None,
                                    'threshold':threshold if kind != 'none' else None,'operator':'<' if kind != 'none' else None,
                                    'selected_rows':int(selected.sum())})
            if selected.any() or kind == 'none':
                mask = selected
                audit['effective_metric'] = kind
                audit['effective_column'] = str(col) if col is not None else None
                audit['fallback_used'] = kind != 'adjusted'
                break
    else:
        audit['effective_metric'] = 'none'
    audit['selected_rows'] = int(mask.sum())
    audit['significance_claim'] = (any(c['kind'] in ('raw','adjusted') and c['operator'] in ('<','<=')
                                     and c['threshold'] <= .05 for c in constraints)
                                    if mode == 'explicit' else audit['effective_metric'] != 'none')
    if audit['effective_metric'] == 'none':
        audit['selection_note'] = ('BH and raw P retained no candidates; used every candidate satisfying the explicit non-P constraints.'
                                   if audit['fallback_used'] else 'The request imposes no significance cutoff; all candidates satisfying other constraints are eligible.')
    elif audit['effective_metric'] == 'raw' and audit['fallback_used']:
        audit['selection_note'] = 'BH retained no candidates; used raw P<0.05 while preserving all explicit non-P constraints.'
    else:
        audit['selection_note'] = 'Applied the requested constraints without relaxing explicit thresholds.'
    return frame.loc[mask].copy(), audit
