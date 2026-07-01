import math
import os
import re
from collections import defaultdict

import numpy as np
import pandas as pd


_OMICS_LAYER_ORDER = (
    ('transcript', 0),
    ('mrna', 0),
    ('rna', 0),
    ('gene_expression', 0),
    ('phosphoproteom', 2),
    ('phospho', 2),
    ('proteom', 1),
    ('protein', 1),
    ('metabol', 3),
    ('compound', 3),
    ('lipid', 4),
)


def _omics_layer_sort_key(value):
    text = str(value or '').strip().lower()
    for token, rank in _OMICS_LAYER_ORDER:
        if token in text:
            return (rank, text)
    return (99, text)


FEATURE_ALIASES = (
    'feature_name', 'feature_id', 'gene_name', 'gene_symbol', 'gene', 'symbol',
    'geneid', 'GeneID', 'protein', 'protein_name', 'protein_id',
    'protein_accession', 'accession', 'uniprot', 'uniprot_id',
    'metabolite', 'metabolite_name', 'metabolite_id', 'compound',
    'compound_name', 'compound_id', 'hmdb', 'hmdb_id', 'kegg_compound',
    'kegg_compound_id', 'item', 'id', 'ID'
)
GENE_ALIASES = ('gene_name', 'gene_symbol', 'gene', 'symbol', 'GeneID', 'geneid')
PROTEIN_ID_ALIASES = ('uniprot', 'uniprot_id', 'protein_accession', 'accession', 'protein_id', 'protein')
PROTEIN_NAME_ALIASES = ('gene_symbol', 'gene_name', 'gene', 'protein_name', 'protein', 'symbol')
PROTEIN_ALIASES = PROTEIN_ID_ALIASES + PROTEIN_NAME_ALIASES
METABOLITE_ID_ALIASES = ('hmdb', 'hmdb_id', 'kegg_compound', 'kegg_compound_id', 'compound_id', 'metabolite_id')
METABOLITE_NAME_ALIASES = ('metabolite_name', 'metabolite', 'compound_name', 'compound')
METABOLITE_ALIASES = METABOLITE_ID_ALIASES + METABOLITE_NAME_ALIASES
LOG2FC_ALIASES = ('log2fc', 'log2_fold_change', 'log2foldchange', 'logfc', 'log_fc', 'fold_change_log2')
PVALUE_ALIASES = ('pvalue', 'p_value', 'p.val', 'p_val', 'p', 'P.Value', 'PValue')
PADJ_ALIASES = ('padj', 'adj_pvalue', 'adj_p_value', 'adjusted_pvalue', 'adjusted_p_value',
                'adj.p.val', 'adj.P.Val', 'fdr', 'FDR', 'qvalue', 'q_value', 'qval')
STAT_ALIASES = ('stat', 'statistic', 't', 'z', 'score')
RANK_ALIASES = ('rank_score', 'rankscore', 'combined_rank_score', 'priority_score', 'score')
STATUS_ALIASES = ('change_status', 'regulation', 'direction', 'status', 'change')
OMICS_ALIASES = ('omics_type', 'omics', 'data_type', 'assay', 'layer')
MAPPING_SOURCE_ALIASES = (
    'source_id', 'input_id', 'from_id', 'feature_id', 'feature_name', 'gene',
    'gene_name', 'gene_symbol', 'protein', 'protein_id', 'protein_accession',
    'accession', 'uniprot', 'uniprot_id', 'metabolite', 'metabolite_name',
    'metabolite_id', 'compound', 'compound_id', 'hmdb', 'hmdb_id',
    'kegg_compound', 'kegg_compound_id'
)
MAPPING_TARGET_ALIASES = (
    'canonical_id', 'canonical_feature', 'mapped_feature', 'mapped_id',
    'target_id', 'target_gene', 'gene', 'gene_name', 'gene_symbol',
    'symbol', 'feature_key'
)
MAPPING_DISPLAY_ALIASES = (
    'display_name', 'mapped_name', 'canonical_name', 'target_name',
    'gene_symbol', 'gene_name', 'feature_name', 'name'
)
MAPPING_TYPE_ALIASES = (
    'mapping_type', 'mapping_relation', 'relation', 'relation_type',
    'target_type', 'id_type', 'database'
)


def _norm_col_name(value):
    return re.sub(r'[^a-z0-9]+', '', str(value or '').strip().lower())


def _find_column(df, aliases):
    normalized = {_norm_col_name(col): col for col in df.columns}
    for alias in aliases:
        key = _norm_col_name(alias)
        if key in normalized:
            return normalized[key]
    for col in df.columns:
        key = _norm_col_name(col)
        for alias in aliases:
            alias_key = _norm_col_name(alias)
            if len(alias_key) < 3:
                continue
            if alias_key and alias_key in key:
                return col
    return None


def _select_feature_columns(df, omics_type):
    if omics_type == 'proteome':
        feature_col = _find_column(df, PROTEIN_ID_ALIASES)
        name_col = _find_column(df, PROTEIN_NAME_ALIASES)
    elif omics_type == 'metabolome':
        feature_col = _find_column(df, METABOLITE_ID_ALIASES)
        name_col = _find_column(df, METABOLITE_NAME_ALIASES)
    elif omics_type == 'transcriptome':
        feature_col = _find_column(df, GENE_ALIASES)
        name_col = _find_column(df, ('gene_symbol', 'gene_name', 'gene', 'symbol', 'feature_name'))
    else:
        feature_col = _find_column(df, FEATURE_ALIASES)
        name_col = _find_column(
            df,
            ('feature_name', 'gene_name', 'gene_symbol', 'protein_name',
             'metabolite_name', 'metabolite', 'compound_name', 'compound')
        )
    feature_col = feature_col or _find_column(df, FEATURE_ALIASES) or df.columns[0]
    name_col = name_col or _find_column(
        df,
        ('feature_name', 'gene_name', 'gene_symbol', 'protein_name',
         'metabolite_name', 'metabolite', 'compound_name', 'compound')
    )
    return feature_col, name_col


def _first_text(value):
    if value is None:
        return ''
    if isinstance(value, float) and np.isnan(value):
        return ''
    text = str(value).strip()
    if not text or text.lower() in ('nan', 'none', 'null', 'unknown'):
        return ''
    parts = re.split(r'[;,|]\s*', text)
    return parts[0].strip() if parts else text


def normalize_feature_key(value, omics_type=''):
    text = _first_text(value)
    if not text:
        return ''
    text = re.sub(r'\s+', ' ', text).strip()
    text = text.replace(' ', '_')
    return text.upper()


def load_multiomics_mapping(mapping_file):
    """Load an optional user-provided ID mapping table.

    The function intentionally does not query external services. It only uses
    mappings supplied by the user or bundled as a normal table.
    """
    if not mapping_file:
        return {}
    if not os.path.exists(mapping_file):
        raise ValueError(f'Mapping file does not exist: {mapping_file}')
    df = read_omics_table(mapping_file)
    source_col = _find_column(df, MAPPING_SOURCE_ALIASES) or (df.columns[0] if len(df.columns) else None)
    target_col = _find_column(df, MAPPING_TARGET_ALIASES)
    display_col = _find_column(df, MAPPING_DISPLAY_ALIASES)
    type_col = _find_column(df, MAPPING_TYPE_ALIASES)
    if not source_col or not target_col:
        raise ValueError('Mapping table requires a source ID column and a mapped/canonical target column.')
    mapping = {}
    for _, row in df.iterrows():
        source = _first_text(row.get(source_col))
        target = _first_text(row.get(target_col))
        if not source or not target:
            continue
        display = _first_text(row.get(display_col)) if display_col else target
        relation = _first_text(row.get(type_col)) if type_col else ''
        record = {
            'mapped_feature_key': normalize_feature_key(target),
            'mapped_feature_name': display or target,
            'mapping_relation': relation,
            'mapping_source_file': str(mapping_file),
        }
        for key in {normalize_feature_key(source), normalize_feature_key(_first_text(source))}:
            if key:
                mapping[key] = record
    return mapping


def apply_multiomics_mapping(standardized_df, mapping_file=None):
    if standardized_df.empty:
        return standardized_df
    result = standardized_df.copy()
    result['original_feature_key'] = result.get('feature_key', '')
    result['original_feature_name'] = result.get('feature_name', '')
    result['mapping_status'] = 'not_mapped'
    result['mapping_relation'] = ''
    result['mapping_source_file'] = ''
    if not mapping_file:
        return result
    mapping = load_multiomics_mapping(mapping_file)
    if not mapping:
        return result
    for idx, row in result.iterrows():
        candidate_keys = [
            normalize_feature_key(row.get('feature_key')),
            normalize_feature_key(row.get('feature_id')),
            normalize_feature_key(row.get('feature_name')),
        ]
        match = None
        for key in candidate_keys:
            if key in mapping:
                match = mapping[key]
                break
        if not match:
            continue
        result.at[idx, 'feature_key'] = match.get('mapped_feature_key') or row.get('feature_key')
        result.at[idx, 'feature_name'] = match.get('mapped_feature_name') or row.get('feature_name')
        result.at[idx, 'mapping_status'] = 'mapped'
        result.at[idx, 'mapping_relation'] = match.get('mapping_relation', '')
        result.at[idx, 'mapping_source_file'] = match.get('mapping_source_file', '')
    return result


def canonical_omics_type(value='', file_path='', columns=None):
    columns = [] if columns is None else list(columns)
    raw = ' '.join([
        str(value or ''),
        os.path.basename(str(file_path or '')),
        ' '.join(str(col) for col in columns),
    ]).lower()
    if any(token in raw for token in ('metabol', 'compound', 'hmdb', 'kegg_compound', 'lipid')):
        return 'metabolome'
    if any(token in raw for token in ('protein', 'proteom', 'uniprot', 'maxquant', 'peptide')):
        return 'proteome'
    if any(token in raw for token in ('transcript', 'rnaseq', 'rna-seq', 'mrna', 'rna_', 'gene expression', 'raw count', 'count matrix')):
        return 'transcriptome'
    if any(_norm_col_name(col) in {_norm_col_name(x) for x in METABOLITE_ALIASES} for col in columns):
        return 'metabolome'
    if any(_norm_col_name(col) in {_norm_col_name(x) for x in PROTEIN_ALIASES} for col in columns):
        return 'proteome'
    if any(_norm_col_name(col) in {_norm_col_name(x) for x in GENE_ALIASES} for col in columns):
        return 'transcriptome'
    return 'unknown_omics'


def read_omics_table(file_path):
    ext = os.path.splitext(str(file_path))[1].lower()
    if ext in ('.xlsx', '.xls'):
        df = pd.read_excel(file_path)
    elif ext == '.tsv':
        df = pd.read_csv(file_path, sep='\t')
    elif ext == '.txt':
        try:
            df = pd.read_csv(file_path, sep=None, engine='python')
        except Exception:
            df = pd.read_csv(file_path, sep='\t')
    else:
        df = pd.read_csv(file_path)
    df.columns = [str(col) for col in df.columns]
    return df


def _numeric_series(df, col):
    if not col or col not in df.columns:
        return pd.Series([np.nan] * len(df), index=df.index, dtype='float64')
    return pd.to_numeric(df[col], errors='coerce')


def _text_series(df, col, default=''):
    if not col or col not in df.columns:
        return pd.Series([default] * len(df), index=df.index, dtype='object')
    return df[col].fillna(default).astype(str)


def _direction_from_values(log2fc, status):
    status_text = str(status or '').strip().lower()
    if status_text in ('up', 'upregulated', 'up-regulated', 'increase', 'increased', 'higher'):
        return 'up'
    if status_text in ('down', 'downregulated', 'down-regulated', 'decrease', 'decreased', 'lower'):
        return 'down'
    if isinstance(log2fc, (int, float)) and not pd.isna(log2fc):
        if log2fc > 0:
            return 'up'
        if log2fc < 0:
            return 'down'
    return 'unchanged_or_unknown'


def _safe_neg_log10(value):
    try:
        value = float(value)
    except Exception:
        return 0.0
    if not math.isfinite(value) or value <= 0:
        return 0.0
    return float(min(50.0, -math.log10(max(value, 1e-300))))


def standardize_omics_result_table(file_path, df=None, omics_type=None,
                                   pvalue_threshold=0.05, log2fc_threshold=1.0):
    if df is None:
        df = read_omics_table(file_path)
    source_name = os.path.splitext(os.path.basename(str(file_path)))[0]
    omics_col = _find_column(df, OMICS_ALIASES)
    detected_omics = omics_type
    if not detected_omics and omics_col:
        values = [v for v in _text_series(df, omics_col).tolist() if v and v.lower() not in ('nan', 'none')]
        if values:
            detected_omics = values[0]
    detected_omics = canonical_omics_type(detected_omics, file_path=file_path, columns=df.columns)

    feature_col, feature_name_col = _select_feature_columns(df, detected_omics)
    log2fc_col = _find_column(df, LOG2FC_ALIASES)
    pvalue_col = _find_column(df, PVALUE_ALIASES)
    padj_col = _find_column(df, PADJ_ALIASES)
    stat_col = _find_column(df, STAT_ALIASES)
    rank_col = _find_column(df, RANK_ALIASES)
    status_col = _find_column(df, STATUS_ALIASES)

    log2fc = _numeric_series(df, log2fc_col)
    pvalue = _numeric_series(df, pvalue_col)
    padj = _numeric_series(df, padj_col)
    stat = _numeric_series(df, stat_col)
    rank_score = _numeric_series(df, rank_col)
    feature_id = _text_series(df, feature_col)
    if feature_name_col:
        feature_name = _text_series(df, feature_name_col)
    else:
        feature_name = feature_id.copy()
    status = _text_series(df, status_col)

    rows = []
    for idx in df.index:
        fid = _first_text(feature_id.loc[idx])
        fname = _first_text(feature_name.loc[idx]) or fid
        feature_key = normalize_feature_key(fname or fid, detected_omics)
        if not feature_key:
            continue
        fc = log2fc.loc[idx]
        pv = pvalue.loc[idx]
        adj = padj.loc[idx]
        stat_value = stat.loc[idx]
        rank_value = rank_score.loc[idx]
        status_value = status.loc[idx]
        best_p = adj if not pd.isna(adj) else pv
        has_p = not pd.isna(best_p)
        has_fc = not pd.isna(fc)
        is_significant = bool(has_p and float(best_p) <= float(pvalue_threshold))
        passes_fc = bool((not has_fc) or abs(float(fc)) >= float(log2fc_threshold))
        direction = _direction_from_values(fc, status_value)
        status_lower = str(status_value or '').strip().lower()
        status_candidate = status_lower not in ('', 'nan', 'none', 'not_significant', 'not significant', 'ns', 'unchanged')
        is_candidate = bool((is_significant and passes_fc) or status_candidate)
        evidence_score = (
            (25.0 if is_candidate else 0.0) +
            (15.0 if is_significant else 0.0) +
            _safe_neg_log10(best_p) +
            (min(abs(float(fc)), 10.0) if has_fc else 0.0)
        )
        rows.append({
            'source_file': str(file_path),
            'source_table': source_name,
            'source_row_index': int(idx) if isinstance(idx, (int, np.integer)) else str(idx),
            'omics_type': detected_omics,
            'feature_id': fid,
            'feature_name': fname,
            'feature_key': feature_key,
            'log2fc': fc,
            'pvalue': pv,
            'padj': adj,
            'stat': stat_value,
            'rank_score': rank_value,
            'change_status': status_value,
            'direction': direction,
            'is_significant': is_significant,
            'is_candidate': is_candidate,
            'evidence_score': evidence_score,
            'detected_feature_col': feature_col,
            'detected_log2fc_col': log2fc_col or '',
            'detected_pvalue_col': pvalue_col or '',
            'detected_padj_col': padj_col or '',
        })
    return pd.DataFrame(rows)


def _join_unique(values, sep=';'):
    seen = []
    for value in values:
        text = _first_text(value)
        if text and text not in seen:
            seen.append(text)
    return sep.join(seen)


def _direction_consistency(directions):
    values = {str(d).lower() for d in directions if str(d).lower() in ('up', 'down')}
    if values == {'up'}:
        return 'consistent_up'
    if values == {'down'}:
        return 'consistent_down'
    if values == {'up', 'down'}:
        return 'mixed_direction'
    return 'not_directional'


def build_integrated_candidates(standardized_df):
    if standardized_df.empty:
        return pd.DataFrame()
    rows = []
    for feature_key, sub in standardized_df.groupby('feature_key', dropna=False):
        observed_omics = sorted(sub['omics_type'].dropna().astype(str).unique().tolist(), key=_omics_layer_sort_key)
        candidate_sub = sub[sub['is_candidate'].fillna(False)]
        significant_sub = sub[sub['is_significant'].fillna(False)]
        candidate_omics = sorted(candidate_sub['omics_type'].dropna().astype(str).unique().tolist(), key=_omics_layer_sort_key)
        significant_omics = sorted(significant_sub['omics_type'].dropna().astype(str).unique().tolist(), key=_omics_layer_sort_key)
        up_omics = sorted(sub.loc[sub['direction'] == 'up', 'omics_type'].dropna().astype(str).unique().tolist(), key=_omics_layer_sort_key)
        down_omics = sorted(sub.loc[sub['direction'] == 'down', 'omics_type'].dropna().astype(str).unique().tolist(), key=_omics_layer_sort_key)
        best_p = pd.to_numeric(sub['pvalue'], errors='coerce').min()
        best_padj = pd.to_numeric(sub['padj'], errors='coerce').min()
        abs_fc = pd.to_numeric(sub['log2fc'], errors='coerce').abs()
        direction = _direction_consistency(candidate_sub['direction'] if not candidate_sub.empty else sub['direction'])
        candidate_count = len(candidate_omics)
        significant_count = len(significant_omics)
        observed_count = len(observed_omics)
        direction_bonus = 12.0 if candidate_count >= 2 and direction in ('consistent_up', 'consistent_down') else 0.0
        mixed_penalty = -8.0 if direction == 'mixed_direction' else 0.0
        combined_score = (
            candidate_count * 30.0 +
            significant_count * 20.0 +
            observed_count * 5.0 +
            direction_bonus +
            mixed_penalty +
            float(np.nanmax(sub['evidence_score'].values)) if len(sub) else 0.0
        )
        if candidate_count >= 3 and direction in ('consistent_up', 'consistent_down'):
            priority = 'core_cross_omics_consistent'
        elif candidate_count >= 3:
            priority = 'core_cross_omics_mixed'
        elif candidate_count == 2 and direction in ('consistent_up', 'consistent_down'):
            priority = 'two_omics_consistent'
        elif candidate_count == 2:
            priority = 'two_omics_mixed'
        elif significant_count >= 1:
            priority = 'single_omics_significant'
        elif candidate_count >= 1:
            priority = 'single_omics_candidate'
        else:
            priority = 'background_observed'
        recommended = 'network/pathway/box/violin'
        if 'metabolome' in candidate_omics and len(candidate_omics) >= 2:
            recommended = 'multiomics_network/metabolic_pathway_followup'
        elif candidate_count >= 2:
            recommended = 'venn/network/pathway'
        elif candidate_count == 1:
            recommended = 'volcano/box/violin'
        rows.append({
            'feature_key': feature_key,
            'representative_feature': _join_unique(sub['feature_name'].head(5), sep=';'),
            'feature_ids': _join_unique(sub['feature_id'].head(10), sep=';'),
            'observed_omics': ';'.join(observed_omics),
            'observed_omics_count': observed_count,
            'candidate_omics': ';'.join(candidate_omics),
            'candidate_omics_count': candidate_count,
            'significant_omics': ';'.join(significant_omics),
            'significant_omics_count': significant_count,
            'up_omics': ';'.join(up_omics),
            'down_omics': ';'.join(down_omics),
            'direction_consistency': direction,
            'best_pvalue': best_p,
            'best_padj': best_padj,
            'max_abs_log2fc': abs_fc.max(),
            'mean_abs_log2fc': abs_fc.mean(),
            'combined_rank_score': combined_score,
            'priority_class': priority,
            'recommended_followup_plot': recommended,
            'source_tables': _join_unique(sub['source_table'], sep=';'),
            'source_files': _join_unique(sub['source_file'], sep=';'),
            'evidence_summary': f'{candidate_count} candidate omics; {significant_count} significant omics; direction={direction}',
        })
    result = pd.DataFrame(rows)
    if not result.empty:
        result = result.sort_values(
            by=['candidate_omics_count', 'significant_omics_count', 'combined_rank_score'],
            ascending=[False, False, False]
        ).reset_index(drop=True)
    return result


def build_feature_sets_for_venn(standardized_df):
    sets = defaultdict(list)
    members = []
    if standardized_df.empty:
        return pd.DataFrame(), pd.DataFrame()
    for _, row in standardized_df.iterrows():
        omics = str(row.get('omics_type') or 'unknown_omics')
        name = row.get('feature_name') or row.get('feature_key')
        key = row.get('feature_key')
        direction = str(row.get('direction') or 'unchanged_or_unknown')
        candidates = []
        if bool(row.get('is_candidate')):
            candidates.append((f'{omics}_candidate', 'candidate'))
        if bool(row.get('is_significant')):
            candidates.append((f'{omics}_significant', 'significant'))
        if bool(row.get('is_candidate')) and direction in ('up', 'down'):
            candidates.append((f'{omics}_{direction}', direction))
        for set_name, set_kind in candidates:
            if key not in sets[set_name]:
                sets[set_name].append(key)
                members.append({
                    'set_name': set_name,
                    'set_kind': set_kind,
                    'omics_type': omics,
                    'feature_key': key,
                    'feature_name': name,
                    'direction': direction,
                    'reason': f'{omics} {set_kind} feature',
                })
    max_len = max((len(values) for values in sets.values()), default=0)
    wide = {}
    for set_name in sorted(sets.keys()):
        values = sets[set_name]
        wide[set_name] = values + [''] * (max_len - len(values))
    return pd.DataFrame(wide), pd.DataFrame(members)


def build_upset_intersections(feature_members_df, feature_col='feature_key',
                              label_col='feature_name', set_col='set_name'):
    """Build exact intersection summaries for UpSet-style review."""
    if feature_members_df is None or feature_members_df.empty:
        return pd.DataFrame()
    df = feature_members_df.copy()
    if set_col not in df.columns:
        return pd.DataFrame()
    if feature_col not in df.columns:
        for candidate in ('feature_label', 'feature_name', 'feature_id'):
            if candidate in df.columns:
                feature_col = candidate
                break
    if feature_col not in df.columns:
        return pd.DataFrame()
    if label_col not in df.columns:
        label_col = feature_col

    feature_rows = []
    for feature_key, sub in df.groupby(feature_col, dropna=False):
        feature_text = _first_text(feature_key)
        if not feature_text:
            continue
        sets = sorted({_first_text(value) for value in sub[set_col].tolist() if _first_text(value)})
        if not sets:
            continue
        labels = [_first_text(value) for value in sub.get(label_col, pd.Series(dtype=str)).tolist()]
        label = next((value for value in labels if value), feature_text)
        feature_rows.append({
            'feature_key': feature_text,
            'feature_name': label,
            'set_signature': '|'.join(sets),
            'set_count': len(sets),
            'sets_present': ';'.join(sets),
        })
    if not feature_rows:
        return pd.DataFrame()

    feature_df = pd.DataFrame(feature_rows)
    rows = []
    for signature, sub in feature_df.groupby('set_signature', dropna=False):
        sets = signature.split('|') if signature else []
        feature_names = sorted(sub['feature_name'].dropna().astype(str).unique().tolist())
        feature_keys = sorted(sub['feature_key'].dropna().astype(str).unique().tolist())
        rows.append({
            'set_signature': signature,
            'set_count': len(sets),
            'intersection_size': int(len(feature_keys)),
            'sets_present': ';'.join(sets),
            'feature_names': ';'.join(feature_names),
            'feature_keys': ';'.join(feature_keys),
        })
    result = pd.DataFrame(rows)
    if not result.empty:
        result = result.sort_values(
            by=['set_count', 'intersection_size', 'set_signature'],
            ascending=[False, False, True]
        ).reset_index(drop=True)
    return result


def build_multiomics_network_edges(standardized_df, integrated_df, max_features=300):
    if integrated_df.empty:
        return pd.DataFrame()
    top = integrated_df.head(int(max_features)).copy()
    keep = set(top['feature_key'].astype(str).tolist())
    rows = []
    sub = standardized_df[standardized_df['feature_key'].astype(str).isin(keep)]
    for _, row in sub.iterrows():
        if not bool(row.get('is_candidate')):
            continue
        feature = row.get('feature_name') or row.get('feature_key')
        omics = str(row.get('omics_type') or 'unknown_omics')
        direction = str(row.get('direction') or 'unknown')
        rows.append({
            'source': feature,
            'target': omics,
            'evidence_type': f'{omics}_{direction}',
            'weight': row.get('evidence_score', 1.0),
            'source_category': 'candidate_feature',
            'target_category': omics,
            'feature_key': row.get('feature_key'),
            'feature_name': feature,
            'omics_type': omics,
            'direction': direction,
        })
    priority_map = dict(zip(top['feature_key'].astype(str), top['priority_class'].astype(str)))
    name_map = dict(zip(top['feature_key'].astype(str), top['representative_feature'].astype(str)))
    for feature_key, priority in priority_map.items():
        row = top[top['feature_key'].astype(str) == feature_key].iloc[0]
        if int(row.get('candidate_omics_count') or 0) < 2:
            continue
        rows.append({
            'source': name_map.get(feature_key, feature_key),
            'target': priority,
            'evidence_type': 'multiomics_support',
            'weight': row.get('combined_rank_score', 1.0),
            'source_category': 'candidate_feature',
            'target_category': 'multiomics_priority',
            'feature_key': feature_key,
            'feature_name': name_map.get(feature_key, feature_key),
            'omics_type': row.get('candidate_omics', ''),
            'direction': row.get('direction_consistency', ''),
        })
    return pd.DataFrame(rows)


def build_multiomics_correlation_pairs(standardized_df):
    """Build pairwise log2FC records for cross-omics concordance plots."""
    if standardized_df is None or standardized_df.empty:
        return pd.DataFrame()
    required = {'feature_key', 'omics_type', 'log2fc'}
    if not required.issubset(set(standardized_df.columns)):
        return pd.DataFrame()
    df = standardized_df.copy()
    df['log2fc'] = pd.to_numeric(df['log2fc'], errors='coerce')
    df['pvalue'] = pd.to_numeric(df['pvalue'], errors='coerce') if 'pvalue' in df.columns else np.nan
    df['padj'] = pd.to_numeric(df['padj'], errors='coerce') if 'padj' in df.columns else np.nan
    df = df[df['log2fc'].notna()]
    if df.empty:
        return pd.DataFrame()

    records = []
    for (feature_key, omics_type), sub in df.groupby(['feature_key', 'omics_type'], dropna=False):
        label = _join_unique(sub.get('feature_name', []), sep=';') or str(feature_key)
        feature_id = _join_unique(sub.get('feature_id', []), sep=';')
        log2fc_values = pd.to_numeric(sub['log2fc'], errors='coerce')
        pvalue_values = pd.to_numeric(sub.get('pvalue', pd.Series(dtype=float)), errors='coerce')
        padj_values = pd.to_numeric(sub.get('padj', pd.Series(dtype=float)), errors='coerce')
        candidate = bool(sub.get('is_candidate', pd.Series(dtype=bool)).fillna(False).any())
        significant = bool(sub.get('is_significant', pd.Series(dtype=bool)).fillna(False).any())
        direction = _direction_consistency(sub.get('direction', pd.Series(dtype=str)))
        if direction == 'consistent_up':
            direction = 'up'
        elif direction == 'consistent_down':
            direction = 'down'
        elif direction == 'mixed_direction':
            direction = 'mixed'
        else:
            mean_fc = float(log2fc_values.mean(skipna=True)) if log2fc_values.notna().any() else np.nan
            direction = _direction_from_values(mean_fc, '')
        records.append({
            'feature_key': feature_key,
            'feature_name': label,
            'feature_id': feature_id,
            'omics_type': omics_type,
            'log2fc': float(log2fc_values.mean(skipna=True)),
            'pvalue': float(pvalue_values.min(skipna=True)) if pvalue_values.notna().any() else np.nan,
            'padj': float(padj_values.min(skipna=True)) if padj_values.notna().any() else np.nan,
            'is_candidate': candidate,
            'is_significant': significant,
            'direction': direction,
            'source_tables': _join_unique(sub.get('source_table', []), sep=';'),
        })
    summary = pd.DataFrame(records)
    if summary.empty:
        return pd.DataFrame()

    rows = []
    omics_order = sorted(
        summary['omics_type'].dropna().astype(str).unique().tolist(),
        key=_omics_layer_sort_key,
    )
    for feature_key, sub in summary.groupby('feature_key', dropna=False):
        sub = sub.copy()
        sub['omics_type'] = sub['omics_type'].astype(str)
        by_omics = {row['omics_type']: row for _, row in sub.iterrows()}
        present = [omics for omics in omics_order if omics in by_omics]
        if len(present) < 2:
            continue
        for i, omics_x in enumerate(present):
            for omics_y in present[i + 1:]:
                left = by_omics[omics_x]
                right = by_omics[omics_y]
                fc_x = float(left.get('log2fc'))
                fc_y = float(right.get('log2fc'))
                if not (math.isfinite(fc_x) and math.isfinite(fc_y)):
                    continue
                if fc_x > 0 and fc_y > 0:
                    direction_pair = 'same_up'
                elif fc_x < 0 and fc_y < 0:
                    direction_pair = 'same_down'
                elif fc_x == 0 or fc_y == 0:
                    direction_pair = 'contains_zero'
                else:
                    direction_pair = 'opposite'
                both_candidate = bool(left.get('is_candidate')) and bool(right.get('is_candidate'))
                both_significant = bool(left.get('is_significant')) and bool(right.get('is_significant'))
                rows.append({
                    'feature_key': feature_key,
                    'feature_name': left.get('feature_name') or right.get('feature_name') or feature_key,
                    'feature_id_x': left.get('feature_id', ''),
                    'feature_id_y': right.get('feature_id', ''),
                    'omics_x': omics_x,
                    'omics_y': omics_y,
                    'omics_pair': f'{omics_x} vs {omics_y}',
                    'log2fc_x': fc_x,
                    'log2fc_y': fc_y,
                    'pvalue_x': left.get('pvalue', np.nan),
                    'pvalue_y': right.get('pvalue', np.nan),
                    'padj_x': left.get('padj', np.nan),
                    'padj_y': right.get('padj', np.nan),
                    'direction_x': left.get('direction', ''),
                    'direction_y': right.get('direction', ''),
                    'direction_pair': direction_pair,
                    'is_candidate_x': bool(left.get('is_candidate')),
                    'is_candidate_y': bool(right.get('is_candidate')),
                    'both_candidate': both_candidate,
                    'both_significant': both_significant,
                    'abs_delta_log2fc': abs(fc_x - fc_y),
                    'mean_abs_log2fc': float(np.mean([abs(fc_x), abs(fc_y)])),
                    'source_tables_x': left.get('source_tables', ''),
                    'source_tables_y': right.get('source_tables', ''),
                })
    result = pd.DataFrame(rows)
    if not result.empty:
        result = result.sort_values(
            by=['both_candidate', 'both_significant', 'mean_abs_log2fc', 'feature_name'],
            ascending=[False, False, False, True],
            na_position='last'
        ).reset_index(drop=True)
    return result


def build_input_overview(standardized_tables):
    rows = []
    for path, df in standardized_tables:
        rows.append({
            'source_file': str(path),
            'source_table': os.path.splitext(os.path.basename(str(path)))[0],
            'detected_omics_type': df['omics_type'].iloc[0] if not df.empty else 'unknown_omics',
            'standardized_rows': int(len(df)),
            'candidate_rows': int(df['is_candidate'].sum()) if 'is_candidate' in df else 0,
            'significant_rows': int(df['is_significant'].sum()) if 'is_significant' in df else 0,
            'feature_columns_used': _join_unique(df.get('detected_feature_col', []), sep=';') if not df.empty else '',
            'pvalue_columns_used': _join_unique(df.get('detected_pvalue_col', []), sep=';') if not df.empty else '',
            'padj_columns_used': _join_unique(df.get('detected_padj_col', []), sep=';') if not df.empty else '',
            'log2fc_columns_used': _join_unique(df.get('detected_log2fc_col', []), sep=';') if not df.empty else '',
        })
    return pd.DataFrame(rows)


def build_mapping_issues(standardized_df):
    issues = []
    if standardized_df.empty:
        return pd.DataFrame()
    for _, row in standardized_df.iterrows():
        if str(row.get('omics_type')) == 'unknown_omics':
            issues.append({**row.to_dict(), 'issue': 'omics_type_not_detected'})
        if not row.get('detected_pvalue_col') and not row.get('detected_padj_col'):
            issues.append({**row.to_dict(), 'issue': 'no_pvalue_or_fdr_column_detected'})
        if not row.get('detected_log2fc_col'):
            issues.append({**row.to_dict(), 'issue': 'no_log2fc_column_detected'})
        if row.get('mapping_status') == 'not_mapped' and str(row.get('omics_type')) in ('proteome', 'metabolome'):
            issues.append({**row.to_dict(), 'issue': 'no_user_mapping_for_protein_or_metabolite_id'})
        if str(row.get('omics_type')) == 'proteome' and not any(token in str(row.get('feature_id', '')).lower() for token in ('uniprot', 'sp|', 'tr|')):
            # This is a soft warning: many proteomics tables use gene symbols.
            pass
    return pd.DataFrame(issues)


def _split_multiomics_text(value):
    text = str(value or '').strip()
    if not text or text.lower() in ('nan', 'none'):
        return []
    return [part.strip() for part in re.split(r'[;,|]\s*', text) if part.strip()]


def _detect_multiomics_id_type(source_id, feature_name='', omics_type=''):
    """Classify feature IDs without querying external services."""
    source = str(source_id or '').strip()
    name = str(feature_name or '').strip()
    text = source or name
    upper = text.upper()
    omics = str(omics_type or '').lower()
    if re.match(r'^HMDB\d{5,}$', upper):
        return 'hmdb_id'
    if re.match(r'^C\d{5}$', upper):
        return 'kegg_compound_id'
    if re.match(r'^[OPQ][0-9][A-Z0-9]{3}[0-9]$', upper) or re.match(r'^[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9]$', upper):
        return 'uniprot_accession'
    if source.lower().startswith(('sp|', 'tr|')):
        return 'uniprot_pipe_id'
    if re.match(r'^[A-Z][A-Z0-9.-]{1,14}$', upper) and not any(char.isspace() for char in text):
        return 'gene_symbol_like'
    if omics == 'metabolome':
        return 'metabolite_name'
    if omics == 'proteome':
        return 'protein_or_gene_symbol'
    if omics == 'transcriptome':
        return 'gene_or_transcript_id'
    return 'feature_id'


def _gene_like_for_pathway(value):
    text = str(value or '').strip()
    if not text or text.lower() in ('nan', 'none'):
        return False
    first = _first_text(text)
    upper = first.upper()
    if re.match(r'^HMDB\d{5,}$', upper) or re.match(r'^C\d{5}$', upper):
        return False
    return bool(re.match(r'^[A-Z][A-Z0-9.-]{1,14}$', upper))


def _mean_log2fc_for_feature(sub):
    if sub is None or sub.empty:
        return np.nan
    values = pd.to_numeric(sub.get('log2fc', pd.Series(dtype=float)), errors='coerce')
    values = values.dropna()
    if values.empty:
        return np.nan
    return float(values.mean())


def build_multiomics_pathway_ready_outputs(standardized_df, integrated_df):
    """Prepare gene/pathway-ready candidate tables without running enrichment."""
    feature_columns = [
        'feature_key', 'representative_feature', 'pathway_input_id',
        'priority_class', 'candidate_omics', 'significant_omics',
        'direction_consistency', 'mean_gene_layer_log2fc', 'signed_rank_score',
        'best_pvalue_or_fdr', 'usable_for_gene_enrichment',
        'usable_for_metabolite_pathway', 'requires_id_mapping',
        'recommended_analysis', 'interpretation_note',
    ]
    ranked_columns = ['gene_symbol', 'rank_score', 'direction', 'priority_class', 'candidate_omics', 'source_feature_key']
    if integrated_df is None or integrated_df.empty:
        return pd.DataFrame(columns=feature_columns), pd.DataFrame(columns=ranked_columns)

    std = standardized_df.copy() if standardized_df is not None else pd.DataFrame()
    integrated = integrated_df.copy()
    std_groups = {str(key): sub.copy() for key, sub in std.groupby('feature_key', dropna=False)} if not std.empty and 'feature_key' in std else {}

    rows = []
    ranked_rows = []
    for _, row in integrated.iterrows():
        feature_key = str(row.get('feature_key') or '')
        feature_name = _first_text(row.get('representative_feature')) or feature_key
        observed = set(_split_multiomics_text(row.get('observed_omics')))
        candidate = set(_split_multiomics_text(row.get('candidate_omics')))
        significant = set(_split_multiomics_text(row.get('significant_omics')))
        sub = std_groups.get(feature_key, pd.DataFrame())
        gene_layer_sub = sub[sub.get('omics_type', pd.Series(dtype=str)).astype(str).isin(['transcriptome', 'proteome'])] if not sub.empty else pd.DataFrame()
        mean_gene_fc = _mean_log2fc_for_feature(gene_layer_sub)
        if pd.isna(mean_gene_fc):
            mean_gene_fc = _mean_log2fc_for_feature(sub)

        direction = str(row.get('direction_consistency') or '')
        if direction == 'consistent_down' and (pd.isna(mean_gene_fc) or mean_gene_fc > 0):
            mean_gene_fc = -abs(float(mean_gene_fc)) if not pd.isna(mean_gene_fc) else -1.0
        elif direction == 'consistent_up' and (pd.isna(mean_gene_fc) or mean_gene_fc < 0):
            mean_gene_fc = abs(float(mean_gene_fc)) if not pd.isna(mean_gene_fc) else 1.0
        elif direction == 'mixed_direction' and pd.isna(mean_gene_fc):
            mean_gene_fc = 0.0

        best_p = row.get('best_padj')
        if pd.isna(best_p):
            best_p = row.get('best_pvalue')
        evidence_weight = 1.0 + min(4.0, float(row.get('candidate_omics_count') or 0)) * 0.25 + _safe_neg_log10(best_p) * 0.08
        signed_rank = float(mean_gene_fc) * evidence_weight if not pd.isna(mean_gene_fc) else 0.0

        mapping_status = sub.get('mapping_status', pd.Series(dtype=str)).astype(str) if not sub.empty else pd.Series(dtype=str)
        has_unmapped_protein = False
        has_unmapped_metabolite = False
        if not sub.empty:
            omics_series = sub.get('omics_type', pd.Series(dtype=str)).astype(str)
            has_unmapped_protein = bool(((omics_series == 'proteome') & (mapping_status == 'not_mapped')).any())
            has_unmapped_metabolite = bool(((omics_series == 'metabolome') & (mapping_status == 'not_mapped')).any())

        has_gene_layer = bool({'transcriptome', 'proteome'} & observed)
        metabolite_only = bool(observed) and observed == {'metabolome'}
        usable_gene = bool(has_gene_layer and _gene_like_for_pathway(feature_name))
        if metabolite_only:
            usable_gene = False
        usable_metabolite = bool('metabolome' in observed or 'metabolome' in candidate or 'metabolome' in significant)
        requires_mapping = bool(has_unmapped_protein or has_unmapped_metabolite or (usable_metabolite and not usable_gene))

        analyses = []
        if usable_gene:
            analyses.append('GO/KEGG/GSEA gene enrichment')
        if usable_metabolite:
            analyses.append('metabolite pathway mapping')
        if direction == 'mixed_direction':
            analyses.append('direction-stratified review')
        if not analyses:
            analyses.append('manual annotation review')

        if usable_gene and direction != 'mixed_direction':
            note = 'Ready for gene-level enrichment ranking; confirm organism and gene symbols before running.'
        elif usable_gene:
            note = 'Gene-like candidate is available, but mixed direction should be interpreted separately.'
        elif usable_metabolite:
            note = 'Metabolite-level pathway interpretation requires curated metabolite IDs or target relations.'
        else:
            note = 'Manual feature annotation is required before pathway interpretation.'

        rows.append({
            'feature_key': feature_key,
            'representative_feature': feature_name,
            'pathway_input_id': feature_name,
            'priority_class': row.get('priority_class', ''),
            'candidate_omics': row.get('candidate_omics', ''),
            'significant_omics': row.get('significant_omics', ''),
            'direction_consistency': direction,
            'mean_gene_layer_log2fc': mean_gene_fc,
            'signed_rank_score': signed_rank,
            'best_pvalue_or_fdr': best_p,
            'usable_for_gene_enrichment': bool(usable_gene),
            'usable_for_metabolite_pathway': bool(usable_metabolite),
            'requires_id_mapping': bool(requires_mapping),
            'recommended_analysis': '; '.join(analyses),
            'interpretation_note': note,
        })
        if usable_gene:
            ranked_rows.append({
                'gene_symbol': feature_name,
                'rank_score': signed_rank,
                'direction': direction,
                'priority_class': row.get('priority_class', ''),
                'candidate_omics': row.get('candidate_omics', ''),
                'source_feature_key': feature_key,
            })

    feature_df = pd.DataFrame(rows, columns=feature_columns)
    if not feature_df.empty:
        feature_df = feature_df.sort_values(
            ['usable_for_gene_enrichment', 'usable_for_metabolite_pathway', 'signed_rank_score'],
            ascending=[False, False, False],
            na_position='last',
        ).reset_index(drop=True)
    ranked_df = pd.DataFrame(ranked_rows, columns=ranked_columns)
    if not ranked_df.empty:
        ranked_df['rank_score'] = pd.to_numeric(ranked_df['rank_score'], errors='coerce').fillna(0.0)
        ranked_df['_abs_rank'] = ranked_df['rank_score'].abs()
        ranked_df = ranked_df.sort_values('_abs_rank', ascending=False).drop_duplicates('gene_symbol', keep='first')
        ranked_df = ranked_df.drop(columns=['_abs_rank']).sort_values('rank_score', ascending=False).reset_index(drop=True)
    return feature_df, ranked_df


def build_multiomics_candidate_followup_table(integrated_df, pathway_ready_features=None):
    """Describe the next plot/analysis for each integrated candidate."""
    columns = [
        'candidate', 'priority_class', 'direction_consistency',
        'candidate_omics_count', 'significant_omics_count',
        'first_review_plot', 'recommended_followup_figures',
        'recommended_analysis', 'required_input_files',
        'interpretation_question', 'interpretation_caution',
    ]
    if integrated_df is None or integrated_df.empty:
        return pd.DataFrame(columns=columns)
    pathway_lookup = {}
    if pathway_ready_features is not None and not pathway_ready_features.empty and 'feature_key' in pathway_ready_features.columns:
        pathway_lookup = {str(row.get('feature_key')): row for _, row in pathway_ready_features.iterrows()}
    rows = []
    for _, row in integrated_df.iterrows():
        feature_key = str(row.get('feature_key') or '')
        candidate = _first_text(row.get('representative_feature')) or feature_key
        priority = str(row.get('priority_class') or '')
        direction = str(row.get('direction_consistency') or '')
        candidate_count = int(row.get('candidate_omics_count') or 0)
        significant_count = int(row.get('significant_omics_count') or 0)
        pathway_row = pathway_lookup.get(feature_key)
        pathway_analysis = str(pathway_row.get('recommended_analysis', '')) if pathway_row is not None else ''

        first_plot = 'Multi-Omics Evidence Heatmap'
        figures = ['Multi-Omics Priority Plot', 'Multi-Omics Evidence Heatmap']
        analyses = []
        caution = ''
        question = 'Which omics layers support this candidate and is the direction consistent?'
        if candidate_count >= 2:
            figures.extend(['Omics Correlation Plot', 'Functional Evidence Network'])
            analyses.append('cross-omics validation')
        if 'consistent' in priority and candidate_count >= 2:
            analyses.append('pathway enrichment or functional network follow-up')
            question = 'Is this a consistent cross-omics candidate worth pathway and validation follow-up?'
        if 'mixed' in priority or direction == 'mixed_direction':
            figures.append('direction-stratified evidence review')
            analyses.append('mechanistic direction review')
            caution = 'Do not describe this candidate as simply up-regulated or down-regulated across omics.'
            question = 'Why do omics layers disagree in direction, and is the conflict biologically meaningful?'
        if candidate_count <= 1:
            figures.extend(['Volcano Plot', 'Box Plot', 'Violin Plot'])
            analyses.append('single-omics validation')
            caution = 'Current evidence is layer-specific, not cross-omics supported.'
            question = 'Is this single-layer signal robust in the original matrix and worth targeted follow-up?'
        if pathway_analysis:
            analyses.append(pathway_analysis)
        required = [
            'multiomics_integrated_candidates.csv',
            'multiomics_evidence_matrix.csv',
        ]
        if candidate_count >= 2:
            required.extend(['multiomics_correlation_pairs.csv', 'multiomics_network_edges.csv'])
        required.append('normalized matrix for box/violin if sample-level validation is needed')

        rows.append({
            'candidate': candidate,
            'priority_class': priority,
            'direction_consistency': direction,
            'candidate_omics_count': candidate_count,
            'significant_omics_count': significant_count,
            'first_review_plot': first_plot,
            'recommended_followup_figures': '; '.join(dict.fromkeys(figures)),
            'recommended_analysis': '; '.join(dict.fromkeys([a for a in analyses if a])),
            'required_input_files': '; '.join(dict.fromkeys(required)),
            'interpretation_question': question,
            'interpretation_caution': caution,
        })
    return pd.DataFrame(rows, columns=columns)


def build_omics_layer_summary(standardized_df):
    """Summarize detection, candidate, and mapping quality by omics layer."""
    columns = [
        'omics_type', 'row_count', 'unique_feature_count', 'candidate_count',
        'significant_count', 'up_count', 'down_count', 'missing_log2fc_count',
        'missing_pvalue_or_fdr_count', 'not_mapped_count', 'feature_columns_used',
        'log2fc_columns_used', 'pvalue_columns_used', 'padj_columns_used',
    ]
    if standardized_df is None or standardized_df.empty:
        return pd.DataFrame(columns=columns)
    df = standardized_df.copy()
    rows = []
    for omics, sub in df.groupby('omics_type', dropna=False):
        log2fc = pd.to_numeric(sub.get('log2fc', pd.Series(dtype=float)), errors='coerce')
        pvalue = pd.to_numeric(sub.get('pvalue', pd.Series(dtype=float)), errors='coerce')
        padj = pd.to_numeric(sub.get('padj', pd.Series(dtype=float)), errors='coerce')
        omics_text = str(omics or 'unknown_omics')
        mapping_relevant = omics_text in ('proteome', 'metabolome')
        mapping_status = sub.get('mapping_status', pd.Series(dtype=str)).astype(str)
        rows.append({
            'omics_type': omics_text,
            'row_count': int(len(sub)),
            'unique_feature_count': int(sub['feature_key'].astype(str).nunique()) if 'feature_key' in sub else 0,
            'candidate_count': int(sub.get('is_candidate', pd.Series(dtype=bool)).fillna(False).sum()),
            'significant_count': int(sub.get('is_significant', pd.Series(dtype=bool)).fillna(False).sum()),
            'up_count': int((sub.get('direction', pd.Series(dtype=str)).astype(str) == 'up').sum()),
            'down_count': int((sub.get('direction', pd.Series(dtype=str)).astype(str) == 'down').sum()),
            'missing_log2fc_count': int(log2fc.isna().sum()),
            'missing_pvalue_or_fdr_count': int((pvalue.isna() & padj.isna()).sum()),
            'not_mapped_count': int((mapping_status == 'not_mapped').sum()) if mapping_relevant else 0,
            'feature_columns_used': _join_unique(sub.get('detected_feature_col', []), sep=';'),
            'log2fc_columns_used': _join_unique(sub.get('detected_log2fc_col', []), sep=';'),
            'pvalue_columns_used': _join_unique(sub.get('detected_pvalue_col', []), sep=';'),
            'padj_columns_used': _join_unique(sub.get('detected_padj_col', []), sep=';'),
        })
    result = pd.DataFrame(rows, columns=columns)
    if not result.empty:
        result = result.sort_values('omics_type', key=lambda s: s.map(_omics_layer_sort_key)).reset_index(drop=True)
    return result


def build_multiomics_evidence_matrix(standardized_df, integrated_df):
    """Create a wide feature-by-omics evidence table for review and reporting."""
    base_columns = [
        'feature_key', 'representative_feature', 'priority_class',
        'candidate_omics', 'candidate_omics_count', 'significant_omics_count',
        'direction_consistency', 'combined_rank_score',
    ]
    if integrated_df is None or integrated_df.empty:
        return pd.DataFrame(columns=base_columns)
    integrated = integrated_df.copy()
    std = standardized_df.copy() if standardized_df is not None else pd.DataFrame()
    if std.empty:
        return integrated[base_columns].copy() if set(base_columns).issubset(integrated.columns) else integrated.copy()

    std['log2fc'] = pd.to_numeric(std.get('log2fc', np.nan), errors='coerce')
    std['pvalue'] = pd.to_numeric(std.get('pvalue', np.nan), errors='coerce')
    std['padj'] = pd.to_numeric(std.get('padj', np.nan), errors='coerce')
    std['_abs_log2fc'] = std['log2fc'].abs()
    std['_candidate_rank'] = std.get('is_candidate', pd.Series(dtype=bool)).fillna(False).astype(int)
    std['_significant_rank'] = std.get('is_significant', pd.Series(dtype=bool)).fillna(False).astype(int)
    std['_evidence_rank'] = pd.to_numeric(std.get('evidence_score', 0.0), errors='coerce').fillna(0.0)

    omics_order = sorted(std['omics_type'].dropna().astype(str).unique().tolist(), key=_omics_layer_sort_key)
    best_rows = {}
    for (feature_key, omics_type), sub in std.groupby(['feature_key', 'omics_type'], dropna=False):
        ranked = sub.sort_values(
            by=['_candidate_rank', '_significant_rank', '_evidence_rank', '_abs_log2fc'],
            ascending=[False, False, False, False],
            na_position='last',
        )
        if not ranked.empty:
            best_rows[(str(feature_key), str(omics_type))] = ranked.iloc[0]

    rows = []
    for _, row in integrated.iterrows():
        feature_key = str(row.get('feature_key') or '')
        out = {
            'feature_key': row.get('feature_key'),
            'representative_feature': row.get('representative_feature'),
            'priority_class': row.get('priority_class'),
            'candidate_omics': row.get('candidate_omics'),
            'candidate_omics_count': row.get('candidate_omics_count'),
            'significant_omics_count': row.get('significant_omics_count'),
            'direction_consistency': row.get('direction_consistency'),
            'combined_rank_score': row.get('combined_rank_score'),
        }
        for omics in omics_order:
            key = (feature_key, str(omics))
            if key in best_rows:
                best = best_rows[key]
                out[f'{omics}_feature_name'] = best.get('feature_name', '')
                out[f'{omics}_log2fc'] = best.get('log2fc', np.nan)
                out[f'{omics}_pvalue'] = best.get('pvalue', np.nan)
                out[f'{omics}_padj'] = best.get('padj', np.nan)
                out[f'{omics}_direction'] = best.get('direction', '')
                out[f'{omics}_candidate'] = bool(best.get('is_candidate'))
                out[f'{omics}_significant'] = bool(best.get('is_significant'))
            else:
                out[f'{omics}_feature_name'] = ''
                out[f'{omics}_log2fc'] = np.nan
                out[f'{omics}_pvalue'] = np.nan
                out[f'{omics}_padj'] = np.nan
                out[f'{omics}_direction'] = ''
                out[f'{omics}_candidate'] = False
                out[f'{omics}_significant'] = False
        rows.append(out)
    return pd.DataFrame(rows)


def build_correlation_pair_summary(correlation_pairs):
    """Summarize cross-omics log2FC concordance for the report."""
    columns = [
        'omics_pair', 'n_features', 'pearson_r', 'same_direction_count',
        'opposite_direction_count', 'both_candidate_count', 'both_significant_count',
        'mean_abs_delta_log2fc',
    ]
    if correlation_pairs is None or correlation_pairs.empty:
        return pd.DataFrame(columns=columns)
    df = correlation_pairs.copy()
    rows = []
    for pair, sub in df.groupby('omics_pair', dropna=False):
        x = pd.to_numeric(sub.get('log2fc_x', pd.Series(dtype=float)), errors='coerce')
        y = pd.to_numeric(sub.get('log2fc_y', pd.Series(dtype=float)), errors='coerce')
        mask = x.notna() & y.notna()
        r = np.nan
        if mask.sum() >= 2 and x[mask].std(ddof=0) > 0 and y[mask].std(ddof=0) > 0:
            try:
                r = float(np.corrcoef(x[mask], y[mask])[0, 1])
            except Exception:
                r = np.nan
        direction = sub.get('direction_pair', pd.Series(dtype=str)).astype(str)
        rows.append({
            'omics_pair': str(pair or 'Omics pair'),
            'n_features': int(mask.sum()),
            'pearson_r': r,
            'same_direction_count': int(direction.isin(['same_up', 'same_down']).sum()),
            'opposite_direction_count': int((direction == 'opposite').sum()),
            'both_candidate_count': int(sub.get('both_candidate', pd.Series(dtype=bool)).fillna(False).sum()),
            'both_significant_count': int(sub.get('both_significant', pd.Series(dtype=bool)).fillna(False).sum()),
            'mean_abs_delta_log2fc': float(pd.to_numeric(sub.get('abs_delta_log2fc', pd.Series(dtype=float)), errors='coerce').mean(skipna=True)),
        })
    result = pd.DataFrame(rows, columns=columns)
    if not result.empty:
        result = result.sort_values(['n_features', 'omics_pair'], ascending=[False, True]).reset_index(drop=True)
    return result


def build_multiomics_figure_plan(paths, input_overview, integrated_df, standardized_df,
                                 venn_wide, upset_intersections, network_edges,
                                 correlation_pairs, mapping_issues,
                                 pathway_ready_features=None,
                                 pathway_ranked_genes=None,
                                 candidate_followup=None):
    """Build a user-facing plan linking each result file to downstream plots."""
    def _base(key):
        value = paths.get(key, '') if isinstance(paths, dict) else ''
        return os.path.basename(value) if value else ''

    rows = [
        {
            'priority': 1,
            'analysis_question': 'Were input files recognized correctly?',
            'recommended_output': 'Input overview table',
            'software_location': 'AI Assistant / Raw Data Analysis result folder',
            'plot_or_table': 'Table',
            'input_file': _base('input_overview'),
            'why_it_matters': 'Confirms detected omics type, row count, candidate count, and detected statistical columns before interpretation.',
            'interpretation_focus': 'Check unknown omics types, missing log2FC, missing p/FDR columns, and unexpected candidate counts.',
            'status': 'ready' if input_overview is not None and not input_overview.empty else 'needs_input_review',
        },
        {
            'priority': 2,
            'analysis_question': 'Which features have cross-omics support?',
            'recommended_output': 'Multi-Omics Priority Plot plus integrated candidate ranking',
            'software_location': 'Visualization Plotting > Expression & QC > Multi-Omics Priority Plot',
            'plot_or_table': 'Figure + table',
            'input_file': _base('integrated_candidates'),
            'why_it_matters': 'Ranks features by candidate omics count, significant omics count, direction consistency, effect size, and evidence score. Bubble size and labels make support strength visible without reading every column.',
            'interpretation_focus': 'Prioritize core_cross_omics_consistent and two_omics_consistent candidates before single-layer candidates; inspect mixed-direction candidates separately.',
            'status': 'ready' if integrated_df is not None and not integrated_df.empty else 'no_integrated_candidates',
        },
        {
            'priority': 3,
            'analysis_question': 'How does each omics layer support each candidate?',
            'recommended_output': 'Multi-Omics Evidence Heatmap plus evidence matrix',
            'software_location': 'Visualization Plotting > Expression & QC > Multi-Omics Evidence Heatmap',
            'plot_or_table': 'Figure + matrix',
            'input_file': _base('evidence_matrix'),
            'why_it_matters': 'Puts log2FC, p/FDR, direction, candidate flag, and significance flag into one wide feature-by-omics table. The heatmap converts that table into a candidate-by-layer evidence map.',
            'interpretation_focus': 'Look for consistent direction, strong effect sizes, significant/candidate markers, and blank cells that indicate missing or unmapped layer evidence.',
            'status': 'ready' if integrated_df is not None and not integrated_df.empty else 'no_candidates',
        },
    ]
    rows.append({
        'priority': 4,
        'analysis_question': 'Are cross-omics effect sizes concordant?',
        'recommended_output': 'Omics Correlation Plot',
        'software_location': 'Visualization Plotting > Expression & QC > Omics Correlation Plot',
        'plot_or_table': 'Figure',
        'input_file': _base('correlation_pairs'),
        'why_it_matters': 'Compares paired log2FC values between omics layers and reveals same-direction, opposite-direction, and outlier features.',
        'interpretation_focus': 'High positive Pearson r and many same-direction candidates support concordance; opposite-direction candidates need biological review.',
        'status': 'ready' if correlation_pairs is not None and not correlation_pairs.empty else 'needs_features_observed_in_two_layers',
    })
    rows.append({
        'priority': 5,
        'analysis_question': 'Which candidate sets overlap?',
        'recommended_output': 'Venn Plot',
        'software_location': 'Visualization Plotting > Set & Enrichment > Venn Plot',
        'plot_or_table': 'Figure',
        'input_file': _base('feature_sets_for_venn'),
        'why_it_matters': 'Shows unique and shared candidate feature sets by omics type, significance, and direction.',
        'interpretation_focus': 'Use exact-region member CSV to identify the features behind every region; overlap is an evidence summary, not a statistical test.',
        'status': 'ready' if venn_wide is not None and len(getattr(venn_wide, 'columns', [])) >= 2 else 'needs_two_or_more_sets',
    })
    rows.append({
        'priority': 6,
        'analysis_question': 'How do four or more candidate sets intersect?',
        'recommended_output': 'UpSet Plot',
        'software_location': 'Visualization Plotting > Set & Enrichment > UpSet Plot',
        'plot_or_table': 'Figure',
        'input_file': _base('upset_intersections'),
        'why_it_matters': 'More readable than Venn diagrams for many sets and keeps exact set signatures plus feature members.',
        'interpretation_focus': 'Focus on large high-set-count intersections and audit feature_names/feature_keys behind each bar.',
        'status': 'ready' if upset_intersections is not None and not upset_intersections.empty else 'needs_candidate_set_members',
    })
    rows.append({
        'priority': 7,
        'analysis_question': 'Which candidates connect to omics evidence and priority classes?',
        'recommended_output': 'Functional Evidence Network',
        'software_location': 'Visualization Plotting > Networks > Functional Evidence Network',
        'plot_or_table': 'Figure',
        'input_file': _base('network_edges'),
        'why_it_matters': 'Colors edges by omics/direction evidence and links cross-omics features to priority classes.',
        'interpretation_focus': 'Priority nodes and multiomics_support edges highlight features worth pathway, literature, or validation follow-up.',
        'status': 'ready' if network_edges is not None and not network_edges.empty else 'no_network_edges',
    })
    rows.append({
        'priority': 8,
        'analysis_question': 'Which exact candidates should be validated next?',
        'recommended_output': 'Candidate follow-up table',
        'software_location': 'AI Assistant / result folder',
        'plot_or_table': 'Table',
        'input_file': _base('candidate_followup'),
        'why_it_matters': 'Turns the ranked candidate list into a practical follow-up plan with recommended plots, required inputs, and interpretation cautions.',
        'interpretation_focus': 'Use this table to decide which candidates need evidence heatmap review, correlation review, box/violin validation, pathway enrichment, or network follow-up.',
        'status': 'ready' if candidate_followup is not None and not candidate_followup.empty else 'no_candidate_followup_rows',
    })
    rows.append({
        'priority': 9,
        'analysis_question': 'Do identifiers need manual biological mapping?',
        'recommended_output': 'Mapping issue audit',
        'software_location': 'AI Assistant / result folder',
        'plot_or_table': 'Table',
        'input_file': _base('mapping_issues'),
        'why_it_matters': 'Protein and metabolite IDs may require UniProt, HMDB, KEGG Compound, or curated target-gene mapping.',
        'interpretation_focus': 'Review mapping warnings and provide a curated mapping_file before rerunning integration when cross-ID biological claims are needed.',
        'status': 'review' if mapping_issues is not None and not mapping_issues.empty else 'no_major_mapping_issues_detected',
    })
    rows.append({
        'priority': 10,
        'analysis_question': 'Which candidates are ready for GO/KEGG/GSEA input?',
        'recommended_output': 'Pathway-ready feature table and ranked gene list',
        'software_location': 'Pathway Set Analysis / GSEA follow-up',
        'plot_or_table': 'Table + ranked list',
        'input_file': _base('pathway_ready_features') or _base('pathway_ranked_genes'),
        'why_it_matters': 'Separates gene-level candidates that can enter enrichment from metabolite/protein IDs that still need curated mapping.',
        'interpretation_focus': 'Run enrichment on usable gene rows; treat metabolite rows as pathway-mapping candidates until HMDB/KEGG/target relations are curated.',
        'status': 'ready_for_gene_enrichment_review' if pathway_ranked_genes is not None and not pathway_ranked_genes.empty else 'requires_mapping_or_gene_like_candidates',
    })
    rows.append({
        'priority': 11,
        'analysis_question': 'Which pathways explain the candidate biology?',
        'recommended_output': 'GO/KEGG/GSEA or pathway network follow-up',
        'software_location': 'Pathway Set Analysis / Visualization Plotting > Set & Enrichment',
        'plot_or_table': 'Follow-up analysis',
        'input_file': _base('pathway_ranked_genes_rnk') or _base('integrated_candidates'),
        'why_it_matters': 'An excellent multi-omics report should not stop at overlaps; it should explain enriched functions and pathways.',
        'interpretation_focus': 'Use mapped gene symbols and direction-aware ranks; metabolite pathway claims require curated metabolite IDs.',
        'status': 'ready_to_run_enrichment' if pathway_ranked_genes is not None and not pathway_ranked_genes.empty else 'requires_pathway_database_or_mapping',
    })
    rows.append({
        'priority': 12,
        'analysis_question': 'Which hub genes/proteins are central in an interaction network?',
        'recommended_output': 'Four-Method Hub Network',
        'software_location': 'Visualization Plotting > Networks > Four-Method Hub Network',
        'plot_or_table': 'Figure',
        'input_file': 'external PPI/interaction edge table',
        'why_it_matters': 'Degree, EPC, MCC, and MNC hub screening requires an interaction network, not only differential-result tables.',
        'interpretation_focus': 'Use STRING/Cytoscape/PPI edges or curated functional relations; exported scores keep the full ranked hub table.',
        'status': 'requires_external_interaction_edges',
    })
    return pd.DataFrame(rows)


def _markdown_table(df, columns, max_rows=12):
    if df is None or df.empty:
        return ['No records available.']
    safe = df.copy().head(max_rows)
    existing = [col for col in columns if col in safe.columns]
    if not existing:
        existing = list(safe.columns[: min(6, len(safe.columns))])
    lines = ['| ' + ' | '.join(existing) + ' |', '| ' + ' | '.join(['---'] * len(existing)) + ' |']
    for _, row in safe.iterrows():
        values = []
        for col in existing:
            value = row.get(col, '')
            if isinstance(value, float):
                if math.isnan(value):
                    text = ''
                elif abs(value) >= 1000 or (abs(value) < 0.001 and value != 0):
                    text = f'{value:.3g}'
                else:
                    text = f'{value:.3f}'.rstrip('0').rstrip('.')
            else:
                text = str(value)
            text = text.replace('|', '/').replace('\n', ' ')
            if len(text) > 80:
                text = text[:77] + '...'
            values.append(text)
        lines.append('| ' + ' | '.join(values) + ' |')
    return lines


def _format_feature_list(values, max_items=10):
    clean = []
    seen = set()
    for value in values or []:
        text = str(value or '').strip()
        if not text or text.lower() in ('nan', 'none'):
            continue
        key = text.lower()
        if key in seen:
            continue
        seen.add(key)
        clean.append(text)
    if not clean:
        return 'none detected'
    shown = clean[:max_items]
    suffix = f' and {len(clean) - max_items} more' if len(clean) > max_items else ''
    return ', '.join(shown) + suffix


def _feature_names_from_mask(df, mask, max_items=10):
    if df is None or df.empty:
        return []
    try:
        sub = df.loc[mask].copy()
    except Exception:
        return []
    name_col = 'representative_feature' if 'representative_feature' in sub.columns else (
        'feature_key' if 'feature_key' in sub.columns else None
    )
    if not name_col:
        return []
    return [str(value).strip() for value in sub[name_col].head(max_items + 20).tolist()]


def _safe_number(value, digits=3):
    number = pd.to_numeric(pd.Series([value]), errors='coerce').iloc[0]
    if pd.isna(number):
        return 'NA'
    if digits <= 0:
        return str(int(round(float(number))))
    return f'{float(number):.{digits}g}'


def _append_current_interpretation(lines, integrated_df, correlation_summary, mapping_issues):
    lines.extend(['', '## Current Interpretation From This Result', ''])
    if integrated_df is None or integrated_df.empty:
        lines.append('- No integrated candidates were produced, so the current result can only be used for input QC and troubleshooting.')
        return

    total = len(integrated_df)
    priority = integrated_df.get('priority_class', pd.Series('', index=integrated_df.index)).astype(str)
    direction = integrated_df.get('direction_consistency', pd.Series('', index=integrated_df.index)).astype(str)
    candidate_counts = pd.to_numeric(integrated_df.get('candidate_omics_count', pd.Series(0, index=integrated_df.index)), errors='coerce').fillna(0)
    significant_counts = pd.to_numeric(integrated_df.get('significant_omics_count', pd.Series(0, index=integrated_df.index)), errors='coerce').fillna(0)

    core_consistent = _feature_names_from_mask(integrated_df, priority.eq('core_cross_omics_consistent'))
    two_consistent = _feature_names_from_mask(integrated_df, priority.eq('two_omics_consistent'))
    mixed = _feature_names_from_mask(integrated_df, direction.str.contains('mixed|opposite', case=False, na=False) | priority.str.contains('mixed', case=False, na=False))
    single_layer = _feature_names_from_mask(integrated_df, priority.str.contains('single_omics', case=False, na=False))
    multi_layer_count = int((candidate_counts >= 2).sum())
    core_layer_count = int((candidate_counts >= 3).sum())
    significant_multi_count = int((significant_counts >= 2).sum())

    lines.append(f'- The integration produced {total} ranked candidate feature(s). {multi_layer_count} have candidate support in at least two omics layers, {core_layer_count} have candidate support in at least three layers, and {significant_multi_count} are significant in at least two layers.')
    if core_consistent:
        lines.append(f'- Strongest same-direction multi-omics candidates: {_format_feature_list(core_consistent)}. These are the best first choices for candidate validation, pathway explanation, and network follow-up.')
    if two_consistent:
        lines.append(f'- Two-layer same-direction candidates: {_format_feature_list(two_consistent)}. These are useful secondary candidates, especially when they connect to the same pathway as the core candidates.')
    if mixed:
        lines.append(f'- Mixed-direction candidates: {_format_feature_list(mixed)}. They should not be described as simple up-regulated or down-regulated cross-omics hits until the biology is checked.')
    if single_layer:
        lines.append(f'- Single-layer candidates: {_format_feature_list(single_layer)}. These can be reported as layer-specific signals, but they are not cross-omics supported yet.')

    if correlation_summary is not None and not correlation_summary.empty:
        corr = correlation_summary.copy()
        corr['_pearson_numeric'] = pd.to_numeric(corr.get('pearson_r', pd.Series(dtype=float)), errors='coerce')
        corr['_n_numeric'] = pd.to_numeric(corr.get('n_features', pd.Series(dtype=float)), errors='coerce')
        valid = corr[corr['_pearson_numeric'].notna()].copy()
        if not valid.empty:
            best = valid.sort_values(['_pearson_numeric', '_n_numeric'], ascending=[False, False]).iloc[0]
            lines.append(
                f"- Strongest positive log2FC concordance: {best.get('omics_pair')} "
                f"(Pearson r={_safe_number(best.get('pearson_r'))}, n={_safe_number(best.get('n_features'), digits=0)}, "
                f"same-direction={_safe_number(best.get('same_direction_count'), digits=0)}, "
                f"opposite-direction={_safe_number(best.get('opposite_direction_count'), digits=0)})."
            )
        opposite_total = int(pd.to_numeric(corr.get('opposite_direction_count', pd.Series(dtype=float)), errors='coerce').fillna(0).sum())
        if opposite_total:
            lines.append(f'- The pairwise concordance table contains {opposite_total} opposite-direction feature comparison(s), so pathway context is required before making a mechanism claim.')

    if mapping_issues is not None and not mapping_issues.empty:
        issue_text = 'mapping issue rows'
        if 'issue' in mapping_issues.columns:
            counts = mapping_issues['issue'].value_counts().head(3)
            issue_text = ', '.join([f'{idx}: {int(val)}' for idx, val in counts.items()])
        lines.append(f'- Mapping audit: {issue_text}. Direct gene-protein-metabolite equivalence should be checked with curated identifiers before publication.')


def _append_supported_and_missing_conclusions(lines, integrated_df, correlation_summary, mapping_issues):
    lines.extend(['', '## What Conclusions Are Supported Now', ''])
    if integrated_df is None or integrated_df.empty:
        lines.append('- The current run supports input QC only; it does not yet support candidate-level biological interpretation.')
    else:
        lines.append('- The current run supports candidate prioritization from standardized differential-result tables using cross-omics support count, significant support count, log2FC direction, effect size, and p/FDR evidence.')
        lines.append('- It supports identifying same-direction multi-omics candidates, mixed-direction candidates, and single-layer candidates for separate biological interpretation.')
        if correlation_summary is not None and not correlation_summary.empty:
            lines.append('- It supports pairwise effect-size concordance review between omics layers through the correlation-pair and correlation-summary files.')
        if mapping_issues is not None and not mapping_issues.empty:
            lines.append('- It also supports a mapping-risk statement: some protein or metabolite identifiers still need curated biological mapping before direct mechanistic claims.')

    lines.extend(['', '## What Cannot Be Concluded Yet', ''])
    missing = [
        'It cannot prove causal mechanisms or pathway direction by itself; enrichment or pathway-network analysis is still needed.',
        'It cannot prove direct metabolite-to-gene or protein-to-gene relationships without curated ID mapping or known biochemical relations.',
        'It cannot detect sample outliers, batch effects, or normalization problems unless raw or normalized sample matrices are supplied.',
        'It cannot call network hub genes/proteins without an external PPI, STRING, Cytoscape-exported, or curated interaction edge table.',
        'It cannot replace biological validation; it prioritizes candidates for validation and interpretation.',
    ]
    for item in missing:
        lines.append(f'- {item}')


def _append_plot_reading_order(lines):
    lines.extend(['', '## Recommended Plot Reading Order', ''])
    reading_order = [
        'Multi-Omics Priority Plot: start with the ranked candidate table to see which features have the strongest cross-layer evidence.',
        'Multi-Omics Evidence Heatmap: verify for each candidate which omics layers support it, whether directions agree, and where evidence is missing.',
        'Omics Correlation Plot: check whether paired log2FC values agree between two omics layers and identify opposite-direction outliers.',
        'Venn Plot or UpSet Plot: summarize set overlaps; use UpSet when there are many sets or when zero-size regions would clutter a Venn diagram.',
        'Functional Evidence Network: show how candidate features connect to omics evidence, direction, and priority classes.',
        'Pathway enrichment, pathway network, and Four-Method Hub Network: run after curated mapping and external interaction or pathway resources are available.',
    ]
    for item in reading_order:
        lines.append(f'- {item}')


def _output_file_descriptions():
    return {
        'standardized_results': 'long standardized table with detected omics type, feature ID/name, log2FC, p/FDR, direction, candidate flag, and mapping status.',
        'integrated_candidates': 'main ranked candidate table; direct input for Multi-Omics Priority Plot and candidate-selection review.',
        'evidence_matrix': 'candidate-by-omics matrix with per-layer log2FC, p/FDR, direction, candidate, and significance fields; direct input for Multi-Omics Evidence Heatmap.',
        'omics_summary': 'layer-level QC summary with row counts, candidate counts, significant counts, direction counts, and mapping issue counts.',
        'candidate_followup': 'candidate-level next-step table listing recommended plots, required inputs, interpretation questions, and cautions.',
        'pathway_ready_features': 'feature-level table separating gene-enrichment-ready candidates from metabolite/protein rows that still need curated mapping.',
        'pathway_ranked_genes': 'ranked gene CSV for GO/KEGG/GSEA follow-up after checking gene symbols and organism.',
        'pathway_ranked_genes_rnk': 'two-column RNK text file for preranked GSEA-style workflows.',
        'correlation_pairs': 'paired log2FC table for features observed in two layers; direct input for Omics Correlation Plot.',
        'correlation_summary': 'pairwise concordance summary with Pearson r, same/opposite direction counts, and shared candidate/significant counts.',
        'feature_sets_for_venn': 'wide candidate-set table for Venn Plot.',
        'feature_set_members': 'exact feature membership table behind Venn and UpSet regions.',
        'upset_intersections': 'intersection-size table for UpSet Plot and multi-set overlap review.',
        'network_edges': 'edge table for Functional Evidence Network, connecting features to omics evidence, direction, and priority classes.',
        'figure_plan': 'recommended figure/table plan linking each result file to the software module and interpretation question.',
        'mapping_issues': 'audit table for unmapped or risky identifiers, especially protein and metabolite features.',
    }


def write_multiomics_report(output_path, input_overview, omics_summary,
                            integrated_df, evidence_matrix, correlation_summary,
                            figure_plan, mapping_issues, paths,
                            pvalue_threshold=0.05, log2fc_threshold=1.0,
                            mapping_file=None, candidate_followup=None,
                            pathway_ready_features=None, pathway_ranked_genes=None):
    """Write a clear Markdown report that explains what was done and what to plot next."""
    lines = [
        '# Multi-Omics Integration Report',
        '',
        '## Executive Summary',
        '',
        f'- Input tables: {len(input_overview) if input_overview is not None else 0}',
        f'- Standardized omics layers: {len(omics_summary) if omics_summary is not None else 0}',
        f'- Integrated candidate features: {len(integrated_df) if integrated_df is not None else 0}',
        f'- p/FDR threshold: {pvalue_threshold}',
        f'- absolute log2FC threshold: {log2fc_threshold}',
        f'- user mapping file: {mapping_file or "not provided"}',
        '',
        'This report explains the generated result files, the candidate ranking logic, the recommended plots, and the limitations that must be checked before manuscript-level interpretation.',
        '',
        '## What The Software Did',
        '',
        '1. Read each transcriptome, proteome, metabolome, or generic differential-result table separately.',
        '2. Detected feature, log2FC, p-value/FDR, status, and omics-type columns using column-name aliases.',
        '3. Standardized rows into one long table without silently inventing UniProt, HMDB, KEGG Compound, or metabolite-to-gene mappings.',
        '4. Ranked features by candidate omics count, significant omics count, direction consistency, effect size, and evidence score.',
        '5. Prepared cache-ready files for Multi-Omics Priority Plot, Multi-Omics Evidence Heatmap, Omics Correlation, Venn, UpSet, Functional Evidence Network, candidate follow-up, and downstream pathway/network follow-up.',
        '',
        '## Input And Layer QC',
        '',
    ]
    lines.extend(_markdown_table(
        input_overview,
        ['source_table', 'detected_omics_type', 'standardized_rows', 'candidate_rows', 'significant_rows',
         'feature_columns_used', 'log2fc_columns_used', 'pvalue_columns_used', 'padj_columns_used'],
        max_rows=20,
    ))
    lines.extend(['', '## Omics Layer Summary', ''])
    lines.extend(_markdown_table(
        omics_summary,
        ['omics_type', 'row_count', 'unique_feature_count', 'candidate_count', 'significant_count',
         'up_count', 'down_count', 'missing_log2fc_count', 'missing_pvalue_or_fdr_count', 'not_mapped_count'],
        max_rows=20,
    ))
    lines.extend(['', '## Candidate Priority Classes', ''])
    if integrated_df is not None and not integrated_df.empty and 'priority_class' in integrated_df.columns:
        counts = integrated_df['priority_class'].value_counts().rename_axis('priority_class').reset_index(name='feature_count')
        lines.extend(_markdown_table(counts, ['priority_class', 'feature_count'], max_rows=20))
    else:
        lines.append('No integrated candidates were produced.')
    lines.extend(['', '## Top Candidate Features', ''])
    lines.extend(_markdown_table(
        integrated_df,
        ['representative_feature', 'priority_class', 'candidate_omics', 'candidate_omics_count',
         'significant_omics_count', 'direction_consistency', 'best_padj', 'max_abs_log2fc',
         'recommended_followup_plot'],
        max_rows=20,
    ))
    _append_current_interpretation(lines, integrated_df, correlation_summary, mapping_issues)
    lines.extend(['', '## Cross-Omics Concordance Summary', ''])
    lines.extend(_markdown_table(
        correlation_summary,
        ['omics_pair', 'n_features', 'pearson_r', 'same_direction_count',
         'opposite_direction_count', 'both_candidate_count', 'both_significant_count',
         'mean_abs_delta_log2fc'],
        max_rows=20,
    ))
    _append_supported_and_missing_conclusions(lines, integrated_df, correlation_summary, mapping_issues)
    lines.extend(['', '## Candidate, Mapping, And Pathway Follow-Up', ''])
    if candidate_followup is not None and not candidate_followup.empty:
        lines.append('Candidate-specific next steps:')
        lines.extend(_markdown_table(
            candidate_followup,
            ['candidate', 'priority_class', 'direction_consistency', 'first_review_plot',
             'recommended_followup_figures', 'recommended_analysis', 'interpretation_caution'],
            max_rows=20,
        ))
    else:
        lines.append('No candidate follow-up rows were generated.')
    lines.append('')
    if pathway_ready_features is not None and not pathway_ready_features.empty:
        gene_ready = int(pathway_ready_features.get('usable_for_gene_enrichment', pd.Series(dtype=bool)).fillna(False).sum())
        metabolite_ready = int(pathway_ready_features.get('usable_for_metabolite_pathway', pd.Series(dtype=bool)).fillna(False).sum())
        mapping_needed = int(pathway_ready_features.get('requires_id_mapping', pd.Series(dtype=bool)).fillna(False).sum())
        lines.append(f'Pathway preparation summary: {gene_ready} gene-enrichment-ready row(s), {metabolite_ready} metabolite-pathway candidate row(s), and {mapping_needed} row(s) still requiring ID curation.')
        lines.extend(_markdown_table(
            pathway_ready_features,
            ['representative_feature', 'pathway_input_id', 'priority_class',
             'usable_for_gene_enrichment', 'usable_for_metabolite_pathway',
             'requires_id_mapping', 'recommended_analysis', 'interpretation_note'],
            max_rows=20,
        ))
    else:
        lines.append('No pathway-ready feature table was generated.')
    lines.append('')
    if pathway_ranked_genes is not None and not pathway_ranked_genes.empty:
        lines.append(f'Ranked gene entries prepared for enrichment review: {len(pathway_ranked_genes)}.')
    else:
        lines.append('No ranked gene entries are ready for enrichment yet; provide curated mapping or gene-like candidates first.')
    _append_plot_reading_order(lines)
    lines.extend(['', '## Recommended Figure Plan', ''])
    lines.extend(_markdown_table(
        figure_plan,
        ['priority', 'analysis_question', 'recommended_output', 'software_location',
         'input_file', 'interpretation_focus', 'status'],
        max_rows=20,
    ))
    lines.extend(['', '## Key Output Files', ''])
    if isinstance(paths, dict):
        descriptions = _output_file_descriptions()
        for key in [
            'standardized_results', 'integrated_candidates', 'evidence_matrix',
            'omics_summary', 'candidate_followup',
            'pathway_ready_features', 'pathway_ranked_genes', 'pathway_ranked_genes_rnk',
            'correlation_pairs', 'correlation_summary',
            'feature_sets_for_venn', 'feature_set_members', 'upset_intersections',
            'network_edges', 'figure_plan', 'mapping_issues',
        ]:
            value = paths.get(key)
            if value:
                lines.append(f'- `{os.path.basename(value)}`: {descriptions.get(key, key.replace("_", " "))}')
    lines.extend(['', '## What Is Still Needed For An Excellent Manuscript-Grade Report', ''])
    gaps = [
        'Sample-level experimental design and batch variables, if available, should be reported together with the omics results.',
        'Protein and metabolite identifiers should be mapped with a curated table before claiming direct gene-protein-metabolite biology.',
        'Pathway enrichment or pathway-network interpretation should be run on mapped candidates instead of relying only on overlap counts.',
        'Key candidates should be shown with follow-up expression/intensity box or violin plots from the original normalized matrices.',
        'Interaction-network hub analysis requires an external PPI or curated interaction edge table.',
        'Biological interpretation should distinguish same-direction, opposite-direction, and layer-specific candidates.',
    ]
    for gap in gaps:
        lines.append(f'- {gap}')
    lines.extend(['', '## Mapping And Interpretation Warnings', ''])
    if mapping_issues is not None and not mapping_issues.empty:
        issue_counts = mapping_issues['issue'].value_counts().rename_axis('issue').reset_index(name='row_count') if 'issue' in mapping_issues else pd.DataFrame()
        lines.extend(_markdown_table(issue_counts, ['issue', 'row_count'], max_rows=20))
    else:
        lines.append('No major mapping issues were detected from standardized rows. This does not guarantee biological ID equivalence; check protein/metabolite IDs manually when needed.')
    lines.extend(['', '## Interpretation Rules', ''])
    rules = [
        'Treat overlap and UpSet results as evidence summaries, not statistical significance tests.',
        'Prioritize candidates supported by at least two omics layers and consistent direction before single-layer candidates.',
        'Opposite-direction transcript/protein/metabolite signals can be biologically meaningful, but they require pathway or mechanistic context.',
        'Use vector PDF/SVG or high-DPI PNG exports for manuscript figures.',
    ]
    for rule in rules:
        lines.append(f'- {rule}')
    report_text = '\n'.join(lines).rstrip() + '\n'
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write(report_text)
    try:
        from .report_export import write_markdown_companion_exports
    except Exception:
        try:
            from report_export import write_markdown_companion_exports
        except Exception:
            write_markdown_companion_exports = None
    if write_markdown_companion_exports is not None:
        try:
            write_markdown_companion_exports(output_path, markdown_text=report_text, title='Multi-Omics Integration Report')
        except Exception:
            pass
    return output_path


def write_summary_text(output_path, input_overview, integrated_df, standardized_df,
                       pvalue_threshold=0.05, log2fc_threshold=1.0, mapping_file=None):
    lines = [
        'Multi-Omics Integration Summary',
        '===============================',
        '',
        'Purpose',
        '-------',
        'This file summarizes transcriptome, proteome, and metabolome result tables after column standardization and candidate integration.',
        'The workflow prepares readable CSV files for Multi-Omics Priority Plot, Multi-Omics Evidence Heatmap, Venn/UpSet-style review, cross-omics log2FC concordance plots, functional networks, ID mapping curation, pathway follow-up, and single-feature plots.',
        '',
        'Thresholds',
        '----------',
        f'p-value/FDR threshold: {pvalue_threshold}',
        f'absolute log2FC threshold: {log2fc_threshold}',
        f'user-provided mapping file: {mapping_file or "not provided"}',
        '',
        'Input Overview',
        '--------------',
    ]
    if input_overview.empty:
        lines.append('No input tables were standardized.')
    else:
        for _, row in input_overview.iterrows():
            lines.append(
                f"- {row.get('source_table')}: omics={row.get('detected_omics_type')}, "
                f"rows={row.get('standardized_rows')}, candidates={row.get('candidate_rows')}, "
                f"significant={row.get('significant_rows')}"
            )
    lines.extend([
        '',
        'Integrated Candidate Summary',
        '----------------------------',
        f'Standardized feature rows: {len(standardized_df)}',
        f'Unique integrated features: {len(integrated_df)}',
    ])
    if not integrated_df.empty:
        for label in ('core_cross_omics_consistent', 'core_cross_omics_mixed', 'two_omics_consistent',
                      'two_omics_mixed', 'single_omics_significant', 'single_omics_candidate'):
            count = int((integrated_df['priority_class'] == label).sum())
            if count:
                lines.append(f'{label}: {count}')
        lines.extend(['', 'Top candidates', '--------------'])
        for _, row in integrated_df.head(20).iterrows():
            lines.append(
                f"- {row.get('representative_feature')} | priority={row.get('priority_class')} | "
                f"candidate_omics={row.get('candidate_omics')} | direction={row.get('direction_consistency')}"
            )
    lines.extend([
        '',
        'Important Interpretation Notes',
        '------------------------------',
        '1. This integration does not invent ID mappings. Features are merged by the standardized feature key available in the input tables.',
        '2. Protein and metabolite IDs often require external annotation, such as UniProt, KEGG Compound, HMDB, or a user-provided mapping table.',
        '3. Load multiomics_integrated_candidates.csv into Multi-Omics Priority Plot to review which candidates deserve follow-up first.',
        '4. Load multiomics_evidence_matrix.csv into Multi-Omics Evidence Heatmap to confirm which omics layers support each candidate.',
        '5. Provide a curated mapping_file when UniProt, HMDB, KEGG Compound, protein, or metabolite IDs need harmonization.',
        '6. Use multiomics_pathway_ready_features.csv and multiomics_pathway_ranked_genes.rnk for GO/KEGG/GSEA follow-up only after checking gene symbols and organism.',
        '7. A Venn overlap is an evidence summary, not a statistical test.',
        '8. Cross-omics candidates should be interpreted with direction consistency, pathway context, and network evidence together.',
    ])
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write('\n'.join(lines).rstrip() + '\n')
    return output_path


def integrate_multiomics_result_files(file_paths, output_dir, prefix='multiomics',
                                      pvalue_threshold=0.05, log2fc_threshold=1.0,
                                      omics_type_by_file=None, max_network_features=300,
                                      mapping_file=None):
    if isinstance(file_paths, str):
        file_paths = [p.strip() for p in file_paths.split(';') if p.strip()]
    file_paths = [str(path) for path in (file_paths or []) if str(path).strip()]
    if len(file_paths) < 2:
        raise ValueError('Multi-omics integration requires at least two result files.')
    os.makedirs(output_dir, exist_ok=True)
    omics_type_by_file = omics_type_by_file or {}

    standardized_tables = []
    for file_path in file_paths:
        if not os.path.exists(file_path):
            raise ValueError(f'Input file does not exist: {file_path}')
        df = read_omics_table(file_path)
        requested_omics = omics_type_by_file.get(file_path) or omics_type_by_file.get(os.path.basename(file_path))
        std = standardize_omics_result_table(
            file_path,
            df=df,
            omics_type=requested_omics,
            pvalue_threshold=pvalue_threshold,
            log2fc_threshold=log2fc_threshold,
        )
        standardized_tables.append((file_path, std))

    standardized_df = pd.concat([df for _, df in standardized_tables], ignore_index=True) if standardized_tables else pd.DataFrame()
    standardized_df = apply_multiomics_mapping(standardized_df, mapping_file=mapping_file)
    integrated_df = build_integrated_candidates(standardized_df)
    venn_wide, venn_members = build_feature_sets_for_venn(standardized_df)
    upset_intersections = build_upset_intersections(venn_members)
    network_edges = build_multiomics_network_edges(standardized_df, integrated_df, max_features=max_network_features)
    correlation_pairs = build_multiomics_correlation_pairs(standardized_df)
    correlation_summary = build_correlation_pair_summary(correlation_pairs)
    omics_summary = build_omics_layer_summary(standardized_df)
    evidence_matrix = build_multiomics_evidence_matrix(standardized_df, integrated_df)
    input_overview = build_input_overview(standardized_tables)
    mapping_issues = build_mapping_issues(standardized_df)
    pathway_ready_features, pathway_ranked_genes = build_multiomics_pathway_ready_outputs(standardized_df, integrated_df)
    candidate_followup = build_multiomics_candidate_followup_table(integrated_df, pathway_ready_features)

    paths = {
        'standardized_results': os.path.join(output_dir, f'{prefix}_standardized_results.csv'),
        'integrated_candidates': os.path.join(output_dir, f'{prefix}_integrated_candidates.csv'),
        'evidence_matrix': os.path.join(output_dir, f'{prefix}_evidence_matrix.csv'),
        'omics_summary': os.path.join(output_dir, f'{prefix}_omics_summary.csv'),
        'candidate_followup': os.path.join(output_dir, f'{prefix}_candidate_followup_table.csv'),
        'pathway_ready_features': os.path.join(output_dir, f'{prefix}_pathway_ready_features.csv'),
        'pathway_ranked_genes': os.path.join(output_dir, f'{prefix}_pathway_ranked_genes.csv'),
        'pathway_ranked_genes_rnk': os.path.join(output_dir, f'{prefix}_pathway_ranked_genes.rnk'),
        'feature_sets_for_venn': os.path.join(output_dir, f'{prefix}_feature_sets_for_venn.csv'),
        'feature_set_members': os.path.join(output_dir, f'{prefix}_feature_set_members.csv'),
        'upset_intersections': os.path.join(output_dir, f'{prefix}_upset_intersections.csv'),
        'network_edges': os.path.join(output_dir, f'{prefix}_network_edges.csv'),
        'correlation_pairs': os.path.join(output_dir, f'{prefix}_correlation_pairs.csv'),
        'correlation_summary': os.path.join(output_dir, f'{prefix}_correlation_summary.csv'),
        'input_overview': os.path.join(output_dir, f'{prefix}_input_overview.csv'),
        'mapping_issues': os.path.join(output_dir, f'{prefix}_mapping_issues.csv'),
        'figure_plan': os.path.join(output_dir, f'{prefix}_figure_plan.csv'),
        'report': os.path.join(output_dir, f'{prefix}_report.md'),
        'report_txt': os.path.join(output_dir, f'{prefix}_report.txt'),
        'report_pdf': os.path.join(output_dir, f'{prefix}_report.pdf'),
        'summary': os.path.join(output_dir, f'{prefix}_summary.txt'),
        'method_notes': os.path.join(output_dir, f'{prefix}_method_notes.txt'),
    }
    figure_plan = build_multiomics_figure_plan(
        paths,
        input_overview,
        integrated_df,
        standardized_df,
        venn_wide,
        upset_intersections,
        network_edges,
        correlation_pairs,
        mapping_issues,
        pathway_ready_features=pathway_ready_features,
        pathway_ranked_genes=pathway_ranked_genes,
        candidate_followup=candidate_followup,
    )

    standardized_df.to_csv(paths['standardized_results'], index=False, encoding='utf-8-sig')
    integrated_df.to_csv(paths['integrated_candidates'], index=False, encoding='utf-8-sig')
    evidence_matrix.to_csv(paths['evidence_matrix'], index=False, encoding='utf-8-sig')
    omics_summary.to_csv(paths['omics_summary'], index=False, encoding='utf-8-sig')
    candidate_followup.to_csv(paths['candidate_followup'], index=False, encoding='utf-8-sig')
    pathway_ready_features.to_csv(paths['pathway_ready_features'], index=False, encoding='utf-8-sig')
    pathway_ranked_genes.to_csv(paths['pathway_ranked_genes'], index=False, encoding='utf-8-sig')
    pathway_ranked_genes[['gene_symbol', 'rank_score']].to_csv(
        paths['pathway_ranked_genes_rnk'],
        index=False,
        header=False,
        sep='\t',
        encoding='utf-8',
    )
    venn_wide.to_csv(paths['feature_sets_for_venn'], index=False, encoding='utf-8-sig')
    venn_members.to_csv(paths['feature_set_members'], index=False, encoding='utf-8-sig')
    upset_intersections.to_csv(paths['upset_intersections'], index=False, encoding='utf-8-sig')
    network_edges.to_csv(paths['network_edges'], index=False, encoding='utf-8-sig')
    correlation_pairs.to_csv(paths['correlation_pairs'], index=False, encoding='utf-8-sig')
    correlation_summary.to_csv(paths['correlation_summary'], index=False, encoding='utf-8-sig')
    input_overview.to_csv(paths['input_overview'], index=False, encoding='utf-8-sig')
    mapping_issues.to_csv(paths['mapping_issues'], index=False, encoding='utf-8-sig')
    figure_plan.to_csv(paths['figure_plan'], index=False, encoding='utf-8-sig')
    write_summary_text(paths['summary'], input_overview, integrated_df, standardized_df,
                       pvalue_threshold=pvalue_threshold, log2fc_threshold=log2fc_threshold,
                       mapping_file=mapping_file)
    write_multiomics_report(
        paths['report'],
        input_overview,
        omics_summary,
        integrated_df,
        evidence_matrix,
        correlation_summary,
        figure_plan,
        mapping_issues,
        paths,
        pvalue_threshold=pvalue_threshold,
        log2fc_threshold=log2fc_threshold,
        mapping_file=mapping_file,
        candidate_followup=candidate_followup,
        pathway_ready_features=pathway_ready_features,
        pathway_ranked_genes=pathway_ranked_genes,
    )
    with open(paths['method_notes'], 'w', encoding='utf-8') as f:
        f.write(
            'Multi-Omics Integration Method Notes\n'
            '===================================\n\n'
            'Inputs are transcriptome, proteome, metabolome, or generic differential-result tables.\n'
            'The software standardizes feature, omics_type, log2fc, pvalue, and FDR/padj columns using column-name aliases.\n'
        'Candidate status is assigned when a feature passes the p/FDR threshold and log2FC threshold, or when the input table already marks it as regulated.\n'
        'Integrated priority is based on the number of candidate omics layers, the number of significant omics layers, direction consistency, effect size, and p/FDR evidence.\n'
        'The evidence matrix provides one wide row per integrated feature with per-layer log2FC, p/FDR, direction, candidate, and significance flags.\n'
        'The candidate follow-up table records the recommended next plots, required input files, interpretation question, and caution for each candidate.\n'
        'The ID mapping template is user-editable and should be filled before claiming exact protein/metabolite/gene equivalence.\n'
        'The pathway-ready feature table and ranked-gene RNK file prepare GO/KEGG/GSEA follow-up without running enrichment automatically.\n'
        'The figure plan records which result file supports each downstream plot and what question that plot answers.\n'
        'The UpSet-style intersection table records exact set signatures and intersection sizes for cases where more than three candidate sets are useful.\n'
        'The correlation-pair table records pairwise log2FC values for features observed in at least two omics layers, so Omics Correlation Plot can inspect direction concordance and effect-size agreement.\n'
        'No external ID mapping is silently performed. Use a curated mapping table for UniProt, HMDB, KEGG Compound, or metabolite-to-gene relationships when exact biological mapping is required.\n'
            f'User-provided mapping file: {mapping_file or "not provided"}\n'
        )

    return {
        'files': paths,
        'standardized_rows': int(len(standardized_df)),
        'integrated_features': int(len(integrated_df)),
        'input_overview': input_overview,
        'omics_summary': omics_summary,
        'figure_plan': figure_plan,
        'candidate_followup': candidate_followup,
        'pathway_ready_features': pathway_ready_features,
        'pathway_ranked_genes': pathway_ranked_genes,
        'top_candidates': integrated_df.head(20).copy(),
    }
