import math
import os
import re
import time
import unicodedata
from collections import defaultdict
from urllib.parse import quote
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd

try:
    from Connect.agent.cache_policy import cache_reads_allowed, cache_writes_allowed
except ImportError:
    from agent.cache_policy import cache_reads_allowed, cache_writes_allowed

try:
    from .resource_paths import get_resource_path
except ImportError:
    from resource_paths import get_resource_path


_OMICS_LAYER_ORDER = (
    ('transcript', 0),
    ('mrna', 0),
    ('rna', 0),
    ('gene_expression', 0),
    ('proteom', 1),
    ('protein', 1),
    ('acetyl', 2),
    ('phosphoproteom', 3),
    ('phospho', 3),
    ('ubiquitin', 4),
    ('ubiq', 4),
    ('atac', 5),
    ('chromatin', 5),
    ('methyl', 6),
    ('metabol', 7),
    ('compound', 7),
    ('lipid', 8),
)

GENE_LEVEL_OMICS = frozenset({
    'transcriptome', 'proteome', 'acetylome', 'phosphoproteome',
    'ubiquitinome', 'atac', 'methylation',
})
SUPPORTED_OMICS = (
    'transcriptome', 'proteome', 'acetylome', 'phosphoproteome',
    'ubiquitinome', 'atac', 'methylation', 'metabolome',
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
COMPARISON_ALIASES = ('comparison', 'contrast', 'group_comparison', 'comparison_name')
VIP_ALIASES = ('VIP', 'vip', 'pls_vip', 'plsda_vip', 'opls_vip', 'oplsda_vip')
PATHWAY_ALIASES = (
    'KEGG', 'kegg', 'KEGG_Pathways', 'kegg_pathways', 'kegg_pathway',
    'pathway', 'pathways', 'Pathway', 'Pathways', 'reactome', 'Reactome'
)
METABOLITE_PATHWAY_MEMBER_ALIASES = (
    'member', 'source_id', 'metabolite', 'metabolite_name', 'compound',
    'compound_name', 'hmdb', 'hmdb_id', 'kegg_compound', 'kegg_compound_id',
    'cpd_id', 'cpd_ID', 'compound_id', 'feature_id', 'feature_name'
)
NON_CANDIDATE_STATUS_TERMS = (
    '', 'nan', 'none', 'not_significant', 'not significant', 'ns',
    'unchanged', 'no_change', 'no change', 'not regulated', 'not_regulated'
)
DIRECTION_ONLY_STATUS_TERMS = (
    'up', 'down', 'increase', 'decrease', 'increased', 'decreased',
    'higher', 'lower'
)
EXPLICIT_CANDIDATE_STATUS_TERMS = (
    'significant', 'sig', 'differential', 'differentially_expressed',
    'differentially expressed', 'deg', 'dep', 'dam', 'dem', 'regulated',
    'upregulated', 'downregulated', 'up-regulated', 'down-regulated',
    'significant_up', 'significant_down', 'significant up', 'significant down'
)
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
    elif omics_type in GENE_LEVEL_OMICS:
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


def _first_text(value, split_multi=True):
    if value is None:
        return ''
    if isinstance(value, float) and np.isnan(value):
        return ''
    text = str(value).strip()
    if not text or text.lower() in ('nan', 'none', 'null', 'unknown'):
        return ''
    if not split_multi:
        return text
    parts = re.split(r'[;,|]\s*', text)
    return parts[0].strip() if parts else text


def normalize_feature_key(value, omics_type=''):
    text = _first_text(value, split_multi=(str(omics_type or '').lower() != 'metabolome'))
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
        source = _first_text(row.get(source_col), split_multi=False)
        target = _first_text(row.get(target_col), split_multi=False)
        if not source or not target:
            continue
        display = _first_text(row.get(display_col), split_multi=False) if display_col else target
        relation = _first_text(row.get(type_col), split_multi=False) if type_col else ''
        record = {
            'mapped_feature_key': normalize_feature_key(target),
            'mapped_feature_name': display or target,
            'mapping_relation': relation,
            'mapping_source_file': str(mapping_file),
        }
        for key in {
            normalize_feature_key(source),
            normalize_feature_key(source, 'metabolome'),
            normalize_feature_key(_first_text(source)),
        }:
            if key:
                mapping[key] = record
    return mapping


def apply_multiomics_mapping(standardized_df, mapping_file=None):
    if standardized_df.empty:
        return standardized_df
    result = standardized_df.copy()
    result['original_feature_key'] = result.get('feature_key', '')
    result['original_feature_name'] = result.get('feature_name', '')
    result['mapped_feature_key'] = ''
    result['mapped_feature_name'] = ''
    result['mapping_scope'] = ''
    result['mapping_status'] = 'not_mapped'
    result['mapping_relation'] = ''
    result['mapping_source_file'] = ''
    if not mapping_file:
        return result
    mapping = load_multiomics_mapping(mapping_file)
    if not mapping:
        return result
    for idx, row in result.iterrows():
        row_omics = str(row.get('omics_type') or '').strip().lower()
        candidate_keys = [
            normalize_feature_key(row.get('feature_key'), row_omics),
            normalize_feature_key(row.get('feature_id'), row_omics),
            normalize_feature_key(row.get('feature_name'), row_omics),
        ]
        match = None
        for key in candidate_keys:
            if key in mapping:
                match = mapping[key]
                break
        if not match:
            continue
        mapped_key = match.get('mapped_feature_key') or ''
        mapped_name = match.get('mapped_feature_name') or ''
        result.at[idx, 'mapped_feature_key'] = mapped_key
        result.at[idx, 'mapped_feature_name'] = mapped_name

        # A metabolite-to-HMDB/KEGG/pathway mapping is an annotation relation,
        # not proof that multiple measured lipid/metabolite features are the
        # same molecule. Preserve the original feature identity for integration
        # and use the mapped identifier only for pathway lookup. Gene/protein
        # mappings may still define a shared gene-level integration identity.
        if row_omics == 'metabolome':
            result.at[idx, 'mapping_scope'] = 'annotation_only'
        else:
            result.at[idx, 'feature_key'] = mapped_key or row.get('feature_key')
            result.at[idx, 'feature_name'] = mapped_name or row.get('feature_name')
            result.at[idx, 'mapping_scope'] = 'integration_identity'
        result.at[idx, 'mapping_status'] = 'mapped'
        result.at[idx, 'mapping_relation'] = match.get('mapping_relation', '')
        result.at[idx, 'mapping_source_file'] = match.get('mapping_source_file', '')
    return result


def canonical_omics_type(value='', file_path='', columns=None):
    columns = [] if columns is None else list(columns)
    explicit = re.sub(r'[^a-z0-9]+', '', str(value or '').strip().lower())
    explicit_aliases = (
        ('phosphoproteome', ('phosphoproteome', 'phosphoproteomics', 'phospho')),
        ('acetylome', ('acetylome', 'acetylomics', 'acetyl')),
        ('ubiquitinome', ('ubiquitinome', 'ubiquitylome', 'ubiquitome', 'ubiquitin', 'ubiq')),
        ('methylation', ('methylation', 'methylome', 'methyl')),
        ('atac', ('atacseq', 'atac', 'chromatinaccessibility')),
        ('metabolome', ('metabolome', 'metabolomics', 'metabolite', 'compound', 'lipidome', 'lipidomics')),
        ('proteome', ('proteome', 'proteomics', 'protein')),
        ('transcriptome', ('transcriptome', 'transcriptomics', 'rnaseq', 'rna', 'geneexpression')),
    )
    if explicit:
        for canonical, aliases in explicit_aliases:
            if any(alias in explicit for alias in aliases):
                return canonical
    raw = ' '.join([
        str(value or ''),
        str(file_path or ''),
        ' '.join(str(col) for col in columns),
    ]).lower()
    if any(token in raw for token in ('phosphoproteom', 'phospho_')):
        return 'phosphoproteome'
    if any(token in raw for token in ('acetylome', 'acetyl_')):
        return 'acetylome'
    if any(token in raw for token in ('ubiquitinome', 'ubiquitylome', 'ubiq_')):
        return 'ubiquitinome'
    if any(token in raw for token in ('methylation', 'methylome', 'methyl_')):
        return 'methylation'
    if any(token in raw for token in ('atac-seq', 'atacseq', 'atac_')):
        return 'atac'
    if any(token in raw for token in ('metabol', 'compound', 'hmdb', 'kegg_compound', 'lipid')):
        return 'metabolome'
    if any(token in raw for token in ('protein', 'proteom', 'uniprot', 'maxquant', 'peptide')):
        return 'proteome'
    if any(token in raw for token in ('transcript', 'rnaseq', 'rna-seq', 'mrna', 'rna_', 'gene expression', 'raw count', 'count matrix')):
        return 'transcriptome'
    if any(_norm_col_name(col) in {_norm_col_name(x) for x in METABOLITE_ALIASES} for col in columns):
        return 'metabolome'
    if any(_norm_col_name(col) in {_norm_col_name(x) for x in PROTEIN_ID_ALIASES + ('protein_name',)} for col in columns):
        return 'proteome'
    if any(_norm_col_name(col) in {_norm_col_name(x) for x in GENE_ALIASES} for col in columns):
        return 'transcriptome'
    return 'unknown_omics'


def read_omics_table(file_path, usecols=None, nrows=None):
    ext = os.path.splitext(str(file_path))[1].lower()
    if ext in ('.xlsx', '.xls'):
        df = pd.read_excel(file_path, usecols=usecols, nrows=nrows)
    elif ext == '.tsv':
        df = pd.read_csv(file_path, sep='\t', usecols=usecols, nrows=nrows)
    elif ext == '.txt':
        try:
            df = pd.read_csv(file_path, sep=None, engine='python', usecols=usecols, nrows=nrows)
        except Exception:
            df = pd.read_csv(file_path, sep='\t', usecols=usecols, nrows=nrows)
    else:
        df = pd.read_csv(file_path, usecols=usecols, nrows=nrows)
    df.columns = [str(col) for col in df.columns]
    return df


def read_omics_result_table(file_path):
    """Load only differential-result columns when a table is very wide.

    Upstream result files can retain hundreds of sample columns next to the
    differential statistics. Multi-dataset integration needs identifiers and
    statistics, not those sample values. If the header cannot be classified
    confidently, retain the historical full-table fallback.
    """
    header = read_omics_table(file_path, nrows=0)
    result_aliases = (
        FEATURE_ALIASES + GENE_ALIASES + PROTEIN_ALIASES + METABOLITE_ALIASES +
        LOG2FC_ALIASES + PVALUE_ALIASES + PADJ_ALIASES + STAT_ALIASES +
        RANK_ALIASES + STATUS_ALIASES + OMICS_ALIASES + COMPARISON_ALIASES +
        VIP_ALIASES + PATHWAY_ALIASES
    )
    wanted = {_norm_col_name(alias) for alias in result_aliases}
    selected = [col for col in header.columns if _norm_col_name(col) in wanted]
    selected_frame = header.loc[:, selected]
    feature_col = _find_column(selected_frame, FEATURE_ALIASES) if selected else None
    evidence_col = (
        _find_column(selected_frame, LOG2FC_ALIASES) or
        _find_column(selected_frame, PVALUE_ALIASES) or
        _find_column(selected_frame, PADJ_ALIASES) or
        _find_column(selected_frame, STATUS_ALIASES)
    )
    if feature_col and evidence_col:
        return read_omics_table(file_path, usecols=selected)
    return read_omics_table(file_path)


def _numeric_series(df, col):
    if not col or col not in df.columns:
        return pd.Series([np.nan] * len(df), index=df.index, dtype='float64')
    return pd.to_numeric(df[col], errors='coerce')


def _text_series(df, col, default=''):
    if not col or col not in df.columns:
        return pd.Series([default] * len(df), index=df.index, dtype='object')
    return df[col].fillna(default).astype(str)


def _row_text_value(row, col):
    if not col:
        return ''
    return _first_text(row.get(col), split_multi=False)


def _collect_row_text_values(row, columns, sep=';'):
    values = []
    for col in columns or []:
        text = _row_text_value(row, col)
        if text and text.lower() not in ('nan', 'none', 'null'):
            values.append(f'{col}={text}')
    return sep.join(values)


def _candidate_rule_text(is_significant, passes_fc, status_candidate, vip_value=np.nan,
                         vip_candidate=False, omics_type='', pvalue_threshold=0.05,
                         log2fc_threshold=1.0, significance_label='p_or_fdr',
                         significance_operator='<='):
    rules = []
    if is_significant:
        rules.append(f'{significance_label}{significance_operator}{pvalue_threshold:g}')
    if passes_fc:
        rules.append(f'abs_log2fc>={log2fc_threshold:g}')
    if str(omics_type or '').lower() == 'metabolome' and not pd.isna(vip_value):
        rules.append('VIP>=1' if vip_candidate else 'VIP<1')
    if status_candidate:
        rules.append('input_status_candidate')
    return ';'.join(rules)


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


def _status_implies_candidate(status_value, has_pvalue):
    status_lower = str(status_value or '').strip().lower()
    if status_lower in NON_CANDIDATE_STATUS_TERMS:
        return False
    if status_lower in EXPLICIT_CANDIDATE_STATUS_TERMS:
        return True
    if status_lower in DIRECTION_ONLY_STATUS_TERMS:
        return not bool(has_pvalue)
    if any(token in status_lower for token in ('significant', 'differential', 'regulated')):
        return True
    return not bool(has_pvalue)


def _safe_neg_log10(value):
    try:
        value = float(value)
    except Exception:
        return 0.0
    if not math.isfinite(value) or value <= 0:
        return 0.0
    return float(min(50.0, -math.log10(max(value, 1e-300))))


def _normalize_significance_col(value):
    token = str(value or 'auto').strip().casefold().replace('-', '_').replace(' ', '_')
    if token in ('', 'auto', 'best', 'adjusted_preferred', 'padj_preferred'):
        return 'auto'
    if token in ('p', 'pvalue', 'p_value', 'raw_p', 'raw_pvalue'):
        return 'pvalue'
    if token in ('padj', 'adj_p', 'adjusted_p', 'adjusted_pvalue', 'fdr', 'qvalue'):
        return 'padj'
    raise ValueError("significance_col must be 'auto', 'pvalue', or 'padj'.")


def _normalize_significance_operator(value):
    token = str(value or '<=').strip().casefold()
    aliases = {
        '<': '<', 'lt': '<', 'less_than': '<', '小于': '<', '低于': '<',
        '<=': '<=', '≤': '<=', 'le': '<=', 'less_than_or_equal': '<=',
        '不超过': '<=',
    }
    if token in aliases:
        return aliases[token]
    raise ValueError("significance_operator must be '<' or '<='.")


def standardize_omics_result_table(file_path, df=None, omics_type=None,
                                   pvalue_threshold=0.05, log2fc_threshold=1.0,
                                   significance_col='auto', significance_operator='<='):
    if df is None:
        df = read_omics_result_table(file_path)
    source_name = os.path.splitext(os.path.basename(str(file_path)))[0]
    omics_col = _find_column(df, OMICS_ALIASES)
    detected_omics = omics_type
    if not detected_omics and omics_col:
        values = [v for v in _text_series(df, omics_col).tolist() if v and v.lower() not in ('nan', 'none')]
        if values:
            detected_omics = values[0]
    if not detected_omics:
        # Stable measured IDs outrank a generic gene_name alias or parent directory.
        id_column = next((c for c in ('protein_id', 'metabolite_id', 'gene_id', 'gene_name', 'Index') if c in df.columns), None)
        identifiers = df[id_column].dropna().astype(str).head(100) if id_column else pd.Series(dtype=str)
        if len(identifiers):
            if identifiers.str.match(r'^ENS[A-Z]*G\d+').mean() > 0.8:
                detected_omics = 'transcriptome'
            elif identifiers.str.match(r'^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9](?:[A-Z0-9]{4})?)(?:-\d+)?$').mean() > 0.8:
                detected_omics = 'proteome'
            elif identifiers.str.match(r'^(?:(?:ME|MAD)[A-Z]{0,4}\d{3,}|HMDB\d+|C\d{5})').mean() > 0.8:
                detected_omics = 'metabolome'
    detected_omics = canonical_omics_type(detected_omics, file_path=file_path, columns=df.columns)

    feature_col, feature_name_col = _select_feature_columns(df, detected_omics)
    log2fc_col = _find_column(df, LOG2FC_ALIASES)
    pvalue_col = _find_column(df, PVALUE_ALIASES)
    padj_col = _find_column(df, PADJ_ALIASES)
    significance_mode = _normalize_significance_col(significance_col)
    significance_operator = _normalize_significance_operator(significance_operator)
    if significance_mode == 'pvalue' and not pvalue_col:
        raise ValueError(
            f'Explicit pvalue significance was requested but no raw p-value column was found in {file_path}.'
        )
    if significance_mode == 'padj' and not padj_col:
        raise ValueError(
            f'Explicit padj/FDR significance was requested but no adjusted p-value column was found in {file_path}.'
        )
    selected_significance_col = (
        pvalue_col if significance_mode == 'pvalue'
        else padj_col if significance_mode == 'padj'
        else (padj_col or pvalue_col or '')
    )
    stat_col = _find_column(df, STAT_ALIASES)
    rank_col = _find_column(df, RANK_ALIASES)
    status_col = _find_column(df, STATUS_ALIASES)
    comparison_col = _find_column(df, COMPARISON_ALIASES)
    vip_col = _find_column(df, VIP_ALIASES)
    pathway_cols = []
    for col in df.columns:
        norm = _norm_col_name(col)
        if any(_norm_col_name(alias) == norm for alias in PATHWAY_ALIASES):
            pathway_cols.append(col)

    log2fc = _numeric_series(df, log2fc_col)
    pvalue = _numeric_series(df, pvalue_col)
    padj = _numeric_series(df, padj_col)
    stat = _numeric_series(df, stat_col)
    rank_score = _numeric_series(df, rank_col)
    vip = _numeric_series(df, vip_col)
    feature_id = _text_series(df, feature_col)
    if feature_name_col:
        feature_name = _text_series(df, feature_name_col)
    else:
        feature_name = feature_id.copy()
    status = _text_series(df, status_col)
    comparison = _text_series(df, comparison_col)

    rows = []
    for idx in df.index:
        split_feature_text = detected_omics != 'metabolome'
        fid = _first_text(feature_id.loc[idx], split_multi=split_feature_text)
        fname = _first_text(feature_name.loc[idx], split_multi=split_feature_text) or fid
        feature_key = normalize_feature_key(fname or fid, detected_omics)
        if not feature_key:
            continue
        fc = log2fc.loc[idx]
        pv = pvalue.loc[idx]
        adj = padj.loc[idx]
        stat_value = stat.loc[idx]
        rank_value = rank_score.loc[idx]
        status_value = status.loc[idx]
        if significance_mode == 'pvalue':
            best_p = pv
        elif significance_mode == 'padj':
            best_p = adj
        else:
            best_p = adj if not pd.isna(adj) else pv
        has_p = not pd.isna(best_p)
        has_fc = not pd.isna(fc)
        is_significant = bool(
            has_p and (
                float(best_p) < float(pvalue_threshold)
                if significance_operator == '<'
                else float(best_p) <= float(pvalue_threshold)
            )
        )
        passes_fc = bool((not has_fc) or abs(float(fc)) >= float(log2fc_threshold))
        vip_value = vip.loc[idx]
        has_vip = not pd.isna(vip_value)
        vip_candidate = bool(has_vip and float(vip_value) >= 1.0)
        direction = _direction_from_values(fc, status_value)
        status_candidate = _status_implies_candidate(status_value, has_p)
        stat_candidate = bool(is_significant and passes_fc)
        if detected_omics == 'metabolome' and has_vip:
            is_candidate = bool((stat_candidate and vip_candidate) or status_candidate)
        else:
            is_candidate = bool(stat_candidate or status_candidate)
        candidate_rule = _candidate_rule_text(
            is_significant,
            passes_fc,
            status_candidate,
            vip_value=vip_value,
            vip_candidate=vip_candidate,
            omics_type=detected_omics,
            pvalue_threshold=pvalue_threshold,
            log2fc_threshold=log2fc_threshold,
            significance_label=(selected_significance_col or significance_mode),
            significance_operator=significance_operator,
        )
        evidence_score = (
            (25.0 if is_candidate else 0.0) +
            (15.0 if is_significant else 0.0) +
            _safe_neg_log10(best_p) +
            (min(abs(float(fc)), 10.0) if has_fc else 0.0) +
            (min(float(vip_value), 5.0) if has_vip else 0.0)
        )
        rows.append({
            'source_file': str(file_path),
            'source_table': source_name,
            'source_row_index': int(idx) if isinstance(idx, (int, np.integer)) else str(idx),
            'omics_type': detected_omics,
            'comparison': comparison.loc[idx],
            'feature_id': fid,
            'feature_name': fname,
            'feature_key': feature_key,
            'log2fc': fc,
            'pvalue': pv,
            'padj': adj,
            'significance_col': selected_significance_col,
            'significance_operator': significance_operator,
            'significance_value': best_p,
            'stat': stat_value,
            'rank_score': rank_value,
            'vip': vip_value,
            'change_status': status_value,
            'direction': direction,
            'is_significant': is_significant,
            'stat_candidate': stat_candidate,
            'vip_candidate': vip_candidate,
            'is_candidate': is_candidate,
            'candidate_rule': candidate_rule,
            'evidence_score': evidence_score,
            'pathway_annotations': _collect_row_text_values(df.loc[idx], pathway_cols, sep=' || '),
            'detected_feature_col': feature_col,
            'detected_log2fc_col': log2fc_col or '',
            'detected_pvalue_col': pvalue_col or '',
            'detected_padj_col': padj_col or '',
            'detected_vip_col': vip_col or '',
            'detected_pathway_cols': ';'.join(pathway_cols),
        })
    return pd.DataFrame(rows)


def _join_unique(values, sep=';', split_multi=True):
    seen = []
    for value in values:
        text = _first_text(value, split_multi=split_multi)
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


_INTERSECTION_MODE_ALIASES = {
    'strict': 'all',
    'strict_all': 'all',
    'all_groups': 'all',
    'all_datasets': 'all',
    'at_least': 'at_least_k',
    'atleast': 'at_least_k',
    'atleastk': 'at_least_k',
    'any': 'union',
}
_INTERSECTION_MODES = frozenset({'ranked', 'all', 'at_least_k', 'union'})
_INTERSECTION_BASES = frozenset({'candidate', 'significant', 'observed'})


def _normalize_intersection_mode(value):
    mode = str(value or 'ranked').strip().lower().replace('-', '_').replace(' ', '_')
    mode = _INTERSECTION_MODE_ALIASES.get(mode, mode)
    if mode not in _INTERSECTION_MODES:
        raise ValueError(
            'intersection_mode must be ranked, all, at_least_k, or union.'
        )
    return mode


def _normalize_intersection_basis(value):
    basis = str(value or 'candidate').strip().lower().replace('-', '_').replace(' ', '_')
    aliases = {
        'candidates': 'candidate',
        'significance': 'significant',
        'significant_only': 'significant',
        'tested': 'observed',
        'present': 'observed',
    }
    basis = aliases.get(basis, basis)
    if basis not in _INTERSECTION_BASES:
        raise ValueError(
            'intersection_basis must be candidate, significant, or observed.'
        )
    return basis


def _mapping_value_for_file(mapping, file_path):
    mapping = mapping or {}
    path_text = str(file_path or '')
    return (
        mapping.get(path_text)
        or mapping.get(os.path.basename(path_text))
        or ''
    )


def assign_multiomics_dataset_axes(standardized_df, dataset_label_by_file=None):
    """Add stable dataset IDs/labels without collapsing same-omics result files."""
    if standardized_df is None or standardized_df.empty:
        result = pd.DataFrame() if standardized_df is None else standardized_df.copy()
        if 'dataset_id' not in result:
            result['dataset_id'] = pd.Series(dtype='object')
        if 'dataset_label' not in result:
            result['dataset_label'] = pd.Series(dtype='object')
        return result

    result = standardized_df.copy()
    dataset_label_by_file = dataset_label_by_file or {}
    raw_axes = []
    for idx, row in result.iterrows():
        source_file = str(row.get('source_file') or '')
        comparison = str(row.get('comparison') or '').strip()
        if comparison.lower() in ('nan', 'none', 'null'):
            comparison = ''
        base_label = str(
            _mapping_value_for_file(dataset_label_by_file, source_file)
            or row.get('dataset_label')
            or os.path.splitext(os.path.basename(source_file))[0]
            or row.get('source_table')
            or 'dataset'
        ).strip()
        display_label = base_label
        if comparison and comparison.casefold() not in base_label.casefold():
            display_label = f'{base_label} | {comparison}'
        dataset_id = f'{source_file}::{comparison}'
        raw_axes.append((idx, dataset_id, display_label))

    label_by_id = {}
    used_labels = set()
    for _, dataset_id, proposed in raw_axes:
        if dataset_id in label_by_id:
            continue
        label = proposed or 'dataset'
        candidate = label
        suffix = 2
        while candidate.casefold() in used_labels:
            candidate = f'{label} ({suffix})'
            suffix += 1
        label_by_id[dataset_id] = candidate
        used_labels.add(candidate.casefold())

    result['dataset_id'] = [dataset_id for _, dataset_id, _ in raw_axes]
    result['dataset_label'] = [label_by_id[dataset_id] for _, dataset_id, _ in raw_axes]
    return result


def _as_bool_series(values, index):
    if values is None:
        return pd.Series(False, index=index, dtype=bool)
    series = pd.Series(values, index=index) if not isinstance(values, pd.Series) else values.reindex(index)
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False).astype(bool)
    return series.fillna('').map(
        lambda value: str(value).strip().lower() in (
            '1', 'true', 'yes', 'y', 'candidate', 'significant', 'up', 'down'
        )
    ).astype(bool)


def _resolve_intersection_dataset_labels(records, required_datasets=None):
    available = records['dataset_label'].dropna().astype(str).drop_duplicates().tolist()
    if not required_datasets:
        return available
    if isinstance(required_datasets, str):
        required_datasets = [
            item.strip() for item in re.split(r'[;,|]', required_datasets) if item.strip()
        ]
    resolved = []
    unresolved = []
    for requested in required_datasets:
        token = str(requested).strip()
        token_key = token.casefold()
        matches = []
        for _, row in records[['dataset_label', 'dataset_id', 'source_file']].drop_duplicates().iterrows():
            source_file = str(row.get('source_file') or '')
            aliases = {
                str(row.get('dataset_label') or '').casefold(),
                str(row.get('dataset_id') or '').casefold(),
                source_file.casefold(),
                os.path.basename(source_file).casefold(),
                os.path.splitext(os.path.basename(source_file))[0].casefold(),
            }
            if token_key in aliases:
                matches.append(str(row.get('dataset_label') or ''))
        matches = list(dict.fromkeys(value for value in matches if value))
        if not matches:
            unresolved.append(token)
        else:
            resolved.extend(matches)
    if unresolved:
        raise ValueError(
            'intersection_required_datasets did not match: '
            + ', '.join(unresolved)
            + '. Available datasets: '
            + ', '.join(available)
        )
    return list(dict.fromkeys(resolved))


def _intersection_membership_mask(records, basis):
    basis = _normalize_intersection_basis(basis)
    if basis == 'candidate':
        return _as_bool_series(records.get('is_candidate'), records.index)
    if basis == 'significant':
        return _as_bool_series(records.get('is_significant'), records.index)
    return pd.Series(True, index=records.index, dtype=bool)


def _build_dataset_intersection_tables(records, *, entity_key_col, entity_label_col,
                                       effect_col, value_suffix,
                                       intersection_mode='all',
                                       intersection_basis='candidate',
                                       min_support_count=None,
                                       required_datasets=None,
                                       dataset_universe=None,
                                       entity_kind='feature',
                                       direction_source='log2fc'):
    """Build an exact dataset-intersection matrix plus selection/member audits."""
    mode = _normalize_intersection_mode(intersection_mode)
    basis = _normalize_intersection_basis(intersection_basis)
    metadata_names = (
        ['feature_key', 'representative_feature']
        if entity_kind == 'feature'
        else ['mechanism_id', 'mechanism_name']
    )
    empty_selection_columns = [
        *metadata_names, 'dataset_support_count', 'required_dataset_count',
        'intersection_threshold', 'dataset_support', 'membership_signature',
        'intersection_mode', 'intersection_basis', 'direction_consistency',
        'max_abs_effect', 'mean_abs_effect', 'selected', 'direction_source',
    ]
    if records is None or records.empty:
        return (
            pd.DataFrame(columns=empty_selection_columns[:-3]),
            pd.DataFrame(columns=empty_selection_columns),
            pd.DataFrame(columns=[*metadata_names, 'dataset_label', 'is_member']),
        )

    working = records.copy()
    required = {
        entity_key_col, entity_label_col, 'dataset_id', 'dataset_label', effect_col,
    }
    missing = sorted(required.difference(working.columns))
    if missing:
        raise ValueError(
            'Intersection direction matrix is missing required column(s): '
            + ', '.join(missing)
        )
    working[entity_key_col] = working[entity_key_col].fillna('').astype(str).str.strip()
    working[entity_label_col] = working[entity_label_col].fillna('').astype(str).str.strip()
    working['dataset_label'] = working['dataset_label'].fillna('').astype(str).str.strip()
    working = working[
        working[entity_key_col].astype(bool) & working['dataset_label'].astype(bool)
    ].copy()
    if working.empty:
        return (
            pd.DataFrame(columns=empty_selection_columns[:-3]),
            pd.DataFrame(columns=empty_selection_columns),
            pd.DataFrame(columns=[*metadata_names, 'dataset_label', 'is_member']),
        )

    if dataset_universe:
        dataset_labels = [
            str(label).strip() for label in dataset_universe if str(label).strip()
        ]
        dataset_labels = list(dict.fromkeys(dataset_labels))
        if required_datasets:
            requested = (
                [item.strip() for item in re.split(r'[;,|]', required_datasets) if item.strip()]
                if isinstance(required_datasets, str) else
                [str(item).strip() for item in required_datasets if str(item).strip()]
            )
            lookup = {label.casefold(): label for label in dataset_labels}
            resolved_requested = []
            missing_requested = []
            for item in requested:
                if item.casefold() in lookup:
                    resolved_requested.append(lookup[item.casefold()])
                    continue
                try:
                    matches = _resolve_intersection_dataset_labels(working, [item])
                except ValueError:
                    matches = []
                matches = [match for match in matches if match.casefold() in lookup]
                if matches:
                    resolved_requested.extend(matches)
                else:
                    missing_requested.append(item)
            if missing_requested:
                raise ValueError(
                    'intersection_required_datasets did not match: '
                    + ', '.join(missing_requested)
                    + '. Available datasets: '
                    + ', '.join(dataset_labels)
                )
            dataset_labels = list(dict.fromkeys(resolved_requested))
    else:
        dataset_labels = _resolve_intersection_dataset_labels(
            working, required_datasets=required_datasets
        )
    if len(dataset_labels) < 2:
        if mode == 'ranked' and dataset_labels:
            pass
        else:
            return (
                pd.DataFrame(columns=empty_selection_columns[:-3]),
                pd.DataFrame(columns=empty_selection_columns),
                pd.DataFrame(columns=[*metadata_names, 'dataset_label', 'is_member']),
            )
    working = working[working['dataset_label'].isin(dataset_labels)].copy()
    working[effect_col] = pd.to_numeric(working[effect_col], errors='coerce')
    working['pvalue'] = pd.to_numeric(working.get('pvalue', np.nan), errors='coerce')
    working['padj'] = pd.to_numeric(working.get('padj', np.nan), errors='coerce')
    working['is_candidate'] = _as_bool_series(working.get('is_candidate'), working.index)
    working['is_significant'] = _as_bool_series(working.get('is_significant'), working.index)
    if 'intersection_member' in working.columns:
        working['is_member'] = _as_bool_series(
            working.get('intersection_member'), working.index
        )
    else:
        working['is_member'] = _intersection_membership_mask(working, basis)
    working['_membership_rank'] = working['is_member'].astype(int)
    evidence_values = working.get(
        'evidence_score', pd.Series(0.0, index=working.index, dtype=float)
    )
    working['_evidence_rank'] = pd.to_numeric(
        evidence_values, errors='coerce'
    ).fillna(0.0)
    working['_significance_rank'] = pd.to_numeric(
        working.get('significance_value', np.nan), errors='coerce'
    )
    working['_abs_effect'] = working[effect_col].abs()
    working = working.sort_values(
        [entity_key_col, 'dataset_label', '_membership_rank', 'is_significant',
         'is_candidate', '_significance_rank', '_evidence_rank', '_abs_effect'],
        ascending=[True, True, False, False, False, True, False, False],
        na_position='last',
    ).drop_duplicates([entity_key_col, 'dataset_label'], keep='first')

    support_rows = []
    for entity_key, sub in working.groupby(entity_key_col, sort=False, dropna=False):
        member_sub = sub[sub['is_member']]
        support_labels = [
            label for label in dataset_labels
            if label in set(member_sub['dataset_label'].astype(str))
        ]
        effects = pd.to_numeric(member_sub[effect_col], errors='coerce').dropna()
        directions = ['up' if value > 0 else 'down' for value in effects if value != 0]
        labels = sub[entity_label_col].dropna().astype(str)
        labels = labels[labels.str.strip().astype(bool)]
        support_rows.append({
            entity_key_col: entity_key,
            entity_label_col: labels.iloc[0] if not labels.empty else entity_key,
            'dataset_support_count': len(support_labels),
            'required_dataset_count': len(dataset_labels),
            'dataset_support': ';'.join(support_labels),
            'membership_signature': ';'.join(support_labels),
            'direction_consistency': _direction_consistency(directions),
            'max_abs_effect': effects.abs().max() if not effects.empty else np.nan,
            'mean_abs_effect': effects.abs().mean() if not effects.empty else np.nan,
        })
    selection = pd.DataFrame(support_rows)
    threshold = 0
    if mode == 'all':
        threshold = len(dataset_labels)
        selected_mask = selection['dataset_support_count'].eq(threshold)
    elif mode == 'at_least_k':
        threshold = int(min_support_count or 2)
        if threshold < 2 or threshold > len(dataset_labels):
            raise ValueError(
                f'intersection_min_datasets must be between 2 and {len(dataset_labels)}.'
            )
        selected_mask = selection['dataset_support_count'].ge(threshold)
    elif mode == 'union':
        threshold = 1
        selected_mask = selection['dataset_support_count'].ge(1)
    else:
        selected_mask = pd.Series(True, index=selection.index)
    selection['intersection_threshold'] = threshold
    selection['intersection_mode'] = mode
    selection['intersection_basis'] = basis
    selection['selected'] = selected_mask.astype(bool)
    selection['direction_source'] = direction_source
    selection = selection.sort_values(
        ['selected', 'dataset_support_count', 'max_abs_effect', entity_label_col],
        ascending=[False, False, False, True],
        na_position='last',
    ).reset_index(drop=True)

    selected = selection[selection['selected']].copy()
    base_metadata = selected.rename(columns={
        entity_key_col: metadata_names[0],
        entity_label_col: metadata_names[1],
    })[[
        *metadata_names, 'dataset_support_count', 'required_dataset_count',
        'intersection_threshold', 'dataset_support', 'membership_signature',
        'intersection_mode', 'intersection_basis', 'direction_consistency',
        'max_abs_effect', 'mean_abs_effect', 'direction_source',
    ]]
    matrix = base_metadata.copy()
    indexed = working.set_index([entity_key_col, 'dataset_label'])
    selected_keys = selected[entity_key_col].astype(str).tolist()
    for dataset_label in dataset_labels:
        values = []
        for entity_key in selected_keys:
            try:
                record = indexed.loc[(entity_key, dataset_label)]
                if isinstance(record, pd.DataFrame):
                    record = record.iloc[0]
            except KeyError:
                record = None
            values.append(record)
        matrix[f'{dataset_label}{value_suffix}'] = [
            record.get(effect_col, np.nan) if record is not None else np.nan
            for record in values
        ]
        matrix[f'{dataset_label}_pvalue'] = [
            record.get('pvalue', np.nan) if record is not None else np.nan
            for record in values
        ]
        matrix[f'{dataset_label}_padj'] = [
            record.get('padj', np.nan) if record is not None else np.nan
            for record in values
        ]
        matrix[f'{dataset_label}_direction'] = [
            record.get('direction', '') if record is not None else ''
            for record in values
        ]
        matrix[f'{dataset_label}_candidate'] = [
            bool(record.get('is_candidate')) if record is not None else False
            for record in values
        ]
        matrix[f'{dataset_label}_significant'] = [
            bool(record.get('is_significant')) if record is not None else False
            for record in values
        ]
        matrix[f'{dataset_label}_member'] = [
            bool(record.get('is_member')) if record is not None else False
            for record in values
        ]

    if selected_keys:
        member_index = pd.MultiIndex.from_product(
            [selected_keys, dataset_labels], names=[entity_key_col, 'dataset_label']
        ).to_frame(index=False)
        member_columns = [
            entity_key_col, entity_label_col, 'dataset_label', 'dataset_id',
            'source_file', 'omics_type', effect_col, 'pvalue', 'padj',
            'direction', 'is_candidate', 'is_significant', 'is_member',
        ]
        available_member_columns = [col for col in member_columns if col in working.columns]
        members = member_index.merge(
            working[available_member_columns],
            on=[entity_key_col, 'dataset_label'],
            how='left',
        )
        members = members.merge(
            selected[[entity_key_col, entity_label_col, 'dataset_support_count']],
            on=entity_key_col,
            how='left',
            suffixes=('', '_selected'),
        )
        if f'{entity_label_col}_selected' in members:
            members[entity_label_col] = members[entity_label_col].fillna(
                members[f'{entity_label_col}_selected']
            )
            members = members.drop(columns=[f'{entity_label_col}_selected'])
        members['is_member'] = _as_bool_series(members.get('is_member'), members.index)
        members['retained_in_intersection'] = True
    else:
        members = pd.DataFrame(columns=[
            entity_key_col, entity_label_col, 'dataset_label', effect_col,
            'is_member', 'retained_in_intersection',
        ])
    return matrix, selection, members


def build_multiomics_feature_intersection_tables(standardized_df, *,
                                                  intersection_mode='all',
                                                  intersection_basis='candidate',
                                                  min_support_count=None,
                                                  required_datasets=None,
                                                  dataset_universe=None):
    """Create a feature-by-dataset signed-effect matrix for exact intersections."""
    if standardized_df is None or standardized_df.empty:
        return _build_dataset_intersection_tables(
            pd.DataFrame(), entity_key_col='feature_key',
            entity_label_col='feature_name', effect_col='log2fc',
            value_suffix='_log2fc', intersection_mode=intersection_mode,
            intersection_basis=intersection_basis,
            min_support_count=min_support_count,
            required_datasets=required_datasets,
            dataset_universe=dataset_universe,
            entity_kind='feature', direction_source='log2fc',
        )
    records = standardized_df.copy()
    if 'dataset_label' not in records or 'dataset_id' not in records:
        records = assign_multiomics_dataset_axes(records)
    return _build_dataset_intersection_tables(
        records,
        entity_key_col='feature_key',
        entity_label_col='feature_name',
        effect_col='log2fc',
        value_suffix='_log2fc',
        intersection_mode=intersection_mode,
        intersection_basis=intersection_basis,
        min_support_count=min_support_count,
        required_datasets=required_datasets,
        dataset_universe=dataset_universe,
        entity_kind='feature',
        direction_source='log2fc',
    )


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
        vip_values = pd.to_numeric(sub.get('vip', pd.Series(dtype=float)), errors='coerce')
        vip_candidate_sub = sub[sub.get('vip_candidate', pd.Series(False, index=sub.index)).fillna(False)] if 'vip_candidate' in sub else pd.DataFrame()
        vip_candidate_omics = sorted(vip_candidate_sub['omics_type'].dropna().astype(str).unique().tolist(), key=_omics_layer_sort_key) if not vip_candidate_sub.empty else []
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
            'representative_feature': _join_unique(
                sub['feature_name'].head(5),
                sep=';',
                split_multi=('metabolome' not in observed_omics),
            ),
            'feature_ids': _join_unique(
                sub['feature_id'].head(10),
                sep=';',
                split_multi=('metabolome' not in observed_omics),
            ),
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
            'max_vip': vip_values.max(skipna=True) if not vip_values.empty else np.nan,
            'vip_candidate_omics': ';'.join(vip_candidate_omics),
            'combined_rank_score': combined_score,
            'priority_class': priority,
            'recommended_followup_plot': recommended,
            'source_tables': _join_unique(sub['source_table'], sep=';'),
            'source_files': _join_unique(sub['source_file'], sep=';'),
            'candidate_rules': _join_unique(sub.get('candidate_rule', pd.Series(dtype=str)), sep=';', split_multi=False),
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
            'dataset_labels': _join_unique(
                df.get('dataset_label', pd.Series(dtype=str)), sep=';'
            ) if not df.empty else '',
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
    metabolite_target_counts = {}
    if {'omics_type', 'mapped_feature_key', 'feature_key'}.issubset(standardized_df.columns):
        metabolite_rows = standardized_df[
            standardized_df['omics_type'].fillna('').astype(str).str.lower() == 'metabolome'
        ].copy()
        metabolite_rows['mapped_feature_key'] = metabolite_rows['mapped_feature_key'].fillna('').astype(str)
        metabolite_rows['feature_key'] = metabolite_rows['feature_key'].fillna('').astype(str)
        metabolite_rows = metabolite_rows[metabolite_rows['mapped_feature_key'].str.strip().astype(bool)]
        metabolite_target_counts = (
            metabolite_rows.groupby('mapped_feature_key')['feature_key'].nunique().to_dict()
        )
    for _, row in standardized_df.iterrows():
        if str(row.get('omics_type')) == 'unknown_omics':
            issues.append({**row.to_dict(), 'issue': 'omics_type_not_detected'})
        if not row.get('detected_pvalue_col') and not row.get('detected_padj_col'):
            issues.append({**row.to_dict(), 'issue': 'no_pvalue_or_fdr_column_detected'})
        if not row.get('detected_log2fc_col'):
            issues.append({**row.to_dict(), 'issue': 'no_log2fc_column_detected'})
        if row.get('mapping_status') == 'not_mapped' and str(row.get('omics_type')) in ('proteome', 'metabolome'):
            issues.append({**row.to_dict(), 'issue': 'no_user_mapping_for_protein_or_metabolite_id'})
        if (
            str(row.get('omics_type') or '').lower() == 'metabolome'
            and metabolite_target_counts.get(str(row.get('mapped_feature_key') or ''), 0) > 1
        ):
            issues.append({
                **row.to_dict(),
                'issue': 'shared_metabolite_annotation_target_preserved_as_distinct_features',
            })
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
    if omics in GENE_LEVEL_OMICS:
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
        gene_layer_sub = sub[
            sub.get('omics_type', pd.Series(dtype=str)).astype(str).isin(GENE_LEVEL_OMICS)
        ] if not sub.empty else pd.DataFrame()
        mean_gene_fc = _mean_log2fc_for_feature(gene_layer_sub)
        if pd.isna(mean_gene_fc):
            mean_gene_fc = _mean_log2fc_for_feature(sub)
        if not pd.isna(mean_gene_fc) and not math.isfinite(float(mean_gene_fc)):
            mean_gene_fc = 20.0 if float(mean_gene_fc) > 0 else -20.0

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

        has_gene_layer = bool(GENE_LEVEL_OMICS & observed)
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
        ranked_df['rank_score'] = pd.to_numeric(ranked_df['rank_score'], errors='coerce')
        finite_scores = ranked_df.loc[np.isfinite(ranked_df['rank_score']), 'rank_score'].abs()
        finite_cap = max(1.0, float(finite_scores.max())) if not finite_scores.empty else 1.0
        ranked_df['rank_score'] = ranked_df['rank_score'].replace(
            {np.inf: finite_cap, -np.inf: -finite_cap}
        ).fillna(0.0)
        ranked_df['_abs_rank'] = ranked_df['rank_score'].abs()
        ranked_df = ranked_df.sort_values('_abs_rank', ascending=False).drop_duplicates('gene_symbol', keep='first')
        ranked_df = ranked_df.drop(columns=['_abs_rank']).sort_values('rank_score', ascending=False).reset_index(drop=True)
    return feature_df, ranked_df


def _safe_string(value):
    if value is None:
        return ''
    try:
        if pd.isna(value):
            return ''
    except Exception:
        pass
    return str(value).strip()


_BUILTIN_KEGG_ID_NAME_CACHE = None


def _pathway_name_key(value):
    text = unicodedata.normalize('NFKC', _safe_string(value)).lower()
    text = re.sub(r'^k-\s*', '', text)
    return re.sub(r'[^a-z0-9]+', ' ', text).strip()


def _load_builtin_kegg_id_names():
    global _BUILTIN_KEGG_ID_NAME_CACHE
    if _BUILTIN_KEGG_ID_NAME_CACHE is not None:
        return _BUILTIN_KEGG_ID_NAME_CACHE
    id_to_name = {}
    name_to_id = {}
    path = get_resource_path('function/KEGG.txt')
    if os.path.exists(path):
        try:
            with open(path, 'r', encoding='utf-8') as f:
                lines = [line.strip() for line in f if line.strip()]
        except UnicodeDecodeError:
            with open(path, 'r', encoding='utf-8-sig') as f:
                lines = [line.strip() for line in f if line.strip()]
        for idx in range(0, len(lines) - 1, 2):
            match = re.match(r'^(\d{5})\s+(.+)$', lines[idx])
            if not match:
                continue
            pathway_id = match.group(1)
            pathway_name = match.group(2).strip()
            id_to_name[pathway_id] = pathway_name
            name_to_id.setdefault(_pathway_name_key(pathway_name), pathway_id)
    _BUILTIN_KEGG_ID_NAME_CACHE = (id_to_name, name_to_id)
    return _BUILTIN_KEGG_ID_NAME_CACHE


def _canonical_mechanism_id(value):
    """Collapse only KEGG pathway prefixes; never reinterpret K-numbers as pathways."""
    text = _safe_string(value).lower()
    match = re.fullmatch(
        r'(?:kegg|pathway):(?:(?:ko|map|[a-z]{2,4}))?(\d{5})',
        text,
    )
    if match:
        return f'kegg:{match.group(1)}'
    return text


def _pathway_id_and_name(raw_text, source='annotation'):
    text = _safe_string(raw_text)
    if not text:
        return '', ''
    text = re.sub(r'\s+', ' ', text).strip()
    source_text = str(source or 'annotation').strip().lower()
    source_prefix = 'go' if 'go' in source_text else 'kegg' if 'kegg' in source_text else 'pathway'
    go_match = re.search(r'GO:\d+', text, flags=re.IGNORECASE)
    if go_match:
        go_id = go_match.group(0).split(':', 1)[1]
        name = re.sub(re.escape(go_match.group(0)), '', text, flags=re.IGNORECASE).strip(' -:;')
        return f'go:{go_id}', name or text

    # Upstream tables sometimes damaged "K03156-ko04010 MAPK..." into
    # "03156 K- MAPK...". The first number is a KO member, not a pathway.
    damaged_match = re.match(r'^(\d{5})\s+K-\s*(.+)$', text, flags=re.IGNORECASE)
    if damaged_match:
        damaged_name = damaged_match.group(2).strip(' -:;')
        id_to_name, name_to_id = _load_builtin_kegg_id_names()
        recovered_id = name_to_id.get(_pathway_name_key(damaged_name))
        if recovered_id:
            return f'kegg:{recovered_id}', id_to_name.get(recovered_id, damaged_name)
        clean_key = re.sub(r'[^a-z0-9]+', '_', damaged_name.lower()).strip('_')[:80]
        return f'pathway:{clean_key}', damaged_name

    explicit_ids = re.findall(
        r'(?<![A-Za-z0-9])(?:ko|map|[a-z]{2,4})(\d{5})(?!\d)',
        text,
        flags=re.IGNORECASE,
    )
    bare_ids = re.findall(r'(?<![A-Za-z0-9])(\d{5})(?!\d)', text)
    pathway_id = explicit_ids[0] if explicit_ids else bare_ids[0] if bare_ids else ''
    if pathway_id:
        name = re.sub(r'^\s*K\d{5}\s*[-:]\s*', '', text, flags=re.IGNORECASE)
        name = re.sub(
            r'(?<![A-Za-z0-9])(?:ko|map|[a-z]{2,4})?'
            + re.escape(pathway_id)
            + r'(?!\d)',
            '',
            name,
            flags=re.IGNORECASE,
        ).strip(' -:;')
        id_to_name, _ = _load_builtin_kegg_id_names()
        name = id_to_name.get(pathway_id) or name or text
        return f'kegg:{pathway_id}', name
    if re.search(r'(?<![A-Za-z0-9])K\d{5}(?!\d)', text, flags=re.IGNORECASE):
        return '', ''
    clean_key = re.sub(r'[^a-z0-9]+', '_', text.lower()).strip('_')[:80]
    return f'{source_prefix}:{clean_key}', text


def _split_pathway_annotation_blocks(annotation_text):
    text = _safe_string(annotation_text)
    if not text:
        return []
    blocks = []
    for block in re.split(r'\s*\|\|\s*', text):
        block = block.strip()
        if not block:
            continue
        if '=' in block:
            source, value = block.split('=', 1)
        else:
            source, value = 'annotation', block
        for part in re.split(r';\s*', value):
            part = part.strip()
            if part and part.lower() not in ('nan', 'none', 'null'):
                blocks.append((source, part))
    return blocks


def _annotation_pathways_for_row(row):
    pathways = []
    for source, entry in _split_pathway_annotation_blocks(row.get('pathway_annotations')):
        source_key = _norm_col_name(source)
        if source_key in ('go', 'gobp', 'gocc', 'gomf') or source_key.startswith('go'):
            continue
        mechanism_id, mechanism_name = _pathway_id_and_name(entry, source=source)
        if mechanism_id and mechanism_name:
            pathways.append({
                'mechanism_id': mechanism_id,
                'mechanism_name': mechanism_name,
                'mechanism_source': str(source or 'annotation'),
                'mapping_source': 'input_pathway_annotation',
                'mapped_compound_id': '',
            })
    return pathways


_BUILTIN_KEGG_GENE_PATHWAY_CACHE = {}


def _load_builtin_kegg_gene_pathways(species='Human'):
    global _BUILTIN_KEGG_GENE_PATHWAY_CACHE
    species_text = _safe_string(species).lower()
    is_rat = species_text in {'rat', 'rno', 'rattus norvegicus'} or 'rattus' in species_text
    cache_key = 'rat' if is_rat else 'human'
    if cache_reads_allowed('kegg_gene_pathways') and cache_key in _BUILTIN_KEGG_GENE_PATHWAY_CACHE:
        return _BUILTIN_KEGG_GENE_PATHWAY_CACHE[cache_key]
    mapping = defaultdict(list)
    if is_rat:
        path = get_resource_path('sql/rno00001.keg')
    else:
        path = get_resource_path('function/KEGG.txt')
    if not os.path.exists(path):
        if cache_writes_allowed('kegg_gene_pathways'):
            _BUILTIN_KEGG_GENE_PATHWAY_CACHE[cache_key] = {}
        return {}
    if is_rat:
        try:
            from .GetInfo import read_kegg_keg_file
            pathway_genes_map, _, _ = read_kegg_keg_file(path)
        except Exception:
            pathway_genes_map = {}
        for pathway_key, genes in pathway_genes_map.items():
            match = re.match(r'^(\d{5})\s+(.+)$', str(pathway_key).strip())
            if not match:
                continue
            pathway_id, pathway_name = match.group(1), match.group(2).strip()
            record = {
                'mechanism_id': f'kegg:{pathway_id}',
                'mechanism_name': pathway_name,
                'mechanism_source': 'builtin_rno00001.keg',
                'mapping_source': path,
                'mapped_compound_id': '',
            }
            for gene in genes or []:
                gene = _safe_string(gene).upper()
                if gene:
                    mapping[gene].append(record)
    else:
        try:
            with open(path, 'r', encoding='utf-8') as f:
                lines = [line.strip() for line in f if line.strip()]
        except UnicodeDecodeError:
            with open(path, 'r', encoding='utf-8-sig') as f:
                lines = [line.strip() for line in f if line.strip()]
        for idx in range(0, len(lines) - 1, 2):
            title = lines[idx]
            members = lines[idx + 1]
            match = re.match(r'^(\d{5})\s+(.+)$', title)
            if not match:
                continue
            pathway_id = match.group(1)
            pathway_name = match.group(2).strip()
            record = {
                'mechanism_id': f'kegg:{pathway_id}',
                'mechanism_name': pathway_name,
                'mechanism_source': 'builtin_KEGG.txt',
                'mapping_source': path,
                'mapped_compound_id': '',
            }
            for gene in re.split(r'\s+', members):
                gene = gene.strip().upper()
                if gene:
                    mapping[gene].append(record)
    fresh_mapping = dict(mapping)
    if cache_writes_allowed('kegg_gene_pathways'):
        _BUILTIN_KEGG_GENE_PATHWAY_CACHE[cache_key] = fresh_mapping
    return fresh_mapping


def _builtin_kegg_pathways_for_row(row, species='Human', fresh_mapping=None):
    omics = str(row.get('omics_type') or '').lower()
    if omics not in GENE_LEVEL_OMICS:
        return []
    candidates = [
        row.get('feature_name'),
        row.get('feature_id'),
        row.get('original_feature_name'),
        row.get('original_feature_key'),
    ]
    mapping = _load_builtin_kegg_gene_pathways(species) if fresh_mapping is None else fresh_mapping
    pathways = []
    seen = set()
    for value in candidates:
        gene = _first_text(value).upper()
        if not _gene_like_for_pathway(gene):
            continue
        for record in mapping.get(gene, []):
            key = record.get('mechanism_id')
            if key and key not in seen:
                pathways.append(record)
                seen.add(key)
    return pathways


def _common_mechanism_search_roots(standardized_df, output_dir=None):
    roots = []
    for path in [output_dir]:
        if path:
            roots.append(os.path.abspath(str(path)))
    if standardized_df is not None and not standardized_df.empty and 'source_file' in standardized_df:
        for file_path in standardized_df['source_file'].dropna().astype(str).unique().tolist():
            folder = os.path.abspath(os.path.dirname(file_path))
            current = folder
            for _ in range(3):
                if current and current not in roots:
                    roots.append(current)
                parent = os.path.dirname(current)
                if not parent or parent == current:
                    break
                current = parent
    deduped = []
    for root in roots:
        if root and os.path.exists(root) and root not in deduped:
            deduped.append(root)
    compact = []
    for root in sorted(deduped, key=len):
        normalized = os.path.normcase(os.path.abspath(root))
        if any(
            normalized.startswith(os.path.normcase(os.path.abspath(parent)) + os.sep)
            for parent in compact
        ):
            continue
        compact.append(root)
    return compact


def _candidate_metabolite_pathway_files(roots, max_files=200):
    files = []
    tokens = (
        'auto_metabolite_pathway', 'metabolite_pathway', 'amora_auto_metabolite', 'g2d_auto_metabolite',
        'pathway_mapping', 'msea', 'metabolome_annotations'
    )
    for root in roots:
        if not os.path.isdir(root):
            continue
        try:
            for dirpath, dirnames, filenames in os.walk(root):
                dirnames[:] = [
                    d for d in dirnames
                    if d.lower() not in ('.git', '__pycache__', 'node_modules', '.venv', 'venv')
                ]
                for name in filenames:
                    lower = name.lower()
                    if not lower.endswith(('.csv', '.tsv', '.txt', '.xlsx', '.xls')):
                        continue
                    if any(token in lower for token in tokens):
                        path = os.path.join(dirpath, name)
                        if path not in files:
                            files.append(path)
                            if len(files) >= max_files:
                                return files
        except Exception:
            continue
    return files


def _load_metabolite_pathway_lookup(roots):
    lookup = defaultdict(list)
    member_alias_keys = {_norm_col_name(alias) for alias in METABOLITE_PATHWAY_MEMBER_ALIASES}
    for file_path in _candidate_metabolite_pathway_files(roots):
        try:
            df = read_omics_table(file_path)
        except Exception:
            continue
        if df is None or df.empty:
            continue
        pathway_col = _find_column(df, ('pathway', 'pathway_name', 'term', 'name', 'kegg_map'))
        if not pathway_col:
            continue
        member_cols = [col for col in df.columns if _norm_col_name(col) in member_alias_keys]
        if not member_cols:
            member_cols = [df.columns[0]]
        source_db_col = _find_column(df, ('source_database', 'database', 'source'))
        for _, row in df.iterrows():
            pathway_text = _safe_string(row.get(pathway_col))
            if not pathway_text:
                continue
            source = _safe_string(row.get(source_db_col)) if source_db_col else 'metabolite_pathway_mapping'
            for source_name, pathway_entry in _split_pathway_annotation_blocks(f'{source}={pathway_text}'):
                mechanism_id, mechanism_name = _pathway_id_and_name(pathway_entry, source=source_name)
                if not mechanism_id:
                    continue
                mapped_compound_id = (
                    _safe_string(row.get('kegg_compound_id')) or
                    _safe_string(row.get('cpd_ID')) or
                    _safe_string(row.get('cpd_id')) or
                    _safe_string(row.get('compound_id'))
                )
                record = {
                    'mechanism_id': mechanism_id,
                    'mechanism_name': mechanism_name,
                    'mechanism_source': source_name or 'metabolite_pathway_mapping',
                    'mapping_source': file_path,
                    'mapped_compound_id': mapped_compound_id,
                }
                for col in member_cols:
                    member = _safe_string(row.get(col))
                    if not member:
                        continue
                    key = normalize_feature_key(member, 'metabolome')
                    if key:
                        lookup[key].append(record)
    deduped = {}
    for key, records in lookup.items():
        seen = set()
        clean = []
        for record in records:
            marker = (record.get('mechanism_id'), record.get('mapping_source'))
            if marker in seen:
                continue
            clean.append(record)
            seen.add(marker)
        deduped[key] = clean
    return deduped


_KEGG_REST_TEXT_CACHE = {}
_KEGG_REST_LAST_CALL_AT = 0.0


def _kegg_rest_text(endpoint, timeout=12):
    """Read a KEGG REST endpoint while respecting the public rate limit."""
    global _KEGG_REST_LAST_CALL_AT
    endpoint = str(endpoint or '').lstrip('/')
    if not endpoint:
        return ''
    if cache_reads_allowed('kegg_rest') and endpoint in _KEGG_REST_TEXT_CACHE:
        return _KEGG_REST_TEXT_CACHE[endpoint]
    elapsed = time.monotonic() - _KEGG_REST_LAST_CALL_AT
    if elapsed < 0.36:
        time.sleep(0.36 - elapsed)
    request = Request(
        f'https://rest.kegg.jp/{endpoint}',
        headers={'User-Agent': 'AMORA/1.0 (academic research)'},
    )
    with urlopen(request, timeout=timeout) as response:
        text = response.read().decode('utf-8', errors='replace')
    _KEGG_REST_LAST_CALL_AT = time.monotonic()
    if cache_writes_allowed('kegg_rest'):
        _KEGG_REST_TEXT_CACHE[endpoint] = text
    return text


def _normalize_metabolite_lookup_text(value):
    text = _safe_string(value)
    if not text:
        return ''
    text = unicodedata.normalize('NFKD', text)
    text = text.encode('ascii', errors='ignore').decode('ascii').lower()
    return re.sub(r'[^a-z0-9]+', '', text)


def _kegg_compound_ids_from_values(values):
    compound_ids = []
    for value in values or []:
        for match in re.findall(r'(?<![A-Z0-9])(C\d{5})(?!\d)', str(value or ''), flags=re.IGNORECASE):
            compound_id = match.upper()
            if compound_id not in compound_ids:
                compound_ids.append(compound_id)
    return compound_ids


def _kegg_find_compound_ids(metabolite_name, timeout=12):
    """Resolve a metabolite name only when KEGG returns an exact normalized synonym."""
    name = _safe_string(metabolite_name)
    normalized_name = _normalize_metabolite_lookup_text(name)
    if not normalized_name or len(normalized_name) < 3:
        return [], 'invalid_name', ''
    if re.fullmatch(r'(?:ME|MEDL|HMDB)\d+', name, flags=re.IGNORECASE):
        return [], 'identifier_not_name', ''
    try:
        text = _kegg_rest_text(f'find/compound/{quote(name, safe="")}', timeout=timeout)
    except Exception as exc:
        return [], 'query_failed', str(exc)
    exact_ids = []
    candidate_lines = []
    for line in text.splitlines():
        parts = line.split('\t', 1)
        if len(parts) != 2:
            continue
        compound_id = parts[0].replace('cpd:', '').strip().upper()
        if not re.fullmatch(r'C\d{5}', compound_id):
            continue
        synonyms = [part.strip() for part in parts[1].split(';') if part.strip()]
        candidate_lines.append(f'{compound_id}: {parts[1].strip()}')
        if any(_normalize_metabolite_lookup_text(alias) == normalized_name for alias in synonyms):
            exact_ids.append(compound_id)
    exact_ids = list(dict.fromkeys(exact_ids))
    details = ' | '.join(candidate_lines[:10])
    if len(exact_ids) == 1:
        return exact_ids, 'exact_name_match', details
    if len(exact_ids) > 1:
        return [], 'ambiguous_exact_name', details
    return [], 'no_exact_name_match', details


def _kegg_reference_pathway_names():
    try:
        text = _kegg_rest_text('list/pathway', timeout=15)
    except Exception:
        return {}
    names = {}
    for line in text.splitlines():
        parts = line.split('\t', 1)
        if len(parts) != 2:
            continue
        pathway_id = parts[0].replace('path:', '').strip().lower()
        pathway_name = parts[1].strip()
        if pathway_id and pathway_name:
            names[pathway_id] = pathway_name
    return names


def _kegg_pathway_records_for_compounds(compound_ids, timeout=15):
    compound_ids = list(dict.fromkeys(_kegg_compound_ids_from_values(compound_ids)))
    records = defaultdict(list)
    failures = []
    for start in range(0, len(compound_ids), 50):
        chunk = compound_ids[start:start + 50]
        endpoint = 'link/pathway/' + '+'.join(f'cpd:{compound_id}' for compound_id in chunk)
        try:
            text = _kegg_rest_text(endpoint, timeout=timeout)
        except Exception as exc:
            failures.append(str(exc))
            continue
        for line in text.splitlines():
            parts = line.split('\t')
            if len(parts) != 2:
                continue
            compound_id = parts[0].replace('cpd:', '').strip().upper()
            pathway_id = parts[1].replace('path:', '').strip().lower()
            if compound_id and pathway_id:
                records[compound_id].append(pathway_id)
    pathway_names = _kegg_reference_pathway_names() if records else {}
    result = defaultdict(list)
    for compound_id, pathway_ids in records.items():
        seen = set()
        for pathway_id in pathway_ids:
            number_match = re.search(r'(\d{5})', pathway_id)
            if not number_match:
                continue
            mechanism_id = f'kegg:{number_match.group(1)}'
            if mechanism_id in seen:
                continue
            pathway_name = pathway_names.get(pathway_id) or pathway_names.get(f'map{number_match.group(1)}') or pathway_id
            result[compound_id].append({
                'mechanism_id': mechanism_id,
                'mechanism_name': pathway_name,
                'mechanism_source': 'KEGG_REST',
                'mapping_source': 'https://rest.kegg.jp/link/pathway',
                'mapped_compound_id': compound_id,
            })
            seen.add(mechanism_id)
    return dict(result), failures


def _load_metabolite_identifier_lookup(roots):
    """Collect local name/source/HMDB/PubChem/KEGG aliases even without pathway columns."""
    lookup = defaultdict(list)
    for file_path in _candidate_metabolite_pathway_files(roots):
        try:
            df = read_omics_table(file_path)
        except Exception:
            continue
        if df is None or df.empty:
            continue
        source_col = _find_column(df, ('source_id', 'metabolite_id', 'feature_id', 'input_id'))
        name_col = _find_column(df, ('metabolite', 'metabolite_name', 'compound_name', 'compound'))
        hmdb_col = _find_column(df, ('HMDB', 'hmdb_id'))
        kegg_col = _find_column(df, ('cpd_ID', 'kegg_compound_id', 'kegg_compound', 'compound_id'))
        pubchem_col = _find_column(df, ('PubChem CID', 'pubchem_cid', 'pubchem'))
        alias_cols = [col for col in (source_col, name_col, hmdb_col, kegg_col, pubchem_col) if col]
        if not alias_cols:
            continue
        for _, row in df.iterrows():
            record = {
                'source_id': _safe_string(row.get(source_col)) if source_col else '',
                'metabolite_name': _safe_string(row.get(name_col)) if name_col else '',
                'hmdb_id': _safe_string(row.get(hmdb_col)) if hmdb_col else '',
                'kegg_compound_id': _safe_string(row.get(kegg_col)) if kegg_col else '',
                'pubchem_cid': _safe_string(row.get(pubchem_col)) if pubchem_col else '',
                'source_file': file_path,
            }
            aliases = [record[key] for key in ('source_id', 'metabolite_name', 'hmdb_id', 'kegg_compound_id', 'pubchem_cid')]
            aliases = [alias for alias in aliases if alias]
            if not aliases:
                continue
            for alias in aliases:
                key = normalize_feature_key(alias, 'metabolome')
                if key:
                    lookup[key].append(record)
    return dict(lookup)


def _metabolite_aliases_for_row(row):
    aliases = []
    for field in (
        'feature_key', 'feature_id', 'feature_name',
        'original_feature_key', 'original_feature_name',
        'mapped_feature_key', 'mapped_feature_name',
    ):
        value = _safe_string(row.get(field))
        if value and value not in aliases:
            aliases.append(value)
    return aliases


def _pathway_records_for_aliases(aliases, lookup):
    records = []
    seen = set()
    for alias in aliases:
        key = normalize_feature_key(alias, 'metabolome')
        for record in lookup.get(key, []):
            marker = (record.get('mechanism_id'), record.get('mapping_source'), record.get('mapped_compound_id'))
            if marker not in seen:
                records.append(record)
                seen.add(marker)
    return records


def _identifier_record_for_aliases(aliases, lookup):
    for alias in aliases:
        key = normalize_feature_key(alias, 'metabolome')
        matches = lookup.get(key, [])
        if matches:
            return matches[0]
    return {}


def resolve_metabolite_pathways(standardized_df, output_dir=None, allow_online=True,
                                max_online_name_queries=200):
    """Resolve significant/candidate metabolites to pathways without user-supplied mapping."""
    mapping_columns = [
        'comparison', 'feature_key', 'feature_id', 'feature_name', 'is_candidate',
        'is_significant', 'query_value', 'query_status', 'match_method',
        'kegg_compound_id', 'mechanism_id', 'pathway_name', 'source_database',
        'source_file',
    ]
    audit_columns = [
        'comparison', 'feature_key', 'feature_id', 'feature_name', 'is_candidate',
        'is_significant', 'query_values', 'query_status', 'match_method',
        'kegg_compound_ids', 'pathway_count', 'source_file', 'details',
    ]
    empty_mapping = pd.DataFrame(columns=mapping_columns)
    empty_audit = pd.DataFrame(columns=audit_columns)
    if standardized_df is None or standardized_df.empty or 'omics_type' not in standardized_df:
        return empty_mapping, empty_audit, {}
    metabolite_df = standardized_df[
        standardized_df['omics_type'].fillna('').astype(str).str.lower() == 'metabolome'
    ].copy()
    if metabolite_df.empty:
        return empty_mapping, empty_audit, {}
    focus_mask = (
        metabolite_df.get('is_candidate', pd.Series(False, index=metabolite_df.index)).fillna(False).astype(bool) |
        metabolite_df.get('is_significant', pd.Series(False, index=metabolite_df.index)).fillna(False).astype(bool)
    )
    focus_df = metabolite_df[focus_mask].copy()
    if focus_df.empty:
        return empty_mapping, empty_audit, _load_metabolite_pathway_lookup(
            _common_mechanism_search_roots(metabolite_df, output_dir=output_dir)
        )
    focus_df = focus_df.sort_values(
        ['is_candidate', 'is_significant'], ascending=[False, False]
    ).drop_duplicates('feature_key', keep='first')

    roots = _common_mechanism_search_roots(metabolite_df, output_dir=output_dir)
    local_pathway_lookup = _load_metabolite_pathway_lookup(roots)
    identifier_lookup = _load_metabolite_identifier_lookup(roots)
    combined_lookup = defaultdict(list)
    for key, records in local_pathway_lookup.items():
        combined_lookup[key].extend(records)

    mapping_rows = []
    audit_rows = []
    pending = []
    name_query_count = 0
    online_name_query_available = bool(allow_online)
    online_name_query_error = ''
    for _, row in focus_df.iterrows():
        aliases = _metabolite_aliases_for_row(row)
        local_records = _pathway_records_for_aliases(aliases, local_pathway_lookup)
        common = {
            'comparison': row.get('comparison', ''),
            'feature_key': row.get('feature_key', ''),
            'feature_id': row.get('feature_id', ''),
            'feature_name': row.get('feature_name', ''),
            'is_candidate': bool(row.get('is_candidate')),
            'is_significant': bool(row.get('is_significant')),
        }
        if local_records:
            for record in local_records:
                mapping_rows.append({
                    **common,
                    'query_value': ';'.join(aliases),
                    'query_status': 'mapped_local',
                    'match_method': 'local_identifier_or_name',
                    'kegg_compound_id': record.get('mapped_compound_id', ''),
                    'mechanism_id': record.get('mechanism_id', ''),
                    'pathway_name': record.get('mechanism_name', ''),
                    'source_database': record.get('mechanism_source', ''),
                    'source_file': record.get('mapping_source', ''),
                })
            audit_rows.append({
                **common,
                'query_values': ';'.join(aliases),
                'query_status': 'mapped_local',
                'match_method': 'local_identifier_or_name',
                'kegg_compound_ids': ';'.join(sorted({r.get('mapped_compound_id', '') for r in local_records if r.get('mapped_compound_id')})),
                'pathway_count': len({r.get('mechanism_id') for r in local_records if r.get('mechanism_id')}),
                'source_file': ';'.join(sorted({r.get('mapping_source', '') for r in local_records if r.get('mapping_source')})),
                'details': '',
            })
            continue

        identifier_record = _identifier_record_for_aliases(aliases, identifier_lookup)
        expanded_aliases = list(aliases)
        for field in ('source_id', 'metabolite_name', 'hmdb_id', 'kegg_compound_id', 'pubchem_cid'):
            value = _safe_string(identifier_record.get(field))
            if value and value not in expanded_aliases:
                expanded_aliases.append(value)
        compound_ids = _kegg_compound_ids_from_values(expanded_aliases)
        match_method = 'existing_kegg_compound_id' if compound_ids else ''
        query_status = 'compound_id_ready' if compound_ids else ''
        details = ''
        if not compound_ids and online_name_query_available and name_query_count < int(max_online_name_queries):
            query_names = []
            for value in (row.get('feature_name'), identifier_record.get('metabolite_name'), row.get('feature_id')):
                value = _safe_string(value)
                if value and value not in query_names:
                    query_names.append(value)
            for query_name in query_names:
                name_query_count += 1
                compound_ids, query_status, details = _kegg_find_compound_ids(query_name)
                if query_status == 'query_failed':
                    online_name_query_available = False
                    online_name_query_error = details
                if compound_ids or query_status in ('ambiguous_exact_name', 'query_failed'):
                    break
                if name_query_count >= int(max_online_name_queries):
                    break
            if compound_ids:
                match_method = 'kegg_exact_name_match'
        elif not compound_ids and not allow_online:
            query_status = 'no_local_mapping_online_disabled'
        elif not compound_ids and not online_name_query_available:
            query_status = 'online_name_query_unavailable'
            details = online_name_query_error
        elif not compound_ids:
            query_status = 'online_name_query_limit_reached'
        pending.append({
            'common': common,
            'aliases': expanded_aliases,
            'compound_ids': compound_ids,
            'query_status': query_status or 'no_compound_id',
            'match_method': match_method,
            'source_file': identifier_record.get('source_file', ''),
            'details': details,
        })

    all_compound_ids = [compound_id for item in pending for compound_id in item['compound_ids']]
    pathway_by_compound, pathway_failures = _kegg_pathway_records_for_compounds(all_compound_ids) if all_compound_ids and allow_online else ({}, [])
    for item in pending:
        records = []
        for compound_id in item['compound_ids']:
            records.extend(pathway_by_compound.get(compound_id, []))
        records = list({
            (record.get('mechanism_id'), record.get('mapped_compound_id')): record
            for record in records
        }.values())
        if records:
            status = 'mapped_kegg_rest'
            for record in records:
                mapping_rows.append({
                    **item['common'],
                    'query_value': ';'.join(item['aliases']),
                    'query_status': status,
                    'match_method': item['match_method'],
                    'kegg_compound_id': record.get('mapped_compound_id', ''),
                    'mechanism_id': record.get('mechanism_id', ''),
                    'pathway_name': record.get('mechanism_name', ''),
                    'source_database': record.get('mechanism_source', ''),
                    'source_file': record.get('mapping_source', ''),
                })
            for alias in item['aliases']:
                key = normalize_feature_key(alias, 'metabolome')
                if key:
                    combined_lookup[key].extend(records)
        elif item['compound_ids'] and pathway_failures:
            status = 'pathway_query_failed'
        elif item['compound_ids']:
            status = 'compound_has_no_kegg_pathway'
        else:
            status = item['query_status']
        audit_rows.append({
            **item['common'],
            'query_values': ';'.join(item['aliases']),
            'query_status': status,
            'match_method': item['match_method'],
            'kegg_compound_ids': ';'.join(item['compound_ids']),
            'pathway_count': len({record.get('mechanism_id') for record in records}),
            'source_file': item['source_file'],
            'details': item['details'] or '; '.join(pathway_failures[:3]),
        })

    mapping_df = pd.DataFrame(mapping_rows, columns=mapping_columns).drop_duplicates()
    audit_df = pd.DataFrame(audit_rows, columns=audit_columns).drop_duplicates('feature_key', keep='first')
    clean_lookup = {}
    for key, records in combined_lookup.items():
        seen = set()
        clean = []
        for record in records:
            marker = (record.get('mechanism_id'), record.get('mapped_compound_id'), record.get('mapping_source'))
            if marker in seen:
                continue
            seen.add(marker)
            clean.append(record)
        clean_lookup[key] = clean
    return mapping_df, audit_df, clean_lookup


def _metabolite_pathways_for_row(row, metabolite_lookup):
    if str(row.get('omics_type') or '').lower() != 'metabolome' or not metabolite_lookup:
        return []
    candidates = [
        row.get('feature_key'),
        row.get('feature_id'),
        row.get('feature_name'),
        row.get('original_feature_key'),
        row.get('original_feature_name'),
        row.get('mapped_feature_key'),
        row.get('mapped_feature_name'),
    ]
    pathways = []
    seen = set()
    for value in candidates:
        key = normalize_feature_key(value, 'metabolome')
        for record in metabolite_lookup.get(key, []):
            marker = record.get('mechanism_id')
            if marker and marker not in seen:
                pathways.append(record)
                seen.add(marker)
    return pathways


def _mechanism_direction_consistency(values):
    return _direction_consistency([value for value in values if str(value).lower() in ('up', 'down')])


def _mechanism_priority(support):
    support_set = set(_split_multiomics_text(support))
    if {'transcriptome', 'proteome', 'metabolome'}.issubset(support_set):
        return 'three_omics_common_pathway'
    if len(support_set) >= 3:
        return 'multi_omics_common_pathway'
    if len(support_set) >= 2:
        return 'two_omics_common_pathway'
    return 'single_omics_pathway'


def build_multiomics_common_mechanism_table(standardized_df, integrated_df=None,
                                            pathway_ready_features=None,
                                            correlation_pairs=None,
                                            output_dir=None,
                                            metabolite_pathway_lookup=None,
                                            species='Human'):
    """Build one import-ready table for shared pathway/mechanism review."""
    columns = [
        'source_file', 'dataset_id', 'dataset_label', 'comparison',
        'mechanism_rank', 'mechanism_id', 'mechanism_name',
        'mechanism_source', 'mechanism_score', 'mechanism_priority',
        'omics_support', 'omics_support_count', 'direction_consistency',
        'feature_key', 'feature_id', 'feature_name', 'omics_type',
        'feature_class', 'mapped_gene_symbol', 'mapped_compound_id',
        'mapping_status', 'mapping_source', 'log2fc', 'pvalue', 'fdr',
        'vip', 'is_candidate', 'is_significant', 'candidate_rule', 'direction',
        'candidate_priority_score', 'signed_rank_score', 'correlation_partner',
        'correlation_partner_omics', 'correlation_method',
        'correlation_r', 'correlation_pvalue', 'correlation_fdr',
        'network_source', 'network_target', 'network_relation',
        'network_weight', 'recommended_next_step',
    ]
    if standardized_df is None or standardized_df.empty:
        return pd.DataFrame(columns=columns)

    df = standardized_df.copy()
    if 'is_candidate' not in df:
        df['is_candidate'] = False
    if 'is_significant' not in df:
        df['is_significant'] = False
    candidate_mask = df['is_candidate'].fillna(False).astype(bool)
    significant_mask = df['is_significant'].fillna(False).astype(bool)
    evidence_mask = candidate_mask | significant_mask
    df = df[evidence_mask].copy()
    if df.empty:
        return pd.DataFrame(columns=columns)

    if metabolite_pathway_lookup is None:
        roots = _common_mechanism_search_roots(df, output_dir=output_dir)
        metabolite_lookup = _load_metabolite_pathway_lookup(roots)
    else:
        metabolite_lookup = metabolite_pathway_lookup
    integrated_lookup = {}
    if integrated_df is not None and not integrated_df.empty and 'feature_key' in integrated_df:
        integrated_lookup = {str(row.get('feature_key')): row for _, row in integrated_df.iterrows()}

    rows = []
    fresh_builtin_mapping = None
    for _, row in df.iterrows():
        feature_key = str(row.get('feature_key') or '')
        pathways = []
        pathways.extend(_annotation_pathways_for_row(row))
        if fresh_builtin_mapping is None and str(row.get('omics_type') or '').lower() in GENE_LEVEL_OMICS:
            fresh_builtin_mapping = _load_builtin_kegg_gene_pathways(species)
        pathways.extend(_builtin_kegg_pathways_for_row(row, species=species, fresh_mapping=fresh_builtin_mapping))
        pathways.extend(_metabolite_pathways_for_row(row, metabolite_lookup))
        if not pathways:
            continue
        deduped_pathways = []
        seen_pathways = set()
        for pathway in pathways:
            mechanism_id = _canonical_mechanism_id(pathway.get('mechanism_id'))
            if not mechanism_id or mechanism_id in seen_pathways:
                continue
            pathway = dict(pathway)
            pathway['mechanism_id'] = mechanism_id
            deduped_pathways.append(pathway)
            seen_pathways.add(mechanism_id)
        integrated_row = integrated_lookup.get(feature_key)
        candidate_priority_score = np.nan
        signed_rank = np.nan
        if integrated_row is not None:
            candidate_priority_score = pd.to_numeric(
                pd.Series([integrated_row.get('combined_rank_score')]), errors='coerce'
            ).iloc[0]
            mean_fc = pd.to_numeric(pd.Series([integrated_row.get('mean_abs_log2fc')]), errors='coerce').iloc[0]
            signed_rank = mean_fc if not pd.isna(mean_fc) else np.nan
        if pd.isna(signed_rank):
            signed_rank = pd.to_numeric(pd.Series([row.get('log2fc')]), errors='coerce').iloc[0]
        omics_type = str(row.get('omics_type') or '')
        feature_class = {
            'transcriptome': 'gene',
            'proteome': 'protein',
            'acetylome': 'protein_ptm',
            'phosphoproteome': 'protein_ptm',
            'ubiquitinome': 'protein_ptm',
            'atac': 'chromatin_accessibility',
            'methylation': 'dna_methylation',
            'metabolome': 'metabolite',
        }.get(omics_type, 'feature')
        mapped_gene = ''
        if omics_type in GENE_LEVEL_OMICS and _gene_like_for_pathway(row.get('feature_name')):
            mapped_gene = _first_text(row.get('feature_name')).upper()
        log2fc_value = pd.to_numeric(pd.Series([row.get('log2fc')]), errors='coerce').iloc[0]
        for pathway in deduped_pathways:
            pvalue = pd.to_numeric(pd.Series([row.get('pvalue')]), errors='coerce').iloc[0]
            fdr = pd.to_numeric(pd.Series([row.get('padj')]), errors='coerce').iloc[0]
            vip = pd.to_numeric(pd.Series([row.get('vip')]), errors='coerce').iloc[0]
            network_weight = (
                _safe_neg_log10(fdr if not pd.isna(fdr) else pvalue) +
                _safe_abs_capped(log2fc_value, cap=20.0) +
                _safe_abs_capped(vip, cap=5.0)
            )
            rows.append({
                'source_file': row.get('source_file', ''),
                'dataset_id': row.get('dataset_id', ''),
                'dataset_label': row.get('dataset_label', ''),
                'comparison': row.get('comparison', ''),
                'mechanism_rank': np.nan,
                'mechanism_id': pathway.get('mechanism_id'),
                'mechanism_name': pathway.get('mechanism_name'),
                'mechanism_source': pathway.get('mechanism_source'),
                'mechanism_score': np.nan,
                'mechanism_priority': '',
                'omics_support': '',
                'omics_support_count': 0,
                'direction_consistency': '',
                'feature_key': feature_key,
                'feature_id': row.get('feature_id', ''),
                'feature_name': row.get('feature_name', ''),
                'omics_type': omics_type,
                'feature_class': feature_class,
                'mapped_gene_symbol': mapped_gene,
                'mapped_compound_id': pathway.get('mapped_compound_id', ''),
                'mapping_status': row.get('mapping_status', ''),
                'mapping_source': pathway.get('mapping_source', ''),
                'log2fc': log2fc_value,
                'pvalue': pvalue,
                'fdr': fdr,
                'vip': vip,
                'is_candidate': bool(row.get('is_candidate')),
                'is_significant': bool(row.get('is_significant')),
                'candidate_rule': row.get('candidate_rule', ''),
                'direction': row.get('direction', ''),
                'candidate_priority_score': candidate_priority_score,
                'signed_rank_score': signed_rank,
                'correlation_partner': '',
                'correlation_partner_omics': '',
                'correlation_method': 'not_calculated_from_sample_matrix',
                'correlation_r': np.nan,
                'correlation_pvalue': np.nan,
                'correlation_fdr': np.nan,
                'network_source': row.get('feature_name', '') or feature_key,
                'network_target': pathway.get('mechanism_name'),
                'network_relation': 'member_of_pathway',
                'network_weight': network_weight,
                'recommended_next_step': '',
            })

    if not rows:
        return pd.DataFrame(columns=columns)

    result = pd.DataFrame(rows, columns=columns)
    summaries = []
    for mechanism_id, sub in result.groupby('mechanism_id', dropna=False):
        mechanism_names = sub['mechanism_name'].dropna().astype(str)
        mechanism_names = mechanism_names[mechanism_names.str.strip() != '']
        canonical_name = ''
        if not mechanism_names.empty:
            name_counts = mechanism_names.value_counts()
            canonical_name = sorted(
                name_counts.index.tolist(),
                key=lambda value: (-int(name_counts[value]), -len(value), value.lower()),
            )[0]
        support = sorted(sub['omics_type'].dropna().astype(str).unique().tolist(), key=_omics_layer_sort_key)
        support_text = ';'.join(support)
        support_count = len(support)
        candidate_count = int(sub['is_candidate'].fillna(False).sum())
        p_best = pd.to_numeric(sub['fdr'], errors='coerce')
        p_best = p_best.fillna(pd.to_numeric(sub['pvalue'], errors='coerce'))
        significant_count = int((p_best <= 0.05).sum())
        direction = _mechanism_direction_consistency(sub['direction'])
        direction_bonus = 15.0 if support_count >= 2 and direction in ('consistent_up', 'consistent_down') else 0.0
        metabolome_bonus = 10.0 if 'metabolome' in support else 0.0
        score = (
            support_count * 50.0 +
            candidate_count * 8.0 +
            significant_count * 5.0 +
            direction_bonus +
            metabolome_bonus +
            float(pd.to_numeric(sub['network_weight'], errors='coerce').fillna(0.0).sum())
        )
        summaries.append({
            'mechanism_id': mechanism_id,
            'mechanism_name': canonical_name,
            'mechanism_score': score,
            'mechanism_priority': _mechanism_priority(support_text),
            'omics_support': support_text,
            'omics_support_count': support_count,
            'direction_consistency': direction,
            'recommended_next_step': (
                'review three-omics pathway mechanism and validate key feature intensities'
                if support_count >= 3 else
                'review two-omics pathway support and check metabolite/gene mapping'
                if support_count >= 2 else
                'single-omics pathway support; use as contextual evidence only'
            ),
        })
    summary_df = pd.DataFrame(summaries).sort_values(
        by=['omics_support_count', 'mechanism_score'],
        ascending=[False, False],
    ).reset_index(drop=True)
    summary_df['mechanism_rank'] = np.arange(1, len(summary_df) + 1)
    summary_lookup = {row.get('mechanism_id'): row for _, row in summary_df.iterrows()}
    for idx, row in result.iterrows():
        summary = summary_lookup.get(row.get('mechanism_id'))
        if summary is None:
            continue
        for col in (
            'mechanism_name', 'mechanism_rank', 'mechanism_score', 'mechanism_priority',
            'omics_support', 'omics_support_count', 'direction_consistency',
            'recommended_next_step'
        ):
            result.at[idx, col] = summary.get(col)
    result = result.sort_values(
        by=['mechanism_rank', 'is_candidate', 'network_weight', 'feature_name'],
        ascending=[True, False, False, True],
        na_position='last',
    ).reset_index(drop=True)
    return result[columns]


def build_multiomics_pathway_intersection_tables(common_mechanism_table, *,
                                                  intersection_mode='all',
                                                  intersection_basis='candidate',
                                                  min_support_count=None,
                                                  required_datasets=None,
                                                  dataset_universe=None):
    """Aggregate mapped candidate effects into an exact pathway-by-dataset matrix."""
    if common_mechanism_table is None or common_mechanism_table.empty:
        return _build_dataset_intersection_tables(
            pd.DataFrame(), entity_key_col='mechanism_id',
            entity_label_col='mechanism_name', effect_col='mean_log2fc',
            value_suffix='_mean_log2fc', intersection_mode=intersection_mode,
            intersection_basis=intersection_basis,
            min_support_count=min_support_count,
            required_datasets=required_datasets,
            dataset_universe=dataset_universe,
            entity_kind='pathway',
            direction_source='mean_log2fc_of_unique_mapped_features',
        )

    source = common_mechanism_table.copy()
    if 'dataset_label' not in source or 'dataset_id' not in source:
        source = assign_multiomics_dataset_axes(source)
    source['log2fc'] = pd.to_numeric(source.get('log2fc', np.nan), errors='coerce')
    source['pvalue'] = pd.to_numeric(source.get('pvalue', np.nan), errors='coerce')
    source['padj'] = pd.to_numeric(source.get('fdr', np.nan), errors='coerce')
    source['is_candidate'] = _as_bool_series(source.get('is_candidate'), source.index)
    if 'is_significant' in source:
        source['is_significant'] = _as_bool_series(source.get('is_significant'), source.index)
    else:
        source['is_significant'] = source['padj'].fillna(source['pvalue']).le(0.05)
    source['_basis_member'] = _intersection_membership_mask(
        source, intersection_basis
    )
    source['_abs_effect'] = source['log2fc'].abs()
    source = source.sort_values(
        ['mechanism_id', 'dataset_label', 'feature_key', '_basis_member',
         'is_significant', 'is_candidate', '_abs_effect'],
        ascending=[True, True, True, False, False, False, False],
        na_position='last',
    ).drop_duplicates(
        ['mechanism_id', 'dataset_label', 'feature_key'], keep='first'
    )

    records = []
    for (mechanism_id, dataset_label), sub in source.groupby(
        ['mechanism_id', 'dataset_label'], sort=False, dropna=False
    ):
        member_sub = sub[sub['_basis_member']].copy()
        effects = pd.to_numeric(member_sub['log2fc'], errors='coerce').dropna()
        effect = float(effects.mean()) if not effects.empty else np.nan
        names = sub.get('mechanism_name', pd.Series(dtype=str)).dropna().astype(str)
        names = names[names.str.strip().astype(bool)]
        records.append({
            'mechanism_id': mechanism_id,
            'mechanism_name': names.iloc[0] if not names.empty else mechanism_id,
            'dataset_id': sub.iloc[0].get('dataset_id', ''),
            'dataset_label': dataset_label,
            'source_file': _join_unique(sub.get('source_file', pd.Series(dtype=str)), sep=';'),
            'omics_type': _join_unique(sub.get('omics_type', pd.Series(dtype=str)), sep=';'),
            'mean_log2fc': effect,
            'pvalue': pd.to_numeric(member_sub.get('pvalue', pd.Series(dtype=float)), errors='coerce').min(),
            'padj': pd.to_numeric(member_sub.get('padj', pd.Series(dtype=float)), errors='coerce').min(),
            'direction': 'up' if effect > 0 else 'down' if effect < 0 else 'unchanged_or_unknown',
            'is_candidate': bool(member_sub.get('is_candidate', pd.Series(dtype=bool)).fillna(False).any()),
            'is_significant': bool(member_sub.get('is_significant', pd.Series(dtype=bool)).fillna(False).any()),
            'intersection_member': bool(not member_sub.empty),
            'evidence_score': pd.to_numeric(
                member_sub.get('network_weight', pd.Series(dtype=float)), errors='coerce'
            ).fillna(0.0).sum(),
            'unique_feature_count': int(member_sub.get('feature_key', pd.Series(dtype=str)).nunique()),
        })
    records = pd.DataFrame(records)
    return _build_dataset_intersection_tables(
        records,
        entity_key_col='mechanism_id',
        entity_label_col='mechanism_name',
        effect_col='mean_log2fc',
        value_suffix='_mean_log2fc',
        intersection_mode=intersection_mode,
        intersection_basis=intersection_basis,
        min_support_count=min_support_count,
        required_datasets=required_datasets,
        dataset_universe=dataset_universe,
        entity_kind='pathway',
        direction_source='mean_log2fc_of_unique_mapped_features',
    )


def standardize_pathway_direction_result_table(file_path, df=None, *,
                                               dataset_label=None,
                                               pvalue_threshold=0.05):
    """Standardize one GSEA-style pathway table while preserving its dataset axis."""
    if df is None:
        df = read_omics_table(file_path)
    term_col = _find_column(
        df, ('Term', 'term', 'pathway_name', 'pathway', 'description', 'name')
    )
    effect_col = _find_column(
        df, ('NES', 'nes', 'normalized_enrichment_score', 'enrichment_score')
    )
    pvalue_col = _find_column(df, PVALUE_ALIASES + ('pval',))
    padj_col = _find_column(df, PADJ_ALIASES)
    comparison_col = _find_column(df, COMPARISON_ALIASES)
    if not term_col or not effect_col:
        return pd.DataFrame(columns=[
            'source_file', 'dataset_id', 'dataset_label', 'comparison',
            'mechanism_id', 'mechanism_name', 'NES', 'pvalue', 'padj',
            'direction', 'is_candidate', 'is_significant', 'evidence_score',
        ])
    source_name = os.path.splitext(os.path.basename(str(file_path)))[0]
    rows = []
    for idx, row in df.iterrows():
        raw_term = str(row.get(term_col) or '').strip()
        mechanism_id, mechanism_name = _pathway_id_and_name(
            raw_term, source='pathway_result'
        )
        if not mechanism_id:
            continue
        effect = pd.to_numeric(pd.Series([row.get(effect_col)]), errors='coerce').iloc[0]
        pvalue = pd.to_numeric(pd.Series([row.get(pvalue_col)]), errors='coerce').iloc[0] if pvalue_col else np.nan
        padj = pd.to_numeric(pd.Series([row.get(padj_col)]), errors='coerce').iloc[0] if padj_col else np.nan
        best_p = padj if not pd.isna(padj) else pvalue
        significant = bool(not pd.isna(best_p) and best_p <= float(pvalue_threshold))
        comparison = str(row.get(comparison_col) or '').strip() if comparison_col else ''
        rows.append({
            'source_file': str(file_path),
            'source_table': source_name,
            'source_row_index': int(idx) if isinstance(idx, (int, np.integer)) else str(idx),
            'dataset_label': str(dataset_label or source_name),
            'comparison': comparison,
            'mechanism_id': mechanism_id,
            'mechanism_name': mechanism_name or raw_term,
            'NES': effect,
            'pvalue': pvalue,
            'padj': padj,
            'direction': 'up' if effect > 0 else 'down' if effect < 0 else 'unchanged_or_unknown',
            'is_candidate': significant,
            'is_significant': significant,
            'evidence_score': _safe_neg_log10(best_p) + _safe_abs_capped(effect, cap=20.0),
        })
    return assign_multiomics_dataset_axes(
        pd.DataFrame(rows),
        dataset_label_by_file={str(file_path): str(dataset_label or source_name)},
    )


def build_multiomics_pathway_result_intersection_tables(pathway_tables, *,
                                                         dataset_label_by_file=None,
                                                         intersection_mode='all',
                                                         intersection_basis='significant',
                                                         min_support_count=None,
                                                         required_datasets=None,
                                                         pvalue_threshold=0.05):
    """Build a strict pathway intersection from independent GSEA NES tables."""
    standardized = []
    expected_dataset_labels = []
    for file_path, frame in pathway_tables or []:
        label = _mapping_value_for_file(dataset_label_by_file or {}, file_path)
        expected_dataset_labels.append(
            str(label or os.path.splitext(os.path.basename(str(file_path)))[0]).strip()
        )
        table = standardize_pathway_direction_result_table(
            file_path,
            df=frame,
            dataset_label=label or None,
            pvalue_threshold=pvalue_threshold,
        )
        if not table.empty:
            standardized.append(table)
    records = pd.concat(standardized, ignore_index=True) if standardized else pd.DataFrame()
    if not records.empty:
        records = assign_multiomics_dataset_axes(
            records, dataset_label_by_file=dataset_label_by_file
        )
    dataset_universe = (
        records.get('dataset_label', pd.Series(dtype=str))
        .dropna().astype(str).drop_duplicates().tolist()
    )
    for label in expected_dataset_labels:
        if label and label not in dataset_universe:
            dataset_universe.append(label)
    return _build_dataset_intersection_tables(
        records,
        entity_key_col='mechanism_id',
        entity_label_col='mechanism_name',
        effect_col='NES',
        value_suffix='_NES',
        intersection_mode=intersection_mode,
        intersection_basis=intersection_basis,
        min_support_count=min_support_count,
        required_datasets=required_datasets,
        dataset_universe=dataset_universe,
        entity_kind='pathway',
        direction_source='GSEA_NES',
    )


def _pathway_evidence_pair_direction(direction_x, direction_y):
    """Summarize direction agreement for one pathway across two omics layers."""
    left = str(direction_x or '').strip().lower()
    right = str(direction_y or '').strip().lower()
    if left == right == 'consistent_up':
        return 'same_up'
    if left == right == 'consistent_down':
        return 'same_down'
    if not left or not right or 'unknown' in (left, right):
        return 'unknown'
    if 'mixed' in left or 'mixed' in right:
        return 'mixed_direction'
    if {left, right} == {'consistent_up', 'consistent_down'}:
        return 'opposite'
    return 'mixed_direction'


def build_multiomics_pathway_plot_tables(common_mechanism_table):
    """Build pathway-level counterparts of the three feature-level multi-omics plots.

    Evidence scores aggregate candidate count, significant count, and row-level
    network evidence within each pathway and omics layer. Correlation rows compare
    these pathway evidence scores across pathways; they are not sample-level
    pathway-activity correlations.
    """
    layers = SUPPORTED_OMICS
    evidence_columns = [
        'comparison', 'mechanism_id', 'mechanism_name', 'mechanism_rank',
        'mechanism_score', 'mechanism_priority', 'omics_support',
        'omics_support_count', 'significant_omics_count',
        'direction_consistency', 'is_three_omics_common',
        'evidence_score_method', 'candidate_priority_score',
        'max_candidate_priority_score', 'mean_candidate_priority_score',
        'median_candidate_priority_score',
        'candidate_priority_feature_count', 'top_priority_candidate',
    ]
    for layer in layers:
        evidence_columns.extend([
            f'{layer}_evidence_score', f'{layer}_evidence_score_raw',
            f'{layer}_feature_count',
            f'{layer}_candidate_count', f'{layer}_significant_count',
            f'{layer}_mean_log2fc', f'{layer}_direction',
            f'{layer}_significant',
        ])
    priority_columns = [
        'feature_key', 'representative_feature', 'mechanism_id',
        'mechanism_name', 'mechanism_rank', 'combined_rank_score',
        'candidate_priority_score', 'max_candidate_priority_score',
        'mean_candidate_priority_score', 'median_candidate_priority_score',
        'candidate_priority_feature_count',
        'top_priority_candidate', 'mechanism_score',
        'candidate_omics', 'candidate_omics_count',
        'significant_omics', 'significant_omics_count', 'priority_class',
        'direction_consistency', 'is_three_omics_common',
    ]
    correlation_columns = [
        'mechanism_id', 'mechanism_name', 'mechanism_rank', 'omics_x',
        'omics_y', 'omics_pair', 'evidence_score_x', 'evidence_score_y',
        'feature_count_x', 'feature_count_y', 'significant_count_x',
        'significant_count_y', 'direction_x', 'direction_y',
        'direction_pair', 'both_significant', 'pathway_scope',
        'correlation_basis', 'interpretation_note',
    ]
    empty = (
        pd.DataFrame(columns=evidence_columns),
        pd.DataFrame(columns=priority_columns),
        pd.DataFrame(columns=correlation_columns),
    )
    if common_mechanism_table is None or common_mechanism_table.empty:
        return empty

    source = common_mechanism_table.copy()
    required = {'mechanism_id', 'mechanism_name', 'omics_type', 'feature_key'}
    if not required.issubset(source.columns):
        return empty
    source['mechanism_id'] = source['mechanism_id'].fillna('').astype(str).str.strip()
    source['omics_type'] = source['omics_type'].fillna('').astype(str).str.strip().str.lower()
    source['feature_key'] = source['feature_key'].fillna('').astype(str).str.strip()
    if 'feature_name' not in source.columns:
        source['feature_name'] = source['feature_key']
    source = source[
        source['mechanism_id'].astype(bool)
        & source['feature_key'].astype(bool)
        & source['omics_type'].isin(layers)
    ].copy()
    if source.empty:
        return empty

    source['_network_weight_numeric'] = pd.to_numeric(
        source.get('network_weight', pd.Series(index=source.index, dtype=float)),
        errors='coerce',
    ).fillna(0.0)
    source['_log2fc_numeric'] = pd.to_numeric(
        source.get('log2fc', pd.Series(index=source.index, dtype=float)),
        errors='coerce',
    )
    source['_fdr_numeric'] = pd.to_numeric(
        source.get('fdr', pd.Series(index=source.index, dtype=float)),
        errors='coerce',
    )
    source['_pvalue_numeric'] = pd.to_numeric(
        source.get('pvalue', pd.Series(index=source.index, dtype=float)),
        errors='coerce',
    )
    source['_best_p_numeric'] = source['_fdr_numeric'].fillna(source['_pvalue_numeric'])
    source['_candidate_bool'] = source.get(
        'is_candidate', pd.Series(False, index=source.index)
    ).fillna(False).astype(bool)
    source['_candidate_priority_numeric'] = pd.to_numeric(
        source.get('candidate_priority_score', pd.Series(index=source.index, dtype=float)),
        errors='coerce',
    )
    source = source.sort_values(
        ['mechanism_id', 'omics_type', 'feature_key', '_candidate_bool', '_network_weight_numeric'],
        ascending=[True, True, True, False, False],
    ).drop_duplicates(['mechanism_id', 'omics_type', 'feature_key'], keep='first')

    rows = []
    for mechanism_id, sub in source.groupby('mechanism_id', dropna=False):
        rank_values = pd.to_numeric(sub.get('mechanism_rank', pd.Series(dtype=float)), errors='coerce').dropna()
        score_values = pd.to_numeric(sub.get('mechanism_score', pd.Series(dtype=float)), errors='coerce').dropna()
        name_values = [
            str(value).strip() for value in sub['mechanism_name'].dropna().tolist()
            if str(value).strip()
        ]
        mechanism_name = name_values[0] if name_values else str(mechanism_id)
        support = sorted(
            sub['omics_type'].dropna().astype(str).unique().tolist(),
            key=_omics_layer_sort_key,
        )
        support_text = ';'.join(support)
        summary_row = sub.sort_values('mechanism_rank', na_position='last').iloc[0]
        feature_priority = (
            sub[['feature_key', 'feature_name', '_candidate_priority_numeric']]
            .dropna(subset=['_candidate_priority_numeric'])
            .sort_values('_candidate_priority_numeric', ascending=False)
            .drop_duplicates('feature_key', keep='first')
        )
        max_candidate_priority_score = (
            float(feature_priority['_candidate_priority_numeric'].max())
            if not feature_priority.empty else np.nan
        )
        mean_candidate_priority_score = (
            float(feature_priority['_candidate_priority_numeric'].mean())
            if not feature_priority.empty else np.nan
        )
        candidate_priority_score = mean_candidate_priority_score
        median_candidate_priority_score = (
            float(feature_priority['_candidate_priority_numeric'].median())
            if not feature_priority.empty else np.nan
        )
        top_priority_candidate = ''
        if not feature_priority.empty:
            top_row = feature_priority.iloc[0]
            top_priority_candidate = str(top_row.get('feature_name') or top_row.get('feature_key') or '')
        out = {
            'comparison': _join_unique(sub.get('comparison', pd.Series(dtype=str)), sep=';', split_multi=False),
            'mechanism_id': mechanism_id,
            'mechanism_name': mechanism_name,
            'mechanism_rank': float(rank_values.min()) if not rank_values.empty else np.nan,
            'mechanism_score': float(score_values.max()) if not score_values.empty else np.nan,
            'mechanism_priority': summary_row.get('mechanism_priority', _mechanism_priority(support_text)),
            'omics_support': support_text,
            'omics_support_count': len(support),
            'significant_omics_count': 0,
            'direction_consistency': summary_row.get(
                'direction_consistency', _mechanism_direction_consistency(sub.get('direction', pd.Series(dtype=str)))
            ),
            'is_three_omics_common': len(support) == 3,
            'evidence_score_method': 'within_omics_percentile_0_100',
            'candidate_priority_score': candidate_priority_score,
            'max_candidate_priority_score': max_candidate_priority_score,
            'mean_candidate_priority_score': mean_candidate_priority_score,
            'median_candidate_priority_score': median_candidate_priority_score,
            'candidate_priority_feature_count': int(len(feature_priority)),
            'top_priority_candidate': top_priority_candidate,
        }
        significant_layers = []
        for layer in layers:
            layer_sub = sub[sub['omics_type'] == layer].copy()
            if layer_sub.empty:
                out.update({
                    f'{layer}_evidence_score': np.nan,
                    f'{layer}_evidence_score_raw': np.nan,
                    f'{layer}_feature_count': 0,
                    f'{layer}_candidate_count': 0,
                    f'{layer}_significant_count': 0,
                    f'{layer}_mean_log2fc': np.nan,
                    f'{layer}_direction': '',
                    f'{layer}_significant': False,
                })
                continue
            feature_count = int(layer_sub['feature_key'].nunique())
            candidate_count = int(layer_sub.loc[layer_sub['_candidate_bool'], 'feature_key'].nunique())
            significant_mask = layer_sub['_best_p_numeric'].le(0.05)
            significant_count = int(layer_sub.loc[significant_mask, 'feature_key'].nunique())
            if significant_count:
                significant_layers.append(layer)
            mean_log2fc = layer_sub['_log2fc_numeric'].mean(skipna=True)
            layer_direction = _mechanism_direction_consistency(
                layer_sub.get('direction', pd.Series(dtype=str))
            )
            evidence_score = (
                50.0
                + candidate_count * 8.0
                + significant_count * 5.0
                + float(layer_sub['_network_weight_numeric'].sum())
                + (10.0 if layer == 'metabolome' else 0.0)
            )
            out.update({
                f'{layer}_evidence_score': evidence_score,
                f'{layer}_evidence_score_raw': evidence_score,
                f'{layer}_feature_count': feature_count,
                f'{layer}_candidate_count': candidate_count,
                f'{layer}_significant_count': significant_count,
                f'{layer}_mean_log2fc': float(mean_log2fc) if not pd.isna(mean_log2fc) else np.nan,
                f'{layer}_direction': layer_direction,
                f'{layer}_significant': significant_count > 0,
            })
        out['significant_omics_count'] = len(significant_layers)
        out['_significant_omics'] = ';'.join(significant_layers)
        rows.append(out)

    evidence = pd.DataFrame(rows)
    if evidence.empty:
        return empty
    for layer in layers:
        score_col = f'{layer}_evidence_score'
        raw_col = f'{layer}_evidence_score_raw'
        valid = pd.to_numeric(evidence[raw_col], errors='coerce').notna()
        evidence.loc[valid, score_col] = (
            pd.to_numeric(evidence.loc[valid, raw_col], errors='coerce')
            .rank(method='average', pct=True)
            .mul(100.0)
        )
    evidence = evidence.sort_values(
        ['omics_support_count', 'mechanism_score', 'mechanism_rank'],
        ascending=[False, False, True],
        na_position='last',
    ).reset_index(drop=True)
    evidence = evidence[[*evidence_columns, '_significant_omics']]

    priority = pd.DataFrame({
        'feature_key': evidence['mechanism_id'],
        'representative_feature': evidence['mechanism_name'],
        'mechanism_id': evidence['mechanism_id'],
        'mechanism_name': evidence['mechanism_name'],
        'mechanism_rank': evidence['mechanism_rank'],
        'combined_rank_score': evidence['candidate_priority_score'],
        'candidate_priority_score': evidence['candidate_priority_score'],
        'max_candidate_priority_score': evidence['max_candidate_priority_score'],
        'mean_candidate_priority_score': evidence['mean_candidate_priority_score'],
        'median_candidate_priority_score': evidence['median_candidate_priority_score'],
        'candidate_priority_feature_count': evidence['candidate_priority_feature_count'],
        'top_priority_candidate': evidence['top_priority_candidate'],
        'mechanism_score': evidence['mechanism_score'],
        'candidate_omics': evidence['omics_support'],
        'candidate_omics_count': evidence['omics_support_count'],
        'significant_omics': evidence['_significant_omics'],
        'significant_omics_count': evidence['significant_omics_count'],
        'priority_class': evidence['mechanism_priority'],
        'direction_consistency': evidence['direction_consistency'],
        'is_three_omics_common': evidence['is_three_omics_common'],
    })[priority_columns]

    common_scope = evidence[evidence['is_three_omics_common']].copy()
    pathway_scope = 'three_omics_common'
    if common_scope.empty:
        common_scope = evidence[evidence['omics_support_count'] >= 2].copy()
        pathway_scope = 'two_or_more_omics_fallback'
    correlation_rows = []
    for _, row in common_scope.iterrows():
        present_layers = [
            layer for layer in layers
            if not pd.isna(row.get(f'{layer}_evidence_score'))
        ]
        for x_index, layer_x in enumerate(present_layers):
            for layer_y in present_layers[x_index + 1:]:
                direction_x = row.get(f'{layer_x}_direction', '')
                direction_y = row.get(f'{layer_y}_direction', '')
                correlation_rows.append({
                    'mechanism_id': row.get('mechanism_id'),
                    'mechanism_name': row.get('mechanism_name'),
                    'mechanism_rank': row.get('mechanism_rank'),
                    'omics_x': layer_x,
                    'omics_y': layer_y,
                    'omics_pair': f'{layer_x} vs {layer_y}',
                    'evidence_score_x': row.get(f'{layer_x}_evidence_score'),
                    'evidence_score_y': row.get(f'{layer_y}_evidence_score'),
                    'feature_count_x': row.get(f'{layer_x}_feature_count'),
                    'feature_count_y': row.get(f'{layer_y}_feature_count'),
                    'significant_count_x': row.get(f'{layer_x}_significant_count'),
                    'significant_count_y': row.get(f'{layer_y}_significant_count'),
                    'direction_x': direction_x,
                    'direction_y': direction_y,
                    'direction_pair': _pathway_evidence_pair_direction(direction_x, direction_y),
                    'both_significant': bool(
                        row.get(f'{layer_x}_significant') and row.get(f'{layer_y}_significant')
                    ),
                    'pathway_scope': pathway_scope,
                    'correlation_basis': 'aggregated_pathway_evidence_across_pathways',
                    'interpretation_note': (
                        'Pearson correlation compares within-omics percentile ranks of aggregated pathway evidence across mechanisms; '
                        'it is not a sample-level pathway activity correlation.'
                    ),
                })
    correlation_pairs = pd.DataFrame(correlation_rows, columns=correlation_columns)
    if not correlation_pairs.empty:
        correlation_pairs = correlation_pairs.sort_values(
            ['omics_x', 'omics_y', 'mechanism_rank', 'mechanism_name'],
            key=lambda series: series.map(_omics_layer_sort_key)
            if series.name in ('omics_x', 'omics_y') else series,
            na_position='last',
        ).reset_index(drop=True)
    evidence = evidence.drop(columns=['_significant_omics'])
    return evidence[evidence_columns], priority, correlation_pairs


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
    std['vip'] = pd.to_numeric(std.get('vip', np.nan), errors='coerce')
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
                out[f'{omics}_vip'] = best.get('vip', np.nan)
                out[f'{omics}_direction'] = best.get('direction', '')
                out[f'{omics}_candidate'] = bool(best.get('is_candidate'))
                out[f'{omics}_vip_candidate'] = bool(best.get('vip_candidate', False))
                out[f'{omics}_significant'] = bool(best.get('is_significant'))
                out[f'{omics}_candidate_rule'] = best.get('candidate_rule', '')
            else:
                out[f'{omics}_feature_name'] = ''
                out[f'{omics}_log2fc'] = np.nan
                out[f'{omics}_pvalue'] = np.nan
                out[f'{omics}_padj'] = np.nan
                out[f'{omics}_vip'] = np.nan
                out[f'{omics}_direction'] = ''
                out[f'{omics}_candidate'] = False
                out[f'{omics}_vip_candidate'] = False
                out[f'{omics}_significant'] = False
                out[f'{omics}_candidate_rule'] = ''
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
                                 candidate_followup=None,
                                 pathway_evidence_matrix=None,
                                 pathway_priority=None,
                                 pathway_correlation_pairs=None,
                                 intersection_evidence_matrix=None,
                                 intersection_pathway_matrix=None):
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
        'priority': 3.1,
        'analysis_question': 'Which features satisfy the requested exact dataset intersection?',
        'recommended_output': 'Dataset Intersection Feature Direction Heatmap plus selection/member audits',
        'software_location': 'Visualization Plotting > Multi-Omics Evidence Heatmap',
        'plot_or_table': 'Figure + matrix + audits',
        'input_file': _base('intersection_evidence_matrix'),
        'why_it_matters': 'Keeps same-omics datasets separate, applies the recorded all/K-of-N/union rule, and colors signed log2FC around zero.',
        'interpretation_focus': 'Verify the membership basis and required dataset count in the selection audit before interpreting red/blue direction agreement.',
        'status': 'ready' if intersection_evidence_matrix is not None and not intersection_evidence_matrix.empty else 'no_feature_rows_satisfy_intersection',
    })
    rows.append({
        'priority': 3.2,
        'analysis_question': 'Which pathways satisfy the requested exact dataset intersection and direction rule?',
        'recommended_output': 'Dataset Intersection Pathway Direction Heatmap plus selection/member audits',
        'software_location': 'Visualization Plotting > Multi-Omics Evidence Heatmap',
        'plot_or_table': 'Figure + matrix + audits',
        'input_file': _base('intersection_pathway_matrix'),
        'why_it_matters': 'Uses signed GSEA NES when independent pathway results are supplied; otherwise uses mean log2FC of unique mapped member features.',
        'interpretation_focus': 'Read direction_source before interpretation. ORA-only evidence has no intrinsic direction unless up/down analyses were run separately.',
        'status': 'ready' if intersection_pathway_matrix is not None and not intersection_pathway_matrix.empty else 'no_pathway_rows_satisfy_intersection',
    })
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
        'recommended_output': 'Common Mechanism Table plus GO/KEGG/GSEA follow-up',
        'software_location': 'Multi_Omics/Integration_Report and Pathway Set Analysis',
        'plot_or_table': 'Table + follow-up analysis',
        'input_file': _base('common_mechanism_table') or _base('pathway_ranked_genes_rnk') or _base('integrated_candidates'),
        'why_it_matters': 'An excellent multi-omics report should not stop at overlaps; it should explain shared pathway context and feature-level mechanism evidence.',
        'interpretation_focus': 'Start from multiomics_common_mechanism_table.csv; use ranked genes for enrichment follow-up and treat metabolite pathway claims as mapping-dependent evidence.',
        'status': 'ready_to_review_common_mechanisms' if _base('common_mechanism_table') else ('ready_to_run_enrichment' if pathway_ranked_genes is not None and not pathway_ranked_genes.empty else 'requires_pathway_database_or_mapping'),
    })
    rows.append({
        'priority': 12,
        'analysis_question': 'How strongly does each omics layer support each common pathway?',
        'recommended_output': 'Multi-Omics Pathway Evidence Heatmap',
        'software_location': 'Visualization Plotting > Expression & QC > Multi-Omics Evidence Heatmap',
        'plot_or_table': 'Figure + matrix',
        'input_file': _base('pathway_evidence_matrix'),
        'why_it_matters': 'Shows one row per pathway and one column per omics layer using pathway evidence scores derived from unique candidate features, significance, and network evidence.',
        'interpretation_focus': 'Prioritize rows supported by all three omics layers; compare evidence coverage without treating the score as log2FC or an enrichment FDR.',
        'status': 'ready' if pathway_evidence_matrix is not None and not pathway_evidence_matrix.empty else 'no_mapped_common_pathways',
    })
    rows.append({
        'priority': 13,
        'analysis_question': 'Which shared pathways have the highest integrated priority?',
        'recommended_output': 'Multi-Omics Pathway Priority Plot',
        'software_location': 'Visualization Plotting > Expression & QC > Multi-Omics Priority Plot',
        'plot_or_table': 'Figure + ranked table',
        'input_file': _base('pathway_priority'),
        'why_it_matters': 'Ranks unique pathways by the existing mechanism score while bubble size and outline summarize omics support and significant-layer support.',
        'interpretation_focus': 'Review three_omics_common_pathway rows first, then inspect direction consistency and the underlying common mechanism table.',
        'status': 'ready' if pathway_priority is not None and not pathway_priority.empty else 'no_mapped_common_pathways',
    })
    rows.append({
        'priority': 14,
        'analysis_question': 'Are pathway evidence rankings concordant across omics layers?',
        'recommended_output': 'Pathway Omics Correlation Plot',
        'software_location': 'Visualization Plotting > Expression & QC > Omics Correlation Plot',
        'plot_or_table': 'Figure + pair table',
        'input_file': _base('pathway_correlation_pairs'),
        'why_it_matters': 'Uses the existing Pearson scatter style to compare aggregated pathway evidence scores across common pathways for each omics pair.',
        'interpretation_focus': 'This is pathway evidence-score concordance across pathways, not sample-level pathway activity correlation or causal evidence.',
        'status': 'ready' if pathway_correlation_pairs is not None and not pathway_correlation_pairs.empty else 'needs_pathways_supported_by_two_or_more_omics',
    })
    rows.append({
        'priority': 15,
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


def _safe_abs_capped(value, cap=20.0):
    try:
        number = float(value)
    except Exception:
        return 0.0
    if not math.isfinite(number):
        return float(cap)
    return float(min(abs(number), cap))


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
        'Pathway Evidence Heatmap and Pathway Priority Plot: review which common pathways receive support from all three omics layers and which rank highest.',
        'Pathway Omics Correlation Plot: compare aggregated pathway evidence rankings across layers; do not interpret it as sample-level pathway activity correlation.',
        'Pathway enrichment, pathway network, and Four-Method Hub Network: run after curated mapping and external interaction or pathway resources are available.',
    ]
    for item in reading_order:
        lines.append(f'- {item}')


def _output_file_descriptions():
    return {
        'standardized_results': 'long standardized table with detected omics type, feature ID/name, log2FC, p/FDR, direction, candidate flag, and mapping status.',
        'integrated_candidates': 'main ranked candidate table with cross-omics support and VIP summary; direct input for Multi-Omics Priority Plot and candidate-selection review.',
        'evidence_matrix': 'candidate-by-omics matrix with per-layer log2FC, p/FDR, VIP, direction, candidate, and significance fields; direct input for Multi-Omics Evidence Heatmap.',
        'intersection_evidence_matrix': 'feature-by-dataset signed log2FC matrix after the recorded all/K-of-N/union membership rule; same-omics datasets remain separate columns.',
        'intersection_feature_selection': 'complete feature-level intersection audit with membership signature, support count, threshold, direction consistency, and retained flag.',
        'intersection_feature_members': 'long-form per-dataset membership, significance, and signed effect records for retained intersecting features.',
        'omics_summary': 'layer-level QC summary with row counts, candidate counts, significant counts, direction counts, and mapping issue counts.',
        'candidate_followup': 'candidate-level next-step table listing recommended plots, required inputs, interpretation questions, and cautions.',
        'pathway_ready_features': 'feature-level table separating gene-enrichment-ready candidates from metabolite/protein rows that still need curated mapping.',
        'pathway_ranked_genes': 'ranked gene CSV for GO/KEGG/GSEA follow-up after checking gene symbols and organism.',
        'pathway_ranked_genes_rnk': 'two-column RNK text file for preranked GSEA-style workflows.',
        'common_mechanism_table': 'primary import-ready common pathway/mechanism table; each row links a candidate feature to a pathway with omics support, VIP, p/FDR, log2FC, and network columns.',
        'pathway_evidence_matrix': 'one-row-per-pathway matrix with raw per-omics evidence scores and 0-100 within-omics percentiles; direct input for the pathway form of Multi-Omics Evidence Heatmap.',
        'intersection_pathway_matrix': 'pathway-by-dataset direction matrix after the recorded intersection rule; uses GSEA NES when pathway result files are supplied, otherwise mapped-feature mean log2FC.',
        'intersection_pathway_selection': 'complete pathway-level intersection audit with membership signature, support count, threshold, direction source, and retained flag.',
        'intersection_pathway_members': 'long-form per-dataset membership, significance, and signed effect records for retained intersecting pathways.',
        'pathway_priority': 'unique pathway ranking table whose plotting score is the mean priority score across unique mapped candidates; max, median, top-candidate name, feature count, and mechanism score remain available for audit.',
        'pathway_correlation_pairs': 'paired pathway evidence-score table across omics layers; direct input for the pathway form of Omics Correlation Plot.',
        'metabolite_pathway_mapping': 'resolved metabolite-to-KEGG-Compound-to-pathway rows from local annotations or exact-name KEGG REST queries.',
        'metabolite_pathway_query_audit': 'one-row-per-metabolite audit recording query values, match method, Compound IDs, pathway count, source, and unresolved reason.',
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
                            pathway_ready_features=None, pathway_ranked_genes=None,
                            metabolite_pathway_mapping=None,
                            metabolite_pathway_query_audit=None):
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
    ]
    if metabolite_pathway_query_audit is not None and not metabolite_pathway_query_audit.empty:
        mapped_count = int(
            metabolite_pathway_query_audit.get('query_status', pd.Series(dtype=str))
            .astype(str).str.startswith('mapped_').sum()
        )
        pathway_count = int(
            metabolite_pathway_mapping.get('mechanism_id', pd.Series(dtype=str)).dropna().astype(str).nunique()
        ) if metabolite_pathway_mapping is not None and not metabolite_pathway_mapping.empty else 0
        lines.extend([
            f'- Metabolites automatically queried for pathways: {len(metabolite_pathway_query_audit)}',
            f'- Metabolites with resolved pathway evidence: {mapped_count}',
            f'- Unique metabolite-supported pathways: {pathway_count}',
        ])
    lines.extend([
        '',
        'This report explains the generated result files, the candidate ranking logic, the recommended plots, and the limitations that must be checked before manuscript-level interpretation.',
        '',
        '## What The Software Did',
        '',
        '1. Read each transcriptome, proteome, metabolome, or generic differential-result table separately.',
        '2. Detected feature, log2FC, p-value/FDR, status, and omics-type columns using column-name aliases.',
        '3. Standardized rows and automatically queried significant/candidate metabolites against local annotations and exact-name KEGG Compound pathways.',
        '4. Ranked features by candidate omics count, significant omics count, direction consistency, effect size, and evidence score.',
        '5. Prepared cache-ready files for Multi-Omics Priority Plot, Multi-Omics Evidence Heatmap, Omics Correlation, Venn, UpSet, Functional Evidence Network, candidate follow-up, and downstream pathway/network follow-up.',
        '',
        '## Input And Layer QC',
        '',
    ])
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
            'common_mechanism_table', 'pathway_evidence_matrix', 'pathway_priority',
            'pathway_correlation_pairs', 'metabolite_pathway_mapping',
            'metabolite_pathway_query_audit',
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
        '2. Significant/candidate metabolites are automatically checked against local annotations and exact-name KEGG Compound pathway queries; unresolved rows remain explicit in the query audit.',
        '3. Load multiomics_integrated_candidates.csv into Multi-Omics Priority Plot to review which candidates deserve follow-up first.',
        '4. Load multiomics_evidence_matrix.csv into Multi-Omics Evidence Heatmap to confirm which omics layers support each candidate.',
        '5. Load multiomics_common_mechanism_table.csv for the combined pathway/mechanism review and common pathway network input.',
        '6. Provide a curated mapping_file when UniProt, HMDB, KEGG Compound, protein, or metabolite IDs need harmonization.',
        '7. Use multiomics_pathway_ready_features.csv and multiomics_pathway_ranked_genes.rnk for GO/KEGG/GSEA follow-up only after checking gene symbols and organism.',
        '8. A Venn overlap is an evidence summary, not a statistical test.',
        '9. Cross-omics candidates should be interpreted with direction consistency, pathway context, and network evidence together.',
    ])
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write('\n'.join(lines).rstrip() + '\n')
    return output_path


def integrate_multiomics_result_files(file_paths, output_dir, prefix='multiomics',
                                      pvalue_threshold=0.05, log2fc_threshold=1.0,
                                      significance_col='auto', significance_operator='<=',
                                      omics_type_by_file=None, max_network_features=300,
                                      mapping_file=None, species='Human',
                                      pathway_result_files=None,
                                      pathway_omics_type_by_file=None,
                                      msea_result_file=None,
                                      dataset_label_by_file=None,
                                      pathway_dataset_label_by_file=None,
                                      intersection_mode='ranked',
                                      intersection_basis='candidate',
                                      intersection_min_datasets=None,
                                      intersection_required_datasets=None,
                                      pathway_intersection_basis=None,
                                      pathway_intersection_required_datasets=None):
    if isinstance(file_paths, str):
        file_paths = [p.strip() for p in file_paths.split(';') if p.strip()]
    file_paths = [str(path) for path in (file_paths or []) if str(path).strip()]
    if len(file_paths) < 2:
        raise ValueError('Multi-omics integration requires at least two result files.')
    os.makedirs(output_dir, exist_ok=True)
    omics_type_by_file = omics_type_by_file or {}
    pathway_omics_type_by_file = pathway_omics_type_by_file or {}
    dataset_label_by_file = dataset_label_by_file or {}
    pathway_dataset_label_by_file = pathway_dataset_label_by_file or {}
    intersection_mode = _normalize_intersection_mode(intersection_mode)
    intersection_basis = _normalize_intersection_basis(intersection_basis)
    significance_col = _normalize_significance_col(significance_col)
    significance_operator = _normalize_significance_operator(significance_operator)
    pathway_intersection_basis = _normalize_intersection_basis(
        pathway_intersection_basis
        or ('significant' if pathway_result_files else intersection_basis)
    )

    standardized_tables = []
    layer_result_tables = {}
    for file_path in file_paths:
        if not os.path.exists(file_path):
            raise ValueError(f'Input file does not exist: {file_path}')
        df = read_omics_result_table(file_path)
        requested_omics = omics_type_by_file.get(file_path) or omics_type_by_file.get(os.path.basename(file_path))
        std = standardize_omics_result_table(
            file_path,
            df=df,
            omics_type=requested_omics,
            pvalue_threshold=pvalue_threshold,
            log2fc_threshold=log2fc_threshold,
            significance_col=significance_col,
            significance_operator=significance_operator,
        )
        standardized_tables.append((file_path, std))
        if not std.empty:
            layer = str(std.iloc[0].get('omics_type') or requested_omics or 'unknown_omics')
            if layer in layer_result_tables:
                layer_result_tables[layer] = pd.concat(
                    [layer_result_tables[layer], df], ignore_index=True, sort=False
                )
            else:
                layer_result_tables[layer] = df.copy()

    standardized_df = pd.concat([df for _, df in standardized_tables], ignore_index=True) if standardized_tables else pd.DataFrame()
    standardized_df = apply_multiomics_mapping(standardized_df, mapping_file=mapping_file)
    standardized_df = assign_multiomics_dataset_axes(
        standardized_df,
        dataset_label_by_file=dataset_label_by_file,
    )
    feature_dataset_universe = (
        standardized_df.get('dataset_label', pd.Series(dtype=str))
        .dropna().astype(str).drop_duplicates().tolist()
    )
    represented_files = set(
        standardized_df.get('source_file', pd.Series(dtype=str)).dropna().astype(str)
    )
    for file_path in file_paths:
        if str(file_path) in represented_files:
            continue
        missing_label = str(
            _mapping_value_for_file(dataset_label_by_file, file_path)
            or os.path.splitext(os.path.basename(str(file_path)))[0]
        ).strip()
        if missing_label and missing_label not in feature_dataset_universe:
            feature_dataset_universe.append(missing_label)
    metabolite_pathway_mapping, metabolite_pathway_audit, metabolite_pathway_lookup = resolve_metabolite_pathways(
        standardized_df,
        output_dir=output_dir,
    )
    standardized_df['metabolite_pathway_query_status'] = np.where(
        standardized_df.get('omics_type', pd.Series('', index=standardized_df.index)).fillna('').astype(str).str.lower() == 'metabolome',
        'not_queried_non_significant',
        'not_applicable',
    )
    standardized_df['metabolite_kegg_compound_ids'] = ''
    standardized_df['metabolite_pathway_count'] = 0
    if not metabolite_pathway_audit.empty:
        audit_lookup = {
            str(row.get('feature_key')): row
            for _, row in metabolite_pathway_audit.iterrows()
        }
        for idx, row in standardized_df.iterrows():
            if str(row.get('omics_type') or '').lower() != 'metabolome':
                continue
            audit_row = audit_lookup.get(str(row.get('feature_key') or ''))
            if audit_row is None:
                continue
            standardized_df.at[idx, 'metabolite_pathway_query_status'] = audit_row.get('query_status', '')
            standardized_df.at[idx, 'metabolite_kegg_compound_ids'] = audit_row.get('kegg_compound_ids', '')
            standardized_df.at[idx, 'metabolite_pathway_count'] = audit_row.get('pathway_count', 0)
    integrated_df = build_integrated_candidates(standardized_df)
    venn_wide, venn_members = build_feature_sets_for_venn(standardized_df)
    upset_intersections = build_upset_intersections(venn_members)
    network_edges = build_multiomics_network_edges(standardized_df, integrated_df, max_features=max_network_features)
    correlation_pairs = build_multiomics_correlation_pairs(standardized_df)
    correlation_summary = build_correlation_pair_summary(correlation_pairs)
    omics_summary = build_omics_layer_summary(standardized_df)
    evidence_matrix = build_multiomics_evidence_matrix(standardized_df, integrated_df)
    intersection_evidence_matrix, intersection_feature_selection, intersection_feature_members = (
        build_multiomics_feature_intersection_tables(
            standardized_df,
            intersection_mode=intersection_mode,
            intersection_basis=intersection_basis,
            min_support_count=intersection_min_datasets,
            required_datasets=intersection_required_datasets,
            dataset_universe=feature_dataset_universe,
        )
    )
    standardized_tables_with_axes = [
        (
            path,
            standardized_df[
                standardized_df.get('source_file', pd.Series('', index=standardized_df.index)).astype(str)
                == str(path)
            ].copy(),
        )
        for path, _ in standardized_tables
    ]
    input_overview = build_input_overview(standardized_tables_with_axes)
    mapping_issues = build_mapping_issues(standardized_df)
    pathway_ready_features, pathway_ranked_genes = build_multiomics_pathway_ready_outputs(standardized_df, integrated_df)
    common_mechanism_table = build_multiomics_common_mechanism_table(
        standardized_df,
        integrated_df=integrated_df,
        pathway_ready_features=pathway_ready_features,
        correlation_pairs=correlation_pairs,
        output_dir=output_dir,
        metabolite_pathway_lookup=metabolite_pathway_lookup,
        species=species,
    )
    pathway_evidence_matrix, pathway_priority, pathway_correlation_pairs = (
        build_multiomics_pathway_plot_tables(common_mechanism_table)
    )
    intersection_pathway_matrix, intersection_pathway_selection, intersection_pathway_members = (
        build_multiomics_pathway_intersection_tables(
            common_mechanism_table,
            intersection_mode=intersection_mode,
            intersection_basis=pathway_intersection_basis,
            min_support_count=intersection_min_datasets,
            required_datasets=(
                pathway_intersection_required_datasets
                if pathway_intersection_required_datasets is not None
                else intersection_required_datasets
            ),
            dataset_universe=feature_dataset_universe,
        )
    )
    candidate_followup = build_multiomics_candidate_followup_table(integrated_df, pathway_ready_features)

    # Formal result-layer tests operate only on completed per-omics outputs.
    # No raw assay matrices are joined or refitted here.
    from .multiomics_result_analysis import (
        build_feature_result_analysis_from_standardized,
        build_pathway_result_analysis,
    )
    feature_result_analysis = build_feature_result_analysis_from_standardized(
        standardized_df,
        layer_results=layer_result_tables,
        pvalue_threshold=pvalue_threshold,
        abs_log2fc_threshold=log2fc_threshold,
    )

    if isinstance(pathway_result_files, str):
        pathway_result_files = [
            path.strip() for path in pathway_result_files.split(';') if path.strip()
        ]
    pathway_result_files = [
        str(path) for path in (pathway_result_files or []) if str(path).strip()
    ]
    pathway_layer_results = {}
    pathway_input_tables = []
    for pathway_file in pathway_result_files:
        if not os.path.exists(pathway_file):
            raise ValueError(f'Pathway result file does not exist: {pathway_file}')
        pathway_df = read_omics_table(pathway_file)
        pathway_input_tables.append((pathway_file, pathway_df))
        layer = (
            _mapping_value_for_file(pathway_dataset_label_by_file, pathway_file)
            or pathway_omics_type_by_file.get(pathway_file)
            or pathway_omics_type_by_file.get(os.path.basename(pathway_file))
            or canonical_omics_type(file_path=pathway_file, columns=pathway_df.columns)
        )
        pathway_layer_results.setdefault(str(layer), []).extend(
            pathway_df.to_dict(orient='records')
        )
    msea_rows = []
    if msea_result_file:
        if not os.path.exists(msea_result_file):
            raise ValueError(f'MSEA result file does not exist: {msea_result_file}')
        msea_rows = read_omics_table(msea_result_file).to_dict(orient='records')
    pathway_result_analysis = build_pathway_result_analysis(
        pathway_layer_results,
        msea_results=msea_rows,
        fdr_threshold=pvalue_threshold,
    ) if pathway_layer_results or msea_rows else {}
    if pathway_input_tables:
        (
            intersection_pathway_matrix,
            intersection_pathway_selection,
            intersection_pathway_members,
        ) = build_multiomics_pathway_result_intersection_tables(
            pathway_input_tables,
            dataset_label_by_file=pathway_dataset_label_by_file,
            intersection_mode=intersection_mode,
            intersection_basis=pathway_intersection_basis,
            min_support_count=intersection_min_datasets,
            required_datasets=pathway_intersection_required_datasets,
            pvalue_threshold=pvalue_threshold,
        )

    paths = {
        'standardized_results': os.path.join(output_dir, f'{prefix}_standardized_results.csv'),
        'integrated_candidates': os.path.join(output_dir, f'{prefix}_integrated_candidates.csv'),
        'evidence_matrix': os.path.join(output_dir, f'{prefix}_evidence_matrix.csv'),
        'intersection_evidence_matrix': os.path.join(output_dir, f'{prefix}_feature_intersection_direction_matrix.csv'),
        'intersection_feature_selection': os.path.join(output_dir, f'{prefix}_feature_intersection_selection.csv'),
        'intersection_feature_members': os.path.join(output_dir, f'{prefix}_feature_intersection_members.csv'),
        'omics_summary': os.path.join(output_dir, f'{prefix}_omics_summary.csv'),
        'candidate_followup': os.path.join(output_dir, f'{prefix}_candidate_followup_table.csv'),
        'pathway_ready_features': os.path.join(output_dir, f'{prefix}_pathway_ready_features.csv'),
        'pathway_ranked_genes': os.path.join(output_dir, f'{prefix}_pathway_ranked_genes.csv'),
        'pathway_ranked_genes_rnk': os.path.join(output_dir, f'{prefix}_pathway_ranked_genes.rnk'),
        'common_mechanism_table': os.path.join(output_dir, f'{prefix}_common_mechanism_table.csv'),
        'pathway_evidence_matrix': os.path.join(output_dir, f'{prefix}_pathway_evidence_matrix.csv'),
        'intersection_pathway_matrix': os.path.join(output_dir, f'{prefix}_pathway_intersection_direction_matrix.csv'),
        'intersection_pathway_selection': os.path.join(output_dir, f'{prefix}_pathway_intersection_selection.csv'),
        'intersection_pathway_members': os.path.join(output_dir, f'{prefix}_pathway_intersection_members.csv'),
        'pathway_priority': os.path.join(output_dir, f'{prefix}_pathway_priority.csv'),
        'pathway_correlation_pairs': os.path.join(output_dir, f'{prefix}_pathway_correlation_pairs.csv'),
        'metabolite_pathway_mapping': os.path.join(output_dir, f'{prefix}_metabolite_pathway_mapping.csv'),
        'metabolite_pathway_query_audit': os.path.join(output_dir, f'{prefix}_metabolite_pathway_query_audit.csv'),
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
    result_analysis_path_names = {
        'pairwise_statistics': 'feature_pairwise_statistics',
        'formal_tests': 'cross_omics_formal_tests',
        'four_state_matrix': 'feature_four_state_matrix',
        'state_flow_long': 'feature_four_state_flow_long',
        'forest_plot_ready': 'feature_forest_plot_ready',
    }
    for result_key, file_stem in result_analysis_path_names.items():
        paths[result_key] = os.path.join(output_dir, f'{prefix}_{file_stem}.csv')
    for result_key in (
        'pathway_long_results', 'pathway_overlap_intersections',
        'pathway_set_sizes', 'pathway_overlap_tests',
        'pathway_omics_enrichment_matrix', 'multiomics_pathway_summary',
        'pathway_combined_tests', 'pathway_similarity_edges',
    ):
        if pathway_result_analysis:
            paths[result_key] = os.path.join(output_dir, f'{prefix}_{result_key}.csv')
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
        pathway_evidence_matrix=pathway_evidence_matrix,
        pathway_priority=pathway_priority,
        pathway_correlation_pairs=pathway_correlation_pairs,
        intersection_evidence_matrix=intersection_evidence_matrix,
        intersection_pathway_matrix=intersection_pathway_matrix,
    )

    standardized_df.to_csv(paths['standardized_results'], index=False, encoding='utf-8-sig')
    integrated_df.to_csv(paths['integrated_candidates'], index=False, encoding='utf-8-sig')
    evidence_matrix.to_csv(paths['evidence_matrix'], index=False, encoding='utf-8-sig')
    intersection_evidence_matrix.to_csv(
        paths['intersection_evidence_matrix'], index=False, encoding='utf-8-sig'
    )
    intersection_feature_selection.to_csv(
        paths['intersection_feature_selection'], index=False, encoding='utf-8-sig'
    )
    intersection_feature_members.to_csv(
        paths['intersection_feature_members'], index=False, encoding='utf-8-sig'
    )
    omics_summary.to_csv(paths['omics_summary'], index=False, encoding='utf-8-sig')
    candidate_followup.to_csv(paths['candidate_followup'], index=False, encoding='utf-8-sig')
    pathway_ready_features.to_csv(paths['pathway_ready_features'], index=False, encoding='utf-8-sig')
    pathway_ranked_genes.to_csv(paths['pathway_ranked_genes'], index=False, encoding='utf-8-sig')
    common_mechanism_table.to_csv(paths['common_mechanism_table'], index=False, encoding='utf-8-sig')
    pathway_evidence_matrix.to_csv(paths['pathway_evidence_matrix'], index=False, encoding='utf-8-sig')
    intersection_pathway_matrix.to_csv(
        paths['intersection_pathway_matrix'], index=False, encoding='utf-8-sig'
    )
    intersection_pathway_selection.to_csv(
        paths['intersection_pathway_selection'], index=False, encoding='utf-8-sig'
    )
    intersection_pathway_members.to_csv(
        paths['intersection_pathway_members'], index=False, encoding='utf-8-sig'
    )
    pathway_priority.to_csv(paths['pathway_priority'], index=False, encoding='utf-8-sig')
    pathway_correlation_pairs.to_csv(paths['pathway_correlation_pairs'], index=False, encoding='utf-8-sig')
    metabolite_pathway_mapping.to_csv(paths['metabolite_pathway_mapping'], index=False, encoding='utf-8-sig')
    metabolite_pathway_audit.to_csv(paths['metabolite_pathway_query_audit'], index=False, encoding='utf-8-sig')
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
    for result_key in result_analysis_path_names:
        feature_result_analysis.get(result_key, pd.DataFrame()).to_csv(
            paths[result_key], index=False, encoding='utf-8-sig'
        )
    for result_key, table in pathway_result_analysis.items():
        if result_key in paths and isinstance(table, pd.DataFrame):
            table.to_csv(paths[result_key], index=False, encoding='utf-8-sig')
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
        metabolite_pathway_mapping=metabolite_pathway_mapping,
        metabolite_pathway_query_audit=metabolite_pathway_audit,
    )
    with open(paths['method_notes'], 'w', encoding='utf-8') as f:
        f.write(
            'Multi-Omics Integration Method Notes\n'
            '===================================\n\n'
            'Inputs are transcriptome, proteome, metabolome, or generic differential-result tables.\n'
            'The software standardizes feature, omics_type, log2fc, pvalue, and FDR/padj columns using column-name aliases.\n'
        'Candidate status is assigned when a feature passes the p/FDR threshold and log2FC threshold, or when the input table already marks it as regulated; metabolome rows with VIP also require VIP>=1.\n'
        'Integrated priority is based on the number of candidate omics layers, the number of significant omics layers, direction consistency, effect size, and p/FDR evidence.\n'
        'The evidence matrix provides one wide row per integrated feature with per-layer log2FC, p/FDR, direction, candidate, and significance flags.\n'
        f'The dataset-intersection matrices use mode={intersection_mode}, feature basis={intersection_basis}, pathway basis={pathway_intersection_basis}, and minimum datasets={intersection_min_datasets or "not applicable"}.\n'
        'Dataset labels are independent from omics_type, so multiple comparisons or files from the same omics layer remain separate heatmap columns.\n'
        'Pathway direction uses GSEA NES when independent pathway result files are supplied; otherwise it is the mean log2FC of unique mapped member features and is labeled accordingly.\n'
        'The candidate follow-up table records the recommended next plots, required input files, interpretation question, and caution for each candidate.\n'
        'The common mechanism table is the primary import-ready pathway/mechanism table; one row links a candidate feature to a pathway with omics support, VIP, p/FDR, log2FC, and network columns.\n'
        'The pathway evidence matrix, pathway priority table, and pathway correlation-pair table are one-pathway-per-row or one-pathway-per-pair derivatives for the same three multi-omics chart styles used at feature level.\n'
        'Raw pathway evidence combines unique candidate count, significant count, and network evidence; heatmap/correlation values are normalized to 0-100 percentiles within each omics layer.\n'
        'Pathway correlation applies Pearson correlation to those within-omics percentile ranks across common pathways and is not a sample-level pathway activity correlation.\n'
        'Significant/candidate metabolites are automatically resolved from local annotations first, then by exact-name KEGG Compound and Compound-to-pathway REST queries; every attempt is written to the pathway query audit.\n'
        'KEGG REST calls use only the Python standard library, are limited to fewer than three requests per second, and are intended for academic research use under the KEGG API terms.\n'
        'KEGG pathway IDs are canonicalized before deduplication and ranking, so kegg:04010, kegg:ko04010, kegg:hsa04010, kegg:map04010, and pathway:04010 are all treated as kegg:04010.\n'
        'KEGG Orthology identifiers such as K03156 are member identifiers, not pathway identifiers; in K03156-ko04010 annotations only ko04010 is used for pathway ranking.\n'
        'The ID mapping template is user-editable and should be filled before claiming exact protein/metabolite/gene equivalence.\n'
        'Metabolite mappings are annotation-only: measured metabolite/lipid feature keys remain distinct even when multiple rows share a generic HMDB or KEGG Compound target.\n'
        'The pathway-ready feature table and ranked-gene RNK file prepare GO/KEGG/GSEA follow-up without running enrichment automatically.\n'
        'The figure plan records which result file supports each downstream plot and what question that plot answers.\n'
        'The UpSet-style intersection table records exact set signatures and intersection sizes for cases where more than three candidate sets are useful.\n'
        'The correlation-pair table records pairwise log2FC values for features observed in at least two omics layers, so Omics Correlation Plot can inspect direction concordance and effect-size agreement.\n'
        'Feature overlap is formally tested with a one-sided Fisher exact test, effect concordance with Spearman correlation, and significant-feature direction concordance with a one-sided binomial test.\n'
        'Cross-omics feature test p-values are adjusted both within test family and globally across the exported formal-test table.\n'
        'The four-state table explicitly separates up_significant, down_significant, up_nonsignificant, and down_nonsignificant; missing and exact-zero effects remain explicit rather than being forced into a direction.\n'
        'When independent pathway result files are supplied, pathway overlap uses Fisher testing and pathway p-values are combined with Fisher and signed Stouffer methods, followed by multiple-testing correction.\n'
        'Automatic metabolite pathway lookup does not assert metabolite-to-gene equivalence. Use a curated mapping table when an exact protein/metabolite/gene relationship is required.\n'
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
        'common_mechanism_table': common_mechanism_table,
        'pathway_evidence_matrix': pathway_evidence_matrix,
        'intersection_evidence_matrix': intersection_evidence_matrix,
        'intersection_feature_selection': intersection_feature_selection,
        'intersection_feature_members': intersection_feature_members,
        'intersection_pathway_matrix': intersection_pathway_matrix,
        'intersection_pathway_selection': intersection_pathway_selection,
        'intersection_pathway_members': intersection_pathway_members,
        'pathway_priority': pathway_priority,
        'pathway_correlation_pairs': pathway_correlation_pairs,
        'metabolite_pathway_mapping': metabolite_pathway_mapping,
        'metabolite_pathway_query_audit': metabolite_pathway_audit,
        'pathway_ready_features': pathway_ready_features,
        'pathway_ranked_genes': pathway_ranked_genes,
        'feature_result_analysis': feature_result_analysis,
        'pathway_result_analysis': pathway_result_analysis,
        'top_candidates': integrated_df.head(20).copy(),
    }


def integrate_multi_dataset_intersection_files(
        file_paths, output_dir, prefix='multi_dataset_intersection', *,
        pvalue_threshold=0.05, significance_col='auto',
        significance_operator='<=', log2fc_threshold=0.0,
        dataset_label_by_file=None, omics_type_by_file=None,
        intersection_mode='all', intersection_basis='significant',
        intersection_min_datasets=None, intersection_required_datasets=None):
    """Fast result-table-only path for cross-dataset gene intersections.

    This deliberately skips pathway mapping, candidate networks, enrichment,
    and the general multi-omics report bundle. It is used when the request is
    limited to UpSet/intersection heatmaps from already-computed differential
    result tables.
    """

    if isinstance(file_paths, str):
        file_paths = [path.strip() for path in file_paths.split(';') if path.strip()]
    file_paths = [str(path) for path in (file_paths or []) if str(path).strip()]
    if len(file_paths) < 2:
        raise ValueError('Dataset intersection requires at least two result files.')
    os.makedirs(output_dir, exist_ok=True)
    dataset_label_by_file = dataset_label_by_file or {}
    omics_type_by_file = omics_type_by_file or {}
    standardized_tables = []
    dataset_universe = []
    for file_path in file_paths:
        if not os.path.isfile(file_path):
            raise ValueError(f'Input file does not exist: {file_path}')
        frame = read_omics_result_table(file_path)
        standardized = standardize_omics_result_table(
            file_path,
            df=frame,
            omics_type=_mapping_value_for_file(omics_type_by_file, file_path),
            pvalue_threshold=pvalue_threshold,
            log2fc_threshold=log2fc_threshold,
            significance_col=significance_col,
            significance_operator=significance_operator,
        )
        standardized_tables.append(standardized)
        label = str(
            _mapping_value_for_file(dataset_label_by_file, file_path)
            or os.path.splitext(os.path.basename(file_path))[0]
        ).strip()
        if label and label not in dataset_universe:
            dataset_universe.append(label)
    standardized_df = (
        pd.concat(standardized_tables, ignore_index=True, sort=False)
        if standardized_tables else pd.DataFrame()
    )
    standardized_df = assign_multiomics_dataset_axes(
        standardized_df,
        dataset_label_by_file=dataset_label_by_file,
    )
    matrix, selection, members = build_multiomics_feature_intersection_tables(
        standardized_df,
        intersection_mode=intersection_mode,
        intersection_basis=intersection_basis,
        min_support_count=intersection_min_datasets,
        required_datasets=intersection_required_datasets,
        dataset_universe=dataset_universe,
    )
    paths = {
        'standardized_results': os.path.join(
            output_dir, f'{prefix}_standardized_results.csv'
        ),
        'intersection_evidence_matrix': os.path.join(
            output_dir, f'{prefix}_feature_intersection_direction_matrix.csv'
        ),
        'intersection_feature_selection': os.path.join(
            output_dir, f'{prefix}_feature_intersection_selection.csv'
        ),
        'intersection_feature_members': os.path.join(
            output_dir, f'{prefix}_feature_intersection_members.csv'
        ),
    }
    standardized_df.to_csv(paths['standardized_results'], index=False, encoding='utf-8-sig')
    matrix.to_csv(paths['intersection_evidence_matrix'], index=False, encoding='utf-8-sig')
    selection.to_csv(paths['intersection_feature_selection'], index=False, encoding='utf-8-sig')
    members.to_csv(paths['intersection_feature_members'], index=False, encoding='utf-8-sig')
    return {
        'files': paths,
        'standardized_rows': int(len(standardized_df)),
        'integrated_features': int(len(selection)),
        'intersection_evidence_matrix': matrix,
        'intersection_feature_selection': selection,
        'intersection_feature_members': members,
        'intersection_pathway_matrix': pd.DataFrame(),
    }
