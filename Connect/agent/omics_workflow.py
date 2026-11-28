"""Content-verified multi-omics planning and source-supported annotation.

This module prepares metadata only. All differential tests, enrichment and
integration are delegated to the existing native AMORA tools.
"""
from __future__ import annotations
from pathlib import Path
from collections import defaultdict
from copy import deepcopy
import hashlib
import json
import re
import numpy as np
import pandas as pd

LAYERS = ('transcriptome', 'proteome', 'metabolome')
REVISION = 'multiomics-content-contract-20261029-r1'


def read_table(path, nrows=None):
    path = Path(path)
    if path.suffix.lower() in ('.xlsx', '.xlxs'):
        return pd.read_excel(path, nrows=nrows)
    with path.open('r', encoding='utf-8-sig', errors='replace') as f:
        header = f.readline()
    sep = '\t' if header.count('\t') > header.count(',') else ','
    return pd.read_csv(path, sep=sep, nrows=nrows)


def _layer(path, frame):
    if 'omics_type' in frame and len(frame):
        value = str(frame.omics_type.iloc[0]).casefold()
        if value in LAYERS:
            return value
    text = str(path).casefold()
    for layer, tokens in [('metabolome', ('metabolome', 'metabolite')), ('proteome', ('proteome', 'protein')), ('transcriptome', ('transcriptome', 'rna_seq', 'rnaseq'))]:
        if any(token in text for token in tokens):
            return layer
    col = next((c for c in ('Index', 'gene_id', 'gene_name', 'protein_id', 'metabolite_id') if c in frame), None)
    values = frame[col].dropna().astype(str).head(100) if col else pd.Series(dtype=str)
    if len(values) and values.str.match(r'^ENS[A-Z]*G\d+').mean() > .8:
        return 'transcriptome'
    if len(values) and values.str.match(r'^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9](?:[A-Z0-9]{4})?)(?:-\d+)?$').mean() > .8:
        return 'proteome'
    if len(values) and values.str.match(r'^(?:(?:ME|MAD)[A-Z]{0,4}\d{3,}|HMDB\d+|C\d{5})').mean() > .8:
        return 'metabolome'
    return ''


def _groups(columns):
    groups = defaultdict(list)
    for column in columns:
        match = re.fullmatch(r'(.+?)[-_](\d+)', str(column))
        if match:
            groups[match.group(1)].append(str(column))
    return dict(groups)


def _body(question):
    return '\n'.join(re.sub(r'^\s*File:\s*.*?\.(?:csv|tsv|xlsx|xls)\s*', '', line, flags=re.I) for line in str(question).splitlines()).strip()


def build_multiomics_plan(question, input_files, user_params=None):
    """Return None for unrelated requests; never infer a missing contrast."""
    body = _body(question)
    if not (re.search(r'多组学|multi.?omics', body, re.I) and re.search(r'差异|differential', body, re.I) and re.search(r'富集|enrich', body, re.I)):
        return None
    if re.search(r'(?:不要|不做|无需|跳过|仅做|只做).{0,8}(?:富集|差异|整合)', body):
        return None
    if re.search(r'padj|pvalue|FDR|log2fc|阈值|配对|paired|批次|batch|协变量|covariate|Reactome|(?<![A-Za-z])GO(?![A-Za-z])', body, re.I):
        return None
    user_params = dict(user_params or {})
    files = list(dict.fromkeys(str(p) for p in (input_files or []) if Path(str(p)).is_file()))
    if not files:
        files = [m.group(1).strip() for m in re.finditer(r'^\s*File:\s*(.+?\.(?:csv|tsv|xls|xlsx))', str(question), re.I | re.M) if Path(m.group(1).strip()).is_file()]
    profiles = {}
    for path in files:
        frame = read_table(path)
        layer = _layer(path, frame)
        if layer not in LAYERS:
            continue
        if layer in profiles:
            return None  # Multiple contrasts/datasets require the general planner.
        id_col = next((c for c in ('Index', 'gene_id', 'protein_id', 'metabolite_id', 'gene_name') if c in frame), None)
        groups = _groups(frame.columns)
        mentioned = [g for g in groups if re.search(r'(?<![A-Za-z0-9_-])' + re.escape(g) + r'(?![A-Za-z0-9_-])', body, re.I)]
        if not id_col or len(mentioned) != 2:
            return None
        control = next((g for g in mentioned if re.search(r'ctrl|control|对照', g, re.I)), mentioned[0])
        test = next(g for g in mentioned if g != control)
        chosen = {control: groups[control], test: groups[test]}
        values = frame[chosen[control] + chosen[test]].apply(pd.to_numeric, errors='raise').to_numpy(float)
        finite = values[np.isfinite(values)]
        if not len(finite) or not frame[id_col].is_unique:
            raise ValueError('The full matrix must contain finite measurements and unique measured-feature IDs.')
        integer_ratio = float(np.isclose(finite, np.round(finite), rtol=0, atol=1e-8).mean())
        requested_scale = user_params.get('data_scale')
        explicit_log = bool(re.search(r'(?:已经|已|already).{0,12}log2|log2.{0,8}(?:数据|transformed)', body, re.I))
        if requested_scale:
            scale = requested_scale
        elif explicit_log:
            scale = 'log2'
        elif layer == 'transcriptome' and integer_ratio > .999 and finite.min() >= 0:
            scale = 'raw_count'
        elif finite.min() < 0:
            scale = 'log2'
        elif finite.max() > 100:
            scale = 'normalized_unlogged'
        else:
            # A low-range matrix alone cannot establish whether it was logged.
            return None
        method = user_params.get('test_method')
        if not method:
            method = 'pydeseq2' if scale == 'raw_count' else 'limma'
            for pattern, explicit_method in [(r'Welch', 'welch_ttest'), (r't.?test|t检验', 'ttest_ind'), (r'Mann.?Whitney|秩和', 'mannwhitneyu'), (r'limma', 'limma')]:
                if re.search(pattern, body, re.I):
                    method = explicit_method
                    break
        profiles[layer] = {'file_path': path, 'gene_col': id_col, 'conditions': chosen, 'control_group': control, 'test_group': test, 'test_method': method, 'data_scale': scale, 'is_log2': scale == 'log2', 'evidence': {'matrix_rows': len(frame), 'sample_columns': chosen[control] + chosen[test], 'minimum': float(finite.min()), 'maximum': float(finite.max()), 'integer_ratio': integer_ratio, 'scale_source': 'explicit user parameter/request' if requested_scale or explicit_log else 'full numeric matrix; nonnegative fractional high-range abundance is unlogged'}}
    if set(profiles) != set(LAYERS):
        return None
    contrasts = {(p['control_group'], p['test_group']) for p in profiles.values()}
    if len(contrasts) != 1:
        raise ValueError('The omics layers do not share the same explicitly requested contrast.')
    steps = [{'id': 'prepare_annotations', 'tool': 'prepare_multiomics_annotations', 'goal': 'Discover and audit source-supported ID and pathway annotations', 'depends_on': [], 'args': {'operation': 'prepare', 'file_paths': [profiles[x]['file_path'] for x in LAYERS], 'omics_types': list(LAYERS)}}]
    for layer in LAYERS:
        args = {k: v for k, v in profiles[layer].items() if k != 'evidence'}
        args.update({'p_adjust_method': user_params.get('p_adjust_method', 'BH'), 'lfc_shrinkage': 'none', 'run_pca': True, 'pca_required': True, 'pca_transform': 'log2p1' if args['data_scale'] != 'log2' else 'none', 'pca_show_labels': True, 'pca_show_ellipse': False, 'pca_export_formats': ['png', 'pdf'], 'write_xlsx': False, 'output_subdir': layer + '_DA'})
        steps.append({'id': layer + '_da', 'tool': 'run_pvalue_analysis', 'goal': 'Calculate all features from the original full ' + layer + ' matrix', 'depends_on': [], 'args': args})
    steps.append({'id': 'attach_annotations', 'tool': 'prepare_multiomics_annotations', 'goal': 'Attach audited IDs/pathways to fresh complete results without changing statistics', 'depends_on': ['prepare_annotations'] + [x + '_da' for x in LAYERS], 'args': {'operation': 'attach_results', 'file_paths': [f'STEP_RESULT:{x}_da:last_pvalue_result' for x in LAYERS], 'omics_types': list(LAYERS), 'annotation_manifest': 'STEP_RESULT:prepare_annotations:last_omics_annotation_manifest'}})
    fdr = float(user_params.get('pvalue_threshold', .05))
    fc = float(user_params.get('log2fc_threshold', 1))
    for layer in LAYERS[:2]:
        steps.append({'id': layer + '_gsea', 'tool': 'run_pathway_enrichment', 'goal': layer + ' complete-ranked KEGG GSEA', 'depends_on': ['attach_annotations'], 'args': {'file_path': f'STEP_RESULT:attach_annotations:last_{layer}_annotated_result', 'gene_col': 'gene_name', 'rank_col': 'log2fc', 'gmt_file': f'STEP_RESULT:prepare_annotations:last_{layer}_gmt', 'mapping_file': f'STEP_RESULT:prepare_annotations:last_{layer}_mapping', 'method': 'gsea', 'input_role': 'full_de_result', 'species': 'Human', 'min_size': 15, 'max_size': 500, 'permutation_num': 1000, 'seed': 42, 'fdr_threshold': fdr, 'plot_types': ['bubble', 'ridge'], 'top_n': 15, 'output_subdir': layer + '_KEGG_GSEA'}})
    steps.append({'id': 'metabolome_msea', 'tool': 'run_metabolite_msea', 'goal': 'Compound-mapped MSEA with all measured mapped compounds as background', 'depends_on': ['attach_annotations'], 'args': {'file_path': 'STEP_RESULT:attach_annotations:last_metabolome_annotated_result', 'feature_col': 'gene_name', 'gene_col': 'gene_name', 'log2fc_col': 'log2fc', 'padj_col': 'padj', 'pvalue_col': 'pvalue', 'mapping_file': 'STEP_RESULT:prepare_annotations:last_metabolome_mapping', 'gmt_file': 'STEP_RESULT:prepare_annotations:last_metabolome_gmt', 'auto_query_names': False, 'padj_threshold': fdr, 'abs_log2fc_threshold': fc, 'direction': 'all', 'species': 'Human', 'min_size': 3, 'max_size': 500, 'fdr_threshold': fdr, 'output_subdir': 'metabolome_MSEA'}})
    steps.append({'id': 'metabolome_gsea', 'tool': 'run_pathway_enrichment', 'goal': 'Complete-ranked metabolite KEGG GSEA', 'depends_on': ['metabolome_msea'], 'args': {'file_path': 'STEP_RESULT:metabolome_msea:last_metabolite_msea_mapped_statistics', 'gene_col': 'compound_id', 'rank_col': 'log2fc', 'gmt_file': 'STEP_RESULT:prepare_annotations:last_metabolome_gmt', 'method': 'gsea', 'input_role': 'full_de_result', 'species': 'Human', 'min_size': 3, 'max_size': 500, 'permutation_num': 1000, 'seed': 42, 'fdr_threshold': fdr, 'plot_types': ['bubble', 'ridge'], 'top_n': 15, 'output_subdir': 'metabolome_KEGG_GSEA'}})
    steps.append({'id': 'integration', 'tool': 'integrate_multiomics_results', 'goal': 'Integrate correctly bound layers, curated IDs and actual pathway results', 'depends_on': [x + '_gsea' for x in LAYERS], 'args': {'file_paths': [f'STEP_RESULT:attach_annotations:last_{x}_annotated_result' for x in LAYERS], 'omics_types': list(LAYERS), 'dataset_labels': list(LAYERS), 'mapping_file': 'STEP_RESULT:prepare_annotations:last_omics_mixed_mapping', 'pathway_result_files': [f'STEP_RESULT:{x}_gsea:last_gsea_result' for x in LAYERS], 'pathway_omics_types': list(LAYERS), 'pathway_dataset_labels': list(LAYERS), 'species': 'Human', 'significance_col': 'padj', 'significance_operator': '<', 'pvalue_threshold': fdr, 'log2fc_threshold': fc, 'intersection_mode': 'at_least_k', 'intersection_basis': 'candidate', 'intersection_min_datasets': 2, 'generate_figures': True, 'multiomics_figure_formats': ['png', 'pdf'], 'max_network_features': 100}})
    return {'summary': 'Content-verified full-matrix multi-omics differential analysis, annotation, enrichment and integration', 'user_request': str(question), 'input_files': [profiles[x]['file_path'] for x in LAYERS], 'partial_execution_policy': 'best_effort', 'native_multiomics_contract': REVISION, 'content_verified_profiles': profiles, 'warnings': ['Unspecified statistical defaults: BH FDR<0.05 and |log2FC|>=1; full-ranked GSEA. Actual annotation coverage is audited, unmapped features are retained.'], 'steps': steps}


def resolve_step_references(value, resolver):
    if isinstance(value, dict):
        return {k: resolve_step_references(v, resolver) for k, v in value.items()}
    if isinstance(value, list):
        return [resolve_step_references(v, resolver) for v in value]
    if isinstance(value, str) and value.upper().startswith('STEP_RESULT:'):
        return resolver(value)
    return value


def _hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _symbol(value):
    value = str(value).strip()
    return bool(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', value)) and value not in {'nan', 'None', 'NA', '-', '--', ''} and not re.match(r'^ENS[A-Z]*G\d+', value)


def _annotation_candidates(paths):
    candidates = set()
    for path in paths:
        p = Path(path)
        # Stay within the submitted report and its directly adjacent reports.
        q = next((d / 'quantitation' for d in list(p.parents)[:3] if (d / 'quantitation').is_dir()), None)
        if q:
            candidates.update(q.glob('*.xls'))
            candidates.update(q.glob('*.csv'))
            dataset = q.parent.parent.parent
            for pattern in ('*/4.Quantification/*annotation*.xlsx', '*/6_expression/expression/*addAnno.xls'):
                candidates.update(dataset.glob(pattern))
    return sorted(candidates, key=str)


def prepare_annotations(args, state, log):
    if args.get('operation') == 'attach_results':
        return attach_results(args, state, log)
    paths = list(args['file_paths'])
    layers = list(args.get('omics_types') or LAYERS)
    root = Path(state['task_dir']) / '01_inputs/omics_annotations'
    root.mkdir(parents=True, exist_ok=True)
    raw = {layer: read_table(path) for layer, path in zip(layers, paths)}
    id_cols = {layer: next(c for c in ('Index', 'gene_id', 'protein_id', 'metabolite_id', 'gene_name') if c in frame) for layer, frame in raw.items()}
    ids = {layer: set(frame[id_cols[layer]].astype(str)) for layer, frame in raw.items()}
    candidates = _annotation_candidates(paths)
    maps = {layer: defaultdict(set) for layer in layers}
    source_records, abundance, descriptions, names = [], {}, {}, {}
    protein_gene_links = []
    for path in candidates:
        try:
            frame = read_table(path)
        except Exception as exc:
            log(f'Annotation candidate unreadable: {path.name}: {type(exc).__name__}')
            continue
        used = False
        for layer in layers:
            if layer == 'transcriptome':
                symbol_col = next((c for c in ('GeneName', 'gene_symbol', 'gene_name', 'Symbol') if c in frame), None)
                source_col = next((c for c in ('Index', 'gene_id', 'GeneID', 'gene_name') if c in frame), frame.columns[0])
            elif layer == 'proteome':
                symbol_col = next((c for c in ('Gene', 'gene_symbol', 'Symbol') if c in frame), None)
                source_col = next((c for c in ('Accession', 'Protein', 'protein_id', 'Index') if c in frame), frame.columns[0])
            else:
                symbol_col = next((c for c in ('CID', 'compound_id', 'kegg_compound') if c in frame), None)
                source_col = next((c for c in ('Index', 'metabolite_id', 'source_id') if c in frame), frame.columns[0])
            if symbol_col:
                for source, target in zip(frame[source_col].astype(str), frame[symbol_col].fillna('').astype(str)):
                    target = target.strip()
                    if source not in ids[layer]:
                        continue
                    valid = bool(re.fullmatch(r'C\d{5}', target)) if layer == 'metabolome' else _symbol(target)
                    if valid:
                        maps[layer][source].add(target)
                        used = True
                    elif layer == 'proteome' and re.fullmatch(r'ENS[A-Z]*G\d+', target):
                        protein_gene_links.append((source, target))
                        used = True
            if 'Index' in frame and 'KEGG_map' in frame:
                overlap = set(frame.Index.astype(str)) & ids[layer]
                if overlap:
                    abundance[layer] = frame
                    used = True
                    if layer == 'metabolome' and 'Compounds' in frame:
                        names.update(dict(zip(frame.Index.astype(str), frame.Compounds.fillna('').astype(str))))
        if used:
            source_records.append({'path': str(path), 'sha256': _hash(path)})
    for source, gene in protein_gene_links:
        if not maps['proteome'].get(source):
            for symbol in maps.get('transcriptome', {}).get(gene, set()):
                maps['proteome'][source].add(symbol)
    # Names are display-only; source enrichment tables are never used as a feature list.
    for path in paths:
        p = Path(path)
        q = next((d for d in list(p.parents)[:3] if (d / 'quantitation').is_dir()), None)
        if not q:
            continue
        for f in q.glob('*.4.significant_enrichment/*KEGG*'):
            try:
                frame = read_table(f)
                if {'KEGG_map', 'Description'}.issubset(frame):
                    descriptions.update({str(k)[-5:]: str(v) for k, v in zip(frame.KEGG_map, frame.Description)})
            except Exception:
                pass
    annotations, mapping_rows, audit = {}, [], []
    updates = {}
    files = []
    for layer in layers:
        source_ids = raw[layer][id_cols[layer]].astype(str)
        canonical = source_ids.map({k: next(iter(v)) for k, v in maps[layer].items() if len(v) == 1}).fillna('')
        annotation = pd.DataFrame({'source_id': source_ids, 'canonical_id': canonical, 'omics_type': layer, 'mapping_status': np.where(canonical.ne(''), 'mapped', 'unmapped_or_conflicting')})
        annotation['display_name'] = source_ids.map(names).fillna(source_ids) if layer == 'metabolome' else canonical.where(canonical.ne(''), source_ids)
        local_pathways = {}
        sets = defaultdict(set)
        af = abundance.get(layer)
        if af is not None:
            for row in af.itertuples(index=False):
                source = str(row.Index)
                if source not in ids[layer]:
                    continue
                terms = re.findall(r'(?:map|ko|hsa|mmu)?(\d{5})', str(row.KEGG_map))
                local_pathways[source] = ';'.join(f'map{pid}|{descriptions.get(pid, "KEGG " + pid)}' for pid in dict.fromkeys(terms))
                targets = maps[layer].get(source, set())
                if len(targets) == 1:
                    for pid in terms:
                        sets['map' + pid].add(next(iter(targets)))
        annotation['pathway'] = source_ids.map(local_pathways).fillna('')
        annotation_path = root / (layer + '_all_feature_annotation.csv')
        annotation.to_csv(annotation_path, index=False, encoding='utf-8-sig')
        annotations[layer] = str(annotation_path)
        relation = {'transcriptome': 'gene_id_to_symbol', 'proteome': 'protein_to_gene', 'metabolome': 'metabolite_to_compound'}[layer]
        mapping = annotation.loc[canonical.ne(''), ['source_id', 'canonical_id', 'display_name']].copy()
        mapping['mapping_type'] = relation
        mapping = mapping[['source_id', 'canonical_id', 'mapping_type', 'display_name']]
        mapping_path = root / (layer + '_ID_mapping.csv')
        mapping.to_csv(mapping_path, index=False, encoding='utf-8-sig')
        mapping_rows.append(mapping)
        gmt = root / (layer + '_source_supported_KEGG.gmt')
        gmt.write_text(''.join('\t'.join([pid, descriptions.get(pid[-5:], 'KEGG ' + pid[-5:])] + sorted(members)) + '\n' for pid, members in sorted(sets.items())), encoding='utf-8')
        updates['last_' + layer + '_mapping'] = str(mapping_path)
        updates['last_' + layer + '_gmt'] = str(gmt)
        audit.append({'omics_type': layer, 'total_features': len(annotation), 'mapped_features': len(mapping), 'unmapped_features': len(annotation) - len(mapping), 'unique_targets': int(mapping.canonical_id.nunique()), 'GMT_pathways': len(sets), 'conflicting_sources': sum(len(v) > 1 for v in maps[layer].values())})
        files += [str(annotation_path), str(mapping_path), str(gmt)]
        if mapping.empty or not sets:
            raise ValueError(f'No source-supported ID/pathway annotation found for {layer}; supply curated mapping/GMT files. No identifiers were invented.')
    mixed = root / 'mixed_ID_mapping.csv'
    pd.concat(mapping_rows, ignore_index=True).to_csv(mixed, index=False, encoding='utf-8-sig')
    audit_path = root / 'mapping_coverage.csv'
    pd.DataFrame(audit).to_csv(audit_path, index=False, encoding='utf-8-sig')
    manifest = root / 'annotation_manifest.json'
    manifest.write_text(json.dumps({'revision': REVISION, 'annotations': annotations, 'sources': source_records, 'input_files': [{'path': p, 'sha256': _hash(p)} for p in paths], 'coverage': audit, 'GMT_scope': 'existing report annotations; not a claim of a complete/current KEGG release'}, ensure_ascii=False, indent=2), encoding='utf-8')
    files += [str(mixed), str(audit_path), str(manifest)]
    updates.update({'last_omics_mixed_mapping': str(mixed), 'last_omics_annotation_manifest': str(manifest)})
    log('Source-supported annotation coverage: ' + json.dumps(audit, ensure_ascii=False))
    return {'message': 'Prepared source-supported ID and KEGG annotations for all three full matrices; unmapped measured features retained.', 'files': files, 'state_updates': updates}


def attach_results(args, state, log):
    manifest = json.loads(Path(args['annotation_manifest']).read_text(encoding='utf-8-sig'))
    root = Path(state['task_dir']) / '02_results/annotated_complete_results'
    root.mkdir(parents=True, exist_ok=True)
    files, updates, audit = [], {}, []
    for layer, path in zip(args.get('omics_types') or LAYERS, args['file_paths']):
        result = pd.read_csv(path, float_precision='round_trip')
        annotation = pd.read_csv(manifest['annotations'][layer], keep_default_na=False)
        id_col = next(c for c in ('gene_id', 'gene_name', 'geneid', 'Index') if c in result)
        source_ids = result[id_col].astype(str)
        lookup = annotation.set_index('source_id')
        if not lookup.index.is_unique or not source_ids.is_unique or not source_ids.isin(lookup.index).all():
            raise ValueError('Fresh results do not uniquely match the submitted measured-feature annotation: ' + layer)
        output = result.copy()
        canonical = source_ids.map(lookup.canonical_id).fillna('')
        output['original_analysis_id'] = source_ids
        output['feature_id'] = source_ids
        output['omics_type'] = layer
        output['canonical_id'] = canonical
        output['gene_name'] = canonical.where(canonical.ne(''), source_ids) if layer != 'metabolome' else source_ids
        output['protein_id' if layer == 'proteome' else 'metabolite_id' if layer == 'metabolome' else 'gene_id'] = source_ids
        output['pathway'] = source_ids.map(lookup.pathway).fillna('')
        if layer == 'metabolome':
            output['metabolite_name'] = source_ids
            output['original_label'] = source_ids.map(lookup.display_name).fillna(source_ids)
            output['kegg_compound'] = canonical
        for column in list(output):
            if column.casefold() in ('change_status', 'regulation', 'status', 'change'):
                output = output.rename(columns={column: 'native_export_' + column})
        dest = root / (layer + '_complete.csv')
        output.to_csv(dest, index=False, encoding='utf-8-sig')
        back = pd.read_csv(dest, float_precision='round_trip')
        for column in ('pvalue', 'padj', 'log2fc'):
            np.testing.assert_allclose(back[column], result[column], rtol=0, atol=0, equal_nan=True)
        audit.append({'omics_type': layer, 'rows': len(back), 'statistics_changed': False, 'source_result': path, 'output': str(dest)})
        files.append(str(dest))
        updates['last_' + layer + '_annotated_result'] = str(dest)
    audit_path = root / 'annotation_integrity.json'
    audit_path.write_text(json.dumps(audit, ensure_ascii=False, indent=2), encoding='utf-8')
    files.append(str(audit_path))
    return {'message': 'Annotated all fresh complete results; pvalue/padj/log2fc preserved exactly, no measured rows merged.', 'files': files, 'state_updates': updates}

def read_native_evidence_table(path):
    """Native wide evidence CSVs have a fixed first-row header, not prose."""
    if Path(path).suffix.casefold() != '.csv':
        return None
    columns = pd.read_csv(path, nrows=0).columns
    if {'feature_key', 'representative_feature'}.issubset(columns) and any(str(c).endswith(('_log2fc', '_NES', '_mean_log2fc')) for c in columns):
        return pd.read_csv(path, header=0, float_precision='round_trip')
    return None
