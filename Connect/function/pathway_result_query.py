"""Saved-result pathway queries. No statistical fitting or network access."""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd

from .result_table_query import infer_significance_ranking, query_result_frame, resolve_column
from .significance_policy import policy_from_question, select_rows

CATEGORY_ROOTS = {
    'immune_system': ('09151',),
    'immune_disease': ('09163',),
    'immune': ('09151', '09163'),
    'metabolism': ('09100',),
}
CATEGORY_LABELS = {'immune': '免疫（免疫系统及免疫疾病）', 'immune_system': '免疫系统',
                   'immune_disease': '免疫疾病', 'metabolism': '代谢', 'requested_categories_union': '去重合计'}


def infer_pathway_queries(question):
    text = str(question or '')
    if not re.search(r'通路|pathways?', text, re.I):
        return []
    collection = 'Reactome' if re.search(r'\bReactome\b', text, re.I) else (
        'GO' if re.search(r'\bGO\b', text, re.I) and not re.search(r'\bKEGG\b', text, re.I) else 'KEGG')
    method = 'ora' if re.search(r'\bORA\b|over.?representation|超几何', text, re.I) else 'gsea'
    common = {'user_request': text, 'collection': collection, 'method': method}
    specs = []
    ranking = infer_significance_ranking(text)
    if (ranking and ranking.get('top_n') is not None
            and re.search(r'基因|\bgenes?\b', text, re.I)
            and re.search(r'对应|所属|关联|associated|correspond|belong|membership|their\s+pathway', text, re.I)):
        specs.append({**common, 'operation': 'gene_membership', 'top_n': ranking['top_n']})
    if re.search(r'多少|数量|数目|统计|how\s+many|\bcount', text, re.I):
        categories = []
        if re.search(r'免疫|immun', text, re.I):
            categories.append('immune')
        if re.search(r'代谢|metaboli', text, re.I):
            categories.append('metabolism')
        if categories:
            specs.append({**common, 'operation': 'category_counts', 'categories': categories})
    return specs


def complete_pathway_query_plan(plan, question):
    """Idempotent execution-boundary recovery, including direct GUI plans."""
    from copy import deepcopy
    specs = infer_pathway_queries(question)
    if not isinstance(plan, dict) or not specs:
        return plan
    plan = deepcopy(plan)
    steps = plan.setdefault('steps', [])
    sources = [s for s in steps if s.get('tool') in (
        'auto_analyze_dataset', 'run_pvalue_analysis', 'run_pathway_enrichment')]
    if not sources and not any(s.get('tool') == 'query_pathway_results' for s in steps):
        return plan
    used = {s.get('id') for s in steps}
    for index, step in enumerate(sources, 1):
        if not step.get('id'):
            sid = f'pathway_query_source_{index}'
            while sid in used:
                sid += '_next'
            step['id'] = sid
            used.add(sid)
    requirements = []
    for spec in specs:
        existing = next((s for s in steps if s.get('tool') == 'query_pathway_results'
                         and (s.get('args') or {}).get('operation') == spec['operation']), None)
        if existing is None:
            sid = 'answer_' + spec['operation']
            while sid in used:
                sid += '_next'
            used.add(sid)
            existing = {'id': sid, 'tool': 'query_pathway_results',
                        'goal': '输出显著通路分类计数及逐项依据' if spec['operation'] == 'category_counts' else '输出前列基因及其逐项通路归属',
                        'args': {**spec, 'file_paths': [f'STEP_RESULT:{s["id"]}:result_files' for s in sources]},
                        'depends_on': [s['id'] for s in sources],
                        'expected_outputs': ['requested answer table, membership/category details, query audit'],
                        'on_error': 'continue_independent'}
            steps.append(existing)
        if not existing.get('id'):
            existing['id'] = 'answer_' + spec['operation']
        requirements.append({'step_id': existing['id'], 'operation': spec['operation']})
    plan['requested_result_queries'] = requirements
    return plan


def load_hierarchy(path=None):
    if path is None:
        from .resource_paths import resource_path
        path = resource_path('sql/hsa00001.json')
    path = Path(path)
    tree = json.loads(path.read_text(encoding='utf-8-sig'))
    index = {}

    def walk(node, context=()):
        name = str(node.get('name', ''))
        match = re.search(r'\[(PATH|BR):hsa(\d{5})\]', name)
        if match:
            kind, pid = match.groups()
            item = {'pathway_id': pid, 'resource_type': 'PATH' if kind == 'PATH' else 'BRITE',
                    'pathway_name': re.sub(r'^\d+\s+|\s*\[(?:PATH|BR):[^\]]+\]', '', name),
                    'category_ids': [n.split()[0] for n in context], 'category_names': list(context)}
            index.setdefault(pid, []).append(item)
            return  # Gene leaves are not classification nodes.
        for child in node.get('children') or []:
            walk(child, context + ((name,) if re.match(r'^09\d{3}\s', name) else ()))
    walk(tree)
    if not index:
        raise ValueError('KEGG hierarchy contains no pathway classifications.')
    return index, path


def _pid(value):
    text = str(value).strip()
    if re.fullmatch(r'\d{1,5}(?:\.0)?', text):
        return text.split('.')[0].zfill(5)
    other = re.search(r'GO:\d+|R-[A-Z]{3}-\d+|REACTOME_[A-Z0-9_]+', text)
    if other:
        return other[0]
    match = re.search(r'(?<!\d)(?:hsa|map)?(\d{5})(?!\d)', text)
    return match[1] if match else text


def _classification(pid, hierarchy):
    entries = hierarchy.get(pid, [])
    path_entries = [e for e in entries if e['resource_type'] == 'PATH']
    chosen = path_entries or entries
    return {'resource_type': 'PATH' if path_entries else ('BRITE' if entries else 'unclassified'),
            'full_pathway_name': chosen[0]['pathway_name'] if chosen else '',
            'category_ids': sorted({c for e in chosen for c in e['category_ids']}),
            'category_names': sorted({c for e in chosen for c in e['category_names']})}


def _unique_file(candidates, label):
    unique = {}
    for path in candidates:
        unique.setdefault(hashlib.sha256(Path(path).read_bytes()).hexdigest(), Path(path))
    if len(unique) != 1:
        raise ValueError(f'{label}: expected one unambiguous saved source, found {len(unique)}. Specify the source file or collection/method explicitly.')
    return next(iter(unique.values()))


def _table_candidates(paths, predicate):
    found = []
    for path in paths:
        if path.suffix.casefold() not in ('.csv', '.tsv', '.txt'):
            continue
        try:
            columns = pd.read_csv(path, sep='\t' if path.suffix.casefold() == '.tsv' else ',', nrows=0).columns
            if predicate(set(columns)):
                found.append(path)
        except (OSError, ValueError, pd.errors.ParserError):
            continue
    return found


def _read(path):
    return pd.read_csv(path, sep='\t' if path.suffix.casefold() == '.tsv' else ',')


def _select_enrichment(paths, args):
    candidates = _table_candidates(paths, lambda c: ('Term' in c or 'pathway_id' in c)
                                   and bool(c.intersection({'fdr', 'padj', 'p.adjust', 'pval', 'pvalue'})))
    # Full statistical tables take precedence over plotting/significant-only exports.
    full = [p for p in candidates if p.name in ('gsea_analysis_results.csv', 'ora_analysis_results.csv')]
    if full:
        candidates = full
    matching = []
    for path in candidates:
        frame = _read(path)
        if frame.empty and len(candidates) == 1:
            matching.append((path, frame))
            continue
        if 'analysis_method' in frame:
            frame = frame.loc[frame.analysis_method.astype(str).str.casefold() == args.get('method', 'gsea').casefold()]
        elif args.get('method', 'gsea') == 'gsea' and 'NES' not in frame:
            continue
        if 'collection' in frame:
            labels = frame.collection.astype(str).str.upper()
            selected_collection = args.get('collection', 'KEGG').upper()
            frame = frame.loc[labels.str.match(r'^GO(?:_|$)') if selected_collection == 'GO' else labels == selected_collection]
        if len(frame):
            matching.append((path, frame))
    selected = _unique_file([p for p, _ in matching], 'Enrichment result')
    return selected, next(f for p, f in matching if p == selected)


def _load_gmt(paths, collection):
    candidates = []
    for path in paths:
        if path.suffix.casefold() != '.gmt':
            continue
        with path.open(encoding='utf-8-sig') as handle:
            first = handle.readline().split('\t')[0]
        if collection.upper() == 'KEGG' and re.match(r'^(?:hsa|map)?\d{5}(?:\s|$)', first):
            candidates.append(path)
        elif collection.upper() == 'GO' and first.startswith('GO:'):
            candidates.append(path)
        elif collection.casefold() == 'reactome' and ('REACTOME' in first.upper() or 'REACTOME' in path.name.upper()):
            candidates.append(path)
    selected = _unique_file(candidates, 'Gene-set membership GMT')
    sets = {}
    with selected.open(encoding='utf-8-sig') as handle:
        for line in handle:
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) >= 3:
                sets[fields[0]] = set(fields[2:])
    return selected, sets


def _hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def query_pathway_results(paths, args, output_dir):
    """Export auditable saved-table answers. Missing input raises, never means zero."""
    args = dict(args)
    paths = list(dict.fromkeys(Path(p).resolve() for p in paths if Path(p).is_file()))
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    operation = args['operation']
    question = args.get('user_request', '')
    collection = args.setdefault('collection', 'KEGG')
    args.setdefault('method', 'gsea')
    hierarchy, hierarchy_path = load_hierarchy() if collection.upper() == 'KEGG' else ({}, None)
    enrichment_path, enrichment = _select_enrichment(paths, args)
    policy = args.get('significance_policy') or policy_from_question(question, scope='pathway', default_significant=True)
    significant, significance_audit = select_rows(enrichment, policy)
    # Fixed identity and method; never pool GSEA/ORA or GO/KEGG p-values.
    id_col = 'pathway_id' if 'pathway_id' in enrichment else 'Term'
    significant_ids = set(significant[id_col].map(_pid))
    audit = {'operation': operation, 'query': args, 'enrichment_source': str(enrichment_path),
             'enrichment_sha256': _hash(enrichment_path), 'enrichment_rows': len(enrichment),
             'significance': significance_audit, 'scientific_analysis_rerun': False,
             'method': args['method'], 'collection': collection,
             'unique_count_key': 'pathway_id (direction duplicates counted once)',
             'immune_definition': 'KEGG 09151 Immune system + 09163 Immune disease; separate subtotals included',
             'BRITE_policy': 'Listed separately; excluded from pathway category counts and PATH counts.'}
    if hierarchy_path:
        audit.update(hierarchy_source=str(hierarchy_path), hierarchy_sha256=_hash(hierarchy_path))
    files = []

    def save(frame, name):
        path = out / name
        frame.to_csv(path, index=False, encoding='utf-8-sig', float_format='%.17g')
        files.append(str(path))
        return path

    unmet = []
    threshold_stage = next((stage for stage in reversed(significance_audit.get('stages', [])) if stage.get('threshold') is not None), {})
    threshold_note = ('显著性筛选：' + str(significance_audit.get('effective_column') or significance_audit.get('effective_metric'))
                      + (f' {threshold_stage.get("operator", "<")} {threshold_stage["threshold"]}' if threshold_stage else '')
                      + '；' + str(significance_audit.get('selection_note') or ''))
    if significance_audit.get('fallback_used'):
        threshold_note += ' 已启用 BH → 原始 p → 全候选集的约定回退，详见审计；回退到全体时不得称全部显著。'
    if operation == 'category_counts':
        if not hierarchy:
            raise ValueError('Category counting needs a hierarchy for the selected collection; no keyword guessing or substitution with another collection was performed.')
        details = significant.copy()
        details['query_pathway_id'] = details[id_col].map(_pid)
        classes = [_classification(pid, hierarchy) for pid in details['query_pathway_id']]
        details['resource_type'] = [c['resource_type'] for c in classes]
        details['full_pathway_name'] = [c['full_pathway_name'] for c in classes]
        details['hierarchy_category_ids'] = [';'.join(c['category_ids']) for c in classes]
        categories = args.get('categories') or ['immune', 'metabolism']
        for category in list(dict.fromkeys(categories + (['immune_system', 'immune_disease'] if 'immune' in categories else []))):
            roots = args.get('category_roots', {}).get(category) or CATEGORY_ROOTS.get(category)
            if not roots:
                raise ValueError(f'Unknown category {category}; provide category_roots using hierarchy IDs.')
            details[category] = [c['resource_type'] == 'PATH' and bool(set(roots).intersection(c['category_ids'])) for c in classes]
        unknown = details.loc[details.resource_type == 'unclassified', 'query_pathway_id'].unique().tolist()
        if unknown:
            unmet.append({'goal': 'Classify every significant pathway', 'status': 'needs_input',
                          'reason': f'{len(unknown)} pathway IDs are absent from the selected hierarchy: {unknown}',
                          'reason_code': 'pathway_classification_missing'})
        union = details[categories].any(axis=1)
        rows = [{'category': category, 'unique_pathways': int(details.loc[details[category], 'query_pathway_id'].nunique())}
                for category in categories]
        for category in ('immune_system', 'immune_disease'):
            if category in details and category not in categories:
                rows.append({'category': category, 'unique_pathways': int(details.loc[details[category], 'query_pathway_id'].nunique())})
        union_count = int(details.loc[union, 'query_pathway_id'].nunique())
        rows.append({'category': 'requested_categories_union', 'unique_pathways': union_count})
        save(pd.DataFrame(rows), 'pathway_category_counts.csv')
        save(details.loc[union], 'requested_category_pathways.csv')
        save(details, 'significant_pathway_classification.csv')
        audit.update(category_counts=rows, unclassified_ids=unknown,
                     significant_unique_sets=int(details.query_pathway_id.nunique()),
                     significant_PATH=int(details.loc[details.resource_type == 'PATH', 'query_pathway_id'].nunique()),
                     significant_BRITE=int(details.loc[details.resource_type == 'BRITE', 'query_pathway_id'].nunique()))
        summary = '；'.join(f'{CATEGORY_LABELS.get(r["category"], r["category"])}：{r["unique_pathways"]}' for r in rows)
        message = f'{collection} {args["method"].upper()}：{summary}。按通路 ID 去重，BRITE 单列排除；分类和显著性口径见审计文件。'
    elif operation == 'gene_membership':
        de_candidates = _table_candidates(paths, lambda c: bool(c.intersection({'gene_name', 'gene', 'symbol'}))
                                         and bool(c.intersection({'padj', 'pvalue', 'p.adjust'})) and 'Term' not in c)
        canonical = [p for p in de_candidates if p.name == 'pvalue_result.csv']
        de_path = _unique_file(canonical or de_candidates, 'Full differential-expression result')
        de = _read(de_path)
        rank_args = infer_significance_ranking(question) or {'sort_by': [{'column': 'padj', 'ascending': True}],
            'significance_policy': policy_from_question(question, scope='gene', default_significant=True)}
        rank_args['top_n'] = int(args.get('top_n', rank_args.get('top_n', 10)))
        rank_args['columns'] = [resolve_column(de, 'gene_name')] + [resolve_column(de, c) for c in ('log2fc', 'pvalue', 'padj')
                               if any(str(x).casefold() == c for x in de.columns)]
        if not rank_args['columns']:
            rank_args.pop('columns')
        top, rank_audit = query_result_frame(de, rank_args)
        gene_col = resolve_column(top, 'gene_name')
        gmt_path, gene_sets = _load_gmt(paths, collection)
        summaries, memberships = [], []
        for rank, (_, row) in enumerate(top.iterrows(), 1):
            gene = str(row[gene_col])
            matched = []
            for term, genes in gene_sets.items():
                if gene not in genes:  # Exact token membership, not substring or leading-edge-only.
                    continue
                pid = _pid(term)
                info = _classification(pid, hierarchy)
                resource_type = info['resource_type'] if hierarchy else 'gene_set'
                item = {'rank': rank, 'gene_name': gene, 'pathway_id': pid,
                        'pathway_name': info['full_pathway_name'] or term,
                        'resource_type': resource_type, 'significant_in_enrichment': pid in significant_ids}
                matched.append(item)
                memberships.append(item)
            paths_only = [m for m in matched if m['resource_type'] in ('PATH', 'gene_set')]
            brites = [m for m in matched if m['resource_type'] == 'BRITE']
            summaries.append({'rank': rank, **row.to_dict(),
                'matched_PATH_count': len(paths_only), 'matched_BRITE_count': len(brites),
                'matched_significant_PATH_count': sum(m['significant_in_enrichment'] for m in paths_only),
                'pathways': '; '.join(f'{m["pathway_id"]} {m["pathway_name"]}' for m in paths_only),
                'BRITE_sets': '; '.join(f'{m["pathway_id"]} {m["pathway_name"]}' for m in brites),
                'mapping_status': 'matched' if matched else 'no_match_in_this_GMT'})
        result = pd.DataFrame(summaries, columns=list(dict.fromkeys(['rank'] + list(top.columns) + [
            'matched_PATH_count', 'matched_BRITE_count', 'matched_significant_PATH_count', 'pathways', 'BRITE_sets', 'mapping_status'])))
        save(result, 'top_genes_with_pathways.csv')
        save(pd.DataFrame(memberships, columns=['rank', 'gene_name', 'pathway_id', 'pathway_name', 'resource_type', 'significant_in_enrichment']), 'gene_pathway_membership_details.csv')
        audit.update(de_source=str(de_path), de_sha256=_hash(de_path), gene_ranking=rank_audit,
                     gmt_source=str(gmt_path), gmt_sha256=_hash(gmt_path),
                     requested_top_n=rank_args['top_n'], returned_genes=len(top),
                     match_rule='exact gene token in the actual analysis GMT; all members, not only leading edge',
                     membership_rows=len(memberships), unmapped_genes=[s[gene_col] for s in summaries if s['mapping_status'] != 'matched'])
        message = (f'已输出 {len(top)} 个基因及对应通路：' + ', '.join(top[gene_col].astype(str))
                   + '。全部归属与显著富集通路分别标注，BRITE 单列；无匹配表示本次 GMT 未收录该基因归属。')
    else:
        raise ValueError(f'Unknown pathway query operation: {operation}')
    message += '\n' + threshold_note
    if unmet:
        message = '仅完成已分类部分，计数为当前可核验的下界；尚缺分类信息。\n' + message
    audit_path = out / f'{operation}_query_audit.json'
    audit_path.write_text(json.dumps(audit, ensure_ascii=False, indent=2, default=str), encoding='utf-8')
    files.append(str(audit_path))
    answer_path = out / f'{operation}_answer.txt'
    answer_path.write_text(message + '\n\n' + ('\n'.join(files)), encoding='utf-8')
    files.append(str(answer_path))
    return {'status': 'partially_completed' if unmet else 'completed', 'message': message,
            'files': files, 'data': audit, 'unmet_items': unmet,
            'answer_operation': operation, 'answer_verified': not unmet,
            'state_updates': {'last_pathway_query_files': files}}
