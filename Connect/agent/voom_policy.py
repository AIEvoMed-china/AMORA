"""Method aliases and explicit voom requests shared by Agent entry points."""

import re


def normalize_voom_method(method):
    value = str(method or '').strip().lower().replace('-', '_')
    if value in {'voom', 'limma_voom', 'voom_limma', 'voom_r', 'r_voom'}:
        return 'voom'
    return method


def requests_voom(question):
    text = str(question or '').lower()
    for match in re.finditer(r'(?<![a-z0-9])(?:limma[-_ ]*)?voom(?:[-_ ]*(?:limma|r))?(?![a-z0-9])', text):
        prefix = text[max(0, match.start() - 30):match.start()]
        suffix = text[match.end():match.end() + 12]
        if re.search(r"(?:不要(?:使用|用)?|不用|不使用|别用|不选|无需|不做|不跑|不采用|而非|而不是|不是|without|not|don't use|do not use|instead of|rather than)\s*$", prefix):
            continue
        if re.match(r'\s*(?:不要用|不使用|不采用)', suffix):
            continue
        return True
    return False


def normalize_voom_plan(plan, question):
    if not isinstance(plan, dict):
        return plan
    explicit = requests_voom(question)
    for step in plan.get('steps') or []:
        if step.get('tool') not in {'run_pvalue_analysis', 'auto_analyze_dataset'}:
            continue
        args = step.setdefault('args', {})
        method = normalize_voom_method(args.get('test_method'))
        # Mixed omics can include raw RNA counts and normalized abundances.
        mixed_omics = bool(plan.get('native_multiomics_contract'))
        scale = str(args.get('data_scale') or '').lower()
        eligible = not mixed_omics or scale in {'raw_count', 'raw_counts', 'counts', 'count'}
        if (explicit and eligible) or method == 'voom':
            args['test_method'] = 'voom'
            # Preserve explicit scale settings so incompatible input is rejected.
            scale_keys = ('data_scale', 'expression_scale', 'scale', 'expression_data_type', 'is_log2')
            if not any(args.get(key) is not None for key in scale_keys):
                args['data_scale'] = 'raw_count'
            if mixed_omics:
                for profile in (plan.get('content_verified_profiles') or {}).values():
                    if profile.get('file_path') == args.get('file_path'):
                        profile['test_method'] = 'voom'
    return plan
