"""Keep independent differential analyses from overwriting one another."""
from copy import deepcopy
import re

def isolate_differential_outputs(plan):
    prepared = deepcopy(plan)
    steps = prepared.get('steps') or []
    analyses = [(i, s) for i, s in enumerate(steps, 1)
                if isinstance(s, dict) and s.get('tool') == 'run_pvalue_analysis']
    if len(analyses) < 2:
        return prepared
    seen = set()
    changes = []
    for i, step in analyses:
        args = step.setdefault('args', {})
        requested = str(args.get('output_subdir') or '').strip()
        # The tool sanitizes its directory name; compare the same kind of key.
        key = re.sub(r'[^\w.-]+', '_', requested).strip('_.').casefold()
        if not key or key in seen:
            label = re.sub(r'[^\w.-]+', '_', str(step.get('id') or 'analysis')).strip('_.') or 'analysis'
            resolved = f'de_{i:02d}_{label}'
            serial = 2
            while resolved.casefold() in seen:
                resolved = f'de_{i:02d}_{label}_{serial}'
                serial += 1
            args['output_subdir'] = resolved
            key = resolved.casefold()
            changes.append({'step_id': step.get('id'), 'requested': requested, 'resolved': resolved})
        seen.add(key)
    if changes:
        prepared['software_output_isolation'] = changes
    return prepared
