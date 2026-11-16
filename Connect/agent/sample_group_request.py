"""Bind explicitly requested group labels to literal sample-column prefixes."""
from __future__ import annotations

import re


def resolve_condition_group(value, conditions):
    """Resolve a group reference without renaming groups or guessing a contrast."""
    if value in conditions:
        return value
    folded = str(value).strip().casefold()
    matches = [name for name in conditions if str(name).strip().casefold() == folded]
    if len(matches) == 1:
        return matches[0]
    available = ', '.join(repr(name) for name in conditions)
    if matches:
        raise ValueError(
            f'Condition group {value!r} is ambiguous; use an exact group name. '
            f'Available condition groups: {available}.'
        )
    raise ValueError(
        f'Condition group {value!r} does not match any condition name. '
        f'Available condition groups: {available}.'
    )


def bind_requested_sample_groups(request, columns):
    text = str(request or '')
    # A file name is provenance, not an experimental-design instruction.
    text = re.sub(r'(?:[A-Za-z]:[\\/]|file:///)[^\r\n"\'<>]*?\.(?:csv|tsv|txt|xlsx|xlsm|xls|gmt)(?=$|[\s,;，；。\u4e00-\u9fff])', ' ', text, flags=re.I)
    text = re.sub(r'(?:[A-Za-z]:[\\/]|file:///)[^\s"\'<>]+', ' ', text)
    if re.search(r'(?:不要|不用|无需|不做|不)\s*(?:进行|做|执行)?\s*(?:对比|比较|差异分析)|\b(?:do\s+not|don\x27t|never)\s+(?:compare|contrast)\b', text, re.I):
        return None
    if not re.search(r'对比|比较|相比|差异|\b(?:compar\w*|versus|vs\.?|between|against|differential)\b', text, re.I):
        return None
    groups = {}
    for column in columns:
        label = re.sub(r'(?:[-_.\s]+(?:(?:rep(?:licate)?|sample|s)[-_.\s]*)?)?\d+$', '', str(column), flags=re.I).rstrip('-_. ')
        if not label or label == str(column) or label.isdigit():
            continue
        groups.setdefault(label, []).append(column)
    requested = {}
    positions = {}
    for label, samples in groups.items():
        pattern = r'(?<![a-z0-9_])' + re.escape(label) + r'(?![a-z0-9_])'
        matches = list(re.finditer(pattern, text, re.I))
        if not matches:
            continue
        # Do not turn an explicit exclusion into a requested contrast.
        if any(re.search(r'(?:不要|不用|排除|不含|exclude|excluding|without|not)\s*$', text[max(0, hit.start()-24):hit.start()], re.I) for hit in matches):
            continue
        requested[label] = samples
        positions[label] = matches[0].start()
    if len(requested) != 2:
        return None  # Missing labels or a multi-group request need a separate contract.
    left, right = sorted(requested, key=positions.get)
    between = text[positions[left]+len(left):positions[right]]
    directional = bool(re.search(r'\b(?:versus|vs\.?|against|compared\s+(?:to|with)|relative\s+to)\b|相比|相对于', between, re.I))
    controls = [name for name in requested if re.fullmatch(r'control|ctrl|normal|healthy|wildtype|wt|ref|baseline|vehicle|untreated|placebo|mock|dmso|对照|正常|健康', name, re.I)]
    control = right if directional else (controls[0] if len(controls) == 1 else right)
    test = next(name for name in requested if name != control)
    return {'conditions': requested, 'test_group': test, 'control_group': control,
            'source': 'explicit_user_group_labels_matched_to_sample_columns',
            'direction_source': 'explicit_ordered_contrast' if directional else 'control_label' if len(controls) == 1 else 'request_order_default',
            'sample_counts': {name: len(samples) for name, samples in requested.items()}}
