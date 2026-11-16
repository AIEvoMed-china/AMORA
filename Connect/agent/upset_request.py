"""Preserve explicit display parameters and unambiguous attachment ordering."""
from __future__ import annotations
import re
from pathlib import PurePath


def ordered_sources(paths, text):
    hit = re.search(r'(?:顺序固定为|顺序为|dataset_order\s*[:=])\s*\[?([^\n。；;\]]+)', text, re.I)
    if not hit:
        return list(paths), None
    raw_labels = [x.strip().strip('"\' ') for x in re.split(r'[,，、]', hit.group(1)) if x.strip()]
    # A Chinese comma is commonly used both inside the requested order and to
    # start the following clause, for example:
    # ``顺序固定为 31210、CPTAC、TCGA，同名文件不能重复绑定``.
    # Try the exact path-count prefix first so the trailing prose does not make
    # an otherwise unambiguous order disappear.
    label_groups = [raw_labels]
    if len(raw_labels) > len(paths):
        label_groups.insert(0, raw_labels[:len(paths)])

    def aliases(value):
        return {value.casefold(), re.sub(r'^gse', '', value.casefold())}

    for labels in label_groups:
        if len(labels) != len(paths) or len(set(labels)) != len(labels):
            continue
        matched = []
        for label in labels:
            candidates = [path for path in paths if any(aliases(label) & aliases(part)
                             for part in re.split(r'[/\\]', str(path))[:-1])]
            if len(candidates) != 1:
                matched = []
                break
            matched.append(candidates[0])
        if len(set(matched)) == len(paths):
            return matched, labels
    return list(paths), None


def plot_parameters(text):
    params = {}
    for key, conversion in {'top_n': int, 'dpi': int, 'figure_width': float,
                            'figure_height': float}.items():
        hit = re.search(r'\b' + key + r'\s*[:=]\s*([0-9]+(?:\.[0-9]+)?)', text, re.I)
        if hit:
            params[key] = conversion(hit.group(1))
    for key in ('case_mode', 'sort_by'):
        hit = re.search(r'\b' + key + r'\s*[:=]\s*["\']?([a-z_]+)', text, re.I)
        if hit:
            params[key] = hit.group(1).lower()
    hit = re.search(r'\bshow_counts\s*[:=]\s*(true|false)', text, re.I)
    if hit:
        params['show_counts'] = hit.group(1).lower() == 'true'
    hit = re.search(r'\bexport_formats\s*[:=]\s*\[([^\]]+)\]', text, re.I)
    if hit:
        params['export_formats'] = [s.strip().strip('"\'').lower() for s in re.split('[,，]', hit.group(1)) if s.strip()]
        if not params['export_formats'] or not set(params['export_formats']) <= {'png', 'pdf', 'svg'}:
            raise ValueError('Unsupported explicit UpSet export_formats.')
    hit = re.search(r'\btitle\s*[:=]\s*([^\n，；]+?)(?=,\s*\w+\s*=|[，；\n]|$)', text, re.I)
    if hit:
        params['title'] = hit.group(1).strip().strip('"\'')
    return params
