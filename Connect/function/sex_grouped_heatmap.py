"""Sex-aware sample metadata alignment and grouped expression heatmaps.

The important invariant in this module is that a sex label is attached to an
expression column only after an auditable sample-ID match.  Anonymous columns
are never paired to metadata by row position.  They require either an explicit
sample map or a high-confidence expression-fingerprint match.
"""

from __future__ import annotations

import csv
import io
import json
import math
import os
import re
import urllib.request
from collections import OrderedDict

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import pdist


SEX_ORDER = ("Male", "Female")
SEX_COLORS = {"Male": "#4C72B0", "Female": "#DD6B8A"}
_MISSING = {"", "na", "n/a", "nan", "none", "null", "not reported", "unknown"}


def normalize_sex(value):
    """Normalize common GEO/PDC sex encodings to Male/Female/Unknown."""

    token = str(value if value is not None else "").strip().casefold()
    token = re.sub(r"^(?:sex|gender)\s*:\s*", "", token).strip()
    if token in {"m", "male", "man", "masculine"}:
        return "Male"
    if token in {"f", "female", "woman", "feminine"}:
        return "Female"
    if token in _MISSING:
        return "Unknown"
    return "Unknown"


def _read_delimited_line(line, delimiter="\t"):
    return next(csv.reader([line.rstrip("\r\n")], delimiter=delimiter, quotechar='"'))


def read_geo_series_sex_metadata(file_path):
    """Read sample accessions, titles, and sex from a GEO series-matrix file."""

    accessions = []
    titles = []
    sex_raw = []
    sex_field = []

    with open(file_path, "r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        for raw_line in handle:
            if not raw_line.startswith("!Sample_"):
                if raw_line.startswith("!series_matrix_table_begin"):
                    break
                continue
            values = _read_delimited_line(raw_line, delimiter="\t")
            if not values:
                continue
            field = str(values[0]).lstrip("!").strip()
            cells = [str(value).strip() for value in values[1:]]
            if field.casefold() == "sample_geo_accession":
                accessions = cells
                if len(sex_raw) < len(accessions):
                    sex_raw.extend([""] * (len(accessions) - len(sex_raw)))
                    sex_field.extend([""] * (len(accessions) - len(sex_field)))
            elif field.casefold() == "sample_title":
                titles = cells
            elif field.casefold().startswith("sample_characteristics"):
                if len(sex_raw) < len(cells):
                    sex_raw.extend([""] * (len(cells) - len(sex_raw)))
                    sex_field.extend([""] * (len(cells) - len(sex_field)))
                for index, cell in enumerate(cells):
                    match = re.match(r"\s*(?:sex|gender)\s*:\s*(.*?)\s*$", cell, flags=re.I)
                    if match and not sex_raw[index]:
                        sex_raw[index] = match.group(1).strip()
                        sex_field[index] = field

    if not accessions:
        raise ValueError(
            f"GEO series matrix does not contain !Sample_geo_accession: {file_path}"
        )
    if len(titles) < len(accessions):
        titles.extend([""] * (len(accessions) - len(titles)))
    if len(sex_raw) < len(accessions):
        sex_raw.extend([""] * (len(accessions) - len(sex_raw)))
        sex_field.extend([""] * (len(accessions) - len(sex_field)))

    frame = pd.DataFrame({
        "sample_id": accessions,
        "sample_title": titles[:len(accessions)],
        "sex_raw": sex_raw[:len(accessions)],
        "sex": [normalize_sex(value) for value in sex_raw[:len(accessions)]],
        "metadata_field": sex_field[:len(accessions)],
        "metadata_source": os.path.abspath(file_path),
    })
    frame["metadata_row"] = np.arange(1, len(frame) + 1)
    return frame


def _read_table(file_path):
    extension = os.path.splitext(str(file_path))[1].casefold()
    if extension in {".xlsx", ".xls", ".xlsm"}:
        return pd.read_excel(file_path)
    separator = "\t" if extension in {".tsv", ".txt"} else ","
    return pd.read_csv(file_path, sep=separator, low_memory=False)


def _find_column(frame, requested=None, aliases=()):
    columns = list(frame.columns)
    lower = {str(column).strip().casefold(): column for column in columns}
    if requested:
        match = lower.get(str(requested).strip().casefold())
        if match is None:
            raise ValueError(f"Column not found: {requested}")
        return match
    for alias in aliases:
        match = lower.get(str(alias).strip().casefold())
        if match is not None:
            return match
    return None


def read_sex_metadata(file_path, sample_col=None, sex_col=None):
    """Read GEO series-matrix or generic CSV/TSV/Excel sample metadata."""

    is_geo_series = False
    with open(file_path, "r", encoding="utf-8-sig", errors="replace") as handle:
        for line_number, line in enumerate(handle):
            if line.startswith("!Sample_geo_accession") or line.startswith("!series_matrix_table_begin"):
                is_geo_series = True
                break
            if line_number >= 500:
                break
    if is_geo_series:
        return read_geo_series_sex_metadata(file_path)

    frame = _read_table(file_path)
    if frame.empty:
        raise ValueError(f"Sex metadata file is empty: {file_path}")
    sample_column = _find_column(
        frame,
        requested=sample_col,
        aliases=(
            "sample_id", "sample", "geo_accession", "gsm_id", "case_submitter_id",
            "case_id", "submitter_id", "title", "original_sample",
        ),
    )
    sex_column = _find_column(
        frame,
        requested=sex_col,
        aliases=("sex", "gender", "sex:ch1", "gender:ch1"),
    )
    if sample_column is None or sex_column is None:
        raise ValueError(
            "Metadata must contain a sample/case identifier and a sex/gender column. "
            f"Observed columns: {', '.join(map(str, frame.columns[:30]))}"
        )

    result = pd.DataFrame({
        "sample_id": frame[sample_column].astype(str).str.strip(),
        "sex_raw": frame[sex_column].astype(str).str.strip(),
    })
    result["sex"] = result["sex_raw"].map(normalize_sex)
    result["sample_title"] = ""
    title_col = _find_column(frame, aliases=("title", "sample_title"))
    if title_col is not None:
        result["sample_title"] = frame[title_col].astype(str).str.strip()
    result["metadata_field"] = str(sex_column)
    result["metadata_source"] = os.path.abspath(file_path)
    result["metadata_row"] = np.arange(1, len(result) + 1)
    return result


def fetch_pdc_sex_metadata(study_ids, endpoint="https://pdc.cancer.gov/graphql", timeout=60):
    """Fetch case-level sex metadata from the official NCI PDC GraphQL API."""

    if isinstance(study_ids, str):
        study_ids = [part.strip() for part in re.split(r"[,;|\s]+", study_ids) if part.strip()]
    study_ids = list(OrderedDict.fromkeys(str(item).strip() for item in study_ids if str(item).strip()))
    if not study_ids:
        raise ValueError("At least one PDC study ID is required.")

    rows = []
    for study_id in study_ids:
        query = (
            "query { clinicalPerStudy(pdc_study_id: \""
            + study_id
            + "\") { case_id case_submitter_id gender } }"
        )
        request = urllib.request.Request(
            endpoint,
            data=json.dumps({"query": query}).encode("utf-8"),
            headers={"Content-Type": "application/json", "User-Agent": "Gene2DiseaseTools/sex-heatmap"},
            method="POST",
        )
        with urllib.request.urlopen(request, timeout=timeout) as response:
            payload = json.loads(response.read().decode("utf-8"))
        if payload.get("errors"):
            raise ValueError(f"PDC GraphQL error for {study_id}: {payload['errors']}")
        for item in ((payload.get("data") or {}).get("clinicalPerStudy") or []):
            rows.append({
                "study_id": study_id,
                "case_id": str(item.get("case_id") or "").strip(),
                "sample_id": str(item.get("case_submitter_id") or "").strip(),
                "sample_title": "",
                "sex_raw": str(item.get("gender") or "").strip(),
                "sex": normalize_sex(item.get("gender")),
                "metadata_field": "gender",
                "metadata_source": endpoint,
            })
    if not rows:
        raise ValueError("PDC returned no clinical rows for the requested study IDs.")

    frame = pd.DataFrame(rows)
    conflicts = frame.groupby("sample_id")["sex"].nunique(dropna=False)
    conflicts = conflicts[conflicts > 1]
    if not conflicts.empty:
        raise ValueError(
            "PDC studies disagree on sex for case(s): " + ", ".join(conflicts.index[:20])
        )
    grouped = []
    for sample_id, subset in frame.groupby("sample_id", sort=False):
        first = subset.iloc[0].to_dict()
        first["study_id"] = ";".join(OrderedDict.fromkeys(subset["study_id"].astype(str)))
        grouped.append(first)
    result = pd.DataFrame(grouped)
    result["metadata_row"] = np.arange(1, len(result) + 1)
    return result


def _expression_matrix_from_frame(frame, gene_col=None):
    feature_col = _find_column(
        frame,
        requested=gene_col,
        aliases=("feature_name", "gene_name", "gene", "symbol", "gene_symbol", "feature_id", "id_ref"),
    )
    if feature_col is None:
        feature_col = frame.columns[0]
    excluded = {
        str(feature_col).casefold(), "source_row", "feature_id", "feature_name", "gene_name",
        "omics_type", "analysis_scope", "pvalue", "padj", "fdr", "log2fc",
    }
    numeric = {}
    for column in frame.columns:
        if str(column).strip().casefold() in excluded:
            continue
        values = pd.to_numeric(frame[column], errors="coerce")
        if values.notna().sum() >= max(2, int(len(frame) * 0.5)):
            numeric[column] = values
    if len(numeric) < 2:
        raise ValueError("Expression matrix must contain at least two numeric sample columns.")
    matrix = pd.DataFrame(numeric)
    matrix.index = frame[feature_col].astype(str).str.strip()
    matrix = matrix.loc[~matrix.index.isin(["", "nan", "None"])]
    if matrix.index.duplicated().any():
        matrix = matrix.groupby(level=0, sort=False).mean()
    return matrix


def _canonical_identifier(value):
    value = str(value or "").strip()
    token = re.search(r"(?:GSM\d+|C3[NL]-\d+|\b\d{2}LU\d+\b)", value, flags=re.I)
    if token:
        return token.group(0).upper()
    return re.sub(r"[^0-9A-Za-z]+", "", value).upper()


def _metadata_alias_lookup(metadata):
    lookup = {}
    alias_columns = [
        column for column in (
            "sample_id", "sample_title", "geo_accession", "gsm_id", "case_id",
            "case_submitter_id", "title", "original_sample",
        ) if column in metadata.columns
    ]
    for index, row in metadata.iterrows():
        for column in alias_columns:
            canonical = _canonical_identifier(row.get(column))
            if canonical:
                lookup.setdefault(canonical, []).append(index)
    return lookup


def _load_explicit_sample_map(sample_map_file):
    frame = _read_table(sample_map_file)
    expression_col = _find_column(
        frame,
        aliases=("expression_sample", "new_sample", "matrix_sample", "sample", "sample_column"),
    )
    metadata_col = _find_column(
        frame,
        aliases=("metadata_sample", "original_sample", "sample_id", "geo_accession", "case_submitter_id"),
    )
    if expression_col is None or metadata_col is None or expression_col == metadata_col:
        raise ValueError(
            "Sample map needs separate expression/new_sample and metadata/original_sample columns."
        )
    return pd.DataFrame({
        "expression_sample": frame[expression_col].astype(str).str.strip(),
        "metadata_sample": frame[metadata_col].astype(str).str.strip(),
    })


def _fingerprint_sample_map(expression, reference, min_correlation=0.995, min_margin=1e-4):
    common_features = expression.index.intersection(reference.index)
    if len(common_features) < 20:
        raise ValueError(
            "Expression-fingerprint matching needs at least 20 shared genes; "
            f"found {len(common_features)}."
        )
    left = expression.loc[common_features].apply(pd.to_numeric, errors="coerce")
    right = reference.loc[common_features].apply(pd.to_numeric, errors="coerce")
    variances = left.var(axis=1, skipna=True).fillna(0)
    selected = variances.sort_values(ascending=False).head(min(1000, len(variances))).index
    left = left.loc[selected].to_numpy(dtype=float)
    right = right.loc[selected].to_numpy(dtype=float)
    left = np.nan_to_num(left, nan=np.nanmedian(left, axis=1, keepdims=True))
    right = np.nan_to_num(right, nan=np.nanmedian(right, axis=1, keepdims=True))

    def standardize(values):
        values = values - np.mean(values, axis=0, keepdims=True)
        scale = np.linalg.norm(values, axis=0, keepdims=True)
        scale[scale == 0] = 1.0
        return values / scale

    correlations = standardize(left).T @ standardize(right)
    row_indices, col_indices = linear_sum_assignment(-correlations)
    assignments = dict(zip(row_indices.tolist(), col_indices.tolist()))
    rows = []
    for left_index, expression_sample in enumerate(expression.columns):
        if left_index not in assignments:
            rows.append({
                "expression_sample": str(expression_sample), "metadata_sample": "",
                "match_method": "expression_fingerprint", "match_score": np.nan,
                "match_margin": np.nan, "mapping_status": "unmatched",
            })
            continue
        right_index = assignments[left_index]
        score = float(correlations[left_index, right_index])
        alternatives = np.delete(correlations[left_index], right_index)
        second = float(np.max(alternatives)) if alternatives.size else -1.0
        margin = score - second
        status = "matched" if score >= min_correlation and margin >= min_margin else "low_confidence"
        rows.append({
            "expression_sample": str(expression_sample),
            "metadata_sample": str(reference.columns[right_index]),
            "match_method": "expression_fingerprint",
            "match_score": score,
            "match_margin": margin,
            "mapping_status": status,
        })
    return pd.DataFrame(rows)


def align_expression_samples_to_sex(
    expression,
    metadata,
    sample_map_file=None,
    reference_expression=None,
    min_correlation=0.995,
):
    """Return an auditable expression-column to sex mapping."""

    metadata = metadata.copy().reset_index(drop=True)
    metadata["sample_id"] = metadata["sample_id"].astype(str).str.strip()
    metadata_lookup = _metadata_alias_lookup(metadata)
    exact_metadata_lookup = {}
    for index, row in metadata.iterrows():
        for column in ("sample_id", "sample_title"):
            value = str(row.get(column) or "").strip().casefold()
            if value:
                exact_metadata_lookup.setdefault(value, []).append(index)

    if sample_map_file:
        mapping = _load_explicit_sample_map(sample_map_file)
        mapping["match_method"] = "explicit_sample_map"
        mapping["match_score"] = 1.0
        mapping["match_margin"] = np.nan
        mapping["mapping_status"] = "matched"
    else:
        direct_rows = []
        direct_complete = True
        for sample in expression.columns:
            sample_text = str(sample).strip()
            matches = exact_metadata_lookup.get(sample_text.casefold(), [])
            if len(matches) != 1:
                canonical = _canonical_identifier(sample_text)
                matches = metadata_lookup.get(canonical, [])
            if len(matches) == 1:
                direct_rows.append({
                    "expression_sample": sample_text,
                    "metadata_sample": str(metadata.loc[matches[0], "sample_id"]),
                    "match_method": "direct_identifier",
                    "match_score": 1.0,
                    "match_margin": np.nan,
                    "mapping_status": "matched",
                })
            else:
                direct_complete = False
                break
        if direct_complete:
            mapping = pd.DataFrame(direct_rows)
        elif reference_expression is not None:
            mapping = _fingerprint_sample_map(
                expression,
                reference_expression,
                min_correlation=float(min_correlation),
            )
        else:
            raise ValueError(
                "Expression sample names do not match metadata IDs. Anonymous samples require "
                "sample_map_file or reference_expression_file; row-order pairing is disabled."
            )

    if mapping["expression_sample"].duplicated().any():
        raise ValueError("Sample map contains duplicate expression sample names.")
    missing_expression = sorted(set(map(str, expression.columns)) - set(mapping["expression_sample"]))
    if missing_expression:
        raise ValueError(
            "Sample map does not cover expression columns: " + ", ".join(missing_expression[:20])
        )

    metadata_index = {}
    for index, row in metadata.iterrows():
        for value in (row.get("sample_id"), row.get("sample_title")):
            canonical = _canonical_identifier(value)
            if canonical:
                metadata_index.setdefault(canonical, []).append(index)

    mapped_rows = []
    for row in mapping.to_dict(orient="records"):
        metadata_sample_text = str(row.get("metadata_sample") or "").strip()
        indices = exact_metadata_lookup.get(metadata_sample_text.casefold(), [])
        if len(indices) != 1:
            canonical = _canonical_identifier(metadata_sample_text)
            indices = metadata_index.get(canonical, [])
        if len(indices) != 1:
            row.update({"sex": "Unknown", "sex_raw": "", "metadata_row": np.nan})
            row["mapping_status"] = "metadata_id_unmatched" if not indices else "metadata_id_ambiguous"
        else:
            meta = metadata.loc[indices[0]]
            row.update({
                "sex": meta.get("sex", "Unknown"),
                "sex_raw": meta.get("sex_raw", ""),
                "metadata_row": meta.get("metadata_row", indices[0] + 1),
                "metadata_source": meta.get("metadata_source", ""),
            })
        mapped_rows.append(row)
    audit = pd.DataFrame(mapped_rows)

    invalid = audit[audit["mapping_status"] != "matched"]
    if not invalid.empty:
        examples = ", ".join(
            f"{row.expression_sample} ({row.mapping_status})"
            for row in invalid.head(10).itertuples()
        )
        raise ValueError(
            "Sex mapping is incomplete or low-confidence; no heatmap was generated. " + examples
        )
    # A patient/case may legitimately contribute both tumor and adjacent-normal
    # expression samples.  Keep that one-to-many relationship and audit it
    # instead of incorrectly requiring unique case IDs.
    canonical_cases = audit["metadata_sample"].map(_canonical_identifier)
    audit["expression_samples_per_metadata_case"] = canonical_cases.map(
        canonical_cases.value_counts()
    ).astype(int)
    return audit


def _safe_linkage(values, method="average", metric="euclidean"):
    values = np.asarray(values, dtype=float)
    if values.ndim != 2 or values.shape[0] < 2:
        return None
    values = np.nan_to_num(values, nan=0.0, posinf=0.0, neginf=0.0)
    distances = pdist(values, metric=metric)
    if not distances.size or not np.all(np.isfinite(distances)):
        return None
    return linkage(distances, method=method, optimal_ordering=values.shape[0] <= 300)


def plot_sex_grouped_expression_heatmap(
    expression,
    mapping_audit,
    selected_genes=None,
    output_path=None,
    custom_title=None,
    row_cluster=True,
    cluster_method="average",
    cluster_metric="euclidean",
    sex_order=SEX_ORDER,
    zscore_limit=2.5,
    max_genes=None,
    show_row_labels=None,
    show_sample_labels=False,
    sex_colors=None,
):
    """Plot Male/Female blocks with hierarchical clustering inside each block."""

    expression = expression.copy()
    sex_order = [str(value).title() for value in sex_order]
    colors = dict(SEX_COLORS)
    if isinstance(sex_colors, dict):
        colors.update({str(key).title(): value for key, value in sex_colors.items()})

    selected_audit = mapping_audit[mapping_audit["sex"].isin(sex_order)].copy()
    present = [sex for sex in sex_order if (selected_audit["sex"] == sex).any()]
    if len(present) < 2:
        counts = selected_audit["sex"].value_counts().to_dict()
        raise ValueError(f"Both Male and Female samples are required; observed {counts}.")

    requested_gene_count = int(expression.shape[0])
    if selected_genes:
        requested = list(OrderedDict.fromkeys(str(gene).strip() for gene in selected_genes if str(gene).strip()))
        case_lookup = {str(index).casefold(): index for index in expression.index}
        matched = [case_lookup[gene.casefold()] for gene in requested if gene.casefold() in case_lookup]
        if not matched:
            raise ValueError("None of the requested genes were found in the expression matrix.")
        expression = expression.loc[matched]
        requested_gene_count = len(requested)
    gene_selection_method = "all_requested_genes"
    if max_genes not in (None, "") and len(expression) > int(max_genes):
        limit = max(2, int(max_genes))
        variances = expression.apply(pd.to_numeric, errors="coerce").var(axis=1, skipna=True)
        keep = variances.sort_values(ascending=False).head(limit).index
        expression = expression.loc[keep]
        gene_selection_method = "highest_sample_variance_within_requested_genes"
    if expression.shape[0] < 2:
        raise ValueError("At least two genes are required for a clustered expression heatmap.")

    sample_to_sex = dict(zip(selected_audit["expression_sample"], selected_audit["sex"]))
    grouped_samples = OrderedDict()
    for sex in sex_order:
        grouped_samples[sex] = [
            str(sample) for sample in expression.columns
            if sample_to_sex.get(str(sample)) == sex
        ]
    flat_samples = [sample for samples in grouped_samples.values() for sample in samples]
    matrix = expression[flat_samples].apply(pd.to_numeric, errors="coerce")
    matrix = matrix.dropna(axis=0, how="all")
    row_means = matrix.mean(axis=1)
    row_stds = matrix.std(axis=1, ddof=0).replace(0, 1.0)
    zscores = matrix.sub(row_means, axis=0).div(row_stds, axis=0).fillna(0.0)

    row_linkage = _safe_linkage(zscores.to_numpy(), cluster_method, cluster_metric) if row_cluster else None
    row_order = leaves_list(row_linkage).tolist() if row_linkage is not None else list(range(len(zscores)))

    ordered_samples = []
    group_linkages = []
    group_spans = []
    cursor = 0
    for sex, samples in grouped_samples.items():
        group_linkage = _safe_linkage(zscores[samples].to_numpy().T, cluster_method, cluster_metric)
        if group_linkage is not None:
            samples = [samples[index] for index in leaves_list(group_linkage)]
        ordered_samples.extend(samples)
        group_linkages.append((sex, cursor, len(samples), group_linkage))
        group_spans.append((sex, cursor, cursor + len(samples)))
        cursor += len(samples)

    clustered = zscores.iloc[row_order].loc[:, ordered_samples]
    n_genes, n_samples = clustered.shape
    figure_width = max(9.0, min(22.0, 7.0 + n_samples * 0.025))
    figure_height = max(6.5, min(30.0, 3.2 + n_genes * 0.20))
    # Keep the sex annotation as a thin, approximately fixed-height strip.
    # A fixed GridSpec ratio made this bar grow to more than an inch on dense
    # all-gene heatmaps, visually overpowering the expression matrix.
    sex_track_ratio = min(0.025, max(0.006, 0.15 / figure_height))
    top_dendrogram_ratio = min(0.15, max(0.07, 1.2 / figure_height))
    heatmap_ratio = 1.0 - sex_track_ratio - top_dendrogram_ratio
    fig = plt.figure(figsize=(figure_width, figure_height))
    gs = GridSpec(
        3, 4, figure=fig,
        # The third column is intentional label clearance.  Without it, long
        # gene names collide with the color bar in dense heatmaps.
        width_ratios=[0.12, 0.70, 0.15, 0.03],
        height_ratios=[top_dendrogram_ratio, sex_track_ratio, heatmap_ratio],
        wspace=0.025, hspace=0.025,
    )
    ax_row = fig.add_subplot(gs[2, 0])
    ax_top = fig.add_subplot(gs[0, 1])
    ax_sex = fig.add_subplot(gs[1, 1])
    ax_heat = fig.add_subplot(gs[2, 1])
    ax_cbar = fig.add_subplot(gs[2, 3])

    if row_linkage is not None:
        dendrogram(row_linkage, orientation="left", no_labels=True, color_threshold=0,
                   above_threshold_color="#333333", ax=ax_row)
        ax_row.invert_yaxis()
    ax_row.axis("off")
    ax_top.axis("off")
    top_bounds = ax_top.get_position()
    for sex, start, width, group_linkage in group_linkages:
        if group_linkage is None or width < 2:
            continue
        left = top_bounds.x0 + top_bounds.width * start / max(n_samples, 1)
        span = top_bounds.width * width / max(n_samples, 1)
        sub_ax = fig.add_axes([left, top_bounds.y0, span, top_bounds.height])
        dendrogram(group_linkage, orientation="top", no_labels=True, color_threshold=0,
                   above_threshold_color="#333333", ax=sub_ax)
        sub_ax.axis("off")

    sex_ids = [sex_order.index(sample_to_sex[sample]) for sample in ordered_samples]
    ax_sex.imshow(
        [sex_ids], aspect="auto",
        cmap=ListedColormap([colors[sex] for sex in sex_order]),
        vmin=-0.5, vmax=len(sex_order) - 0.5, interpolation="nearest",
    )
    ax_sex.set_xticks([])
    ax_sex.set_yticks([])
    for spine in ax_sex.spines.values():
        spine.set_visible(False)

    cmap = LinearSegmentedColormap.from_list(
        "sex_grouped_expression",
        ["#2166AC", "#D1E5F0", "#FFFFFF", "#FDDBC7", "#B2182B"],
    )
    image = ax_heat.imshow(
        clustered.to_numpy(), aspect="auto", cmap=cmap,
        vmin=-abs(float(zscore_limit)), vmax=abs(float(zscore_limit)),
        interpolation="nearest", rasterized=(n_genes * n_samples > 30000),
    )
    if show_row_labels is None:
        show_row_labels = n_genes <= 200
    if show_row_labels:
        ax_heat.set_yticks(np.arange(n_genes))
        label_size = max(5.5, min(9.0, 170.0 / max(n_genes, 20)))
        ax_heat.set_yticklabels(clustered.index, fontsize=label_size)
        ax_heat.yaxis.tick_right()
        ax_heat.tick_params(axis="y", length=0, pad=3)
    else:
        ax_heat.set_yticks([])
    if show_sample_labels and n_samples <= 80:
        ax_heat.set_xticks(np.arange(n_samples))
        ax_heat.set_xticklabels(ordered_samples, rotation=90, fontsize=5.5)
    else:
        ax_heat.set_xticks([])
    ax_heat.set_xlabel("Samples grouped by sex and clustered within sex", fontsize=10)
    for _, _, end in group_spans[:-1]:
        ax_heat.axvline(end - 0.5, color="#111111", linewidth=1.4)
        ax_sex.axvline(end - 0.5, color="white", linewidth=1.4)
    colorbar = fig.colorbar(image, cax=ax_cbar)
    colorbar.set_label("Row Z-score", fontsize=9)
    colorbar.ax.tick_params(labelsize=8)

    fig.suptitle(
        custom_title or "Sex-Grouped Gene Expression Heatmap",
        y=0.985, fontsize=14, fontweight="bold",
    )
    fig.legend(
        handles=[Patch(facecolor=colors[sex], label=sex) for sex in sex_order],
        loc="upper right", bbox_to_anchor=(0.995, 0.995), frameon=False, fontsize=9,
    )
    fig.subplots_adjust(left=0.025, right=0.97, bottom=0.06, top=0.92)

    fig._sex_metadata_audit = selected_audit.reset_index(drop=True)
    fig._sex_sample_order = pd.DataFrame({
        "order": np.arange(1, n_samples + 1),
        "expression_sample": ordered_samples,
        "sex": [sample_to_sex[sample] for sample in ordered_samples],
    })
    fig._sex_zscore_matrix = clustered.reset_index().rename(columns={clustered.index.name or "index": "gene"})
    fig._sex_row_order = pd.DataFrame({
        "order": np.arange(1, n_genes + 1), "gene": clustered.index.astype(str),
    })
    fig._sex_heatmap_parameters = {
        "group_order": list(sex_order),
        "within_group_column_clustering": True,
        "row_clustering": bool(row_linkage is not None),
        "cluster_method": str(cluster_method),
        "cluster_metric": str(cluster_metric),
        "zscore_limit": float(zscore_limit),
        "sex_annotation_track_height_inches": float(figure_height * sex_track_ratio),
        "requested_gene_count": int(requested_gene_count),
        "displayed_gene_count": int(n_genes),
        "show_row_labels": bool(show_row_labels),
        "gene_selection_method": gene_selection_method,
        "displayed_sample_count": int(n_samples),
        "male_count": int((selected_audit["sex"] == "Male").sum()),
        "female_count": int((selected_audit["sex"] == "Female").sum()),
    }
    if output_path:
        fig.savefig(output_path, dpi=300, bbox_inches="tight", facecolor="white")
    return fig


def prepare_sex_grouped_heatmap(
    expression_frame,
    metadata_file=None,
    pdc_study_ids=None,
    sample_map_file=None,
    reference_expression_file=None,
    expression_gene_col=None,
    reference_gene_col=None,
    metadata_sample_col=None,
    metadata_sex_col=None,
    min_match_correlation=0.995,
):
    """Resolve expression, metadata, and sample mapping for plotting."""

    expression = _expression_matrix_from_frame(expression_frame, gene_col=expression_gene_col)
    if metadata_file:
        metadata = read_sex_metadata(
            metadata_file,
            sample_col=metadata_sample_col,
            sex_col=metadata_sex_col,
        )
    elif pdc_study_ids:
        metadata = fetch_pdc_sex_metadata(pdc_study_ids)
    else:
        raise ValueError("metadata_file or pdc_study_ids is required for a sex-grouped heatmap.")

    reference_expression = None
    if reference_expression_file:
        reference_frame = _read_table(reference_expression_file)
        reference_expression = _expression_matrix_from_frame(
            reference_frame, gene_col=reference_gene_col
        )
    mapping = align_expression_samples_to_sex(
        expression,
        metadata,
        sample_map_file=sample_map_file,
        reference_expression=reference_expression,
        min_correlation=min_match_correlation,
    )
    return expression, metadata, mapping
