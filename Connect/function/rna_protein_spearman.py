"""RNA-protein Spearman analysis and Supplementary Figure S3-style plots.

The implementation follows the analysis described for Figure S3A/B in
Gillette et al. (Cell, 2020; doi:10.1016/j.cell.2020.06.013):

* filter shared genes by per-omic missingness;
* calculate sample-wise RNA-protein Spearman correlations for each group;
* calculate gene-wise RNA-protein Spearman correlations within each group;
* adjust gene-wise p-values independently in each group with Benjamini-Hochberg;
* draw a density panel, a paired multi-gene scatter panel, and one paired
  scatter figure for every selected gene.

This module is intentionally independent of the GUI so the same calculation is
available to the desktop Agent, CLI, tests, and packaged application.
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, spearmanr


PAPER_GENE_CATEGORIES = {
    "Cell proliferation and transcriptional regulation": [
        "CDK1", "STAT3", "MKI67", "HDAC8", "TP53", "TOP2A", "BRCA1", "CCNB1"
    ],
    "Splicing factors": ["SRSF4", "SRSF7", "HNRNPU", "KDM1A"],
    "Cell division (Aurora A pathway)": ["PRKACA", "NFKB1", "TACC1", "TPX2"],
    "Beta-catenin signaling": ["CTNNB1", "GSK3A", "CSNK1A1", "PPP2R2A"],
    "Chromosomal condensins": ["EP300", "MCM2", "MCM7", "CREBBP"],
}
PAPER_SELECTED_GENES = [
    gene
    for category_genes in PAPER_GENE_CATEGORIES.values()
    for gene in category_genes
]

PAPER_CATEGORY_COLORS = {
    "Cell proliferation and transcriptional regulation": "#EF2027",
    "Splicing factors": "#3F4AA8",
    "Cell division (Aurora A pathway)": "#EC008C",
    "Beta-catenin signaling": "#FFD400",
    "Chromosomal condensins": "#5A2D0C",
    "Selected genes": "#7A7A7A",
}

PAPER_GROUP_COLORS = ("#EC4A96", "#16B7D8")

PLOT_RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "axes.linewidth": 0.8,
}


def _as_list(value: Any) -> list[str]:
    if value in (None, ""):
        return []
    if isinstance(value, (list, tuple, set, pd.Index, np.ndarray)):
        return [str(item).strip() for item in value if str(item).strip()]
    return [part.strip() for part in re.split(r"[,;\n]+", str(value)) if part.strip()]


def _safe_filename(value: Any) -> str:
    token = re.sub(r"[^0-9A-Za-z._-]+", "_", str(value or "gene")).strip("._")
    return token[:120] or "gene"


def _read_table(path: str | Path, sheet_name: Any = None) -> pd.DataFrame:
    source = Path(path)
    if not source.is_file():
        raise FileNotFoundError(f"Input table does not exist: {source}")
    suffix = source.suffix.casefold()
    if suffix in {".xlsx", ".xls", ".xlxs"}:
        kwargs: dict[str, Any] = {}
        if sheet_name not in (None, ""):
            kwargs["sheet_name"] = sheet_name
        if suffix == ".xlxs":
            kwargs["engine"] = "openpyxl"
        frame = pd.read_excel(source, **kwargs)
    elif suffix == ".tsv":
        frame = pd.read_csv(source, sep="\t")
    elif suffix == ".txt":
        frame = pd.read_csv(source, sep=None, engine="python")
    else:
        frame = pd.read_csv(source)
    if frame.empty:
        raise ValueError(f"Input table is empty: {source}")
    frame.columns = [str(column).strip() for column in frame.columns]
    return frame


def _require_columns(frame: pd.DataFrame, columns: Iterable[str], label: str) -> None:
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise ValueError(f"{label} is missing required column(s): {', '.join(missing)}")


def _resolve_column(frame: pd.DataFrame, requested: Any, candidates: Sequence[str], label: str) -> str:
    if requested not in (None, ""):
        requested_text = str(requested)
        if requested_text not in frame.columns:
            raise ValueError(f"{label} column was not found: {requested_text}")
        return requested_text
    lookup = {str(column).casefold(): str(column) for column in frame.columns}
    for candidate in candidates:
        if candidate.casefold() in lookup:
            return lookup[candidate.casefold()]
    raise ValueError(f"Could not infer {label} column. Supply it explicitly.")


def _normal_gene_key(value: Any, case_sensitive: bool) -> str:
    text = str(value).strip()
    return text if case_sensitive else text.casefold()


def _prepare_wide_matrix(
    frame: pd.DataFrame,
    gene_col: str,
    sample_names: Sequence[str],
    *,
    case_sensitive: bool,
    label: str,
) -> tuple[pd.DataFrame, dict[str, str], dict[str, Any]]:
    _require_columns(frame, [gene_col], label)
    available_samples = [sample for sample in sample_names if sample in frame.columns]
    if not available_samples:
        raise ValueError(f"{label} shares no sample columns with the selected metadata samples.")
    data = frame[[gene_col] + available_samples].copy()
    data[gene_col] = data[gene_col].astype(str).str.strip()
    data = data[data[gene_col].ne("") & data[gene_col].ne("nan")]
    display_by_key: dict[str, str] = {}
    keys = []
    for gene in data[gene_col]:
        key = _normal_gene_key(gene, case_sensitive)
        display_by_key.setdefault(key, str(gene))
        keys.append(key)
    data.insert(0, "__gene_key", keys)
    numeric = data[available_samples].apply(pd.to_numeric, errors="coerce")
    numeric.insert(0, "__gene_key", data["__gene_key"].to_numpy())
    duplicate_rows = int(numeric["__gene_key"].duplicated(keep=False).sum())
    matrix = numeric.groupby("__gene_key", sort=False, observed=True)[available_samples].median()
    audit = {
        "input_row_count": int(len(frame)),
        "usable_gene_row_count": int(len(data)),
        "collapsed_gene_count": int(len(matrix)),
        "duplicate_gene_rows_collapsed": duplicate_rows,
        "sample_column_count": int(len(available_samples)),
    }
    return matrix, display_by_key, audit


def _resolve_group(requested: Any, available: Sequence[str], fallback_index: int) -> str:
    available = [str(value) for value in available]
    if requested not in (None, ""):
        text = str(requested).strip()
        if text in available:
            return text
        folded = {value.casefold(): value for value in available}
        if text.casefold() in folded:
            return folded[text.casefold()]
        raise ValueError(f"Requested group '{text}' is absent. Available groups: {available}")
    if len(available) <= fallback_index:
        raise ValueError("At least two non-empty groups are required.")
    return available[fallback_index]


def _metadata_sample_table(
    frame: pd.DataFrame,
    sample_col: str,
    group_col: str,
    pair_col: str | None,
) -> pd.DataFrame:
    columns = [sample_col, group_col] + ([pair_col] if pair_col else [])
    _require_columns(frame, columns, "Metadata")
    metadata = frame[columns].copy()
    metadata[sample_col] = metadata[sample_col].astype(str).str.strip()
    metadata[group_col] = metadata[group_col].astype(str).str.strip()
    metadata = metadata[
        metadata[sample_col].ne("")
        & metadata[group_col].ne("")
        & metadata[sample_col].ne("nan")
        & metadata[group_col].ne("nan")
    ]
    duplicates = metadata.groupby(sample_col, observed=True)[group_col].nunique()
    ambiguous = duplicates[duplicates > 1]
    if not ambiguous.empty:
        raise ValueError(
            "Metadata assigns multiple groups to sample(s): "
            + ", ".join(map(str, ambiguous.index[:10]))
        )
    metadata = metadata.drop_duplicates(subset=[sample_col], keep="first")
    if pair_col:
        metadata[pair_col] = metadata[pair_col].astype(str).str.strip()
    return metadata


def _load_long_input(
    file_path: str | Path,
    *,
    sheet_name: Any,
    gene_col: Any,
    sample_col: Any,
    group_col: Any,
    pair_col: Any,
    rna_col: Any,
    protein_col: Any,
    case_sensitive: bool,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, str], dict[str, Any]]:
    frame = _read_table(file_path, sheet_name=sheet_name)
    gene_col = _resolve_column(frame, gene_col, ["gene", "gene_name", "gene_symbol", "feature"], "gene")
    sample_col = _resolve_column(frame, sample_col, ["sample", "sample_id", "sampleid", "case"], "sample")
    group_col = _resolve_column(frame, group_col, ["group", "condition", "tissue_type", "sample_type"], "group")
    rna_col = _resolve_column(
        frame,
        rna_col,
        ["rna_expression", "rna", "mrna", "transcript_expression", "transcriptome"],
        "RNA expression",
    )
    protein_col = _resolve_column(
        frame,
        protein_col,
        ["protein_expression", "protein", "proteome", "protein_abundance"],
        "protein expression",
    )
    pair_col = str(pair_col) if pair_col not in (None, "") else None
    columns = [gene_col, sample_col, group_col, rna_col, protein_col] + ([pair_col] if pair_col else [])
    _require_columns(frame, columns, "Long-format input")
    data = frame[columns].copy()
    for column in (gene_col, sample_col, group_col):
        data[column] = data[column].astype(str).str.strip()
    data = data[
        data[gene_col].ne("")
        & data[sample_col].ne("")
        & data[group_col].ne("")
        & data[gene_col].ne("nan")
        & data[sample_col].ne("nan")
        & data[group_col].ne("nan")
    ]
    data[rna_col] = pd.to_numeric(data[rna_col], errors="coerce")
    data[protein_col] = pd.to_numeric(data[protein_col], errors="coerce")
    data["__gene_key"] = [
        _normal_gene_key(value, case_sensitive) for value in data[gene_col]
    ]
    display_by_key: dict[str, str] = {}
    for key, gene in zip(data["__gene_key"], data[gene_col]):
        display_by_key.setdefault(str(key), str(gene))

    group_counts = data.groupby(sample_col, observed=True)[group_col].nunique()
    ambiguous = group_counts[group_counts > 1]
    if not ambiguous.empty:
        raise ValueError(
            "Long input assigns multiple groups to sample(s): "
            + ", ".join(map(str, ambiguous.index[:10]))
        )
    metadata_columns = [sample_col, group_col] + ([pair_col] if pair_col else [])
    metadata = data[metadata_columns].drop_duplicates(subset=[sample_col], keep="first")
    aggregate = data.groupby(["__gene_key", sample_col], sort=False, observed=True)[
        [rna_col, protein_col]
    ].median()
    rna_matrix = aggregate[rna_col].unstack(sample_col)
    protein_matrix = aggregate[protein_col].unstack(sample_col)
    audit = {
        "input_mode": "long",
        "input_row_count": int(len(frame)),
        "usable_row_count": int(len(data)),
        "collapsed_gene_count": int(len(rna_matrix)),
        "sample_count": int(len(rna_matrix.columns)),
        "resolved_columns": {
            "gene_col": gene_col,
            "sample_col": sample_col,
            "group_col": group_col,
            "pair_col": pair_col or "",
            "rna_col": rna_col,
            "protein_col": protein_col,
        },
    }
    metadata = metadata.rename(columns={sample_col: "sample", group_col: "group"})
    if pair_col:
        metadata = metadata.rename(columns={pair_col: "pair_id"})
    return rna_matrix, protein_matrix, metadata, display_by_key, audit


def _load_wide_input(
    rna_file: str | Path,
    protein_file: str | Path,
    metadata_file: str | Path,
    *,
    rna_sheet_name: Any,
    protein_sheet_name: Any,
    metadata_sheet_name: Any,
    rna_gene_col: Any,
    protein_gene_col: Any,
    metadata_sample_col: Any,
    metadata_group_col: Any,
    metadata_pair_col: Any,
    case_sensitive: bool,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, str], dict[str, Any]]:
    rna_frame = _read_table(rna_file, sheet_name=rna_sheet_name)
    protein_frame = _read_table(protein_file, sheet_name=protein_sheet_name)
    metadata_frame = _read_table(metadata_file, sheet_name=metadata_sheet_name)
    rna_gene_col = _resolve_column(
        rna_frame, rna_gene_col, ["gene", "gene_name", "gene_symbol", "geneid", "feature"], "RNA gene"
    )
    protein_gene_col = _resolve_column(
        protein_frame,
        protein_gene_col,
        ["gene", "gene_name", "gene_symbol", "geneid", "feature", "protein"],
        "protein gene",
    )
    metadata_sample_col = _resolve_column(
        metadata_frame, metadata_sample_col, ["sample", "sample_id", "sampleid", "case"], "metadata sample"
    )
    metadata_group_col = _resolve_column(
        metadata_frame,
        metadata_group_col,
        ["group", "condition", "tissue_type", "sample_type"],
        "metadata group",
    )
    pair_col = str(metadata_pair_col) if metadata_pair_col not in (None, "") else None
    metadata = _metadata_sample_table(
        metadata_frame, metadata_sample_col, metadata_group_col, pair_col
    )
    metadata = metadata.rename(columns={metadata_sample_col: "sample", metadata_group_col: "group"})
    if pair_col:
        metadata = metadata.rename(columns={pair_col: "pair_id"})
    sample_names = list(metadata["sample"].astype(str))
    rna_matrix, rna_display, rna_audit = _prepare_wide_matrix(
        rna_frame,
        rna_gene_col,
        sample_names,
        case_sensitive=case_sensitive,
        label="RNA matrix",
    )
    protein_matrix, protein_display, protein_audit = _prepare_wide_matrix(
        protein_frame,
        protein_gene_col,
        sample_names,
        case_sensitive=case_sensitive,
        label="Protein matrix",
    )
    shared_samples = [
        sample
        for sample in sample_names
        if sample in rna_matrix.columns and sample in protein_matrix.columns
    ]
    if not shared_samples:
        raise ValueError(
            "RNA matrix, protein matrix, and metadata share no exact sample identifiers. "
            "Rename/match sample columns or supply a long-format input table."
        )
    rna_matrix = rna_matrix.loc[:, shared_samples]
    protein_matrix = protein_matrix.loc[:, shared_samples]
    metadata = metadata[metadata["sample"].isin(shared_samples)].copy()
    display_by_key = dict(protein_display)
    display_by_key.update(rna_display)
    audit = {
        "input_mode": "wide",
        "shared_sample_count": int(len(shared_samples)),
        "metadata_sample_count": int(len(sample_names)),
        "rna": rna_audit,
        "protein": protein_audit,
        "resolved_columns": {
            "rna_gene_col": rna_gene_col,
            "protein_gene_col": protein_gene_col,
            "metadata_sample_col": metadata_sample_col,
            "metadata_group_col": metadata_group_col,
            "metadata_pair_col": pair_col or "",
        },
    }
    return rna_matrix, protein_matrix, metadata, display_by_key, audit


def _bh_adjust(pvalues: Sequence[float]) -> np.ndarray:
    values = np.asarray(pvalues, dtype=float)
    adjusted = np.full(values.shape, np.nan, dtype=float)
    finite_index = np.flatnonzero(np.isfinite(values))
    if not len(finite_index):
        return adjusted
    finite_values = values[finite_index]
    order = np.argsort(finite_values, kind="mergesort")
    ranked = finite_values[order]
    m = float(len(ranked))
    raw = ranked * m / np.arange(1.0, m + 1.0)
    monotone = np.minimum.accumulate(raw[::-1])[::-1]
    restored = np.empty_like(monotone)
    restored[order] = np.clip(monotone, 0.0, 1.0)
    adjusted[finite_index] = restored
    return adjusted


def _spearman_pair(x: Sequence[float], y: Sequence[float], min_pairs: int) -> tuple[int, float, float]:
    x_values = np.asarray(x, dtype=float)
    y_values = np.asarray(y, dtype=float)
    valid = np.isfinite(x_values) & np.isfinite(y_values)
    n = int(valid.sum())
    if n < int(min_pairs):
        return n, np.nan, np.nan
    x_valid = x_values[valid]
    y_valid = y_values[valid]
    if np.unique(x_valid).size < 2 or np.unique(y_valid).size < 2:
        return n, np.nan, np.nan
    result = spearmanr(x_valid, y_valid)
    return n, float(result.statistic), float(result.pvalue)


def _filter_complete_pairs(
    metadata: pd.DataFrame,
    group_a: str,
    group_b: str,
    *,
    paired_only: bool,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    selected = metadata[metadata["group"].isin([group_a, group_b])].copy()
    if paired_only:
        if "pair_id" not in selected.columns:
            raise ValueError("paired_only=true requires metadata_pair_col (or pair_col in long input).")
        selected["pair_id"] = selected["pair_id"].astype(str).str.strip()
        selected = selected[selected["pair_id"].ne("") & selected["pair_id"].ne("nan")]
        group_sets = selected.groupby("pair_id", observed=True)["group"].agg(set)
        complete_pairs = [
            pair_id for pair_id, groups in group_sets.items() if {group_a, group_b}.issubset(groups)
        ]
        selected = selected[selected["pair_id"].isin(complete_pairs)].copy()
    else:
        complete_pairs = []
    audit = {
        "paired_only": bool(paired_only),
        "complete_pair_count": int(len(complete_pairs)),
        "selected_sample_count": int(len(selected)),
        "group_sample_counts": {
            str(group): int(count)
            for group, count in selected["group"].value_counts(sort=False).items()
        },
    }
    return selected, audit


def _calculate_statistics(
    rna: pd.DataFrame,
    protein: pd.DataFrame,
    metadata: pd.DataFrame,
    display_by_key: Mapping[str, str],
    groups: Sequence[str],
    *,
    max_missing_fraction: float,
    min_pairs_sample: int,
    min_pairs_gene: int,
    fdr_threshold: float,
    samplewise_rna_centering: str,
    samplewise_group_missing_filter: bool,
    samplewise_missing_strict: bool,
    panel_b_rna_centering: str = "none",
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    common_keys = [key for key in rna.index if key in protein.index]
    samples = list(metadata["sample"])
    rna = rna.loc[common_keys, samples]
    protein = protein.loc[common_keys, samples]
    rna_missing = rna.isna().mean(axis=1)
    protein_missing = protein.isna().mean(axis=1)
    keep = (rna_missing <= max_missing_fraction) & (protein_missing <= max_missing_fraction)
    kept_keys = list(rna.index[keep])
    gene_filter = pd.DataFrame(
        {
            "gene_key": list(rna.index),
            "gene": [display_by_key.get(str(key), str(key)) for key in rna.index],
            "rna_missing_fraction": rna_missing.to_numpy(dtype=float),
            "protein_missing_fraction": protein_missing.to_numpy(dtype=float),
            "kept": keep.to_numpy(dtype=bool),
        }
    )
    gene_filter["exclusion_reason"] = np.where(
        gene_filter["kept"],
        "",
        np.where(
            gene_filter["rna_missing_fraction"] > max_missing_fraction,
            "rna_missing_fraction_exceeded",
            "protein_missing_fraction_exceeded",
        ),
    )
    if not kept_keys:
        raise ValueError("No shared genes passed the per-omic missingness filter.")
    sample_rows = []
    meta_by_sample = metadata.set_index("sample", drop=False)
    if samplewise_rna_centering == "global_gene_median":
        samplewise_rna = rna.sub(rna.median(axis=1, skipna=True), axis=0)
    elif samplewise_rna_centering == "none":
        samplewise_rna = rna
    else:
        raise ValueError(
            "samplewise_rna_centering must be one of: global_gene_median, none."
        )
    for group in groups:
        group_samples = list(metadata.loc[metadata["group"].eq(group), "sample"])
        if samplewise_group_missing_filter:
            group_rna_missing = rna.loc[:, group_samples].isna().mean(axis=1)
            group_protein_missing = protein.loc[:, group_samples].isna().mean(axis=1)
            if samplewise_missing_strict:
                group_keep = (
                    group_rna_missing.lt(max_missing_fraction)
                    & group_protein_missing.lt(max_missing_fraction)
                )
            else:
                group_keep = (
                    group_rna_missing.le(max_missing_fraction)
                    & group_protein_missing.le(max_missing_fraction)
                )
            gene_filter[f"{group}_rna_missing_fraction"] = group_rna_missing.to_numpy(dtype=float)
            gene_filter[f"{group}_protein_missing_fraction"] = group_protein_missing.to_numpy(dtype=float)
        else:
            group_keep = keep
        gene_filter[f"{group}_samplewise_kept"] = group_keep.to_numpy(dtype=bool)
        group_keys = list(rna.index[group_keep])
        for sample in group_samples:
            n, rho, pvalue = _spearman_pair(
                samplewise_rna.loc[group_keys, sample].to_numpy(),
                protein.loc[group_keys, sample].to_numpy(),
                min_pairs_sample,
            )
            row = {
                "sample": sample,
                "group": group,
                "n_gene_pairs": n,
                "spearman_rho": rho,
                "pvalue": pvalue,
            }
            if "pair_id" in meta_by_sample.columns:
                row["pair_id"] = meta_by_sample.at[sample, "pair_id"]
            sample_rows.append(row)
    sample_stats = pd.DataFrame(sample_rows)

    rna = rna.loc[kept_keys]
    protein = protein.loc[kept_keys]
    rna_gene_medians = rna.median(axis=1, skipna=True)
    rna_centered = rna.sub(rna_gene_medians, axis=0)
    if panel_b_rna_centering == "global_gene_median":
        panel_b_rna = rna_centered
    elif panel_b_rna_centering == "none":
        panel_b_rna = rna
    else:
        raise ValueError(
            "panel_b_rna_centering must be one of: global_gene_median, none."
        )
    gene_long_rows = []
    for group in groups:
        group_samples = list(metadata.loc[metadata["group"].eq(group), "sample"])
        group_pvalues = []
        group_rows = []
        for key in kept_keys:
            n, rho, pvalue = _spearman_pair(
                rna.loc[key, group_samples].to_numpy(),
                protein.loc[key, group_samples].to_numpy(),
                min_pairs_gene,
            )
            group_rows.append(
                {
                    "gene_key": key,
                    "gene": display_by_key.get(str(key), str(key)),
                    "group": group,
                    "n_sample_pairs": n,
                    "spearman_rho": rho,
                    "pvalue": pvalue,
                }
            )
            group_pvalues.append(pvalue)
        adjusted = _bh_adjust(group_pvalues)
        for row, padj in zip(group_rows, adjusted):
            row["padj_bh"] = padj
            row["significant_fdr"] = bool(np.isfinite(padj) and padj < fdr_threshold)
        gene_long_rows.extend(group_rows)
    gene_long = pd.DataFrame(gene_long_rows)

    summary_parts = []
    for group in groups:
        part = gene_long[gene_long["group"].eq(group)].drop(columns="group").copy()
        part = part.rename(
            columns={
                "n_sample_pairs": f"{group}_n",
                "spearman_rho": f"{group}_rho",
                "pvalue": f"{group}_pvalue",
                "padj_bh": f"{group}_padj_bh",
                "significant_fdr": f"{group}_significant_fdr",
            }
        )
        summary_parts.append(part)
    gene_summary = summary_parts[0]
    for part in summary_parts[1:]:
        gene_summary = gene_summary.merge(part, on=["gene_key", "gene"], how="outer")
    group_a, group_b = groups
    gene_summary["delta_rho"] = gene_summary[f"{group_a}_rho"] - gene_summary[f"{group_b}_rho"]
    gene_summary["abs_delta_rho"] = gene_summary["delta_rho"].abs()
    gene_summary["direction_switch"] = (
        gene_summary[f"{group_a}_rho"] * gene_summary[f"{group_b}_rho"] < 0
    )

    point_rows = []
    for key in kept_keys:
        gene = display_by_key.get(str(key), str(key))
        for _, meta_row in metadata.iterrows():
            sample = meta_row["sample"]
            point = {
                "gene_key": key,
                "gene": gene,
                "sample": sample,
                "group": meta_row["group"],
                # rna_expression is the value actually displayed in Panel B.
                # Preserve the source value and transformation components so
                # the plotted coordinate can be audited exactly.
                "rna_expression": panel_b_rna.at[key, sample],
                "rna_expression_raw": rna.at[key, sample],
                "rna_gene_median": rna_gene_medians.at[key],
                "rna_expression_centered": rna_centered.at[key, sample],
                "protein_expression": protein.at[key, sample],
            }
            if "pair_id" in metadata.columns:
                point["pair_id"] = meta_row.get("pair_id", "")
            point_rows.append(point)
    all_points = pd.DataFrame(point_rows)
    return sample_stats, gene_long, gene_summary, gene_filter, all_points


def _category_annotations(
    genes: Sequence[str],
    annotation_file: str | Path | None,
    *,
    annotation_sheet_name: Any,
    annotation_gene_col: Any,
    annotation_category_col: Any,
    annotation_color_col: Any,
) -> tuple[dict[str, tuple[str, str]], list[str]]:
    annotations: dict[str, tuple[str, str]] = {}
    category_order: list[str] = []
    if annotation_file:
        frame = _read_table(annotation_file, sheet_name=annotation_sheet_name)
        gene_col = _resolve_column(
            frame, annotation_gene_col, ["gene", "gene_name", "gene_symbol", "feature"], "annotation gene"
        )
        category_col = _resolve_column(
            frame, annotation_category_col, ["category", "class", "pathway", "process"], "annotation category"
        )
        color_col = None
        if annotation_color_col not in (None, ""):
            color_col = _resolve_column(frame, annotation_color_col, [str(annotation_color_col)], "annotation color")
        elif any(str(column).casefold() in {"color", "colour", "hex"} for column in frame.columns):
            color_col = next(
                str(column)
                for column in frame.columns
                if str(column).casefold() in {"color", "colour", "hex"}
            )
        palette = list(mpl.colormaps["tab10"].colors)
        category_colors: dict[str, str] = {}
        for _, row in frame.iterrows():
            gene = str(row.get(gene_col, "")).strip()
            category = str(row.get(category_col, "")).strip()
            if not gene or not category or gene == "nan" or category == "nan":
                continue
            if category not in category_order:
                category_order.append(category)
            requested_color = str(row.get(color_col, "")).strip() if color_col else ""
            if requested_color and requested_color != "nan":
                try:
                    mpl.colors.to_rgba(requested_color)
                    category_colors[category] = requested_color
                except ValueError:
                    pass
            category_colors.setdefault(
                category,
                mpl.colors.to_hex(palette[(len(category_order) - 1) % len(palette)]),
            )
            annotations[gene.casefold()] = (category, category_colors[category])
    paper_lookup = {
        gene.casefold(): (category, PAPER_CATEGORY_COLORS[category])
        for category, members in PAPER_GENE_CATEGORIES.items()
        for gene in members
    }
    for category in PAPER_GENE_CATEGORIES:
        if category not in category_order and any(
            gene.casefold() in paper_lookup and paper_lookup[gene.casefold()][0] == category
            for gene in genes
        ):
            category_order.append(category)
    for gene in genes:
        key = gene.casefold()
        annotations.setdefault(key, paper_lookup.get(key, ("Selected genes", PAPER_CATEGORY_COLORS["Selected genes"])))
    if any(value[0] == "Selected genes" for value in annotations.values()):
        category_order.append("Selected genes")
    return annotations, list(dict.fromkeys(category_order))


def _select_genes(
    gene_summary: pd.DataFrame,
    groups: Sequence[str],
    *,
    selected_genes: Sequence[str],
    selection_mode: str,
    significance_scope: str,
    fdr_threshold: float,
    max_genes: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    group_a, group_b = groups
    work = gene_summary.copy()
    work["finite_both_groups"] = np.isfinite(work[f"{group_a}_rho"]) & np.isfinite(work[f"{group_b}_rho"])
    sig_a = work[f"{group_a}_padj_bh"].lt(fdr_threshold)
    sig_b = work[f"{group_b}_padj_bh"].lt(fdr_threshold)
    if significance_scope == "both":
        work["significance_scope_pass"] = sig_a & sig_b
    elif significance_scope == "either":
        work["significance_scope_pass"] = sig_a | sig_b
    elif significance_scope == "none":
        work["significance_scope_pass"] = True
    else:
        raise ValueError("significance_scope must be one of: both, either, none.")

    requested = _as_list(selected_genes)
    if requested:
        if len(requested) > max_genes:
            raise ValueError(
                f"selected_genes contains {len(requested)} genes, exceeding max_genes={max_genes}."
            )
        by_name = {str(gene).casefold(): index for index, gene in enumerate(requested)}
        work["requested_order"] = work["gene"].astype(str).str.casefold().map(by_name)
        selected = work[work["requested_order"].notna()].sort_values("requested_order", kind="stable")
        found = set(selected["gene"].astype(str).str.casefold())
        audit = pd.DataFrame(
            {
                "requested_gene": requested,
                "found": [gene.casefold() in found for gene in requested],
            }
        )
        selected = selected.drop(columns="requested_order")
        return selected.head(max_genes).copy(), audit

    candidates = work[work["finite_both_groups"] & work["significance_scope_pass"]].copy()
    if selection_mode == "opposite_direction":
        candidates = candidates[candidates["direction_switch"]]
    elif selection_mode == "positive_in_group_a_negative_in_group_b":
        candidates = candidates[
            candidates[f"{group_a}_rho"].gt(0) & candidates[f"{group_b}_rho"].lt(0)
        ]
    elif selection_mode == "largest_delta":
        pass
    else:
        raise ValueError(
            "selection_mode must be opposite_direction, positive_in_group_a_negative_in_group_b, "
            "or largest_delta."
        )
    selected = candidates.sort_values(
        ["abs_delta_rho", f"{group_a}_rho"], ascending=[False, False], kind="stable"
    ).head(max_genes)
    audit = work[[
        "gene", "finite_both_groups", "direction_switch", "significance_scope_pass", "abs_delta_rho"
    ]].copy()
    audit["selected"] = audit["gene"].isin(selected["gene"])
    return selected.copy(), audit


def _format_pvalue(value: Any) -> str:
    try:
        value = float(value)
    except (TypeError, ValueError):
        return "NA"
    if not np.isfinite(value):
        return "NA"
    if value < 1e-300:
        return "<1e-300"
    if value < 0.001:
        return f"{value:.2e}"
    return f"{value:.3f}"


def _style_scatter_axis(ax: mpl.axes.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="both", labelsize=7, length=2, width=0.7, pad=1.5)
    ax.set_facecolor("white")


PANEL_B_CATEGORY_STRIP_X = -0.135
PANEL_B_CATEGORY_STRIP_WIDTH = 0.025
PANEL_B_Y_LABEL_X = -0.205


def _add_panel_b_category_strip(
    ax: mpl.axes.Axes,
    color: str,
) -> Rectangle:
    """Add an aligned category strip with the y-axis title outside the strip."""

    strip = Rectangle(
        (PANEL_B_CATEGORY_STRIP_X, 0.0),
        PANEL_B_CATEGORY_STRIP_WIDTH,
        1.0,
        transform=ax.transAxes,
        facecolor=color,
        edgecolor="none",
        clip_on=False,
    )
    ax.add_patch(strip)
    ax.yaxis.set_label_coords(PANEL_B_Y_LABEL_X, 0.5)
    return strip


def _draw_scatter(
    ax: mpl.axes.Axes,
    points: pd.DataFrame,
    stats_row: Mapping[str, Any],
    *,
    gene: str,
    show_gene_title: bool,
    axis_fontsize: float,
) -> None:
    data = points[["rna_expression", "protein_expression"]].apply(pd.to_numeric, errors="coerce").dropna()
    ax.scatter(
        data["rna_expression"],
        data["protein_expression"],
        s=10,
        color="#111111",
        alpha=0.9,
        edgecolors="none",
        rasterized=False,
        zorder=3,
    )
    if len(data) >= 2 and data["rna_expression"].nunique() >= 2:
        slope, intercept = np.polyfit(data["rna_expression"], data["protein_expression"], 1)
        x_line = np.linspace(data["rna_expression"].min(), data["rna_expression"].max(), 100)
        ax.plot(x_line, slope * x_line + intercept, color="#646464", lw=0.75, ls=(0, (3, 2)), zorder=2)
    rho = stats_row.get("spearman_rho", np.nan)
    pvalue = stats_row.get("pvalue", np.nan)
    n = stats_row.get("n_sample_pairs", len(data))
    title = (f"{gene}\n" if show_gene_title else "") + (
        f"cor={float(rho):.3f}, p={_format_pvalue(pvalue)}, n={int(n)}"
        if np.isfinite(float(rho)) else f"cor=NA, p=NA, n={int(n)}"
    )
    ax.set_title(title, loc="left", fontsize=8.2 if show_gene_title else 9.3, pad=2.5)
    ax.set_xlabel("RNA expression", fontsize=axis_fontsize, labelpad=1.5)
    ax.set_ylabel("Protein expression", fontsize=axis_fontsize, labelpad=1.5)
    _style_scatter_axis(ax)


def _save_figure(
    figure: mpl.figure.Figure,
    stem: Path,
    export_formats: Sequence[str],
    dpi: int,
) -> list[str]:
    files = []
    stem.parent.mkdir(parents=True, exist_ok=True)
    for extension in export_formats:
        extension = str(extension).casefold().lstrip(".")
        if extension not in {"png", "pdf", "svg"}:
            raise ValueError(f"Unsupported export format: {extension}")
        output = stem.with_suffix(f".{extension}")
        figure.savefig(
            output,
            dpi=dpi if extension == "png" else None,
            bbox_inches="tight",
            facecolor="white",
        )
        files.append(str(output))
    return files


def _plot_density_panel(
    sample_stats: pd.DataFrame,
    groups: Sequence[str],
    group_colors: Sequence[str],
    *,
    title: str,
) -> mpl.figure.Figure:
    figure, axes = plt.subplots(2, 1, figsize=(5.0, 8.0), sharex=True)
    figure.set_label(title)
    for ax, group, color in zip(axes, groups, group_colors):
        values = sample_stats.loc[
            sample_stats["group"].eq(group), "spearman_rho"
        ].dropna().to_numpy(dtype=float)
        if len(values) >= 3 and np.unique(values).size >= 2:
            x_grid = np.linspace(-1.0, 1.0, 500)
            try:
                density = gaussian_kde(values)(x_grid)
                ax.fill_between(x_grid, 0.0, density, color=color, alpha=0.28)
                ax.plot(x_grid, density, color="#111111", lw=1.3)
            except np.linalg.LinAlgError:
                ax.hist(values, bins=min(15, max(3, len(values) // 2)), density=True, color=color, alpha=0.28)
        elif len(values):
            ax.hist(values, bins=min(10, max(2, len(values))), density=True, color=color, alpha=0.28)
        mean = float(np.mean(values)) if len(values) else np.nan
        median = float(np.median(values)) if len(values) else np.nan
        if np.isfinite(mean):
            ax.axvline(mean, color="#111111", lw=1.0, ls=(0, (4, 3)), label="Mean")
        if np.isfinite(median):
            ax.axvline(median, color="#111111", lw=1.0, ls="-", label="Median")
        ax.text(
            0.06,
            0.95,
            f"Mean={mean:.3f}\nMedian={median:.3f}"
            if len(values) else f"{group} (N=0)",
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=8.5,
        )
        ax.set_ylabel("Density", fontsize=11)
        ax.set_xlabel("Spearman's Correlation", fontsize=11, labelpad=2)
        ax.set_title(f"{group} (N={len(values)}): RNA vs Protein", loc="left", fontsize=10.5, pad=6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(1.2)
        ax.spines["bottom"].set_linewidth(1.2)
        ax.set_xlim(-1.0, 1.0)
        ax.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0])
        ax.tick_params(axis="both", labelsize=10, width=1.0)
        ax.tick_params(axis="x", labelbottom=True)
    figure.subplots_adjust(left=0.16, right=0.97, bottom=0.08, top=0.97, hspace=0.34)
    return figure


def _plot_multi_gene_panel(
    selected: pd.DataFrame,
    all_points: pd.DataFrame,
    gene_long: pd.DataFrame,
    groups: Sequence[str],
    annotations: Mapping[str, tuple[str, str]],
    category_order: Sequence[str],
    group_colors: Sequence[str],
    *,
    title: str,
    genes_per_row: int,
) -> mpl.figure.Figure:
    genes = list(selected["gene"].astype(str))
    n_rows = max(1, math.ceil(len(genes) / genes_per_row))
    n_columns = genes_per_row * 2
    figure, axes = plt.subplots(
        n_rows,
        n_columns,
        figsize=(3.05 * n_columns, 2.15 * n_rows + 1.7),
        squeeze=False,
    )
    stats_lookup = {
        (str(row.gene).casefold(), str(row.group)): row._asdict()
        for row in gene_long.itertuples(index=False)
    }
    for gene_index, gene in enumerate(genes):
        row_index, column_index = divmod(gene_index, genes_per_row)
        category, category_color = annotations[gene.casefold()]
        for group_index, group in enumerate(groups):
            ax = axes[row_index, group_index * genes_per_row + column_index]
            points = all_points[
                all_points["gene"].astype(str).str.casefold().eq(gene.casefold())
                & all_points["group"].eq(group)
            ]
            stats_row = stats_lookup.get((gene.casefold(), group), {})
            _draw_scatter(
                ax,
                points,
                stats_row,
                gene=gene,
                show_gene_title=True,
                axis_fontsize=7.2,
            )
            _add_panel_b_category_strip(ax, category_color)
    for gene_index in range(len(genes), n_rows * genes_per_row):
        row_index, column_index = divmod(gene_index, genes_per_row)
        for group_index in range(2):
            axes[row_index, group_index * genes_per_row + column_index].set_visible(False)

    used_categories = [
        category for category in category_order if any(annotations[gene.casefold()][0] == category for gene in genes)
    ]
    figure.subplots_adjust(
        left=0.055,
        right=0.99,
        bottom=0.12 if used_categories else 0.07,
        top=0.80,
        wspace=0.62,
        hspace=0.70,
    )
    figure.align_xlabels([ax for row in axes for ax in row if ax.get_visible()])
    figure.canvas.draw()
    # Leave enough room for the two-line gene/statistic titles above the axes.
    # The group strip belongs above those titles, matching the visual hierarchy
    # of Supplementary Figure S3B without obscuring rho/p-value annotations.
    top_y = max(ax.get_position().y1 for ax in axes[0] if ax.get_visible()) + 0.065
    for group_index, (group, color) in enumerate(zip(groups, group_colors)):
        block = [axes[0, group_index * genes_per_row + index] for index in range(genes_per_row)]
        visible = [ax for ax in block if ax.get_visible()]
        x0 = min(ax.get_position().x0 for ax in visible)
        x1 = max(ax.get_position().x1 for ax in visible)
        figure.add_artist(
            Rectangle(
                (x0, top_y),
                x1 - x0,
                0.014,
                transform=figure.transFigure,
                facecolor=color,
                edgecolor="none",
                clip_on=False,
            )
        )
        figure.text((x0 + x1) / 2, top_y + 0.022, f"{group} (RNA versus protein)", ha="center", va="bottom", fontsize=14)

    legend_handles = [
        Patch(facecolor=next(annotations[gene.casefold()][1] for gene in genes if annotations[gene.casefold()][0] == category), label=category)
        for category in used_categories
    ]
    if legend_handles:
        figure.legend(
            handles=legend_handles,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.005),
            ncol=min(3, len(legend_handles)),
            frameon=False,
            fontsize=10,
            handlelength=1.2,
            columnspacing=1.6,
        )
    figure.suptitle(title, fontsize=15, x=0.01, y=0.995, ha="left")
    return figure


def _plot_individual_gene(
    gene: str,
    all_points: pd.DataFrame,
    gene_long: pd.DataFrame,
    groups: Sequence[str],
    group_colors: Sequence[str],
    category: str,
    category_color: str,
) -> mpl.figure.Figure:
    figure, axes = plt.subplots(1, 2, figsize=(8.2, 3.7), squeeze=False)
    axes = axes[0]
    stats_lookup = {
        str(row.group): row._asdict()
        for row in gene_long[gene_long["gene"].astype(str).str.casefold().eq(gene.casefold())].itertuples(index=False)
    }
    for ax, group, color in zip(axes, groups, group_colors):
        points = all_points[
            all_points["gene"].astype(str).str.casefold().eq(gene.casefold())
            & all_points["group"].eq(group)
        ]
        _draw_scatter(
            ax,
            points,
            stats_lookup.get(group, {}),
            gene=gene,
            show_gene_title=False,
            axis_fontsize=9,
        )
        ax.add_patch(
            Rectangle(
                (0.0, 1.16),
                1.0,
                0.045,
                transform=ax.transAxes,
                facecolor=color,
                edgecolor="none",
                clip_on=False,
            )
        )
        ax.text(0.5, 1.25, group, transform=ax.transAxes, ha="center", va="bottom", fontsize=12)
    figure.suptitle(gene, fontsize=15, x=0.08, y=0.99, ha="left")
    figure.text(0.08, 0.01, category, color=category_color, fontsize=9.5, ha="left", va="bottom")
    figure.subplots_adjust(left=0.09, right=0.98, bottom=0.16, top=0.70, wspace=0.28)
    return figure


def _write_json(path: Path, payload: Mapping[str, Any]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    return str(path)


def run_rna_protein_spearman_analysis(
    output_dir: str | Path,
    *,
    file_path: str | Path | None = None,
    rna_file: str | Path | None = None,
    protein_file: str | Path | None = None,
    metadata_file: str | Path | None = None,
    input_format: str = "auto",
    sheet_name: Any = None,
    rna_sheet_name: Any = None,
    protein_sheet_name: Any = None,
    metadata_sheet_name: Any = None,
    gene_col: Any = None,
    sample_col: Any = None,
    group_col: Any = None,
    pair_col: Any = None,
    rna_col: Any = None,
    protein_col: Any = None,
    rna_gene_col: Any = None,
    protein_gene_col: Any = None,
    metadata_sample_col: Any = None,
    metadata_group_col: Any = None,
    metadata_pair_col: Any = None,
    group_a: Any = "Tumor",
    group_b: Any = "NAT",
    paired_only: bool = False,
    gene_match_case_sensitive: bool = False,
    max_missing_fraction: float = 0.5,
    min_pairs_sample: int = 10,
    min_pairs_gene: int = 5,
    fdr_threshold: float = 0.01,
    paper_sfig3_mode: bool = False,
    samplewise_rna_centering: str = "global_gene_median",
    samplewise_group_missing_filter: bool = True,
    samplewise_missing_strict: bool = True,
    panel_b_rna_centering: str = "none",
    selected_genes: Sequence[str] | str | None = None,
    selection_mode: str = "opposite_direction",
    significance_scope: str = "either",
    max_genes: int = 24,
    annotation_file: str | Path | None = None,
    annotation_sheet_name: Any = None,
    annotation_gene_col: Any = None,
    annotation_category_col: Any = None,
    annotation_color_col: Any = None,
    group_a_color: str = PAPER_GROUP_COLORS[0],
    group_b_color: str = PAPER_GROUP_COLORS[1],
    genes_per_row: int = 4,
    export_formats: Sequence[str] = ("png", "pdf", "svg"),
    dpi: int = 300,
    title_prefix: str = "RNA-protein Spearman correlation",
) -> dict[str, Any]:
    """Calculate and plot sample-wise and gene-wise RNA-protein correlations."""

    max_missing_fraction = float(max_missing_fraction)
    fdr_threshold = float(fdr_threshold)
    min_pairs_sample = int(min_pairs_sample)
    min_pairs_gene = int(min_pairs_gene)
    max_genes = int(max_genes)
    genes_per_row = int(genes_per_row)
    dpi = int(dpi)
    samplewise_rna_centering = str(samplewise_rna_centering).strip().casefold()
    panel_b_rna_centering = str(panel_b_rna_centering).strip().casefold()
    paper_sfig3_mode = bool(paper_sfig3_mode)
    if paper_sfig3_mode:
        fdr_threshold = 0.01
        samplewise_rna_centering = "global_gene_median"
        panel_b_rna_centering = "global_gene_median"
        samplewise_group_missing_filter = True
        samplewise_missing_strict = True
        if not _as_list(selected_genes):
            selected_genes = list(PAPER_SELECTED_GENES)
        significance_scope = "none"
        max_genes = max(max_genes, len(PAPER_SELECTED_GENES))
    if not 0 <= max_missing_fraction < 1:
        raise ValueError("max_missing_fraction must be in [0, 1).")
    if not 0 < fdr_threshold <= 1:
        raise ValueError("fdr_threshold must be in (0, 1].")
    if min_pairs_sample < 3 or min_pairs_gene < 3:
        raise ValueError("min_pairs_sample and min_pairs_gene must each be at least 3.")
    if samplewise_rna_centering not in {"global_gene_median", "none"}:
        raise ValueError(
            "samplewise_rna_centering must be one of: global_gene_median, none."
        )
    if panel_b_rna_centering not in {"global_gene_median", "none"}:
        raise ValueError(
            "panel_b_rna_centering must be one of: global_gene_median, none."
        )
    if not 1 <= max_genes <= 100:
        raise ValueError("max_genes must be between 1 and 100.")
    if not 1 <= genes_per_row <= 8:
        raise ValueError("genes_per_row must be between 1 and 8.")
    export_formats = list(dict.fromkeys(str(item).casefold().lstrip(".") for item in export_formats))
    if not export_formats:
        export_formats = ["pdf"]
    for color in (group_a_color, group_b_color):
        mpl.colors.to_rgba(color)

    mode = str(input_format or "auto").strip().casefold()
    if mode == "auto":
        mode = "long" if file_path else "wide"
    if mode == "long":
        if not file_path:
            raise ValueError("Long input mode requires file_path.")
        rna_matrix, protein_matrix, metadata, display_by_key, input_audit = _load_long_input(
            file_path,
            sheet_name=sheet_name,
            gene_col=gene_col,
            sample_col=sample_col,
            group_col=group_col,
            pair_col=pair_col,
            rna_col=rna_col,
            protein_col=protein_col,
            case_sensitive=bool(gene_match_case_sensitive),
        )
        source_files = [str(Path(file_path).resolve())]
    elif mode == "wide":
        if not rna_file or not protein_file or not metadata_file:
            raise ValueError("Wide input mode requires rna_file, protein_file, and metadata_file.")
        rna_matrix, protein_matrix, metadata, display_by_key, input_audit = _load_wide_input(
            rna_file,
            protein_file,
            metadata_file,
            rna_sheet_name=rna_sheet_name,
            protein_sheet_name=protein_sheet_name,
            metadata_sheet_name=metadata_sheet_name,
            rna_gene_col=rna_gene_col,
            protein_gene_col=protein_gene_col,
            metadata_sample_col=metadata_sample_col,
            metadata_group_col=metadata_group_col,
            metadata_pair_col=metadata_pair_col,
            case_sensitive=bool(gene_match_case_sensitive),
        )
        source_files = [
            str(Path(rna_file).resolve()),
            str(Path(protein_file).resolve()),
            str(Path(metadata_file).resolve()),
        ]
    else:
        raise ValueError("input_format must be auto, long, or wide.")

    available_groups = list(dict.fromkeys(metadata["group"].astype(str)))
    resolved_group_a = _resolve_group(group_a, available_groups, 0)
    resolved_group_b = _resolve_group(group_b, available_groups, 1)
    if resolved_group_a == resolved_group_b:
        raise ValueError("group_a and group_b must be different groups.")
    groups = [resolved_group_a, resolved_group_b]
    metadata, pair_audit = _filter_complete_pairs(
        metadata, resolved_group_a, resolved_group_b, paired_only=bool(paired_only)
    )
    for group in groups:
        if not metadata["group"].eq(group).any():
            raise ValueError(f"No samples remain for group '{group}' after filtering.")
    selected_samples = list(metadata["sample"])
    rna_matrix = rna_matrix.loc[:, selected_samples]
    protein_matrix = protein_matrix.loc[:, selected_samples]

    sample_stats, gene_long, gene_summary, gene_filter, all_points = _calculate_statistics(
        rna_matrix,
        protein_matrix,
        metadata,
        display_by_key,
        groups,
        max_missing_fraction=max_missing_fraction,
        min_pairs_sample=min_pairs_sample,
        min_pairs_gene=min_pairs_gene,
        fdr_threshold=fdr_threshold,
        samplewise_rna_centering=samplewise_rna_centering,
        samplewise_group_missing_filter=bool(samplewise_group_missing_filter),
        samplewise_missing_strict=bool(samplewise_missing_strict),
        panel_b_rna_centering=panel_b_rna_centering,
    )
    selected, selection_audit = _select_genes(
        gene_summary,
        groups,
        selected_genes=_as_list(selected_genes),
        selection_mode=str(selection_mode).strip().casefold(),
        significance_scope=str(significance_scope).strip().casefold(),
        fdr_threshold=fdr_threshold,
        max_genes=max_genes,
    )
    if selected.empty:
        raise ValueError(
            "No genes satisfied the requested selection rule. A/sample-wise statistics were calculated, "
            "but B requires selected genes. Relax significance_scope, change selection_mode, or provide selected_genes."
        )
    annotations, category_order = _category_annotations(
        list(selected["gene"].astype(str)),
        annotation_file,
        annotation_sheet_name=annotation_sheet_name,
        annotation_gene_col=annotation_gene_col,
        annotation_category_col=annotation_category_col,
        annotation_color_col=annotation_color_col,
    )
    selected["category"] = [annotations[str(gene).casefold()][0] for gene in selected["gene"]]
    selected["category_color"] = [annotations[str(gene).casefold()][1] for gene in selected["gene"]]
    selected_names = list(selected["gene"].astype(str))
    selected_points = all_points[
        all_points["gene"].astype(str).str.casefold().isin({gene.casefold() for gene in selected_names})
    ].copy()

    output_root = Path(output_dir)
    result_dir = output_root / "02_results" / "rna_protein_spearman"
    figure_dir = output_root / "03_figures" / "rna_protein_spearman"
    parameter_dir = output_root / "04_parameters"
    report_dir = output_root / "05_reports"
    for directory in (result_dir, figure_dir, parameter_dir, report_dir):
        directory.mkdir(parents=True, exist_ok=True)

    table_paths = {
        "sample_wise_correlations": result_dir / "sample_wise_rna_protein_spearman.csv",
        "gene_wise_correlations_long": result_dir / "gene_wise_rna_protein_spearman_long.csv",
        "gene_wise_comparison": result_dir / "gene_wise_group_comparison.csv",
        "selected_genes": result_dir / "selected_genes_for_panel_b.csv",
        "selected_gene_points": result_dir / "selected_gene_scatter_points.csv",
        "gene_filter_audit": result_dir / "gene_missingness_filter_audit.csv",
        "selection_audit": result_dir / "gene_selection_audit.csv",
        "sample_audit": result_dir / "selected_sample_metadata.csv",
    }
    sample_stats.to_csv(table_paths["sample_wise_correlations"], index=False, encoding="utf-8-sig")
    gene_long.to_csv(table_paths["gene_wise_correlations_long"], index=False, encoding="utf-8-sig")
    gene_summary.to_csv(table_paths["gene_wise_comparison"], index=False, encoding="utf-8-sig")
    selected.to_csv(table_paths["selected_genes"], index=False, encoding="utf-8-sig")
    selected_points.to_csv(table_paths["selected_gene_points"], index=False, encoding="utf-8-sig")
    gene_filter.to_csv(table_paths["gene_filter_audit"], index=False, encoding="utf-8-sig")
    selection_audit.to_csv(table_paths["selection_audit"], index=False, encoding="utf-8-sig")
    metadata.to_csv(table_paths["sample_audit"], index=False, encoding="utf-8-sig")

    group_colors = [group_a_color, group_b_color]
    figure_files: list[str] = []
    individual_rows = []
    with mpl.rc_context(PLOT_RC):
        density_figure = _plot_density_panel(
            sample_stats,
            groups,
            group_colors,
            title=f"A  {title_prefix}: sample-wise distribution",
        )
        density_files = _save_figure(
            density_figure,
            figure_dir / "panel_A_sample_wise_spearman_density",
            export_formats,
            dpi,
        )
        plt.close(density_figure)
        figure_files.extend(density_files)

        panel_b_figure = _plot_multi_gene_panel(
            selected,
            selected_points,
            gene_long,
            groups,
            annotations,
            category_order,
            group_colors,
            title=f"B  {title_prefix}: gene-wise correlations",
            genes_per_row=genes_per_row,
        )
        panel_b_files = _save_figure(
            panel_b_figure,
            figure_dir / "panel_B_gene_wise_spearman_scatters",
            export_formats,
            dpi,
        )
        plt.close(panel_b_figure)
        figure_files.extend(panel_b_files)

        individual_dir = figure_dir / "individual_genes"
        for gene in selected_names:
            category, category_color = annotations[gene.casefold()]
            individual_figure = _plot_individual_gene(
                gene,
                selected_points,
                gene_long,
                groups,
                group_colors,
                category,
                category_color,
            )
            files = _save_figure(
                individual_figure,
                individual_dir / f"{_safe_filename(gene)}_rna_protein_spearman",
                export_formats,
                dpi,
            )
            plt.close(individual_figure)
            figure_files.extend(files)
            row = {"gene": gene, "category": category}
            for path in files:
                row[f"{Path(path).suffix.lstrip('.').casefold()}_file"] = path
            individual_rows.append(row)
    individual_manifest = pd.DataFrame(individual_rows)
    individual_manifest_path = result_dir / "individual_gene_scatter_manifest.csv"
    individual_manifest.to_csv(individual_manifest_path, index=False, encoding="utf-8-sig")

    valid_sample_stats = sample_stats.dropna(subset=["spearman_rho"])
    group_density_summary = []
    for group in groups:
        values = valid_sample_stats.loc[
            valid_sample_stats["group"].eq(group), "spearman_rho"
        ].to_numpy(dtype=float)
        group_density_summary.append(
            {
                "group": group,
                "n": int(len(values)),
                "eligible_gene_count": int(gene_filter[f"{group}_samplewise_kept"].sum()),
                "mean_rho": float(np.mean(values)) if len(values) else None,
                "median_rho": float(np.median(values)) if len(values) else None,
            }
        )
    paper_sfig3_validation = {
        "enabled": paper_sfig3_mode,
        "passed": None,
        "checks": [],
    }
    if paper_sfig3_mode:
        expected_by_position = [
            {
                "sample_count": 110,
                "eligible_gene_count": 9616,
                "mean_rho_3dp": 0.517,
                "median_rho_3dp": 0.525,
            },
            {
                "sample_count": 101,
                "eligible_gene_count": 9614,
                "mean_rho_3dp": 0.395,
                "median_rho_3dp": 0.416,
            },
        ]
        checks = []
        for observed, expected in zip(group_density_summary, expected_by_position):
            checks.append(
                {
                    "group": observed["group"],
                    "observed": observed,
                    "expected": expected,
                    "passed": bool(
                        observed["n"] == expected["sample_count"]
                        and observed["eligible_gene_count"] == expected["eligible_gene_count"]
                        and round(float(observed["mean_rho"]), 3) == expected["mean_rho_3dp"]
                        and round(float(observed["median_rho"]), 3) == expected["median_rho_3dp"]
                    ),
                }
            )
        checks.append(
            {
                "check": "panel_b_gene_order",
                "observed": selected_names,
                "expected": PAPER_SELECTED_GENES,
                "passed": selected_names == PAPER_SELECTED_GENES,
            }
        )
        panel_b_gene_medians = (
            selected_points.groupby("gene_key", observed=True)["rna_expression"]
            .median()
            .dropna()
        )
        max_abs_panel_b_median = (
            float(panel_b_gene_medians.abs().max())
            if len(panel_b_gene_medians)
            else None
        )
        checks.append(
            {
                "check": "panel_b_rna_gene_median_centering",
                "observed": {
                    "transform": panel_b_rna_centering,
                    "genes_checked": int(len(panel_b_gene_medians)),
                    "max_absolute_gene_median": max_abs_panel_b_median,
                    "negative_value_count": int(
                        pd.to_numeric(
                            selected_points["rna_expression"], errors="coerce"
                        ).lt(0).sum()
                    ),
                },
                "expected": {
                    "transform": "global_gene_median",
                    "genes_checked": len(PAPER_SELECTED_GENES),
                    "max_absolute_gene_median_tolerance": 1e-10,
                },
                "passed": bool(
                    panel_b_rna_centering == "global_gene_median"
                    and len(panel_b_gene_medians) == len(PAPER_SELECTED_GENES)
                    and max_abs_panel_b_median is not None
                    and max_abs_panel_b_median <= 1e-10
                ),
            }
        )
        paper_sfig3_validation = {
            "enabled": True,
            "passed": all(item["passed"] for item in checks),
            "checks": checks,
        }
    parameters = {
        "analysis": "RNA-protein Spearman correlation",
        "paper_reference": {
            "title": "Proteogenomic characterization reveals therapeutic vulnerabilities in lung adenocarcinoma",
            "doi": "10.1016/j.cell.2020.06.013",
            "reference_panel": "Supplementary Figure S3A/B",
        },
        "source_files": source_files,
        "input_format": mode,
        "input_audit": input_audit,
        "groups": groups,
        "pairing_audit": pair_audit,
        "gene_match_case_sensitive": bool(gene_match_case_sensitive),
        "max_missing_fraction": max_missing_fraction,
        "min_pairs_sample": min_pairs_sample,
        "min_pairs_gene": min_pairs_gene,
        "paper_sfig3_mode": paper_sfig3_mode,
        "samplewise_rna_centering": samplewise_rna_centering,
        "panel_b_rna_centering": panel_b_rna_centering,
        "samplewise_group_missing_filter": bool(samplewise_group_missing_filter),
        "samplewise_missing_strict": bool(samplewise_missing_strict),
        "fdr_method": "Benjamini-Hochberg independently within each group",
        "fdr_threshold": fdr_threshold,
        "selection_mode": str(selection_mode).strip().casefold(),
        "significance_scope": str(significance_scope).strip().casefold(),
        "explicit_selected_genes": _as_list(selected_genes),
        "selected_gene_count": int(len(selected)),
        "selected_genes": selected_names,
        "paper_sfig3_validation": paper_sfig3_validation,
        "genes_per_row": genes_per_row,
        "group_colors": {groups[0]: group_colors[0], groups[1]: group_colors[1]},
        "export_formats": export_formats,
        "dpi": dpi,
        "trend_line_note": "Dashed least-squares line is visual only; reported coefficient and p-value are Spearman statistics.",
    }
    parameter_path = parameter_dir / "rna_protein_spearman_parameters.json"
    _write_json(parameter_path, parameters)

    summary = {
        "status": "completed",
        "groups": groups,
        "selected_sample_counts": pair_audit["group_sample_counts"],
        "shared_gene_count_before_missing_filter": int(len(gene_filter)),
        "retained_gene_count": int(gene_filter["kept"].sum()),
        "selected_gene_count": int(len(selected)),
        "selected_genes": selected_names,
        "sample_wise_summary": group_density_summary,
        "paper_sfig3_validation": paper_sfig3_validation,
        "table_files": {key: str(value) for key, value in table_paths.items()},
        "individual_gene_manifest": str(individual_manifest_path),
        "figure_files": figure_files,
        "parameter_file": str(parameter_path),
    }
    summary_path = result_dir / "rna_protein_spearman_summary.json"
    _write_json(summary_path, summary)

    report_path = report_dir / "rna_protein_spearman_report.md"
    report_lines = [
        "# RNA-protein Spearman correlation analysis",
        "",
        "This analysis reproduces the statistical structure of Supplementary Figure S3A/B from ",
        "Gillette et al. (Cell, 2020; doi:10.1016/j.cell.2020.06.013).",
        "",
        "## Method",
        "",
        f"- Groups: `{groups[0]}` and `{groups[1]}`.",
        f"- Genes were retained when missingness was no greater than {max_missing_fraction:.3f} in both RNA and protein matrices.",
        "- Panel A subtracts each RNA gene's median across all selected samples, keeps protein on its input ratio scale, then calculates Spearman correlation across eligible genes for every sample.",
        f"- Panel A missingness is evaluated {'within each group' if samplewise_group_missing_filter else 'across all selected samples'} using {'strictly less than' if samplewise_missing_strict else 'less than or equal to'} the recorded threshold.",
        f"- Panel B RNA display transform: `{panel_b_rna_centering}`; protein values remain on the input two-component-normalized TMT ratio scale.",
        "- Panel B uses a Spearman correlation across samples for every gene, calculated independently in each group.",
        f"- Gene-wise p-values were adjusted by Benjamini-Hochberg within each group (selection FDR threshold {fdr_threshold:g}).",
        f"- Selection mode: `{selection_mode}`; significance scope: `{significance_scope}`.",
        "- Dashed regression lines are visual guides only; all reported correlation coefficients and p-values are Spearman results.",
        "",
        "## Result summary",
        "",
        f"- Retained genes: {int(gene_filter['kept'].sum())} / {len(gene_filter)} shared genes.",
        f"- Selected genes in Panel B: {len(selected_names)} ({', '.join(selected_names)}).",
    ]
    for item in group_density_summary:
        if item["n"]:
            report_lines.append(
                f"- {item['group']}: {item['n']} valid sample-wise correlations across "
                f"{item['eligible_gene_count']} eligible genes; mean ρ={item['mean_rho']:.3f}, "
                f"median ρ={item['median_rho']:.3f}."
            )
    report_lines.extend(
        [
            "",
            "## Outputs",
            "",
            "- `sample_wise_rna_protein_spearman.csv`: Panel A values.",
            "- `gene_wise_rna_protein_spearman_long.csv`: group-specific gene statistics and BH FDR.",
            "- `gene_wise_group_comparison.csv`: side-by-side group comparison and Δρ.",
            "- `selected_gene_scatter_points.csv`: exact points displayed in Panel B and individual plots.",
            "- `individual_gene_scatter_manifest.csv`: one row per selected gene with figure paths.",
            "",
        ]
    )
    report_path.write_text("\n".join(report_lines), encoding="utf-8")

    all_files = [
        *(str(value) for value in table_paths.values()),
        str(individual_manifest_path),
        *figure_files,
        str(parameter_path),
        str(summary_path),
        str(report_path),
    ]
    summary["files"] = list(dict.fromkeys(all_files))
    summary["report_file"] = str(report_path)
    return summary


__all__ = [
    "PAPER_CATEGORY_COLORS",
    "PAPER_GENE_CATEGORIES",
    "PAPER_SELECTED_GENES",
    "run_rna_protein_spearman_analysis",
]
