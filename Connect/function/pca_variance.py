"""PCA explained-variance helpers for Gene2DiseaseTools.

The functions here are intentionally small and dependency-light so they can be
used by the GUI analysis workflow and by the constrained Agent task solver.
They calculate PCA variance as a Gene2DiseaseTools-owned operation rather than
letting the Agent run ad hoc PCA code.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from typing import Any, Dict, Iterable, List, Optional

import numpy as np
import pandas as pd


SAMPLE_ID_COLUMNS = (
    "sample",
    "sample_id",
    "sampleid",
    "sample_name",
    "name",
    "projid",
    "subject",
    "subject_id",
)


def sample_order_from_metadata_table(metadata: pd.DataFrame) -> List[str]:
    """Return sample IDs from the first recognizable metadata ID column."""
    if metadata is None or metadata.empty:
        return []
    lowered = {str(col).strip().lower(): col for col in metadata.columns}
    chosen = None
    for candidate in SAMPLE_ID_COLUMNS:
        if candidate in lowered:
            chosen = lowered[candidate]
            break
    if chosen is None:
        chosen = metadata.columns[0]
    values = metadata[chosen].dropna().astype(str).str.strip()
    return [value for value in values.tolist() if value]


def _duplicate_aware_sample_order(columns: Iterable[Any], sample_order: Iterable[str]) -> List[str]:
    """Map repeated sample IDs to pandas-mangled duplicate columns deterministically."""
    column_names = [str(col).strip() for col in columns]
    if not sample_order:
        return column_names

    by_base: Dict[str, List[str]] = defaultdict(list)
    for col in column_names:
        base = col.split(".")[0]
        by_base[base].append(col)
    for values in by_base.values():
        values.sort(key=lambda value: (0 if "." not in value else 1, value))

    used = Counter()
    ordered: List[str] = []
    for raw_sample in sample_order:
        sample = str(raw_sample).strip()
        if not sample:
            continue
        choices = by_base.get(sample, [])
        index = used[sample]
        used[sample] += 1
        if index < len(choices):
            ordered.append(choices[index])

    if len(ordered) >= 2:
        return ordered
    return column_names


def _numeric_expression_frame(
    data: pd.DataFrame,
    sample_order: Optional[Iterable[str]] = None,
) -> pd.DataFrame:
    """Extract numeric sample columns from a feature-by-sample expression table."""
    if data is None or data.empty:
        return pd.DataFrame()

    numeric = data.apply(pd.to_numeric, errors="coerce")
    numeric_fraction = numeric.notna().mean(axis=0)
    candidate_cols = [
        col for col in data.columns
        if numeric_fraction.get(col, 0.0) >= 0.8
    ]
    if len(candidate_cols) < 2 and len(data.columns) > 1:
        tail = data.iloc[:, 1:].apply(pd.to_numeric, errors="coerce")
        candidate_cols = [
            col for col in tail.columns
            if tail[col].notna().mean() >= 0.8
        ]
        numeric = data[candidate_cols].apply(pd.to_numeric, errors="coerce")
    else:
        numeric = numeric[candidate_cols]

    if numeric.shape[1] < 2:
        return pd.DataFrame()

    ordered_cols = _duplicate_aware_sample_order(numeric.columns, sample_order or [])
    ordered_cols = [col for col in ordered_cols if col in numeric.columns]
    if len(ordered_cols) >= 2:
        numeric = numeric[ordered_cols]

    numeric = numeric.loc[numeric.notna().sum(axis=1) >= 2]
    return numeric


def _prepare_pca_matrix(
    expression: pd.DataFrame,
    *,
    transform: str = "log10p1",
    sample_order: Optional[Iterable[str]] = None,
) -> np.ndarray:
    """Return a samples-by-features matrix ready for centered PCA."""
    numeric = _numeric_expression_frame(expression, sample_order)
    if numeric.shape[0] < 2 or numeric.shape[1] < 2:
        raise ValueError("PCA variance requires at least two features and two samples.")

    matrix = numeric.to_numpy(dtype=float).T
    transform_key = str(transform or "none").strip().lower()
    if transform_key in {"log10p1", "log10_plus_1", "log10"}:
        if np.nanmin(matrix) < -1:
            raise ValueError("log10(x + 1) cannot be applied when values below -1 are present.")
        matrix = np.log10(matrix + 1.0)
    elif transform_key in {"log2p1", "log2_plus_1", "log2"}:
        if np.nanmin(matrix) < -1:
            raise ValueError("log2(x + 1) cannot be applied when values below -1 are present.")
        matrix = np.log2(matrix + 1.0)
    elif transform_key in {"lnp1", "log1p", "natural_log_plus_1"}:
        if np.nanmin(matrix) < -1:
            raise ValueError("log1p cannot be applied when values below -1 are present.")
        matrix = np.log1p(matrix)
    elif transform_key in {"none", "raw", "identity", ""}:
        pass
    else:
        raise ValueError(f"Unsupported PCA transform: {transform}")

    finite_counts = np.isfinite(matrix).sum(axis=0)
    matrix = matrix[:, finite_counts >= 2]
    if matrix.shape[0] < 2 or matrix.shape[1] < 2:
        raise ValueError("PCA variance requires at least two finite samples and features.")

    col_means = np.nanmean(matrix, axis=0)
    missing_rows, missing_cols = np.where(~np.isfinite(matrix))
    if missing_rows.size:
        matrix[missing_rows, missing_cols] = col_means[missing_cols]

    matrix = matrix - matrix.mean(axis=0, keepdims=True)
    return matrix


def compute_pc1_variance_percent(
    expression: pd.DataFrame,
    *,
    transform: str = "log10p1",
    denominator: str = "all",
    top_n: int = 5,
    sample_order: Optional[Iterable[str]] = None,
) -> Dict[str, Any]:
    """Compute PC1 explained variance percentage from an expression matrix.

    Parameters
    ----------
    expression:
        Feature-by-sample expression table. Non-numeric feature ID columns are
        ignored; samples become PCA observations.
    transform:
        One of ``log10p1``, ``log2p1``, ``lnp1``, or ``raw``/``none``.
    denominator:
        ``all`` uses all available components as the denominator. ``top_n``
        uses only the first ``top_n`` components; this is included for
        benchmark compatibility when a task was generated from a truncated PCA
        workflow.
    top_n:
        Number of leading components for the ``top_n`` denominator.
    sample_order:
        Optional metadata sample ID order. It is used only to align duplicate
        sample names consistently; PCA variance is otherwise order-invariant.
    """
    matrix = _prepare_pca_matrix(expression, transform=transform, sample_order=sample_order)
    singular_values = np.linalg.svd(matrix, full_matrices=False, compute_uv=False)
    eigen_values = (singular_values ** 2) / max(matrix.shape[0] - 1, 1)
    if not np.isfinite(eigen_values).any() or float(np.nansum(eigen_values)) <= 0:
        raise ValueError("PCA variance is zero or non-finite.")

    denominator_key = str(denominator or "all").strip().lower()
    if denominator_key in {"top_n", "top", "first_n"}:
        n = max(1, min(int(top_n or 1), len(eigen_values)))
        total = float(np.nansum(eigen_values[:n]))
        denominator_label = f"top_{n}"
    else:
        n = len(eigen_values)
        total = float(np.nansum(eigen_values))
        denominator_label = "all_components"
    if total <= 0:
        raise ValueError("PCA denominator variance is zero.")

    pc1_percent = float(eigen_values[0] / total * 100.0)
    all_total = float(np.nansum(eigen_values))
    all_pc1_percent = float(eigen_values[0] / all_total * 100.0) if all_total > 0 else np.nan
    component_percent = [
        float(value / all_total * 100.0) if all_total > 0 else np.nan
        for value in eigen_values[: min(10, len(eigen_values))]
    ]
    return {
        "pc1_variance_percent": pc1_percent,
        "pc1_variance_percent_all_components": all_pc1_percent,
        "component_variance_percent_all_components": component_percent,
        "denominator": denominator_label,
        "transform": transform,
        "top_n": int(n),
        "sample_count": int(matrix.shape[0]),
        "feature_count": int(matrix.shape[1]),
    }
