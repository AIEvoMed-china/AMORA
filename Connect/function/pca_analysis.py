"""Headless PCA preparation shared by the AMORA GUI and Agent workflows.

The Agent must calculate PCA from sample-level expression matrices, never from
differential-result p-value tables.  This module keeps matrix preparation,
missing-value handling, feature standardization, joint-dataset alignment, and
score calculation independent of Qt so every execution surface uses the same
rules.
"""

from __future__ import annotations

from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd


def _clean_feature_key(value: Any) -> str:
    if value is None:
        return ""
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    text = str(value).strip()
    if text.casefold() in {"", "nan", "none", "null", "<na>"}:
        return ""
    return text.upper()


def normalize_pca_transform(value: Any) -> str:
    """Return the canonical PCA transform name."""
    key = str(value or "identity").strip().casefold().replace(" ", "")
    aliases = {
        "": "identity",
        "none": "identity",
        "raw": "identity",
        "identity": "identity",
        "as_provided": "identity",
        "provided": "identity",
        "log2": "log2p1",
        "log2p1": "log2p1",
        "log2(x+1)": "log2p1",
        "log2_plus_1": "log2p1",
        "log10": "log10p1",
        "log10p1": "log10p1",
        "log10(x+1)": "log10p1",
        "log10_plus_1": "log10p1",
        "ln": "log1p",
        "lnp1": "log1p",
        "log1p": "log1p",
    }
    if key not in aliases:
        raise ValueError(f"Unsupported PCA transform: {value}")
    return aliases[key]


def pca_transform_for_data_scale(
    data_scale: Any,
    *,
    is_log2: Optional[bool] = None,
) -> str:
    """Resolve the default PCA transform from a recorded expression scale."""
    if is_log2 is True:
        return "identity"
    text = str(data_scale or "").strip().casefold().replace("-", "_").replace(" ", "_")
    if any(token in text for token in ("log2", "logged", "log_transformed")):
        return "identity"
    if any(token in text for token in ("raw_count", "count", "unlogged", "linear")):
        return "log2p1"
    return "identity"


def _apply_transform(matrix: pd.DataFrame, transform: str) -> pd.DataFrame:
    canonical = normalize_pca_transform(transform)
    values = matrix.to_numpy(dtype=float)
    finite = values[np.isfinite(values)]
    if canonical != "identity" and finite.size and float(np.min(finite)) < -1.0:
        raise ValueError(f"{canonical} cannot be applied when expression values below -1 are present.")
    if canonical == "log2p1":
        values = np.log2(values + 1.0)
    elif canonical == "log10p1":
        values = np.log10(values + 1.0)
    elif canonical == "log1p":
        values = np.log1p(values)
    return pd.DataFrame(values, index=matrix.index, columns=matrix.columns)


def prepare_pca_feature_matrix(
    expression: pd.DataFrame,
    *,
    feature_ids: Optional[Iterable[Any]] = None,
    sample_order: Optional[Sequence[str]] = None,
    transform: str = "identity",
    feature_zscore: bool = True,
    max_missing_fraction: float = 0.20,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    """Return a finite feature-by-sample matrix suitable for PCA.

    Duplicate feature identifiers are averaged.  Missing values use ``-1`` as
    a recognized AMORA sentinel, genes above ``max_missing_fraction`` are
    removed, and remaining gaps are filled by the within-gene mean.
    """
    if expression is None or expression.empty:
        raise ValueError("PCA requires a non-empty expression matrix.")
    matrix = pd.DataFrame(expression).copy()
    if sample_order:
        missing_samples = [sample for sample in sample_order if sample not in matrix.columns]
        if missing_samples:
            raise ValueError(f"PCA samples are missing from the expression matrix: {missing_samples}")
        matrix = matrix[list(sample_order)]
    if matrix.shape[1] < 2:
        raise ValueError("PCA requires at least two samples.")

    if feature_ids is None:
        identifiers = pd.Series(matrix.index, index=matrix.index)
    else:
        identifiers = pd.Series(list(feature_ids), index=matrix.index)
        if len(identifiers) != len(matrix):
            raise ValueError("feature_ids length does not match the expression matrix row count.")
    keys = identifiers.map(_clean_feature_key)
    valid_key = keys.ne("")
    matrix = matrix.loc[valid_key].copy()
    matrix.index = keys.loc[valid_key].tolist()
    matrix = matrix.apply(pd.to_numeric, errors="coerce").astype(float)
    matrix = matrix.mask(matrix.eq(-1.0))
    duplicate_row_count = int(matrix.index.duplicated(keep=False).sum())
    matrix = matrix.groupby(level=0, sort=False).mean()

    input_feature_count = int(matrix.shape[0])
    missing_fraction = matrix.isna().mean(axis=1)
    min_valid = min(2, matrix.shape[1])
    keep = missing_fraction.le(float(max_missing_fraction)) & matrix.notna().sum(axis=1).ge(min_valid)
    matrix = matrix.loc[keep]
    if matrix.shape[0] < 2:
        raise ValueError("PCA requires at least two features after missing-value filtering.")
    missing_before_fill = int(matrix.isna().sum().sum())
    row_means = matrix.mean(axis=1, skipna=True)
    matrix = matrix.T.fillna(row_means).T
    matrix = _apply_transform(matrix, transform)

    finite_mask = np.isfinite(matrix.to_numpy(dtype=float)).all(axis=1)
    matrix = matrix.loc[finite_mask]
    zero_variance_count = 0
    if feature_zscore:
        row_std = matrix.std(axis=1, ddof=1)
        valid_std = row_std.gt(0) & np.isfinite(row_std)
        zero_variance_count = int((~valid_std).sum())
        matrix = matrix.loc[valid_std]
        row_std = row_std.loc[valid_std]
        matrix = matrix.sub(matrix.mean(axis=1), axis=0).div(row_std, axis=0)
    else:
        row_var = matrix.var(axis=1, ddof=1)
        valid_var = row_var.gt(0) & np.isfinite(row_var)
        zero_variance_count = int((~valid_var).sum())
        matrix = matrix.loc[valid_var]
    if matrix.shape[0] < 2:
        raise ValueError("PCA requires at least two non-zero-variance features.")

    sample_qc = pd.DataFrame({
        "sample": matrix.columns.astype(str),
        "feature_count_used": int(matrix.shape[0]),
        "mean": [float(matrix[column].mean()) for column in matrix.columns],
        "median": [float(matrix[column].median()) for column in matrix.columns],
        "std": [float(matrix[column].std(ddof=1)) for column in matrix.columns],
    })
    audit = {
        "input_feature_count": input_feature_count,
        "retained_feature_count": int(matrix.shape[0]),
        "sample_count": int(matrix.shape[1]),
        "duplicate_feature_rows_aggregated": duplicate_row_count,
        "missing_values_mean_imputed": missing_before_fill,
        "max_missing_fraction": float(max_missing_fraction),
        "zero_variance_features_removed": zero_variance_count,
        "transform": normalize_pca_transform(transform),
        "feature_standardization": "within_dataset_gene_zscore" if feature_zscore else "none",
    }
    return matrix, sample_qc, audit


def calculate_pca_scores(
    feature_matrix: pd.DataFrame,
    *,
    sample_metadata: Optional[pd.DataFrame] = None,
    component_count: int = 3,
    matrix_kind: str = "feature_zscore_expression",
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Calculate one PCA coordinate system from a feature-by-sample matrix."""
    matrix = pd.DataFrame(feature_matrix).copy()
    if matrix.shape[0] < 2 or matrix.shape[1] < 2:
        raise ValueError("PCA requires at least two features and two samples.")
    sample_matrix = matrix.T.to_numpy(dtype=float)
    if not np.isfinite(sample_matrix).all():
        raise ValueError("PCA matrix contains non-finite values after preparation.")
    sample_matrix = sample_matrix - sample_matrix.mean(axis=0, keepdims=True)
    u, singular_values, _ = np.linalg.svd(sample_matrix, full_matrices=False)
    available = min(int(component_count), u.shape[1], len(singular_values))
    if available < 2:
        raise ValueError("PCA requires at least two available components.")
    scores = u[:, :available] * singular_values[:available]
    eigen_values = (singular_values ** 2) / max(sample_matrix.shape[0] - 1, 1)
    total_variance = float(np.sum(eigen_values))
    if not np.isfinite(total_variance) or total_variance <= 0:
        raise ValueError("PCA variance is zero or non-finite.")
    variance_percent = eigen_values / total_variance * 100.0

    result = pd.DataFrame({"sample": matrix.columns.astype(str)})
    for index in range(available):
        result[f"PC{index + 1}"] = scores[:, index]
        result[f"PC{index + 1}_variance_percent"] = float(variance_percent[index])
    result["feature_count_used"] = int(matrix.shape[0])
    result["matrix_kind"] = str(matrix_kind)

    if sample_metadata is not None and not sample_metadata.empty:
        metadata = sample_metadata.copy()
        if "sample" not in metadata.columns:
            raise ValueError("PCA sample metadata requires a sample column.")
        metadata["sample"] = metadata["sample"].astype(str)
        if metadata["sample"].duplicated().any():
            raise ValueError("PCA sample metadata contains duplicate sample identifiers.")
        result = result.merge(metadata, on="sample", how="left", validate="one_to_one")
    if "group" not in result.columns:
        result["group"] = "Samples"

    audit = {
        "sample_count": int(matrix.shape[1]),
        "feature_count_used": int(matrix.shape[0]),
        "component_count": int(available),
        "variance_denominator": "all_available_components",
        "component_variance_percent": {
            f"PC{index + 1}": float(variance_percent[index])
            for index in range(available)
        },
        "matrix_kind": str(matrix_kind),
    }
    return result, audit


def build_joint_pca(
    datasets: Sequence[Mapping[str, Any]],
    *,
    max_missing_fraction: float = 0.20,
    min_common_features: int = 2,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    """Build one joint PCA for independently normalized datasets.

    Every dataset is transformed and gene-standardized independently, then the
    common retained features are concatenated and decomposed once.  Independent
    PCA coordinates are never overlaid.
    """
    if len(datasets) < 2:
        raise ValueError("Joint PCA requires at least two dataset definitions.")

    prepared: List[pd.DataFrame] = []
    metadata_tables: List[pd.DataFrame] = []
    sample_qc_tables: List[pd.DataFrame] = []
    dataset_audits: List[Dict[str, Any]] = []
    used_labels = set()
    for position, definition in enumerate(datasets, 1):
        label = str(definition.get("dataset_label") or f"Dataset_{position}").strip()
        if not label or label in used_labels:
            raise ValueError("Joint PCA dataset labels must be non-empty and unique.")
        used_labels.add(label)
        expression = pd.DataFrame(definition.get("expression")).copy()
        sample_order = [str(value) for value in definition.get("sample_order") or expression.columns]
        metadata = pd.DataFrame(definition.get("sample_metadata")).copy()
        if metadata.empty or "sample" not in metadata.columns:
            raise ValueError(f"Joint PCA dataset {label} requires sample metadata with a sample column.")
        if "condition" not in metadata.columns and "group" in metadata.columns:
            metadata["condition"] = metadata["group"]
        if "condition" not in metadata.columns:
            raise ValueError(f"Joint PCA dataset {label} requires a condition/group column.")

        matrix, sample_qc, prep_audit = prepare_pca_feature_matrix(
            expression,
            feature_ids=definition.get("feature_ids"),
            sample_order=sample_order,
            transform=definition.get("transform", "identity"),
            feature_zscore=True,
            max_missing_fraction=max_missing_fraction,
        )
        renamed = {sample: f"{label}::{sample}" for sample in matrix.columns}
        matrix = matrix.rename(columns=renamed)
        metadata = metadata.copy()
        metadata["sample"] = metadata["sample"].astype(str)
        metadata = metadata[metadata["sample"].isin(sample_order)].drop_duplicates("sample", keep="first")
        metadata["original_sample"] = metadata["sample"]
        metadata["sample"] = metadata["sample"].map(renamed)
        metadata["dataset"] = label
        metadata["condition"] = metadata["condition"].astype(str)
        metadata["group"] = metadata["dataset"] + " | " + metadata["condition"]
        sample_qc = sample_qc.copy()
        sample_qc["sample"] = sample_qc["sample"].map(renamed)
        sample_qc["dataset"] = label
        sample_qc = sample_qc.merge(
            metadata[["sample", "condition", "group"]],
            on="sample",
            how="left",
            validate="one_to_one",
        )
        sample_qc_tables.append(sample_qc)
        metadata_tables.append(metadata)
        prepared.append(matrix)
        dataset_audits.append({"dataset_label": label, **prep_audit})

    common = set(prepared[0].index)
    for matrix in prepared[1:]:
        common.intersection_update(matrix.index)
    common_features = sorted(common)
    if len(common_features) < int(min_common_features):
        raise ValueError(
            f"Joint PCA retained {len(common_features)} common features; "
            f"at least {int(min_common_features)} are required."
        )
    joint_matrix = pd.concat([matrix.loc[common_features] for matrix in prepared], axis=1)
    metadata = pd.concat(metadata_tables, ignore_index=True)
    metadata = (
        metadata.set_index("sample")
        .loc[joint_matrix.columns]
        .rename_axis("sample")
        .reset_index()
    )
    scores, score_audit = calculate_pca_scores(
        joint_matrix,
        sample_metadata=metadata,
        matrix_kind="common_feature_within_dataset_zscore_expression",
    )
    common_table = pd.DataFrame({"feature": common_features})
    sample_qc = pd.concat(sample_qc_tables, ignore_index=True)
    sample_qc["feature_count_used"] = len(common_features)
    audit = {
        "analysis": "joint_pca_one_coordinate_system",
        "dataset_count": len(prepared),
        "datasets": dataset_audits,
        "common_feature_count": len(common_features),
        "combined_sample_count": int(joint_matrix.shape[1]),
        "joint_standardization": "within_dataset_gene_zscore",
        **score_audit,
    }
    return scores, common_table, metadata, sample_qc, audit
