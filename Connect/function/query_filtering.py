"""Shared row-selection helpers for pathway queries and result exports."""

from __future__ import annotations

from typing import Iterable, Optional

import numpy as np
import pandas as pd


ADJUSTED_PVALUE_COLUMNS = (
    "fisher_padj",
    "padj",
    "omnibus_padj",
    "anova_padj",
    "adj_p_value",
    "adjusted_pvalue",
    "adjusted_p_value",
    "fdr",
    "qvalue",
    "q_value",
)

NOMINAL_PVALUE_COLUMNS = (
    "fisher_pvalue",
    "pvalue",
    "omnibus_pvalue",
    "anova_pvalue",
    "p_value",
    "p.value",
)

LOG2FC_COLUMNS = (
    "log2fc",
    "mean_log2fc",
    "logfc",
    "log_fold_change",
)


def _column_lookup(frame: pd.DataFrame) -> dict[str, object]:
    return {str(column).strip().casefold(): column for column in frame.columns}


def find_first_column(
    frame: pd.DataFrame,
    candidates: Iterable[str],
    preferred: Optional[str] = None,
) -> Optional[object]:
    """Return the first numeric candidate, honoring an explicit column name."""
    lookup = _column_lookup(frame)
    ordered = []
    if preferred:
        ordered.append(str(preferred).strip())
    ordered.extend(candidates)
    seen = set()
    for candidate in ordered:
        key = str(candidate).strip().casefold()
        if not key or key in seen or key not in lookup:
            continue
        seen.add(key)
        column = lookup[key]
        if pd.to_numeric(frame[column], errors="coerce").notna().any():
            return column
    return None


def stratum_pvalue_columns(frame: pd.DataFrame) -> list[object]:
    """Return raw per-stratum P-value columns such as pvalue_male/female."""
    columns = []
    for column in frame.columns:
        key = str(column).strip().casefold()
        if not (key.startswith("pvalue_") or key.startswith("p_value_")):
            continue
        if any(token in key for token in ("padj", "adjusted", "fdr", "qvalue")):
            continue
        if pd.to_numeric(frame[column], errors="coerce").notna().any():
            columns.append(column)
    return columns


def select_pathway_query_rows(
    frame: pd.DataFrame,
    identifier_col: object,
    *,
    filter_enabled: bool = True,
    mode: str = "adjusted",
    threshold: float = 0.05,
    significance_col: Optional[str] = None,
    top_n: int = 500,
) -> tuple[pd.DataFrame, dict]:
    """Select rows for annotation without silently changing resource inputs."""
    if identifier_col not in frame.columns:
        raise ValueError(f"Identifier column not found: {identifier_col}")
    if threshold < 0:
        raise ValueError("The pathway-query threshold cannot be negative.")
    if top_n <= 0:
        raise ValueError("Top N must be greater than zero.")

    work = frame.copy()
    mode = str(mode or "adjusted").strip().casefold()
    info = {
        "filter_enabled": bool(filter_enabled),
        "filter_mode": mode if filter_enabled else "none",
        "identifier_column": str(identifier_col),
        "table_rows": int(len(work)),
        "selected_rows": int(len(work)),
        "threshold_column": "",
        "threshold_columns": [],
        "threshold": None,
        "top_n": None,
        "threshold_kind": "",
        "differential_result_detected": False,
        "selection_note": "No pathway input filter was applied.",
    }
    if not filter_enabled:
        return work, info

    selected = work
    if mode == "adjusted":
        column = find_first_column(work, ADJUSTED_PVALUE_COLUMNS, significance_col)
        if column is None:
            info["selection_note"] = (
                "No adjusted P/FDR column was available; the input is treated as an explicit feature list."
            )
            return selected, info
        numeric = pd.to_numeric(work[column], errors="coerce")
        selected = work.loc[numeric <= threshold]
        info.update({
            "threshold_column": str(column),
            "threshold_columns": [str(column)],
            "threshold": float(threshold),
            "threshold_kind": "adjusted",
            "differential_result_detected": True,
            "selection_note": f"Selected rows with {column} <= {threshold}.",
        })
    elif mode == "nominal":
        column = find_first_column(work, NOMINAL_PVALUE_COLUMNS, significance_col)
        if column is None:
            info["selection_note"] = (
                "No raw P-value column was available; the input is treated as an explicit feature list."
            )
            return selected, info
        numeric = pd.to_numeric(work[column], errors="coerce")
        selected = work.loc[numeric <= threshold]
        info.update({
            "threshold_column": str(column),
            "threshold_columns": [str(column)],
            "threshold": float(threshold),
            "threshold_kind": "nominal",
            "differential_result_detected": True,
            "selection_note": f"Selected rows with {column} <= {threshold}.",
        })
    elif mode == "any_stratum":
        columns = stratum_pvalue_columns(work)
        if not columns:
            info["selection_note"] = (
                "No per-stratum raw P-value columns were available; the input is treated as an explicit feature list."
            )
            return selected, info
        mask = pd.Series(False, index=work.index)
        for column in columns:
            mask |= pd.to_numeric(work[column], errors="coerce") <= threshold
        selected = work.loc[mask]
        info.update({
            "threshold_column": "any_stratum",
            "threshold_columns": [str(column) for column in columns],
            "threshold": float(threshold),
            "threshold_kind": "any_stratum_nominal",
            "differential_result_detected": True,
            "selection_note": (
                f"Selected rows where any of {', '.join(map(str, columns))} <= {threshold}."
            ),
        })
    elif mode == "top_n":
        column = find_first_column(
            work,
            (*ADJUSTED_PVALUE_COLUMNS, *NOMINAL_PVALUE_COLUMNS, *LOG2FC_COLUMNS),
            significance_col,
        )
        if column is None:
            info["selection_note"] = (
                "No numeric ranking column was available; the input is treated as an explicit feature list."
            )
            return selected, info
        numeric = pd.to_numeric(work[column], errors="coerce")
        key = str(column).strip().casefold()
        ascending = key not in {name.casefold() for name in LOG2FC_COLUMNS}
        rank_value = numeric if ascending else numeric.abs()
        valid = rank_value.dropna().sort_values(ascending=ascending).head(int(top_n)).index
        selected = work.loc[valid]
        info.update({
            "threshold_column": str(column),
            "threshold_columns": [str(column)],
            "top_n": int(top_n),
            "threshold_kind": "top_n",
            "differential_result_detected": True,
            "selection_note": f"Selected top {top_n} rows by {column}.",
        })
    else:
        raise ValueError(f"Unsupported pathway input filter mode: {mode}")

    info["selected_rows"] = int(len(selected))
    return selected, info


def filter_statistical_results(
    frame: pd.DataFrame,
    *,
    use_significance: bool = True,
    significance_kind: str = "adjusted",
    significance_threshold: float = 0.05,
    use_log2fc: bool = True,
    log2fc_threshold: float = 1.0,
    use_base_mean: bool = False,
    base_mean_threshold: float = 10.0,
) -> tuple[pd.DataFrame, dict]:
    """Apply selected significance, effect-size, and baseMean filters with AND."""
    if not use_significance and not use_log2fc and not use_base_mean:
        raise ValueError("Select at least one export filter: P value, |log2FC|, or baseMean.")
    thresholds = [significance_threshold, log2fc_threshold, base_mean_threshold]
    if any(not np.isfinite(value) or value < 0 for value in thresholds):
        raise ValueError("Export thresholds must be finite and non-negative.")

    mask = pd.Series(True, index=frame.index)
    info = {
        "input_rows": int(len(frame)),
        "use_significance": bool(use_significance),
        "significance_kind": str(significance_kind or "adjusted"),
        "significance_column": "",
        "significance_threshold": None,
        "use_log2fc": bool(use_log2fc),
        "log2fc_column": "",
        "log2fc_threshold": None,
        "use_base_mean": bool(use_base_mean),
        "base_mean_column": "",
        "base_mean_threshold": None,
    }
    if use_significance:
        kind = str(significance_kind or "adjusted").strip().casefold()
        candidates = NOMINAL_PVALUE_COLUMNS if kind == "nominal" else ADJUSTED_PVALUE_COLUMNS
        column = find_first_column(frame, candidates)
        if column is None:
            label = "raw P-value" if kind == "nominal" else "adjusted P/FDR"
            raise ValueError(f"The result table has no numeric {label} column.")
        mask &= pd.to_numeric(frame[column], errors="coerce") < significance_threshold
        info.update({
            "significance_kind": kind,
            "significance_column": str(column),
            "significance_threshold": float(significance_threshold),
        })
    if use_log2fc:
        column = find_first_column(frame, LOG2FC_COLUMNS)
        if column is None:
            raise ValueError("The result table has no numeric log2FC column.")
        mask &= pd.to_numeric(frame[column], errors="coerce").abs() > log2fc_threshold
        info.update({
            "log2fc_column": str(column),
            "log2fc_threshold": float(log2fc_threshold),
        })

    if use_base_mean:
        column = find_first_column(frame, ("baseMean", "base_mean", "basemean"))
        if column is None:
            raise ValueError(
                "The result table has no numeric baseMean column. "
                "Re-run DESeq2 to export the fitted model's mean normalized counts."
            )
        base_mean = pd.to_numeric(frame[column], errors="coerce")
        mask &= np.isfinite(base_mean) & (base_mean >= base_mean_threshold)
        info.update({
            "base_mean_column": str(column),
            "base_mean_threshold": float(base_mean_threshold),
        })

    selected = frame.loc[mask].copy()
    info["selected_rows"] = int(len(selected))
    return selected, info
