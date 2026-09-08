"""Gene-wise overall-survival analysis used by Gene2DiseaseTools.

The module intentionally has no optional survival-library dependency.  It
implements the standard two-sample log-rank score test and Kaplan-Meier product
limit estimator directly so GUI and headless Agent runs share one auditable
implementation.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np
import pandas as pd
from scipy.stats import chi2

try:
    from function.advanced_statistics import adjust_pvalues
except ImportError:  # pragma: no cover - package import used by tests/CLI
    from Connect.function.advanced_statistics import adjust_pvalues


@dataclass(frozen=True)
class LogRankResult:
    statistic: float
    pvalue: float
    observed_high: float
    expected_high: float
    variance: float
    status: str


def _validated_survival_arrays(
    time: Sequence[float],
    event: Sequence[float],
    high_group: Sequence[bool],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    time_values = np.asarray(time, dtype=float)
    event_values = np.asarray(event, dtype=float)
    high_values = np.asarray(high_group, dtype=bool)
    if time_values.ndim != 1 or event_values.ndim != 1 or high_values.ndim != 1:
        raise ValueError("time, event, and high_group must be one-dimensional.")
    if not (len(time_values) == len(event_values) == len(high_values)):
        raise ValueError("time, event, and high_group must have equal lengths.")
    if not np.isfinite(time_values).all() or np.any(time_values < 0):
        raise ValueError("Survival time must be finite and non-negative.")
    if not np.isfinite(event_values).all() or not np.isin(event_values, [0.0, 1.0]).all():
        raise ValueError("Event values must be finite 0/1 indicators.")
    return time_values, event_values.astype(np.int8), high_values


def logrank_test(
    time: Sequence[float],
    event: Sequence[float],
    high_group: Sequence[bool],
) -> LogRankResult:
    """Return the standard two-sided one-degree-of-freedom log-rank test."""

    time_values, event_values, high_values = _validated_survival_arrays(
        time, event, high_group
    )
    if high_values.all() or (~high_values).all():
        return LogRankResult(
            statistic=np.nan,
            pvalue=np.nan,
            observed_high=np.nan,
            expected_high=np.nan,
            variance=np.nan,
            status="one_group_only",
        )

    event_times = np.unique(time_values[event_values == 1])
    if event_times.size == 0:
        return LogRankResult(
            statistic=np.nan,
            pvalue=np.nan,
            observed_high=0.0,
            expected_high=0.0,
            variance=0.0,
            status="no_events",
        )

    observed_high = 0.0
    expected_high = 0.0
    variance = 0.0
    for current_time in event_times:
        at_risk = time_values >= current_time
        n_total = int(at_risk.sum())
        n_high = int((at_risk & high_values).sum())
        n_low = n_total - n_high
        deaths = (time_values == current_time) & (event_values == 1)
        d_total = int(deaths.sum())
        d_high = int((deaths & high_values).sum())
        if n_total <= 0 or d_total <= 0:
            continue
        observed_high += d_high
        expected_high += d_total * n_high / n_total
        if n_total > 1:
            variance += (
                n_high
                * n_low
                * d_total
                * (n_total - d_total)
                / (n_total * n_total * (n_total - 1))
            )

    if not np.isfinite(variance) or variance <= 0:
        return LogRankResult(
            statistic=np.nan,
            pvalue=np.nan,
            observed_high=float(observed_high),
            expected_high=float(expected_high),
            variance=float(variance),
            status="no_logrank_information",
        )

    statistic = float((observed_high - expected_high) ** 2 / variance)
    return LogRankResult(
        statistic=statistic,
        pvalue=float(chi2.sf(statistic, 1)),
        observed_high=float(observed_high),
        expected_high=float(expected_high),
        variance=float(variance),
        status="ok",
    )


def kaplan_meier_curve(
    time: Sequence[float],
    event: Sequence[float],
) -> pd.DataFrame:
    """Calculate an auditable Kaplan-Meier step table for one group."""

    time_values = np.asarray(time, dtype=float)
    event_values = np.asarray(event, dtype=float)
    if time_values.ndim != 1 or event_values.ndim != 1 or len(time_values) != len(event_values):
        raise ValueError("time and event must be one-dimensional arrays of equal length.")
    if not np.isfinite(time_values).all() or np.any(time_values < 0):
        raise ValueError("Survival time must be finite and non-negative.")
    if not np.isfinite(event_values).all() or not np.isin(event_values, [0.0, 1.0]).all():
        raise ValueError("Event values must be finite 0/1 indicators.")

    survival = 1.0
    rows = [
        {
            "time": 0.0,
            "n_at_risk": int(len(time_values)),
            "n_events": 0,
            "n_censored": 0,
            "survival_probability": 1.0,
        }
    ]
    for current_time in np.unique(time_values):
        n_at_risk = int((time_values >= current_time).sum())
        at_time = time_values == current_time
        n_events = int((at_time & (event_values == 1)).sum())
        n_censored = int((at_time & (event_values == 0)).sum())
        if n_events and n_at_risk:
            survival *= 1.0 - (n_events / n_at_risk)
        rows.append(
            {
                "time": float(current_time),
                "n_at_risk": n_at_risk,
                "n_events": n_events,
                "n_censored": n_censored,
                "survival_probability": float(survival),
            }
        )
    return pd.DataFrame(rows)


def _median_survival_time(curve: pd.DataFrame) -> float:
    reached = curve.loc[curve["survival_probability"] <= 0.5, "time"]
    return float(reached.iloc[0]) if not reached.empty else np.nan


def analyze_gene_os(
    expression: pd.DataFrame,
    metadata: pd.DataFrame,
    *,
    sample_col: str,
    time_col: str,
    event_col: str,
    p_adjust_method: str = "BH",
    min_group_size: int = 5,
) -> pd.DataFrame:
    """Run median-split, gene-wise OS log-rank tests.

    ``expression`` must be genes by samples with unique gene and sample labels.
    For every gene, high expression is strictly greater than the cohort median;
    values equal to the median belong to the low-expression group.
    """

    if min_group_size < 2:
        raise ValueError("min_group_size must be at least 2.")
    required = [sample_col, time_col, event_col]
    missing = [column for column in required if column not in metadata.columns]
    if missing:
        raise ValueError(f"Metadata columns are missing: {missing}")
    if expression.index.has_duplicates:
        raise ValueError("Gene identifiers must be unique.")
    if expression.columns.duplicated().any():
        raise ValueError("Expression sample identifiers must be unique.")

    clinical = metadata[required].copy()
    clinical[sample_col] = clinical[sample_col].astype(str).str.strip()
    if clinical[sample_col].duplicated().any():
        raise ValueError("Metadata sample identifiers must be unique.")
    clinical[time_col] = pd.to_numeric(clinical[time_col], errors="coerce")
    clinical[event_col] = pd.to_numeric(clinical[event_col], errors="coerce")
    clinical = clinical.loc[
        clinical[sample_col].isin(expression.columns)
        & np.isfinite(clinical[time_col])
        & (clinical[time_col] >= 0)
        & clinical[event_col].isin([0, 1])
    ].copy()
    if clinical.empty:
        raise ValueError("No metadata rows have valid matched expression and OS values.")
    sample_order = clinical[sample_col].tolist()
    time_values = clinical[time_col].to_numpy(dtype=float)
    event_values = clinical[event_col].to_numpy(dtype=float)
    numeric_expression = expression.loc[:, sample_order].apply(pd.to_numeric, errors="coerce")

    rows: list[dict[str, object]] = []
    for gene_id, series in numeric_expression.iterrows():
        values = series.to_numpy(dtype=float, na_value=np.nan)
        valid = np.isfinite(values)
        current_values = values[valid]
        current_time = time_values[valid]
        current_event = event_values[valid]
        base_row: dict[str, object] = {
            "geneid": str(gene_id),
            "expression_cutoff_method": "cohort_median",
            "high_group_rule": "expression > median",
            "n_total": int(valid.sum()),
            "n_events_total": int(current_event.sum()) if current_event.size else 0,
        }
        if current_values.size == 0:
            rows.append(
                {
                    **base_row,
                    "expression_cutoff": np.nan,
                    "n_low": 0,
                    "n_high": 0,
                    "events_low": 0,
                    "events_high": 0,
                    "median_os_low_days": np.nan,
                    "median_os_high_days": np.nan,
                    "logrank_statistic": np.nan,
                    "pvalue": np.nan,
                    "analysis_status": "no_expression_values",
                }
            )
            continue

        cutoff = float(np.median(current_values))
        high = current_values > cutoff
        low = ~high
        n_high = int(high.sum())
        n_low = int(low.sum())
        events_high = int(current_event[high].sum())
        events_low = int(current_event[low].sum())
        base_row.update(
            {
                "expression_cutoff": cutoff,
                "n_low": n_low,
                "n_high": n_high,
                "events_low": events_low,
                "events_high": events_high,
            }
        )
        if n_high < min_group_size or n_low < min_group_size:
            rows.append(
                {
                    **base_row,
                    "median_os_low_days": np.nan,
                    "median_os_high_days": np.nan,
                    "logrank_statistic": np.nan,
                    "pvalue": np.nan,
                    "analysis_status": "group_too_small",
                }
            )
            continue

        low_curve = kaplan_meier_curve(current_time[low], current_event[low])
        high_curve = kaplan_meier_curve(current_time[high], current_event[high])
        result = logrank_test(current_time, current_event, high)
        rows.append(
            {
                **base_row,
                "median_os_low_days": _median_survival_time(low_curve),
                "median_os_high_days": _median_survival_time(high_curve),
                "logrank_statistic": result.statistic,
                "pvalue": result.pvalue,
                "analysis_status": result.status,
            }
        )

    results = pd.DataFrame(rows)
    results["padj"] = np.nan
    valid_p = np.isfinite(pd.to_numeric(results["pvalue"], errors="coerce"))
    if valid_p.any():
        adjusted, diagnostics = adjust_pvalues(
            results.loc[valid_p, "pvalue"].to_numpy(dtype=float),
            method=p_adjust_method,
        )
        results.loc[valid_p, "padj"] = adjusted
        results["p_adjust_method"] = diagnostics["method"]
    else:
        results["p_adjust_method"] = str(p_adjust_method).upper()
    return results.sort_values(
        ["padj", "pvalue", "geneid"], na_position="last", kind="mergesort"
    ).reset_index(drop=True)


def build_curve_table(
    expression: pd.DataFrame,
    metadata: pd.DataFrame,
    genes: Iterable[str],
    *,
    sample_col: str,
    time_col: str,
    event_col: str,
) -> pd.DataFrame:
    """Build KM step points for selected genes using the same median rule."""

    clinical = metadata[[sample_col, time_col, event_col]].copy()
    clinical[sample_col] = clinical[sample_col].astype(str).str.strip()
    clinical[time_col] = pd.to_numeric(clinical[time_col], errors="coerce")
    clinical[event_col] = pd.to_numeric(clinical[event_col], errors="coerce")
    clinical = clinical.loc[
        clinical[sample_col].isin(expression.columns)
        & np.isfinite(clinical[time_col])
        & (clinical[time_col] >= 0)
        & clinical[event_col].isin([0, 1])
    ]
    sample_order = clinical[sample_col].tolist()
    times = clinical[time_col].to_numpy(dtype=float)
    events = clinical[event_col].to_numpy(dtype=float)
    rows: list[pd.DataFrame] = []
    for gene in dict.fromkeys(map(str, genes)):
        if gene not in expression.index:
            continue
        values = pd.to_numeric(
            expression.loc[gene, sample_order], errors="coerce"
        ).to_numpy(dtype=float, na_value=np.nan)
        valid = np.isfinite(values)
        if not valid.any():
            continue
        cutoff = float(np.median(values[valid]))
        current_times = times[valid]
        current_events = events[valid]
        high = values[valid] > cutoff
        for label, mask in (("Low", ~high), ("High", high)):
            if not mask.any():
                continue
            curve = kaplan_meier_curve(current_times[mask], current_events[mask])
            curve.insert(0, "expression_group", label)
            curve.insert(0, "expression_cutoff", cutoff)
            curve.insert(0, "geneid", gene)
            rows.append(curve)
    if not rows:
        return pd.DataFrame(
            columns=[
                "geneid",
                "expression_cutoff",
                "expression_group",
                "time",
                "n_at_risk",
                "n_events",
                "n_censored",
                "survival_probability",
            ]
        )
    return pd.concat(rows, ignore_index=True)
