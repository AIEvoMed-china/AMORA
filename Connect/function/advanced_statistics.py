"""Pure-Python statistical helpers that extend AMORA's existing methods.

The application continues to use PyDESeq2 for raw-count two-group Wald tests
and its legacy ANOVA/Welch/Kruskal multi-group paths.  This module adds
same-omics effect-size meta-analysis, conservative evidence grading, Fisher
p-value combination, BH/BY adjustment, and audited CPM filtering without an R
runtime dependency.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Iterable, Mapping, Sequence
import math
import re

import numpy as np
import pandas as pd
from scipy.stats import chi2, combine_pvalues, norm, t
from statsmodels.stats.meta_analysis import combine_effects
from statsmodels.stats.multitest import multipletests


@dataclass(frozen=True)
class FisherResult:
    statistic: float
    pvalue: float
    degrees_of_freedom: int
    valid_count: int
    input_count: int
    status: str
    clipped_zero: bool = False


@dataclass(frozen=True)
class SignedStoufferResult:
    statistic: float
    pvalue: float
    valid_count: int
    input_count: int
    status: str
    clipped_zero: bool = False


@dataclass(frozen=True)
class EffectMetaResult:
    fixed_effect: float
    fixed_se: float
    fixed_ci_low: float
    fixed_ci_high: float
    fixed_pvalue: float
    random_effect: float
    random_se: float
    random_ci_low: float
    random_ci_high: float
    random_pvalue: float
    random_hksj_se: float
    random_hksj_ci_low: float
    random_hksj_ci_high: float
    random_hksj_pvalue: float
    q_statistic: float
    q_df: int
    q_pvalue: float
    tau2: float
    tau2_raw: float
    tau2_clipped: bool
    i2: float
    h2: float
    valid_count: int
    method_re: str
    status: str


def fisher_combine_pvalues(
    pvalues: Iterable[float],
    *,
    require_all: bool = True,
) -> FisherResult:
    """Combine independent p-values with Fisher's sum-of-logs method."""

    values = np.asarray(list(pvalues), dtype=float)
    if values.ndim != 1:
        raise ValueError("pvalues must be one-dimensional.")
    if values.size == 0:
        raise ValueError("At least one p-value is required.")
    finite_mask = np.isfinite(values)
    if np.any((values[finite_mask] < 0) | (values[finite_mask] > 1)):
        raise ValueError("P-values must be between 0 and 1.")

    valid = values[finite_mask]
    if require_all and valid.size != values.size:
        return FisherResult(
            statistic=math.nan,
            pvalue=math.nan,
            degrees_of_freedom=int(2 * valid.size),
            valid_count=int(valid.size),
            input_count=int(values.size),
            status="missing_pvalue",
        )
    if valid.size == 0:
        return FisherResult(
            statistic=math.nan,
            pvalue=math.nan,
            degrees_of_freedom=0,
            valid_count=0,
            input_count=int(values.size),
            status="no_valid_pvalue",
        )

    clipped_zero = bool(np.any(valid == 0))
    safe_values = np.maximum(valid, np.finfo(float).tiny)
    statistic = float(-2.0 * np.log(safe_values).sum())
    degrees_of_freedom = int(2 * valid.size)
    return FisherResult(
        statistic=statistic,
        pvalue=float(chi2.sf(statistic, degrees_of_freedom)),
        degrees_of_freedom=degrees_of_freedom,
        valid_count=int(valid.size),
        input_count=int(values.size),
        status="ok",
        clipped_zero=clipped_zero,
    )


def signed_stouffer_combine_pvalues(
    pvalues: Iterable[float],
    effects: Iterable[float],
    *,
    weights: Iterable[float] | None = None,
    require_all: bool = True,
) -> SignedStoufferResult:
    """Combine independent two-sided p-values while preserving effect direction.

    Each two-sided p-value is converted to ``sign(effect) * Phi^-1(1-p/2)``.
    Optional non-negative weights are applied using the standard weighted
    Stouffer denominator ``sqrt(sum(w**2))``.
    """

    pvals = np.asarray(list(pvalues), dtype=float)
    effect_values = np.asarray(list(effects), dtype=float)
    if pvals.ndim != 1 or effect_values.ndim != 1:
        raise ValueError("pvalues and effects must be one-dimensional.")
    if pvals.size == 0 or pvals.size != effect_values.size:
        raise ValueError("pvalues and effects must be non-empty and have equal length.")
    if weights is None:
        weight_values = np.ones(pvals.size, dtype=float)
    else:
        weight_values = np.asarray(list(weights), dtype=float)
        if weight_values.ndim != 1 or weight_values.size != pvals.size:
            raise ValueError("weights must have the same one-dimensional length as pvalues.")

    finite_p = np.isfinite(pvals)
    if np.any((pvals[finite_p] < 0) | (pvals[finite_p] > 1)):
        raise ValueError("P-values must be between 0 and 1.")
    finite_weights = np.isfinite(weight_values)
    if np.any(weight_values[finite_weights] < 0):
        raise ValueError("Stouffer weights must be non-negative.")

    valid_mask = (
        finite_p
        & np.isfinite(effect_values)
        & finite_weights
        & (weight_values > 0)
    )
    valid_count = int(valid_mask.sum())
    if require_all and valid_count != pvals.size:
        return SignedStoufferResult(
            statistic=math.nan,
            pvalue=math.nan,
            valid_count=valid_count,
            input_count=int(pvals.size),
            status="missing_input",
        )
    if valid_count == 0:
        return SignedStoufferResult(
            statistic=math.nan,
            pvalue=math.nan,
            valid_count=0,
            input_count=int(pvals.size),
            status="no_valid_input",
        )

    valid_p = pvals[valid_mask]
    valid_effect = effect_values[valid_mask]
    valid_weight = weight_values[valid_mask]
    clipped_zero = bool(np.any(valid_p == 0))
    safe_p = np.clip(valid_p, np.finfo(float).tiny, 1.0)
    signed_z = np.sign(valid_effect) * norm.isf(safe_p / 2.0)
    denominator = float(np.sqrt(np.square(valid_weight).sum()))
    if not np.isfinite(denominator) or denominator <= 0:
        return SignedStoufferResult(
            statistic=math.nan,
            pvalue=math.nan,
            valid_count=valid_count,
            input_count=int(pvals.size),
            status="invalid_weights",
            clipped_zero=clipped_zero,
        )
    statistic = float(np.dot(valid_weight, signed_z) / denominator)
    return SignedStoufferResult(
        statistic=statistic,
        pvalue=float(2.0 * norm.sf(abs(statistic))),
        valid_count=valid_count,
        input_count=int(pvals.size),
        status="ok",
        clipped_zero=clipped_zero,
    )


def normalise_random_effect_method(method: str) -> str:
    value = str(method or "PM").strip().upper().replace("_", "-")
    aliases = {
        "PAULE-MANDEL": "PM",
        "PAULE AND MANDEL": "PM",
        "ITERATED": "PM",
        "DERSIMONIAN-LAIRD": "DL",
        "DERSIMONIAN AND LAIRD": "DL",
        "CHI2": "DL",
    }
    value = aliases.get(value, value)
    if value not in {"PM", "DL"}:
        raise ValueError("random effect method must be one of: PM, DL.")
    return value


def effect_size_meta_analysis(
    effects: Iterable[float],
    standard_errors: Iterable[float],
    *,
    method_re: str = "PM",
    alpha: float = 0.05,
    study_names: Sequence[str] | None = None,
) -> EffectMetaResult:
    """Run inverse-variance fixed and random-effects meta-analysis.

    ``statsmodels.stats.meta_analysis.combine_effects`` supplies the pooled
    estimates.  SciPy distributions are used for explicit two-sided p-values,
    confidence intervals, heterogeneity calibration, and HKSJ sensitivity
    inference.  Inputs must already be on a common effect scale.
    """

    effect_values = np.asarray(list(effects), dtype=float)
    se_values = np.asarray(list(standard_errors), dtype=float)
    if effect_values.ndim != 1 or se_values.ndim != 1:
        raise ValueError("effects and standard_errors must be one-dimensional.")
    if effect_values.size < 2 or effect_values.size != se_values.size:
        raise ValueError("At least two aligned effects and standard errors are required.")
    if not np.isfinite(effect_values).all() or not np.isfinite(se_values).all():
        raise ValueError("effects and standard_errors must be finite.")
    if np.any(se_values <= 0):
        raise ValueError("standard_errors must be strictly positive.")
    if not 0 < float(alpha) < 1:
        raise ValueError("alpha must be between 0 and 1.")
    if study_names is not None and len(study_names) != effect_values.size:
        raise ValueError("study_names must have the same length as effects.")

    normalized_method = normalise_random_effect_method(method_re)
    statsmodels_method = "pm" if normalized_method == "PM" else "dl"
    variance_values = np.square(se_values)
    result = combine_effects(
        effect_values,
        variance_values,
        method_re=statsmodels_method,
        use_t=False,
        alpha=float(alpha),
        row_names=list(study_names) if study_names is not None else None,
    )

    tau2_raw = float(result.tau2)
    tau2 = max(0.0, tau2_raw) if np.isfinite(tau2_raw) else math.nan
    tau2_clipped = bool(np.isfinite(tau2_raw) and tau2_raw < 0)

    # statsmodels 0.14 permits a negative one-step DL tau^2. Standard omics
    # reporting truncates the variance component at zero, so recompute the
    # random estimate at tau^2=0 instead of retaining invalid negative weights.
    if tau2_clipped:
        weights = 1.0 / variance_values
        random_effect = float(np.dot(weights, effect_values) / weights.sum())
        random_se = float(np.sqrt(1.0 / weights.sum()))
    else:
        random_effect = float(result.mean_effect_re)
        random_se = float(result.sd_eff_w_re)

    fixed_effect = float(result.mean_effect_fe)
    fixed_se = float(result.sd_eff_w_fe)
    normal_critical = float(norm.ppf(1.0 - float(alpha) / 2.0))

    fixed_z = fixed_effect / fixed_se if fixed_se > 0 else math.nan
    random_z = random_effect / random_se if random_se > 0 else math.nan
    fixed_p = float(2.0 * norm.sf(abs(fixed_z))) if np.isfinite(fixed_z) else math.nan
    random_p = float(2.0 * norm.sf(abs(random_z))) if np.isfinite(random_z) else math.nan

    q_statistic = float(result.q)
    q_df = int(effect_values.size - 1)
    q_pvalue = float(chi2.sf(q_statistic, q_df)) if q_df > 0 else math.nan
    if q_statistic > 0 and q_df > 0:
        i2 = float(np.clip((q_statistic - q_df) / q_statistic, 0.0, 1.0))
    else:
        i2 = 0.0
    h2 = float(q_statistic / q_df) if q_df > 0 else math.nan

    hksj_se = float(result.sd_eff_w_re_hksj)
    if tau2_clipped:
        residual = float(np.dot(1.0 / variance_values, np.square(effect_values - random_effect)))
        hksj_scale = residual / q_df if q_df > 0 else math.nan
        hksj_se = (
            float(np.sqrt(hksj_scale / np.sum(1.0 / variance_values)))
            if np.isfinite(hksj_scale) and hksj_scale >= 0 else math.nan
        )
    t_critical = float(t.ppf(1.0 - float(alpha) / 2.0, q_df)) if q_df > 0 else math.nan
    hksj_statistic = random_effect / hksj_se if hksj_se > 0 else math.nan
    hksj_p = (
        float(2.0 * t.sf(abs(hksj_statistic), q_df))
        if np.isfinite(hksj_statistic) and q_df > 0 else math.nan
    )

    return EffectMetaResult(
        fixed_effect=fixed_effect,
        fixed_se=fixed_se,
        fixed_ci_low=float(fixed_effect - normal_critical * fixed_se),
        fixed_ci_high=float(fixed_effect + normal_critical * fixed_se),
        fixed_pvalue=fixed_p,
        random_effect=random_effect,
        random_se=random_se,
        random_ci_low=float(random_effect - normal_critical * random_se),
        random_ci_high=float(random_effect + normal_critical * random_se),
        random_pvalue=random_p,
        random_hksj_se=hksj_se,
        random_hksj_ci_low=(
            float(random_effect - t_critical * hksj_se)
            if np.isfinite(t_critical) and np.isfinite(hksj_se) else math.nan
        ),
        random_hksj_ci_high=(
            float(random_effect + t_critical * hksj_se)
            if np.isfinite(t_critical) and np.isfinite(hksj_se) else math.nan
        ),
        random_hksj_pvalue=hksj_p,
        q_statistic=q_statistic,
        q_df=q_df,
        q_pvalue=q_pvalue,
        tau2=tau2,
        tau2_raw=tau2_raw,
        tau2_clipped=tau2_clipped,
        i2=i2,
        h2=h2,
        valid_count=int(effect_values.size),
        method_re=normalized_method,
        status="ok",
    )


def combine_effect_size_tables(
    tables: Mapping[str, pd.DataFrame],
    *,
    gene_col: str = "geneid",
    effect_col: str = "log2fc",
    se_col: str = "lfcSE",
    pvalue_col: str | None = "pvalue",
    sample_size_col: str | None = None,
    method_re: str = "PM",
    alpha: float = 0.05,
    require_all: bool = False,
    min_studies: int = 2,
) -> pd.DataFrame:
    """Align same-omics differential results and run feature-wise meta-analysis.

    Effect-size pooling is the primary analysis.  When raw p-values are
    supplied, Fisher and signed Stouffer evidence summaries are added without
    replacing the pooled effect.  Stouffer weights are ``sqrt(sample_size)``
    when a positive sample-size column is available, otherwise equal weights.
    """

    if len(tables) < 2:
        raise ValueError("Meta-analysis requires at least two studies.")
    if min_studies < 2 or min_studies > len(tables):
        raise ValueError("min_studies must be between 2 and the study count.")
    normalized_method = normalise_random_effect_method(method_re)

    merged: pd.DataFrame | None = None
    effect_columns: list[str] = []
    se_columns: list[str] = []
    pvalue_columns: list[str] = []
    sample_size_columns: list[str] = []
    labels: list[str] = []

    for study, table in tables.items():
        required = [gene_col, effect_col, se_col]
        missing = [column for column in required if column not in table.columns]
        if missing:
            raise ValueError(f"Study {study!r} is missing required columns: {missing}.")
        if pvalue_col and pvalue_col not in table.columns:
            raise ValueError(f"Study {study!r} is missing p-value column {pvalue_col!r}.")
        if sample_size_col and sample_size_col not in table.columns:
            raise ValueError(f"Study {study!r} is missing sample-size column {sample_size_col!r}.")

        identifiers = table[gene_col]
        if identifiers.isna().any() or identifiers.astype(str).str.strip().eq("").any():
            raise ValueError(f"Study {study!r} contains empty feature identifiers.")
        if identifiers.astype(str).str.strip().duplicated().any():
            raise ValueError(f"Study {study!r} contains duplicate feature identifiers.")

        label = _safe_label(study)
        if label in labels:
            raise ValueError(f"Study labels are not unique after normalization: {label!r}.")
        labels.append(label)
        renamed_effect = f"{effect_col}_{label}"
        renamed_se = f"{se_col}_{label}"
        columns = [gene_col, effect_col, se_col]
        rename = {effect_col: renamed_effect, se_col: renamed_se}
        effect_columns.append(renamed_effect)
        se_columns.append(renamed_se)
        if pvalue_col:
            renamed_p = f"{pvalue_col}_{label}"
            columns.append(pvalue_col)
            rename[pvalue_col] = renamed_p
            pvalue_columns.append(renamed_p)
        if sample_size_col:
            renamed_n = f"{sample_size_col}_{label}"
            columns.append(sample_size_col)
            rename[sample_size_col] = renamed_n
            sample_size_columns.append(renamed_n)
        piece = table[columns].copy()
        piece[gene_col] = piece[gene_col].astype(str).str.strip()
        piece = piece.rename(columns=rename)
        merged = piece if merged is None else merged.merge(piece, on=gene_col, how="outer")

    assert merged is not None
    effects = merged[effect_columns].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    standard_errors = merged[se_columns].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    pvalues = (
        merged[pvalue_columns].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        if pvalue_columns else None
    )
    sample_sizes = (
        merged[sample_size_columns].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        if sample_size_columns else None
    )

    records: list[dict[str, Any]] = []
    for row_index in range(len(merged)):
        row_effects = effects[row_index]
        row_se = standard_errors[row_index]
        paired_present = np.isfinite(row_effects) & np.isfinite(row_se)
        invalid_se = paired_present & (row_se <= 0)
        valid_effect = paired_present & (row_se > 0)
        valid_count = int(valid_effect.sum())

        record: dict[str, Any] = {
            "meta_status": "ok",
            "k_effect": valid_count,
            "direction_consistency": "undetermined",
            "fixed_effect": math.nan,
            "fixed_se": math.nan,
            "fixed_ci_low": math.nan,
            "fixed_ci_high": math.nan,
            "fixed_pvalue": math.nan,
            "random_effect": math.nan,
            "random_se": math.nan,
            "random_ci_low": math.nan,
            "random_ci_high": math.nan,
            "random_pvalue": math.nan,
            "random_hksj_se": math.nan,
            "random_hksj_ci_low": math.nan,
            "random_hksj_ci_high": math.nan,
            "random_hksj_pvalue": math.nan,
            "q_statistic": math.nan,
            "q_df": math.nan,
            "q_pvalue": math.nan,
            "tau2": math.nan,
            "tau2_raw": math.nan,
            "tau2_clipped": False,
            "i2": math.nan,
            "h2": math.nan,
            "random_effect_method": normalized_method,
            "k_pvalue": 0,
            "k_signed_stouffer": 0,
            "fisher_statistic": math.nan,
            "fisher_pvalue": math.nan,
            "signed_stouffer_z": math.nan,
            "signed_stouffer_pvalue": math.nan,
        }
        nonzero = row_effects[valid_effect & (row_effects != 0)]
        if nonzero.size:
            signs = np.sign(nonzero)
            if np.all(signs > 0):
                record["direction_consistency"] = "concordant_up"
            elif np.all(signs < 0):
                record["direction_consistency"] = "concordant_down"
            else:
                record["direction_consistency"] = "discordant"

        if invalid_se.any():
            record["meta_status"] = "invalid_standard_error"
        elif require_all and valid_count != len(tables):
            record["meta_status"] = "missing_effect_or_se"
        elif valid_count < min_studies:
            record["meta_status"] = "insufficient_studies"
        else:
            meta = effect_size_meta_analysis(
                row_effects[valid_effect],
                row_se[valid_effect],
                method_re=normalized_method,
                alpha=alpha,
                study_names=[labels[index] for index in np.flatnonzero(valid_effect)],
            )
            record.update({
                "fixed_effect": meta.fixed_effect,
                "fixed_se": meta.fixed_se,
                "fixed_ci_low": meta.fixed_ci_low,
                "fixed_ci_high": meta.fixed_ci_high,
                "fixed_pvalue": meta.fixed_pvalue,
                "random_effect": meta.random_effect,
                "random_se": meta.random_se,
                "random_ci_low": meta.random_ci_low,
                "random_ci_high": meta.random_ci_high,
                "random_pvalue": meta.random_pvalue,
                "random_hksj_se": meta.random_hksj_se,
                "random_hksj_ci_low": meta.random_hksj_ci_low,
                "random_hksj_ci_high": meta.random_hksj_ci_high,
                "random_hksj_pvalue": meta.random_hksj_pvalue,
                "q_statistic": meta.q_statistic,
                "q_df": meta.q_df,
                "q_pvalue": meta.q_pvalue,
                "tau2": meta.tau2,
                "tau2_raw": meta.tau2_raw,
                "tau2_clipped": meta.tau2_clipped,
                "i2": meta.i2,
                "h2": meta.h2,
                "random_effect_method": meta.method_re,
            })

        if pvalues is not None:
            row_p = pvalues[row_index]
            valid_p = np.isfinite(row_p) & (row_p >= 0) & (row_p <= 1)
            valid_signed = valid_p & np.isfinite(row_effects)
            if sample_sizes is None:
                row_weights = np.ones(len(tables), dtype=float)
            else:
                row_n = sample_sizes[row_index]
                row_weights = np.sqrt(np.where(np.isfinite(row_n) & (row_n > 0), row_n, np.nan))
                valid_signed &= np.isfinite(row_weights) & (row_weights > 0)
            record["k_pvalue"] = int(valid_p.sum())
            record["k_signed_stouffer"] = int(valid_signed.sum())
            if (not require_all or valid_p.sum() == len(tables)) and valid_p.sum() >= min_studies:
                fisher = combine_pvalues(row_p[valid_p], method="fisher")
                record["fisher_statistic"] = float(fisher.statistic)
                record["fisher_pvalue"] = float(fisher.pvalue)
            if (
                (not require_all or valid_signed.sum() == len(tables))
                and valid_signed.sum() >= min_studies
            ):
                stouffer = signed_stouffer_combine_pvalues(
                    row_p[valid_signed],
                    row_effects[valid_signed],
                    weights=row_weights[valid_signed],
                    require_all=True,
                )
                record["signed_stouffer_z"] = stouffer.statistic
                record["signed_stouffer_pvalue"] = stouffer.pvalue
        records.append(record)

    summary = pd.DataFrame.from_records(records, index=merged.index)
    return pd.concat([merged, summary], axis=1)


def grade_meta_evidence(
    table: pd.DataFrame,
    *,
    primary_padj_col: str = "meta_padj",
    hksj_padj_col: str = "random_hksj_padj",
    fdr_threshold: float = 0.05,
    moderate_min_studies: int = 3,
    strong_min_studies: int = 5,
    moderate_i2_threshold: float = 0.50,
    high_i2_threshold: float = 0.75,
) -> pd.DataFrame:
    """Assign conservative, auditable evidence grades to feature-wise meta results.

    The grade never chooses between fixed and random effects.  It describes
    how much confidence can be placed in the pre-specified primary result after
    considering study count, FDR, direction, HKSJ sensitivity, and observed
    heterogeneity.  Two-study results can therefore be calculated but cannot
    enter the high-confidence output.
    """

    required = {
        "meta_status", "k_effect", "direction_consistency",
        primary_padj_col, "i2",
    }
    missing = sorted(required.difference(table.columns))
    if missing:
        raise ValueError(f"Meta evidence grading is missing required columns: {missing}.")
    if not 0 <= float(fdr_threshold) <= 1:
        raise ValueError("fdr_threshold must be between 0 and 1.")
    if moderate_min_studies < 3:
        raise ValueError("moderate_min_studies must be at least 3.")
    if strong_min_studies < moderate_min_studies:
        raise ValueError("strong_min_studies must be at least moderate_min_studies.")
    if not 0 <= moderate_i2_threshold <= high_i2_threshold <= 1:
        raise ValueError(
            "I-squared thresholds must satisfy 0 <= moderate <= high <= 1."
        )

    graded = table.copy()
    primary_padj = pd.to_numeric(graded[primary_padj_col], errors="coerce")
    hksj_padj = (
        pd.to_numeric(graded[hksj_padj_col], errors="coerce")
        if hksj_padj_col in graded.columns else
        pd.Series(np.nan, index=graded.index, dtype=float)
    )
    study_count = pd.to_numeric(graded["k_effect"], errors="coerce")
    i2_values = pd.to_numeric(graded["i2"], errors="coerce")

    grades: list[str] = []
    reasons: list[str] = []
    heterogeneity_labels: list[str] = []
    high_confidence: list[bool] = []
    hksj_support_values: list[bool] = []

    for index in graded.index:
        status = str(graded.at[index, "meta_status"] or "")
        direction = str(graded.at[index, "direction_consistency"] or "")
        k_value = study_count.at[index]
        k = int(k_value) if np.isfinite(k_value) else 0
        padj = primary_padj.at[index]
        hksj_value = hksj_padj.at[index]
        i2 = i2_values.at[index]
        hksj_support = bool(
            np.isfinite(hksj_value) and hksj_value <= float(fdr_threshold)
        )

        if not np.isfinite(i2):
            heterogeneity = "unknown"
        elif i2 >= high_i2_threshold:
            heterogeneity = "high"
        elif i2 >= moderate_i2_threshold:
            heterogeneity = "moderate"
        else:
            heterogeneity = "low"

        reason_codes: list[str] = []
        if status != "ok":
            grade = "insufficient"
            reason_codes.append(f"meta_status={status or 'unknown'}")
        elif direction == "discordant":
            grade = "conflicting"
            reason_codes.append("effect_directions_disagree")
            if k == 2:
                reason_codes.append("only_two_studies")
        elif not np.isfinite(padj) or padj > float(fdr_threshold):
            grade = "not_significant"
            reason_codes.append("primary_fdr_not_significant")
            if k == 2:
                reason_codes.append("only_two_studies")
        elif k == 2:
            grade = "limited"
            reason_codes.append("only_two_studies")
            reason_codes.append("tau2_and_q_are_imprecise")
        elif heterogeneity == "high":
            grade = "limited"
            reason_codes.append("high_observed_heterogeneity")
        elif (
            k >= strong_min_studies
            and direction in {"concordant_up", "concordant_down"}
            and hksj_support
        ):
            grade = "strong"
            reason_codes.extend(("direction_concordant", "hksj_fdr_supported"))
        elif (
            k >= moderate_min_studies
            and direction in {"concordant_up", "concordant_down"}
        ):
            grade = "moderate"
            reason_codes.append("direction_concordant")
            if not hksj_support:
                reason_codes.append("hksj_fdr_not_supported")
            if heterogeneity == "moderate":
                reason_codes.append("moderate_observed_heterogeneity")
        else:
            grade = "limited"
            reason_codes.append("direction_or_study_support_limited")

        grades.append(grade)
        reasons.append(";".join(reason_codes))
        heterogeneity_labels.append(heterogeneity)
        high_confidence.append(grade in {"strong", "moderate"})
        hksj_support_values.append(hksj_support)

    priority = {
        "strong": 0,
        "moderate": 1,
        "limited": 2,
        "conflicting": 3,
        "not_significant": 4,
        "insufficient": 5,
    }
    graded["evidence_grade"] = grades
    graded["evidence_priority"] = [priority[value] for value in grades]
    graded["evidence_reason"] = reasons
    graded["heterogeneity_level"] = heterogeneity_labels
    graded["hksj_fdr_support"] = hksj_support_values
    graded["two_study_warning"] = study_count.eq(2)
    graded["few_studies_warning"] = study_count.lt(strong_min_studies)
    graded["high_confidence_eligible"] = high_confidence
    return graded


def _safe_label(value: Any) -> str:
    label = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value).strip())
    return label.strip("_") or "stratum"


def combine_stratified_pvalues(
    tables: Mapping[str, pd.DataFrame],
    *,
    gene_col: str = "geneid",
    pvalue_col: str = "pvalue",
    effect_col: str | None = "log2fc",
    require_all: bool = True,
) -> pd.DataFrame:
    """Align per-stratum results by stable gene ID and apply Fisher's method."""

    if len(tables) < 2:
        raise ValueError("Fisher combination requires at least two strata.")

    merged: pd.DataFrame | None = None
    pvalue_columns: list[str] = []
    effect_columns: list[str] = []
    for stratum, table in tables.items():
        if gene_col not in table.columns or pvalue_col not in table.columns:
            raise ValueError(
                f"Stratum {stratum!r} must contain {gene_col!r} and {pvalue_col!r}."
            )
        identifiers = table[gene_col]
        if identifiers.isna().any() or identifiers.astype(str).str.strip().eq("").any():
            raise ValueError(f"Stratum {stratum!r} contains empty gene identifiers.")
        if identifiers.duplicated().any():
            raise ValueError(f"Stratum {stratum!r} contains duplicate gene identifiers.")

        label = _safe_label(stratum)
        renamed_pvalue = f"{pvalue_col}_{label}"
        columns = [gene_col, pvalue_col]
        rename = {pvalue_col: renamed_pvalue}
        if effect_col and effect_col in table.columns:
            columns.append(effect_col)
            renamed_effect = f"{effect_col}_{label}"
            rename[effect_col] = renamed_effect
            effect_columns.append(renamed_effect)
        piece = table[columns].copy().rename(columns=rename)
        pvalue_columns.append(renamed_pvalue)
        merged = piece if merged is None else merged.merge(piece, on=gene_col, how="outer")

    assert merged is not None
    fisher_results = [
        fisher_combine_pvalues(row, require_all=require_all)
        for row in merged[pvalue_columns].to_numpy(dtype=float)
    ]
    merged["fisher_statistic"] = [result.statistic for result in fisher_results]
    merged["fisher_df"] = [result.degrees_of_freedom for result in fisher_results]
    merged["fisher_pvalue"] = [result.pvalue for result in fisher_results]
    merged["valid_strata"] = [result.valid_count for result in fisher_results]
    merged["combine_status"] = [result.status for result in fisher_results]
    merged["fisher_zero_clipped"] = [result.clipped_zero for result in fisher_results]

    if effect_columns:
        effects = merged[effect_columns].apply(pd.to_numeric, errors="coerce")
        merged["mean_log2fc"] = effects.mean(axis=1, skipna=True)

        def _direction(row: pd.Series) -> str:
            nonzero = row.dropna()
            nonzero = nonzero[np.abs(nonzero) > 0]
            if nonzero.empty:
                return "undetermined"
            signs = np.sign(nonzero)
            if (signs > 0).all():
                return "concordant_up"
            if (signs < 0).all():
                return "concordant_down"
            return "discordant"

        merged["direction_consistency"] = effects.apply(_direction, axis=1)

    return merged


def normalise_adjustment_method(method: str) -> str:
    value = str(method or "BH").strip().upper().replace("FDR_", "")
    aliases = {
        "BENJAMINI-HOCHBERG": "BH",
        "BENJAMINI_HOCHBERG": "BH",
        "BENJAMINI-YEKUTIELI": "BY",
        "BENJAMINI_YEKUTIELI": "BY",
    }
    value = aliases.get(value, value)
    if value not in {"BH", "BY"}:
        raise ValueError("adjustment method must be one of: BH, BY.")
    return value


def adjust_pvalues(
    pvalues: Sequence[float],
    *,
    method: str = "BH",
    alpha: float = 0.05,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Adjust p-values with the pure-Python BH or BY implementation."""

    method_name = normalise_adjustment_method(method)
    values = np.asarray(pvalues, dtype=float)
    if values.ndim != 1:
        raise ValueError("pvalues must be one-dimensional.")
    finite_mask = np.isfinite(values)
    if np.any((values[finite_mask] < 0) | (values[finite_mask] > 1)):
        raise ValueError("P-values must be between 0 and 1.")

    adjusted = np.full(values.shape, np.nan, dtype=float)
    diagnostics: dict[str, Any] = {
        "method": method_name,
        "alpha": float(alpha),
        "hypothesis_count": int(finite_mask.sum()),
    }
    if not finite_mask.any():
        diagnostics["status"] = "no_valid_pvalues"
        return adjusted, diagnostics

    statsmodels_method = "fdr_bh" if method_name == "BH" else "fdr_by"
    adjusted[finite_mask] = multipletests(
        values[finite_mask], alpha=alpha, method=statsmodels_method, is_sorted=False
    )[1]
    diagnostics["status"] = "ok"
    return adjusted, diagnostics


def combine_and_adjust_stratified_pvalues(
    tables: Mapping[str, pd.DataFrame],
    *,
    gene_col: str = "geneid",
    pvalue_col: str = "pvalue",
    effect_col: str | None = "log2fc",
    adjustment_method: str = "BH",
    require_all: bool = True,
) -> pd.DataFrame:
    """Fisher-combine aligned strata and adjust the combined p-values."""

    combined = combine_stratified_pvalues(
        tables,
        gene_col=gene_col,
        pvalue_col=pvalue_col,
        effect_col=effect_col,
        require_all=require_all,
    )
    adjusted, diagnostics = adjust_pvalues(
        combined["fisher_pvalue"].to_numpy(), method=adjustment_method
    )
    combined["fisher_padj"] = adjusted
    combined["p_adjust_method"] = diagnostics["method"]
    return combined


def filter_counts_by_cpm(
    counts: pd.DataFrame,
    *,
    threshold: float = 0.5,
    min_samples: int = 2,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Filter a genes-by-samples count matrix and return a complete audit table."""

    matrix = _validate_count_matrix(counts)
    if threshold < 0:
        raise ValueError("CPM threshold must be non-negative.")
    if min_samples < 1 or min_samples > matrix.shape[1]:
        raise ValueError("min_samples must be between 1 and the number of samples.")
    library_sizes = matrix.sum(axis=0).astype(float)
    if (library_sizes <= 0).any():
        empty = library_sizes.index[library_sizes <= 0].tolist()
        raise ValueError(f"Samples with zero library size cannot be CPM filtered: {empty}")
    cpm = matrix.divide(library_sizes, axis=1) * 1_000_000.0
    samples_above = (cpm > float(threshold)).sum(axis=1)
    keep = samples_above >= int(min_samples)
    audit = pd.DataFrame({
        "geneid": matrix.index.astype(str),
        "samples_above_cpm": samples_above.to_numpy(dtype=int),
        "cpm_threshold": float(threshold),
        "min_samples": int(min_samples),
        "kept": keep.to_numpy(dtype=bool),
    })
    return matrix.loc[keep].copy(), audit


def _validate_count_matrix(counts: pd.DataFrame) -> pd.DataFrame:
    if not isinstance(counts, pd.DataFrame) or counts.empty:
        raise ValueError("counts must be a non-empty genes-by-samples DataFrame.")
    if counts.index.has_duplicates:
        raise ValueError("Count matrix contains duplicate gene identifiers.")
    if counts.columns.has_duplicates:
        raise ValueError("Count matrix contains duplicate sample identifiers.")
    matrix = counts.apply(pd.to_numeric, errors="raise")
    values = matrix.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("Count matrix contains missing or non-finite values.")
    if (values < 0).any():
        raise ValueError("Count matrix contains negative values.")
    if not np.allclose(values, np.rint(values), rtol=0, atol=1e-8):
        raise ValueError("Raw-count filtering requires untransformed integer counts.")
    matrix = matrix.astype(np.int64)
    matrix.index = matrix.index.astype(str)
    matrix.columns = matrix.columns.astype(str)
    return matrix
