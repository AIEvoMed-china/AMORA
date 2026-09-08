"""Feature-wise linear-model helpers with explicit missing-value handling.

The normalized-data differential path uses one common experimental design, but
omics features can have different missing-sample patterns.  A missing value in
one feature must therefore remove that sample only from that feature's fit.  It
must not propagate through the matrix multiplication and invalidate the entire
feature, nor remove the sample from every other feature.

This module deliberately does not impute values.  A feature coefficient is
estimable when its finite observations retain a full-rank design.  A saturated
feature fit (zero residual degrees of freedom) keeps its coefficient and design
precision; its inferential variance is supplied entirely by the empirical-
Bayes prior estimated from features that do have residual information.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np
from scipy import stats
from scipy.special import polygamma


@dataclass(frozen=True)
class FeaturewiseOLSResult:
    """Per-feature OLS quantities needed by the limma-style eBayes step."""

    coefficients: np.ndarray
    residual_variances: np.ndarray
    residual_df: np.ndarray
    coefficient_unscaled_se: np.ndarray
    base_means: np.ndarray
    observation_counts: np.ndarray
    estimable: np.ndarray
    status: np.ndarray


@dataclass(frozen=True)
class ModeratedStatistics:
    """Moderated standard errors, test statistics, and p-values."""

    standard_errors: np.ndarray
    statistics: np.ndarray
    pvalues: np.ndarray
    posterior_variances: np.ndarray
    total_df: np.ndarray


def _as_float_matrix(values, name: str) -> np.ndarray:
    matrix = np.asarray(values, dtype=float)
    if matrix.ndim != 2:
        raise ValueError(f"{name} must be a two-dimensional matrix.")
    return matrix


def fit_featurewise_ols(
    expression,
    design_matrix,
    coefficient_index: int,
    *,
    base_values=None,
    excluded_rows=None,
    check_cancelled: Optional[Callable[[], None]] = None,
    progress_callback: Optional[Callable[[int, int], None]] = None,
) -> FeaturewiseOLSResult:
    """Fit one OLS model per feature using that feature's finite observations.

    Parameters
    ----------
    expression
        Feature-by-sample matrix on the analysis scale.  ``NaN`` and infinite
        observations are omitted independently for each feature.
    design_matrix
        Common sample-by-coefficient design before feature-wise subsetting.
    coefficient_index
        Column whose coefficient is the requested contrast/effect.
    base_values
        Optional feature-by-sample values used only for the reported base mean.
        Missing values are ignored independently of the model fit.
    excluded_rows
        Optional boolean mask for rows excluded by an upstream sentinel policy.

    Notes
    -----
    No value is imputed.  A feature is non-estimable if the remaining design is
    rank deficient.  A full-rank saturated fit is marked
    ``estimable_prior_only`` and is testable only when a positive empirical-
    Bayes variance prior is available.
    """

    y_matrix = _as_float_matrix(expression, "expression")
    design = _as_float_matrix(design_matrix, "design_matrix")
    if y_matrix.shape[1] != design.shape[0]:
        raise ValueError(
            "expression sample count must match design_matrix row count."
        )
    coefficient_index = int(coefficient_index)
    if coefficient_index < 0 or coefficient_index >= design.shape[1]:
        raise ValueError("coefficient_index is outside the design matrix.")
    if not np.isfinite(design).all():
        raise ValueError("design_matrix must contain only finite values.")

    if base_values is None:
        base_matrix = y_matrix
    else:
        base_matrix = _as_float_matrix(base_values, "base_values")
        if base_matrix.shape != y_matrix.shape:
            raise ValueError("base_values must have the same shape as expression.")

    n_features, _ = y_matrix.shape
    if excluded_rows is None:
        excluded = np.zeros(n_features, dtype=bool)
    else:
        excluded = np.asarray(excluded_rows, dtype=bool)
        if excluded.shape != (n_features,):
            raise ValueError("excluded_rows must contain one value per feature.")

    coefficients = np.full(n_features, np.nan, dtype=float)
    residual_variances = np.full(n_features, np.nan, dtype=float)
    residual_df = np.zeros(n_features, dtype=int)
    coefficient_unscaled_se = np.full(n_features, np.nan, dtype=float)
    base_means = np.full(n_features, np.nan, dtype=float)
    observation_counts = np.zeros(n_features, dtype=int)
    estimable = np.zeros(n_features, dtype=bool)
    status = np.full(n_features, "not_fitted", dtype=object)
    parameter_count = design.shape[1]

    for feature_index in range(n_features):
        if check_cancelled is not None and feature_index % 200 == 0:
            check_cancelled()
        if progress_callback is not None and feature_index % 500 == 0:
            progress_callback(feature_index, n_features)

        base_row = base_matrix[feature_index]
        finite_base = np.isfinite(base_row)
        if finite_base.any():
            base_means[feature_index] = float(np.mean(base_row[finite_base]))

        if excluded[feature_index]:
            status[feature_index] = "excluded_by_missing_sentinel_policy"
            continue

        y = y_matrix[feature_index]
        observed = np.isfinite(y)
        n_observed = int(observed.sum())
        observation_counts[feature_index] = n_observed
        if n_observed == 0:
            status[feature_index] = "no_finite_observations"
            continue
        if n_observed < parameter_count:
            status[feature_index] = "insufficient_observations"
            continue

        feature_design = design[observed, :]
        feature_values = y[observed]
        rank = int(np.linalg.matrix_rank(feature_design))
        if rank < parameter_count:
            status[feature_index] = "rank_deficient_after_nan_filter"
            continue

        beta, _, _, _ = np.linalg.lstsq(
            feature_design, feature_values, rcond=None
        )
        df = n_observed - rank
        xtx_inverse = np.linalg.inv(feature_design.T @ feature_design)
        coefficient_variance_factor = float(
            xtx_inverse[coefficient_index, coefficient_index]
        )
        if not np.isfinite(coefficient_variance_factor) or coefficient_variance_factor <= 0:
            status[feature_index] = "invalid_coefficient_variance"
            continue

        coefficients[feature_index] = float(beta[coefficient_index])
        residual_df[feature_index] = int(df)
        coefficient_unscaled_se[feature_index] = float(
            np.sqrt(coefficient_variance_factor)
        )
        estimable[feature_index] = True
        if df > 0:
            fitted = feature_design @ beta
            residuals = feature_values - fitted
            residual_variances[feature_index] = float(
                np.dot(residuals, residuals) / df
            )
            status[feature_index] = "estimable"
        else:
            status[feature_index] = "estimable_prior_only"

    if check_cancelled is not None:
        check_cancelled()
    if progress_callback is not None:
        progress_callback(n_features, n_features)

    return FeaturewiseOLSResult(
        coefficients=coefficients,
        residual_variances=residual_variances,
        residual_df=residual_df,
        coefficient_unscaled_se=coefficient_unscaled_se,
        base_means=base_means,
        observation_counts=observation_counts,
        estimable=estimable,
        status=status,
    )


def estimate_empirical_bayes_prior(
    residual_variances,
    residual_df,
) -> tuple[float, float]:
    """Estimate the existing limma-style variance prior with varying residual df.

    Using the mean sampling trigamma term preserves the legacy result when all
    features have the same residual degrees of freedom while supporting the
    feature-specific degrees of freedom introduced by NaN-aware fitting.
    """

    variances = np.asarray(residual_variances, dtype=float)
    degrees = np.asarray(residual_df, dtype=float)
    if variances.shape != degrees.shape:
        raise ValueError("residual_variances and residual_df must align.")
    valid = np.isfinite(variances) & (variances > 0) & np.isfinite(degrees) & (degrees > 0)
    positive_variances = variances[valid]
    valid_degrees = degrees[valid]
    if len(positive_variances) <= 2:
        return 0.0, 0.0

    log_variances = np.log(positive_variances)
    mean_log_variance = float(np.mean(log_variances))
    variance_log_variance = float(np.var(log_variances, ddof=1))
    sampling_trigamma = float(np.mean(polygamma(1, valid_degrees / 2.0)))
    target_trigamma = variance_log_variance - sampling_trigamma

    if target_trigamma <= 0:
        return 1e6, float(np.median(positive_variances))

    upper = 1.0
    for _ in range(100):
        if float(polygamma(1, upper / 2.0)) > target_trigamma:
            upper *= 2.0
        else:
            break
    lower = 0.01
    for _ in range(50):
        midpoint = (lower + upper) / 2.0
        if float(polygamma(1, midpoint / 2.0)) > target_trigamma:
            lower = midpoint
        else:
            upper = midpoint
    prior_df = (lower + upper) / 2.0
    prior_log_variance = (
        mean_log_variance
        - float(polygamma(0, prior_df / 2.0))
        + np.log(prior_df / 2.0)
    )
    return float(prior_df), float(np.exp(prior_log_variance))


def moderate_featurewise_statistics(
    coefficients,
    residual_variances,
    residual_df,
    coefficient_unscaled_se,
    *,
    prior_df: float,
    prior_variance: float,
) -> ModeratedStatistics:
    """Calculate moderated t statistics with feature-specific design precision."""

    effects = np.asarray(coefficients, dtype=float)
    variances = np.asarray(residual_variances, dtype=float)
    degrees = np.asarray(residual_df, dtype=float)
    unscaled = np.asarray(coefficient_unscaled_se, dtype=float)
    if not (effects.shape == variances.shape == degrees.shape == unscaled.shape):
        raise ValueError("All feature-wise statistic arrays must align.")

    standard_errors = np.full(effects.shape, np.nan, dtype=float)
    statistics = np.zeros(effects.shape, dtype=float)
    pvalues = np.ones(effects.shape, dtype=float)
    posterior_variances = np.full(effects.shape, np.nan, dtype=float)
    total_df = np.zeros(effects.shape, dtype=float)

    structurally_estimable = (
        np.isfinite(effects)
        & np.isfinite(degrees)
        & (degrees >= 0)
        & np.isfinite(unscaled)
        & (unscaled > 0)
    )
    has_prior = prior_df > 0 and np.isfinite(prior_variance) and prior_variance >= 0
    if has_prior:
        valid = structurally_estimable & (
            (degrees == 0) | (np.isfinite(variances) & (variances >= 0))
        )
    else:
        valid = (
            structurally_estimable
            & (degrees > 0)
            & np.isfinite(variances)
            & (variances >= 0)
        )
    if not valid.any():
        return ModeratedStatistics(
            standard_errors, statistics, pvalues, posterior_variances, total_df
        )

    if has_prior:
        observed_variance_sum = np.zeros(effects.shape, dtype=float)
        has_residual_information = valid & (degrees > 0)
        observed_variance_sum[has_residual_information] = (
            degrees[has_residual_information]
            * variances[has_residual_information]
        )
        posterior_variances[valid] = (
            prior_df * prior_variance + observed_variance_sum[valid]
        ) / (prior_df + degrees[valid])
        total_df[valid] = prior_df + degrees[valid]
    else:
        posterior_variances[valid] = variances[valid]
        total_df[valid] = degrees[valid]

    standard_errors[valid] = (
        np.sqrt(posterior_variances[valid]) * unscaled[valid]
    )
    testable = valid & np.isfinite(standard_errors) & (standard_errors > 0)
    statistics[testable] = effects[testable] / standard_errors[testable]
    pvalues[testable] = np.maximum(
        2.0 * stats.t.sf(np.abs(statistics[testable]), df=total_df[testable]),
        np.finfo(float).tiny,
    )
    return ModeratedStatistics(
        standard_errors=standard_errors,
        statistics=statistics,
        pvalues=pvalues,
        posterior_variances=posterior_variances,
        total_df=total_df,
    )
