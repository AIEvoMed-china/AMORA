"""Predictive empirical-Bayes log-fold-change shrinkage for limma-style fits.

The normalized-data path in AMORA is a Python limma-style implementation rather
than an R ``MArrayLM`` object.  This module implements the default ``predFCm``
idea for that path: estimate one zero-centred Gaussian prior variance for the
feature effects, then return their posterior means.  The feature-specific
moderated coefficient variances are retained, so features fitted from
different finite-observation patterns receive appropriately different
shrinkage.

This step changes reported effect sizes only.  Moderated t statistics,
p-values, and adjusted p-values continue to come from the unshrunk fit.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np


LFC_SHRINKAGE_NONE = "none"
LFC_SHRINKAGE_LIMMA_PREDFCM_STYLE = "limma_predfcm_style"


@dataclass(frozen=True)
class LimmaPredFCmResult:
    """Closed-form predictive LFC shrinkage result."""

    shrunken_coefficients: np.ndarray
    shrinkage_factors: np.ndarray
    coefficient_variances: np.ndarray
    prior_variance: float
    applied: np.ndarray
    status: np.ndarray
    requested_method: str
    method: str


def normalize_limma_lfc_shrinkage(method: Any) -> str:
    """Return the canonical limma-style shrinkage method name."""

    value = str(method or LFC_SHRINKAGE_NONE).strip().lower().replace("-", "_")
    aliases = {
        "": LFC_SHRINKAGE_NONE,
        "false": LFC_SHRINKAGE_NONE,
        "off": LFC_SHRINKAGE_NONE,
        "none": LFC_SHRINKAGE_NONE,
        "predfcm": LFC_SHRINKAGE_LIMMA_PREDFCM_STYLE,
        "limma_predfcm": LFC_SHRINKAGE_LIMMA_PREDFCM_STYLE,
        "limma_predfcm_style": LFC_SHRINKAGE_LIMMA_PREDFCM_STYLE,
    }
    if value not in aliases:
        raise ValueError(
            "Unsupported limma-style LFC shrinkage method. Use 'none' or "
            "'limma_predfcm_style'."
        )
    return aliases[value]


def apply_limma_predfcm_shrinkage(
    coefficients,
    posterior_variances,
    coefficient_unscaled_se,
    estimable,
    *,
    method: Any = LFC_SHRINKAGE_LIMMA_PREDFCM_STYLE,
    minimum_features: int = 3,
    variance_floor: float = 1e-8,
) -> LimmaPredFCmResult:
    """Shrink limma-style coefficients toward zero using predictive EB means.

    With ``V_g`` equal to the moderated coefficient variance, the method uses
    ``tau^2 = max(mean(beta_g^2 - V_g), variance_floor)`` and returns
    ``beta_g * tau^2 / (tau^2 + V_g)``.  This is the ``var.indep.of.fc=TRUE``,
    ``all.de=TRUE`` predFCm-style branch, generalized to AMORA's feature-specific
    design precision after finite-observation filtering.

    If too few finite, estimable features remain to estimate the effect prior,
    the function explicitly falls back to the raw coefficients and reports an
    actual method of ``none`` instead of silently claiming shrinkage.
    """

    canonical_method = normalize_limma_lfc_shrinkage(method)
    effects = np.asarray(coefficients, dtype=float)
    residual_posteriors = np.asarray(posterior_variances, dtype=float)
    unscaled = np.asarray(coefficient_unscaled_se, dtype=float)
    estimable_mask = np.asarray(estimable, dtype=bool)
    if not (
        effects.shape
        == residual_posteriors.shape
        == unscaled.shape
        == estimable_mask.shape
    ):
        raise ValueError("All limma-style shrinkage arrays must align.")
    if effects.ndim != 1:
        raise ValueError("Limma-style shrinkage inputs must be one-dimensional.")
    if int(minimum_features) < 1:
        raise ValueError("minimum_features must be positive.")
    if not np.isfinite(variance_floor) or variance_floor <= 0:
        raise ValueError("variance_floor must be finite and positive.")

    coefficient_variances = residual_posteriors * np.square(unscaled)
    finite = (
        estimable_mask
        & np.isfinite(effects)
        & np.isfinite(coefficient_variances)
        & (coefficient_variances >= 0)
    )
    status = np.full(effects.shape, "not_estimable", dtype=object)
    status[estimable_mask & ~finite] = "not_finite"
    shrinkage_factors = np.full(effects.shape, np.nan, dtype=float)
    shrunken = effects.copy()
    applied = np.zeros(effects.shape, dtype=bool)

    if canonical_method == LFC_SHRINKAGE_NONE:
        status[finite] = "not_requested"
        shrinkage_factors[finite] = 1.0
        return LimmaPredFCmResult(
            shrunken_coefficients=shrunken,
            shrinkage_factors=shrinkage_factors,
            coefficient_variances=coefficient_variances,
            prior_variance=np.nan,
            applied=applied,
            status=status,
            requested_method=LFC_SHRINKAGE_NONE,
            method=LFC_SHRINKAGE_NONE,
        )

    if int(finite.sum()) < int(minimum_features):
        status[finite] = "prior_estimation_failed_fallback_raw"
        shrinkage_factors[finite] = 1.0
        return LimmaPredFCmResult(
            shrunken_coefficients=shrunken,
            shrinkage_factors=shrinkage_factors,
            coefficient_variances=coefficient_variances,
            prior_variance=np.nan,
            applied=applied,
            status=status,
            requested_method=canonical_method,
            method=LFC_SHRINKAGE_NONE,
        )

    prior_variance = float(
        np.mean(np.square(effects[finite]) - coefficient_variances[finite])
    )
    if not np.isfinite(prior_variance):
        status[finite] = "prior_estimation_failed_fallback_raw"
        shrinkage_factors[finite] = 1.0
        return LimmaPredFCmResult(
            shrunken_coefficients=shrunken,
            shrinkage_factors=shrinkage_factors,
            coefficient_variances=coefficient_variances,
            prior_variance=np.nan,
            applied=applied,
            status=status,
            requested_method=canonical_method,
            method=LFC_SHRINKAGE_NONE,
        )

    prior_variance = max(prior_variance, float(variance_floor))
    shrinkage_factors[finite] = prior_variance / (
        prior_variance + coefficient_variances[finite]
    )
    shrunken[finite] = effects[finite] * shrinkage_factors[finite]
    applied[finite] = True
    status[finite] = "applied"
    return LimmaPredFCmResult(
        shrunken_coefficients=shrunken,
        shrinkage_factors=shrinkage_factors,
        coefficient_variances=coefficient_variances,
        prior_variance=prior_variance,
        applied=applied,
        status=status,
        requested_method=canonical_method,
        method=canonical_method,
    )
