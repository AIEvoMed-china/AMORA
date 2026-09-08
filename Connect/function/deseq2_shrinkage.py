"""Shared PyDESeq2 log2-fold-change shrinkage helpers.

The helpers in this module deliberately keep inferential quantities from the
unshrunk Wald fit.  PyDESeq2's heavy-tailed adaptive MAP step changes only the
reported effect estimate and its standard error; it does not recompute the
Wald statistic, p-value, or adjusted p-value.
"""

from __future__ import annotations

from typing import Any, Optional, Sequence

import numpy as np
import pandas as pd


LFC_SHRINKAGE_NONE = "none"
LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP = "pydeseq2_adaptive_map"

_SHRINKAGE_ALIASES = {
    "": LFC_SHRINKAGE_NONE,
    "none": LFC_SHRINKAGE_NONE,
    "off": LFC_SHRINKAGE_NONE,
    "false": LFC_SHRINKAGE_NONE,
    "pydeseq2_adaptive_map": LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
    "pydeseq2_map": LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
    "adaptive_map": LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
    "map": LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
}


def normalize_deseq2_lfc_shrinkage(method: Any) -> str:
    """Return the canonical shrinkage method name or raise for invalid input."""

    key = str(method or "none").strip().casefold().replace("-", "_")
    if key not in _SHRINKAGE_ALIASES:
        raise ValueError(
            "Unsupported DESeq2 LFC shrinkage method "
            f"{method!r}; choose 'none' or "
            f"'{LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP}'."
        )
    return _SHRINKAGE_ALIASES[key]


def _casefold_match(available: Sequence[str], candidate: str) -> list[str]:
    candidate_key = str(candidate).strip().casefold()
    return [str(name) for name in available if str(name).strip().casefold() == candidate_key]


def resolve_deseq2_shrinkage_coefficient(
    available: Sequence[str],
    *,
    factor: str,
    numerator: str,
    denominator: Optional[str] = None,
    requested: Optional[str] = None,
) -> str:
    """Resolve one coefficient without guessing when multiple matches exist."""

    names = [str(name) for name in available]
    if requested not in (None, ""):
        direct = _casefold_match(names, str(requested))
        if len(direct) == 1:
            return direct[0]

    candidates = [
        f"{factor}[T.{numerator}]",
        f"{factor}_{numerator}",
    ]
    if denominator not in (None, ""):
        candidates.extend(
            [
                f"{factor}_{numerator}_vs_{denominator}",
                f"{factor}_{numerator}_vs_",
            ]
        )
    for candidate in candidates:
        direct = _casefold_match(names, candidate)
        if len(direct) == 1:
            return direct[0]

    search_terms = [str(requested)] if requested not in (None, "") else candidates
    matches = [
        name
        for name in names
        if any(
            str(term).strip().casefold() in name.strip().casefold()
            for term in search_terms
            if str(term).strip()
        )
    ]
    matches = list(dict.fromkeys(matches))
    if len(matches) == 1:
        return matches[0]

    target = requested or f"{factor}: {numerator} vs {denominator}"
    raise ValueError(
        f"Could not resolve DESeq2 shrinkage coefficient {target!r}; "
        f"available coefficients: {names}"
    )


def _shrinkage_convergence(stats: Any, index: pd.Index) -> pd.Series:
    values = getattr(stats, "_LFC_shrink_converged", None)
    convergence = pd.Series(pd.NA, index=index, dtype="boolean")
    if values is None:
        return convergence
    if isinstance(values, pd.Series):
        aligned = values.reindex(index)
    else:
        array = np.asarray(values).reshape(-1)
        if len(array) != len(index):
            return convergence
        aligned = pd.Series(array, index=index)
    numeric = pd.to_numeric(aligned, errors="coerce")
    finite = numeric.notna()
    convergence.loc[finite] = numeric.loc[finite].astype(bool)
    return convergence


def apply_deseq2_lfc_shrinkage(
    stats: Any,
    *,
    factor: str,
    numerator: str,
    denominator: Optional[str] = None,
    method: Any = LFC_SHRINKAGE_NONE,
    adapt: bool = True,
    requested_coefficient: Optional[str] = None,
    available_coefficients: Optional[Sequence[str]] = None,
) -> dict[str, Any]:
    """Apply optional PyDESeq2 adaptive MAP shrinkage and retain raw results."""

    canonical_method = normalize_deseq2_lfc_shrinkage(method)
    if not hasattr(stats, "results_df"):
        raise RuntimeError("DeseqStats.summary() must run before LFC shrinkage.")
    raw_results = stats.results_df.copy()
    outcome: dict[str, Any] = {
        "method": canonical_method,
        "adapt": bool(adapt),
        "coefficient": "",
        "raw_results": raw_results,
        "shrunk_results": None,
        "converged": pd.Series(pd.NA, index=raw_results.index, dtype="boolean"),
    }
    if canonical_method == LFC_SHRINKAGE_NONE:
        return outcome

    coefficients = (
        [] if available_coefficients is None else list(available_coefficients)
    )
    if not coefficients:
        lfc = getattr(stats, "LFC", None)
        if lfc is not None and hasattr(lfc, "columns"):
            coefficients = [str(name) for name in lfc.columns]
    coefficient = resolve_deseq2_shrinkage_coefficient(
        coefficients,
        factor=str(factor),
        numerator=str(numerator),
        denominator=None if denominator is None else str(denominator),
        requested=requested_coefficient,
    )
    stats.lfc_shrink(coeff=coefficient, adapt=bool(adapt))
    shrunk_results = stats.results_df.copy()
    convergence = _shrinkage_convergence(stats, shrunk_results.index)

    # Never mix raw and shrunk effects. A failed per-feature MAP fit is left
    # missing in the shrunk columns and is explicitly identified by the flag.
    failed = convergence.eq(False).fillna(False)
    for column in ("log2FoldChange", "lfcSE"):
        if column in shrunk_results.columns:
            shrunk_results.loc[failed, column] = np.nan

    outcome.update(
        {
            "coefficient": coefficient,
            "shrunk_results": shrunk_results,
            "converged": convergence,
        }
    )
    return outcome
