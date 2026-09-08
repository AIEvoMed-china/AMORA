"""Standard Robust Rank Aggregation (RRA) utilities.

The statistic follows the reference implementation in the R package
``RobustRankAggreg``:

* ranks are normalized to the interval ``(0, 1]``;
* each sorted rank is evaluated with its beta order-statistic CDF;
* the minimum beta score is corrected with ``min(rho * k, 1)`` by default;
* the optional exact correction mirrors ``correctBetaPvaluesExact`` and is
  exposed only as an advanced option because the reference package warns that
  it is numerically unstable.

RRA itself is unweighted.  Benjamini-Hochberg adjusted values are added as a
separate convenience column and are not substituted for the reference RRA
score.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import factorial
from typing import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy.stats import beta


@dataclass(frozen=True)
class RRAResult:
    """Container returned by :func:`aggregate_rank_matrix`."""

    ranked: pd.DataFrame
    rank_matrix: pd.DataFrame
    audit: dict


def benjamini_hochberg(values: Iterable[float]) -> np.ndarray:
    """Return BH-adjusted values while retaining missing positions."""

    numeric = np.asarray(list(values), dtype=float)
    adjusted = np.full(numeric.shape, np.nan, dtype=float)
    valid = np.isfinite(numeric) & (numeric >= 0.0) & (numeric <= 1.0)
    if not np.any(valid):
        return adjusted
    observed = numeric[valid]
    order = np.argsort(observed, kind="mergesort")
    ordered = observed[order]
    corrected = ordered * len(ordered) / np.arange(1, len(ordered) + 1)
    corrected = np.minimum.accumulate(corrected[::-1])[::-1]
    restored = np.empty_like(corrected)
    restored[order] = np.minimum(corrected, 1.0)
    adjusted[valid] = restored
    return adjusted


def beta_scores(normalized_ranks: Iterable[float]) -> np.ndarray:
    """Mirror ``RobustRankAggreg::betaScores`` for one rank vector."""

    ranks = np.asarray(list(normalized_ranks), dtype=float)
    ranks = np.sort(ranks[np.isfinite(ranks)])
    if ranks.size == 0:
        return np.asarray([], dtype=float)
    if np.any((ranks < 0.0) | (ranks > 1.0)):
        raise ValueError("Normalized RRA ranks must be in [0, 1].")
    orders = np.arange(1, ranks.size + 1)
    return np.asarray(beta.cdf(ranks, orders, ranks.size - orders + 1), dtype=float)


def _sum_stuart(values: np.ndarray, rank_value: float) -> float:
    count = len(values)
    orders = np.arange(1, count + 1, dtype=float)
    signs = np.power(-1.0, orders + 1.0)
    denominators = np.asarray([factorial(int(order)) for order in orders], dtype=float)
    return float(np.sum(signs * values[::-1] * np.power(rank_value, orders) / denominators))


def _q_stuart(rank_values: Iterable[float]) -> float:
    ranks = np.asarray(list(rank_values), dtype=float)
    ranks = np.sort(ranks[np.isfinite(ranks)])
    count = ranks.size
    if count == 0:
        return np.nan
    values = np.ones(count + 1, dtype=float)
    for index in range(1, count + 1):
        values[index] = _sum_stuart(values[:index], ranks[count - index])
    return float(factorial(count) * values[count])


def _exact_rho_correction(raw_rho: float, list_count: int) -> float:
    orders = np.arange(1, list_count + 1)
    quantiles = beta.ppf(raw_rho, orders, list_count - orders + 1)
    score = 1.0 - _q_stuart(1.0 - quantiles)
    # Floating-point cancellation in the Stuart recursion can yield tiny
    # excursions outside the probability interval.
    return float(np.clip(score, 0.0, 1.0))


def rho_score(
    normalized_ranks: Iterable[float],
    *,
    exact: bool = False,
) -> tuple[float, float, int]:
    """Return ``(RRA_score, raw_min_beta, best_order_statistic)``.

    The default approximate correction is the default of the current reference
    R package.  It is generally preferable to the exact option, which is kept
    for reproducibility with explicit R calls.
    """

    scores = beta_scores(normalized_ranks)
    if scores.size == 0:
        return np.nan, np.nan, 0
    best_index = int(np.argmin(scores))
    raw_rho = float(scores[best_index])
    if exact:
        corrected = _exact_rho_correction(raw_rho, len(scores))
    else:
        corrected = float(min(raw_rho * len(scores), 1.0))
    return corrected, raw_rho, best_index + 1


def _validate_item_values(items: pd.Series, item_col: str) -> pd.Series:
    cleaned = items.astype("string").str.strip()
    invalid = cleaned.isna() | cleaned.eq("")
    if invalid.any():
        raise ValueError(f"Column {item_col!r} contains {int(invalid.sum())} blank item identifiers.")
    duplicated = cleaned.duplicated(keep=False)
    if duplicated.any():
        examples = cleaned.loc[duplicated].drop_duplicates().head(5).tolist()
        raise ValueError(
            f"Column {item_col!r} must contain one row per item; duplicate examples: {examples}."
        )
    return cleaned


def score_columns_to_rank_matrix(
    frame: pd.DataFrame,
    *,
    item_col: str,
    score_columns: Sequence[str],
    directions: Mapping[str, str | bool] | Sequence[str | bool] | None = None,
    universe_size: int | None = None,
    missing_policy: str = "bottom",
    tie_method: str = "min",
) -> tuple[pd.DataFrame, dict]:
    """Convert score columns from one wide table into normalized RRA ranks.

    ``directions`` entries may be ``ascending``/``descending`` or booleans,
    where ``True`` means lower values rank first.  ``missing_policy='bottom'``
    models omitted items from partial top lists.  ``structural_na`` ignores a
    missing list value for that item, matching ``rankMatrix(full=TRUE)``.
    """

    if item_col not in frame.columns:
        raise ValueError(f"Item column {item_col!r} was not found.")
    columns = [str(column) for column in score_columns]
    if len(columns) < 2:
        raise ValueError("Standard RRA requires at least two ranking columns.")
    missing_columns = [column for column in columns if column not in frame.columns]
    if missing_columns:
        raise ValueError(f"Ranking columns were not found: {missing_columns}")
    if len(set(columns)) != len(columns):
        raise ValueError("Ranking columns must be unique.")
    if missing_policy not in {"bottom", "structural_na"}:
        raise ValueError("missing_policy must be 'bottom' or 'structural_na'.")
    if tie_method not in {"min", "average", "dense", "first", "max"}:
        raise ValueError("Unsupported tie_method.")

    items = _validate_item_values(frame[item_col], item_col)
    observed_count = len(items)
    if universe_size is None:
        universe_size = observed_count
    universe_size = int(universe_size)
    if universe_size < observed_count:
        raise ValueError(
            f"universe_size ({universe_size}) cannot be smaller than the {observed_count} input items."
        )

    if directions is None:
        direction_map = {column: "ascending" for column in columns}
    elif isinstance(directions, Mapping):
        direction_map = {column: directions.get(column, "ascending") for column in columns}
    else:
        if len(directions) != len(columns):
            raise ValueError("directions must have the same length as score_columns.")
        direction_map = dict(zip(columns, directions))

    rank_matrix = pd.DataFrame(index=pd.Index(items.tolist(), name=item_col))
    rank_details: dict[str, dict] = {}
    for column in columns:
        values = pd.to_numeric(frame[column], errors="coerce")
        finite = values.notna() & np.isfinite(values)
        if not finite.any():
            raise ValueError(f"Ranking column {column!r} contains no finite numeric values.")
        direction = direction_map[column]
        if isinstance(direction, str):
            normalized_direction = direction.strip().casefold()
            if normalized_direction not in {"ascending", "descending", "asc", "desc"}:
                raise ValueError(
                    f"Direction for {column!r} must be ascending or descending, not {direction!r}."
                )
            ascending = normalized_direction in {"ascending", "asc"}
        else:
            ascending = bool(direction)
        ranks = values.where(finite).rank(method=tie_method, ascending=ascending)
        # RobustRankAggreg::rankMatrix(full=TRUE) normalizes each complete
        # platform-specific list by its own length.  Partial top lists instead
        # use the common candidate universe N and place omissions at rank 1.
        denominator = int(finite.sum()) if missing_policy == "structural_na" else universe_size
        normalized = ranks / float(denominator)
        if missing_policy == "bottom":
            normalized = normalized.fillna(1.0)
        rank_matrix[column] = normalized.to_numpy(dtype=float)
        rank_details[column] = {
            "ascending": bool(ascending),
            "finite_items": int(finite.sum()),
            "missing_items": int((~finite).sum()),
            "normalization_denominator": int(denominator),
        }

    audit = {
        "input_mode": "wide_score_columns",
        "item_column": item_col,
        "ranking_columns": columns,
        "ranking_details": rank_details,
        "observed_item_count": observed_count,
        "candidate_universe_size": (
            universe_size
            if missing_policy == "bottom"
            else {column: rank_details[column]["normalization_denominator"] for column in columns}
        ),
        "missing_policy": missing_policy,
        "tie_method": tie_method,
    }
    return rank_matrix, audit


def rank_lists_to_matrix(
    ranked_lists: Mapping[str, Sequence[str]],
    *,
    universe_size: int | Mapping[str, int] | None = None,
    missing_policy: str = "bottom",
) -> tuple[pd.DataFrame, dict]:
    """Mirror ``RobustRankAggreg::rankMatrix`` for ordered item lists."""

    if len(ranked_lists) < 2:
        raise ValueError("Standard RRA requires at least two ranked lists.")
    if missing_policy not in {"bottom", "structural_na"}:
        raise ValueError("missing_policy must be 'bottom' or 'structural_na'.")

    cleaned_lists: dict[str, list[str]] = {}
    union: list[str] = []
    seen_union: set[str] = set()
    for raw_name, raw_items in ranked_lists.items():
        name = str(raw_name).strip()
        if not name or name in cleaned_lists:
            raise ValueError("Every ranked list must have a non-empty unique name.")
        cleaned: list[str] = []
        seen: set[str] = set()
        for raw_item in raw_items:
            if pd.isna(raw_item):
                continue
            item = str(raw_item).strip()
            if not item:
                continue
            if item in seen:
                raise ValueError(f"Ranked list {name!r} contains duplicate item {item!r}.")
            seen.add(item)
            cleaned.append(item)
            if item not in seen_union:
                seen_union.add(item)
                union.append(item)
        if not cleaned:
            raise ValueError(f"Ranked list {name!r} is empty.")
        cleaned_lists[name] = cleaned

    if missing_policy == "structural_na":
        denominators = {name: len(items) for name, items in cleaned_lists.items()}
    elif universe_size is None:
        denominators = {name: len(union) for name in cleaned_lists}
    elif isinstance(universe_size, Mapping):
        denominators = {name: int(universe_size[name]) for name in cleaned_lists}
    else:
        denominators = {name: int(universe_size) for name in cleaned_lists}

    for name, denominator in denominators.items():
        if denominator < len(cleaned_lists[name]):
            raise ValueError(
                f"Universe size for {name!r} ({denominator}) is smaller than its list length "
                f"({len(cleaned_lists[name])})."
            )

    fill_value = 1.0 if missing_policy == "bottom" else np.nan
    matrix = pd.DataFrame(fill_value, index=pd.Index(union, name="item"), columns=cleaned_lists)
    for name, items in cleaned_lists.items():
        matrix.loc[items, name] = np.arange(1, len(items) + 1, dtype=float) / denominators[name]

    audit = {
        "input_mode": "ordered_rank_lists",
        "list_names": list(cleaned_lists),
        "list_lengths": {name: len(items) for name, items in cleaned_lists.items()},
        "candidate_universe_sizes": denominators,
        "observed_item_count": len(union),
        "missing_policy": missing_policy,
    }
    return matrix, audit


def aggregate_rank_matrix(
    rank_matrix: pd.DataFrame,
    *,
    exact: bool = False,
    fdr_threshold: float = 0.05,
    audit: dict | None = None,
) -> RRAResult:
    """Aggregate an already normalized rank matrix using standard RRA."""

    if rank_matrix.shape[1] < 2:
        raise ValueError("Standard RRA requires at least two rank-list columns.")
    if rank_matrix.empty:
        raise ValueError("The RRA rank matrix is empty.")
    numeric = rank_matrix.apply(pd.to_numeric, errors="coerce")
    finite = numeric.to_numpy(dtype=float)
    invalid = np.isfinite(finite) & ((finite < 0.0) | (finite > 1.0))
    if np.any(invalid):
        raise ValueError("The normalized rank matrix contains values outside [0, 1].")
    if not 0.0 <= float(fdr_threshold) <= 1.0:
        raise ValueError("fdr_threshold must be in [0, 1].")

    rows: list[dict] = []
    for item, row in numeric.iterrows():
        values = row.to_numpy(dtype=float)
        valid_values = values[np.isfinite(values)]
        score, raw_rho, best_order = rho_score(valid_values, exact=exact)
        rows.append(
            {
                "item": str(item),
                "RRA_score": score,
                "RRA_raw_min_beta": raw_rho,
                "RRA_best_order_statistic": best_order,
                "RRA_valid_list_count": int(len(valid_values)),
                "RRA_mean_normalized_rank": (
                    float(np.mean(valid_values)) if len(valid_values) else np.nan
                ),
                "RRA_best_normalized_rank": (
                    float(np.min(valid_values)) if len(valid_values) else np.nan
                ),
            }
        )
    ranked = pd.DataFrame(rows)
    ranked["RRA_padj_BH"] = benjamini_hochberg(ranked["RRA_score"])
    ranked["RRA_significant"] = ranked["RRA_padj_BH"].le(float(fdr_threshold))
    ranked["RRA_statistical_tie_rank"] = ranked["RRA_score"].rank(
        method="min", ascending=True, na_option="bottom"
    )
    ranked = ranked.sort_values(
        ["RRA_score", "RRA_mean_normalized_rank", "item"],
        ascending=[True, True, True],
        kind="mergesort",
        na_position="last",
    ).reset_index(drop=True)
    ranked.insert(1, "RRA_rank", np.arange(1, len(ranked) + 1))

    matrix_output = numeric.copy()
    matrix_output.insert(0, "item", matrix_output.index.astype(str))
    matrix_output = matrix_output.reset_index(drop=True)
    ranked = ranked.merge(matrix_output, on="item", how="left", validate="one_to_one")

    complete_audit = dict(audit or {})
    complete_audit.update(
        {
            "method": "RobustRankAggreg RRA",
            "reference_function": "aggregateRanks(method='RRA')",
            "exact": bool(exact),
            "score_correction": (
                "correctBetaPvaluesExact" if exact else "min(raw_min_beta * valid_list_count, 1)"
            ),
            "weighted": False,
            "fdr_method": "Benjamini-Hochberg (reported separately from RRA_score)",
            "fdr_threshold": float(fdr_threshold),
            "result_item_count": int(len(ranked)),
            "significant_item_count": int(ranked["RRA_significant"].sum()),
        }
    )
    return RRAResult(ranked=ranked, rank_matrix=matrix_output, audit=complete_audit)


def aggregate_score_columns(
    frame: pd.DataFrame,
    *,
    item_col: str,
    score_columns: Sequence[str],
    directions: Mapping[str, str | bool] | Sequence[str | bool] | None = None,
    universe_size: int | None = None,
    missing_policy: str = "bottom",
    tie_method: str = "min",
    exact: bool = False,
    fdr_threshold: float = 0.05,
) -> RRAResult:
    """Convenience wrapper for wide score/ranking tables."""

    matrix, audit = score_columns_to_rank_matrix(
        frame,
        item_col=item_col,
        score_columns=score_columns,
        directions=directions,
        universe_size=universe_size,
        missing_policy=missing_policy,
        tie_method=tie_method,
    )
    result = aggregate_rank_matrix(
        matrix,
        exact=exact,
        fdr_threshold=fdr_threshold,
        audit=audit,
    )
    ranked = result.ranked.rename(columns={"item": item_col})
    matrix_output = result.rank_matrix.rename(columns={"item": item_col})
    return RRAResult(ranked=ranked, rank_matrix=matrix_output, audit=result.audit)


__all__ = [
    "RRAResult",
    "aggregate_rank_matrix",
    "aggregate_score_columns",
    "benjamini_hochberg",
    "beta_scores",
    "rank_lists_to_matrix",
    "rho_score",
    "score_columns_to_rank_matrix",
]
