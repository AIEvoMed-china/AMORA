"""Memory-safe helpers for preparing feature-by-sample matrices."""

from __future__ import annotations

import os
import re
from collections import Counter
from typing import Any

import pandas as pd

try:
    from .gene_identifiers import validate_human_gene_identifiers
except ImportError:  # pragma: no cover - compatibility with direct module imports
    from gene_identifiers import validate_human_gene_identifiers


_IDENTIFIER_NAME_SCORES = {
    "geneid": 120,
    "ensemblgeneid": 120,
    "entrezgeneid": 115,
    "featureid": 110,
    "transcriptid": 110,
    "proteinid": 110,
    "metaboliteid": 110,
    "compoundid": 110,
    "genesymbol": 100,
    "genename": 95,
    "symbol": 90,
    "gene": 85,
    "feature": 75,
    "id": 70,
}

_MISSING_IDENTIFIER_TEXT = {"", "nan", "none", "null", "na", "n/a"}


def matrix_file_prefixes(file_paths) -> list[str]:
    """Keep source stems, adding parent folders/suffixes for repeated names.

    Multiple omics exports often share both a filename and sample columns.
    Their prefixes must differ before merging so label lookup remains 1-D and
    per-sample omics/scale metadata cannot overwrite another source's values.
    """
    paths = [os.fspath(path) for path in file_paths]
    stems = [os.path.splitext(os.path.basename(path))[0] for path in paths]
    counts = Counter(stem.casefold() for stem in stems)
    used = {stem.casefold() for stem in stems if counts[stem.casefold()] == 1}
    prefixes = []
    for path, stem in zip(paths, stems):
        if counts[stem.casefold()] == 1:
            prefixes.append(stem)
            continue
        parent = os.path.basename(os.path.dirname(path))
        base = f'{parent}_{stem}' if parent else stem
        prefix = base
        suffix = 2
        while prefix.casefold() in used:
            prefix = f'{base}_{suffix}'
            suffix += 1
        used.add(prefix.casefold())
        prefixes.append(prefix)
    return prefixes


def _normalized_name(value: Any) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(value or "").strip().lower())


def _identifier_quality(values) -> dict[str, float | int]:
    """Return completeness and uniqueness statistics without expanding labels."""
    series = pd.Series(values, copy=False)
    if series.empty:
        return {
            "row_count": 0,
            "valid_count": 0,
            "missing_count": 0,
            "duplicate_count": 0,
            "completeness": 0.0,
            "unique_ratio": 0.0,
        }

    valid_mask = series.notna()
    if pd.api.types.is_object_dtype(series.dtype) or pd.api.types.is_string_dtype(series.dtype):
        normalized = series.astype("string").str.strip().str.lower()
        valid_mask &= ~normalized.isin(_MISSING_IDENTIFIER_TEXT)

    valid = series.loc[valid_mask]
    valid_count = int(valid_mask.sum())
    duplicate_count = int(valid.duplicated(keep=False).sum()) if valid_count else 0
    unique_count = int(valid.nunique(dropna=True)) if valid_count else 0
    row_count = len(series)
    return {
        "row_count": row_count,
        "valid_count": valid_count,
        "missing_count": row_count - valid_count,
        "duplicate_count": duplicate_count,
        "completeness": valid_count / row_count if row_count else 0.0,
        "unique_ratio": unique_count / valid_count if valid_count else 0.0,
    }


def validate_feature_identifiers(values, identifier_name: str = "GeneID") -> dict[str, float | int]:
    """Reject missing or repeated feature IDs before pandas index alignment.

    Duplicate labels can turn a normal expression matrix into a Cartesian-style
    alignment with hundreds of millions of rows. Failing early keeps the error
    deterministic and avoids a misleading out-of-memory exception.
    """
    quality = _identifier_quality(values)
    missing_count = int(quality["missing_count"])
    duplicate_count = int(quality["duplicate_count"])
    if missing_count or duplicate_count:
        details = []
        if missing_count:
            details.append(f"{missing_count} missing/blank values")
        if duplicate_count:
            details.append(f"{duplicate_count} rows with duplicated values")
        raise ValueError(
            f"Feature identifier '{identifier_name}' is not safe for differential analysis: "
            + ", ".join(details)
            + ". Select a complete, unique ID column (for example feature_ID or GeneID)."
        )
    normalized_name = _normalized_name(identifier_name)
    if normalized_name in {
        "gene", "geneid", "geneidentifier", "genename", "genesymbol",
        "symbol", "entrezgeneid",
    }:
        validate_human_gene_identifiers(values, identifier_name)
    return quality


def _candidate_score(name: Any, quality: dict[str, float | int], position: int, *, is_index: bool) -> float:
    name_score = _IDENTIFIER_NAME_SCORES.get(_normalized_name(name), 0)
    positional_score = 8 if is_index else max(0, 5 - position)
    return (
        name_score
        + 80 * float(quality["completeness"])
        + 60 * float(quality["unique_ratio"])
        + positional_score
    )


def prepare_feature_index(dataframe: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Choose a complete, unique feature-ID source and make it the index.

    The input frame is mutated in place where pandas permits it so importing a
    large matrix does not require another full-table copy. A previous named
    index is preserved as an annotation column when a better ID column wins.
    """
    if dataframe is None or not isinstance(dataframe, pd.DataFrame) or dataframe.empty:
        raise ValueError("The expression matrix is empty.")

    candidates = []
    has_meaningful_index = not (
        isinstance(dataframe.index, pd.RangeIndex) and dataframe.index.name is None
    )
    if has_meaningful_index:
        index_name = dataframe.index.name or "index"
        quality = _identifier_quality(dataframe.index)
        candidates.append({
            "source": "index",
            "name": index_name,
            "position": -1,
            "quality": quality,
            "score": _candidate_score(index_name, quality, 0, is_index=True),
        })

    for position, column in enumerate(dataframe.columns):
        name_score = _IDENTIFIER_NAME_SCORES.get(_normalized_name(column), 0)
        if name_score == 0 and position != 0:
            continue
        quality = _identifier_quality(dataframe[column])
        candidates.append({
            "source": "column",
            "name": column,
            "position": position,
            "quality": quality,
            "score": _candidate_score(column, quality, position, is_index=False),
        })

    if not candidates:
        raise ValueError("No feature identifier column was found in the expression matrix.")

    selected = max(candidates, key=lambda item: item["score"])
    if selected["source"] == "column":
        old_index_name = dataframe.index.name
        if has_meaningful_index and old_index_name and old_index_name not in dataframe.columns:
            dataframe.insert(0, old_index_name, dataframe.index.to_numpy(copy=False))
        dataframe.set_index(selected["name"], drop=True, inplace=True)

    dataframe.index.name = "GeneID"
    quality = validate_feature_identifiers(dataframe.index, str(selected["name"]))
    return dataframe, {
        "selected_source": selected["source"],
        "selected_name": str(selected["name"]),
        **quality,
    }
