"""Utilities for resolving metabolomics feature IDs to KEGG compounds."""

from dataclasses import dataclass, field
import os
import re
from typing import Dict, Iterable, List

import pandas as pd


_KEGG_COMPOUND_RE = re.compile(r"(?<![A-Z0-9])(C\d{5})\b", re.IGNORECASE)


def _clean(value) -> str:
    if value is None:
        return ""
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    text = re.sub(r"\s+", " ", str(value).strip())
    return "" if text.casefold() in {"nan", "none", "null"} else text


def _key(value) -> str:
    return _clean(value).casefold()


def _norm_column(value) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(value or "").strip().casefold())


def _pick_column(data: pd.DataFrame, aliases: Iterable[str]):
    normalized = {_norm_column(column): column for column in data.columns}
    for alias in aliases:
        match = normalized.get(_norm_column(alias))
        if match is not None:
            return match
    return None


def extract_kegg_compound_ids(values: Iterable[object]) -> List[str]:
    """Extract unique KEGG Compound accessions while preserving input order."""
    compound_ids = []
    seen = set()
    for value in values or []:
        for match in _KEGG_COMPOUND_RE.findall(_clean(value)):
            compound_id = match.upper()
            if compound_id not in seen:
                seen.add(compound_id)
                compound_ids.append(compound_id)
    return compound_ids


@dataclass
class MetaboliteCompoundMapping:
    compound_ids: List[str] = field(default_factory=list)
    compound_to_features: Dict[str, List[str]] = field(default_factory=dict)
    audit_rows: List[dict] = field(default_factory=list)
    source_column: str = ""
    compound_column: str = ""

    @property
    def matched_feature_count(self) -> int:
        return len({row.get("query_feature", "") for row in self.audit_rows})


def _read_mapping_table(file_path: str) -> pd.DataFrame:
    extension = os.path.splitext(str(file_path))[1].casefold()
    if extension in {".xlsx", ".xls"}:
        return pd.read_excel(file_path)
    if extension == ".tsv":
        return pd.read_csv(file_path, sep="\t")
    if extension in {".txt", ".gmt"}:
        return pd.read_csv(file_path, sep=None, engine="python")
    return pd.read_csv(file_path)


def map_features_to_kegg_compounds(
    query_values: Iterable[object],
    mapping_file: str,
) -> MetaboliteCompoundMapping:
    """Map platform feature IDs/names to KEGG Compound IDs from a table.

    This accepts both dedicated metabolite mapping tables and mixed multi-omics
    maps such as ``source_id,canonical_id,display_name,mapping_type``.  Rows
    whose canonical value is not a KEGG Compound ID are ignored.
    """
    result = MetaboliteCompoundMapping()
    if not mapping_file or not os.path.isfile(mapping_file):
        return result
    data = _read_mapping_table(mapping_file)
    if data is None or data.empty:
        return result

    source_column = _pick_column(
        data,
        (
            "source_id", "source_feature_id", "feature_key", "feature_id",
            "metabolite_id", "metabolite", "compound_name", "query_id",
        ),
    )
    compound_column = _pick_column(
        data,
        (
            "kegg_compound_id", "kegg_compound", "kegg_id", "canonical_id",
            "compound_id", "target_id",
        ),
    )
    display_column = _pick_column(
        data,
        ("display_name", "feature_name", "metabolite_name", "compound_name", "name"),
    )
    if source_column is None or compound_column is None:
        return result

    query_by_key = {}
    for value in query_values or []:
        query = _clean(value)
        if not query:
            continue
        query_by_key.setdefault(_key(query), query)
        if "::" in query:
            query_by_key.setdefault(_key(query.split("::", 1)[1]), query)

    seen_pairs = set()
    for _, row in data.iterrows():
        source = _clean(row.get(source_column))
        display = _clean(row.get(display_column)) if display_column is not None else ""
        matched_query = query_by_key.get(_key(source)) or query_by_key.get(_key(display))
        if not matched_query:
            continue
        for compound_id in extract_kegg_compound_ids([row.get(compound_column)]):
            pair = (matched_query, compound_id)
            if pair in seen_pairs:
                continue
            seen_pairs.add(pair)
            if compound_id not in result.compound_ids:
                result.compound_ids.append(compound_id)
            features = result.compound_to_features.setdefault(compound_id, [])
            if matched_query not in features:
                features.append(matched_query)
            result.audit_rows.append({
                "query_feature": matched_query,
                "source_id": source,
                "display_name": display,
                "kegg_compound_id": compound_id,
                "mapping_file": os.path.abspath(mapping_file),
            })

    result.source_column = str(source_column)
    result.compound_column = str(compound_column)
    return result
