"""Human gene-identifier validation and canonicalization helpers.

The generic AMORA matrix loader must not silently treat spreadsheet-corrupted
gene symbols (for example ``1-Mar``) or missing-symbol composites (for example
``?|100130426``) as valid gene symbols.  Dataset-specific repair remains
explicit because some historic aliases, notably ``DEC1``, are ambiguous
without source context.
"""

from __future__ import annotations

import re
from typing import Any, Iterable, Mapping

import pandas as pd


_EXCEL_DATE_GENE_RE = re.compile(
    r"^(?:\d{1,2}[-/ ](?:JAN|FEB|MAR|APR|MAY|JUN|JUL|AUG|SEP|OCT|NOV|DEC)"
    r"|(?:JAN|FEB|MAR|APR|MAY|JUN|JUL|AUG|SEP|OCT|NOV|DEC)[-/ ]\d{1,2})$",
    re.IGNORECASE,
)
_MISSING_SYMBOL_ENTREZ_RE = re.compile(r"^\?\|\d+$")


# HGNC replaced the legacy MARCH1--MARCH11 symbols with MARCHF1--MARCHF11.
HUMAN_LEGACY_SYMBOL_MAP = {
    **{f"MARCH{number}": f"MARCHF{number}" for number in range(1, 12)},
    **{f"{number}-MAR": f"MARCHF{number}" for number in range(1, 12)},
    **{f"MAR-{number}": f"MARCHF{number}" for number in range(1, 12)},
}


def _clean_identifier(value: Any) -> str | None:
    if value is None or pd.isna(value):
        return None
    text = str(value).strip()
    if not text or text.casefold() in {"nan", "none", "null", "na", "n/a"}:
        return None
    return text.upper()


def audit_human_gene_identifiers(values: Iterable[Any]) -> dict[str, Any]:
    """Describe suspicious gene identifiers without modifying them."""

    series = pd.Series(values, copy=False, dtype="string").str.strip()
    normalized = series.str.upper()
    date_mask = normalized.fillna("").str.match(_EXCEL_DATE_GENE_RE)
    missing_symbol_mask = normalized.fillna("").str.match(_MISSING_SYMBOL_ENTREZ_RE)
    return {
        "excel_date_like_count": int(date_mask.sum()),
        "missing_symbol_entrez_count": int(missing_symbol_mask.sum()),
        "excel_date_like_examples": normalized.loc[date_mask].drop_duplicates().head(10).tolist(),
        "missing_symbol_entrez_examples": normalized.loc[missing_symbol_mask].drop_duplicates().head(10).tolist(),
    }


def validate_human_gene_identifiers(values: Iterable[Any], identifier_name: str = "GeneID") -> dict[str, Any]:
    """Reject gene labels that would create false rows or failed joins."""

    audit = audit_human_gene_identifiers(values)
    problems = []
    if audit["excel_date_like_count"]:
        problems.append(
            f"{audit['excel_date_like_count']} spreadsheet-date-like gene labels "
            f"(examples: {audit['excel_date_like_examples']})"
        )
    if audit["missing_symbol_entrez_count"]:
        problems.append(
            f"{audit['missing_symbol_entrez_count']} missing-symbol Entrez labels "
            f"(examples: {audit['missing_symbol_entrez_examples']})"
        )
    if problems:
        raise ValueError(
            f"Gene identifier '{identifier_name}' requires normalization before analysis: "
            + "; ".join(problems)
            + ". Repair/map these identifiers explicitly; AMORA will not silently analyze "
            "them as independent gene symbols."
        )
    return audit


def canonicalize_human_gene_identifiers(
    values: Iterable[Any],
    *,
    explicit_map: Mapping[str, str] | None = None,
    missing_symbol_entrez_map: Mapping[str, str] | None = None,
    drop_identifiers: Iterable[str] | None = None,
) -> tuple[pd.Series, pd.DataFrame]:
    """Return current uppercase symbols plus an auditable row-level mapping.

    ``explicit_map`` is required for source-dependent aliases such as DEC1.
    ``missing_symbol_entrez_map`` must be based on an external annotation
    authority; unresolved composites are intentionally left unchanged so the
    validator can stop an unsafe downstream analysis.
    """

    source = pd.Series(values, copy=False, dtype="string")
    explicit = {
        str(key).strip().upper(): str(value).strip().upper()
        for key, value in (explicit_map or {}).items()
    }
    entrez = {
        str(key).strip().upper(): str(value).strip().upper()
        for key, value in (missing_symbol_entrez_map or {}).items()
    }
    dropped = {str(value).strip().upper() for value in (drop_identifiers or [])}

    canonical: list[str | pd._libs.missing.NAType] = []
    statuses: list[str] = []
    for value in source:
        cleaned = _clean_identifier(value)
        if cleaned is None:
            canonical.append(pd.NA)
            statuses.append("missing")
            continue
        if cleaned in dropped:
            canonical.append(pd.NA)
            statuses.append("dropped_unresolvable_or_redundant")
            continue
        if cleaned in explicit:
            canonical.append(explicit[cleaned])
            statuses.append("explicit_source_mapping")
            continue
        if cleaned in entrez:
            canonical.append(entrez[cleaned])
            statuses.append("entrez_to_symbol")
            continue
        if cleaned in HUMAN_LEGACY_SYMBOL_MAP:
            canonical.append(HUMAN_LEGACY_SYMBOL_MAP[cleaned])
            statuses.append("legacy_or_excel_date_to_current_symbol")
            continue
        canonical.append(cleaned)
        statuses.append("unchanged")

    canonical_series = pd.Series(canonical, index=source.index, dtype="string")
    audit = pd.DataFrame(
        {
            "source_identifier": source,
            "canonical_identifier": canonical_series,
            "mapping_status": statuses,
        }
    )
    return canonical_series, audit
