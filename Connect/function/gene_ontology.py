"""Species-aware GO annotation with explicit identifier-mapping audit rows."""

from __future__ import annotations

from dataclasses import dataclass, field
import re
from typing import Any, Dict, Iterable, List, Mapping, Optional

from .species_support import species_profile


ENSEMBL_GENE_RE = re.compile(r"^ENS[A-Z]*G\d+(?:\.\d+)?$", re.IGNORECASE)


class GOAnnotationError(RuntimeError):
    """Raised when native-species GO annotation cannot be completed safely."""


@dataclass
class GOAnnotationResult:
    mapping_rows: List[Dict[str, Any]] = field(default_factory=list)
    audit_rows: List[Dict[str, Any]] = field(default_factory=list)
    pathway_genes_map: Dict[str, List[str]] = field(default_factory=dict)
    annotations_by_symbol: Dict[str, Dict[str, List[str]]] = field(default_factory=dict)
    provenance: Dict[str, Any] = field(default_factory=dict)


def _clean_identifiers(values: Iterable[Any]) -> List[str]:
    result: List[str] = []
    seen = set()
    for value in values or []:
        text = str(value or "").strip()
        if not text or text.casefold() in {"nan", "none", "null", "unknown"}:
            continue
        key = text.casefold()
        if key in seen:
            continue
        seen.add(key)
        result.append(text)
    return result


def _go_terms(value: Any) -> List[Mapping[str, Any]]:
    if isinstance(value, Mapping):
        return [value]
    if isinstance(value, list):
        return [item for item in value if isinstance(item, Mapping)]
    return []


def _ensembl_gene_values(value: Any) -> List[str]:
    if isinstance(value, Mapping):
        value = [value]
    result = []
    for item in value or []:
        if isinstance(item, Mapping):
            gene = str(item.get("gene") or "").strip()
        else:
            gene = str(item or "").strip()
        if gene and gene not in result:
            result.append(gene)
    return result


def query_go_annotations(
    identifiers: Iterable[Any],
    *,
    species: str = "Human",
    client=None,
) -> GOAnnotationResult:
    """Query MyGene GO annotations in the requested native species.

    Rat aliases resolve to ``species='rat'``/TaxID 10116 and ENSRNOG values are
    queried as Ensembl gene identifiers. No cross-species fallback is allowed.
    """

    clean = _clean_identifiers(identifiers)
    if not clean:
        raise GOAnnotationError("GO annotation requires at least one gene identifier.")
    profile = species_profile(species)
    if client is None:
        try:
            import mygene
        except ImportError as exc:
            raise GOAnnotationError("The mygene package is required for GO annotation.") from exc
        client = mygene.MyGeneInfo()

    try:
        payload = client.querymany(
            clean,
            scopes="symbol,alias,ensembl.gene,entrezgene",
            fields="go,symbol,ensembl.gene,entrezgene",
            species=profile.mygene_species,
            as_dataframe=False,
        )
    except Exception as exc:
        raise GOAnnotationError(
            f"GO annotation failed for {profile.canonical_name}; no Human fallback was used: {exc}"
        ) from exc
    if not isinstance(payload, list):
        raise GOAnnotationError("MyGene returned an invalid GO annotation response.")

    requested = {value.casefold(): value for value in clean}
    seen_queries = set()
    mapping_rows: List[Dict[str, Any]] = []
    audit_rows: List[Dict[str, Any]] = []
    pathway_genes_map: Dict[str, List[str]] = {}
    annotations: Dict[str, Dict[str, List[str]]] = {}

    for record in payload:
        if not isinstance(record, Mapping):
            continue
        query_value = str(record.get("query") or "").strip()
        original = requested.get(query_value.casefold(), query_value)
        if original:
            seen_queries.add(original.casefold())
        not_found = bool(record.get("notfound"))
        symbol = str(record.get("symbol") or "").strip()
        ensembl_values = _ensembl_gene_values(record.get("ensembl"))
        categories = record.get("go") if isinstance(record.get("go"), Mapping) else {}
        mapped_terms = 0
        if symbol:
            annotations.setdefault(symbol, {"BP": [], "CC": [], "MF": []})
        for category in ("BP", "CC", "MF"):
            for term in _go_terms(categories.get(category)):
                go_id = str(term.get("id") or "").strip()
                go_name = str(term.get("term") or term.get("name") or "").strip()
                if not go_id:
                    continue
                mapped_terms += 1
                label = f"{category}:{go_id}" + (f" {go_name}" if go_name else "")
                display_gene = symbol or original
                if label not in annotations.setdefault(
                    display_gene, {"BP": [], "CC": [], "MF": []}
                )[category]:
                    annotations[display_gene][category].append(
                        go_id + (f" {go_name}" if go_name else "")
                    )
                pathway_genes_map.setdefault(label, [])
                if display_gene not in pathway_genes_map[label]:
                    pathway_genes_map[label].append(display_gene)
                mapping_rows.append({
                    "gene_name": display_gene,
                    "query_identifier": original,
                    "matched_symbol": symbol,
                    "matched_ensembl_gene": "; ".join(ensembl_values),
                    "go_category": category,
                    "go_id": go_id,
                    "go_term": go_name,
                    "pathway": label,
                    "source": "GO",
                    "source_database": "GO via MyGene.info",
                    "species": profile.canonical_name,
                    "taxid": profile.taxid,
                    "mapping_status": "mapped",
                    "mapping_source": "native_species_mygene",
                })
        audit_rows.append({
            "query_identifier": original,
            "input_identifier_type": (
                "ensembl_gene" if ENSEMBL_GENE_RE.fullmatch(original or "") else "symbol_or_alias"
            ),
            "matched_symbol": symbol,
            "matched_ensembl_gene": "; ".join(ensembl_values),
            "go_term_count": mapped_terms,
            "mapping_status": (
                "not_found" if not_found else ("mapped" if mapped_terms else "matched_without_go")
            ),
            "species": profile.canonical_name,
            "taxid": profile.taxid,
            "mapping_source": "native_species_mygene",
        })

    for value in clean:
        if value.casefold() not in seen_queries:
            audit_rows.append({
                "query_identifier": value,
                "input_identifier_type": (
                    "ensembl_gene" if ENSEMBL_GENE_RE.fullmatch(value) else "symbol_or_alias"
                ),
                "matched_symbol": "",
                "matched_ensembl_gene": "",
                "go_term_count": 0,
                "mapping_status": "missing_from_response",
                "species": profile.canonical_name,
                "taxid": profile.taxid,
                "mapping_source": "native_species_mygene",
            })

    return GOAnnotationResult(
        mapping_rows=mapping_rows,
        audit_rows=audit_rows,
        pathway_genes_map=pathway_genes_map,
        annotations_by_symbol=annotations,
        provenance={
            "source": "MyGene.info",
            "mapping_mode": "native_species",
            "species": profile.canonical_name,
            "mygene_species": profile.mygene_species,
            "taxid": profile.taxid,
            "identifiers_requested": len(clean),
            "identifiers_mapped_to_go": len({row["query_identifier"] for row in mapping_rows}),
            "go_terms": len(pathway_genes_map),
            "human_fallback_used": False,
        },
    )
