"""Reusable pathway-annotation services shared by the desktop UI and Agent.

Reactome gene-set membership and Reactome over-representation analysis are
deliberately kept as separate concepts.  The bundled GMT provides reproducible
gene-to-pathway annotations.  Optional official Analysis Service results add
statistics without changing or fabricating the bundled membership evidence.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
import json
import os
import re
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

try:
    from .reactome_api import ReactomeAPIError, ReactomeClient, analysis_pathway_rows
except ImportError:  # PyInstaller/top-level ``function`` package layout.
    from function.reactome_api import ReactomeAPIError, ReactomeClient, analysis_pathway_rows


REACTOME_STABLE_ID_RE = re.compile(r"R-[A-Z]{3}-\d+(?:\.\d+)?", re.IGNORECASE)
SUPPORTED_LOCAL_SPECIES = {"human", "homo sapiens", "hsa"}


class PathwayAnnotationError(RuntimeError):
    """Structured error raised for invalid or unavailable annotation inputs."""

    def __init__(self, code: str, message: str, *, details: Optional[Mapping[str, Any]] = None):
        super().__init__(message)
        self.code = str(code)
        self.details = dict(details or {})


@dataclass
class PathwayAnnotationResult:
    """Canonical Reactome query result used by UI, exports, and tests."""

    pathway_rows: List[Dict[str, Any]] = field(default_factory=list)
    membership_rows: List[Dict[str, Any]] = field(default_factory=list)
    pathway_genes_map: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)
    provenance: Dict[str, Any] = field(default_factory=dict)
    raw_online: Optional[Dict[str, Any]] = None


def _clean_gene_values(values: Iterable[Any]) -> List[str]:
    cleaned: List[str] = []
    seen = set()
    for value in values or []:
        text = str(value or "").strip()
        if not text or text.casefold() in {"nan", "none", "null", "unknown"}:
            continue
        key = text.casefold()
        if key in seen:
            continue
        seen.add(key)
        cleaned.append(text)
    return cleaned


def _clean_keywords(values: Optional[Sequence[Any]]) -> List[str]:
    if values is None:
        return []
    if isinstance(values, str):
        values = re.split(r"[,;|\n\r]+", values)
    return [str(value).strip().casefold() for value in values if str(value).strip()]


def _read_manifest(gmt_file: str) -> Dict[str, Any]:
    manifest_path = os.path.join(os.path.dirname(os.path.abspath(gmt_file)), "manifest.json")
    try:
        with open(manifest_path, "r", encoding="utf-8-sig") as handle:
            payload = json.load(handle)
        return dict(payload) if isinstance(payload, Mapping) else {}
    except (OSError, ValueError, TypeError):
        return {}


@lru_cache(maxsize=8)
def _load_reactome_catalog_cached(
    absolute_path: str,
    modified_ns: int,
    size_bytes: int,
) -> Tuple[Tuple[Tuple[str, str, Tuple[str, ...]], ...], Dict[str, Tuple[int, ...]]]:
    del modified_ns, size_bytes  # Values intentionally participate in the cache key.
    last_decode_error: Optional[UnicodeDecodeError] = None
    for encoding in ("utf-8-sig", "utf-8", "gbk", "latin-1"):
        pathways: List[Tuple[str, str, Tuple[str, ...]]] = []
        reverse_index: Dict[str, List[int]] = {}
        try:
            with open(absolute_path, "r", encoding=encoding) as handle:
                for line_number, line in enumerate(handle, start=1):
                    parts = line.rstrip("\r\n").split("\t")
                    if len(parts) < 3:
                        continue
                    pathway_name = parts[0].strip()
                    stable_id = parts[1].strip().upper()
                    if not pathway_name or not REACTOME_STABLE_ID_RE.fullmatch(stable_id):
                        continue
                    members: List[str] = []
                    member_seen = set()
                    for value in parts[2:]:
                        member = str(value or "").strip()
                        key = member.casefold()
                        if not member or key in member_seen:
                            continue
                        member_seen.add(key)
                        members.append(member)
                    if not members:
                        continue
                    pathway_index = len(pathways)
                    pathways.append((stable_id, pathway_name, tuple(members)))
                    for member in members:
                        reverse_index.setdefault(member.casefold(), []).append(pathway_index)
            if not pathways:
                raise PathwayAnnotationError(
                    "invalid_resource",
                    "The Reactome GMT did not contain any valid pathway rows.",
                    details={"gmt_file": absolute_path},
                )
            frozen_index = {key: tuple(indexes) for key, indexes in reverse_index.items()}
            return tuple(pathways), frozen_index
        except UnicodeDecodeError as exc:
            last_decode_error = exc
            continue
    raise PathwayAnnotationError(
        "invalid_resource_encoding",
        f"Could not decode Reactome GMT: {last_decode_error}",
        details={"gmt_file": absolute_path},
    )


def load_reactome_catalog(
    gmt_file: str,
) -> Tuple[Tuple[Tuple[str, str, Tuple[str, ...]], ...], Dict[str, Tuple[int, ...]]]:
    """Load and cache a Reactome GMT plus a case-insensitive gene reverse index."""

    absolute_path = os.path.abspath(str(gmt_file or ""))
    if not absolute_path or not os.path.isfile(absolute_path):
        raise PathwayAnnotationError(
            "resource_missing",
            "Bundled Reactome GMT is unavailable.",
            details={"gmt_file": absolute_path},
        )
    stat = os.stat(absolute_path)
    try:
        from Connect.agent.cache_policy import cache_reads_allowed
    except ImportError:
        from agent.cache_policy import cache_reads_allowed
    if not cache_reads_allowed('reactome_catalog'):
        return _load_reactome_catalog_cached.__wrapped__(absolute_path, stat.st_mtime_ns, stat.st_size)
    return _load_reactome_catalog_cached(absolute_path, stat.st_mtime_ns, stat.st_size)


def _matches_keywords(stable_id: str, pathway_name: str, keywords: Sequence[str]) -> bool:
    if not keywords:
        return True
    haystack = f"{stable_id} {pathway_name} Reactome".casefold()
    return any(keyword in haystack for keyword in keywords)


def _local_reactome_annotation(
    genes: Sequence[str],
    *,
    gmt_file: str,
    keywords: Sequence[str],
    min_hits: int,
    max_results: Optional[int],
) -> PathwayAnnotationResult:
    pathways, reverse_index = load_reactome_catalog(gmt_file)
    manifest = _read_manifest(gmt_file)
    release = manifest.get("release", "bundled")
    query_by_key = {gene.casefold(): gene for gene in genes}
    matched_by_pathway: Dict[int, List[str]] = {}
    for gene_key, original_gene in query_by_key.items():
        for pathway_index in reverse_index.get(gene_key, ()):
            matched_by_pathway.setdefault(pathway_index, []).append(original_gene)

    rows: List[Dict[str, Any]] = []
    for pathway_index, hit_genes in matched_by_pathway.items():
        stable_id, pathway_name, members = pathways[pathway_index]
        unique_hits = list(dict.fromkeys(hit_genes))
        if len(unique_hits) < min_hits or not _matches_keywords(stable_id, pathway_name, keywords):
            continue
        rows.append({
            "source_database": "Reactome",
            "pathway_id": stable_id,
            "stable_id": stable_id,
            "pathway_name": pathway_name,
            "pathway": f"{stable_id}|{pathway_name}",
            "hit_count": len(unique_hits),
            "pathway_size": len(members),
            "hit_genes": "; ".join(unique_hits),
            "pvalue": None,
            "fdr": None,
            "analysis_token": "",
            "source_release": release,
            "source_mode": "bundled_gmt",
            "reactome_url": f"https://reactome.org/content/detail/{stable_id}",
            "_hit_gene_values": unique_hits,
        })

    rows.sort(key=lambda row: (-int(row["hit_count"]), int(row["pathway_size"]), row["pathway_name"].casefold()))
    total_matches = len(rows)
    if max_results is not None:
        rows = rows[:max_results]
    membership_rows: List[Dict[str, Any]] = []
    pathway_genes_map: Dict[str, Dict[str, Any]] = {}
    for row in rows:
        hit_gene_values = list(row.pop("_hit_gene_values", []))
        pathway_label = row["pathway"]
        pathway_genes_map[pathway_label] = {
            "id": row["pathway_id"],
            "name": row["pathway_name"],
            "genes": hit_gene_values,
            "pathway_size": row["pathway_size"],
            "source_release": row["source_release"],
        }
        for gene in hit_gene_values:
            membership_rows.append({
                "gene_name": gene,
                "pathway_id": row["pathway_id"],
                "pathway_name": row["pathway_name"],
                "pathway": pathway_label,
                "source_database": "Reactome",
            })

    warnings: List[str] = []
    if max_results is not None and total_matches > max_results:
        warnings.append(
            f"Reactome annotation matched {total_matches} pathways; only the first {max_results} are shown and exported."
        )
    return PathwayAnnotationResult(
        pathway_rows=rows,
        membership_rows=membership_rows,
        pathway_genes_map=pathway_genes_map,
        warnings=warnings,
        provenance={
            "source": "bundled_reactome_gmt",
            "source_mode": "bundled_gmt",
            "release": release,
            "release_date": manifest.get("release_date", ""),
            "gmt_file": os.path.abspath(gmt_file),
            "manifest": manifest,
            "genes_requested": len(genes),
            "pathways_matched": total_matches,
            "pathways_returned": len(rows),
            "truncated": max_results is not None and total_matches > max_results,
        },
    )


def _merge_online_statistics(
    local_result: PathwayAnnotationResult,
    online_rows: Sequence[Mapping[str, Any]],
    *,
    keywords: Sequence[str],
    max_results: Optional[int],
) -> None:
    local_by_id = {str(row.get("pathway_id") or "").upper(): row for row in local_result.pathway_rows}
    token = ""
    for online_row in online_rows:
        stable_id = str(online_row.get("stable_id") or "").strip().upper()
        pathway_name = str(online_row.get("pathway_name") or "").strip()
        if not stable_id or not _matches_keywords(stable_id, pathway_name, keywords):
            continue
        token = token or str(online_row.get("analysis_token") or "")
        local_row = local_by_id.get(stable_id)
        if local_row is None:
            local_row = {
                "source_database": "Reactome",
                "pathway_id": stable_id,
                "stable_id": stable_id,
                "pathway_name": pathway_name,
                "pathway": f"{stable_id}|{pathway_name}",
                "hit_count": online_row.get("entities_found"),
                "pathway_size": online_row.get("entities_total"),
                "hit_genes": "",
                "source_release": local_result.provenance.get("release", "current"),
                "source_mode": "official_analysis_service",
            }
            local_result.pathway_rows.append(local_row)
            local_by_id[stable_id] = local_row
        local_row.update({
            "pvalue": online_row.get("pvalue"),
            "fdr": online_row.get("fdr"),
            "analysis_token": online_row.get("analysis_token") or "",
            "source_mode": "bundled_gmt+official_analysis_service",
            "entities_found": online_row.get("entities_found"),
            "entities_total": online_row.get("entities_total"),
            "reactome_url": online_row.get("reactome_url") or local_row.get("reactome_url", ""),
        })

    def online_sort_key(row: Mapping[str, Any]) -> Tuple[Any, ...]:
        fdr = row.get("fdr")
        pvalue = row.get("pvalue")
        try:
            fdr_number = float(fdr)
        except (TypeError, ValueError):
            fdr_number = float("inf")
        try:
            pvalue_number = float(pvalue)
        except (TypeError, ValueError):
            pvalue_number = float("inf")
        try:
            hit_count = int(row.get("hit_count") or row.get("entities_found") or 0)
        except (TypeError, ValueError):
            hit_count = 0
        return (fdr_number, pvalue_number, -hit_count, str(row.get("pathway_name") or "").casefold())

    local_result.pathway_rows.sort(key=online_sort_key)
    if max_results is not None and len(local_result.pathway_rows) > max_results:
        local_result.pathway_rows = local_result.pathway_rows[:max_results]
    local_result.provenance.update({
        "source": "bundled_reactome_gmt+reactome_official_api",
        "source_mode": "bundled_gmt+official_analysis_service",
        "online_status": "ok",
        "analysis_token": token,
        "online_pathways_returned": len(online_rows),
        "pathways_returned": len(local_result.pathway_rows),
    })


def _merge_online_hit_entities(
    result: PathwayAnnotationResult,
    payload: Mapping[str, Any],
) -> int:
    """Attach official submitted-identifier hits to online pathway rows."""
    details = payload.get("value") if isinstance(payload, Mapping) else []
    by_pathway: Dict[str, List[str]] = {}
    for item in details or []:
        if not isinstance(item, Mapping):
            continue
        pathway_id = str(item.get("pathway") or "").strip().upper()
        hits: List[str] = []
        for entity in item.get("entities") or []:
            if isinstance(entity, Mapping):
                identifier = str(entity.get("id") or "").strip()
                if identifier and identifier not in hits:
                    hits.append(identifier)
        if pathway_id:
            by_pathway[pathway_id] = hits

    membership_rows: List[Dict[str, Any]] = []
    pathway_genes_map: Dict[str, Dict[str, Any]] = {}
    for row in result.pathway_rows:
        pathway_id = str(row.get("pathway_id") or row.get("stable_id") or "").strip()
        pathway_name = str(row.get("pathway_name") or "").strip()
        pathway_label = str(row.get("pathway") or f"{pathway_id}|{pathway_name}")
        hits = by_pathway.get(pathway_id.upper(), [])
        row["hit_genes"] = "; ".join(hits)
        pathway_genes_map[pathway_label] = {
            "id": pathway_id,
            "name": pathway_name,
            "genes": hits,
            "pathway_size": row.get("pathway_size") or row.get("entities_total"),
            "source_release": row.get("source_release") or result.provenance.get("release", "current"),
        }
        for gene in hits:
            membership_rows.append({
                "gene_name": gene,
                "pathway_id": pathway_id,
                "pathway_name": pathway_name,
                "pathway": pathway_label,
                "source_database": "Reactome",
            })
    result.membership_rows = membership_rows
    result.pathway_genes_map = pathway_genes_map
    return len(membership_rows)


def query_reactome_annotations(
    genes: Iterable[Any],
    *,
    gmt_file: str,
    species: str = "Human",
    keywords: Optional[Sequence[Any]] = None,
    min_hits: int = 1,
    max_results: Optional[int] = None,
    mode: str = "bundled",
    client: Optional[ReactomeClient] = None,
    page_size: int = 500,
    project_to_human: bool = False,
    include_disease: bool = True,
    fallback_local: bool = True,
) -> PathwayAnnotationResult:
    """Query reproducible Reactome annotations and optional official statistics.

    ``mode='bundled'`` performs only local membership lookup.  ``mode='online'``
    keeps that membership result and augments it with Analysis Service values.
    Human projection must be explicitly requested for non-human identifiers.
    ``max_results=None`` retains every matching pathway and requests the full
    official response without pagination.
    """

    clean_genes = _clean_gene_values(genes)
    if not clean_genes:
        raise PathwayAnnotationError("invalid_input", "Reactome annotation requires at least one gene identifier.")
    normalized_mode = str(mode or "bundled").strip().casefold()
    if normalized_mode not in {"bundled", "online"}:
        raise PathwayAnnotationError(
            "invalid_mode",
            "Reactome annotation mode must be 'bundled' or 'online'.",
            details={"mode": mode},
        )
    min_hits = max(1, int(min_hits))
    max_results = max(1, int(max_results)) if max_results is not None else None
    clean_keywords = _clean_keywords(keywords)
    species_key = str(species or "Human").strip().casefold()
    local_supported = species_key in SUPPORTED_LOCAL_SPECIES

    if not local_supported and normalized_mode == "bundled":
        raise PathwayAnnotationError(
            "unsupported_species",
            "The bundled Reactome GMT contains Homo sapiens pathways only. Select official online native-species analysis or explicit Human projection for non-human identifiers.",
            details={"species": species},
        )

    local_available = False
    if local_supported:
        try:
            result = _local_reactome_annotation(
                clean_genes,
                gmt_file=gmt_file,
                keywords=clean_keywords,
                min_hits=min_hits,
                max_results=max_results,
            )
            local_available = True
        except PathwayAnnotationError as exc:
            if normalized_mode == "bundled":
                raise
            result = PathwayAnnotationResult(
                warnings=[f"Bundled Reactome annotation was unavailable: {exc}"],
                provenance={
                    "source": "reactome_official_api",
                    "source_mode": "official_analysis_service",
                    "release": "current",
                    "genes_requested": len(clean_genes),
                    "pathways_matched": 0,
                    "pathways_returned": 0,
                    "local_status": "error",
                    "local_error": str(exc),
                },
            )
    else:
        result = PathwayAnnotationResult(
            provenance={
                "source": "reactome_official_api",
                "source_mode": "official_analysis_service",
                "release": "current",
                "genes_requested": len(clean_genes),
                "pathways_matched": 0,
                "pathways_returned": 0,
                "requested_species": str(species),
                "mapping_mode": (
                    "project_to_human" if project_to_human else "native_species"
                ),
            }
        )

    if normalized_mode == "bundled":
        return result

    api_client = client or ReactomeClient(timeout=30.0, retries=2)
    try:
        raw = api_client.analyze_identifiers(
            clean_genes,
            project_to_human=bool(project_to_human),
            include_disease=bool(include_disease),
            include_interactors=False,
            page_size=None if max_results is None else min(500, max(1, int(page_size))),
            page=1,
            pvalue=1.0,
        )
        online_rows = analysis_pathway_rows(raw)
        online_pathways_before_species_filter = len(online_rows)
        if not project_to_human:
            from .species_support import filter_reactome_rows_for_species
            online_rows = filter_reactome_rows_for_species(online_rows, species)
        result.raw_online = raw
        _merge_online_statistics(result, online_rows, keywords=clean_keywords, max_results=max_results)
        mapping_mode = "project_to_human" if project_to_human else "native_species"
        result.provenance.update({
            "requested_species": str(species),
            "mapping_mode": mapping_mode,
            "project_to_human": bool(project_to_human),
            "online_pathways_before_species_filter": online_pathways_before_species_filter,
            "online_pathways_after_species_filter": len(online_rows),
        })
        if not local_available:
            result.provenance.update({
                "source": "reactome_official_api",
                "source_mode": "official_analysis_service",
            })
        for row in result.pathway_rows:
            row["requested_species"] = str(species)
            row["mapping_mode"] = mapping_mode
            if not local_available:
                row["source_mode"] = "official_analysis_service"
        detail_method = getattr(api_client, "found_entities_for_pathways", None)
        token = str(result.provenance.get("analysis_token") or "")
        pathway_ids = [row.get("pathway_id") for row in result.pathway_rows]
        if callable(detail_method) and token and pathway_ids:
            try:
                hit_payload = detail_method(token, pathway_ids, resource="TOTAL")
                membership_count = _merge_online_hit_entities(result, hit_payload)
                result.provenance.update({
                    "hit_entity_detail_status": "ok",
                    "membership_rows_returned": membership_count,
                })
            except (ReactomeAPIError, ValueError) as exc:
                result.warnings.append(
                    f"Reactome pathway statistics were returned, but hit-entity details were unavailable: {exc}"
                )
                result.provenance.update({
                    "hit_entity_detail_status": "error",
                    "hit_entity_detail_error": str(exc),
                })
        return result
    except ReactomeAPIError as exc:
        if not fallback_local or not local_available:
            raise PathwayAnnotationError(
                "reactome_api_unavailable",
                str(exc),
                details={"species": species},
            ) from exc
        result.warnings.append(
            "Reactome official Analysis Service was unavailable; bundled human pathway membership was returned without p-value or FDR."
        )
        result.provenance.update({
            "source": "bundled_reactome_gmt",
            "source_mode": "bundled_gmt_fallback",
            "online_status": "error",
            "online_error": str(exc),
        })
        for row in result.pathway_rows:
            row["source_mode"] = "bundled_gmt_fallback"
        return result


def query_reactome_annotations_batched(
    genes: Iterable[Any],
    *,
    gmt_file: str,
    species: str = "Human",
    keywords: Optional[Sequence[Any]] = None,
    batch_size: int = 5000,
    max_results: Optional[int] = None,
    client: Optional[ReactomeClient] = None,
    page_size: int = 500,
    project_to_human: bool = False,
    include_disease: bool = True,
) -> PathwayAnnotationResult:
    """Merge official Reactome results across identifier batches as annotation only.

    Reactome enrichment statistics are valid only for the identifier set sent in
    one request.  When more than one batch is required, per-batch p-values, FDRs,
    and analysis tokens are intentionally removed from the merged result.
    """

    clean_genes = _clean_gene_values(genes)
    if not clean_genes:
        raise PathwayAnnotationError(
            "invalid_input",
            "Reactome batch annotation requires at least one gene identifier.",
        )
    batch_size = min(5000, max(1, int(batch_size)))
    max_results = max(1, int(max_results)) if max_results is not None else None
    api_client = client or ReactomeClient(timeout=30.0, retries=2)
    batches = [clean_genes[index:index + batch_size] for index in range(0, len(clean_genes), batch_size)]

    merged_by_id: Dict[str, Dict[str, Any]] = {}
    merged_memberships: Dict[Tuple[str, str], Dict[str, Any]] = {}
    warnings: List[str] = []
    failed_batches: List[Dict[str, Any]] = []
    successful_batches = 0
    for batch_number, batch in enumerate(batches, start=1):
        try:
            result = query_reactome_annotations(
                batch,
                gmt_file=gmt_file,
                species=species,
                keywords=keywords,
                min_hits=1,
                max_results=max_results,
                mode="online",
                client=api_client,
                page_size=page_size,
                project_to_human=project_to_human,
                include_disease=include_disease,
                fallback_local=False,
            )
            successful_batches += 1
        except (PathwayAnnotationError, ReactomeAPIError, ValueError) as exc:
            failed_batches.append({
                "batch": batch_number,
                "identifier_count": len(batch),
                "error": str(exc),
            })
            warnings.append(f"Reactome batch {batch_number}/{len(batches)} failed: {exc}")
            continue

        warnings.extend(result.warnings)
        for row in result.pathway_rows:
            pathway_id = str(row.get("pathway_id") or row.get("stable_id") or "").strip().upper()
            if not pathway_id:
                continue
            target = merged_by_id.get(pathway_id)
            if target is None:
                target = dict(row)
                target.update({
                    "pathway_id": pathway_id,
                    "stable_id": pathway_id,
                    "pvalue": None,
                    "fdr": None,
                    "analysis_token": "",
                    "source_mode": "official_analysis_service_batched_annotation",
                    "batch_count_with_pathway": 0,
                    "entities_found": 0,
                    "hit_count": 0,
                    "hit_genes": "",
                })
                merged_by_id[pathway_id] = target
            target["batch_count_with_pathway"] += 1
            try:
                found = int(row.get("entities_found") or row.get("hit_count") or 0)
            except (TypeError, ValueError):
                found = 0
            target["entities_found"] += found
            target["hit_count"] += found
            for size_key in ("entities_total", "pathway_size"):
                try:
                    size = int(row.get(size_key) or 0)
                except (TypeError, ValueError):
                    size = 0
                if size:
                    target[size_key] = max(int(target.get(size_key) or 0), size)

        for membership in result.membership_rows:
            pathway_id = str(membership.get("pathway_id") or "").strip().upper()
            gene = str(membership.get("gene_name") or "").strip()
            if pathway_id and gene:
                merged_memberships[(pathway_id, gene.casefold())] = dict(membership)

    if not successful_batches:
        raise PathwayAnnotationError(
            "reactome_batches_failed",
            "All Reactome annotation batches failed.",
            details={"failed_batches": failed_batches, "batch_count": len(batches)},
        )

    membership_rows = list(merged_memberships.values())
    hits_by_pathway: Dict[str, List[str]] = {}
    for membership in membership_rows:
        pathway_id = str(membership.get("pathway_id") or "").strip().upper()
        gene = str(membership.get("gene_name") or "").strip()
        if pathway_id and gene:
            hits_by_pathway.setdefault(pathway_id, []).append(gene)
    for pathway_id, genes_for_pathway in hits_by_pathway.items():
        row = merged_by_id.get(pathway_id)
        if row is not None:
            unique_hits = list(dict.fromkeys(genes_for_pathway))
            row["hit_genes"] = "; ".join(unique_hits)
            row["hit_count"] = len(unique_hits)
            row["entities_found"] = len(unique_hits)

    pathway_rows = list(merged_by_id.values())
    pathway_rows.sort(
        key=lambda row: (
            -int(row.get("hit_count") or row.get("entities_found") or 0),
            str(row.get("pathway_name") or "").casefold(),
        )
    )
    total_pathways = len(pathway_rows)
    if max_results is not None:
        pathway_rows = pathway_rows[:max_results]
    retained_ids = {str(row.get("pathway_id") or "").upper() for row in pathway_rows}
    membership_rows = [
        row for row in membership_rows
        if str(row.get("pathway_id") or "").upper() in retained_ids
    ]
    pathway_genes_map: Dict[str, Dict[str, Any]] = {}
    for row in pathway_rows:
        pathway_id = str(row.get("pathway_id") or "")
        pathway_name = str(row.get("pathway_name") or "")
        label = str(row.get("pathway") or f"{pathway_id}|{pathway_name}")
        genes_for_pathway = hits_by_pathway.get(pathway_id.upper(), [])
        pathway_genes_map[label] = {
            "id": pathway_id,
            "name": pathway_name,
            "genes": list(dict.fromkeys(gene for gene in genes_for_pathway if gene)),
            "pathway_size": row.get("pathway_size") or row.get("entities_total"),
            "source_release": "current",
        }

    warnings.insert(
        0,
        f"Reactome batch annotation merged pathway membership for {len(clean_genes)} identifiers "
        f"across {len(batches)} request(s). "
        "Global enrichment p-values and FDRs are intentionally unavailable.",
    )
    if max_results is not None and total_pathways > max_results:
        warnings.append(
            f"Reactome batch annotation matched {total_pathways} pathways; only the first {max_results} are shown and exported."
        )
    return PathwayAnnotationResult(
        pathway_rows=pathway_rows,
        membership_rows=membership_rows,
        pathway_genes_map=pathway_genes_map,
        warnings=warnings,
        provenance={
            "source": "reactome_official_api",
            "source_mode": "official_analysis_service_batched_annotation",
            "release": "current",
            "requested_species": str(species),
            "mapping_mode": "project_to_human" if project_to_human else "native_species",
            "project_to_human": bool(project_to_human),
            "genes_requested": len(clean_genes),
            "batch_size": batch_size,
            "batch_count": len(batches),
            "successful_batches": successful_batches,
            "failed_batch_count": len(failed_batches),
            "failed_batches": failed_batches,
            "pathways_matched": total_pathways,
            "pathways_returned": len(pathway_rows),
            "global_enrichment_statistics": False,
            "statistics_note": "P-values and FDRs are omitted because batches use different submitted identifier sets.",
        },
    )


__all__ = [
    "PathwayAnnotationError",
    "PathwayAnnotationResult",
    "load_reactome_catalog",
    "query_reactome_annotations",
    "query_reactome_annotations_batched",
]
