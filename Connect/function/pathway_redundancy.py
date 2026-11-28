"""Optional, auditable redundancy reduction for enrichment results.

The module is independent from Qt and from the enrichment statistics engines.
It never recomputes or mutates P values, FDR values, enrichment scores, or fold
enrichment. Callers opt in with an explicit method; none is the stable default.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import pandas as pd


REDUNDANCY_METHODS = ("none", "auto", "wang", "gene_overlap")
GENE_BASIS_VALUES = (
    "auto",
    "leading_edge",
    "hit_genes",
    "matched_genes",
    "all_pathway_members",
)
DEFAULT_WANG_CUTOFF = 0.7
DEFAULT_JACCARD_CUTOFF = 0.25
DEFAULT_OVERLAP_CUTOFF = 0.50
DEFAULT_MIN_SHARED_GENES = 3
REDUNDANCY_SCHEMA_VERSION = 1

_GO_ID_RE = re.compile(r"GO:\d{7}", flags=re.IGNORECASE)
_MEMBER_SPLIT_RE = re.compile(r"[;,/|\s]+")


def normalize_redundancy_method(value: Any) -> str:
    """Return a canonical method name; an empty/default value means none."""

    method = str(value or "none").strip().lower().replace("-", "_")
    aliases = {
        "off": "none",
        "false": "none",
        "disabled": "none",
        "simplify": "auto",
        "overlap": "gene_overlap",
        "kegg_overlap": "gene_overlap",
        "wang_similarity": "wang",
    }
    method = aliases.get(method, method)
    if method not in REDUNDANCY_METHODS:
        raise ValueError(
            f"Unsupported pathway redundancy method {value!r}; "
            f"expected one of {', '.join(REDUNDANCY_METHODS)}."
        )
    return method


def parse_gene_members(value: Any) -> set[str]:
    """Normalize a result-cell gene list into a deterministic symbol set."""

    if value is None:
        return set()
    if isinstance(value, float) and math.isnan(value):
        return set()
    if isinstance(value, (list, tuple, set, frozenset, pd.Series)):
        raw_values: Iterable[Any] = value
    else:
        text = str(value).strip()
        if not text:
            return set()
        raw_values = _MEMBER_SPLIT_RE.split(text)

    members: set[str] = set()
    for raw in raw_values:
        gene = str(raw or "").strip()
        if not gene or gene.lower() in {"nan", "none", "na"}:
            continue
        gene = gene.split(".", 1)[0] if re.match(r"^ENS[A-Z]*G\d+\.\d+$", gene, re.I) else gene
        members.add(gene.upper())
    return members


def extract_go_id(value: Any) -> str:
    match = _GO_ID_RE.search(str(value or ""))
    return match.group(0).upper() if match else ""


def _first_column(frame: pd.DataFrame, names: Sequence[str]) -> str:
    lowered = {str(column).lower(): str(column) for column in frame.columns}
    for name in names:
        if name in frame.columns:
            return name
        matched = lowered.get(name.lower())
        if matched:
            return matched
    return ""


def _numeric_value(row: pd.Series, columns: Sequence[str], default: float) -> float:
    for column in columns:
        if column in row.index:
            value = pd.to_numeric(pd.Series([row[column]]), errors="coerce").iloc[0]
            if pd.notna(value):
                return float(value)
    return float(default)


def _row_analysis_method(row: pd.Series, fallback: str) -> str:
    value = str(row.get("analysis_method", "") or fallback or "").strip().lower()
    if value in {"ssgsea", "gsva"}:
        return "gsva"
    return value or "gsea"


def _row_direction(row: pd.Series, analysis_method: str, group_by_direction: bool) -> str:
    if not group_by_direction:
        return "all"
    explicit = str(row.get("direction", row.get("Direction", "")) or "").strip().lower()
    if explicit:
        return explicit
    if analysis_method == "ora":
        return "all"
    score = _numeric_value(
        row,
        ("NES", "nes", "gsva_score", "GSVA_score", "score"),
        0.0,
    )
    if score > 0:
        return "positive"
    if score < 0:
        return "negative"
    return "neutral"


def _row_collection(row: pd.Series, fallback: str) -> str:
    value = str(
        row.get("collection", row.get("Collection", row.get("ONTOLOGY", "")))
        or fallback
        or "custom"
    ).strip()
    return value or "custom"


def _row_term(row: pd.Series) -> str:
    for column in ("Term", "pathway_name", "Description", "name", "pathway_id", "ID", "go_id"):
        if column in row.index:
            value = str(row[column] or "").strip()
            if value and value.lower() != "nan":
                return value
    return ""


def _row_identifier(row: pd.Series, input_order: int) -> str:
    for column in ("pathway_id", "ID", "go_id", "Term", "pathway_name", "Description"):
        if column in row.index:
            value = str(row[column] or "").strip()
            if value and value.lower() != "nan":
                return value
    return f"row_{input_order + 1}"


def _infer_group_method(rows: pd.DataFrame, requested: str) -> str:
    if requested != "auto":
        return requested
    collections = " ".join(rows["_redundancy_collection"].astype(str)).lower()
    go_count = sum(bool(extract_go_id(value)) for value in rows["_redundancy_term"])
    if "go_" in collections or "gene ontology" in collections or go_count == len(rows):
        return "wang"
    return "gene_overlap"


def _resolve_gene_basis(frame: pd.DataFrame, requested: str, analysis_method: str) -> tuple[str, str]:
    requested = str(requested or "auto").strip().lower()
    if requested not in GENE_BASIS_VALUES:
        raise ValueError(
            f"Unsupported redundancy gene basis {requested!r}; "
            f"expected one of {', '.join(GENE_BASIS_VALUES)}."
        )
    preferred = requested
    if requested == "auto":
        preferred = {
            "gsea": "leading_edge",
            "ora": "hit_genes",
            "gsva": "all_pathway_members",
        }.get(analysis_method, "matched_genes")
    candidates = {
        "leading_edge": ("leading_edge_genes", "Leading_Edge_Genes", "Lead_genes", "Genes", "details"),
        "hit_genes": ("hit_genes", "Hit_Genes", "Genes", "details"),
        "matched_genes": ("matched_genes", "Matched_Genes", "Genes", "details"),
        "all_pathway_members": (
            "all_pathway_members",
            "All_Pathway_Members",
            "matched_genes",
            "Matched_Genes",
            "Genes",
            "details",
        ),
    }
    column = _first_column(frame, candidates[preferred])
    return preferred, column


def _validate_cutoff(value: Any, name: str) -> float:
    cutoff = float(value)
    if not 0.0 <= cutoff <= 1.0:
        raise ValueError(f"{name} must be between 0 and 1.")
    return cutoff


def _default_go_obo_path() -> Path:
    from .resource_paths import resource_path
    bundled = resource_path("resources/go/go-basic.obo")
    if bundled.exists() and bundled.stat().st_size > 1024:
        return bundled
    for app_dir in ("AMORA", "Gene2DiseaseTools"):
        cached = Path(tempfile.gettempdir()) / app_dir / "go_resources" / "go-basic.obo"
        if cached.exists() and cached.stat().st_size > 1024:
            return cached
    try:
        from Connect.agent.go_overrepresentation import _download_resource
    except ImportError:
        from agent.go_overrepresentation import _download_resource
    return Path(_download_resource("go-basic.obo"))


def load_go_ontology(path: str | os.PathLike[str] | None = None) -> dict[str, Any]:
    """Parse the GO graph needed by Wang similarity."""

    resource = Path(path) if path else _default_go_obo_path()
    if not resource.exists():
        raise FileNotFoundError(f"GO ontology file does not exist: {resource}")

    names: dict[str, str] = {}
    namespaces: dict[str, str] = {}
    parents: dict[str, list[tuple[str, float]]] = defaultdict(list)
    aliases: dict[str, str] = {}
    replaced_by: dict[str, str] = {}
    obsolete: set[str] = set()
    block: dict[str, Any] = {}

    def finish() -> None:
        term_id = str(block.get("id", "")).strip()
        if not term_id.startswith("GO:"):
            return
        for alias in block.get("alt_id", []):
            aliases[str(alias).strip()] = term_id
        if block.get("is_obsolete") == "true":
            obsolete.add(term_id)
            replacement = str(block.get("replaced_by", "")).strip()
            if replacement:
                replaced_by[term_id] = replacement
            return
        names[term_id] = str(block.get("name", term_id))
        namespaces[term_id] = str(block.get("namespace", ""))
        for parent in block.get("is_a", []):
            parents[term_id].append((str(parent), 0.8))
        for parent in block.get("part_of", []):
            parents[term_id].append((str(parent), 0.6))

    with resource.open("r", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line == "[Term]":
                finish()
                block = {"alt_id": [], "is_a": [], "part_of": []}
            elif not line:
                finish()
                block = {}
            elif block and ": " in line:
                key, value = line.split(": ", 1)
                if key in {"id", "name", "namespace", "is_obsolete", "replaced_by"}:
                    block[key] = value.split(" ! ", 1)[0]
                elif key == "alt_id":
                    block["alt_id"].append(value)
                elif key == "is_a":
                    block["is_a"].append(value.split(" ! ", 1)[0])
                elif key == "relationship" and value.startswith("part_of "):
                    block["part_of"].append(value.split()[1])
    finish()

    digest = hashlib.sha256()
    with resource.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return {
        "path": str(resource),
        "sha256": digest.hexdigest(),
        "size_bytes": int(resource.stat().st_size),
        "names": names,
        "namespaces": namespaces,
        "parents": dict(parents),
        "aliases": aliases,
        "replaced_by": replaced_by,
        "obsolete": obsolete,
    }


def normalize_go_id(value: Any, ontology: Mapping[str, Any]) -> tuple[str, str]:
    """Return canonical GO ID and an auditable status."""

    go_id = extract_go_id(value)
    if not go_id:
        return "", "not_scored_invalid_go_id"
    go_id = str(ontology.get("aliases", {}).get(go_id, go_id))
    if go_id in ontology.get("replaced_by", {}):
        return str(ontology["replaced_by"][go_id]), "mapped_obsolete_replaced_by"
    if go_id in ontology.get("obsolete", set()):
        return go_id, "not_scored_obsolete"
    if go_id not in ontology.get("names", {}) and go_id not in ontology.get("parents", {}):
        return go_id, "not_scored_unknown_go_id"
    return go_id, "scored"


def wang_semantic_values(
    term: str,
    parents: Mapping[str, Sequence[tuple[str, float]]],
) -> dict[str, float]:
    values: dict[str, float] = {term: 1.0}
    queue = [term]
    while queue:
        child = queue.pop()
        child_value = values[child]
        for parent, weight in parents.get(child, ()):
            candidate = child_value * float(weight)
            if candidate > values.get(parent, 0.0):
                values[parent] = candidate
                queue.append(parent)
    return values


def wang_similarity(
    left: str,
    right: str,
    parents: Mapping[str, Sequence[tuple[str, float]]],
    memo: dict[str, dict[str, float]] | None = None,
) -> float:
    memo = memo if memo is not None else {}
    if left not in memo:
        memo[left] = wang_semantic_values(left, parents)
    if right not in memo:
        memo[right] = wang_semantic_values(right, parents)
    left_values = memo[left]
    right_values = memo[right]
    common = set(left_values).intersection(right_values)
    denominator = sum(left_values.values()) + sum(right_values.values())
    if denominator <= 0:
        return 0.0
    return float(
        sum(left_values[node] + right_values[node] for node in common) / denominator
    )


def _representative_rank(row: pd.Series, analysis_method: str) -> tuple[Any, ...]:
    fdr = _numeric_value(row, ("fdr", "FDR", "FDR q-val", "p.adjust", "padj"), math.inf)
    pvalue = _numeric_value(row, ("pval", "pvalue", "p-value", "P-value"), math.inf)
    if analysis_method == "ora":
        effect = _numeric_value(row, ("FoldEnrichment", "Fold Enrichment", "fold_enrichment"), 0.0)
    else:
        effect = abs(_numeric_value(row, ("NES", "nes", "gsva_score", "score"), 0.0))
    evidence_count = int(row.get("_redundancy_gene_count", 0) or 0)
    return (
        fdr,
        pvalue,
        -effect,
        -evidence_count,
        str(row["_redundancy_id"]),
        str(row["_redundancy_term"]),
        int(row["_redundancy_input_order"]),
    )


def _edge_key(left: int, right: int) -> tuple[int, int]:
    return (left, right) if left < right else (right, left)


def _build_wang_edges(
    rows: pd.DataFrame,
    ontology: Mapping[str, Any],
    cutoff: float,
) -> tuple[list[dict[str, Any]], dict[int, str]]:
    parents = ontology.get("parents", {})
    normalized: dict[int, str] = {}
    statuses: dict[int, str] = {}
    memo: dict[str, dict[str, float]] = {}
    for index, row in rows.iterrows():
        go_id, status = normalize_go_id(row["_redundancy_id"] or row["_redundancy_term"], ontology)
        normalized[index] = go_id
        statuses[index] = status

    edges: list[dict[str, Any]] = []
    valid = [index for index in rows.index if statuses[index] in {"scored", "mapped_obsolete_replaced_by"}]
    for position, left in enumerate(valid):
        for right in valid[position + 1 :]:
            similarity = wang_similarity(normalized[left], normalized[right], parents, memo)
            if similarity > cutoff:
                edges.append({
                    "_left_index": int(left),
                    "_right_index": int(right),
                    "similarity_method": "wang",
                    "similarity": similarity,
                    "wang_similarity": similarity,
                    "jaccard": math.nan,
                    "overlap_coefficient": math.nan,
                    "shared_gene_count": math.nan,
                    "shared_genes": "",
                    "passes_threshold": True,
                })
    return edges, statuses


def _build_overlap_edges(
    rows: pd.DataFrame,
    gene_column: str,
    jaccard_cutoff: float,
    overlap_cutoff: float,
    min_shared_genes: int,
) -> tuple[list[dict[str, Any]], dict[int, str]]:
    members = {
        int(index): parse_gene_members(row.get(gene_column, ""))
        for index, row in rows.iterrows()
    }
    statuses = {
        index: ("scored" if genes else "not_scored_missing_members")
        for index, genes in members.items()
    }
    inverted: dict[str, list[int]] = defaultdict(list)
    for index, genes in members.items():
        for gene in genes:
            inverted[gene].append(index)

    shared_counts: dict[tuple[int, int], int] = defaultdict(int)
    shared_genes: dict[tuple[int, int], list[str]] = defaultdict(list)
    for gene, indices in inverted.items():
        sorted_indices = sorted(set(indices))
        for position, left in enumerate(sorted_indices):
            for right in sorted_indices[position + 1 :]:
                key = _edge_key(left, right)
                shared_counts[key] += 1
                shared_genes[key].append(gene)

    edges: list[dict[str, Any]] = []
    for (left, right), shared in sorted(shared_counts.items()):
        if shared < min_shared_genes:
            continue
        left_genes = members[left]
        right_genes = members[right]
        union_size = len(left_genes | right_genes)
        minimum_size = min(len(left_genes), len(right_genes))
        jaccard = shared / union_size if union_size else 0.0
        overlap = shared / minimum_size if minimum_size else 0.0
        if jaccard >= jaccard_cutoff or overlap >= overlap_cutoff:
            edges.append({
                "_left_index": left,
                "_right_index": right,
                "similarity_method": "gene_overlap",
                "similarity": max(jaccard, overlap),
                "wang_similarity": math.nan,
                "jaccard": jaccard,
                "overlap_coefficient": overlap,
                "shared_gene_count": int(shared),
                "shared_genes": ";".join(sorted(shared_genes[(left, right)])),
                "passes_threshold": True,
            })
    return edges, statuses


def _assign_clusters(
    rows: pd.DataFrame,
    edges: list[dict[str, Any]],
    statuses: Mapping[int, str],
    analysis_method: str,
    cluster_prefix: str,
) -> tuple[set[int], list[dict[str, Any]]]:
    adjacency: dict[int, dict[int, float]] = defaultdict(dict)
    for edge in edges:
        left = int(edge["_left_index"])
        right = int(edge["_right_index"])
        similarity = float(edge["similarity"])
        adjacency[left][right] = similarity
        adjacency[right][left] = similarity

    ordered = sorted(rows.index, key=lambda index: _representative_rank(rows.loc[index], analysis_method))
    unassigned = set(int(index) for index in rows.index)
    representatives: set[int] = set()
    clusters: list[dict[str, Any]] = []
    cluster_number = 0
    for representative in ordered:
        representative = int(representative)
        if representative not in unassigned:
            continue
        representatives.add(representative)
        cluster_number += 1
        direct_members = [
            int(member)
            for member in ordered
            if int(member) in unassigned
            and int(member) != representative
            and int(member) in adjacency.get(representative, {})
        ]
        members = [representative, *direct_members]
        for member in members:
            unassigned.discard(member)
            row = rows.loc[member]
            rep_row = rows.loc[representative]
            clusters.append({
                "cluster_id": f"{cluster_prefix}_{cluster_number:04d}",
                "representative_pathway_id": rep_row["_redundancy_id"],
                "representative_pathway_name": rep_row["_redundancy_term"],
                "member_pathway_id": row["_redundancy_id"],
                "member_pathway_name": row["_redundancy_term"],
                "is_representative": member == representative,
                "similarity_to_representative": (
                    1.0 if member == representative else adjacency[representative].get(member, math.nan)
                ),
                "removed_from_simplified": member != representative,
                "score_status": statuses.get(member, "scored"),
                "selection_reason": "lowest_fdr_then_pvalue_then_effect_then_evidence",
            })
    return representatives, clusters


def simplify_enrichment_results(
    frame: pd.DataFrame,
    *,
    redundancy_method: str = "none",
    analysis_method: str = "",
    collection: str = "",
    gene_basis: str = "auto",
    similarity_cutoff: float = DEFAULT_WANG_CUTOFF,
    jaccard_cutoff: float = DEFAULT_JACCARD_CUTOFF,
    overlap_cutoff: float = DEFAULT_OVERLAP_CUTOFF,
    min_shared_genes: int = DEFAULT_MIN_SHARED_GENES,
    group_by_direction: bool = True,
    go_ontology: Mapping[str, Any] | None = None,
    go_obo_path: str | os.PathLike[str] | None = None,
) -> dict[str, Any]:
    """Return simplified enrichment rows plus edge and cluster audit tables."""

    requested_method = normalize_redundancy_method(redundancy_method)
    source = frame.copy()
    if requested_method == "none" or source.empty:
        return {
            "simplified": source,
            "edges": pd.DataFrame(),
            "clusters": pd.DataFrame(),
            "parameters": {
                "schema_version": REDUNDANCY_SCHEMA_VERSION,
                "enabled": False,
                "redundancy_method": "none",
                "before_count": int(len(source)),
                "after_count": int(len(source)),
            },
            "warnings": [],
        }

    similarity_cutoff = _validate_cutoff(similarity_cutoff, "similarity_cutoff")
    jaccard_cutoff = _validate_cutoff(jaccard_cutoff, "jaccard_cutoff")
    overlap_cutoff = _validate_cutoff(overlap_cutoff, "overlap_cutoff")
    min_shared_genes = int(min_shared_genes)
    if min_shared_genes < 1:
        raise ValueError("min_shared_genes must be at least 1.")

    working = source.reset_index(drop=True).copy()
    working["_redundancy_input_order"] = range(len(working))
    working["_redundancy_term"] = [_row_term(row) for _, row in working.iterrows()]
    working["_redundancy_id"] = [
        _row_identifier(row, index) for index, (_, row) in enumerate(working.iterrows())
    ]
    working["_redundancy_analysis_method"] = [
        _row_analysis_method(row, analysis_method) for _, row in working.iterrows()
    ]
    working["_redundancy_collection"] = [
        _row_collection(row, collection) for _, row in working.iterrows()
    ]
    working["_redundancy_direction"] = [
        _row_direction(row, working.loc[index, "_redundancy_analysis_method"], group_by_direction)
        for index, (_, row) in enumerate(working.iterrows())
    ]

    all_edges: list[dict[str, Any]] = []
    all_clusters: list[dict[str, Any]] = []
    representatives: set[int] = set()
    warnings: list[str] = []
    methods_used: set[str] = set()
    ontology = dict(go_ontology) if go_ontology is not None else None
    group_columns = [
        "_redundancy_analysis_method",
        "_redundancy_collection",
        "_redundancy_direction",
    ]

    for group_number, (_, group_rows) in enumerate(
        working.groupby(group_columns, sort=False, dropna=False),
        start=1,
    ):
        group_method = _infer_group_method(group_rows, requested_method)
        methods_used.add(group_method)
        method_name = str(group_rows["_redundancy_analysis_method"].iloc[0])
        group_rows = group_rows.copy()
        gene_basis_used = ""
        if group_method == "wang":
            if ontology is None:
                ontology = load_go_ontology(go_obo_path)
            edges, statuses = _build_wang_edges(group_rows, ontology, similarity_cutoff)
        else:
            gene_basis_used, gene_column = _resolve_gene_basis(group_rows, gene_basis, method_name)
            if not gene_column:
                edges = []
                statuses = {
                    int(index): "not_scored_missing_members" for index in group_rows.index
                }
                warnings.append(
                    f"No gene-member column was available for {method_name}/"
                    f"{group_rows['_redundancy_collection'].iloc[0]}; pathways were retained."
                )
            else:
                group_rows["_redundancy_gene_count"] = group_rows[gene_column].map(
                    lambda value: len(parse_gene_members(value))
                )
                working.loc[group_rows.index, "_redundancy_gene_count"] = group_rows[
                    "_redundancy_gene_count"
                ]
                edges, statuses = _build_overlap_edges(
                    group_rows,
                    gene_column,
                    jaccard_cutoff,
                    overlap_cutoff,
                    min_shared_genes,
                )
        if "_redundancy_gene_count" not in group_rows:
            group_rows["_redundancy_gene_count"] = 0

        group_representatives, clusters = _assign_clusters(
            group_rows,
            edges,
            statuses,
            method_name,
            f"PR{group_number:03d}",
        )
        representatives.update(group_representatives)
        all_clusters.extend(clusters)

        row_lookup = {int(index): row for index, row in group_rows.iterrows()}
        for raw_edge in edges:
            edge = dict(raw_edge)
            left = int(edge.pop("_left_index"))
            right = int(edge.pop("_right_index"))
            left_row = row_lookup[left]
            right_row = row_lookup[right]
            all_edges.append({
                "analysis_method": method_name,
                "collection": left_row["_redundancy_collection"],
                "direction": left_row["_redundancy_direction"],
                "source_pathway_id": left_row["_redundancy_id"],
                "source_pathway_name": left_row["_redundancy_term"],
                "target_pathway_id": right_row["_redundancy_id"],
                "target_pathway_name": right_row["_redundancy_term"],
                "gene_basis": gene_basis_used,
                **edge,
            })

    simplified = working.loc[sorted(representatives)].copy()
    cluster_frame = pd.DataFrame(all_clusters)
    edge_frame = pd.DataFrame(all_edges)
    cluster_by_representative = {
        str(row["member_pathway_id"]): row
        for row in all_clusters
        if row.get("is_representative")
    }
    simplified["redundancy_cluster_id"] = simplified["_redundancy_id"].map(
        lambda value: cluster_by_representative.get(str(value), {}).get("cluster_id", "")
    )
    simplified["is_representative"] = True
    simplified["redundancy_method"] = simplified.apply(
        lambda row: _infer_group_method(pd.DataFrame([row]), requested_method),
        axis=1,
    )
    simplified["representative_selection_reason"] = (
        "lowest_fdr_then_pvalue_then_effect_then_evidence"
    )
    cluster_sizes = cluster_frame.groupby("cluster_id").size().to_dict() if not cluster_frame.empty else {}
    simplified["cluster_size"] = simplified["redundancy_cluster_id"].map(cluster_sizes).fillna(1).astype(int)

    helper_columns = [column for column in simplified.columns if column.startswith("_redundancy_")]
    simplified = simplified.drop(columns=helper_columns, errors="ignore").reset_index(drop=True)
    resource_record: dict[str, Any] = {}
    if ontology:
        resource_record = {
            "path": ontology.get("path", ""),
            "sha256": ontology.get("sha256", ""),
            "size_bytes": ontology.get("size_bytes", 0),
        }
    parameters = {
        "schema_version": REDUNDANCY_SCHEMA_VERSION,
        "enabled": True,
        "requested_method": requested_method,
        "methods_used": sorted(methods_used),
        "similarity_cutoff": similarity_cutoff,
        "jaccard_cutoff": jaccard_cutoff,
        "overlap_cutoff": overlap_cutoff,
        "min_shared_genes": min_shared_genes,
        "gene_basis": gene_basis,
        "group_by_direction": bool(group_by_direction),
        "before_count": int(len(source)),
        "after_count": int(len(simplified)),
        "removed_count": int(len(source) - len(simplified)),
        "edge_count": int(len(edge_frame)),
        "cluster_count": int(cluster_frame["cluster_id"].nunique()) if not cluster_frame.empty else 0,
        "go_ontology": resource_record,
    }
    return {
        "simplified": simplified,
        "edges": edge_frame,
        "clusters": cluster_frame,
        "parameters": parameters,
        "warnings": warnings,
    }


def write_redundancy_outputs(
    result: Mapping[str, Any],
    output_dir: str | os.PathLike[str],
    *,
    stem: str,
) -> dict[str, str]:
    """Write optional outputs without touching raw enrichment files."""

    directory = Path(output_dir)
    directory.mkdir(parents=True, exist_ok=True)
    simplified_path = directory / f"{stem}_simplified_pathways.csv"
    edges_path = directory / "pathway_redundancy_edges.csv"
    clusters_path = directory / "pathway_redundancy_clusters.csv"
    parameters_path = directory / "pathway_redundancy_parameters.json"
    summary_path = directory / "pathway_redundancy_summary.txt"

    result["simplified"].to_csv(simplified_path, index=False, encoding="utf-8-sig")
    result["edges"].to_csv(edges_path, index=False, encoding="utf-8-sig")
    result["clusters"].to_csv(clusters_path, index=False, encoding="utf-8-sig")
    record = {
        **dict(result.get("parameters", {})),
        "warnings": list(result.get("warnings", [])),
    }
    parameters_path.write_text(
        json.dumps(record, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    summary_path.write_text(
        "\n".join([
            "AMORA pathway redundancy reduction",
            f"Enabled: {record.get('enabled', False)}",
            f"Method: {record.get('requested_method', record.get('redundancy_method', 'none'))}",
            f"Pathways: {record.get('before_count', 0)} -> {record.get('after_count', 0)}",
            f"Removed: {record.get('removed_count', 0)}",
            f"Edges: {record.get('edge_count', 0)}",
            f"Clusters: {record.get('cluster_count', 0)}",
            *[f"Warning: {warning}" for warning in record.get("warnings", [])],
        ]) + "\n",
        encoding="utf-8",
    )
    return {
        "simplified": str(simplified_path),
        "edges": str(edges_path),
        "clusters": str(clusters_path),
        "parameters": str(parameters_path),
        "summary": str(summary_path),
    }
