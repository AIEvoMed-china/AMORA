"""Non-R GO Biological Process over-representation and semantic simplification.

The implementation uses public NCBI Gene/GO annotation files plus go-basic.obo,
kept in the operating-system temp cache.  It reproduces the essential
``enrichGO(..., ont='BP')`` contract: a mapped universe, ancestor-propagated
annotations, hypergeometric p-values, BH correction, and Wang-similarity
redundancy reduction at a configurable cutoff.
"""

from __future__ import annotations

from .cache_policy import cache_reads_allowed, cache_writes_allowed

import gzip
import hashlib
import math
import os
import sqlite3
import sys
import tarfile
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, Mapping, Sequence

import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

try:
    from function.pathway_redundancy import (
        wang_semantic_values as _shared_wang_semantic_values,
        wang_similarity as _shared_wang_similarity,
    )
except ImportError:
    from Connect.function.pathway_redundancy import (
        wang_semantic_values as _shared_wang_semantic_values,
        wang_similarity as _shared_wang_similarity,
    )


RESOURCE_URLS = {
    "gene_info.gz": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
    "gene2go.gz": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz",
    "go-basic.obo": "https://current.geneontology.org/ontology/go-basic.obo",
    "org.Hs.eg.db_3.21.0.tar.gz": (
        "https://bioconductor.org/packages/3.21/data/annotation/src/contrib/"
        "org.Hs.eg.db_3.21.0.tar.gz"
    ),
}
_RESOURCE_MEMORY_CACHE: Dict[str, Any] = {}
GO_ANALYSIS_SCHEMA_VERSION = 2


def _resource_manifest(paths: Sequence[Path]) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for path in paths:
        size = int(path.stat().st_size)
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for offset in (0, max(size // 2 - 32768, 0), max(size - 65536, 0)):
                handle.seek(offset)
                digest.update(handle.read(65536))
        records.append({
            "name": path.name,
            "size_bytes": size,
            "sample_sha256": digest.hexdigest(),
            "source_url": RESOURCE_URLS.get(path.name, "derived local resource"),
        })
    return records


def _resource_root() -> Path:
    root = Path(tempfile.gettempdir()) / "AMORA" / "go_resources"
    root.mkdir(parents=True, exist_ok=True)
    return root


def _download_resource(name: str) -> Path:
    try:
        from function.resource_paths import resource_path
    except ImportError:
        from Connect.function.resource_paths import resource_path
    bundled = resource_path('resources/go/' + name)
    if bundled.is_file() and bundled.stat().st_size > 1024:
        return bundled
    resource_dir = os.environ.get('AMORA_GO_RESOURCE_DIR') or os.environ.get('G2D_GO_RESOURCE_DIR')
    if not getattr(sys, 'frozen', False) and resource_dir:
        staged = Path(resource_dir) / name
        if name == 'go-basic.obo' and not staged.is_file():
            staged = staged.with_name('go-basic.current.obo')
        if staged.is_file() and staged.stat().st_size > 1024:
            return staged
    path = _resource_root() / name
    if path.exists() and path.stat().st_size > 1024:
        return path
    legacy_path = Path(tempfile.gettempdir()) / "Gene2DiseaseTools" / "go_resources" / name
    if legacy_path.is_file() and legacy_path.stat().st_size > 1024:
        return legacy_path
    temporary = path.with_suffix(path.suffix + ".download")
    # httpx shares the same proxy/certificate handling already used by the
    # bundled MyGene client.  urllib can fail on frozen Windows builds when its
    # default CA path is not discoverable.
    import httpx

    headers = {"User-Agent": "AMORA/GO-ORA"}
    with httpx.stream("GET", RESOURCE_URLS[name], headers=headers, timeout=120.0, follow_redirects=True) as response:
        response.raise_for_status()
        with temporary.open("wb") as handle:
            for chunk in response.iter_bytes(1024 * 1024):
                handle.write(chunk)
    os.replace(temporary, path)
    return path


def _parse_obo(path: Path) -> Dict[str, Any]:
    cached = _RESOURCE_MEMORY_CACHE.get("obo") if cache_reads_allowed("go_resource_parse") else None
    if cached is not None:
        return cached
    names: Dict[str, str] = {}
    namespaces: Dict[str, str] = {}
    parents: Dict[str, list[tuple[str, float]]] = defaultdict(list)
    aliases: Dict[str, str] = {}
    block: Dict[str, Any] = {}

    def finish() -> None:
        term_id = str(block.get("id", ""))
        if not term_id.startswith("GO:") or block.get("is_obsolete") == "true":
            return
        names[term_id] = str(block.get("name", term_id))
        namespaces[term_id] = str(block.get("namespace", ""))
        for alias in block.get("alt_id", []):
            aliases[str(alias)] = term_id
        for parent in block.get("is_a", []):
            parents[term_id].append((str(parent), 0.8))
        for parent in block.get("part_of", []):
            parents[term_id].append((str(parent), 0.6))

    with path.open("r", encoding="utf-8", errors="replace") as handle:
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
                if key in {"id", "name", "namespace", "is_obsolete"}:
                    block[key] = value
                elif key == "alt_id":
                    block["alt_id"].append(value)
                elif key == "is_a":
                    block["is_a"].append(value.split(" ! ", 1)[0])
                elif key == "relationship" and value.startswith("part_of "):
                    block["part_of"].append(value.split()[1])
    finish()
    result = {"names": names, "namespaces": namespaces, "parents": dict(parents), "aliases": aliases}
    if cache_writes_allowed("go_resource_parse"):
        _RESOURCE_MEMORY_CACHE["obo"] = result
    return result


def _gene_id_to_ensembl(path: Path) -> Dict[str, set[str]]:
    cached = _RESOURCE_MEMORY_CACHE.get("gene_id_to_ensembl") if cache_reads_allowed("go_resource_parse") else None
    if cached is not None:
        return cached
    mapping: Dict[str, set[str]] = defaultdict(set)
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        header = next(handle).rstrip("\n").split("\t")
        gene_index = header.index("GeneID")
        xref_index = header.index("dbXrefs")
        for raw in handle:
            fields = raw.rstrip("\n").split("\t")
            if len(fields) <= xref_index:
                continue
            for value in fields[xref_index].split("|"):
                if value.startswith("Ensembl:ENSG"):
                    mapping[fields[gene_index]].add(value.split(":", 1)[1].split(".", 1)[0])
    result = dict(mapping)
    if cache_writes_allowed("go_resource_parse"):
        _RESOURCE_MEMORY_CACHE["gene_id_to_ensembl"] = result
    return result


def _direct_bp_terms(path: Path, aliases: Mapping[str, str]) -> Dict[str, set[str]]:
    cached = _RESOURCE_MEMORY_CACHE.get("direct_bp_terms") if cache_reads_allowed("go_resource_parse") else None
    if cached is not None:
        return cached
    mapping: Dict[str, set[str]] = defaultdict(set)
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        header = next(handle).rstrip("\n").split("\t")
        tax_index = header.index("#tax_id")
        gene_index = header.index("GeneID")
        go_index = header.index("GO_ID")
        category_index = header.index("Category")
        for raw in handle:
            fields = raw.rstrip("\n").split("\t")
            if len(fields) <= category_index or fields[tax_index] != "9606" or fields[category_index] != "Process":
                continue
            term = aliases.get(fields[go_index], fields[go_index])
            mapping[fields[gene_index]].add(term)
    result = dict(mapping)
    if cache_writes_allowed("go_resource_parse"):
        _RESOURCE_MEMORY_CACHE["direct_bp_terms"] = result
    return result


def _orgdb_sqlite(archive_path: Path) -> Path:
    bundled = archive_path.parent / 'org.Hs.eg.sqlite'
    if bundled.is_file() and bundled.stat().st_size > 1024:
        return bundled
    target = _resource_root() / "org.Hs.eg.sqlite"
    if target.exists() and target.stat().st_size > 1024:
        return target
    temporary = target.with_suffix(".sqlite.tmp")
    with tarfile.open(archive_path, mode="r:gz") as archive:
        member = next(
            (item for item in archive.getmembers() if item.isfile() and item.name.endswith("/inst/extdata/org.Hs.eg.sqlite")),
            None,
        )
        if member is None:
            raise ValueError("The org.Hs.eg.db archive does not contain its SQLite annotation database.")
        source = archive.extractfile(member)
        if source is None:
            raise ValueError("Could not read org.Hs.eg.sqlite from the annotation archive.")
        with source, temporary.open("wb") as handle:
            while True:
                chunk = source.read(1024 * 1024)
                if not chunk:
                    break
                handle.write(chunk)
    os.replace(temporary, target)
    return target


def _orgdb_bp_gene_sets(background: set[str], database_path: Path) -> tuple[Dict[str, set[str]], set[str]]:
    """Build background-restricted GOALL memberships without external queries."""

    term_genes: Dict[str, set[str]] = defaultdict(set)
    mapped_background: set[str] = set()
    connection = sqlite3.connect(str(database_path))
    try:
        tables = {
            str(row[0])
            for row in connection.execute("SELECT name FROM sqlite_master WHERE type='table'")
        }
        if "ensembl" not in tables or "go_bp_all" not in tables:
            raise ValueError(f"Unexpected org.Hs.eg.db schema; available tables: {sorted(tables)}")
        query = (
            "SELECT ensembl.ensembl_id, go_bp_all.go_id "
            "FROM ensembl INNER JOIN go_bp_all ON ensembl._id = go_bp_all._id"
        )
        for ensembl_id, go_id in connection.execute(query):
            gene = str(ensembl_id).split(".", 1)[0]
            if gene not in background:
                continue
            mapped_background.add(gene)
            term_genes[str(go_id)].add(gene)
    finally:
        connection.close()
    return dict(term_genes), mapped_background


def _ancestors(term: str, parents: Mapping[str, Sequence[tuple[str, float]]], memo: Dict[str, set[str]]) -> set[str]:
    if term in memo:
        return memo[term]
    values = {term}
    for parent, _ in parents.get(term, ()):
        values.update(_ancestors(parent, parents, memo))
    memo[term] = values
    return values


def _wang_values(term: str, parents: Mapping[str, Sequence[tuple[str, float]]]) -> Dict[str, float]:
    return _shared_wang_semantic_values(term, parents)


def _wang_similarity(left: str, right: str, parents: Mapping[str, Sequence[tuple[str, float]]], memo: Dict[str, Dict[str, float]]) -> float:
    return _shared_wang_similarity(left, right, parents, memo)


def _simplify_wang(frame: pd.DataFrame, parents: Mapping[str, Sequence[tuple[str, float]]], cutoff: float) -> pd.DataFrame:
    if frame.empty:
        return frame.copy()
    kept: list[int] = []
    semantic_memo: Dict[str, Dict[str, float]] = {}
    ordered = frame.sort_values(["padj", "pvalue"]).copy()
    for index, row in ordered.iterrows():
        term = str(row["go_id"])
        if any(
            _wang_similarity(term, str(ordered.loc[other, "go_id"]), parents, semantic_memo) > cutoff
            for other in kept
        ):
            continue
        kept.append(index)
    return ordered.loc[kept].reset_index(drop=True)


def closest_semantic_result(frame: pd.DataFrame, requested_term: str) -> tuple[pd.Series, float]:
    """Return the retained row with greatest Wang similarity to a named GO term."""

    ontology = _parse_obo(_download_resource("go-basic.obo"))
    requested = str(requested_term).strip().casefold()
    requested_id = next(
        (term_id for term_id, name in ontology["names"].items() if str(name).casefold() == requested),
        None,
    )
    if requested_id is None or frame.empty:
        raise ValueError(f"GO term is not present in go-basic.obo: {requested_term}")
    memo: Dict[str, Dict[str, float]] = {}
    similarities = [
        _wang_similarity(requested_id, str(term_id), ontology["parents"], memo)
        for term_id in frame["go_id"]
    ]
    best_position = max(range(len(similarities)), key=lambda index: similarities[index])
    return frame.iloc[best_position], float(similarities[best_position])


def go_bp_overrepresentation(
    foreground_gene_ids: Iterable[str],
    background_gene_ids: Iterable[str],
    *,
    fdr_threshold: float = 0.05,
    similarity_cutoff: float = 0.7,
    min_size: int = 10,
    max_size: int = 500,
    artifact_context: Any = None,
) -> Dict[str, Any]:
    """Run human GO-BP ORA and return full/significant/simplified tables."""

    from .task_artifacts import record_stage

    obo_path = _download_resource("go-basic.obo")
    orgdb_archive = _download_resource("org.Hs.eg.db_3.21.0.tar.gz")
    orgdb_path = _orgdb_sqlite(orgdb_archive)
    ontology = _parse_obo(obo_path)
    background = {str(gene).split(".", 1)[0] for gene in background_gene_ids}
    foreground = {str(gene).split(".", 1)[0] for gene in foreground_gene_ids}
    term_genes, mapped_background = _orgdb_bp_gene_sets(background, orgdb_path)
    mapped_foreground = foreground.intersection(mapped_background)
    record_stage(artifact_context, "go_mapped_inputs", foreground=foreground, background=background,
                 mapped_foreground=mapped_foreground, mapped_background=mapped_background)
    rows: list[dict[str, Any]] = []
    N = len(mapped_background)
    n = len(mapped_foreground)
    for term, members in term_genes.items():
        K = len(members)
        if K < min_size or K > max_size:
            continue
        hits = mapped_foreground.intersection(members)
        k = len(hits)
        rows.append({
            "go_id": term,
            "term": ontology["names"].get(term, term),
            "overlap": k,
            "foreground_size": n,
            "term_size": K,
            "background_size": N,
            "pvalue": float(hypergeom.sf(k - 1, N, K, n)),
            "fold_enrichment": ((k / n) / (K / N)) if n and K and N else math.nan,
            "hit_genes": sorted(hits),
        })
    frame = pd.DataFrame(rows)
    if frame.empty:
        raise ValueError("No GO Biological Process terms matched the supplied background.")
    frame["padj"] = multipletests(frame["pvalue"].to_numpy(), method="fdr_bh")[1]
    frame = frame.sort_values(["padj", "pvalue", "term"]).reset_index(drop=True)
    significant = frame.loc[frame["padj"].lt(fdr_threshold)].copy()
    record_stage(artifact_context, "go_overrepresentation", full_results=frame,
                 significant_results=significant, fdr_threshold=fdr_threshold,
                 min_size=min_size, max_size=max_size)
    simplified = _simplify_wang(significant, ontology["parents"], similarity_cutoff)
    record_stage(artifact_context, "go_simplification", simplified_results=simplified,
                 similarity_cutoff=similarity_cutoff, method="Wang")
    resource_paths = [obo_path, orgdb_archive, orgdb_path]
    manifest = _resource_manifest(resource_paths)
    return {
        "all_results": frame,
        "significant_results": significant,
        "simplified_results": simplified,
        "mapped_background_count": N,
        "mapped_foreground_count": n,
        "mapped_background_identifiers": sorted(mapped_background),
        "mapped_foreground_identifiers": sorted(mapped_foreground),
        "resource_files": [str(path) for path in resource_paths],
        "resource_manifest": manifest,
        "analysis_contract": {
            "operation": "overrepresentation_analysis",
            "engine": "local_hypergeometric_bh_wang",
            "engine_version": str(GO_ANALYSIS_SCHEMA_VERSION),
            "background": "all supplied tested genes that map through org.Hs.eg.db",
            "ontology": "GO Biological Process",
            "annotation_package": "org.Hs.eg.db 3.21.0",
            "resource_usages": [{
                "resource": "GO",
                "actual_version": "current",
                "source_label": "current versioned local GO ontology and org.Hs.eg.db annotations",
            }],
            "multiple_testing": "Benjamini-Hochberg",
            "fdr_threshold": float(fdr_threshold),
            "similarity_method": "local Wang semantic similarity",
            "similarity_cutoff": float(similarity_cutoff),
            "min_term_size": int(min_size),
            "max_term_size": int(max_size),
            "engine_capabilities": {
                "clusterprofiler_exact_parity": False,
                "gosemsim_exact_parity": False,
                "versioned_annotation_manifest": True,
            },
        },
        "method_note": (
            "Human org.Hs.eg.db GOALL annotations were matched to the supplied Ensembl background; "
            "hypergeometric p-values were BH-adjusted and redundant BP terms were reduced "
            f"with Wang semantic similarity >{similarity_cutoff}. This local Python implementation "
            "does not claim exact clusterProfiler/GOSemSim parity."
        ),
    }
