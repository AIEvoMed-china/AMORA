#!/usr/bin/env python
"""Build a KEGG gene-pathway interaction network from multi-dataset GSEA results.

The retained pathways come from an existing pathway-intersection matrix.  For
each dataset, an edge is kept only when the pathway is significant and the
gene is both a GSEA leading-edge member and a significant differential gene.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import textwrap
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as path_effects
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
import networkx as nx
import numpy as np
import pandas as pd


DATASET_COLORS = {
    1: "#B8C2CC",
    2: "#4E79A7",
    3: "#C74343",
}


def _dataset_support_color(support: int, maximum: int) -> str:
    """Return a stable edge color for any positive dataset-support count."""
    support = max(1, int(support))
    maximum = max(1, int(maximum))
    if maximum <= 3 and support in DATASET_COLORS:
        return DATASET_COLORS[support]
    if support == 1:
        return DATASET_COLORS[1]
    position = (support - 2) / max(maximum - 2, 1)
    return matplotlib.colors.to_hex(plt.get_cmap("coolwarm")(0.18 + 0.72 * position))


def _read_csv(path: str) -> pd.DataFrame:
    return pd.read_csv(path, low_memory=False)


def _find_col(frame: pd.DataFrame, candidates: list[str]) -> str | None:
    normalized = {
        re.sub(r"[^a-z0-9]+", "", str(column).casefold()): column
        for column in frame.columns
    }
    for candidate in candidates:
        key = re.sub(r"[^a-z0-9]+", "", candidate.casefold())
        if key in normalized:
            return normalized[key]
    return None


def _pathway_display_name(value: object) -> str:
    text = str(value or "").strip()
    text = re.sub(r"^(?:kegg:|hsa|mmu|rno)?\d{5}\s*[:_\-]?\s*", "", text, flags=re.I)
    return re.sub(r"\s+", " ", text).strip()


def _pathway_key(value: object) -> str:
    name = _pathway_display_name(value)
    return re.sub(r"[^a-z0-9]+", " ", name.casefold()).strip()


def _split_genes(value: object) -> list[str]:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    genes = []
    seen = set()
    for part in re.split(r"[;,|\s]+", str(value)):
        gene = part.strip()
        key = gene.casefold()
        if not gene or key in {"nan", "none", "null"} or key in seen:
            continue
        seen.add(key)
        genes.append(gene)
    return genes


def _numeric_series(frame: pd.DataFrame, column: str | None) -> pd.Series:
    if column is None:
        return pd.Series(np.nan, index=frame.index, dtype=float)
    return pd.to_numeric(frame[column], errors="coerce")


def _load_significant_genes(path: str, fdr_threshold: float) -> pd.DataFrame:
    frame = _read_csv(path)
    gene_col = _find_col(frame, ["gene_name", "gene_symbol", "symbol", "gene"])
    fdr_col = _find_col(frame, ["padj", "fdr", "fdr q-val", "qvalue", "adj.p.val"])
    pvalue_col = _find_col(frame, ["pvalue", "p-value", "p.value", "raw_pvalue"])
    effect_col = _find_col(frame, ["log2fc", "log2_fold_change", "logfc"])
    if gene_col is None or fdr_col is None or effect_col is None:
        raise ValueError(
            f"Differential result needs gene_name, padj/FDR, and log2fc columns: {path}"
        )

    work = pd.DataFrame({
        "gene": frame[gene_col].astype(str).str.strip(),
        "padj": _numeric_series(frame, fdr_col),
        "pvalue": _numeric_series(frame, pvalue_col),
        "log2fc": _numeric_series(frame, effect_col),
    })
    work = work[
        work["gene"].ne("")
        & ~work["gene"].str.casefold().isin({"nan", "none", "null"})
        & np.isfinite(work["padj"])
        & np.isfinite(work["log2fc"])
    ].copy()
    work["gene_key"] = work["gene"].str.casefold()
    work["_rank_p"] = work["pvalue"].where(np.isfinite(work["pvalue"]), work["padj"])
    work = work.sort_values(["gene_key", "_rank_p", "padj"], kind="mergesort")
    work = work.drop_duplicates("gene_key", keep="first")
    work = work[work["padj"] < float(fdr_threshold)].copy()
    work["gene_direction"] = np.where(work["log2fc"] > 0, "up", "down")
    return work.drop(columns=["_rank_p"]).set_index("gene_key", drop=False)


def _load_pathway_rows(path: str, selected_keys: set[str], fdr_threshold: float) -> pd.DataFrame:
    frame = _read_csv(path)
    term_col = _find_col(frame, ["Term", "pathway_name", "pathway", "Description"])
    id_col = _find_col(frame, ["Pathway ID", "pathway_id", "ID"])
    fdr_col = _find_col(frame, ["FDR", "FDR q-val", "padj", "p.adjust", "qvalue"])
    pvalue_col = _find_col(frame, ["p-value", "pvalue", "p.value"])
    nes_col = _find_col(frame, ["NES", "normalized_enrichment_score"])
    member_col = _find_col(
        frame,
        ["Leading_Edge_Genes", "Leading Edge Genes", "Genes", "Hit_Genes"],
    )
    if term_col is None or fdr_col is None or member_col is None:
        raise ValueError(
            f"GSEA result needs Term, FDR, and Leading_Edge_Genes/Genes columns: {path}"
        )

    work = pd.DataFrame({
        "pathway_source_name": frame[term_col].astype(str).str.strip(),
        "pathway_id": frame[id_col].astype(str).str.strip() if id_col else "",
        "pathway_fdr": _numeric_series(frame, fdr_col),
        "pathway_pvalue": _numeric_series(frame, pvalue_col),
        "pathway_nes": _numeric_series(frame, nes_col),
        "leading_edge_genes": frame[member_col],
    })
    work["pathway"] = work["pathway_source_name"].map(_pathway_display_name)
    work["pathway_key"] = work["pathway_source_name"].map(_pathway_key)
    work = work[
        work["pathway_key"].isin(selected_keys)
        & np.isfinite(work["pathway_fdr"])
        & (work["pathway_fdr"] < float(fdr_threshold))
    ].copy()
    work = work.sort_values(["pathway_key", "pathway_fdr", "pathway_pvalue"], kind="mergesort")
    return work.drop_duplicates("pathway_key", keep="first")


def _direction_consensus(values: pd.Series) -> str:
    finite = pd.to_numeric(values, errors="coerce").dropna()
    if finite.empty:
        return "unknown"
    positive = bool((finite > 0).any())
    negative = bool((finite < 0).any())
    if positive and negative:
        return "mixed"
    return "up" if positive else "down"


def build_tables(
    pathway_matrix: str,
    datasets: list[tuple[str, str, str]],
    fdr_threshold: float,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    selection = _read_csv(pathway_matrix)
    label_col = _find_col(
        selection,
        ["row_label", "mechanism_name", "pathway_name", "Term", "pathway"],
    )
    if label_col is None:
        raise ValueError("Pathway intersection matrix needs a row/pathway label column.")

    selected = pd.DataFrame({"pathway": selection[label_col].map(_pathway_display_name)})
    selected = selected[selected["pathway"].ne("")].drop_duplicates().reset_index(drop=True)
    selected["pathway_key"] = selected["pathway"].map(_pathway_key)
    selected["selection_order"] = np.arange(1, len(selected) + 1)
    selected_keys = set(selected["pathway_key"])

    evidence_records = []
    audit_records = []
    de_by_dataset = {}
    pathway_by_dataset = {}
    for label, gsea_path, de_path in datasets:
        de = _load_significant_genes(de_path, fdr_threshold)
        pathways = _load_pathway_rows(gsea_path, selected_keys, fdr_threshold)
        de_by_dataset[label] = de
        pathway_by_dataset[label] = pathways
        pathway_map = pathways.set_index("pathway_key", drop=False)

        for _, selected_row in selected.iterrows():
            key = selected_row["pathway_key"]
            if key not in pathway_map.index:
                audit_records.append({
                    "selection_order": selected_row["selection_order"],
                    "pathway": selected_row["pathway"],
                    "dataset": label,
                    "pathway_significant": False,
                    "pathway_fdr": np.nan,
                    "pathway_nes": np.nan,
                    "leading_edge_gene_count": 0,
                    "significant_leading_edge_gene_count": 0,
                })
                continue
            row = pathway_map.loc[key]
            if isinstance(row, pd.DataFrame):
                row = row.iloc[0]
            leading = _split_genes(row["leading_edge_genes"])
            leading_keys = {gene.casefold(): gene for gene in leading}
            overlap_keys = sorted(set(leading_keys).intersection(de.index))
            audit_records.append({
                "selection_order": selected_row["selection_order"],
                "pathway": selected_row["pathway"],
                "dataset": label,
                "pathway_significant": True,
                "pathway_fdr": row["pathway_fdr"],
                "pathway_nes": row["pathway_nes"],
                "leading_edge_gene_count": len(leading_keys),
                "significant_leading_edge_gene_count": len(overlap_keys),
            })
            for gene_key in overlap_keys:
                gene_row = de.loc[gene_key]
                evidence_records.append({
                    "gene": gene_row["gene"],
                    "gene_key": gene_key,
                    "pathway": selected_row["pathway"],
                    "pathway_key": key,
                    "pathway_id": row["pathway_id"],
                    "dataset": label,
                    "gene_log2fc": gene_row["log2fc"],
                    "gene_pvalue": gene_row["pvalue"],
                    "gene_padj": gene_row["padj"],
                    "gene_direction": gene_row["gene_direction"],
                    "pathway_nes": row["pathway_nes"],
                    "pathway_fdr": row["pathway_fdr"],
                })

    evidence = pd.DataFrame(evidence_records)
    audit = pd.DataFrame(audit_records)
    if evidence.empty:
        raise ValueError(
            "No genes passed both pathway-leading-edge and gene-level FDR filters."
        )

    edge_rows = []
    for (gene_key, pathway_key), group in evidence.groupby(["gene_key", "pathway_key"], sort=False):
        datasets_here = sorted(group["dataset"].astype(str).unique())
        gene = group.sort_values("gene_padj", kind="mergesort").iloc[0]["gene"]
        pathway = group.iloc[0]["pathway"]
        edge_rows.append({
            "source": gene,
            "target": pathway,
            "source_type": "Gene",
            "target_type": "KEGG pathway",
            "weight": len(datasets_here),
            "dataset_support_count": len(datasets_here),
            "datasets": ";".join(datasets_here),
            "evidence_type": f"Supported in {len(datasets_here)} dataset(s)",
            "gene_direction": _direction_consensus(group["gene_log2fc"]),
            "mean_gene_log2fc": pd.to_numeric(group["gene_log2fc"], errors="coerce").mean(),
            "best_gene_fdr": pd.to_numeric(group["gene_padj"], errors="coerce").min(),
            "best_pathway_fdr": pd.to_numeric(group["pathway_fdr"], errors="coerce").min(),
        })
    edges = pd.DataFrame(edge_rows).sort_values(
        ["dataset_support_count", "target", "source"], ascending=[False, True, True]
    )

    nodes = []
    unique_gene_dataset = evidence.sort_values("gene_padj").drop_duplicates(["gene_key", "dataset"])
    for gene_key, group in unique_gene_dataset.groupby("gene_key", sort=False):
        gene = group.sort_values("gene_padj", kind="mergesort").iloc[0]["gene"]
        gene_edges = edges[edges["source"].str.casefold() == str(gene).casefold()]
        nodes.append({
            "node": gene,
            "node_type": "Gene",
            "pathway_degree": int(gene_edges["target"].nunique()),
            "dataset_support_count": int(group["dataset"].nunique()),
            "datasets": ";".join(sorted(group["dataset"].astype(str).unique())),
            "mean_log2fc": pd.to_numeric(group["gene_log2fc"], errors="coerce").mean(),
            "direction": _direction_consensus(group["gene_log2fc"]),
            "best_fdr": pd.to_numeric(group["gene_padj"], errors="coerce").min(),
        })
    for _, selected_row in selected.iterrows():
        pathway = selected_row["pathway"]
        pathway_evidence = evidence[evidence["pathway_key"] == selected_row["pathway_key"]]
        pathway_audit = audit[
            (audit["pathway"] == pathway) & audit["pathway_significant"].astype(bool)
        ]
        nodes.append({
            "node": pathway,
            "node_type": "KEGG pathway",
            "pathway_degree": int(edges.loc[edges["target"] == pathway, "source"].nunique()),
            "dataset_support_count": int(pathway_audit["dataset"].nunique()),
            "datasets": ";".join(sorted(pathway_audit["dataset"].astype(str).unique())),
            "mean_log2fc": np.nan,
            "direction": _direction_consensus(pathway_audit["pathway_nes"]),
            "best_fdr": pd.to_numeric(pathway_audit["pathway_fdr"], errors="coerce").min(),
            "mean_nes": pd.to_numeric(pathway_audit["pathway_nes"], errors="coerce").mean(),
            "selection_order": int(selected_row["selection_order"]),
        })
    nodes = pd.DataFrame(nodes)

    support = audit.groupby("pathway", as_index=False).agg(
        significant_dataset_count=("pathway_significant", "sum"),
        total_significant_leading_edge_genes=("significant_leading_edge_gene_count", "sum"),
    )
    selected = selected.merge(support, on="pathway", how="left")
    if not (selected["significant_dataset_count"].fillna(0) >= 2).all():
        invalid = selected.loc[
            selected["significant_dataset_count"].fillna(0) < 2, "pathway"
        ].tolist()
        raise ValueError(
            "Selected matrix contains pathways that are not significant in at least two datasets: "
            + "; ".join(invalid)
        )
    return evidence, edges, nodes, audit


def build_tables_from_mapping(
    data: pd.DataFrame,
    fdr_threshold: float = 0.05,
    gene_col: str | None = None,
    pathway_col: str | None = None,
    dataset_col: str | None = None,
    effect_col: str | None = None,
    significance_col: str | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Prepare the same network tables from a generic gene-pathway long table."""
    frame = pd.DataFrame(data).copy()
    if frame.empty:
        raise ValueError("Gene-pathway interaction network requires a non-empty mapping table.")
    gene_col = gene_col if gene_col in frame.columns else _find_col(
        frame, ["gene_name", "gene_symbol", "gene", "feature_name", "source"]
    )
    pathway_col = pathway_col if pathway_col in frame.columns else _find_col(
        frame, ["pathway", "pathway_name", "term", "mechanism_name", "target"]
    )
    if gene_col is None or pathway_col is None or gene_col == pathway_col:
        raise ValueError(
            "Generic gene-pathway input requires gene_name/gene and pathway/term columns."
        )
    dataset_col = dataset_col if dataset_col in frame.columns else _find_col(
        frame, ["dataset", "dataset_label", "omics_type", "group", "comparison"]
    )
    effect_col = effect_col if effect_col in frame.columns else _find_col(
        frame, ["gene_log2fc", "log2fc", "logfc", "effect", "estimate"]
    )
    if significance_col not in frame.columns:
        significance_col = _find_col(
            frame, ["gene_padj", "padj", "gene_fdr", "fdr", "qvalue", "p.adjust"]
        )
    pathway_fdr_col = _find_col(
        frame, ["pathway_fdr", "pathway_padj", "term_fdr", "enrichment_fdr"]
    )
    pathway_nes_col = _find_col(frame, ["pathway_nes", "NES"])

    work = frame.copy()
    if significance_col:
        work["_gene_significance"] = pd.to_numeric(
            work[significance_col], errors="coerce"
        )
        usable_significance = np.isfinite(work["_gene_significance"])
        if usable_significance.any():
            work = work[
                ~usable_significance
                | (work["_gene_significance"] < float(fdr_threshold))
            ].copy()
    records = []
    for row_index, row in work.iterrows():
        pathway = _pathway_display_name(row.get(pathway_col, ""))
        pathway_key = _pathway_key(pathway)
        if not pathway_key:
            continue
        genes = _split_genes(row.get(gene_col, ""))
        dataset = (
            str(row.get(dataset_col, "")).strip() if dataset_col else "Dataset_1"
        )
        if not dataset or dataset.casefold() in {"nan", "none", "null"}:
            dataset = "Dataset_1"
        gene_effect = (
            pd.to_numeric(pd.Series([row.get(effect_col)]), errors="coerce").iloc[0]
            if effect_col else np.nan
        )
        gene_fdr = (
            pd.to_numeric(pd.Series([row.get(significance_col)]), errors="coerce").iloc[0]
            if significance_col else np.nan
        )
        pathway_fdr = (
            pd.to_numeric(pd.Series([row.get(pathway_fdr_col)]), errors="coerce").iloc[0]
            if pathway_fdr_col else np.nan
        )
        pathway_nes = (
            pd.to_numeric(pd.Series([row.get(pathway_nes_col)]), errors="coerce").iloc[0]
            if pathway_nes_col else np.nan
        )
        for gene in genes:
            records.append({
                "gene": gene,
                "gene_key": gene.casefold(),
                "pathway": pathway,
                "pathway_key": pathway_key,
                "pathway_id": "",
                "dataset": dataset,
                "gene_log2fc": gene_effect,
                "gene_pvalue": np.nan,
                "gene_padj": gene_fdr,
                "gene_direction": (
                    "up" if np.isfinite(gene_effect) and gene_effect > 0 else
                    "down" if np.isfinite(gene_effect) and gene_effect < 0 else
                    "unknown"
                ),
                "pathway_nes": pathway_nes,
                "pathway_fdr": pathway_fdr,
                "source_row_index": row_index,
            })
    evidence = pd.DataFrame(records)
    if evidence.empty:
        raise ValueError("No valid gene-pathway memberships remained after filtering.")
    evidence = evidence.sort_values(
        ["pathway", "gene", "dataset"], kind="mergesort"
    ).drop_duplicates(["gene_key", "pathway_key", "dataset"], keep="first")

    edge_rows = []
    for (_, _), group in evidence.groupby(["gene_key", "pathway_key"], sort=False):
        datasets_here = sorted(group["dataset"].astype(str).unique())
        gene = group.iloc[0]["gene"]
        pathway = group.iloc[0]["pathway"]
        edge_rows.append({
            "source": gene,
            "target": pathway,
            "source_type": "Gene",
            "target_type": "Pathway",
            "weight": len(datasets_here),
            "dataset_support_count": len(datasets_here),
            "datasets": ";".join(datasets_here),
            "evidence_type": f"Supported in {len(datasets_here)} dataset(s)",
            "gene_direction": _direction_consensus(group["gene_log2fc"]),
            "mean_gene_log2fc": pd.to_numeric(
                group["gene_log2fc"], errors="coerce"
            ).mean(),
            "best_gene_fdr": pd.to_numeric(group["gene_padj"], errors="coerce").min(),
            "best_pathway_fdr": pd.to_numeric(
                group["pathway_fdr"], errors="coerce"
            ).min(),
        })
    edges = pd.DataFrame(edge_rows).sort_values(
        ["dataset_support_count", "target", "source"], ascending=[False, True, True]
    )

    nodes = []
    unique_gene_dataset = evidence.drop_duplicates(["gene_key", "dataset"])
    for gene_key, group in unique_gene_dataset.groupby("gene_key", sort=False):
        gene = group.iloc[0]["gene"]
        gene_edges = edges[edges["source"].str.casefold() == gene.casefold()]
        nodes.append({
            "node": gene,
            "node_type": "Gene",
            "pathway_degree": int(gene_edges["target"].nunique()),
            "dataset_support_count": int(group["dataset"].nunique()),
            "datasets": ";".join(sorted(group["dataset"].astype(str).unique())),
            "mean_log2fc": pd.to_numeric(group["gene_log2fc"], errors="coerce").mean(),
            "direction": _direction_consensus(group["gene_log2fc"]),
            "best_fdr": pd.to_numeric(group["gene_padj"], errors="coerce").min(),
        })
    pathway_order = list(dict.fromkeys(evidence["pathway"].astype(str).tolist()))
    for selection_order, pathway in enumerate(pathway_order, start=1):
        group = evidence[evidence["pathway"] == pathway]
        nodes.append({
            "node": pathway,
            "node_type": "Pathway",
            "pathway_degree": int(edges.loc[edges["target"] == pathway, "source"].nunique()),
            "dataset_support_count": int(group["dataset"].nunique()),
            "datasets": ";".join(sorted(group["dataset"].astype(str).unique())),
            "mean_log2fc": np.nan,
            "direction": _direction_consensus(group["pathway_nes"]),
            "best_fdr": pd.to_numeric(group["pathway_fdr"], errors="coerce").min(),
            "mean_nes": pd.to_numeric(group["pathway_nes"], errors="coerce").mean(),
            "selection_order": selection_order,
        })
    nodes = pd.DataFrame(nodes)
    audit = evidence.groupby(["pathway", "dataset"], as_index=False).agg(
        retained_gene_count=("gene_key", "nunique"),
        best_gene_fdr=("gene_padj", "min"),
        pathway_fdr=("pathway_fdr", "min"),
        pathway_nes=("pathway_nes", "mean"),
    )
    audit["pathway_significant"] = (
        pd.to_numeric(audit["pathway_fdr"], errors="coerce") < float(fdr_threshold)
    ) | audit["pathway_fdr"].isna()
    return evidence, edges, nodes, audit


def _network_layout(graph: nx.Graph, pathway_nodes: list[str]) -> dict[str, np.ndarray]:
    radius = 1.0
    fixed = {}
    for index, pathway in enumerate(pathway_nodes):
        angle = math.pi / 2.0 - 2.0 * math.pi * index / max(len(pathway_nodes), 1)
        fixed[pathway] = np.array([radius * math.cos(angle), radius * math.sin(angle)])
    initial = dict(fixed)
    rng = np.random.default_rng(42)
    for node in graph.nodes():
        if node in fixed:
            continue
        neighbors = [neighbor for neighbor in graph.neighbors(node) if neighbor in fixed]
        if neighbors:
            centroid = np.mean([fixed[neighbor] for neighbor in neighbors], axis=0) * 0.58
        else:
            centroid = np.zeros(2)
        initial[node] = centroid + rng.normal(0.0, 0.08, size=2)
    return nx.spring_layout(
        graph,
        pos=initial,
        fixed=pathway_nodes,
        seed=42,
        k=max(0.09, 1.15 / math.sqrt(max(graph.number_of_nodes(), 1))),
        iterations=350,
        weight="weight",
        scale=1.0,
    )


def create_network_figure(
    edges: pd.DataFrame,
    nodes: pd.DataFrame,
    max_gene_labels: int,
    title: str,
) -> plt.Figure:
    graph = nx.Graph()
    for _, row in edges.iterrows():
        graph.add_edge(
            str(row["source"]),
            str(row["target"]),
            weight=float(row["weight"]),
            dataset_support_count=int(row["dataset_support_count"]),
        )
    node_table = nodes.set_index("node", drop=False)
    pathway_nodes = node_table.loc[
        node_table["node_type"].astype(str).str.contains("pathway", case=False, na=False),
        "node",
    ].astype(str).tolist()
    pathway_nodes = sorted(
        pathway_nodes,
        key=lambda node: int(node_table.loc[node].get("selection_order", 9999)),
    )
    graph.add_nodes_from(pathway_nodes)
    graph.add_nodes_from(
        node_table.loc[
            ~node_table["node_type"].astype(str).str.contains(
                "pathway", case=False, na=False
            ),
            "node",
        ].astype(str).tolist()
    )
    gene_nodes = [node for node in graph.nodes() if node not in set(pathway_nodes)]
    positions = _network_layout(graph, pathway_nodes)

    def _gene_effect_rank(node):
        value = pd.to_numeric(node_table.loc[node, "mean_log2fc"], errors="coerce")
        return abs(float(value)) if np.isfinite(value) else 0.0

    gene_rank = sorted(
        gene_nodes,
        key=lambda node: (
            float(node_table.loc[node, "dataset_support_count"]),
            float(node_table.loc[node, "pathway_degree"]),
            _gene_effect_rank(node),
            node,
        ),
        reverse=True,
    )
    label_genes = gene_rank[: max(0, int(max_gene_labels))]
    gene_codes = {gene: f"G{index + 1}" for index, gene in enumerate(label_genes)}

    # Reserve the visual centre for the highest-priority genes. Ordinary genes
    # that fall inside the core are moved to a surrounding annulus, while the
    # selected genes remain circular nodes on a compact central ring.
    key_gene_set = set(label_genes)
    core_radius = 0.205
    ordinary_inner_radius = 0.405
    for node in gene_nodes:
        if node in key_gene_set:
            continue
        point = np.asarray(positions[node], dtype=float)
        distance = float(np.linalg.norm(point))
        if distance < ordinary_inner_radius:
            if distance < 1e-9:
                angle = 2.0 * math.pi * (gene_nodes.index(node) % max(len(gene_nodes), 1)) / max(len(gene_nodes), 1)
                direction = np.array([math.cos(angle), math.sin(angle)])
            else:
                direction = point / distance
            positions[node] = direction * ordinary_inner_radius
    if label_genes:
        # Project shared pathway membership among the selected genes, then use
        # a deterministic force layout. This produces an organic central core
        # instead of a mechanically even circle while keeping it reproducible.
        key_graph = nx.Graph()
        key_graph.add_nodes_from(label_genes)
        pathway_neighbors = {
            gene: set(graph.neighbors(gene)).intersection(pathway_nodes)
            for gene in label_genes
        }
        for left_index, left_gene in enumerate(label_genes):
            for right_gene in label_genes[left_index + 1:]:
                shared_count = len(pathway_neighbors[left_gene].intersection(pathway_neighbors[right_gene]))
                if shared_count:
                    key_graph.add_edge(left_gene, right_gene, weight=float(shared_count))
        organic_positions = nx.spring_layout(
            key_graph,
            seed=73,
            weight="weight",
            k=0.74,
            iterations=450,
            scale=1.0,
        )
        organic_array = np.asarray([organic_positions[gene] for gene in label_genes], dtype=float)
        organic_array = organic_array - organic_array.mean(axis=0, keepdims=True)
        max_distance = max(
            float(np.linalg.norm(point)) for point in organic_array
        ) if len(organic_array) else 1.0
        max_distance = max(max_distance, 1e-9)
        for gene, point in zip(label_genes, organic_array):
            # A mild vertical compression makes the core feel less ring-like
            # and leaves room for nearby names.
            normalized_point = point / max_distance
            positions[gene] = np.array([
                core_radius * 1.18 * normalized_point[0],
                core_radius * 0.92 * normalized_point[1],
            ])

    fig, ax = plt.subplots(figsize=(16.8, 11.8))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("#FBFCFE")

    maximum_support = max(
        [int(value) for value in edges["dataset_support_count"].unique()] or [1]
    )
    for support in sorted(edges["dataset_support_count"].unique()):
        edgelist = [
            (u, v)
            for u, v, data in graph.edges(data=True)
            if int(data.get("dataset_support_count", 1)) == int(support)
        ]
        color = _dataset_support_color(int(support), maximum_support)
        nx.draw_networkx_edges(
            graph,
            positions,
            edgelist=edgelist,
            width=0.38 + 0.34 * int(support),
            edge_color=color,
            alpha=0.24 if int(support) == 1 else 0.55,
            ax=ax,
        )

    gene_effects = pd.to_numeric(node_table.reindex(gene_nodes)["mean_log2fc"], errors="coerce")
    finite_abs = np.abs(gene_effects[np.isfinite(gene_effects)])
    color_limit = max(float(np.nanpercentile(finite_abs, 95)) if len(finite_abs) else 1.0, 1.0)
    color_limit = min(color_limit, 6.0)
    norm = TwoSlopeNorm(vmin=-color_limit, vcenter=0.0, vmax=color_limit)
    cmap = plt.get_cmap("RdBu_r")
    gene_colors = [
        cmap(norm(float(node_table.loc[node, "mean_log2fc"])))
        if np.isfinite(pd.to_numeric(node_table.loc[node, "mean_log2fc"], errors="coerce"))
        else "#AEB8C2"
        for node in gene_nodes
    ]
    gene_sizes = [
        24
        + 22 * min(float(node_table.loc[node, "pathway_degree"]), 6.0)
        + 10 * min(float(node_table.loc[node, "dataset_support_count"]), 3.0)
        + (66 if node in gene_codes else 0)
        for node in gene_nodes
    ]
    nx.draw_networkx_nodes(
        graph,
        positions,
        nodelist=gene_nodes,
        node_color=gene_colors,
        node_size=gene_sizes,
        node_shape="o",
        edgecolors=["#202832" if node in gene_codes else "#FFFFFF" for node in gene_nodes],
        linewidths=[1.15 if node in gene_codes else 0.55 for node in gene_nodes],
        alpha=0.94,
        ax=ax,
    )

    pathway_sizes = [
        610 + 35 * math.sqrt(max(float(node_table.loc[node, "pathway_degree"]), 1.0))
        for node in pathway_nodes
    ]
    nx.draw_networkx_nodes(
        graph,
        positions,
        nodelist=pathway_nodes,
        node_color="#F2B447",
        node_size=pathway_sizes,
        node_shape="s",
        edgecolors="#8A5C00",
        linewidths=1.5,
        alpha=0.98,
        ax=ax,
    )
    pathway_codes = {pathway: f"P{index + 1}" for index, pathway in enumerate(pathway_nodes)}
    nx.draw_networkx_labels(
        graph,
        positions,
        labels=pathway_codes,
        font_size=8.5,
        font_weight="bold",
        font_color="#3C2A06",
        ax=ax,
    )

    # Full gene names remain in the central core. A white text halo provides
    # contrast without drawing rectangular label boxes that could be mistaken
    # for a different node type.
    if label_genes:
        label_texts = []
        target_x = []
        target_y = []
        for index, gene in enumerate(label_genes):
            node_x, node_y = np.asarray(positions[gene], dtype=float)
            distance = max(float(math.hypot(node_x, node_y)), 1e-9)
            unit_x, unit_y = node_x / distance, node_y / distance
            tangent_x, tangent_y = -unit_y, unit_x
            tangent_shift = ((index % 3) - 1) * 0.018
            label_x = node_x + 0.105 * unit_x + tangent_shift * tangent_x
            label_y = node_y + 0.105 * unit_y + tangent_shift * tangent_y
            if unit_x > 0.18:
                alignment = "left"
            elif unit_x < -0.18:
                alignment = "right"
            else:
                alignment = "center"
            text_artist = ax.text(
                label_x,
                label_y,
                gene,
                ha=alignment,
                va="center",
                fontsize=7.4,
                fontweight="bold",
                color="#111827",
                zorder=7,
            )
            text_artist.set_path_effects([
                path_effects.Stroke(linewidth=3.2, foreground="white"),
                path_effects.Normal(),
            ])
            label_texts.append(text_artist)
            target_x.append(node_x)
            target_y.append(node_y)
        try:
            from adjustText import adjust_text

            adjust_text(
                label_texts,
                target_x=target_x,
                target_y=target_y,
                ax=ax,
                expand=(1.08, 1.15),
                force_text=(0.05, 0.08),
                force_pull=(0.02, 0.02),
                max_move=(12, 12),
                arrowprops={
                    "arrowstyle": "-",
                    "color": "#000000",
                    "linewidth": 1.05,
                    "alpha": 0.98,
                },
            )
        except Exception:
            for text_artist, node_x, node_y in zip(label_texts, target_x, target_y):
                text_x, text_y = text_artist.get_position()
                ax.plot(
                    [node_x, text_x], [node_y, text_y],
                    color="#000000", linewidth=1.05, alpha=0.98, zorder=6,
                )

    ax.set_title(title, fontsize=16, fontweight="bold", pad=18)
    ax.axis("off")
    ax.margins(0.12)

    edge_handles = [
        Line2D(
            [0], [0], color=_dataset_support_color(support, maximum_support),
            lw=0.8 + 0.5 * support,
            label=f"Gene-pathway evidence in {support} dataset(s)",
        )
        for support in sorted(int(value) for value in edges["dataset_support_count"].unique())
    ]
    node_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#B25B5B", markeredgecolor="white", markersize=8, label="Gene"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor="#F2B447", markeredgecolor="#8A5C00", markersize=9, label="Pathway"),
    ]
    legend = ax.legend(
        handles=node_handles + edge_handles,
        loc="upper left",
        bbox_to_anchor=(1.005, 0.98),
        frameon=False,
        fontsize=8.5,
        title="Network encoding",
        title_fontsize=9.5,
    )
    ax.add_artist(legend)

    mapping_lines = []
    for pathway in pathway_nodes:
        wrapped = textwrap.wrap(pathway, width=34) or [pathway]
        mapping_lines.append(f"{pathway_codes[pathway]}  {wrapped[0]}")
        mapping_lines.extend(f"    {part}" for part in wrapped[1:])
    ax.text(
        1.01,
        0.69,
        "Pathway key\n" + "\n".join(mapping_lines),
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7.4,
        linespacing=1.22,
        color="#27313D",
        bbox={
            "boxstyle": "round,pad=0.45",
            "facecolor": "#F8FAFC",
            "edgecolor": "#D8E1EA",
            "alpha": 0.98,
        },
    )

    if gene_codes:
        gene_key_lines = []
        for gene in label_genes:
            row = node_table.loc[gene]
            gene_key_lines.append(
                f"{gene_codes[gene]}  {gene}  "
                f"({int(row['pathway_degree'])} pathways; "
                f"{int(row['dataset_support_count'])} datasets)"
            )
        ax.text(
            1.01,
            0.235,
            f"Top {len(label_genes)} key genes\n" + "\n".join(gene_key_lines),
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=6.9,
            linespacing=1.20,
            color="#27313D",
            bbox={
                "boxstyle": "round,pad=0.45",
                "facecolor": "#F8FAFC",
                "edgecolor": "#D8E1EA",
                "alpha": 0.98,
            },
        )

    colorbar_ax = fig.add_axes([0.805, 0.075, 0.16, 0.018])
    colorbar = fig.colorbar(
        plt.cm.ScalarMappable(norm=norm, cmap=cmap),
        cax=colorbar_ax,
        orientation="horizontal",
    )
    colorbar.set_label("Mean gene log2FC across supporting datasets", fontsize=8.5)
    colorbar.ax.tick_params(labelsize=7.5)
    colorbar.outline.set_visible(False)

    fig.text(
        0.39,
        0.018,
        "Edges represent retained gene–pathway membership or leading-edge enrichment evidence. "
        "All nodes and edges are retained in the exported tables; only priority gene labels are shown. "
        "See the selection-audit table for the exact filtering rule.",
        ha="center",
        va="bottom",
        fontsize=8,
        color="#4A5568",
    )
    fig.subplots_adjust(left=0.025, right=0.78, top=0.93, bottom=0.055)

    fig._gene_pathway_dataset_edges = edges
    fig._gene_pathway_nodes = nodes
    fig._gene_pathway_top_genes = pd.DataFrame([
        {
            "rank": rank,
            "gene": gene,
            "dataset_support_count": int(
                node_table.loc[gene, "dataset_support_count"]
            ),
            "pathway_degree": int(node_table.loc[gene, "pathway_degree"]),
            "mean_log2fc": pd.to_numeric(
                node_table.loc[gene, "mean_log2fc"], errors="coerce"
            ),
            "ranking_rule": (
                "dataset_support_count desc; pathway_degree desc; "
                "abs(mean_log2fc) desc"
            ),
        }
        for rank, gene in enumerate(label_genes, start=1)
    ])
    return fig


def plot_network(
    edges: pd.DataFrame,
    nodes: pd.DataFrame,
    output_dir: str,
    max_gene_labels: int,
    title: str,
) -> dict[str, str]:
    fig = create_network_figure(
        edges,
        nodes,
        max_gene_labels=max_gene_labels,
        title=title,
    )

    outputs = {}
    for extension, dpi in (("png", 450), ("pdf", 300), ("svg", 300)):
        path = os.path.join(output_dir, f"gene_pathway_interaction_network.{extension}")
        fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=0.28, facecolor="white")
        outputs[extension] = path
    plt.close(fig)
    return outputs


def _write_summary(
    path: str,
    evidence: pd.DataFrame,
    edges: pd.DataFrame,
    nodes: pd.DataFrame,
    audit: pd.DataFrame,
    fdr_threshold: float,
) -> None:
    pathway_count = int((nodes["node_type"] == "KEGG pathway").sum())
    gene_count = int((nodes["node_type"] == "Gene").sum())
    lines = [
        "Gene–Pathway Interaction Network",
        "",
        f"Pathways retained: {pathway_count}",
        f"Significant leading-edge genes retained: {gene_count}",
        f"Unique gene–pathway edges: {len(edges)}",
        f"Dataset-specific evidence rows: {len(evidence)}",
        f"FDR threshold: < {fdr_threshold}",
        "",
        "Selection rule:",
        "1. Retain pathways from the supplied multi-dataset intersection matrix.",
        "2. Require each retained pathway to be significant in at least two datasets.",
        "3. Within each dataset, keep GSEA leading-edge genes only for significant pathways.",
        "4. Keep a gene only when its differential-analysis padj/FDR is also below the threshold in that dataset.",
        "5. Rank central genes by dataset support first, then pathway degree, then absolute mean log2FC.",
        "",
        "The network is functional co-membership evidence, not a physical protein–protein interaction network.",
    ]
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pathway-matrix", required=True)
    parser.add_argument(
        "--dataset",
        action="append",
        nargs=3,
        metavar=("LABEL", "GSEA_CSV", "DE_CSV"),
        required=True,
    )
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--fdr-threshold", type=float, default=0.05)
    parser.add_argument("--max-gene-labels", type=int, default=10)
    parser.add_argument(
        "--title",
        default="Significant Gene–KEGG Pathway Interaction Network",
    )
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    evidence, edges, nodes, audit = build_tables(
        args.pathway_matrix,
        [tuple(item) for item in args.dataset],
        args.fdr_threshold,
    )

    table_paths = {
        "dataset_evidence": os.path.join(args.output_dir, "gene_pathway_dataset_evidence.csv"),
        "edges": os.path.join(args.output_dir, "gene_pathway_edges.csv"),
        "nodes": os.path.join(args.output_dir, "gene_pathway_nodes.csv"),
        "audit": os.path.join(args.output_dir, "pathway_gene_selection_audit.csv"),
    }
    evidence.to_csv(table_paths["dataset_evidence"], index=False, encoding="utf-8-sig")
    edges.to_csv(table_paths["edges"], index=False, encoding="utf-8-sig")
    nodes.to_csv(table_paths["nodes"], index=False, encoding="utf-8-sig")
    audit.to_csv(table_paths["audit"], index=False, encoding="utf-8-sig")
    figures = plot_network(
        edges,
        nodes,
        args.output_dir,
        args.max_gene_labels,
        args.title,
    )
    summary_path = os.path.join(args.output_dir, "README.txt")
    _write_summary(
        summary_path,
        evidence,
        edges,
        nodes,
        audit,
        args.fdr_threshold,
    )

    print(f"pathways={(nodes['node_type'] == 'KEGG pathway').sum()}")
    print(f"genes={(nodes['node_type'] == 'Gene').sum()}")
    print(f"edges={len(edges)}")
    print(f"dataset_evidence_rows={len(evidence)}")
    print(f"output_dir={os.path.abspath(args.output_dir)}")
    for name, path in {**table_paths, **figures, "summary": summary_path}.items():
        print(f"{name}={path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
