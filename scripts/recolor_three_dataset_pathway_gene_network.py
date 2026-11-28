#!/usr/bin/env python
"""Re-render the validated pathway-gene network with seven dataset-signature colors.

The layout and annotation hierarchy follow the original AMORA network figure. Gene
nodes and gene-pathway edges are recolored by the exact dataset support signature:
three single datasets, three pairwise intersections, and the three-way intersection.
"""

from __future__ import annotations

import argparse
from itertools import combinations
import json
import math
import sys
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import to_hex, to_rgb
import networkx as nx
import numpy as np
import pandas as pd


SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

try:
    # Package import used by the frozen AMORA executable.
    from .build_gene_pathway_interaction_network import _network_layout
except ImportError:  # Direct ``python scripts/recolor_*.py`` execution.
    from build_gene_pathway_interaction_network import _network_layout


DATASET_ORDER = ("31210", "CPTAC", "TCGA")
SIGNATURE_STYLES = (
    (("31210",), "#F66F69", "31210 only", "R246 G111 B105"),
    (("CPTAC",), "#FEB3AE", "CPTAC-trans only", "R254 G179 B174"),
    (("TCGA",), "#1597A5", "TCGA only", "R021 G151 B165"),
    (("31210", "CPTAC"), "#0E606B", "31210 ∩ CPTAC-trans", "R014 G096 B107"),
    (("31210", "TCGA"), "#FFC24B", "31210 ∩ TCGA", "R255 G194 B075"),
    (("CPTAC", "TCGA"), "#FF9E02", "CPTAC-trans ∩ TCGA", "R255 G158 B002"),
    (
        ("31210", "CPTAC", "TCGA"),
        "#FA8600",
        "31210 ∩ CPTAC-trans ∩ TCGA",
        "R250 G134 B000",
    ),
)
COLOR_BY_SIGNATURE = {signature: color for signature, color, _, _ in SIGNATURE_STYLES}
LABEL_BY_SIGNATURE = {signature: label for signature, _, label, _ in SIGNATURE_STYLES}
RGB_BY_SIGNATURE = {signature: rgb for signature, _, _, rgb in SIGNATURE_STYLES}


def signature_styles_for_datasets(
    dataset_order: tuple[str, ...] | list[str],
    observed_signatures: set[tuple[str, ...]] | None = None,
) -> tuple[tuple[tuple[str, ...], str, str, str], ...]:
    """Return one distinct color for every exact dataset-membership signature."""
    dataset_order = tuple(str(value).strip() for value in dataset_order if str(value).strip())
    if not dataset_order or len(set(dataset_order)) != len(dataset_order):
        raise ValueError("dataset_order must contain unique non-empty labels.")
    if dataset_order == DATASET_ORDER:
        return SIGNATURE_STYLES

    if len(dataset_order) <= 3:
        signatures = [
            signature
            for size in range(1, len(dataset_order) + 1)
            for signature in combinations(dataset_order, size)
        ]
        if len(dataset_order) == 1:
            color_slots = [0]
        elif len(dataset_order) == 2:
            color_slots = [0, 1, 3]
        else:
            color_slots = list(range(7))
        color_values = [
            (SIGNATURE_STYLES[index][1], SIGNATURE_STYLES[index][3])
            for index in color_slots
        ]
    else:
        position = {label: index for index, label in enumerate(dataset_order)}
        signatures = sorted(
            observed_signatures or set(),
            key=lambda signature: (
                len(signature),
                tuple(position[label] for label in signature),
            ),
        )
        if not signatures:
            raise ValueError("No dataset signatures were observed in the network tables.")
        cmap = plt.get_cmap("turbo")
        color_values = []
        for index in range(len(signatures)):
            fraction = (index + 0.5) / len(signatures)
            color = to_hex(cmap(fraction), keep_alpha=False).upper()
            rgb_values = tuple(round(channel * 255) for channel in to_rgb(color))
            color_values.append(
                (color, "R{:03d} G{:03d} B{:03d}".format(*rgb_values))
            )

    return tuple(
        (
            signature,
            color,
            f"{' ∩ '.join(signature)} only" if len(signature) == 1 else " ∩ ".join(signature),
            rgb,
        )
        for signature, (color, rgb) in zip(signatures, color_values)
    )


def canonical_signature(
    value: object, dataset_order: tuple[str, ...] | list[str] = DATASET_ORDER
) -> tuple[str, ...]:
    """Normalize a semicolon-delimited support signature to the fixed dataset order."""
    dataset_order = tuple(dataset_order)
    tokens = {part.strip() for part in str(value).split(";") if part.strip()}
    unknown = tokens.difference(dataset_order)
    if unknown:
        raise ValueError(f"Unknown dataset label(s): {sorted(unknown)}")
    signature = tuple(dataset for dataset in dataset_order if dataset in tokens)
    if not signature:
        raise ValueError(f"Unsupported or empty dataset signature: {value!r}")
    return signature


def prepare_tables(
    edges: pd.DataFrame,
    nodes: pd.DataFrame,
    dataset_order: tuple[str, ...] | list[str] = DATASET_ORDER,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Validate network tables and attach canonical seven-set signatures."""
    required_edge_columns = {
        "source",
        "target",
        "dataset_support_count",
        "datasets",
        "weight",
    }
    required_node_columns = {
        "node",
        "node_type",
        "pathway_degree",
        "dataset_support_count",
        "datasets",
        "mean_log2fc",
        "selection_order",
    }
    missing_edges = required_edge_columns.difference(edges.columns)
    missing_nodes = required_node_columns.difference(nodes.columns)
    if missing_edges or missing_nodes:
        raise ValueError(
            f"Missing columns; edge={sorted(missing_edges)}, node={sorted(missing_nodes)}"
        )
    edges = edges.copy()
    nodes = nodes.copy()
    edges["dataset_signature"] = edges["datasets"].map(
        lambda value: canonical_signature(value, dataset_order)
    )
    gene_mask = ~nodes["node_type"].astype(str).str.contains(
        "pathway", case=False, na=False
    )
    nodes.loc[gene_mask, "dataset_signature"] = nodes.loc[
        gene_mask, "datasets"
    ].map(lambda value: canonical_signature(value, dataset_order))
    return edges, nodes


def load_tables(input_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    edges = pd.read_csv(input_dir / "gene_pathway_edges.csv", low_memory=False)
    nodes = pd.read_csv(input_dir / "gene_pathway_nodes.csv", low_memory=False)
    return prepare_tables(edges, nodes)


def build_graph(edges: pd.DataFrame, nodes: pd.DataFrame) -> nx.Graph:
    graph = nx.Graph()
    for _, row in edges.iterrows():
        graph.add_edge(
            str(row["source"]),
            str(row["target"]),
            weight=float(row["weight"]),
            dataset_support_count=int(row["dataset_support_count"]),
            dataset_signature=tuple(row["dataset_signature"]),
        )
    graph.add_nodes_from(nodes["node"].astype(str).tolist())
    return graph


def arrange_positions(
    graph: nx.Graph,
    pathway_nodes: list[str],
    gene_nodes: list[str],
    label_genes: list[str],
) -> dict[str, np.ndarray]:
    """Apply the same deterministic pathway ring and organic key-gene core layout."""
    positions = _network_layout(graph, pathway_nodes)
    key_gene_set = set(label_genes)
    core_radius = 0.205
    ordinary_inner_radius = 0.405
    gene_index = {node: index for index, node in enumerate(gene_nodes)}

    for node in gene_nodes:
        if node in key_gene_set:
            continue
        point = np.asarray(positions[node], dtype=float)
        distance = float(np.linalg.norm(point))
        if distance < ordinary_inner_radius:
            if distance < 1e-9:
                angle = 2.0 * math.pi * gene_index[node] / max(len(gene_nodes), 1)
                direction = np.array([math.cos(angle), math.sin(angle)])
            else:
                direction = point / distance
            positions[node] = direction * ordinary_inner_radius

    if label_genes:
        key_graph = nx.Graph()
        key_graph.add_nodes_from(label_genes)
        pathway_neighbors = {
            gene: set(graph.neighbors(gene)).intersection(pathway_nodes)
            for gene in label_genes
        }
        for left_index, left_gene in enumerate(label_genes):
            for right_gene in label_genes[left_index + 1 :]:
                shared_count = len(
                    pathway_neighbors[left_gene].intersection(
                        pathway_neighbors[right_gene]
                    )
                )
                if shared_count:
                    key_graph.add_edge(
                        left_gene, right_gene, weight=float(shared_count)
                    )
        organic_positions = nx.spring_layout(
            key_graph,
            seed=73,
            weight="weight",
            k=0.74,
            iterations=450,
            scale=1.0,
        )
        organic_array = np.asarray(
            [organic_positions[gene] for gene in label_genes], dtype=float
        )
        organic_array -= organic_array.mean(axis=0, keepdims=True)
        max_distance = max(
            (float(np.linalg.norm(point)) for point in organic_array), default=1.0
        )
        max_distance = max(max_distance, 1e-9)
        for gene, point in zip(label_genes, organic_array):
            normalized_point = point / max_distance
            positions[gene] = np.array(
                [
                    core_radius * 1.18 * normalized_point[0],
                    core_radius * 0.92 * normalized_point[1],
                ]
            )
    return positions


def ranked_key_genes(
    gene_nodes: list[str], node_table: pd.DataFrame, maximum: int
) -> list[str]:
    def effect_rank(node: str) -> float:
        value = pd.to_numeric(node_table.loc[node, "mean_log2fc"], errors="coerce")
        return abs(float(value)) if np.isfinite(value) else 0.0

    ordered = sorted(
        gene_nodes,
        key=lambda node: (
            float(node_table.loc[node, "dataset_support_count"]),
            float(node_table.loc[node, "pathway_degree"]),
            effect_rank(node),
            node,
        ),
        reverse=True,
    )
    return ordered[: max(0, int(maximum))]


def draw_key_gene_labels(
    ax: plt.Axes,
    positions: dict[str, np.ndarray],
    label_genes: list[str],
) -> None:
    if not label_genes:
        return
    # Keep central labels as real SVG/PDF text. Matplotlib path effects turn
    # glyphs into vector outlines, which prevents editing the gene names as
    # text in Illustrator. Two ordered label columns stay legible for Top 20
    # while preserving the original network and node positions.
    points = {
        gene: np.asarray(positions[gene], dtype=float) for gene in label_genes
    }
    center = np.mean(np.vstack(list(points.values())), axis=0)
    ordered_by_x = sorted(
        label_genes,
        key=lambda gene: (float(points[gene][0]), float(points[gene][1]), gene),
    )
    split_index = (len(ordered_by_x) + 1) // 2
    label_groups = (ordered_by_x[:split_index], ordered_by_x[split_index:])
    label_x_values = (float(center[0]) - 0.47, float(center[0]) + 0.47)

    for side_index, genes in enumerate(label_groups):
        genes = sorted(genes, key=lambda gene: (float(points[gene][1]), gene))
        if not genes:
            continue
        y_slots = np.linspace(
            float(center[1]) - 0.32,
            float(center[1]) + 0.32,
            len(genes),
        )
        label_x = label_x_values[side_index]
        alignment = "right" if side_index == 0 else "left"
        connector_end_x = label_x + (0.012 if side_index == 0 else -0.012)
        for gene, label_y in zip(genes, y_slots):
            node_x, node_y = points[gene]
            ax.plot(
                [node_x, connector_end_x],
                [node_y, label_y],
                color="#000000",
                linewidth=0.72,
                alpha=0.88,
                zorder=6,
            )
            ax.text(
                label_x,
                label_y,
                gene,
                ha=alignment,
                va="center",
                fontsize=7.4,
                fontfamily="Arial",
                fontweight="bold",
                color="#111827",
                zorder=7,
            )


def render_network(
    edges: pd.DataFrame,
    nodes: pd.DataFrame,
    max_gene_labels: int,
    pathway_color: str = "#D5D9DF",
    pathway_outline: str = "#58616B",
    title: str | None = None,
    dataset_order: tuple[str, ...] | list[str] = DATASET_ORDER,
) -> tuple[plt.Figure, pd.DataFrame]:
    matplotlib.rcParams.update(
        {
            "font.family": "Arial",
            "font.sans-serif": ["Arial"],
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    dataset_order = tuple(dataset_order)
    observed_signatures = {
        tuple(value) for value in edges["dataset_signature"].tolist()
    }
    signature_styles = signature_styles_for_datasets(
        dataset_order, observed_signatures=observed_signatures
    )
    color_by_signature = {
        signature: color for signature, color, _, _ in signature_styles
    }
    graph = build_graph(edges, nodes)
    node_table = nodes.set_index("node", drop=False)
    pathway_nodes = node_table.loc[
        node_table["node_type"].astype(str).str.contains(
            "pathway", case=False, na=False
        ),
        "node",
    ].astype(str).tolist()
    pathway_nodes = sorted(
        pathway_nodes,
        key=lambda node: int(node_table.loc[node].get("selection_order", 9999)),
    )
    pathway_set = set(pathway_nodes)
    gene_nodes = [node for node in graph.nodes() if node not in pathway_set]
    label_genes = ranked_key_genes(gene_nodes, node_table, max_gene_labels)
    gene_codes = {gene: f"G{index + 1}" for index, gene in enumerate(label_genes)}
    positions = arrange_positions(graph, pathway_nodes, gene_nodes, label_genes)

    fig, ax = plt.subplots(figsize=(16.8, 11.8))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("#FBFCFE")

    for signature, color, _, _ in signature_styles:
        edgelist = [
            (u, v)
            for u, v, data in graph.edges(data=True)
            if tuple(data["dataset_signature"]) == signature
        ]
        if not edgelist:
            continue
        support = len(signature)
        nx.draw_networkx_edges(
            graph,
            positions,
            edgelist=edgelist,
            width=0.45 + 0.38 * support,
            edge_color=color,
            alpha=0.72,
            ax=ax,
        )

    gene_colors = [
        color_by_signature[tuple(node_table.loc[node, "dataset_signature"])]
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
        alpha=0.96,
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
        node_color=pathway_color,
        node_size=pathway_sizes,
        node_shape="s",
        edgecolors=pathway_outline,
        linewidths=1.5,
        alpha=0.98,
        ax=ax,
    )
    pathway_codes = {
        pathway: f"P{index + 1}" for index, pathway in enumerate(pathway_nodes)
    }
    nx.draw_networkx_labels(
        graph,
        positions,
        labels=pathway_codes,
        font_size=8.5,
        font_weight="bold",
        font_family="Arial",
        font_color="#263238",
        ax=ax,
    )
    draw_key_gene_labels(ax, positions, label_genes)

    title_text = title or "Three-Dataset Common KEGG Pathway–Gene Network"
    if "Colored by Dataset Membership and Intersections" not in title_text:
        title_text += "\nColored by Dataset Membership and Intersections"
    ax.set_title(
        title_text,
        fontsize=16,
        fontfamily="Arial",
        fontweight="bold",
        pad=18,
    )
    ax.axis("off")
    ax.margins(0.12)

    gene_counts = {
        signature: sum(
            tuple(node_table.loc[node, "dataset_signature"]) == signature
            for node in gene_nodes
        )
        for signature in color_by_signature
    }
    edge_counts = edges["dataset_signature"].value_counts().to_dict()
    type_handles = [
        Line2D(
            [0],
            [0],
            marker="s",
            color="none",
            markerfacecolor=pathway_color,
            markeredgecolor=pathway_outline,
            markersize=9,
            label=(
                "Three-way common pathway"
                if len(dataset_order) == 3 else "Common pathway"
            ),
        ),
    ]
    type_legend = ax.legend(
        handles=type_handles,
        loc="upper left",
        bbox_to_anchor=(1.005, 0.985),
        frameon=False,
        fontsize=8.2,
        title="Node type",
        title_fontsize=9.2,
    )
    ax.add_artist(type_legend)

    concise_legend_labels = (
        {
            ("31210",): "31210 only",
            ("CPTAC",): "CPTAC-trans only",
            ("TCGA",): "TCGA only",
            ("31210", "CPTAC"): "31210 ∩ CPTAC-trans",
            ("31210", "TCGA"): "31210 ∩ TCGA",
            ("CPTAC", "TCGA"): "CPTAC-trans ∩ TCGA",
            ("31210", "CPTAC", "TCGA"): "All three datasets",
        }
        if dataset_order == DATASET_ORDER
        else {signature: label for signature, _, label, _ in signature_styles}
    )
    signature_handles = []
    for signature, color, label, _ in signature_styles:
        signature_handles.append(
            Line2D(
                [0],
                [0],
                marker="o",
                color=color,
                markerfacecolor=color,
                markeredgecolor="white",
                linewidth=1.6,
                markersize=7,
                label=concise_legend_labels[signature],
            )
        )
    signature_legend = ax.legend(
        handles=signature_handles,
        loc="upper left",
        bbox_to_anchor=(0.985, 0.885),
        frameon=False,
        fontsize=7.6,
        title="Dataset set / intersection",
        title_fontsize=9.2,
        handlelength=2.0,
        labelspacing=0.62,
    )
    ax.add_artist(signature_legend)

    mapping_lines = []
    for pathway in pathway_nodes:
        wrapped = textwrap.wrap(pathway, width=34) or [pathway]
        mapping_lines.append(f"{pathway_codes[pathway]}  {wrapped[0]}")
        mapping_lines.extend(f"    {part}" for part in wrapped[1:])
    ax.text(
        1.01,
        0.59,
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
            0.245,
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

    footer_text = (
        "Gene nodes and gene–pathway edges use the exact color of their dataset-support "
        "signature. Pathways are significant in all three datasets. Functional membership "
        "or leading-edge evidence is shown; this is not a physical PPI network."
        if dataset_order == DATASET_ORDER
        else
        "Gene nodes and gene–pathway edges use the exact color of their dataset-support "
        "signature. Pathways are retained by the supplied selection rule. Functional membership "
        "or leading-edge evidence is shown; this is not a physical PPI network."
    )
    fig.text(
        0.39,
        0.018,
        footer_text,
        ha="center",
        va="bottom",
        fontsize=8,
        color="#4A5568",
    )
    fig.subplots_adjust(left=0.025, right=0.75, top=0.91, bottom=0.055)

    color_rows = []
    for order, (signature, color, label, rgb) in enumerate(signature_styles, start=1):
        color_rows.append(
            {
                "order": order,
                "signature": ";".join(signature),
                "label": label,
                "hex": color,
                "rgb": rgb,
                "gene_count": gene_counts[signature],
                "edge_count": int(edge_counts.get(signature, 0)),
            }
        )
    color_key = pd.DataFrame(color_rows)
    fig._gene_pathway_top_genes = pd.DataFrame(
        [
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
        ]
    )
    fig._gene_pathway_dataset_intersection_color_key = color_key
    fig._gene_pathway_7color_metadata = {
        "dataset_order": list(dataset_order),
        "signature_count": len(color_key),
        "pathway_fill": pathway_color,
        "pathway_outline": pathway_outline,
        "signature_hex": [color for _, color, _, _ in signature_styles],
        "signature_rgb": [rgb for _, _, _, rgb in signature_styles],
    }
    return fig, color_key


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--max-gene-labels", type=int, default=15)
    args = parser.parse_args()

    matplotlib.rcParams.update(
        {
            "font.family": "Arial",
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    edges, nodes = load_tables(args.input_dir)
    observed_node_signatures = set(
        nodes.loc[
            nodes["node_type"].astype(str).eq("Gene"), "dataset_signature"
        ].tolist()
    )
    observed_edge_signatures = set(edges["dataset_signature"].tolist())
    expected_signatures = set(COLOR_BY_SIGNATURE)
    if observed_node_signatures != expected_signatures:
        raise ValueError(
            "Gene-node signatures do not cover the seven expected combinations: "
            f"observed={sorted(observed_node_signatures)}"
        )
    if observed_edge_signatures != expected_signatures:
        raise ValueError(
            "Edge signatures do not cover the seven expected combinations: "
            f"observed={sorted(observed_edge_signatures)}"
        )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    fig, color_key = render_network(edges, nodes, args.max_gene_labels)
    output_base = args.output_dir / "pathway_gene_interaction_network_7color"
    output_paths = {}
    for suffix, dpi in (("png", 450), ("pdf", 300), ("svg", 300)):
        path = output_base.with_suffix(f".{suffix}")
        fig.savefig(
            path,
            dpi=dpi,
            bbox_inches="tight",
            pad_inches=0.28,
            facecolor="white",
        )
        output_paths[suffix] = str(path.resolve())
    plt.close(fig)

    color_key_path = args.output_dir / "dataset_intersection_color_key.csv"
    color_key.to_csv(color_key_path, index=False, encoding="utf-8-sig")
    manifest = {
        "input_dir": str(args.input_dir.resolve()),
        "outputs": output_paths,
        "color_key": str(color_key_path.resolve()),
        "dataset_order": list(DATASET_ORDER),
        "signature_count": int(len(color_key)),
        "pathway_fill": "#D5D9DF",
        "pathway_outline": "#58616B",
        "generic_gene_legend": False,
        "gene_count": int((nodes["node_type"] == "Gene").sum()),
        "pathway_count": int(
            nodes["node_type"].astype(str).str.contains("pathway", case=False).sum()
        ),
        "edge_count": int(len(edges)),
        "svg_text_mode": "editable text (svg.fonttype=none)",
        "pdf_font_mode": "TrueType (pdf.fonttype=42)",
    }
    manifest_path = args.output_dir / "render_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    print(f"output_dir={args.output_dir.resolve()}")
    print(f"signatures={len(color_key)}")
    print(f"genes={manifest['gene_count']}")
    print(f"pathways={manifest['pathway_count']}")
    print(f"edges={manifest['edge_count']}")
    for suffix, path in output_paths.items():
        print(f"{suffix}={path}")
    print(f"color_key={color_key_path.resolve()}")
    print(f"manifest={manifest_path.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
