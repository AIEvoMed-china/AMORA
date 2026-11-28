"""Deterministic publication-style renderers exposed through the AMORA Agent.

These renderers consume plot-ready audit tables.  They intentionally keep the
statistics already recorded in those tables and only perform deterministic
layout, filtering, labelling, and (where documented) display clustering.
"""

from __future__ import annotations

import math
import re
from collections import Counter

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

try:
    from scipy.cluster.hierarchy import dendrogram, linkage
    from scipy.stats import spearmanr
except Exception:  # pragma: no cover - AMORA distributions normally include scipy
    dendrogram = linkage = spearmanr = None


SPECIALIZED_PLOT_NAMES = (
    "multiomics_pathway_state_marker_matrix",
    "multiomics_state_trajectory",
    "protein_acetylation_logfc_scatter_male",
    "protein_acetylation_logfc_scatter_female",
    "protein_acetylation_logfc_scatter_sex_panels",
    "sirt3_sirt4_timecourse_with_significance",
    "nad_nadh_ratio_timecourse",
    "common_direction_metabolome_transcriptome_scatter",
    "common_direction_proteome_acetylome_scatter",
    "common_direction_pathway_scatter",
    "ptmsea_enrichment_bubble_matrix",
    "multi_tissue_differential_gene_upset",
    "assay_tissue_differential_analyte_matrix",
)

# Canonical tool indices describe the chart's reusable analytical function. Paper
# panel numbers belong in provenance metadata, not in Agent routing keys.
SPECIALIZED_PLOT_ALIASES = {name: name for name in SPECIALIZED_PLOT_NAMES}

SPECIALIZED_SECONDARY_LABELS = {
    "multiomics_pathway_state_marker_matrix": "a table containing the selected pathway names in term_name",
    "protein_acetylation_logfc_scatter_sex_panels": "the female paired-site table (male is the primary table)",
}

ARIAL_RC = {
    "font.family": "Arial",
    "font.sans-serif": ["Arial"],
    "font.size": 8,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
}


def publication_plot_name(value: object) -> str | None:
    token = str(value or "").strip().casefold().replace("-", "_").replace(" ", "_")
    token = re.sub(r"_+", "_", token)
    return SPECIALIZED_PLOT_ALIASES.get(token)


def publication_secondary_label(plot_name: str) -> str | None:
    return SPECIALIZED_SECONDARY_LABELS.get(str(plot_name or ""))


def publication_plot_names() -> tuple[str, ...]:
    return SPECIALIZED_PLOT_NAMES


def _require_columns(frame: pd.DataFrame, columns: list[str], label: str) -> None:
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise ValueError(f"{label} is missing required columns: {', '.join(missing)}")


def _attach_tables(figure: plt.Figure, **tables: pd.DataFrame) -> plt.Figure:
    figure._g2d_publication_tables = {
        name: table.copy() for name, table in tables.items() if table is not None
    }
    return figure


def _state_group(state: str) -> str:
    state = str(state or "").strip()
    if re.fullmatch(r"F(?:1|-1)_M0", state):
        return "female-specific"
    if re.fullmatch(r"F0_M(?:1|-1)", state):
        return "male-specific"
    return "sex-consistent"


def _state_marker(state: str) -> str:
    return "v" if "-1" in str(state) else "^"


def _scatter_area(size_mm: float) -> float:
    return (size_mm * 72.0 / 25.4) ** 2


def _plot_pathway_state_marker_matrix(primary: pd.DataFrame, secondary: pd.DataFrame, title: str | None) -> plt.Figure:
    _require_columns(primary, ["pathway_name", "omics", "state"], "Pathway-state marker primary table")
    _require_columns(secondary, ["term_name"], "Selected-pathway order table")
    pathways = sorted(
        secondary["term_name"].dropna().astype(str).str.strip().loc[lambda values: values.ne("")].unique(),
        key=str.casefold,
    )
    if not pathways:
        raise ValueError("Selected-pathway order table contains no non-empty term_name values.")
    omics_order = ("transcriptome", "proteome", "acetylome")
    colors = {"sex-consistent": "#000000", "female-specific": "#F564E3", "male-specific": "#619CFF"}
    sizes = {"sex-consistent": 4.0, "female-specific": 3.0, "male-specific": 1.5}
    figure, axis = plt.subplots(figsize=(5.8, 8.0))
    ymap = {name: index for index, name in enumerate(pathways)}
    xmap = {name: index for index, name in enumerate(omics_order)}
    frame = primary.copy()
    frame["omics"] = frame["omics"].astype(str).str.strip().str.casefold()
    frame["pathway_name"] = frame["pathway_name"].astype(str).str.strip()
    frame["state"] = frame["state"].astype(str).str.strip()
    for (omics, pathway), group in frame.groupby(["omics", "pathway_name"], sort=False):
        if omics not in xmap or pathway not in ymap:
            continue
        rows = group.drop_duplicates(["state"]).copy()
        rows["plot_group"] = rows["state"].map(_state_group)
        rows["draw_order"] = rows["plot_group"].map(
            {"sex-consistent": 0, "female-specific": 1, "male-specific": 2}
        )
        rows = rows.sort_values(["draw_order", "state"], kind="mergesort")
        for row in rows.itertuples(index=False):
            group_name = row.plot_group
            face = "white" if group_name == "sex-consistent" else colors[group_name]
            axis.scatter(
                xmap[omics], ymap[pathway], marker=_state_marker(row.state),
                s=_scatter_area(sizes[group_name]), facecolors=face,
                edgecolors=colors[group_name], linewidths=0.8,
                zorder=3 + int(row.draw_order),
            )
    axis.set_title(title or "AMORA NODE BH", fontsize=10, pad=7)
    axis.set_xticks(range(3), ["TRNSCRPT", "PROT", "ACETYL"], rotation=90)
    axis.set_yticks(range(len(pathways)), pathways)
    axis.tick_params(axis="x", colors="black", labelsize=8, pad=1)
    axis.tick_params(axis="y", colors="black", labelsize=8)
    axis.set_xlim(-0.55, 2.55)
    axis.set_ylim(len(pathways) - 0.5, -0.5)
    axis.grid(axis="y", color="#D9D9D9", linewidth=0.6)
    axis.set_axisbelow(True)
    for spine in axis.spines.values():
        spine.set_color("black"); spine.set_linewidth(1.0)
    direction_handles = [
        Line2D([], [], marker="^", linestyle="", markerfacecolor="black", markeredgecolor="black", markersize=8.5, label="Up-regulated"),
        Line2D([], [], marker="v", linestyle="", markerfacecolor="black", markeredgecolor="black", markersize=8.5, label="Down-regulated"),
    ]
    group_handles = [
        Line2D([], [], marker="^", linestyle="", markerfacecolor="white", markeredgecolor=colors["sex-consistent"], markersize=11.3, label="sex-consistent"),
        Line2D([], [], marker="^", linestyle="", markerfacecolor=colors["female-specific"], markeredgecolor=colors["female-specific"], markersize=8.5, label="female-specific"),
        Line2D([], [], marker="^", linestyle="", markerfacecolor=colors["male-specific"], markeredgecolor=colors["male-specific"], markersize=4.3, label="male-specific"),
    ]
    figure.legend(handles=direction_handles, loc="upper center", ncol=2, frameon=False,
                  bbox_to_anchor=(0.68, 0.995), columnspacing=1.2, handletextpad=0.5)
    figure.legend(handles=group_handles, loc="upper center", ncol=3, frameon=False,
                  bbox_to_anchor=(0.68, 0.958), columnspacing=0.9, handletextpad=0.35)
    figure.subplots_adjust(left=0.56, right=0.96, bottom=0.12, top=0.88)
    displayed = frame.loc[frame["pathway_name"].isin(pathways) & frame["omics"].isin(omics_order)].copy()
    return _attach_tables(figure, pathway_state_marker_matrix_displayed_markers=displayed)


_TIMES = ("1w", "2w", "4w", "8w")
_STATE_COLS = tuple(f"state_{time}" for time in _TIMES)
_VISIBLE_STATES = ("F1_M0", "F1_M1", "F0_M1", "F0_M0", "F-1_M0", "F-1_M-1", "F0_M-1")
_STATE_LABELS = {
    "F1_M0": "F only up", "F1_M1": "Both up", "F0_M1": "M only up",
    "F0_M0": "No\nchange", "F-1_M0": "F only down",
    "F-1_M-1": "Both down", "F0_M-1": "M only down",
}
_STATE_COLORS = {
    state: ("#e00000" if index < 3 else "#bdbdbd" if index == 3 else "#001cff")
    for index, state in enumerate(_VISIBLE_STATES)
}
_ASSAY_COLORS = {
    "TRNSCRPT": "#5b9bd5", "PROT": "#70ad47", "PHOSPHO": "#ed7d31",
    "ATAC": "#9e6448", "METHYL": "#e58aaa", "UBIQ": "#a6b91a", "ACETYL": "#7030a0",
}


def _plot_multiomics_state_trajectory(primary: pd.DataFrame, title: str | None) -> plt.Figure:
    _require_columns(primary, ["ome", "path", "non_null_path", *_STATE_COLS], "Multi-omics state-trajectory table")
    frame = primary.copy()
    frame["ome"] = frame["ome"].astype(str).str.strip().str.upper()
    frame["path"] = frame["path"].astype(str).str.strip()
    for column in _STATE_COLS:
        frame[column] = frame[column].fillna("").astype(str).str.strip()
    if frame["non_null_path"].dtype != bool:
        frame["non_null_path"] = frame["non_null_path"].astype(str).str.casefold().isin({"true", "1", "yes"})
    path_counts = frame.loc[frame["non_null_path"], "path"].value_counts()
    top_paths = path_counts.head(5).index.tolist()
    if not top_paths:
        raise ValueError("Multi-omics state-trajectory table contains no rows marked non_null_path=true.")
    top = frame.loc[frame["path"].isin(top_paths)].copy()
    y = {state: len(_VISIBLE_STATES) - 1 - index for index, state in enumerate(_VISIBLE_STATES)}
    x = np.arange(len(_TIMES), dtype=float)
    assay_order = [assay for assay in _ASSAY_COLORS if assay in set(top["ome"])]
    offsets = {assay: (index - (len(assay_order) - 1) / 2) * 0.035 for index, assay in enumerate(assay_order)}
    figure, axis = plt.subplots(figsize=(8.2, 4.1))
    root_x, root_y = -0.48, y["F0_M0"]
    for path_rank, path in enumerate(top_paths):
        members = top.loc[top["path"].eq(path)]
        states = [piece.split("_", 1)[1] if "_" in piece else piece for piece in path.split("->")]
        if len(states) != 4 or states[0] not in y:
            continue
        for assay in assay_order:
            count = int(members["ome"].eq(assay).sum())
            if not count:
                continue
            t = np.linspace(0, 1, 80)
            xs = root_x + t * (x[0] - root_x)
            curve = np.sin(np.pi * t) * ((path_rank - 2) * 0.045 + offsets[assay])
            ys = (1 - t) * root_y + t * y[states[0]] + curve
            axis.plot(xs, ys, color=_ASSAY_COLORS[assay], linewidth=0.55 + 0.030 * count,
                      alpha=0.86, solid_capstyle="round", zorder=1)
            for step in range(3):
                if states[step] not in y or states[step + 1] not in y:
                    continue
                xs = np.linspace(x[step], x[step + 1], 80)
                curve = np.sin(np.pi * t) * ((path_rank - 2) * 0.045 + offsets[assay])
                ys = (1 - t) * y[states[step]] + t * y[states[step + 1]] + curve
                axis.plot(xs, ys, color=_ASSAY_COLORS[assay], linewidth=0.55 + 0.030 * count,
                          alpha=0.86, solid_capstyle="round", zorder=1)
    axis.scatter(root_x, root_y, s=18 + 1.15 * len(top), color=_STATE_COLORS["F0_M0"], edgecolor="none", zorder=3)
    node_rows = []
    for time_index, column in enumerate(_STATE_COLS):
        counts = Counter(frame.loc[frame[column].ne(""), column])
        for state in _VISIBLE_STATES:
            count = int(counts.get(state, 0))
            if count:
                axis.scatter(time_index, y[state], s=18 + 1.15 * count,
                             color=_STATE_COLORS[state], edgecolor="none", zorder=3)
                node_rows.append({"timepoint": _TIMES[time_index], "state": state, "analyte_count": count})
    axis.set_xlim(-0.65, 3.38); axis.set_ylim(-0.55, 6.6)
    axis.set_xticks(x, _TIMES); axis.xaxis.tick_top(); axis.tick_params(axis="x", length=0, labelsize=9, pad=2)
    axis.set_yticks([y[state] for state in _VISIBLE_STATES], [_STATE_LABELS[state] for state in _VISIBLE_STATES])
    axis.tick_params(axis="y", length=0, labelsize=8, pad=6)
    for spine in axis.spines.values(): spine.set_visible(False)
    axis.set_title(title or "Top 5 graphical clustering results in liver — current AMORA", fontsize=12, pad=20)
    assay_handles = [Line2D([0], [0], color=color, lw=5, label=assay)
                     for assay, color in _ASSAY_COLORS.items() if assay in set(frame["ome"])]
    axis.text(1.02, 1.02, "Analytes", transform=axis.transAxes, fontsize=8, ha="left", va="bottom", clip_on=False)
    for count, y_center in zip((100, 300, 500), (0.92, 0.78, 0.64)):
        axis.scatter(1.08, y_center, s=18 + 1.15 * count, color="black", transform=axis.transAxes, clip_on=False, zorder=5)
        axis.text(1.16, y_center, str(count), transform=axis.transAxes, fontsize=7, ha="left", va="center", clip_on=False)
    axis.legend(handles=assay_handles, title="Assay", frameon=False, fontsize=7, title_fontsize=8,
                loc="upper left", bbox_to_anchor=(1.00, 0.51), labelspacing=0.35, handlelength=0.9)
    figure.subplots_adjust(left=0.17, right=0.78, top=0.80, bottom=0.08)
    path_summary = path_counts.rename_axis("path").reset_index(name="analyte_count")
    path_summary.insert(0, "rank", np.arange(1, len(path_summary) + 1))
    return _attach_tables(
        figure,
        multiomics_state_trajectory_path_ranking=path_summary,
        multiomics_state_trajectory_node_counts=pd.DataFrame(node_rows),
    )


def _draw_protein_acetyl_panel(axis: plt.Axes, pairs: pd.DataFrame, sex: str, panel: str) -> None:
    _require_columns(pairs, ["protein_class", "protein_log2fc", "acetyl_log2fc"], f"{sex.capitalize()} protein-acetylation paired-site table")
    table = pairs.copy()
    table["protein_log2fc"] = pd.to_numeric(table["protein_log2fc"], errors="coerce")
    table["acetyl_log2fc"] = pd.to_numeric(table["acetyl_log2fc"], errors="coerce")
    table = table.dropna(subset=["protein_log2fc", "acetyl_log2fc"])
    colors = {"other": "#CFCFCF", "MitoCarta": "#EE6A87"}
    for protein_class in ("other", "MitoCarta"):
        subset = table.loc[table["protein_class"].astype(str).str.casefold().eq(protein_class.casefold())]
        axis.scatter(subset["protein_log2fc"], subset["acetyl_log2fc"],
                     s=8 if protein_class == "other" else 10, c=colors[protein_class],
                     alpha=0.42 if protein_class == "other" else 0.58,
                     edgecolors="none", rasterized=True, zorder=2 if protein_class == "other" else 3)
    if sex == "male":
        lower, upper, ticks = -6.5, 6.5, [-6, -3, 0, 3, 6]
    else:
        lower, upper, ticks = -5.0, 5.0, [-5, -2.5, 0, 2.5, 5]
    axis.plot([lower, upper], [lower, upper], linestyle=(0, (4, 3)), color="black", linewidth=1.0)
    axis.set(xlim=(lower, upper), ylim=(lower, upper), xticks=ticks, yticks=ticks,
             xlabel="PROT logFC", ylabel="ACETYL logFC")
    axis.set_aspect("equal", adjustable="box")
    axis.grid(True, color="#dddddd", linewidth=0.6); axis.set_axisbelow(True)
    axis.set_title(f"{panel}  {sex.capitalize()} LIVER (8w)", loc="left", fontsize=10)
    for spine in axis.spines.values(): spine.set_linewidth(0.8)


def _protein_acetyl_handles() -> list[Line2D]:
    return [
        Line2D([0], [0], marker="o", linestyle="", markersize=5, color="#EE6A87", label="MitoCarta proteins"),
        Line2D([0], [0], marker="o", linestyle="", markersize=5, color="#CFCFCF", label="Other proteins"),
    ]


def _plot_protein_acetylation_logfc_scatter(primary: pd.DataFrame, secondary: pd.DataFrame | None, mode: str) -> plt.Figure:
    if mode == "combined":
        if secondary is None:
            raise ValueError("The sex-panel protein-acetylation scatter requires the female paired-site table as secondary_file.")
        figure, axes = plt.subplots(1, 2, figsize=(6.45, 3.2))
        _draw_protein_acetyl_panel(axes[0], primary, "male", "B")
        _draw_protein_acetyl_panel(axes[1], secondary, "female", "C")
        figure.legend(handles=_protein_acetyl_handles(), frameon=False, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.01))
        figure.subplots_adjust(left=0.09, right=0.98, top=0.9, bottom=0.18, wspace=0.3)
        return _attach_tables(
            figure,
            protein_acetylation_logfc_scatter_male_displayed_sites=primary,
            protein_acetylation_logfc_scatter_female_displayed_sites=secondary,
        )
    sex, panel = ("male", "B") if mode == "male" else ("female", "C")
    figure, axis = plt.subplots(figsize=(3.25, 3.1))
    _draw_protein_acetyl_panel(axis, primary, sex, panel)
    axis.legend(handles=_protein_acetyl_handles(), frameon=False, loc="upper left", fontsize=7, handletextpad=0.3)
    figure.tight_layout(pad=0.7)
    return _attach_tables(figure, **{f"protein_acetylation_logfc_scatter_{sex}_displayed_sites": primary})


def _plot_sirt3_sirt4_timecourse(primary: pd.DataFrame, title: str | None) -> plt.Figure:
    required = ["gene", "sex", "timepoint", "mean_log2_change", "se", "significance"]
    _require_columns(primary, required, "Sirt3/Sirt4 time-course summary table")
    table = primary.copy()
    table["mean_log2_change"] = pd.to_numeric(table["mean_log2_change"], errors="coerce")
    table["se"] = pd.to_numeric(table["se"], errors="coerce").fillna(0)
    x_order = ["SED", "1w", "2w", "4w", "8w"]
    figure, axis = plt.subplots(figsize=(6.4, 4.2))
    colors = {"Sirt3": "#1b9e77", "Sirt4": "#d95f02"}
    markers = {"Female": "o", "Male": "^"}
    x = np.arange(len(x_order))
    for gene in ("Sirt3", "Sirt4"):
        for sex in ("Male", "Female"):
            subset = table.loc[
                table["gene"].astype(str).str.casefold().eq(gene.casefold())
                & table["sex"].astype(str).str.casefold().eq(sex.casefold())
            ].set_index("timepoint").reindex(x_order).reset_index()
            axis.errorbar(x, subset["mean_log2_change"], yerr=subset["se"], color=colors[gene],
                          marker=markers[sex], linewidth=1.6, markersize=5.0, capsize=2.5,
                          label=f"{gene} | {sex}")
            for index, row in subset.iterrows():
                raw_stars = row.get("significance", "")
                stars = "" if pd.isna(raw_stars) else str(raw_stars).strip()
                if stars and stars.casefold() != "nan" and np.isfinite(row["mean_log2_change"]):
                    axis.text(x[index], float(row["mean_log2_change"]) + float(row["se"]) + 0.012,
                              stars, ha="center", va="bottom", color=colors[gene], fontsize=9,
                              fontweight="bold", clip_on=False, zorder=6)
    axis.axhline(0, color="#777777", linewidth=0.8)
    axis.set_xticks(x, x_order); axis.set_xlabel("Training time point", fontsize=9)
    axis.set_ylabel("Protein log2FC vs SED", fontsize=9)
    axis.set_title(title or "Sirt3 and Sirt4 protein abundance time course", fontsize=11, pad=8)
    axis.tick_params(axis="both", labelsize=8); axis.grid(True, axis="y", color="#E8EDF3", linewidth=0.8)
    axis.legend(frameon=False, ncol=2, fontsize=7.5, loc="upper left")
    axis.text(0.99, 0.02, "* p<0.05, ** p<0.01, *** p<0.001 (AMORA DA p-value)",
              transform=axis.transAxes, ha="right", va="bottom", fontsize=7, color="#555555")
    starred = table.loc[table["significance"].fillna("").astype(str).str.strip().ne("")]
    if not starred.empty:
        upper = float((starred["mean_log2_change"] + starred["se"] + 0.035).max())
        current = axis.get_ylim(); axis.set_ylim(current[0], max(current[1], upper))
    figure.tight_layout(pad=0.8)
    return _attach_tables(
        figure,
        sirt3_sirt4_timecourse_displayed_summary=table,
        sirt3_sirt4_timecourse_significant_points=starred,
    )


def _plot_nad_nadh_ratio_timecourse(primary: pd.DataFrame, title: str | None) -> plt.Figure:
    _require_columns(primary, ["sex", "group", "mean", "sd"], "NAD+/NADH ratio time-course summary table")
    table = primary.copy()
    time_order = ["control", "1w", "2w", "4w", "8w"]
    figure, axis = plt.subplots(figsize=(7.2, 4.2), dpi=180)
    x = np.arange(len(time_order))
    styles = {
        "male": {"label": "Males", "color": "#4472C4"},
        "female": {"label": "Females", "color": "#D77AD7"},
    }
    for sex, style in styles.items():
        rows = table.loc[table["sex"].astype(str).str.casefold().eq(sex)].copy()
        rows["group"] = rows["group"].astype(str).str.casefold()
        rows = rows.set_index("group").reindex(time_order)
        axis.errorbar(x, pd.to_numeric(rows["mean"], errors="coerce"),
                      yerr=pd.to_numeric(rows["sd"], errors="coerce"), label=style["label"],
                      color=style["color"], marker="o", linewidth=2.4, markersize=7,
                      capsize=4, capthick=1.2, elinewidth=1.2)
    axis.set_xticks(x, ["Control", "1w", "2w", "4w", "8w"])
    axis.set_ylabel("Ratio"); axis.set_title(title or "LIVER NAD+/NADH", fontsize=13, pad=8)
    axis.set_ylim(0, 3); axis.set_yticks(np.arange(0, 3.1, 0.5))
    axis.grid(axis="y", color="#D9D9D9", linewidth=1); axis.set_axisbelow(True)
    axis.spines["top"].set_visible(False); axis.spines["right"].set_visible(False)
    axis.legend(loc="upper left", bbox_to_anchor=(1.02, 0.9), frameon=False, fontsize=11)
    figure.tight_layout()
    return _attach_tables(figure, nad_nadh_ratio_timecourse_displayed_summary=table)


def _spearman(frame: pd.DataFrame) -> tuple[float, float]:
    if len(frame) < 3 or frame["NES_x"].nunique() < 2 or frame["NES_y"].nunique() < 2 or spearmanr is None:
        return math.nan, math.nan
    result = spearmanr(frame["NES_x"], frame["NES_y"])
    return float(result.statistic), float(result.pvalue)


def _plot_common_scatter(primary: pd.DataFrame, mode: str, title: str | None) -> plt.Figure:
    _require_columns(primary, ["NES_x", "NES_y"], "Common-direction pathway table")
    table = primary.copy()
    table["NES_x"] = pd.to_numeric(table["NES_x"], errors="coerce")
    table["NES_y"] = pd.to_numeric(table["NES_y"], errors="coerce")
    table = table.dropna(subset=["NES_x", "NES_y"]).copy()
    general_pair = mode == "pathway_pair"
    if general_pair:
        _require_columns(table, ["omics_x", "omics_y"], "Common-direction pathway table")
        labels = []
        for column in ("omics_x", "omics_y"):
            values = table[column].dropna().astype(str).str.strip()
            values = values.loc[values.ne("")].unique()
            if len(values) != 1:
                raise ValueError(f"{column} must identify exactly one omics layer.")
            labels.append(values[0])
    direction = table.get("direction_pair", pd.Series("", index=table.index)).astype(str).str.casefold()
    table["display_direction"] = np.select(
        [direction.isin({"same_up", "common up", "common_up"}),
         direction.isin({"same_down", "common down", "common_down"})],
        ["Common up", "Common down"],
        default=np.where((table["NES_x"] > 0) & (table["NES_y"] > 0), "Common up",
                         np.where((table["NES_x"] < 0) & (table["NES_y"] < 0), "Common down", "Excluded")),
    )
    common = table.loc[table["display_direction"].isin(["Common up", "Common down"])].copy()
    rho, pvalue = _spearman(common)
    large_points = general_pair or mode == "metabolome_transcriptome"
    figure, axis = plt.subplots(figsize=(5.8, 5.5 if large_points else 5.0), dpi=180)
    for label, color in (("Common up", "#D95F5F"), ("Common down", "#4F81BD")):
        subset = common.loc[common["display_direction"].eq(label)]
        axis.scatter(subset["NES_x"], subset["NES_y"], s=54 if large_points else 36,
                     color=color, alpha=0.86, edgecolors="white", linewidths=0.65, label=label, zorder=3)
    axis.axhline(0, color="#9AA5B1", linewidth=0.8, linestyle="--", zorder=1)
    axis.axvline(0, color="#9AA5B1", linewidth=0.8, linestyle="--", zorder=1)
    # The general pair view keeps the historical range calculated from all input
    # pairs, while displaying and correlating only the common-direction subset.
    limit = max(1.0, float(table[["NES_x", "NES_y"]].abs().to_numpy().max())) if general_pair else 2.0
    axis.plot([-limit, limit], [-limit, limit], color="#52616B", linewidth=1.0, linestyle=":", zorder=2)
    if mode == "proteome_acetylome" and len(common) >= 2 and common["NES_x"].nunique() > 1:
        slope, intercept = np.polyfit(common["NES_x"], common["NES_y"], 1)
        xx = np.array([-2.0, 2.0]); axis.plot(xx, intercept + slope * xx, color="#6F8190", linewidth=1.3, zorder=2)
    if general_pair:
        axis.set_xlim(-limit * 1.08, limit * 1.08); axis.set_ylim(-limit * 1.08, limit * 1.08)
    else:
        axis.set_xlim(-2, 2); axis.set_ylim(-2, 2); axis.set_xticks(np.arange(-2, 2.1, 1)); axis.set_yticks(np.arange(-2, 2.1, 1))
    axis.set_aspect("equal", adjustable="box")
    if general_pair:
        axis.set_xlabel(f"Pathway NES - {labels[0]}", fontsize=10)
        axis.set_ylabel(f"Pathway NES - {labels[1]}", fontsize=10)
        default_title = f"Common-direction {labels[0]} vs {labels[1]} pathway scores"
    elif mode == "metabolome_transcriptome":
        axis.set_xlabel("Pathway NES - metabolome", fontsize=10); axis.set_ylabel("Pathway NES - transcriptome", fontsize=10)
        default_title = "Common-direction metabolome vs transcriptome pathway scores"
    else:
        axis.set_xlabel("Pathway NES - proteome", fontsize=10); axis.set_ylabel("Pathway NES - acetylome", fontsize=10)
        default_title = "AMORA liver 8w | Proteome vs acetylome"
    axis.set_title(title or default_title, fontsize=13 if large_points else 11,
                   fontweight="bold" if large_points else "normal", pad=10)
    axis.grid(True, color="#E8EDF3", linewidth=0.75, zorder=0)
    summary_text = f"common-direction n={len(common)}"
    if np.isfinite(rho): summary_text += f"\nρ={rho:.2f}  p={pvalue:.2g}"
    axis.text(0.96, 0.04, summary_text, transform=axis.transAxes, ha="right", va="bottom", fontsize=8.5,
              bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "#D9E2EC", "alpha": 0.94})
    for spine in axis.spines.values(): spine.set_color("#AEB8C2"); spine.set_linewidth(0.8)
    axis.legend(frameon=True, fontsize=9, loc="upper left")
    figure.tight_layout()
    summary = pd.DataFrame([{
        "common_direction_n": len(common),
        "common_up_n": int(common["display_direction"].eq("Common up").sum()),
        "common_down_n": int(common["display_direction"].eq("Common down").sum()),
        "spearman_rho": rho, "spearman_pvalue": pvalue,
    }])
    if general_pair:
        summary["input_n"] = len(table)
        summary["excluded_n"] = len(table) - len(common)
        summary["omics_x"], summary["omics_y"] = labels
        summary["axis_min"], summary["axis_max"] = -limit * 1.08, limit * 1.08
    return _attach_tables(
        figure,
        **{
            f"{mode}_displayed_common_direction_points": common,
            f"{mode}_common_direction_summary": summary,
        },
    )


_UPSET_TISSUES = ["WAT-SC", "LIVER", "SKM-GN", "HEART", "LUNG", "KIDNEY"]
_UPSET_COLORS = {"WAT-SC": "#2C4AA0", "LIVER": "#DE5575", "SKM-GN": "#249743",
                "HEART": "#F07A23", "LUNG": "#55C7A5", "KIDNEY": "#6C4B9B"}


def _canonical_members(pattern: str) -> tuple[str, ...]:
    present = set(str(pattern).split("&"))
    return tuple(tissue for tissue in _UPSET_TISSUES if tissue in present)


def _upset_row_color(members: tuple[str, ...]) -> str:
    if len(members) == 1: return _UPSET_COLORS[members[0]]
    if set(members) == {"WAT-SC", "LUNG"}: return "#08A9DF"
    if set(members) == {"SKM-GN", "HEART"}: return _UPSET_COLORS["SKM-GN"]
    if members == tuple(_UPSET_TISSUES): return "#D52739"
    return "#444444"


def _plot_multi_tissue_differential_gene_upset(primary: pd.DataFrame, title: str | None) -> plt.Figure:
    _require_columns(primary, ["pattern", "count"], "Multi-tissue differential-gene intersection table")
    counts = primary.copy()
    counts["count"] = pd.to_numeric(counts["count"], errors="coerce")
    counts = counts.dropna(subset=["count"]).sort_values(["count", "pattern"], ascending=[False, True])
    display = counts.head(40).copy()
    for pattern in ["WAT-SC&LUNG", "&".join(_UPSET_TISSUES)]:
        if pattern not in set(display["pattern"]) and pattern in set(counts["pattern"]):
            display = pd.concat([display.iloc[:-1], counts.loc[counts["pattern"].eq(pattern)].iloc[[0]]], ignore_index=True)
            display = display.sort_values(["count", "pattern"], ascending=[False, True]).reset_index(drop=True)
    display["members"] = display["pattern"].map(_canonical_members)
    display["colour"] = display["members"].map(_upset_row_color)
    figure = plt.figure(figsize=(6.3, 10.35), facecolor="white")
    grid = figure.add_gridspec(1, 11, left=0.03, right=0.98, bottom=0.035, top=0.94, wspace=0.05)
    ax_matrix = figure.add_subplot(grid[:, 0:5]); ax_bar = figure.add_subplot(grid[:, 5:11], sharey=ax_matrix)
    n_rows = len(display); y = np.arange(n_rows); x = np.arange(len(_UPSET_TISSUES))
    for row_idx, members in enumerate(display["members"]):
        ax_matrix.scatter(x, np.full(len(x), row_idx), s=26, color="#E7E7E7", edgecolors="none", zorder=1)
        indices = [_UPSET_TISSUES.index(tissue) for tissue in members]
        colour = display.iloc[row_idx]["colour"]
        if len(indices) > 1:
            ax_matrix.plot([min(indices), max(indices)], [row_idx, row_idx], color=colour,
                           linewidth=1.65, solid_capstyle="round", zorder=2)
        ax_matrix.scatter(indices, np.full(len(indices), row_idx), s=34, color=colour, edgecolors="none", zorder=3)
    ax_matrix.set_xlim(-0.55, len(_UPSET_TISSUES) - 0.45); ax_matrix.set_ylim(n_rows - 0.5, -0.5)
    ax_matrix.set_xticks(x, _UPSET_TISSUES, rotation=90, va="bottom", ha="center")
    ax_matrix.xaxis.tick_top(); ax_matrix.tick_params(axis="x", length=0, pad=7, labelsize=8.2); ax_matrix.set_yticks([])
    for spine in ax_matrix.spines.values(): spine.set_visible(False)
    ax_bar.barh(y, display["count"], color=display["colour"], height=0.67)
    max_count = max(float(display["count"].max()), 1.0)
    for row_idx, value in enumerate(display["count"]):
        ax_bar.text(float(value) + max_count * 0.015, row_idx, f"{int(value):,}", va="center", fontsize=7.6)
    ax_bar.set_xlim(0, max_count * 1.24); ax_bar.set_ylim(n_rows - 0.5, -0.5); ax_bar.set_yticks([])
    ax_bar.xaxis.tick_top(); ax_bar.xaxis.set_label_position("top")
    ax_bar.set_xlabel(title or "Number of shared differential genes", fontsize=9, labelpad=9)
    ax_bar.tick_params(axis="x", direction="out", length=3, labelsize=8); ax_bar.spines["top"].set_position(("outward", 4))
    for side in ("left", "right", "bottom"): ax_bar.spines[side].set_visible(False)
    figure.text(0.008, 0.975, "a", fontsize=15, fontweight="bold", va="top")
    export = display.drop(columns=["members", "colour"]).copy()
    export["members"] = display["members"].map(lambda values: "&".join(values))
    return _attach_tables(figure, multi_tissue_upset_displayed_intersections=export)


_MATRIX_TISSUES = ["BLOOD", "PLASMA", "HEART", "VENACV", "SPLEEN", "SKM-GN", "SKM-VL",
                 "WAT-SC", "BAT", "LIVER", "LUNG", "KIDNEY", "ADRNL", "CORTEX", "HYPOTH",
                 "HIPPOC", "SMLINT", "COLON", "OVARY", "TESTES"]
_MATRIX_ASSAYS = ["METHYL", "ATAC", "TRNSCRPT", "PROT", "PHOSPHO", "ACETYL", "UBIQ", "IMMUNO", "METAB"]
_MATRIX_TISSUE_COLORS = ["#DD2C0B", "#F49A78", "#F29B4D", "#B54A6C", "#F2C998", "#108B28",
                       "#00613F", "#2A5CA8", "#925427", "#DF6C78", "#0AC2A0", "#7760AD",
                       "#D29BD2", "#E6E246", "#F0AD36", "#C7783A", "#9A887D", "#6B371D", "#F2D1D4", "#8DA5C2"]
_MATRIX_CATEGORY_COLORS = {"Genomics": "#FC8A5B", "Proteomics": "#8FA4CF",
                         "Metabolomics": "#62C1A6", "Immunoassays": "#DF80B7"}


def _text_color(rgba) -> str:
    red, green, blue, _ = rgba
    return "black" if 0.2126 * red + 0.7152 * green + 0.0722 * blue >= 0.49 else "white"


def _draw_group(axis, start: float, end: float, label: str) -> None:
    axis.plot([start + 0.08, end - 0.08], [-2.36, -2.36], color="black", lw=1.35)
    axis.text((start + end) / 2, -2.56, label, ha="center", va="top", fontsize=12.8, linespacing=0.95)


def _plot_assay_tissue_differential_analyte_matrix(primary: pd.DataFrame) -> plt.Figure:
    required = ["assay", "tissue", "regulated_count", "differential_proportion", "cell_status"]
    _require_columns(primary, required, "Assay-by-tissue differential-analyte table")
    data = primary.copy()
    if len(data) != 81:
        raise ValueError(f"Assay-by-tissue matrix expects 81 independently recomputed populated cells; found {len(data)}.")
    if data.duplicated(["assay", "tissue"]).any():
        raise ValueError("Assay-by-tissue matrix contains duplicate assay/tissue cells.")
    if not data["cell_status"].astype(str).eq("independently_recomputed").all():
        raise ValueError("Assay-by-tissue matrix accepts only cell_status=independently_recomputed rows.")
    lookup = data.set_index(["assay", "tissue"])
    figure, axis = plt.subplots(figsize=(17.4, 8.8), facecolor="white")
    cmap = mpl.colormaps["viridis"]; norm = Normalize(vmin=0.0, vmax=0.10, clip=True)
    for row_idx, assay in enumerate(_MATRIX_ASSAYS):
        y = len(_MATRIX_ASSAYS) - row_idx - 1
        for col_idx, tissue in enumerate(_MATRIX_TISSUES):
            key = (assay, tissue); facecolor = "#FAFAFA"; label = None; label_color = "black"
            if key in lookup.index:
                record = lookup.loc[key]; rgba = cmap(norm(float(record["differential_proportion"])))
                facecolor = rgba; label = f"{int(record['regulated_count']):,}"; label_color = _text_color(rgba)
            axis.add_patch(Rectangle((col_idx, y), 1, 1, facecolor=facecolor, edgecolor="#A9A9A9", linewidth=0.48))
            if label is not None:
                axis.text(col_idx + 0.5, y + 0.5, label, ha="center", va="center", fontsize=10.2, color=label_color)
    axis.add_patch(Rectangle((0, 0), 20, 9, fill=False, edgecolor="black", linewidth=1.55))
    for boundary in (6, 2, 1): axis.plot([0, 20], [boundary, boundary], color="black", lw=1.45)
    for row_idx, assay in enumerate(_MATRIX_ASSAYS):
        axis.text(-0.78, len(_MATRIX_ASSAYS) - row_idx - 0.5, assay, ha="right", va="center", fontsize=13.4)
    for y, height, color in [(6, 3, _MATRIX_CATEGORY_COLORS["Genomics"]), (2, 4, _MATRIX_CATEGORY_COLORS["Proteomics"]),
                             (1, 1, _MATRIX_CATEGORY_COLORS["Immunoassays"]), (0, 1, _MATRIX_CATEGORY_COLORS["Metabolomics"])]:
        axis.add_patch(Rectangle((-0.57, y), 0.43, height, facecolor=color, edgecolor="black", linewidth=1.4))
    for col_idx, color in enumerate(_MATRIX_TISSUE_COLORS):
        axis.add_patch(Rectangle((col_idx, -0.50), 1, 0.34, facecolor=color, edgecolor="#7A7A7A", linewidth=0.35))
    axis.add_patch(Rectangle((0, -0.50), 20, 0.34, fill=False, edgecolor="black", linewidth=1.45))
    for col_idx, tissue in enumerate(_MATRIX_TISSUES):
        axis.text(col_idx + 0.5, -0.66, tissue, ha="right", va="top", rotation=90, rotation_mode="anchor", fontsize=12.3)
    for start, end, label in [(0, 5, "Circulation"), (5, 7, "Skeletal\nmuscle"), (7, 9, "Adipose"),
                              (13, 16, "Brain"), (16, 18, "Gastro-\nintestinal"), (18, 20, "Gonads")]:
        _draw_group(axis, start, end, label)
    for idx, item in enumerate(["Genomics", "Proteomics", "Metabolomics", "Immunoassays"]):
        y = 9.0 - (idx + 1) * 0.62
        axis.add_patch(Rectangle((20.48, y), 0.58, 0.62, facecolor=_MATRIX_CATEGORY_COLORS[item], edgecolor="black", linewidth=1.0))
        axis.text(21.22, y + 0.31, item, ha="left", va="center", fontsize=12.8)
    gradient = np.linspace(0, 0.10, 512).reshape(-1, 1)
    axis.imshow(gradient, extent=(20.48, 20.98, -0.72, 5.84), origin="lower", cmap=cmap, norm=norm,
                interpolation="nearest", aspect="auto", zorder=0)
    for value in np.arange(0, 0.1001, 0.02):
        y = -0.72 + (value / 0.10) * (5.84 + 0.72)
        label = "0.10+" if np.isclose(value, 0.10) else ("0" if np.isclose(value, 0) else f"{value:.2f}")
        axis.text(21.10, y, label, ha="left", va="center", fontsize=11.9)
    axis.text(22.37, 2.56, "Differential proportion of analytes", ha="center", va="center", rotation=90, fontsize=12.4)
    axis.text(-2.48, 9.38, "c", ha="left", va="center", fontsize=23, fontweight="bold")
    axis.set_xlim(-2.55, 24.15); axis.set_ylim(-3.12, 9.52); axis.set_aspect("equal", adjustable="box"); axis.axis("off")
    figure.subplots_adjust(left=0.012, right=0.995, top=0.99, bottom=0.015)
    return _attach_tables(figure, assay_tissue_matrix_displayed_populated_cells=data)


_PTM_GROUP_ORDER = ["AMPK", "CDK", "MAPK", "AKT–MTOR", "Pathway"]
_PTM_GROUP_COLORS = {"AMPK": "#9b59a8", "CDK": "#3eaf57", "MAPK": "#e5232d",
                     "AKT–MTOR": "#347bb7", "Pathway": "#ff7f0e"}
_PTM_TISSUES = ["CORTEX", "HEART", "KIDNEY", "LIVER", "LUNG", "SKM-GN", "WAT-SC"]
_PTM_CONTRASTS = ["female_1w", "female_2w", "female_4w", "female_8w", "male_1w", "male_2w", "male_4w", "male_8w"]
_PTM_TISSUE_COLORS = {"CORTEX": "#f2e949", "HEART": "#f3922b", "KIDNEY": "#7855a6", "LIVER": "#de6c7b",
                      "LUNG": "#08bc8a", "SKM-GN": "#07930c", "WAT-SC": "#2b59a8"}
_PTM_SEX_COLORS = {"female": "#e65de8", "male": "#5357ee"}
_PTM_TIME_COLORS = {"1w": "#eff7a3", "2w": "#acd98a", "4w": "#3e9652", "8w": "#074a2c"}


def _bubble_size(q_value: float) -> float:
    if not np.isfinite(q_value): return 0.0
    capped = min(max(q_value, 0.0), 0.25)
    return 7.0 + 105.0 * (1.0 - capped / 0.25) ** 1.25


def _cluster_ptm_group(group_frame: pd.DataFrame, labels: list[str]):
    matrix = group_frame.pivot_table(index="label", columns=["tissue", "contrast"], values="nes").reindex(labels)
    values = matrix.to_numpy(dtype=float)
    if len(labels) <= 1 or linkage is None: return labels, None
    row_means = np.nanmean(values, axis=1); row_means = np.where(np.isfinite(row_means), row_means, 0.0)
    for idx in range(values.shape[0]): values[idx, ~np.isfinite(values[idx])] = row_means[idx]
    scale = np.nanstd(values, axis=1); scale = np.where(scale > 0, scale, 1.0)
    tree = linkage((values - row_means[:, None]) / scale[:, None], method="average", metric="euclidean", optimal_ordering=True)
    leaves = dendrogram(tree, no_plot=True)["leaves"]
    return [labels[index] for index in leaves], tree


def _plot_ptmsea_enrichment_bubble_matrix(primary: pd.DataFrame) -> plt.Figure:
    _require_columns(primary, ["group", "label", "tissue", "contrast", "nes", "adjusted_p"], "PTM-SEA enrichment bubble-matrix table")
    long = primary.copy(); long["nes"] = pd.to_numeric(long["nes"], errors="coerce"); long["adjusted_p"] = pd.to_numeric(long["adjusted_p"], errors="coerce")
    ordered_labels = []; group_spans = {}; trees = {}; cursor = 0
    for group in _PTM_GROUP_ORDER:
        labels = long.loc[long["group"].eq(group), "label"].drop_duplicates().astype(str).tolist()
        order, tree = _cluster_ptm_group(long.loc[long["group"].eq(group)], labels)
        ordered_labels.extend(order); group_spans[group] = (cursor, cursor + len(order)); trees[group] = tree; cursor += len(order)
    columns = [(tissue, contrast) for tissue in _PTM_TISSUES for contrast in _PTM_CONTRASTS]
    n_rows, n_cols = len(ordered_labels), len(columns)
    if n_rows == 0: raise ValueError("PTM-SEA enrichment table contains none of the expected row groups.")
    lookup = long.set_index(["label", "tissue", "contrast"])
    figure = plt.figure(figsize=(18.2, 10.8), constrained_layout=False)
    grid = figure.add_gridspec(2, 4, height_ratios=[0.75, 9.25], width_ratios=[1.35, 0.22, 13.8, 2.4],
                               left=0.035, right=0.985, top=0.96, bottom=0.13, wspace=0.02, hspace=0.015)
    ax_top = figure.add_subplot(grid[0, 2]); ax_main = figure.add_subplot(grid[1, 2])
    ax_group = figure.add_subplot(grid[1, 1], sharey=ax_main); ax_dend = figure.add_subplot(grid[1, 0], sharey=ax_main)
    ax_labels = figure.add_subplot(grid[1, 3], sharey=ax_main)
    cmap = LinearSegmentedColormap.from_list("ptmsea_nes", ["#0013ec", "#9c73ef", "#ffffff", "#ff9a7f", "#e50000"], N=256)
    norm = Normalize(vmin=-10, vmax=10, clip=True)
    ax_main.set_xlim(-0.5, n_cols - 0.5); ax_main.set_ylim(n_rows - 0.5, -0.5)
    for x in range(n_cols + 1):
        ax_main.axvline(x - 0.5, color="#9f9f9f" if x % 8 == 0 else "#c9c9c9", lw=0.8 if x % 8 == 0 else 0.45, zorder=0)
    for y in range(n_rows + 1): ax_main.axhline(y - 0.5, color="#c7c7c7", lw=0.45, zorder=0)
    xs = []; ys = []; colors = []; sizes = []
    for y, label in enumerate(ordered_labels):
        for x, (tissue, contrast) in enumerate(columns):
            try: record = lookup.loc[(label, tissue, contrast)]
            except KeyError: continue
            if isinstance(record, pd.DataFrame): record = record.iloc[0]
            nes, q = float(record["nes"]), float(record["adjusted_p"])
            if np.isfinite(nes) and np.isfinite(q): xs.append(x); ys.append(y); colors.append(nes); sizes.append(_bubble_size(q))
    ax_main.scatter(xs, ys, c=colors, s=sizes, cmap=cmap, norm=norm, edgecolors="none", alpha=0.96, zorder=2)
    ax_main.set_xticks([]); ax_main.set_yticks([])
    for spine in ax_main.spines.values(): spine.set_visible(False)
    ax_top.set_xlim(-0.5, n_cols - 0.5); ax_top.set_ylim(3, 0)
    for x, (tissue, contrast) in enumerate(columns):
        sex, timepoint = contrast.split("_")
        for y, color in enumerate([_PTM_TISSUE_COLORS[tissue], _PTM_SEX_COLORS[sex], _PTM_TIME_COLORS[timepoint]]):
            ax_top.add_patch(Rectangle((x - 0.5, y), 1, 0.82, facecolor=color, edgecolor="white", lw=0.25))
    for index, tissue in enumerate(_PTM_TISSUES): ax_top.text(index * 8 + 3.5, -0.18, tissue, ha="center", va="bottom", fontsize=10)
    ax_top.text(n_cols + 0.1, 0.4, "Tissue", va="center", fontsize=9); ax_top.text(n_cols + 0.1, 1.22, "Sex", va="center", fontsize=9)
    ax_top.text(n_cols + 0.1, 2.04, "Timepoint", va="center", fontsize=9); ax_top.axis("off")
    ax_labels.set_xlim(0, 1); ax_labels.set_ylim(n_rows - 0.5, -0.5); ax_labels.axis("off")
    for y, label in enumerate(ordered_labels): ax_labels.text(0.0, y, label, ha="left", va="center", fontsize=8.5)
    ax_group.set_xlim(0, 1); ax_group.set_ylim(n_rows - 0.5, -0.5); ax_group.axis("off")
    for group, (start, end) in group_spans.items():
        if end <= start: continue
        ax_group.add_patch(Rectangle((0.15, start - 0.45), 0.7, end - start - 0.1, facecolor=_PTM_GROUP_COLORS[group], edgecolor="none"))
        ax_group.text(-0.28, (start + end - 1) / 2, group, rotation=90, ha="center", va="center", fontsize=9.5, clip_on=False)
    ax_dend.set_xlim(1.1, -0.05); ax_dend.set_ylim(n_rows - 0.5, -0.5); ax_dend.axis("off")
    if dendrogram is not None:
        for group, (start, end) in group_spans.items():
            tree = trees[group]
            if tree is None: continue
            den = dendrogram(tree, no_plot=True); max_distance = max(max(coords) for coords in den["dcoord"]) or 1.0
            for icoord, dcoord in zip(den["icoord"], den["dcoord"]):
                ax_dend.plot([value / max_distance for value in dcoord], [start + (value - 5.0) / 10.0 for value in icoord],
                             color="#333333", lw=0.55, clip_on=False)
    cax = figure.add_axes([0.53, 0.06, 0.20, 0.018]); colorbar = figure.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    colorbar.set_ticks([-10, -5, 0, 5, 10]); colorbar.set_label("NES", labelpad=-33, y=1.9); colorbar.outline.set_visible(False)
    legend_ax = figure.add_axes([0.77, 0.032, 0.2, 0.07]); legend_ax.axis("off"); legend_ax.text(0.0, 0.92, "Adjusted $P$", fontsize=9, va="top")
    for q, y in zip([0.0, 0.1, 0.2], [0.62, 0.37, 0.13]):
        legend_ax.scatter([0.08], [y], s=_bubble_size(q), color="#747474", edgecolors="none"); legend_ax.text(0.17, y, f"{q:.1f}" if q else "0", va="center", fontsize=8.5)
    legend_ax.set_xlim(0, 1); legend_ax.set_ylim(0, 1)
    sex_ax = figure.add_axes([0.39, 0.026, 0.11, 0.08]); sex_ax.axis("off"); sex_ax.text(0, 0.92, "Sex", fontsize=9, va="top")
    for idx, sex in enumerate(["female", "male"]):
        y = 0.56 - idx * 0.3; sex_ax.add_patch(Rectangle((0, y - 0.1), 0.11, 0.2, color=_PTM_SEX_COLORS[sex])); sex_ax.text(0.15, y, sex.capitalize(), va="center", fontsize=8.5)
    time_ax = figure.add_axes([0.48, 0.015, 0.12, 0.095]); time_ax.axis("off"); time_ax.text(0, 0.96, "Timepoint", fontsize=9, va="top")
    for idx, timepoint in enumerate(["1w", "2w", "4w", "8w"]):
        y = 0.7 - idx * 0.19; time_ax.add_patch(Rectangle((0, y - 0.075), 0.10, 0.15, color=_PTM_TIME_COLORS[timepoint])); time_ax.text(0.14, y, timepoint.replace("w", " week"), va="center", fontsize=8.2)
    figure.text(0.008, 0.975, "b", fontsize=24, fontweight="bold", va="top")
    manifest = pd.DataFrame([{"row_count": n_rows, "column_count": n_cols, "plotted_values": len(xs),
                              "possible_values": n_rows * n_cols, "significant_q_lt_0_05": int(long["adjusted_p"].lt(0.05).sum())}])
    order_table = pd.DataFrame({"display_order": np.arange(1, n_rows + 1), "label": ordered_labels})
    return _attach_tables(
        figure,
        ptmsea_bubble_matrix_render_manifest=manifest,
        ptmsea_bubble_matrix_display_row_order=order_table,
    )


def plot_g2d_publication_figure(
    plot_name: str,
    primary: pd.DataFrame,
    secondary: pd.DataFrame | None = None,
    *,
    title: str | None = None,
    args: dict | None = None,
) -> plt.Figure:
    """Render one registered publication figure from plot-ready table(s)."""
    canonical = publication_plot_name(plot_name)
    if canonical is None:
        raise ValueError(f"Unknown AMORA publication plot type: {plot_name}")
    if primary is None or not isinstance(primary, pd.DataFrame):
        raise ValueError("A pandas DataFrame is required as the primary publication-plot input.")
    if publication_secondary_label(canonical) and secondary is None:
        raise ValueError(f"{canonical} requires secondary_file: {publication_secondary_label(canonical)}.")
    with mpl.rc_context(ARIAL_RC):
        if canonical == "multiomics_pathway_state_marker_matrix": return _plot_pathway_state_marker_matrix(primary, secondary, title)
        if canonical == "multiomics_state_trajectory": return _plot_multiomics_state_trajectory(primary, title)
        if canonical == "protein_acetylation_logfc_scatter_male": return _plot_protein_acetylation_logfc_scatter(primary, None, "male")
        if canonical == "protein_acetylation_logfc_scatter_female": return _plot_protein_acetylation_logfc_scatter(primary, None, "female")
        if canonical == "protein_acetylation_logfc_scatter_sex_panels": return _plot_protein_acetylation_logfc_scatter(primary, secondary, "combined")
        if canonical == "sirt3_sirt4_timecourse_with_significance": return _plot_sirt3_sirt4_timecourse(primary, title)
        if canonical == "nad_nadh_ratio_timecourse": return _plot_nad_nadh_ratio_timecourse(primary, title)
        if canonical == "common_direction_metabolome_transcriptome_scatter": return _plot_common_scatter(primary, "metabolome_transcriptome", title)
        if canonical == "common_direction_proteome_acetylome_scatter": return _plot_common_scatter(primary, "proteome_acetylome", title)
        if canonical == "common_direction_pathway_scatter": return _plot_common_scatter(primary, "pathway_pair", title)
        if canonical == "multi_tissue_differential_gene_upset": return _plot_multi_tissue_differential_gene_upset(primary, title)
        if canonical == "assay_tissue_differential_analyte_matrix": return _plot_assay_tissue_differential_analyte_matrix(primary)
        if canonical == "ptmsea_enrichment_bubble_matrix": return _plot_ptmsea_enrichment_bubble_matrix(primary)
    raise AssertionError(f"Unhandled publication plot type: {canonical}")
