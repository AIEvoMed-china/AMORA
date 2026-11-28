"""Reusable customizable multi-omics charts for Scientific Visualization.

The functions in this module receive plot-ready data frames and return editable
Matplotlib figures.  They deliberately do not discover a latest run or read a
panel manifest; the GUI owns explicit file selection.
"""

from __future__ import annotations

import math
import re
import textwrap
from collections import OrderedDict

import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, is_color_like
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch


OMICS_ORDER = ["transcriptome", "proteome", "metabolome"]
OMICS_LABEL = {
    "transcriptome": "Transcriptome",
    "proteome": "Proteome",
    "metabolome": "Metabolome",
}
OMICS_SHORT = {
    "transcriptome": "RNA",
    "proteome": "Protein",
    "metabolome": "Metabolite",
}
OMICS_COLOR = {
    "transcriptome": "#4C8BBE",
    "proteome": "#4DAA57",
    "metabolome": "#F28E2B",
    "combined": "#6C5CE7",
}
STATE_COLOR = {
    "up": "#D73027",
    "no_change": "#A8A8A8",
    "down": "#2C5ED7",
    "missing": "#E6E6E6",
}
PATTERN_COLOR = {
    "both up": "#D73027",
    "both down": "#2C5ED7",
    "group a only": "#377EB8",
    "group b only": "#E377C2",
    "discordant": "#F28E2B",
    "neither": "#BDBDBD",
}
CONSISTENCY_COLOR = {
    "concordant_up": "#D95F02",
    "concordant_down": "#1B9E77",
    "mixed": "#8E63CE",
    "undetermined": "#8A8A8A",
}
THEME_COLOR = {
    "RNA processing": "#4C78A8",
    "Lipid / bile": "#F58518",
    "Intermediary metabolism": "#54A24B",
    "Organelle / redox": "#E45756",
    "Other": "#8E8E8E",
}


SERIES_COLOR = {
    f"series_{index + 1}": color
    for index, color in enumerate(
        (
            "#4C78A8",
            "#F58518",
            "#54A24B",
            "#E45756",
            "#72B7B2",
            "#B279A2",
            "#FF9DA6",
            "#9D755D",
            "#BAB0AC",
            "#6C5CE7",
        )
    )
}


# Flat, stable color keys are shared by the GUI and Agent.  A chart exposes
# only the keys that it actually uses, so users can select a concrete element
# (for example "Up state" or "Protein layer") instead of editing an opaque
# palette string.
STYLE_COLOR_DEFAULTS = OrderedDict(
    [
        ("background", "#FFFFFF"),
        ("text", "#222222"),
        ("grid", "#E6E6E6"),
        ("edge", "#555555"),
        ("network_edge", "#A0A0A0"),
        ("intersection_bar", "#555555"),
        ("active_dot", "#222222"),
        ("inactive_dot", "#D8D8D8"),
        ("group_a", "#377EB8"),
        ("group_b", "#E377C2"),
        ("omics_transcriptome", OMICS_COLOR["transcriptome"]),
        ("omics_proteome", OMICS_COLOR["proteome"]),
        ("omics_metabolome", OMICS_COLOR["metabolome"]),
        ("omics_combined", OMICS_COLOR["combined"]),
        ("state_up", STATE_COLOR["up"]),
        ("state_no_change", STATE_COLOR["no_change"]),
        ("state_down", STATE_COLOR["down"]),
        ("state_missing", STATE_COLOR["missing"]),
        ("pattern_both_up", PATTERN_COLOR["both up"]),
        ("pattern_both_down", PATTERN_COLOR["both down"]),
        ("pattern_group_a_only", PATTERN_COLOR["group a only"]),
        ("pattern_group_b_only", PATTERN_COLOR["group b only"]),
        ("pattern_discordant", PATTERN_COLOR["discordant"]),
        ("pattern_neither", PATTERN_COLOR["neither"]),
        ("consistency_concordant_up", CONSISTENCY_COLOR["concordant_up"]),
        ("consistency_concordant_down", CONSISTENCY_COLOR["concordant_down"]),
        ("consistency_mixed", CONSISTENCY_COLOR["mixed"]),
        ("consistency_undetermined", CONSISTENCY_COLOR["undetermined"]),
        ("theme_rna_processing", THEME_COLOR["RNA processing"]),
        ("theme_lipid_bile", THEME_COLOR["Lipid / bile"]),
        ("theme_intermediary_metabolism", THEME_COLOR["Intermediary metabolism"]),
        ("theme_organelle_redox", THEME_COLOR["Organelle / redox"]),
        ("theme_other", THEME_COLOR["Other"]),
        ("sequential_low", "#F7FBFF"),
        ("sequential_high", "#2B8CBE"),
        ("diverging_low", "#2C5ED7"),
        ("diverging_mid", "#FFFFFF"),
        ("diverging_high", "#D73027"),
        *SERIES_COLOR.items(),
    ]
)


STYLE_COLOR_LABELS = {
    "background": "Figure background",
    "text": "Axis/title text",
    "grid": "Grid lines",
    "edge": "Reference / outline",
    "network_edge": "Network edges",
    "intersection_bar": "Intersection bars",
    "active_dot": "Active intersection dots",
    "inactive_dot": "Inactive intersection dots",
    "group_a": "Group A",
    "group_b": "Group B",
    "omics_transcriptome": "Transcriptome / RNA",
    "omics_proteome": "Proteome / Protein",
    "omics_metabolome": "Metabolome / Metabolite",
    "omics_combined": "Combined evidence",
    "state_up": "Up state",
    "state_no_change": "No-change state",
    "state_down": "Down state",
    "state_missing": "Missing / unknown state",
    "pattern_both_up": "Both groups up",
    "pattern_both_down": "Both groups down",
    "pattern_group_a_only": "Group A only",
    "pattern_group_b_only": "Group B only",
    "pattern_discordant": "Discordant",
    "pattern_neither": "Neither / unchanged",
    "consistency_concordant_up": "Concordant up",
    "consistency_concordant_down": "Concordant down",
    "consistency_mixed": "Mixed direction",
    "consistency_undetermined": "Undetermined direction",
    "theme_rna_processing": "RNA-processing pathways",
    "theme_lipid_bile": "Lipid / bile pathways",
    "theme_intermediary_metabolism": "Intermediary metabolism pathways",
    "theme_organelle_redox": "Organelle / redox pathways",
    "theme_other": "Other pathways",
    "sequential_low": "Heatmap low",
    "sequential_high": "Heatmap high",
    "diverging_low": "Negative effect",
    "diverging_mid": "Zero effect",
    "diverging_high": "Positive effect",
    **{f"series_{index}": f"Pathway series {index}" for index in range(1, 11)},
}


COMMON_STYLE_KEYS = ("background", "text")
OMICS_STYLE_KEYS = (
    "omics_transcriptome",
    "omics_proteome",
    "omics_metabolome",
)
PATTERN_STYLE_KEYS = (
    "pattern_both_up",
    "pattern_both_down",
    "pattern_group_a_only",
    "pattern_group_b_only",
    "pattern_discordant",
    "pattern_neither",
)
CONSISTENCY_STYLE_KEYS = (
    "consistency_concordant_up",
    "consistency_concordant_down",
    "consistency_mixed",
    "consistency_undetermined",
)
THEME_STYLE_KEYS = (
    "theme_rna_processing",
    "theme_lipid_bile",
    "theme_intermediary_metabolism",
    "theme_organelle_redox",
    "theme_other",
)


PANEL_STYLE_CONFIG = {
    "Feature Signal Burden": {
        "colors": COMMON_STYLE_KEYS + ("sequential_low", "sequential_high"),
    },
    "Pathway Overlap UpSet": {
        "colors": COMMON_STYLE_KEYS + OMICS_STYLE_KEYS + ("intersection_bar", "active_dot", "inactive_dot"),
        "point_scale": True,
        "line_scale": True,
    },
    "Pathway-Omics Enrichment Matrix": {
        "colors": COMMON_STYLE_KEYS + OMICS_STYLE_KEYS + ("omics_combined", "edge", "grid"),
        "point_scale": True,
        "line_scale": True,
        "opacity": True,
        "grid": True,
    },
    "Group State Comparison": {
        "colors": COMMON_STYLE_KEYS + OMICS_STYLE_KEYS + (
            "state_up",
            "state_no_change",
            "state_down",
            "state_missing",
            "pattern_discordant",
        ),
        "point_scale": True,
        "line_scale": True,
        "opacity": True,
    },
    "Group Effect Correlation": {
        "colors": COMMON_STYLE_KEYS + PATTERN_STYLE_KEYS + ("edge", "grid"),
        "point_scale": True,
        "line_scale": True,
        "opacity": True,
        "grid": True,
    },
    "Top Group-Divergent Features": {
        "colors": COMMON_STYLE_KEYS + OMICS_STYLE_KEYS + ("group_a", "group_b", "edge", "grid"),
        "point_scale": True,
        "line_scale": True,
        "opacity": True,
        "grid": True,
    },
    "Group-Response Composition": {
        "colors": COMMON_STYLE_KEYS + PATTERN_STYLE_KEYS,
        "opacity": True,
    },
    "Pathway Significance Map": {
        "colors": COMMON_STYLE_KEYS + CONSISTENCY_STYLE_KEYS + ("edge", "grid"),
        "point_scale": True,
        "line_scale": True,
        "opacity": True,
        "grid": True,
    },
    "Cross-Omics Evidence Flow": {
        "colors": COMMON_STYLE_KEYS + OMICS_STYLE_KEYS + CONSISTENCY_STYLE_KEYS + THEME_STYLE_KEYS + ("edge",),
        "point_scale": True,
        "line_scale": True,
        "opacity": True,
    },
    "Pathway Similarity Network": {
        "colors": COMMON_STYLE_KEYS + CONSISTENCY_STYLE_KEYS + THEME_STYLE_KEYS + ("network_edge",),
        "point_scale": True,
        "line_scale": True,
        "opacity": True,
    },
    "Leading-Edge Group Heatmap": {
        "colors": COMMON_STYLE_KEYS + ("diverging_low", "diverging_mid", "diverging_high"),
    },
    "Cross-Layer NES Profiles": {
        "colors": COMMON_STYLE_KEYS + tuple(SERIES_COLOR) + ("edge", "grid"),
        "point_scale": True,
        "line_scale": True,
        "opacity": True,
        "grid": True,
    },
}


PANEL_SPECS = OrderedDict(
    [
        (
            "Feature Signal Burden",
            {
                "panel_id": "figure2A",
                "meaning": "Compare the number and fraction of responsive features across omics layers and comparisons.",
                "primary_label": "Feature signal burden table",
                "primary_placeholder": "feature_signal_burden.csv",
                "primary_columns": "omics_type, comparison, proportion; optional nominal_p_lt_0_05",
                "secondary_label": "",
                "default_title": "Feature-level signal burden",
                "uses_fdr": False,
                "uses_top_n": False,
                "uses_seed": False,
            },
        ),
        (
            "Pathway Overlap UpSet",
            {
                "panel_id": "figure2B",
                "meaning": "Show which enriched pathways are unique to or shared by transcriptome, proteome, and metabolome results.",
                "primary_label": "Pathway intersections table",
                "primary_placeholder": "pathway_overlap_intersections.csv",
                "primary_columns": "signature, intersection_size",
                "secondary_label": "Pathway set-size table",
                "secondary_placeholder": "pathway_set_sizes.csv",
                "secondary_columns": "omics_type, set_size",
                "default_title": "GSEA pathway overlap across omics",
                "uses_fdr": False,
                "uses_top_n": True,
                "uses_seed": False,
            },
        ),
        (
            "Pathway-Omics Enrichment Matrix",
            {
                "panel_id": "figure2C",
                "meaning": "Compare enrichment direction and FDR for the same pathways across omics layers and the combined result.",
                "primary_label": "Long pathway-by-omics table",
                "primary_placeholder": "pathway_omics_enrichment_matrix.csv",
                "primary_columns": "pathway_name, layer, NES, fdr; optional combined_fdr",
                "secondary_label": "",
                "default_title": "Multi-omics pathway enrichment matrix",
                "uses_fdr": True,
                "uses_top_n": True,
                "uses_seed": False,
            },
        ),
        (
            "Group State Comparison",
            {
                "panel_id": "figure3A",
                "meaning": "Compare two groups, summarize adjacent state flows, or cluster complete feature trajectories across ordered time points.",
                "primary_label": "Group-state comparison table",
                "primary_placeholder": "group_state_comparison.csv",
                "primary_columns": "pairwise: layer/omics_type, group, feature_id, state; longitudinal: layer/omics_type, feature_id, timepoint, state or effect/log2fc, plus two values in stratum/sex for graphical trajectory clustering; optional pvalue/padj",
                "secondary_label": "",
                "default_title": "Group state comparison",
                "uses_groups": True,
                "uses_state_transition_modes": True,
                "uses_fdr": False,
                "uses_top_n": False,
                "uses_seed": False,
            },
        ),
        (
            "Group Effect Correlation",
            {
                "panel_id": "figure3B",
                "meaning": "Assess agreement between effect sizes from any two selected groups within each data layer.",
                "primary_label": "Group-specific feature result table",
                "primary_placeholder": "group_effect_correlation.csv",
                "primary_columns": "long: layer/omics_type, group, feature_id, effect/log2fc; or wide: effect_group_a, effect_group_b",
                "secondary_label": "",
                "default_title": "Group effect-size correlation",
                "uses_groups": True,
                "uses_fdr": False,
                "uses_top_n": False,
                "uses_seed": False,
            },
        ),
        (
            "Top Group-Divergent Features",
            {
                "panel_id": "figure3C",
                "meaning": "Highlight features with the largest effect-size differences between any two selected groups.",
                "primary_label": "Group-divergent feature table",
                "primary_placeholder": "top_group_divergent_features.csv",
                "primary_columns": "long: layer/omics_type, group, feature_id, effect/log2fc; or wide: effect_group_a, effect_group_b",
                "secondary_label": "",
                "default_title": "Top group-divergent features",
                "uses_groups": True,
                "uses_fdr": False,
                "uses_top_n": True,
                "uses_seed": False,
            },
        ),
        (
            "Group-Response Composition",
            {
                "panel_id": "figure3D",
                "meaning": "Compare concordant, group-specific, discordant, and unchanged response proportions for any two groups.",
                "primary_label": "Group-response composition table",
                "primary_placeholder": "group_response_composition.csv",
                "primary_columns": "long: layer/omics_type, group, feature_id, state/effect; or summary: layer/omics_type, response_pattern, proportion",
                "secondary_label": "",
                "default_title": "Group-response composition",
                "uses_groups": True,
                "uses_fdr": False,
                "uses_top_n": False,
                "uses_seed": False,
            },
        ),
        (
            "Pathway Significance Map",
            {
                "panel_id": "figure3E",
                "meaning": "Display combined pathway effect direction against statistical significance and omics support.",
                "primary_label": "Combined pathway result table",
                "primary_placeholder": "multiomics_pathway_summary.csv",
                "primary_columns": "pathway_id/pathway_name, NES, fdr; optional supporting_omics",
                "secondary_label": "",
                "default_title": "Combined pathway significance map",
                "uses_fdr": True,
                "uses_top_n": True,
                "uses_seed": False,
            },
        ),
        (
            "Cross-Omics Evidence Flow",
            {
                "panel_id": "figure4A",
                "meaning": "Connect omics-layer evidence to significant pathways and their combined direction consistency.",
                "primary_label": "Combined multi-omics pathway table",
                "primary_placeholder": "multiomics_pathway_summary.csv",
                "primary_columns": "pathway_id, pathway_name, fdr and per-layer pval columns",
                "secondary_label": "",
                "default_title": "Cross-omics pathway evidence flow",
                "uses_fdr": True,
                "uses_top_n": True,
                "uses_seed": False,
            },
        ),
        (
            "Pathway Similarity Network",
            {
                "panel_id": "figure4B",
                "meaning": "Reveal pathway modules connected by shared leading-edge genes, proteins, or metabolites.",
                "primary_label": "Pathway node table",
                "primary_placeholder": "multiomics_pathway_summary.csv",
                "primary_columns": "pathway_id, pathway_name, fdr; optional theme, direction_consistency",
                "secondary_label": "Pathway edge table",
                "secondary_placeholder": "pathway_similarity_edges.csv",
                "secondary_columns": "source, target; optional jaccard, shared_count",
                "default_title": "Leading-edge pathway similarity network",
                "uses_fdr": True,
                "uses_top_n": True,
                "uses_seed": True,
            },
        ),
        (
            "Leading-Edge Group Heatmap",
            {
                "panel_id": "figure4C",
                "meaning": "Compare effect sizes from any two selected groups for recurrent leading-edge features across significant pathways.",
                "primary_label": "Leading-edge feature table",
                "primary_placeholder": "leading_edge_group_heatmap.csv",
                "primary_columns": "long: layer/omics_type, group, feature_id, effect/log2fc; or wide: effect_group_a, effect_group_b",
                "secondary_label": "",
                "default_title": "Top leading-edge features",
                "uses_groups": True,
                "uses_fdr": False,
                "uses_top_n": True,
                "uses_seed": False,
            },
        ),
        (
            "Cross-Layer NES Profiles",
            {
                "panel_id": "figure4D",
                "meaning": "Track each pathway's normalized enrichment score across RNA, protein, and metabolite layers.",
                "primary_label": "Combined multi-omics pathway table",
                "primary_placeholder": "multiomics_pathway_summary.csv",
                "primary_columns": "pathway_name, fdr, transcriptome_NES, proteome_NES, metabolome_NES",
                "secondary_label": "",
                "default_title": "Cross-layer NES profiles",
                "uses_fdr": True,
                "uses_top_n": True,
                "uses_seed": False,
            },
        ),
    ]
)


# Old chart names remain callable so saved agent tasks and earlier plot-ready
# workflows do not break.  The GUI only exposes the neutral group-based names.
PANEL_ALIASES = {
    "Sex State Transitions": "Group State Comparison",
    "Sex log2FC Correlations": "Group Effect Correlation",
    "Top Sex-Divergent Features": "Top Group-Divergent Features",
    "Sex-Response Composition": "Group-Response Composition",
    "Leading-Edge Feature Heatmap": "Leading-Edge Group Heatmap",
}


# Stable snake-case names used by the Agent tool surface.  These names are
# intentionally separate from the user-facing chart titles so titles can be
# refined without breaking saved plans or external callers.
AGENT_PLOT_TYPE_TO_CHART = {
    "feature_signal_burden": "Feature Signal Burden",
    "pathway_overlap_upset": "Pathway Overlap UpSet",
    "pathway_omics_enrichment_matrix": "Pathway-Omics Enrichment Matrix",
    "group_state_comparison": "Group State Comparison",
    "group_effect_correlation": "Group Effect Correlation",
    "top_group_divergent_features": "Top Group-Divergent Features",
    "group_response_composition": "Group-Response Composition",
    "pathway_significance_map": "Pathway Significance Map",
    "cross_omics_evidence_flow": "Cross-Omics Evidence Flow",
    "pathway_similarity_network": "Pathway Similarity Network",
    "leading_edge_group_heatmap": "Leading-Edge Group Heatmap",
    "cross_layer_nes_profiles": "Cross-Layer NES Profiles",
    # Compatibility with the original sex-specific names.
    "sex_state_transitions": "Group State Comparison",
    "sex_log2fc_correlations": "Group Effect Correlation",
    "top_sex_divergent_features": "Top Group-Divergent Features",
    "sex_response_composition": "Group-Response Composition",
    "leading_edge_feature_heatmap": "Leading-Edge Group Heatmap",
}


def agent_panel_chart_name(plot_type):
    """Resolve an Agent plot_type or display title to a panel chart name."""
    token = re.sub(r"[^0-9a-z]+", "_", str(plot_type or "").strip().casefold()).strip("_")
    if token in AGENT_PLOT_TYPE_TO_CHART:
        return AGENT_PLOT_TYPE_TO_CHART[token]
    for chart_name in PANEL_SPECS:
        chart_token = re.sub(r"[^0-9a-z]+", "_", chart_name.casefold()).strip("_")
        if token == chart_token:
            return chart_name
    return None


def panel_chart_names():
    return list(PANEL_SPECS)


def panel_spec(chart_name):
    chart_name = PANEL_ALIASES.get(chart_name, chart_name)
    if chart_name not in PANEL_SPECS:
        raise ValueError(f"Unknown multi-omics figure type: {chart_name}")
    return dict(PANEL_SPECS[chart_name])


def panel_style_spec(chart_name):
    """Return GUI/Agent-safe style controls for one selected chart."""
    chart_name = PANEL_ALIASES.get(chart_name, chart_name)
    panel_spec(chart_name)
    config = PANEL_STYLE_CONFIG.get(chart_name, {})
    color_keys = tuple(config.get("colors", COMMON_STYLE_KEYS))
    return {
        "color_elements": [
            {
                "key": key,
                "label": STYLE_COLOR_LABELS.get(key, key.replace("_", " ").title()),
                "default": STYLE_COLOR_DEFAULTS[key],
            }
            for key in color_keys
        ],
        "uses_point_scale": bool(config.get("point_scale")),
        "uses_line_scale": bool(config.get("line_scale")),
        "uses_opacity": bool(config.get("opacity")),
        "uses_grid": bool(config.get("grid")),
        "defaults": {
            "title_fontsize": 14.0,
            "label_fontsize": 10.0,
            "tick_fontsize": 9.0,
            "legend_fontsize": 8.0,
            "point_scale": 1.0,
            "line_scale": 1.0,
            "alpha": 0.85,
            "show_grid": True,
            "figure_width": 0.0,
            "figure_height": 0.0,
        },
    }


def _bounded_style_number(value, default, lower, upper):
    try:
        value = float(value)
    except (TypeError, ValueError):
        value = float(default)
    if not math.isfinite(value):
        value = float(default)
    return min(float(upper), max(float(lower), value))


def _style_bool(value, default=True):
    if value is None:
        return bool(default)
    if isinstance(value, str):
        token = value.strip().casefold()
        if token in {"false", "0", "no", "off"}:
            return False
        if token in {"true", "1", "yes", "on"}:
            return True
    return bool(value)


def resolve_panel_style(chart_name, style=None):
    """Validate and complete a panel style without mutating global palettes."""
    spec = panel_style_spec(chart_name)
    supplied = dict(style or {})
    supplied_colors = supplied.get("element_colors") or supplied.get("colors") or {}
    if not isinstance(supplied_colors, dict):
        supplied_colors = {}
    colors = dict(STYLE_COLOR_DEFAULTS)
    for key, value in supplied_colors.items():
        if key in colors and is_color_like(value):
            colors[key] = str(value)

    defaults = spec["defaults"]
    return {
        "element_colors": colors,
        "title_fontsize": _bounded_style_number(
            supplied.get("title_fontsize"), defaults["title_fontsize"], 6, 40
        ),
        "label_fontsize": _bounded_style_number(
            supplied.get("label_fontsize"), defaults["label_fontsize"], 5, 30
        ),
        "tick_fontsize": _bounded_style_number(
            supplied.get("tick_fontsize"), defaults["tick_fontsize"], 5, 24
        ),
        "legend_fontsize": _bounded_style_number(
            supplied.get("legend_fontsize"), defaults["legend_fontsize"], 5, 24
        ),
        "point_scale": _bounded_style_number(
            supplied.get("point_scale"), defaults["point_scale"], 0.2, 5.0
        ),
        "line_scale": _bounded_style_number(
            supplied.get("line_scale", supplied.get("line_width_scale")),
            defaults["line_scale"],
            0.2,
            5.0,
        ),
        "alpha": _bounded_style_number(
            supplied.get("alpha", supplied.get("opacity")), defaults["alpha"], 0.05, 1.0
        ),
        "show_grid": _style_bool(supplied.get("show_grid"), defaults["show_grid"]),
        # Zero is intentionally preserved as the Auto size sentinel.
        "figure_width": _bounded_style_number(
            supplied.get("figure_width"), defaults["figure_width"], 0.0, 24.0
        ),
        "figure_height": _bounded_style_number(
            supplied.get("figure_height"), defaults["figure_height"], 0.0, 20.0
        ),
    }


def _required(frame, columns, table_name):
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise ValueError(f"{table_name} is missing required column(s): {', '.join(missing)}")


def _numeric(frame, columns):
    result = frame.copy()
    for column in columns:
        if column in result.columns:
            result[column] = pd.to_numeric(result[column], errors="coerce")
    return result


def _omics(value):
    text = str(value or "").strip().casefold()
    aliases = {
        "rna": "transcriptome",
        "transcriptomics": "transcriptome",
        "transcriptome": "transcriptome",
        "protein": "proteome",
        "proteomics": "proteome",
        "proteome": "proteome",
        "metabolite": "metabolome",
        "metabolomics": "metabolome",
        "metabolome": "metabolome",
    }
    return aliases.get(text, text)


def _column(frame, *candidates):
    """Return the first matching column, case-insensitively."""
    lookup = {str(column).strip().casefold(): column for column in frame.columns}
    for candidate in candidates:
        match = lookup.get(str(candidate).strip().casefold())
        if match is not None:
            return match
    return None


def _normalise_layers(frame):
    """Expose any omics/data-layer column through the internal omics_type name."""
    result = frame.copy()
    layer_col = _column(result, "omics_type", "layer", "omics", "data_layer")
    if layer_col is None:
        result["omics_type"] = "all features"
    elif layer_col != "omics_type":
        result["omics_type"] = result[layer_col]
    result["omics_type"] = result["omics_type"].map(_omics).replace("", "all features")
    return result


def _ordered_layers(data):
    present = [item for item in data["omics_type"].dropna().astype(str).unique() if item]
    return [item for item in OMICS_ORDER if item in present] + [
        item for item in present if item not in OMICS_ORDER
    ]


def _layer_label(value):
    return OMICS_LABEL.get(value, str(value).replace("_", " ").title())


def _layer_short(value):
    return OMICS_SHORT.get(value, str(value).replace("_", " ").title())


def _layer_color(value, style=None):
    colors = (style or {}).get("element_colors", STYLE_COLOR_DEFAULTS)
    custom_key = f"omics_{value}"
    if custom_key in colors:
        return colors[custom_key]
    if value in OMICS_COLOR:
        return OMICS_COLOR[value]
    text = str(value)
    index = sum((position + 1) * ord(character) for position, character in enumerate(text)) % 20
    return plt.get_cmap("tab20")(index)


def _group_column(frame):
    return _column(frame, "group", "condition", "comparison_group", "cohort")


def _effect_column(frame):
    return _column(frame, "effect", "log2fc", "log2FoldChange", "estimate", "fold_change")


def _state_column(frame):
    return _column(frame, "state", "response_state", "status", "direction")


def _feature_column(frame, required=True):
    column = _column(frame, "feature_label", "feature_name", "feature_key", "feature", "feature_id", "gene", "id")
    if column is None and required:
        raise ValueError(
            "Feature table requires feature_id, feature_name, feature_label, feature_key, feature, gene, or id."
        )
    return column


def _normalise_requested_group(values, requested):
    requested = str(requested or "").strip()
    if not requested or requested.casefold() in {"group a", "group b"}:
        return None
    folded = requested.casefold()
    for value in values:
        if str(value).strip().casefold() == folded:
            return value
    aliases = {
        "male": {"male", "m"},
        "female": {"female", "f"},
    }
    for canonical, choices in aliases.items():
        if folded == canonical:
            for value in values:
                if str(value).strip().casefold() in choices:
                    return value
    return None


def _resolve_groups(frame, group_a=None, group_b=None):
    """Resolve two actual group values and their display labels from long data."""
    group_col = _group_column(frame)
    if group_col is None:
        return None, None, str(group_a or "Group A"), str(group_b or "Group B")
    values = [value for value in frame[group_col].dropna().unique()]
    if len(values) < 2:
        raise ValueError(f"Long-format group comparison requires at least two values in '{group_col}'.")
    actual_a = _normalise_requested_group(values, group_a)
    actual_b = _normalise_requested_group(values, group_b)
    if actual_a is None:
        actual_a = values[0]
    if actual_b is None:
        actual_b = next((value for value in values if value != actual_a), None)
    if actual_b is None or actual_a == actual_b:
        raise ValueError("Group A and Group B must be two different values.")
    return actual_a, actual_b, str(actual_a), str(actual_b)


def _wide_pair_column(frame, group_label, kind, side):
    token = re.sub(r"[^0-9A-Za-z]+", "_", str(group_label or "")).strip("_")
    bases = ("effect", "log2fc", "log2FoldChange") if kind == "effect" else ("state", "status", "direction")
    candidates = []
    if token and token.casefold() not in {"group_a", "group_b"}:
        for base in bases:
            candidates.extend((f"{base}_{token}", f"{token}_{base}"))
    for base in bases:
        candidates.extend((f"{base}_group_{side}", f"group_{side}_{base}"))
    if kind == "effect":
        candidates.extend(("log2fc_male", "male_log2fc") if side == "a" else ("log2fc_female", "female_log2fc"))
    else:
        candidates.append("state_male" if side == "a" else "state_female")
    return _column(frame, *candidates)


def _prepare_pairwise_effects(primary, group_a=None, group_b=None, require_feature=False):
    """Convert supported long/wide pairwise schemas to two neutral effect columns."""
    data = _normalise_layers(primary)
    group_col = _group_column(data)
    if group_col is not None:
        feature_col = _feature_column(data, required=True)
        effect_col = _effect_column(data)
        if effect_col is None:
            raise ValueError("Long-format group data require an effect or log2fc column.")
        actual_a, actual_b, label_a, label_b = _resolve_groups(data, group_a, group_b)
        selected = data.loc[data[group_col].isin([actual_a, actual_b])].copy()
        selected[effect_col] = pd.to_numeric(selected[effect_col], errors="coerce")
        index_cols = ["omics_type", feature_col]
        pivot = selected.pivot_table(index=index_cols, columns=group_col, values=effect_col, aggfunc="mean")
        if actual_a not in pivot.columns or actual_b not in pivot.columns:
            raise ValueError(f"No paired effect values were found for {label_a} and {label_b}.")
        result = pivot[[actual_a, actual_b]].reset_index().rename(
            columns={feature_col: "feature_label", actual_a: "effect_group_a", actual_b: "effect_group_b"}
        )
        for extra in ("priority", "pathway_occurrence"):
            extra_col = _column(selected, extra)
            if extra_col is not None:
                extra_values = selected.groupby(index_cols, as_index=False)[extra_col].max().rename(
                    columns={feature_col: "feature_label", extra_col: extra}
                )
                result = result.merge(extra_values, on=["omics_type", "feature_label"], how="left")
        return result, label_a, label_b

    label_a = str(group_a or "Group A")
    label_b = str(group_b or "Group B")
    column_a = _wide_pair_column(data, label_a, "effect", "a")
    column_b = _wide_pair_column(data, label_b, "effect", "b")
    if column_a is None or column_b is None:
        raise ValueError(
            "Wide group data require effect_group_a/effect_group_b (or legacy male/female log2FC) columns."
        )
    if column_a in {"log2fc_male", "male_log2fc"} and not group_a:
        label_a = "Male"
    if column_b in {"log2fc_female", "female_log2fc"} and not group_b:
        label_b = "Female"
    data = _numeric(data, [column_a, column_b, "priority", "pathway_occurrence"])
    data["effect_group_a"] = data[column_a]
    data["effect_group_b"] = data[column_b]
    feature_col = _feature_column(data, required=require_feature)
    if feature_col is None:
        data["feature_label"] = [f"Feature_{index + 1}" for index in range(len(data))]
    elif feature_col != "feature_label":
        data["feature_label"] = data[feature_col]
    return data, label_a, label_b


def _normalise_state(value):
    if pd.isna(value):
        return np.nan
    text = re.sub(r"[\s-]+", "_", str(value or "").strip().casefold())
    aliases = {
        "upregulated": "up",
        "up_regulated": "up",
        "positive": "up",
        "downregulated": "down",
        "down_regulated": "down",
        "negative": "down",
        "unchanged": "no_change",
        "nochange": "no_change",
        "stable": "no_change",
        "ns": "no_change",
        "not_significant": "no_change",
    }
    return aliases.get(text, text)


def _prepare_pairwise_states(primary, group_a=None, group_b=None):
    """Return paired feature states, or an already aggregated neutral summary."""
    data = _normalise_layers(primary)
    group_col = _group_column(data)
    if group_col is not None:
        feature_col = _feature_column(data, required=True)
        state_col = _state_column(data)
        if state_col is None:
            raise ValueError("Long-format state comparison requires a state/status/direction column.")
        actual_a, actual_b, label_a, label_b = _resolve_groups(data, group_a, group_b)
        selected = data.loc[data[group_col].isin([actual_a, actual_b])].copy()
        selected[state_col] = selected[state_col].map(_normalise_state)
        pivot = selected.pivot_table(
            index=["omics_type", feature_col], columns=group_col, values=state_col, aggfunc="first"
        )
        if actual_a not in pivot.columns or actual_b not in pivot.columns:
            raise ValueError(f"No paired state values were found for {label_a} and {label_b}.")
        paired = pivot[[actual_a, actual_b]].reset_index().rename(
            columns={feature_col: "feature_label", actual_a: "state_group_a", actual_b: "state_group_b"}
        )
        return paired, label_a, label_b, False

    label_a = str(group_a or "Group A")
    label_b = str(group_b or "Group B")
    column_a = _wide_pair_column(data, label_a, "state", "a")
    column_b = _wide_pair_column(data, label_b, "state", "b")
    if column_a is None or column_b is None:
        raise ValueError(
            "State comparison requires long group/state data or state_group_a/state_group_b summary columns."
        )
    if column_a == "state_male" and not group_a:
        label_a = "Male"
    if column_b == "state_female" and not group_b:
        label_b = "Female"
    data["state_group_a"] = data[column_a].map(_normalise_state)
    data["state_group_b"] = data[column_b].map(_normalise_state)
    aggregated = _column(data, "count") is not None
    if aggregated:
        data = _numeric(data, ["count"])
    return data, label_a, label_b, aggregated


def _normalise_comparison_mode(value):
    token = re.sub(r"[^0-9a-z]+", "_", str(value or "pairwise").strip().casefold()).strip("_")
    aliases = {
        "pair": "pairwise",
        "two_group": "pairwise",
        "two_groups": "pairwise",
        "group_comparison": "pairwise",
        "time": "time_course",
        "timecourse": "time_course",
        "time_series": "time_course",
        "trajectory": "time_course",
        "trajectory_cluster": "trajectory_cluster",
        "trajectory_clustering": "trajectory_cluster",
        "graphical_cluster": "trajectory_cluster",
        "graphical_clustering": "trajectory_cluster",
        "complete_trajectory": "trajectory_cluster",
        "periodic": "cyclic",
        "cycle": "cyclic",
        "phase": "cyclic",
    }
    mode = aliases.get(token, token)
    if mode not in {"pairwise", "time_course", "trajectory_cluster", "cyclic"}:
        raise ValueError(
            "comparison_mode must be pairwise, time_course, trajectory_cluster, or cyclic."
        )
    return mode


def _option_values(value):
    """Parse GUI/Agent list-like controls while retaining display labels."""
    if value is None:
        return []
    if isinstance(value, str):
        return [
            item.strip()
            for item in re.split(r"\s*(?:,|;|\||->|→|\n)\s*", value)
            if item.strip()
        ]
    if isinstance(value, (list, tuple, set, pd.Index, np.ndarray)):
        return [str(item).strip() for item in value if str(item).strip()]
    text = str(value).strip()
    return [text] if text else []


def _requested_column(frame, requested, aliases, label, required=False):
    if str(requested or "").strip():
        column = _column(frame, str(requested).strip())
        if column is None:
            raise ValueError(f"{label} column '{requested}' was not found in the input table.")
        return column
    column = _column(frame, *aliases)
    if required and column is None:
        raise ValueError(f"Time-course state data require a {label} column ({', '.join(aliases)}).")
    return column


def _time_sort_key(value):
    text = str(value).strip()
    folded = text.casefold()
    if folded in {"control", "baseline", "base", "t0", "time0", "week0", "0w", "0"}:
        return (0, 0.0, folded)
    match = re.search(r"[-+]?\d+(?:\.\d+)?", folded)
    if match:
        number = float(match.group())
        unit_rank = 0
        if any(unit in folded for unit in ("min", "minute")):
            unit_rank = 1
        elif any(unit in folded for unit in ("hour", "hr")) or re.search(r"\d\s*h\b", folded):
            unit_rank = 2
        elif any(unit in folded for unit in ("day",)) or re.search(r"\d\s*d\b", folded):
            unit_rank = 3
        elif any(unit in folded for unit in ("week", "wk")) or re.search(r"\d\s*w\b", folded):
            unit_rank = 4
        elif any(unit in folded for unit in ("month", "mo")):
            unit_rank = 5
        return (1, unit_rank * 1_000_000.0 + number, folded)
    return (2, 0.0, folded)


def _resolve_time_order(values, requested=None):
    actual = [str(value).strip() for value in values if str(value).strip()]
    actual = list(dict.fromkeys(actual))
    requested_values = _option_values(requested)
    if requested_values:
        lookup = {value.casefold(): value for value in actual}
        missing = [value for value in requested_values if value.casefold() not in lookup]
        if missing:
            raise ValueError("Time order contains value(s) absent from the input: " + ", ".join(missing))
        ordered = [lookup[value.casefold()] for value in requested_values]
    else:
        ordered = sorted(actual, key=_time_sort_key)
    ordered = list(dict.fromkeys(ordered))
    if len(ordered) < 2:
        raise ValueError("Time-course state trajectories require at least two distinct time points.")
    return ordered


def _normalise_missing_policy(value):
    token = re.sub(r"[^0-9a-z]+", "_", str(value or "break").strip().casefold()).strip("_")
    aliases = {
        "break_trajectory": "break",
        "break_lines": "break",
        "complete_cases": "complete",
        "complete_case": "complete",
        "unknown": "unknown",
        "treat_as_unknown": "unknown",
    }
    policy = aliases.get(token, token)
    if policy not in {"break", "complete", "unknown"}:
        raise ValueError("missing_policy must be break, complete, or unknown.")
    return policy


def _normalise_transition_metric(value):
    token = str(value or "count").strip().casefold().replace(" ", "_")
    aliases = {"counts": "count", "percent": "percentage", "proportion": "percentage"}
    metric = aliases.get(token, token)
    if metric not in {"count", "percentage"}:
        raise ValueError("transition_metric must be count or percentage.")
    return metric


def _prepare_timecourse_states(
    primary,
    comparison_mode="time_course",
    time_col=None,
    time_order=None,
    stratify_col=None,
    strata=None,
    state_col=None,
    state_source="auto",
    effect_col=None,
    significance_col=None,
    significance_threshold=0.05,
    abs_log2fc_threshold=0.5,
    missing_policy="break",
    transition_metric="count",
    min_transition_count=1,
):
    """Build auditable node/edge tables for a longitudinal state trajectory."""
    mode = _normalise_comparison_mode(comparison_mode)
    if mode == "pairwise":
        raise ValueError("Pairwise data must use the pairwise state-comparison preparation path.")
    if mode == "trajectory_cluster":
        # This function prepares feature-level states and adjacent transitions.
        # Full-sequence clustering is applied by _prepare_trajectory_clusters.
        mode = "time_course"
    policy = _normalise_missing_policy(missing_policy)
    metric = _normalise_transition_metric(transition_metric)
    data = _normalise_layers(primary)
    # Trajectories require a stable identity key. A human-readable label is
    # not necessarily unique (for example the same metabolite measured on a
    # targeted and an untargeted platform), so prefer feature_id/key before
    # falling back to display-name columns.
    feature_col = _column(
        data,
        "feature_id",
        "feature_key",
        "id",
        "gene",
        "feature_name",
        "feature_label",
        "feature",
    )
    if feature_col is None:
        feature_col = _feature_column(data, required=True)
    time_column = _requested_column(
        data,
        time_col,
        ("timepoint", "time_point", "time", "phase", "week", "visit", "age"),
        "time-point",
        required=True,
    )
    stratum_column = _requested_column(
        data,
        stratify_col,
        ("sex", "stratum", "subgroup"),
        "stratification",
        required=False,
    )
    if _option_values(strata) and stratum_column is None:
        raise ValueError("strata were provided but no stratify_col was found or selected.")

    data = data.copy()
    data["_feature"] = data[feature_col].astype(str).str.strip()
    feature_label_col = _column(
        data,
        "feature_label",
        "feature_name",
        "gene_name",
        "symbol",
        "protein_name",
        "metabolite_name",
    )
    if feature_label_col is None:
        data["_feature_label"] = data["_feature"]
    else:
        data["_feature_label"] = data[feature_label_col].astype(str).str.strip()
        data.loc[data["_feature_label"].eq(""), "_feature_label"] = data["_feature"]
    data["_time"] = data[time_column].astype(str).str.strip()
    data = data.loc[data["_feature"].ne("") & data["_time"].ne("")].copy()
    if stratum_column is None:
        data["_stratum"] = "All"
        stratum_label = "Stratum"
    else:
        data["_stratum"] = data[stratum_column].astype(str).str.strip().replace("", "Unknown")
        stratum_label = str(stratum_column)

    available_strata = list(dict.fromkeys(data["_stratum"].tolist()))
    requested_strata = _option_values(strata)
    if requested_strata:
        lookup = {value.casefold(): value for value in available_strata}
        missing_strata = [value for value in requested_strata if value.casefold() not in lookup]
        if missing_strata:
            raise ValueError("Selected strata were not found: " + ", ".join(missing_strata))
        stratum_order = [lookup[value.casefold()] for value in requested_strata]
        data = data.loc[data["_stratum"].isin(stratum_order)].copy()
    else:
        stratum_order = available_strata or ["All"]

    source = re.sub(r"[^0-9a-z]+", "_", str(state_source or "auto").casefold()).strip("_")
    if source in {"use_existing", "existing_column"}:
        source = "existing"
    if source in {"calculate", "derived", "statistics"}:
        source = "derive"
    if source not in {"auto", "existing", "derive"}:
        raise ValueError("state_source must be auto, existing, or derive.")
    state_column = _requested_column(
        data,
        state_col,
        ("state", "response_state", "status", "direction"),
        "state",
        required=False,
    )
    effect_column = None
    significance_column = None
    if source == "auto":
        source = "existing" if state_column is not None else "derive"

    if source == "existing":
        if state_column is None:
            raise ValueError("Existing-state mode requires a state/status/direction column.")
        data["_state"] = data[state_column].map(_normalise_state)
        invalid_states = sorted(
            value for value in data["_state"].dropna().unique() if value not in {"up", "no_change", "down"}
        )
        if invalid_states:
            raise ValueError(
                "State column contains unsupported value(s): "
                + ", ".join(map(str, invalid_states[:8]))
                + ". Use Up, Down, or No change."
            )
    else:
        effect_column = _requested_column(
            data,
            effect_col,
            ("effect", "log2fc", "log2FoldChange", "estimate", "fold_change"),
            "effect",
            required=True,
        )
        # Blank is an intentional "do not filter by significance" choice.
        # GUI loading may preselect padj/pvalue, but the backend never silently
        # substitutes one significance family for another.
        significance_column = (
            _requested_column(data, significance_col, (), "significance", required=False)
            if str(significance_col or "").strip()
            else None
        )
        effect = pd.to_numeric(data[effect_column], errors="coerce")
        threshold = max(0.0, float(abs_log2fc_threshold))
        significant = effect.notna()
        if significance_column is not None:
            significance = pd.to_numeric(data[significance_column], errors="coerce")
            significant &= significance.le(float(significance_threshold))
        data["_state"] = "no_change"
        data.loc[significant & effect.ge(threshold) & effect.gt(0), "_state"] = "up"
        data.loc[significant & effect.le(-threshold) & effect.lt(0), "_state"] = "down"
        data.loc[effect.isna(), "_state"] = np.nan

    ordered_times = _resolve_time_order(data["_time"].dropna().unique(), time_order)
    data = data.loc[data["_time"].isin(ordered_times)].copy()
    if mode == "cyclic" and len(ordered_times) < 3:
        raise ValueError("Cyclic trajectories require at least three ordered phases.")

    key_columns = ["omics_type", "_stratum", "_feature", "_time"]
    conflict = data.groupby(key_columns, dropna=False)["_state"].nunique(dropna=True)
    if conflict.gt(1).any():
        example = conflict.loc[conflict.gt(1)].index[0]
        raise ValueError(
            "Conflicting states were found for the same layer/stratum/feature/time point: "
            + " / ".join(map(str, example))
        )
    data = data.drop_duplicates(key_columns, keep="first")

    minimum_count = max(1, int(min_transition_count))
    node_rows = []
    transition_rows = []
    layers = _ordered_layers(data)
    for layer in layers:
        for stratum in stratum_order:
            subset = data.loc[data["omics_type"].eq(layer) & data["_stratum"].eq(stratum)]
            if subset.empty:
                continue
            matrix = subset.pivot(index="_feature", columns="_time", values="_state").reindex(columns=ordered_times)
            if policy == "complete":
                matrix = matrix.dropna(how="any")
            elif policy == "unknown":
                matrix = matrix.fillna("missing")
            if matrix.empty:
                continue
            display_times = list(ordered_times)
            if mode == "cyclic":
                display_times.append(ordered_times[0])
            for position, time_value in enumerate(display_times):
                series = matrix[time_value]
                for state, count in series.dropna().value_counts().items():
                    node_rows.append(
                        {
                            "omics_type": layer,
                            "stratum": stratum,
                            "timepoint": time_value,
                            "time_index": position,
                            "state": state,
                            "count": int(count),
                            "cycle_repeat": bool(mode == "cyclic" and position == len(display_times) - 1),
                        }
                    )
            for position in range(len(display_times) - 1):
                time_from = display_times[position]
                time_to = display_times[position + 1]
                pair = matrix[[time_from, time_to]].dropna()
                pair_total = int(len(pair))
                if pair_total == 0:
                    continue
                counts = pair.groupby([time_from, time_to], dropna=False).size()
                for (state_from, state_to), count in counts.items():
                    count = int(count)
                    if count < minimum_count:
                        continue
                    transition_rows.append(
                        {
                            "omics_type": layer,
                            "stratum": stratum,
                            "time_from": time_from,
                            "time_to": time_to,
                            "time_index_from": position,
                            "time_index_to": position + 1,
                            "state_from": state_from,
                            "state_to": state_to,
                            "count": count,
                            "paired_total": pair_total,
                            "percentage": count / pair_total,
                            "metric_value": count if metric == "count" else count / pair_total,
                            "cycle_return": bool(mode == "cyclic" and position == len(display_times) - 2),
                        }
                    )
    nodes = pd.DataFrame(node_rows)
    transitions = pd.DataFrame(transition_rows)
    if nodes.empty:
        raise ValueError("No valid state nodes remain after applying the selected time points and missing-value policy.")
    if transitions.empty:
        raise ValueError("No adjacent state transitions remain after applying the selected filters.")
    feature_states = data[
        ["omics_type", "_stratum", "_feature", "_feature_label", "_time", "_state"]
    ].rename(
        columns={
            "_stratum": "stratum",
            "_feature": "feature_id",
            "_feature_label": "feature_label",
            "_time": "timepoint",
            "_state": "state",
        }
    )
    return {
        "mode": mode,
        "nodes": nodes,
        "transitions": transitions,
        "feature_states": feature_states.reset_index(drop=True),
        "time_order": ordered_times,
        "display_time_order": list(ordered_times) + ([ordered_times[0]] if mode == "cyclic" else []),
        "strata": [value for value in stratum_order if value in set(nodes["stratum"])],
        "stratify_label": stratum_label,
        "resolved_time_col": str(time_column),
        "resolved_stratify_col": str(stratum_column) if stratum_column is not None else None,
        "resolved_state_source": source,
        "resolved_state_col": str(state_column) if state_column is not None else None,
        "resolved_effect_col": str(effect_column) if effect_column is not None else None,
        "resolved_significance_col": str(significance_column) if significance_column is not None else None,
        "layers": _ordered_layers(nodes),
        "missing_policy": policy,
        "transition_metric": metric,
    }


def _joint_response_state(state_a, state_b):
    """Combine two group-specific states without hiding opposite directions."""
    if pd.isna(state_a) or pd.isna(state_b):
        return "missing"
    state_a = _normalise_state(state_a)
    state_b = _normalise_state(state_b)
    if state_a == "up" and state_b == "up":
        return "both_up"
    if state_a == "down" and state_b == "down":
        return "both_down"
    if state_a == "up" and state_b == "no_change":
        return "group_a_only_up"
    if state_b == "up" and state_a == "no_change":
        return "group_b_only_up"
    if state_a == "down" and state_b == "no_change":
        return "group_a_only_down"
    if state_b == "down" and state_a == "no_change":
        return "group_b_only_down"
    if state_a == "no_change" and state_b == "no_change":
        return "no_change"
    if state_a == "up" and state_b == "down":
        return "group_a_up_group_b_down"
    if state_a == "down" and state_b == "up":
        return "group_a_down_group_b_up"
    return "missing"


def _joint_state_label(state, label_a, label_b):
    labels = {
        "group_b_only_up": f"{label_b} only up",
        "both_up": "Both up",
        "group_a_only_up": f"{label_a} only up",
        "no_change": "No change",
        "group_b_only_down": f"{label_b} only down",
        "both_down": "Both down",
        "group_a_only_down": f"{label_a} only down",
        "group_a_up_group_b_down": f"{label_a} up / {label_b} down",
        "group_a_down_group_b_up": f"{label_a} down / {label_b} up",
        "missing": "Missing",
    }
    return labels.get(state, str(state).replace("_", " ").title())


def _joint_state_color(style, state):
    if state in {"group_b_only_up", "both_up", "group_a_only_up"}:
        return _style_color(style, "state_up")
    if state in {"group_b_only_down", "both_down", "group_a_only_down"}:
        return _style_color(style, "state_down")
    if state == "no_change":
        return _style_color(style, "state_no_change")
    if state == "missing":
        return _style_color(style, "state_missing")
    return _style_color(style, "pattern_discordant", PATTERN_COLOR["discordant"])


def _prepare_trajectory_clusters(
    primary,
    time_col=None,
    time_order=None,
    stratify_col=None,
    strata=None,
    state_col=None,
    state_source="auto",
    effect_col=None,
    significance_col=None,
    significance_threshold=0.05,
    abs_log2fc_threshold=0.5,
    missing_policy="complete",
    top_n=5,
    min_cluster_size=1,
    top_n_per_omics=False,
):
    """Cluster complete feature trajectories after joining exactly two groups.

    Each feature is represented by one joint-state sequence across every
    selected time point.  Identical sequences within the same omics layer are
    one graphical trajectory cluster.  Ranking therefore refers to complete
    paths, not independently aggregated adjacent edges.
    """
    prepared = _prepare_timecourse_states(
        primary,
        comparison_mode="time_course",
        time_col=time_col,
        time_order=time_order,
        stratify_col=stratify_col,
        strata=strata,
        state_col=state_col,
        state_source=state_source,
        effect_col=effect_col,
        significance_col=significance_col,
        significance_threshold=significance_threshold,
        abs_log2fc_threshold=abs_log2fc_threshold,
        missing_policy="break",
        transition_metric="count",
        min_transition_count=1,
    )
    selected_strata = list(prepared["strata"])
    if prepared["resolved_stratify_col"] is None or len(selected_strata) != 2:
        raise ValueError(
            "Graphical trajectory clustering requires stratify_col and exactly two ordered "
            "strata values, for example strata=[Male, Female]."
        )
    label_a, label_b = selected_strata
    ordered_times = list(prepared["time_order"])
    policy = _normalise_missing_policy(missing_policy)
    states = prepared["feature_states"].copy()
    member_rows = []

    for layer in prepared["layers"]:
        layer_states = states.loc[states["omics_type"].eq(layer)].copy()
        if layer_states.empty:
            continue
        label_lookup = (
            layer_states.drop_duplicates("feature_id")
            .set_index("feature_id")["feature_label"]
            .to_dict()
        )
        matrix = layer_states.pivot(
            index="feature_id",
            columns=["stratum", "timepoint"],
            values="state",
        )
        for feature_id, values in matrix.iterrows():
            joint_states = []
            has_missing = False
            for time_value in ordered_times:
                state_a = values.get((label_a, time_value), np.nan)
                state_b = values.get((label_b, time_value), np.nan)
                joint_state = _joint_response_state(state_a, state_b)
                has_missing = has_missing or joint_state == "missing"
                joint_states.append(joint_state)
            if policy == "complete" and has_missing:
                continue
            row = {
                "omics_type": layer,
                "feature_id": str(feature_id),
                "feature_label": str(label_lookup.get(feature_id, feature_id)),
                "trajectory_key": " > ".join(joint_states),
            }
            for time_value, joint_state in zip(ordered_times, joint_states):
                row[f"state_{time_value}"] = joint_state
            member_rows.append(row)

    members = pd.DataFrame(member_rows)
    if members.empty:
        raise ValueError(
            "No complete two-group feature trajectories remain after applying the selected time points."
        )
    state_columns = [f"state_{time_value}" for time_value in ordered_times]
    # A graphical cluster is one unique complete state sequence, regardless of
    # assay. Per-omics counts are retained as an audit breakdown, while each
    # selected cluster is rendered once using its dominant assay colour. This
    # avoids turning Top N clusters into as many as N x assay visible paths.
    members["cluster_group"] = (
        members["omics_type"].astype(str) + "::" + members["trajectory_key"].astype(str)
        if top_n_per_omics
        else members["trajectory_key"]
    )
    summary = (
        members.groupby("cluster_group", as_index=False, sort=False)
        .agg(
            feature_count=("feature_id", "size"),
            supporting_omics=("omics_type", "nunique"),
            trajectory_key=("trajectory_key", "first"),
            dominant_layer=("omics_type", "first"),
            **{column: (column, "first") for column in state_columns},
        )
    )
    cluster_omics = (
        members.groupby(["cluster_group", "omics_type"], as_index=False)
        .size()
        .rename(columns={"size": "omics_feature_count"})
    )
    breakdown = {}
    for cluster_group, subset in cluster_omics.groupby("cluster_group", sort=False):
        breakdown[cluster_group] = "; ".join(
            f"{row.omics_type}={int(row.omics_feature_count)}"
            for row in subset.itertuples(index=False)
        )
    summary["omics_counts"] = summary["cluster_group"].map(breakdown)
    dominant_omics = (
        cluster_omics.sort_values(
            ["cluster_group", "omics_feature_count", "omics_type"],
            ascending=[True, False, True],
            kind="mergesort",
        )
        .drop_duplicates("cluster_group")
        .set_index("cluster_group")
    )
    summary["dominant_omics"] = summary["cluster_group"].map(dominant_omics["omics_type"])
    summary["dominant_omics_feature_count"] = summary["cluster_group"].map(
        dominant_omics["omics_feature_count"]
    )
    summary = summary.sort_values(
        ["feature_count", "supporting_omics", "trajectory_key"],
        ascending=[False, False, True],
        kind="mergesort",
    ).reset_index(drop=True)
    summary["overall_rank"] = np.arange(1, len(summary) + 1)
    summary["cluster_id"] = [f"TC{index:04d}" for index in summary["overall_rank"]]
    minimum = max(1, int(min_cluster_size))
    candidates = summary.loc[summary["feature_count"].ge(minimum)].copy()
    if top_n_per_omics:
        eligible = pd.concat(
            [subset.head(max(1, int(top_n))) for _, subset in candidates.groupby("dominant_omics", sort=False)],
            ignore_index=True,
        )
        eligible = eligible.sort_values(
            ["dominant_omics", "overall_rank"], kind="mergesort"
        ).reset_index(drop=True)
    else:
        eligible = candidates.head(max(1, int(top_n))).copy()
    if eligible.empty:
        raise ValueError("No trajectory cluster meets the selected minimum cluster size.")
    selected_ids = set(eligible["cluster_id"])
    summary["selected"] = summary["cluster_id"].isin(selected_ids)
    eligible["display_rank"] = np.arange(1, len(eligible) + 1)
    display_rank = eligible.set_index("cluster_id")["display_rank"].to_dict()
    members = members.merge(
        summary[["cluster_group", "cluster_id", "overall_rank", "feature_count", "selected"]],
        on="cluster_group",
        how="left",
    )
    members["display_rank"] = members["cluster_id"].map(display_rank)
    cluster_omics = cluster_omics.merge(
        summary[["cluster_group", "cluster_id", "overall_rank", "selected"]],
        on="cluster_group",
        how="left",
    )
    cluster_omics["display_rank"] = cluster_omics["cluster_id"].map(display_rank)

    # Nodes summarize every complete feature trajectory, while path ribbons
    # remain restricted to the selected Top N clusters.  This mirrors the
    # graphical-clustering view: all observed states stay visible even when a
    # less frequent complete path is not among the highlighted trajectories.
    node_rows = []
    for cluster in summary.itertuples(index=False):
        cluster_states = [getattr(cluster, column) for column in state_columns]
        is_selected = bool(cluster.selected)
        for time_index, (time_value, joint_state) in enumerate(zip(ordered_times, cluster_states)):
            node_rows.append(
                {
                    "timepoint": time_value,
                    "time_index": time_index,
                    "state": joint_state,
                    "count": int(cluster.feature_count),
                    "selected_feature_count": int(cluster.feature_count) if is_selected else 0,
                    "selected": is_selected,
                    "cluster_id": cluster.cluster_id,
                    "display_rank": display_rank.get(cluster.cluster_id, np.nan),
                }
            )

    path_rows = []
    for cluster in eligible.itertuples(index=False):
        cluster_states = [getattr(cluster, column) for column in state_columns]
        for time_index in range(len(ordered_times) - 1):
            path_rows.append(
                {
                    "cluster_id": cluster.cluster_id,
                    "display_rank": int(display_rank[cluster.cluster_id]),
                    "omics_type": cluster.dominant_omics,
                    "dominant_omics": cluster.dominant_omics,
                    "dominant_omics_feature_count": int(cluster.dominant_omics_feature_count),
                    "feature_count": int(cluster.feature_count),
                    "cluster_feature_count": int(cluster.feature_count),
                    "supporting_omics": int(cluster.supporting_omics),
                    "omics_counts": cluster.omics_counts,
                    "time_from": ordered_times[time_index],
                    "time_to": ordered_times[time_index + 1],
                    "time_index_from": time_index,
                    "time_index_to": time_index + 1,
                    "state_from": cluster_states[time_index],
                    "state_to": cluster_states[time_index + 1],
                }
            )
    cluster_nodes = pd.DataFrame(node_rows)
    node_counts = (
        cluster_nodes.groupby(["timepoint", "time_index", "state"], as_index=False)
        .agg(
            count=("count", "sum"),
            selected_feature_count=("selected_feature_count", "sum"),
            contributing_clusters=("cluster_id", "nunique"),
            selected_clusters=("selected", "sum"),
        )
    )
    paths = pd.DataFrame(path_rows)
    return {
        "mode": "trajectory_cluster",
        "time_order": ordered_times,
        "strata": selected_strata,
        "group_a": label_a,
        "group_b": label_b,
        "layers": list(dict.fromkeys(paths["omics_type"].tolist())),
        "cluster_summary": summary,
        "cluster_members": members,
        "cluster_omics_counts": cluster_omics,
        "selected_clusters": eligible,
        "cluster_nodes": cluster_nodes,
        "node_counts": node_counts,
        "paths": paths,
        "missing_policy": policy,
        "resolved_time_col": prepared["resolved_time_col"],
        "resolved_stratify_col": prepared["resolved_stratify_col"],
        "resolved_state_source": prepared["resolved_state_source"],
        "resolved_state_col": prepared["resolved_state_col"],
        "resolved_effect_col": prepared["resolved_effect_col"],
        "resolved_significance_col": prepared["resolved_significance_col"],
        "top_n": max(1, int(top_n)),
        "top_n_per_omics": bool(top_n_per_omics),
        "min_cluster_size": minimum,
    }


def _pattern_from_states(state_a, state_b):
    state_a = _normalise_state(state_a)
    state_b = _normalise_state(state_b)
    if state_a == "up" and state_b == "up":
        return "both up"
    if state_a == "down" and state_b == "down":
        return "both down"
    if state_a in {"up", "down"} and state_b == "no_change":
        return "group a only"
    if state_b in {"up", "down"} and state_a == "no_change":
        return "group b only"
    if state_a == "no_change" and state_b == "no_change":
        return "neither"
    return "discordant"


def _short(value, width=35):
    return textwrap.shorten(str(value), width=width, placeholder="…")


def _panel_label(axis, chart_name, show_panel_label):
    # Standalone AMORA chart modules do not expose paper panel numbering.
    return None


def _theme_for_pathway(name):
    text = str(name).casefold()
    if any(key in text for key in ("splice", "mrna", "rna", "transcription")):
        return "RNA processing"
    if any(key in text for key in ("lipid", "fatty", "bile", "retinol", "terpenoid")):
        return "Lipid / bile"
    if any(key in text for key in ("glycine", "serine", "threonine", "pentose", "porphyrin")):
        return "Intermediary metabolism"
    if any(key in text for key in ("peroxisome", "carcinogenesis", "ascorbate", "aldarate")):
        return "Organelle / redox"
    return "Other"


def _style_color(style, key, fallback=None):
    return (style or {}).get("element_colors", {}).get(
        key,
        STYLE_COLOR_DEFAULTS.get(key, fallback),
    )


def _pattern_color(style, category):
    key = "pattern_" + str(category).replace(" ", "_")
    return _style_color(style, key, PATTERN_COLOR.get(category, "#888888"))


def _consistency_color(style, category):
    key = "consistency_" + str(category).replace(" ", "_")
    return _style_color(style, key, CONSISTENCY_COLOR.get(category, "#888888"))


def _theme_color(style, category):
    keys = {
        "RNA processing": "theme_rna_processing",
        "Lipid / bile": "theme_lipid_bile",
        "Intermediary metabolism": "theme_intermediary_metabolism",
        "Organelle / redox": "theme_organelle_redox",
        "Other": "theme_other",
    }
    return _style_color(style, keys.get(category, "theme_other"), THEME_COLOR.get(category, THEME_COLOR["Other"]))


def _figure_size(default, style=None):
    width, height = map(float, default)
    if style:
        width = float(style.get("figure_width") or width)
        height = float(style.get("figure_height") or height)
    return width, height


def _prepare_figure(figsize, style=None):
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False})
    return plt.figure(
        figsize=_figure_size(figsize, style),
        facecolor=_style_color(style, "background", "white"),
    )


def _apply_panel_style(figure, style):
    """Apply common typography/background tokens after chart construction."""
    colors = style["element_colors"]
    background = colors["background"]
    text_color = colors["text"]
    figure.set_facecolor(background)
    if figure._suptitle is not None:
        figure._suptitle.set_fontsize(style["title_fontsize"])
        figure._suptitle.set_color(text_color)
    for axis in figure.axes:
        axis.set_facecolor(background)
        axis.title.set_fontsize(style["title_fontsize"])
        axis.title.set_color(text_color)
        axis.xaxis.label.set_fontsize(style["label_fontsize"])
        axis.yaxis.label.set_fontsize(style["label_fontsize"])
        axis.xaxis.label.set_color(text_color)
        axis.yaxis.label.set_color(text_color)
        axis.tick_params(axis="both", labelsize=style["tick_fontsize"], colors=text_color)
        for spine in axis.spines.values():
            spine.set_color(text_color)
        legend = axis.get_legend()
        if legend is not None:
            for label in legend.get_texts():
                label.set_fontsize(style["legend_fontsize"])
                label.set_color(text_color)
            if legend.get_title() is not None:
                legend.get_title().set_fontsize(style["legend_fontsize"])
                legend.get_title().set_color(text_color)
    return figure


def _plot_2a(chart_name, primary, title, show_panel_label, **_params):
    style = _params.get("style") or resolve_panel_style(chart_name)
    _required(primary, ["omics_type", "comparison", "proportion"], "Feature burden table")
    data = _numeric(primary, ["proportion", "nominal_p_lt_0_05", "count"])
    data["omics_type"] = data["omics_type"].map(_omics)
    omics_order = [item for item in OMICS_ORDER if item in set(data["omics_type"])]
    omics_order += [item for item in data["omics_type"].dropna().unique() if item not in omics_order]
    comparison_order = [item for item in ("Male", "Female", "Fisher combined") if item in set(data["comparison"])]
    comparison_order += [item for item in data["comparison"].dropna().unique() if item not in comparison_order]
    prop = data.pivot_table(index="omics_type", columns="comparison", values="proportion", aggfunc="first").reindex(index=omics_order, columns=comparison_order)
    count_column = "nominal_p_lt_0_05" if "nominal_p_lt_0_05" in data else ("count" if "count" in data else None)
    counts = data.pivot_table(index="omics_type", columns="comparison", values=count_column, aggfunc="first").reindex(index=omics_order, columns=comparison_order) if count_column else None
    fig = _prepare_figure((8.6, 5.2), style)
    ax = fig.add_subplot(111)
    cmap = LinearSegmentedColormap.from_list(
        "g2d_sequential",
        [_style_color(style, "sequential_low"), _style_color(style, "sequential_high")],
    )
    image = ax.imshow(prop.to_numpy(dtype=float), cmap=cmap, aspect="auto", vmin=0)
    maximum = np.nanmax(prop.to_numpy(dtype=float)) if prop.size else 1.0
    for row in range(prop.shape[0]):
        for col in range(prop.shape[1]):
            value = prop.iloc[row, col]
            if pd.isna(value):
                continue
            prefix = f"{int(counts.iloc[row, col])}\n" if counts is not None and pd.notna(counts.iloc[row, col]) else ""
            ax.text(col, row, f"{prefix}({value:.1%})", ha="center", va="center", color="white" if value > maximum * 0.45 else _style_color(style, "text"), fontsize=10)
    ax.set_xticks(range(len(comparison_order)), comparison_order, rotation=20, ha="right")
    ax.set_yticks(range(len(omics_order)), [OMICS_LABEL.get(item, str(item).title()) for item in omics_order])
    ax.set_title(title)
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="Fraction of measured features")
    _panel_label(ax, chart_name, show_panel_label)
    fig.tight_layout()
    return fig


def _plot_2b(chart_name, primary, secondary, title, top_n, show_panel_label, **_params):
    style = _params.get("style") or resolve_panel_style(chart_name)
    _required(primary, ["signature", "intersection_size"], "Pathway intersection table")
    if secondary is None:
        raise ValueError("Pathway Overlap UpSet requires the pathway set-size table as Secondary Data.")
    _required(secondary, ["omics_type", "set_size"], "Pathway set-size table")
    intersections = _numeric(primary, ["intersection_size"]).sort_values("intersection_size", ascending=False).head(max(1, top_n))
    set_sizes = _numeric(secondary, ["set_size"])
    raw_set_names = set_sizes["omics_type"].fillna("").astype(str).str.strip()
    normalized_set_names = raw_set_names.map(_omics)
    use_omics_order = bool(len(set_sizes)) and normalized_set_names.isin(OMICS_ORDER).all()
    if use_omics_order:
        set_sizes["set_key"] = normalized_set_names
        set_order = [item for item in OMICS_ORDER if item in set(set_sizes["set_key"])]
        set_labels = {item: OMICS_SHORT.get(item, item) for item in set_order}
    else:
        set_sizes["set_key"] = raw_set_names
        set_order = [item for item in raw_set_names.drop_duplicates().tolist() if item]
        set_labels = {item: item for item in set_order}
    fig = _prepare_figure((9.5, 5.5), style)
    outer = fig.add_gridspec(2, 2, width_ratios=[1.25, 4.0], height_ratios=[2.0, 1.25], hspace=0.08, wspace=0.08)
    top_ax = fig.add_subplot(outer[0, 1])
    matrix_ax = fig.add_subplot(outer[1, 1])
    side_ax = fig.add_subplot(outer[1, 0])
    blank_ax = fig.add_subplot(outer[0, 0])
    blank_ax.axis("off")
    x = np.arange(len(intersections))
    values = intersections["intersection_size"].fillna(0).to_numpy()
    top_ax.bar(x, values, color=_style_color(style, "intersection_bar"), alpha=style["alpha"])
    for index, value in enumerate(values):
        top_ax.text(index, value + max(np.nanmax(values) * 0.02, 0.2), str(int(value)), ha="center", fontsize=9)
    top_ax.set_ylabel("Pathways")
    top_ax.set_xticks([])
    top_ax.set_title(title)
    for column, signature in enumerate(intersections["signature"].fillna("")):
        if use_omics_order:
            active = {_omics(item) for item in str(signature).split(";") if item}
        else:
            active = {
                str(item).strip().casefold()
                for item in str(signature).split(";") if str(item).strip()
            }
        active_rows = []
        for row, set_name in enumerate(set_order):
            is_active = (
                set_name in active
                if use_omics_order else set_name.casefold() in active
            )
            matrix_ax.scatter(
                column,
                row,
                s=70 * style["point_scale"],
                color=_style_color(style, "active_dot") if is_active else _style_color(style, "inactive_dot"),
            )
            if is_active:
                active_rows.append(row)
        if len(active_rows) > 1:
            matrix_ax.plot(
                [column, column],
                [min(active_rows), max(active_rows)],
                color=_style_color(style, "active_dot"),
                lw=1.8 * style["line_scale"],
            )
    matrix_ax.set_xlim(-0.5, len(x) - 0.5)
    matrix_ax.set_ylim(-0.5, len(set_order) - 0.5)
    matrix_ax.set_yticks(range(len(set_order)), [])
    matrix_ax.set_xticks([])
    matrix_ax.invert_yaxis()
    side = set_sizes.set_index("set_key").reindex(set_order)
    side_ax.barh(
        range(len(set_order)),
        side["set_size"],
        color=[_layer_color(item, style) for item in set_order],
        alpha=style["alpha"],
    )
    side_ax.set_yticks(
        range(len(set_order)),
        [set_labels[item] for item in set_order],
        fontsize=8,
    )
    side_ax.invert_xaxis()
    side_ax.invert_yaxis()
    side_ax.set_xlabel("Set size", fontsize=8)
    _panel_label(top_ax, chart_name, show_panel_label)
    fig.subplots_adjust(left=0.10, right=0.98, bottom=0.12, top=0.90)
    return fig


def _plot_2c(chart_name, primary, title, fdr_threshold, top_n, show_panel_label, **_params):
    style = _params.get("style") or resolve_panel_style(chart_name)
    _required(primary, ["pathway_name", "layer", "NES", "fdr"], "Pathway-by-omics table")
    data = _numeric(primary, ["NES", "fdr", "combined_fdr"])
    layer_alias = {"rna": "transcriptome", "protein": "proteome", "metabolite": "metabolome", "fisher combined": "combined"}
    data["layer"] = data["layer"].astype(str).str.casefold().map(lambda value: layer_alias.get(value, _omics(value)))
    rank_col = "combined_fdr" if "combined_fdr" in data else "fdr"
    pathway_rank = data.groupby("pathway_name")[rank_col].min().sort_values().head(max(1, top_n))
    names = pathway_rank.index.tolist()[::-1]
    y_lookup = {name: index for index, name in enumerate(names)}
    layers = [item for item in OMICS_ORDER + ["combined"] if item in set(data["layer"])]
    x_lookup = {layer: index for index, layer in enumerate(layers)}
    fig = _prepare_figure((10.5, max(5.0, 0.42 * len(names) + 2.0)), style)
    ax = fig.add_subplot(111)
    for row in data.itertuples(index=False):
        if row.pathway_name not in y_lookup or row.layer not in x_lookup or pd.isna(row.NES) or pd.isna(row.fdr):
            continue
        magnitude = min(5.0, -math.log10(max(float(row.fdr), 1e-12)))
        significant = float(row.fdr) <= fdr_threshold
        ax.scatter(
            x_lookup[row.layer],
            y_lookup[row.pathway_name],
            s=(45 + 65 * magnitude) * style["point_scale"],
            marker="^" if row.NES >= 0 else "v",
            color=_layer_color(row.layer, style),
            alpha=style["alpha"] if significant else max(0.05, style["alpha"] * 0.24),
            edgecolor=_style_color(style, "edge") if significant else "none",
            linewidth=0.8 * style["line_scale"],
        )
    labels = [OMICS_SHORT.get(layer, "Combined" if layer == "combined" else layer.title()) for layer in layers]
    ax.set_xticks(range(len(layers)), labels)
    ax.set_yticks(range(len(names)), [_short(name, 55) for name in names])
    if style["show_grid"]:
        ax.grid(True, color=_style_color(style, "grid"), lw=0.7 * style["line_scale"])
    else:
        ax.grid(False)
    ax.set_title(title)
    ax.set_xlabel(f"Triangle = NES direction; size = −log10(FDR); black edge = FDR ≤ {fdr_threshold:g}")
    _panel_label(ax, chart_name, show_panel_label)
    fig.tight_layout()
    return fig


def _plot_3a_pairwise(chart_name, primary, title, show_panel_label, group_a=None, group_b=None, **_params):
    style = _params.get("style") or resolve_panel_style(chart_name)
    data, label_a, label_b, aggregated = _prepare_pairwise_states(primary, group_a, group_b)
    if not aggregated:
        data = (
            data.groupby(["omics_type", "state_group_a", "state_group_b"], as_index=False)
            .size()
            .rename(columns={"size": "count"})
        )
    data = _numeric(data, ["count"])
    omics_order = _ordered_layers(data)
    y_pos = {"up": 2.0, "no_change": 1.0, "down": 0.0}
    data = data.loc[
        data["state_group_a"].isin(y_pos) & data["state_group_b"].isin(y_pos)
    ]
    if data.empty:
        raise ValueError("No Up, Down, or No change state pairs were found for the selected groups.")
    maximum = max(float(data["count"].max()), 1.0)
    fig = _prepare_figure((max(7.0, 3.6 * len(omics_order)), 4.6), style)
    ax = fig.add_subplot(111)
    for omics_index, omics_name in enumerate(omics_order):
        offset = omics_index * 2.7
        subset = data.loc[data["omics_type"].eq(omics_name)]
        group_a_counts = subset.groupby("state_group_a")["count"].sum().to_dict()
        group_b_counts = subset.groupby("state_group_b")["count"].sum().to_dict()
        for row in subset.itertuples(index=False):
            ax.add_patch(FancyArrowPatch(
                (offset, y_pos[row.state_group_a]),
                (offset + 1.0, y_pos[row.state_group_b]),
                connectionstyle="arc3,rad=0.10",
                arrowstyle="-",
                linewidth=(0.3 + 7.5 * math.sqrt(max(row.count, 0) / maximum)) * style["line_scale"],
                color=_layer_color(omics_name, style),
                alpha=max(0.05, style["alpha"] * 0.38),
            ))
        for side, counts in ((0.0, group_a_counts), (1.0, group_b_counts)):
            for state, y_value in y_pos.items():
                count = max(float(counts.get(state, 0)), 0.0)
                ax.scatter(
                    offset + side,
                    y_value,
                    s=(45 + 650 * math.sqrt(count / maximum)) * style["point_scale"],
                    color=_style_color(style, f"state_{state}"),
                    edgecolor="white",
                    linewidth=1.0 * style["line_scale"],
                    alpha=style["alpha"],
                    zorder=3,
                )
        ax.text(offset + 0.5, 2.42, _layer_label(omics_name), ha="center", fontweight="bold", color=_layer_color(omics_name, style))
        ax.text(offset, -0.40, label_a, ha="center")
        ax.text(offset + 1.0, -0.40, label_b, ha="center")
    ax.set_yticks([0, 1, 2], ["Down", "No change", "Up"])
    ax.set_xticks([])
    ax.set_xlim(-0.5, max(1.5, (len(omics_order) - 1) * 2.7 + 1.5))
    ax.set_ylim(-0.55, 2.60)
    ax.set_title(title)
    _panel_label(ax, chart_name, show_panel_label)
    fig.tight_layout()
    return fig


def _plot_state_trajectory(
    chart_name,
    primary,
    title,
    show_panel_label,
    comparison_mode="time_course",
    time_col=None,
    time_order=None,
    stratify_col=None,
    strata=None,
    state_col=None,
    state_source="auto",
    effect_col=None,
    significance_col=None,
    significance_threshold=0.05,
    abs_log2fc_threshold=0.5,
    transition_metric="count",
    missing_policy="break",
    min_transition_count=1,
    show_counts=True,
    show_transition_labels=False,
    **_params,
):
    style = _params.get("style") or resolve_panel_style(chart_name)
    prepared = _prepare_timecourse_states(
        primary,
        comparison_mode=comparison_mode,
        time_col=time_col,
        time_order=time_order,
        stratify_col=stratify_col,
        strata=strata,
        state_col=state_col,
        state_source=state_source,
        effect_col=effect_col,
        significance_col=significance_col,
        significance_threshold=significance_threshold,
        abs_log2fc_threshold=abs_log2fc_threshold,
        missing_policy=missing_policy,
        transition_metric=transition_metric,
        min_transition_count=min_transition_count,
    )
    nodes = prepared["nodes"]
    transitions = prepared["transitions"]
    layers = prepared["layers"]
    strata_order = prepared["strata"]
    display_times = prepared["display_time_order"]
    has_missing = bool(nodes["state"].eq("missing").any())
    state_order = (["missing"] if has_missing else []) + ["down", "no_change", "up"]
    y_position = {state: index for index, state in enumerate(state_order)}
    y_labels = {
        "missing": "Missing",
        "down": "Down",
        "no_change": "No change",
        "up": "Up",
    }
    max_node = max(float(nodes["count"].max()), 1.0)
    max_edge = max(float(transitions["metric_value"].max()), 1e-12)
    nrows = max(1, len(strata_order))
    ncols = max(1, len(layers))
    automatic_width = max(7.5, 4.2 * ncols)
    automatic_height = max(4.2, 3.25 * nrows + 1.0)
    fig = _prepare_figure((automatic_width, automatic_height), style)
    axes = fig.subplots(nrows=nrows, ncols=ncols, squeeze=False, sharey=True)

    for row_index, stratum in enumerate(strata_order):
        for column_index, layer in enumerate(layers):
            axis = axes[row_index][column_index]
            node_subset = nodes.loc[
                nodes["omics_type"].eq(layer) & nodes["stratum"].eq(stratum)
            ]
            edge_subset = transitions.loc[
                transitions["omics_type"].eq(layer) & transitions["stratum"].eq(stratum)
            ]
            if node_subset.empty:
                axis.axis("off")
                continue
            for edge in edge_subset.itertuples(index=False):
                if edge.state_from not in y_position or edge.state_to not in y_position:
                    continue
                width = (0.35 + 7.0 * math.sqrt(max(float(edge.metric_value), 0.0) / max_edge)) * style["line_scale"]
                bend = 0.04 if edge.state_from == edge.state_to else 0.02 * np.sign(
                    y_position[edge.state_to] - y_position[edge.state_from]
                )
                axis.add_patch(
                    FancyArrowPatch(
                        (edge.time_index_from, y_position[edge.state_from]),
                        (edge.time_index_to, y_position[edge.state_to]),
                        connectionstyle=f"arc3,rad={bend:.3f}",
                        arrowstyle="-",
                        linewidth=width,
                        color=_layer_color(layer, style),
                        alpha=max(0.05, style["alpha"] * 0.38),
                        zorder=1,
                    )
                )
                if show_transition_labels:
                    label = (
                        f"{100.0 * float(edge.percentage):.1f}%"
                        if prepared["transition_metric"] == "percentage"
                        else str(int(edge.count))
                    )
                    axis.text(
                        (float(edge.time_index_from) + float(edge.time_index_to)) / 2.0,
                        (y_position[edge.state_from] + y_position[edge.state_to]) / 2.0,
                        label,
                        ha="center",
                        va="center",
                        fontsize=max(5.0, style["tick_fontsize"] * 0.72),
                        color=_style_color(style, "text"),
                        bbox={"boxstyle": "round,pad=0.12", "facecolor": _style_color(style, "background"), "edgecolor": "none", "alpha": 0.78},
                        zorder=4,
                    )
            for node in node_subset.itertuples(index=False):
                if node.state not in y_position:
                    continue
                count_text = str(int(node.count))
                count_fontsize = max(7.0, style["label_fontsize"] * 0.82)
                data_marker_size = 42 + 540 * math.sqrt(max(float(node.count), 0.0) / max_node)
                # Matplotlib scatter sizes are expressed as marker area in
                # points squared.  Large omics layers can produce five- or
                # six-digit node counts, so a count-dependent marker alone is
                # not guaranteed to leave enough horizontal room for its
                # label.  Enforce a text-aware minimum diameter while keeping
                # the original count-based relative sizing.
                text_diameter = count_fontsize * (0.64 * len(count_text) + 1.8)
                text_marker_size = text_diameter ** 2 if show_counts else 0.0
                marker_size = max(data_marker_size, text_marker_size) * style["point_scale"]
                axis.scatter(
                    node.time_index,
                    y_position[node.state],
                    s=marker_size,
                    color=_style_color(style, f"state_{node.state}"),
                    edgecolor="white",
                    linewidth=1.0 * style["line_scale"],
                    alpha=style["alpha"],
                    zorder=3,
                )
                if show_counts:
                    axis.text(
                        node.time_index,
                        y_position[node.state],
                        count_text,
                        ha="center",
                        va="center",
                        fontsize=count_fontsize,
                        color="white" if node.state in {"up", "down"} else _style_color(style, "text"),
                        fontweight="bold",
                        zorder=5,
                    )
            labels = list(display_times)
            if prepared["mode"] == "cyclic" and labels:
                labels[-1] = f"{labels[-1]} ↻"
            axis.set_xticks(range(len(labels)), [_short(value, 16) for value in labels])
            axis.set_yticks(
                [y_position[state] for state in state_order],
                [y_labels[state] for state in state_order],
            )
            axis.set_xlim(-0.35, max(1.35, len(labels) - 0.65))
            axis.set_ylim(-0.45, len(state_order) - 0.55)
            axis.set_title(_layer_label(layer), color=_layer_color(layer, style), fontweight="bold")
            if style["show_grid"]:
                axis.grid(True, axis="x", color=_style_color(style, "grid"), lw=0.65 * style["line_scale"], alpha=0.8)
            else:
                axis.grid(False)
            if column_index == 0:
                row_label = str(stratum) if stratum != "All" else "State"
                if stratum != "All":
                    row_label = f"{prepared['stratify_label']}: {row_label}\nState"
                axis.set_ylabel(row_label)
            if row_index == nrows - 1:
                axis.set_xlabel("Phase" if prepared["mode"] == "cyclic" else "Time point")
    fig.suptitle(title, fontsize=style["title_fontsize"], color=_style_color(style, "text"), y=0.995)
    _panel_label(axes[0][0], chart_name, show_panel_label)
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.96))
    # Audit tables travel with the figure so both GUI and Agent callers can
    # export the exact counts used to size nodes and transition ribbons.
    fig._g2d_state_node_counts = nodes.copy()
    fig._g2d_state_transition_counts = transitions.copy()
    fig._g2d_state_trajectory_parameters = {
        "comparison_mode": prepared["mode"],
        "time_col": prepared["resolved_time_col"],
        "time_order": list(prepared["time_order"]),
        "display_time_order": list(prepared["display_time_order"]),
        "stratify_col": prepared["resolved_stratify_col"],
        "strata": list(prepared["strata"]),
        "state_col": prepared["resolved_state_col"],
        "state_source": prepared["resolved_state_source"],
        "effect_col": prepared["resolved_effect_col"],
        "significance_col": prepared["resolved_significance_col"],
        "significance_threshold": float(significance_threshold),
        "abs_log2fc_threshold": float(abs_log2fc_threshold),
        "missing_policy": prepared["missing_policy"],
        "transition_metric": prepared["transition_metric"],
        "min_transition_count": int(min_transition_count),
        "show_counts": bool(show_counts),
        "show_transition_labels": bool(show_transition_labels),
    }
    return fig


def _plot_trajectory_clusters(
    chart_name,
    primary,
    title,
    show_panel_label,
    time_col=None,
    time_order=None,
    stratify_col=None,
    strata=None,
    state_col=None,
    state_source="auto",
    effect_col=None,
    significance_col=None,
    significance_threshold=0.05,
    abs_log2fc_threshold=0.5,
    missing_policy="complete",
    min_transition_count=1,
    show_counts=True,
    show_transition_labels=False,
    top_n=5,
    top_n_per_omics=False,
    **_params,
):
    """Plot top complete feature trajectories using joint two-group states."""
    style = _params.get("style") or resolve_panel_style(chart_name)
    prepared = _prepare_trajectory_clusters(
        primary,
        time_col=time_col,
        time_order=time_order,
        stratify_col=stratify_col,
        strata=strata,
        state_col=state_col,
        state_source=state_source,
        effect_col=effect_col,
        significance_col=significance_col,
        significance_threshold=significance_threshold,
        abs_log2fc_threshold=abs_log2fc_threshold,
        missing_policy=missing_policy,
        top_n=top_n,
        min_cluster_size=min_transition_count,
        top_n_per_omics=top_n_per_omics,
    )
    label_a = prepared["group_a"]
    label_b = prepared["group_b"]
    times = prepared["time_order"]
    nodes = prepared["node_counts"]
    paths = prepared["paths"]
    selected = prepared["selected_clusters"]
    present_states = set(nodes["state"])
    state_order = [
        "group_a_only_down",
        "both_down",
        "group_b_only_down",
    ]
    if "group_a_up_group_b_down" in present_states:
        state_order.append("group_a_up_group_b_down")
    state_order.append("no_change")
    if "group_a_down_group_b_up" in present_states:
        state_order.append("group_a_down_group_b_up")
    state_order.extend(
        [
            "group_a_only_up",
            "both_up",
            "group_b_only_up",
        ]
    )
    if "missing" in present_states:
        state_order.insert(0, "missing")
    y_position = {state: index for index, state in enumerate(state_order)}

    automatic_width = max(9.5, 2.0 * len(times) + 2.0)
    automatic_height = max(6.8, 0.72 * len(state_order) + 2.0)
    fig = _prepare_figure((automatic_width, automatic_height), style)
    axis = fig.subplots()
    max_cluster = max(float(selected["feature_count"].max()), 1.0)
    # Draw the widest paths first so smaller, less frequent complete
    # trajectories remain visible when several clusters share a segment.
    for cluster in selected.sort_values("feature_count", ascending=False).itertuples(index=False):
        cluster_paths = paths.loc[paths["cluster_id"].eq(cluster.cluster_id)]
        rank = int(cluster_paths["display_rank"].iloc[0])
        for edge in cluster_paths.itertuples(index=False):
            if edge.state_from not in y_position or edge.state_to not in y_position:
                continue
            if prepared["missing_policy"] == "break" and "missing" in {edge.state_from, edge.state_to}:
                continue
            curve_slot = ((rank - 1) % 5) - 2
            bend = 0.032 * curve_slot
            if edge.state_from == edge.state_to:
                bend += 0.025 if curve_slot >= 0 else -0.025
            width = (
                0.8 + 8.2 * math.sqrt(max(float(edge.feature_count), 0.0) / max_cluster)
            ) * style["line_scale"]
            axis.add_patch(
                FancyArrowPatch(
                    (edge.time_index_from, y_position[edge.state_from]),
                    (edge.time_index_to, y_position[edge.state_to]),
                    connectionstyle=f"arc3,rad={bend:.3f}",
                    arrowstyle="-",
                    linewidth=width,
                    color=_layer_color(edge.omics_type, style),
                    alpha=style["alpha"],
                    capstyle="round",
                    joinstyle="round",
                    zorder=1,
                )
            )
        if show_transition_labels and not cluster_paths.empty:
            first_edge = cluster_paths.iloc[0]
            axis.text(
                0.5,
                (y_position[first_edge["state_from"]] + y_position[first_edge["state_to"]]) / 2.0,
                f"#{rank} n={int(cluster.feature_count)}",
                fontsize=max(6.0, style["tick_fontsize"] * 0.76),
                color=_layer_color(first_edge["omics_type"], style),
                ha="center",
                va="center",
                bbox={
                    "boxstyle": "round,pad=0.12",
                    "facecolor": _style_color(style, "background"),
                    "edgecolor": "none",
                    "alpha": 0.80,
                },
                zorder=4,
            )

    max_node = max(float(nodes["count"].max()), 1.0)
    for node in nodes.itertuples(index=False):
        if node.state not in y_position:
            continue
        count_text = str(int(node.count))
        count_fontsize = max(7.0, style["label_fontsize"] * 0.86)
        data_marker_size = 70 + 820 * math.sqrt(max(float(node.count), 0.0) / max_node)
        text_diameter = count_fontsize * (0.64 * len(count_text) + 1.9)
        marker_size = max(data_marker_size, text_diameter ** 2 if show_counts else 0.0)
        marker_size *= style["point_scale"]
        node_color = _joint_state_color(style, node.state)
        axis.scatter(
            node.time_index,
            y_position[node.state],
            s=marker_size,
            color=node_color,
            edgecolor="white",
            linewidth=1.2 * style["line_scale"],
            alpha=style["alpha"],
            zorder=3,
        )
        if show_counts:
            dark_text_states = {"no_change", "missing"}
            axis.text(
                node.time_index,
                y_position[node.state],
                count_text,
                ha="center",
                va="center",
                fontsize=count_fontsize,
                color=_style_color(style, "text") if node.state in dark_text_states else "white",
                fontweight="bold",
                zorder=5,
            )

    axis.set_xticks(range(len(times)), [_short(value, 16) for value in times])
    axis.set_yticks(
        [y_position[state] for state in state_order],
        [_joint_state_label(state, label_a, label_b) for state in state_order],
    )
    axis.set_xlim(-0.35, max(1.35, len(times) - 0.65))
    axis.set_ylim(-0.5, len(state_order) - 0.5)
    axis.set_xlabel("Time point")
    axis.set_ylabel("Joint response state")
    axis.set_title(title)
    if style["show_grid"]:
        axis.grid(True, axis="x", color=_style_color(style, "grid"), lw=0.7, alpha=0.85)
    else:
        axis.grid(False)
    legend_layers = list(prepared["layers"])
    legend_handles = [
        Line2D(
            [0],
            [0],
            color=_layer_color(layer, style),
            lw=4.0 * style["line_scale"],
            alpha=style["alpha"],
            label=_layer_label(layer),
        )
        for layer in legend_layers
    ]
    if legend_handles:
        axis.legend(
            handles=legend_handles,
            title=(
                f"Top {int(top_n)} trajectories per omics"
                if prepared["top_n_per_omics"]
                else f"Dominant omics of Top {len(selected)} trajectories"
            ),
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0),
            frameon=False,
        )
    _panel_label(axis, chart_name, show_panel_label)
    fig.tight_layout()

    # Export both the plotted top clusters and the full membership audit so a
    # visible path can always be traced back to exact feature IDs.
    fig._g2d_state_node_counts = prepared["node_counts"].copy()
    fig._g2d_state_transition_counts = prepared["paths"].copy()
    fig._g2d_trajectory_cluster_summary = prepared["cluster_summary"].copy()
    fig._g2d_trajectory_cluster_members = prepared["cluster_members"].copy()
    fig._g2d_trajectory_cluster_omics_counts = prepared["cluster_omics_counts"].copy()
    fig._g2d_joint_state_node_counts = prepared["node_counts"].copy()
    fig._g2d_state_trajectory_parameters = {
        "comparison_mode": "trajectory_cluster",
        "time_col": prepared["resolved_time_col"],
        "time_order": list(times),
        "stratify_col": prepared["resolved_stratify_col"],
        "strata": list(prepared["strata"]),
        "group_a": label_a,
        "group_b": label_b,
        "state_col": prepared["resolved_state_col"],
        "state_source": prepared["resolved_state_source"],
        "effect_col": prepared["resolved_effect_col"],
        "significance_col": prepared["resolved_significance_col"],
        "significance_threshold": float(significance_threshold),
        "abs_log2fc_threshold": float(abs_log2fc_threshold),
        "missing_policy": prepared["missing_policy"],
        "top_n": int(prepared["top_n"]),
        "top_n_per_omics": bool(prepared["top_n_per_omics"]),
        "selected_cluster_count": int(len(selected)),
        "min_cluster_size": int(prepared["min_cluster_size"]),
        "show_counts": bool(show_counts),
        "show_cluster_labels": bool(show_transition_labels),
        "trajectory_unit": "same feature_id across every selected time point",
        "cluster_definition": "identical complete joint-state sequence across omics; per-omics contributions retained",
        "path_color_definition": "dominant omics by analyte count within each selected trajectory cluster",
        "node_scope": "all complete feature trajectories",
        "path_scope": "exactly one complete path per selected Top N trajectory cluster",
    }
    return fig


def _plot_3a(
    chart_name,
    primary,
    title,
    show_panel_label,
    group_a=None,
    group_b=None,
    comparison_mode="pairwise",
    close_cycle=False,
    **params,
):
    mode = _normalise_comparison_mode(comparison_mode)
    if close_cycle:
        mode = "cyclic"
    if mode == "pairwise":
        return _plot_3a_pairwise(
            chart_name,
            primary,
            title,
            show_panel_label,
            group_a=group_a,
            group_b=group_b,
            **params,
        )
    if mode == "trajectory_cluster":
        return _plot_trajectory_clusters(
            chart_name,
            primary,
            title,
            show_panel_label,
            **params,
        )
    return _plot_state_trajectory(
        chart_name,
        primary,
        title,
        show_panel_label,
        comparison_mode=mode,
        **params,
    )


def _normalise_pattern(value, label_a="Group A", label_b="Group B"):
    text = str(value or "neither").strip().casefold().replace("_", " ")
    if text in {"male only", f"{str(label_a).casefold()} only", "group a only"}:
        return "group a only"
    if text in {"female only", f"{str(label_b).casefold()} only", "group b only"}:
        return "group b only"
    aliases = {"both_up": "both up", "both_down": "both down", "none": "neither"}
    return aliases.get(text, text)


def _pattern_label(pattern, label_a, label_b):
    if pattern == "group a only":
        return f"{label_a} only"
    if pattern == "group b only":
        return f"{label_b} only"
    return pattern


def _derive_group_pattern(data, label_a="Group A", label_b="Group B"):
    pattern_col = _column(data, "response_pattern", "group_pattern", "sex_pattern")
    if pattern_col is not None:
        return data[pattern_col].fillna("neither").map(
            lambda value: _normalise_pattern(value, label_a, label_b)
        )
    effect_a = data["effect_group_a"]
    effect_b = data["effect_group_b"]
    pattern = np.where((effect_a > 0) & (effect_b > 0), "both up", np.where((effect_a < 0) & (effect_b < 0), "both down", "discordant"))
    return pd.Series(pattern, index=data.index)


def _plot_3b(chart_name, primary, title, show_panel_label, group_a=None, group_b=None, **_params):
    style = _params.get("style") or resolve_panel_style(chart_name)
    data, label_a, label_b = _prepare_pairwise_effects(primary, group_a, group_b)
    data = data.dropna(subset=["effect_group_a", "effect_group_b"])
    data["group_pattern"] = _derive_group_pattern(data, label_a, label_b)
    omics_order = _ordered_layers(data)
    if not omics_order:
        raise ValueError("No data layers were found.")
    fig, axes = plt.subplots(
        1,
        len(omics_order),
        figsize=_figure_size((5.0 * len(omics_order), 4.8), style),
        squeeze=False,
    )
    axes = axes.ravel()
    fig.set_facecolor(_style_color(style, "background"))
    for index, (axis, omics_name) in enumerate(zip(axes, omics_order)):
        subset = data.loc[data["omics_type"].eq(omics_name)]
        for category in ("neither", "both up", "both down", "group a only", "group b only", "discordant"):
            selected = subset.loc[subset["group_pattern"].eq(category)]
            if selected.empty:
                continue
            axis.scatter(
                selected["effect_group_a"],
                selected["effect_group_b"],
                s=(9 if category == "neither" else 14) * style["point_scale"],
                color=_pattern_color(style, category),
                alpha=max(0.05, style["alpha"] * (0.26 if category == "neither" else 0.68)),
                label=_pattern_label(category, label_a, label_b),
                rasterized=len(subset) > 5000,
            )
        values = subset[["effect_group_a", "effect_group_b"]].to_numpy(dtype=float)
        limit = max(float(np.nanpercentile(np.abs(values), 99.2)), 0.5)
        axis.plot([-limit, limit], [-limit, limit], ls="--", lw=style["line_scale"], color=_style_color(style, "edge"))
        axis.axhline(0, color=_style_color(style, "grid"), lw=0.8 * style["line_scale"])
        axis.axvline(0, color=_style_color(style, "grid"), lw=0.8 * style["line_scale"])
        if style["show_grid"]:
            axis.grid(True, color=_style_color(style, "grid"), lw=0.55 * style["line_scale"], alpha=0.7)
        else:
            axis.grid(False)
        axis.set_xlim(-limit, limit)
        axis.set_ylim(-limit, limit)
        rho = subset["effect_group_a"].corr(subset["effect_group_b"], method="spearman")
        axis.set_title(f"{_layer_label(omics_name)}\nSpearman ρ={rho:.2f}")
        axis.set_xlabel(f"{label_a} effect")
        if index == 0:
            axis.set_ylabel(f"{label_b} effect")
            _panel_label(axis, chart_name, show_panel_label)
    fig.suptitle(title, fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    return fig


def _feature_label_column(data):
    for column in ("feature_label", "feature_name", "feature_key", "feature", "feature_id"):
        if column in data:
            return column
    raise ValueError("Feature table requires feature_label, feature_name, feature_key, feature, or feature_id.")


def _plot_3c(chart_name, primary, title, top_n, show_panel_label, group_a=None, group_b=None, **_params):
    style = _params.get("style") or resolve_panel_style(chart_name)
    data, label_a, label_b = _prepare_pairwise_effects(primary, group_a, group_b, require_feature=True)
    label_col = _feature_label_column(data)
    if "priority" not in data or data["priority"].isna().all():
        data["priority"] = (data["effect_group_a"] - data["effect_group_b"]).abs()
    data = data.dropna(subset=["effect_group_a", "effect_group_b"]).sort_values("priority", ascending=False).head(max(1, top_n)).sort_values("priority")
    y = np.arange(len(data))
    fig = _prepare_figure((10.0, max(5.0, 0.38 * len(data) + 2.0)), style)
    ax = fig.add_subplot(111)
    for index, row in enumerate(data.itertuples(index=False)):
        omics_name = getattr(row, "omics_type")
        ax.plot(
            [getattr(row, "effect_group_a"), getattr(row, "effect_group_b")],
            [index, index],
            color=_layer_color(omics_name, style),
            alpha=style["alpha"],
            lw=2.2 * style["line_scale"],
        )
    ax.scatter(data["effect_group_a"], y, color=_style_color(style, "group_a"), s=55 * style["point_scale"], alpha=style["alpha"], label=label_a, zorder=3)
    ax.scatter(data["effect_group_b"], y, color=_style_color(style, "group_b"), s=55 * style["point_scale"], alpha=style["alpha"], label=label_b, zorder=3)
    labels = [f"{_layer_short(row.omics_type)} | {_short(getattr(row, label_col), 28)}" for row in data.itertuples(index=False)]
    ax.set_yticks(y, labels)
    ax.axvline(0, color=_style_color(style, "edge"), lw=0.9 * style["line_scale"])
    ax.set_xlabel("Group-specific effect")
    ax.set_title(title)
    ax.legend(frameon=False)
    if style["show_grid"]:
        ax.grid(True, axis="x", color=_style_color(style, "grid"), lw=0.7 * style["line_scale"])
    else:
        ax.grid(False)
    _panel_label(ax, chart_name, show_panel_label)
    fig.tight_layout()
    return fig


def _plot_3d(chart_name, primary, title, show_panel_label, group_a=None, group_b=None, **_params):
    style = _params.get("style") or resolve_panel_style(chart_name)
    pattern_col = _column(primary, "response_pattern", "group_pattern", "sex_pattern")
    proportion_col = _column(primary, "proportion", "fraction")
    count_col = _column(primary, "count")
    if pattern_col is not None and (proportion_col is not None or count_col is not None):
        data = _normalise_layers(primary)
        _, _, inferred_a, inferred_b = _resolve_groups(data, group_a, group_b)
        label_a = "Male" if "sex_pattern" == str(pattern_col).casefold() and not group_a else inferred_a
        label_b = "Female" if "sex_pattern" == str(pattern_col).casefold() and not group_b else inferred_b
        data["group_pattern"] = data[pattern_col].map(lambda value: _normalise_pattern(value, label_a, label_b))
        if proportion_col is not None:
            data["proportion"] = pd.to_numeric(data[proportion_col], errors="coerce")
        else:
            data["count"] = pd.to_numeric(data[count_col], errors="coerce").fillna(0)
            totals = data.groupby("omics_type")["count"].transform("sum").replace(0, np.nan)
            data["proportion"] = data["count"] / totals
    else:
        try:
            paired, label_a, label_b, aggregated = _prepare_pairwise_states(primary, group_a, group_b)
            paired["group_pattern"] = [
                _pattern_from_states(state_a, state_b)
                for state_a, state_b in zip(paired["state_group_a"], paired["state_group_b"])
            ]
            paired["weight"] = paired["count"] if aggregated else 1.0
        except ValueError:
            paired, label_a, label_b = _prepare_pairwise_effects(primary, group_a, group_b)
            paired["group_pattern"] = _derive_group_pattern(paired, label_a, label_b)
            paired["weight"] = 1.0
        data = paired.groupby(["omics_type", "group_pattern"], as_index=False)["weight"].sum()
        totals = data.groupby("omics_type")["weight"].transform("sum").replace(0, np.nan)
        data["proportion"] = data["weight"] / totals
    omics_order = _ordered_layers(data)
    category_order = [item for item in ("both up", "both down", "group a only", "group b only", "discordant", "neither") if item in set(data["group_pattern"])]
    fig = _prepare_figure((8.6, 4.8), style)
    ax = fig.add_subplot(111)
    bottom = np.zeros(len(omics_order))
    for category in category_order:
        values = []
        for omics_name in omics_order:
            selected = data.loc[data["omics_type"].eq(omics_name) & data["group_pattern"].eq(category), "proportion"]
            values.append(float(selected.iloc[0]) if len(selected) else 0.0)
        ax.barh(
            range(len(omics_order)),
            values,
            left=bottom,
            label=_pattern_label(category, label_a, label_b),
            color=_pattern_color(style, category),
            alpha=style["alpha"],
        )
        bottom += np.asarray(values)
    ax.set_yticks(range(len(omics_order)), [_layer_short(item) for item in omics_order])
    ax.set_xlim(0, max(1.0, float(np.nanmax(bottom)) if len(bottom) else 1.0))
    ax.set_xlabel("Fraction among responsive features")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.16))
    _panel_label(ax, chart_name, show_panel_label)
    fig.tight_layout()
    return fig


def _pathway_id_column(data):
    for column in ("pathway_id", "ID", "Term"):
        if column in data:
            return column
    return None


def _pathway_name_column(data):
    for column in ("pathway_name", "Description", "Term", "pathway"):
        if column in data:
            return column
    return _pathway_id_column(data)


def _plot_3e(chart_name, primary, title, fdr_threshold, top_n, show_panel_label, **_params):
    style = _params.get("style") or resolve_panel_style(chart_name)
    _required(primary, ["NES", "fdr"], "Combined pathway table")
    name_col = _pathway_name_column(primary)
    if not name_col:
        raise ValueError("Combined pathway table requires pathway_id or pathway_name.")
    data = _numeric(primary, ["NES", "fdr", "supporting_omics"]).dropna(subset=["NES", "fdr"]).sort_values("fdr").head(max(1, top_n))
    y_value = -np.log10(data["fdr"].clip(lower=1e-300))
    consistency = data["direction_consistency"] if "direction_consistency" in data else pd.Series("undetermined", index=data.index)
    colors = consistency.map(lambda value: _consistency_color(style, value))
    support = data["supporting_omics"].fillna(1) if "supporting_omics" in data else pd.Series(1, index=data.index)
    fig = _prepare_figure((8.5, 5.5), style)
    ax = fig.add_subplot(111)
    ax.scatter(data["NES"], y_value, c=colors, s=(38 + 42 * support) * style["point_scale"], alpha=style["alpha"], edgecolor="white", linewidth=0.7 * style["line_scale"])
    ax.axhline(-math.log10(max(fdr_threshold, 1e-12)), color=_style_color(style, "edge"), ls="--", lw=style["line_scale"], label=f"FDR={fdr_threshold:g}")
    ax.axvline(0, color=_style_color(style, "grid"), lw=0.8 * style["line_scale"])
    if style["show_grid"]:
        ax.grid(True, color=_style_color(style, "grid"), lw=0.55 * style["line_scale"], alpha=0.7)
    else:
        ax.grid(False)
    label_source = data[name_col].astype(str)
    for x_value, y_point, label, fdr in zip(data["NES"], y_value, label_source, data["fdr"]):
        if fdr <= fdr_threshold:
            ax.annotate(_short(label, 24), (x_value, y_point), xytext=(4, 3), textcoords="offset points", fontsize=7.2)
    ax.set_xlabel("Combined NES")
    ax.set_ylabel("−log10(combined FDR)")
    ax.set_title(title)
    ax.legend(frameon=False)
    _panel_label(ax, chart_name, show_panel_label)
    fig.tight_layout()
    return fig


def _plot_4a(chart_name, primary, title, fdr_threshold, top_n, show_panel_label, **_params):
    style = _params.get("style") or resolve_panel_style(chart_name)
    _required(primary, ["fdr"], "Combined multi-omics pathway table")
    id_col = _pathway_id_column(primary)
    name_col = _pathway_name_column(primary)
    if not id_col or not name_col:
        raise ValueError("Evidence-flow table requires pathway_id and/or pathway_name.")
    layer_columns = {layer: f"{layer}_pval" for layer in OMICS_ORDER}
    missing_layers = [column for column in layer_columns.values() if column not in primary]
    if len(missing_layers) == len(layer_columns):
        raise ValueError("Evidence-flow table requires at least one per-layer *_pval column.")
    data = _numeric(primary, ["fdr"] + list(layer_columns.values())).dropna(subset=["fdr"]).sort_values("fdr")
    data = data.loc[data["fdr"].le(fdr_threshold)].head(max(1, top_n))
    if data.empty:
        raise ValueError(f"No pathways pass FDR ≤ {fdr_threshold:g}.")
    y_paths = np.linspace(0.95, 0.05, len(data))
    y_layers = {"transcriptome": 0.82, "proteome": 0.50, "metabolome": 0.18}
    y_consistency = {"concordant_up": 0.80, "mixed": 0.50, "concordant_down": 0.20, "undetermined": 0.05}
    fig = _prepare_figure((10.0, 6.5), style)
    ax = fig.add_subplot(111)
    for row_tuple, y_value in zip(data.itertuples(index=False), y_paths):
        row = row_tuple._asdict()
        for layer, column in layer_columns.items():
            pvalue = row.get(column)
            if pd.isna(pvalue):
                continue
            weight = 0.5 + min(3.2, -math.log10(max(float(pvalue), 1e-12)))
            ax.plot(
                [0.08, 0.45],
                [y_layers[layer], y_value],
                color=_layer_color(layer, style),
                alpha=max(0.05, style["alpha"] * 0.28),
                lw=weight * style["line_scale"],
            )
        consistency = str(row.get("direction_consistency", "undetermined"))
        if consistency not in y_consistency:
            consistency = "mixed"
        ax.plot(
            [0.55, 0.92],
            [y_value, y_consistency[consistency]],
            color=_consistency_color(style, consistency),
            alpha=max(0.05, style["alpha"] * 0.30),
            lw=1.5 * style["line_scale"],
        )
        pathway_name = str(row.get(name_col, row.get(id_col, "")))
        theme = _theme_for_pathway(pathway_name)
        size = (125 + 150 * min(4, -math.log10(max(float(row["fdr"]), 1e-12)))) * style["point_scale"]
        ax.scatter(0.50, y_value, s=size, color=_theme_color(style, theme), edgecolor=_style_color(style, "edge"), linewidth=0.8 * style["line_scale"], alpha=style["alpha"], zorder=4)
        ax.text(0.50, y_value, _short(row.get(id_col, pathway_name), 12), ha="center", va="center", fontsize=6, color="white", fontweight="bold", zorder=5)
    for layer, y_value in y_layers.items():
        ax.scatter(0.08, y_value, s=520 * style["point_scale"], color=_layer_color(layer, style), edgecolor="white", linewidth=1.2 * style["line_scale"], alpha=style["alpha"], zorder=5)
        ax.text(0.08, y_value, OMICS_SHORT[layer].upper()[:5], ha="center", va="center", color="white", fontsize=6.5, fontweight="bold", zorder=6)
    for consistency, y_value in y_consistency.items():
        ax.scatter(0.92, y_value, s=330 * style["point_scale"], color=_consistency_color(style, consistency), edgecolor="white", linewidth=1.2 * style["line_scale"], alpha=style["alpha"], zorder=5)
        ax.text(0.92, y_value, consistency.replace("concordant_", "").upper()[:5], ha="center", va="center", color="white", fontsize=6, fontweight="bold", zorder=6)
    ax.text(0.08, 1.02, "Omics", ha="center", fontweight="bold")
    ax.text(0.50, 1.02, "Pathways", ha="center", fontweight="bold")
    ax.text(0.92, 1.02, "Direction", ha="center", fontweight="bold")
    ax.set_xlim(-0.05, 1.02)
    ax.set_ylim(0, 1.06)
    ax.axis("off")
    ax.set_title(title, pad=12)
    _panel_label(ax, chart_name, show_panel_label)
    fig.tight_layout()
    return fig


def _plot_4b(chart_name, primary, secondary, title, fdr_threshold, top_n, random_seed, show_panel_label, **_params):
    style = _params.get("style") or resolve_panel_style(chart_name)
    _required(primary, ["pathway_id", "fdr"], "Pathway node table")
    if secondary is None:
        raise ValueError("Pathway Similarity Network requires the pathway edge table as Secondary Data.")
    _required(secondary, ["source", "target"], "Pathway edge table")
    nodes = _numeric(primary, ["fdr"]).dropna(subset=["pathway_id", "fdr"]).sort_values("fdr")
    nodes = nodes.loc[nodes["fdr"].le(fdr_threshold)].head(max(1, top_n))
    keep = set(nodes["pathway_id"].astype(str))
    edges = _numeric(secondary, ["jaccard", "shared_count"])
    edges = edges.loc[edges["source"].astype(str).isin(keep) & edges["target"].astype(str).isin(keep)]
    graph = nx.Graph()
    for row in nodes.to_dict("records"):
        node_id = str(row["pathway_id"])
        name = row.get("pathway_name", node_id)
        graph.add_node(node_id, name=name, theme=row.get("theme") or _theme_for_pathway(name), fdr=row["fdr"], consistency=row.get("direction_consistency", "undetermined"))
    for row in edges.to_dict("records"):
        graph.add_edge(str(row["source"]), str(row["target"]), weight=float(row.get("jaccard") or 0.05), shared=float(row.get("shared_count") or 1))
    if graph.number_of_nodes() == 0:
        raise ValueError(f"No network nodes pass FDR ≤ {fdr_threshold:g}.")
    positions = nx.spring_layout(graph, seed=int(random_seed), k=1.05, iterations=250, weight="weight")
    fig = _prepare_figure((9.0, 7.0), style)
    ax = fig.add_subplot(111)
    for left, right, attrs in graph.edges(data=True):
        ax.plot(
            [positions[left][0], positions[right][0]],
            [positions[left][1], positions[right][1]],
            color=_style_color(style, "network_edge"),
            alpha=max(0.05, style["alpha"] * 0.42),
            lw=(0.7 + attrs["weight"] * 8) * style["line_scale"],
            zorder=1,
        )
    for node, attrs in graph.nodes(data=True):
        x_value, y_value = positions[node]
        size = (140 + 230 * min(4, -math.log10(max(float(attrs["fdr"]), 1e-12)))) * style["point_scale"]
        edge_color = _consistency_color(style, attrs["consistency"])
        ax.scatter(x_value, y_value, s=size, color=_theme_color(style, attrs["theme"]), edgecolor=edge_color, linewidth=2.2 * style["line_scale"], alpha=style["alpha"], zorder=3)
        text = ax.text(x_value, y_value, node, ha="center", va="center", fontsize=7, color="white", fontweight="bold", zorder=4)
        text.set_path_effects([path_effects.withStroke(linewidth=1.3, foreground="#333333")])
    ax.axis("off")
    ax.set_title(title)
    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=_theme_color(style, theme), markersize=9 * math.sqrt(style["point_scale"]), label=theme) for theme in THEME_COLOR]
    ax.legend(handles=handles, frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, -0.08), ncol=3)
    _panel_label(ax, chart_name, show_panel_label)
    fig.tight_layout()
    return fig


def _plot_4c(chart_name, primary, title, top_n, show_panel_label, group_a=None, group_b=None, **_params):
    style = _params.get("style") or resolve_panel_style(chart_name)
    data, label_a, label_b = _prepare_pairwise_effects(primary, group_a, group_b, require_feature=True)
    label_col = _feature_label_column(data)
    if "priority" in data and data["priority"].notna().any():
        data = data.sort_values("priority", ascending=False)
    elif "pathway_occurrence" in data:
        data = data.sort_values("pathway_occurrence", ascending=False)
    data = data.dropna(subset=["effect_group_a", "effect_group_b"]).head(max(1, top_n))
    values = data[["effect_group_a", "effect_group_b"]].to_numpy(dtype=float)
    limit = max(0.5, float(np.nanpercentile(np.abs(values), 96)))
    fig = _prepare_figure((8.5, max(5.0, 0.32 * len(data) + 2.0)), style)
    ax = fig.add_subplot(111)
    cmap = LinearSegmentedColormap.from_list(
        "g2d_diverging",
        [
            _style_color(style, "diverging_low"),
            _style_color(style, "diverging_mid"),
            _style_color(style, "diverging_high"),
        ],
    )
    image = ax.imshow(values, cmap=cmap, norm=TwoSlopeNorm(vcenter=0, vmin=-limit, vmax=limit), aspect="auto")
    labels = [f"{_layer_short(row.omics_type)} | {_short(getattr(row, label_col), 28)}" for row in data.itertuples(index=False)]
    ax.set_yticks(range(len(labels)), labels, fontsize=8)
    ax.set_xticks([0, 1], [label_a, label_b])
    ax.set_title(title)
    if "pathway_occurrence" in data:
        for row_index, count in enumerate(data["pathway_occurrence"]):
            if pd.notna(count):
                ax.text(1.60, row_index, f"{int(count)} paths", va="center", fontsize=7, color=_style_color(style, "text"))
        ax.set_xlim(-0.5, 2.40)
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="Group-specific effect")
    _panel_label(ax, chart_name, show_panel_label)
    fig.tight_layout()
    return fig


def _plot_4d(chart_name, primary, title, fdr_threshold, top_n, show_panel_label, **_params):
    style = _params.get("style") or resolve_panel_style(chart_name)
    _required(primary, ["fdr", "transcriptome_NES", "proteome_NES", "metabolome_NES"], "Combined pathway table")
    name_col = _pathway_name_column(primary)
    if not name_col:
        raise ValueError("Combined pathway table requires pathway_name or pathway_id.")
    data = _numeric(primary, ["fdr", "transcriptome_NES", "proteome_NES", "metabolome_NES"]).dropna(subset=["fdr"]).sort_values("fdr")
    data = data.loc[data["fdr"].le(fdr_threshold)].head(max(1, top_n))
    if data.empty:
        raise ValueError(f"No pathways pass FDR ≤ {fdr_threshold:g}.")
    fig = _prepare_figure((10.0, 5.8), style)
    ax = fig.add_subplot(111)
    x = np.arange(3)
    for index, row in enumerate(data.itertuples(index=False)):
        values = np.asarray([row.transcriptome_NES, row.proteome_NES, row.metabolome_NES], dtype=float)
        mask = np.isfinite(values)
        color = _style_color(style, f"series_{index % 10 + 1}")
        if mask.sum() > 1:
            ax.plot(x[mask], values[mask], color=color, alpha=style["alpha"], lw=1.6 * style["line_scale"])
        ax.scatter(x[mask], values[mask], color=color, s=52 * style["point_scale"], alpha=style["alpha"], label=_short(getattr(row, name_col), 34), zorder=3)
    ax.axhline(0, color=_style_color(style, "edge"), lw=0.9 * style["line_scale"])
    ax.set_xticks(x, ["RNA", "Protein", "Metabolite"])
    ax.set_ylabel("Layer NES")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=7.5, loc="center left", bbox_to_anchor=(1.02, 0.5))
    if style["show_grid"]:
        ax.grid(True, axis="y", color=_style_color(style, "grid"), lw=0.7 * style["line_scale"])
    else:
        ax.grid(False)
    _panel_label(ax, chart_name, show_panel_label)
    fig.tight_layout()
    return fig


PLOTTERS = {
    "figure2A": _plot_2a,
    "figure2B": _plot_2b,
    "figure2C": _plot_2c,
    "figure3A": _plot_3a,
    "figure3B": _plot_3b,
    "figure3C": _plot_3c,
    "figure3D": _plot_3d,
    "figure3E": _plot_3e,
    "figure4A": _plot_4a,
    "figure4B": _plot_4b,
    "figure4C": _plot_4c,
    "figure4D": _plot_4d,
}


def plot_scientific_multiomics_panel(
    chart_name,
    primary,
    secondary=None,
    title=None,
    fdr_threshold=0.25,
    top_n=12,
    top_n_per_omics=False,
    random_seed=42,
    show_panel_label=False,
    group_a=None,
    group_b=None,
    comparison_mode="pairwise",
    time_col=None,
    time_order=None,
    stratify_col=None,
    strata=None,
    state_col=None,
    state_source="auto",
    effect_col=None,
    significance_col=None,
    significance_threshold=0.05,
    abs_log2fc_threshold=0.5,
    transition_metric="count",
    missing_policy="break",
    min_transition_count=1,
    show_counts=True,
    show_transition_labels=False,
    close_cycle=False,
    style=None,
):
    """Render one selected panel from explicit plot-ready data frames."""
    spec = panel_spec(chart_name)
    if not isinstance(primary, pd.DataFrame) or primary.empty:
        raise ValueError("Primary Data must be a non-empty table.")
    if secondary is not None and (not isinstance(secondary, pd.DataFrame) or secondary.empty):
        secondary = None
    resolved_style = resolve_panel_style(chart_name, style)
    plotter = PLOTTERS[spec["panel_id"]]
    figure = plotter(
        chart_name=chart_name,
        primary=primary.copy(),
        secondary=secondary.copy() if secondary is not None else None,
        title=str(title or spec["default_title"]),
        fdr_threshold=float(fdr_threshold),
        top_n=max(1, int(top_n)),
        top_n_per_omics=_style_bool(top_n_per_omics, False),
        random_seed=int(random_seed),
        show_panel_label=bool(show_panel_label),
        group_a=None if group_a is None else str(group_a),
        group_b=None if group_b is None else str(group_b),
        comparison_mode=comparison_mode,
        time_col=time_col,
        time_order=time_order,
        stratify_col=stratify_col,
        strata=strata,
        state_col=state_col,
        state_source=state_source,
        effect_col=effect_col,
        significance_col=significance_col,
        significance_threshold=float(significance_threshold),
        abs_log2fc_threshold=float(abs_log2fc_threshold),
        transition_metric=transition_metric,
        missing_policy=missing_policy,
        min_transition_count=max(1, int(min_transition_count)),
        show_counts=_style_bool(show_counts, True),
        show_transition_labels=_style_bool(show_transition_labels, False),
        close_cycle=_style_bool(close_cycle, False),
        style=resolved_style,
    )
    return _apply_panel_style(figure, resolved_style)


def _example_pathways():
    names = [
        "RNA transport",
        "Spliceosome",
        "Fatty acid metabolism",
        "Bile secretion",
        "Peroxisome",
        "Glycine, serine and threonine metabolism",
        "Porphyrin metabolism",
        "Retinol metabolism",
    ]
    rows = []
    for index, name in enumerate(names):
        row = {
            "pathway_id": f"{800 + index:05d}",
            "pathway_name": name,
            "NES": (-1 if index % 3 == 0 else 1) * (1.1 + index * 0.13),
            "fdr": 0.008 + index * 0.021,
            "supporting_omics": 1 + index % 3,
            "direction_consistency": ("concordant_up", "mixed", "concordant_down")[index % 3],
        }
        for layer_index, layer in enumerate(OMICS_ORDER):
            row[f"{layer}_NES"] = row["NES"] * (0.65 + 0.17 * layer_index) + (layer_index - 1) * 0.15
            row[f"{layer}_pval"] = min(0.9, row["fdr"] * (1.1 + layer_index * 0.8))
            row[f"{layer}_fdr"] = min(0.99, row["fdr"] * (1.4 + layer_index * 0.7))
        rows.append(row)
    return pd.DataFrame(rows)


def example_panel_data(chart_name, comparison_mode="pairwise"):
    """Return deterministic primary/secondary example data for UI previews/tests."""
    panel_id = panel_spec(chart_name)["panel_id"]
    rng = np.random.default_rng(42)
    if panel_id == "figure2A":
        rows = []
        for omics_index, omics_name in enumerate(OMICS_ORDER):
            measured = (14000, 7100, 1480)[omics_index]
            for comparison_index, comparison in enumerate(("Control", "Treatment", "Combined")):
                proportion = 0.07 + 0.035 * omics_index + 0.018 * comparison_index
                rows.append({"omics_type": omics_name, "comparison": comparison, "measured": measured, "nominal_p_lt_0_05": int(measured * proportion), "proportion": proportion})
        return pd.DataFrame(rows), None
    if panel_id == "figure2B":
        primary = pd.DataFrame({"signature": ["transcriptome", "proteome", "metabolome", "transcriptome;proteome", "transcriptome;metabolome", "proteome;metabolome", "transcriptome;proteome;metabolome"], "intersection_size": [22, 18, 15, 12, 9, 7, 5]})
        secondary = pd.DataFrame({"omics_type": OMICS_ORDER, "set_size": [48, 42, 36]})
        return primary, secondary
    pathways = _example_pathways()
    if panel_id == "figure2C":
        rows = []
        for row in pathways.to_dict("records"):
            for layer in OMICS_ORDER + ["combined"]:
                rows.append({"pathway_name": row["pathway_name"], "layer": layer, "NES": row["NES"] if layer == "combined" else row[f"{layer}_NES"], "fdr": row["fdr"] if layer == "combined" else row[f"{layer}_fdr"], "combined_fdr": row["fdr"]})
        return pd.DataFrame(rows), None
    if panel_id == "figure3A":
        mode = _normalise_comparison_mode(comparison_mode)
        if mode != "pairwise":
            timepoints = (
                ("ZT0", "ZT4", "ZT8", "ZT12", "ZT16", "ZT20")
                if mode == "cyclic"
                else ("Control", "1w", "2w", "4w", "8w")
            )
            rows = []
            states = np.asarray(("up", "no_change", "down"), dtype=object)
            for omics_index, omics_name in enumerate(OMICS_ORDER):
                for sex_index, sex in enumerate(("Male", "Female")):
                    for feature_index in range(90):
                        current = rng.choice(states, p=(0.18, 0.64, 0.18))
                        for time_index, timepoint in enumerate(timepoints):
                            if time_index:
                                stay = max(0.40, 0.72 - 0.06 * omics_index + 0.03 * sex_index)
                                if rng.random() > stay:
                                    current = rng.choice(states[states != current])
                            rows.append(
                                {
                                    "layer": omics_name,
                                    "feature_id": f"{omics_name}_{feature_index + 1}",
                                    "sex": sex,
                                    "timepoint": timepoint,
                                    "state": current,
                                }
                            )
            return pd.DataFrame(rows), None
        rows = []
        for omics_index, omics_name in enumerate(OMICS_ORDER):
            for feature_index in range(120):
                state_a = rng.choice(("up", "no_change", "down"), p=(0.20, 0.60, 0.20))
                state_b = rng.choice(("up", "no_change", "down"), p=(0.27, 0.48, 0.25))
                feature = f"{omics_name}_{feature_index + 1}"
                rows.extend(
                    (
                        {"layer": omics_name, "feature_id": feature, "group": "Control", "state": state_a},
                        {"layer": omics_name, "feature_id": feature, "group": "Treatment", "state": state_b},
                    )
                )
        return pd.DataFrame(rows), None
    if panel_id == "figure3B":
        rows = []
        for omics_index, omics_name in enumerate(OMICS_ORDER):
            effect_a = rng.normal(0, 1 + 0.15 * omics_index, 260)
            effect_b = 0.62 * effect_a + rng.normal(0, 0.75, 260)
            for feature_index, (value_a, value_b) in enumerate(zip(effect_a, effect_b)):
                feature = f"{omics_name}_{feature_index + 1}"
                rows.extend(
                    (
                        {"layer": omics_name, "feature_id": feature, "group": "Control", "effect": value_a},
                        {"layer": omics_name, "feature_id": feature, "group": "Treatment", "effect": value_b},
                    )
                )
        return pd.DataFrame(rows), None
    if panel_id == "figure3C":
        rows = []
        for index in range(18):
            value_a = float(rng.normal(0, 1.5))
            value_b = float(rng.normal(0, 1.5))
            priority = abs(value_a - value_b)
            layer = OMICS_ORDER[index % 3]
            rows.extend(
                (
                    {"layer": layer, "feature_id": f"Feature_{index + 1}", "group": "Control", "effect": value_a, "priority": priority},
                    {"layer": layer, "feature_id": f"Feature_{index + 1}", "group": "Treatment", "effect": value_b, "priority": priority},
                )
            )
        return pd.DataFrame(rows), None
    if panel_id == "figure3D":
        rows = []
        categories = ["both up", "both down", "group a only", "group b only", "discordant", "neither"]
        for omics_index, omics_name in enumerate(OMICS_ORDER):
            values = rng.dirichlet(np.ones(len(categories)) + omics_index * 0.2)
            rows.extend({"layer": omics_name, "response_pattern": category, "proportion": value} for category, value in zip(categories, values))
        return pd.DataFrame(rows), None
    if panel_id in ("figure3E", "figure4A", "figure4D"):
        return pathways, None
    if panel_id == "figure4B":
        nodes = pathways.copy()
        nodes["theme"] = nodes["pathway_name"].map(_theme_for_pathway)
        edges = []
        ids = nodes["pathway_id"].tolist()
        for index in range(len(ids) - 1):
            edges.append({"source": ids[index], "target": ids[index + 1], "jaccard": 0.08 + 0.025 * (index % 3), "shared_count": 2 + index % 4})
        edges.extend([{"source": ids[0], "target": ids[3], "jaccard": 0.12, "shared_count": 4}, {"source": ids[2], "target": ids[6], "jaccard": 0.10, "shared_count": 3}])
        return nodes, pd.DataFrame(edges)
    if panel_id == "figure4C":
        rows = []
        for index in range(21):
            value_a = float(rng.normal(0, 1.2))
            value_b = float(rng.normal(0, 1.2))
            occurrence = int(rng.integers(1, 8))
            priority = occurrence * 2 + max(abs(value_a), abs(value_b))
            layer = OMICS_ORDER[index % 3]
            rows.extend(
                (
                    {"layer": layer, "feature_id": f"Feature_{index + 1}", "group": "Control", "effect": value_a, "pathway_occurrence": occurrence, "priority": priority},
                    {"layer": layer, "feature_id": f"Feature_{index + 1}", "group": "Treatment", "effect": value_b, "pathway_occurrence": occurrence, "priority": priority},
                )
            )
        return pd.DataFrame(rows), None
    raise ValueError(f"No example data are defined for {chart_name}")
