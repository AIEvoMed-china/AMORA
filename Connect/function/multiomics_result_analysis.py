"""Result-layer analysis for independently fitted multi-omics workflows.

This module never fits a shared model across assays.  It standardizes completed
per-omics differential/enrichment tables, performs explicit cross-layer tests,
and prepares tables consumed by AMORA's existing plotting functions.
"""

from __future__ import annotations

import itertools
import math
import re
from collections import OrderedDict
from typing import Mapping, Sequence

import numpy as np
import pandas as pd
from scipy.stats import binomtest, chi2, fisher_exact, norm, spearmanr

try:
    from function.multiomics import (
        build_correlation_pair_summary,
        build_feature_sets_for_venn,
        build_integrated_candidates,
        build_multiomics_correlation_pairs,
        build_multiomics_evidence_matrix,
        build_multiomics_network_edges,
        build_omics_layer_summary,
        build_upset_intersections,
        standardize_omics_result_table,
    )
except ImportError:
    from Connect.function.multiomics import (
        build_correlation_pair_summary,
        build_feature_sets_for_venn,
        build_integrated_candidates,
        build_multiomics_correlation_pairs,
        build_multiomics_evidence_matrix,
        build_multiomics_network_edges,
        build_omics_layer_summary,
        build_upset_intersections,
        standardize_omics_result_table,
    )


OMICS_ORDER = ("transcriptome", "proteome", "metabolome")


def _bh(values):
    series = pd.to_numeric(pd.Series(values), errors="coerce")
    output = pd.Series(np.nan, index=series.index, dtype=float)
    valid = series.notna()
    if not valid.any():
        return output.to_numpy()
    array = series.loc[valid].clip(lower=0, upper=1).to_numpy(dtype=float)
    order = np.argsort(array)
    ranked = array[order]
    adjusted = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    restored = np.empty_like(adjusted)
    restored[order] = np.clip(adjusted, 0, 1)
    output.loc[valid] = restored
    return output.to_numpy()


def _layer_sort(value):
    text = str(value)
    return (OMICS_ORDER.index(text) if text in OMICS_ORDER else len(OMICS_ORDER), text)


def standardize_independent_differential_results(
    layer_results: Mapping[str, pd.DataFrame],
    *,
    pvalue_threshold=0.05,
    abs_log2fc_threshold=1.0,
):
    tables = []
    for layer, source in sorted((layer_results or {}).items(), key=lambda item: _layer_sort(item[0])):
        if source is None or source.empty:
            continue
        frame = source.copy()
        explicit_mapping_col = next(
            (
                column for column in (
                    "cross_omics_entity_id", "canonical_cross_omics_id",
                    "mapped_gene_symbol", "mapped_common_entity_id",
                )
                if column in frame.columns
            ),
            None,
        )
        if explicit_mapping_col:
            source_feature_col = next(
                (
                    column for column in (
                        "feature_id", "gene_name", "geneid", "gene_id",
                        "gene_symbol", "metabolite_id", "metabolite_name",
                    )
                    if column in frame.columns
                ),
                None,
            )
            mapped_ids = frame[explicit_mapping_col].fillna("").astype(str).str.strip()
            frame["source_feature_id"] = (
                frame[source_feature_col].astype(str)
                if source_feature_col else frame.index.astype(str)
            )
            if "feature_id" not in frame.columns:
                frame["feature_id"] = frame["source_feature_id"]
            frame.loc[mapped_ids.ne(""), "feature_id"] = mapped_ids.loc[mapped_ids.ne("")]
        frame["omics_type"] = str(layer)
        standardized = standardize_omics_result_table(
            f"independent_{layer}_differential.csv",
            df=frame,
            omics_type=str(layer),
            pvalue_threshold=float(pvalue_threshold),
            log2fc_threshold=float(abs_log2fc_threshold),
        )
        if not standardized.empty:
            if str(layer) == "metabolome" and not explicit_mapping_col:
                standardized["feature_key"] = (
                    "METABOLITE::" + standardized["feature_key"].astype(str)
                )
            standardized["analysis_scope"] = "independent_per_omics"
            standardized["explicit_cross_omics_mapping"] = bool(explicit_mapping_col)
            standardized["id_mapping_basis"] = explicit_mapping_col or "native_feature_label"
            tables.append(standardized)
    if not tables:
        return pd.DataFrame()
    return pd.concat(tables, ignore_index=True, sort=False)


def _prepare_standardized_results(standardized):
    """Keep metabolite feature identities outside the gene/protein ID space."""
    result = standardized.copy()
    if result.empty:
        return result
    result["omics_type"] = result.get("omics_type", "").fillna("").astype(str)
    result["feature_key"] = result.get("feature_key", "").fillna("").astype(str)
    metabolite = result["omics_type"].str.casefold().eq("metabolome")
    unprefixed = metabolite & ~result["feature_key"].str.startswith("METABOLITE::")
    result.loc[unprefixed, "feature_key"] = (
        "METABOLITE::" + result.loc[unprefixed, "feature_key"]
    )
    return result


def _best_feature_rows(standardized):
    work = standardized.copy()
    work["log2fc"] = pd.to_numeric(work.get("log2fc"), errors="coerce")
    work["padj"] = pd.to_numeric(work.get("padj"), errors="coerce")
    work["pvalue"] = pd.to_numeric(work.get("pvalue"), errors="coerce")
    work["_best_p"] = work["padj"].where(work["padj"].notna(), work["pvalue"])
    work["_abs_fc"] = work["log2fc"].abs()
    return (
        work.sort_values(["_best_p", "_abs_fc"], ascending=[True, False], na_position="last")
        .drop_duplicates(["omics_type", "feature_key"])
    )


def _four_state_tables(standardized, layers, pvalue_threshold, abs_log2fc_threshold):
    best = _best_feature_rows(standardized)
    feature_keys = sorted(best["feature_key"].dropna().astype(str).unique())
    lookup = {
        (str(row.get("omics_type")), str(row.get("feature_key"))): row
        for _, row in best.iterrows()
    }
    wide_rows = []
    long_rows = []
    for feature in feature_keys:
        out = {"feature_key": feature}
        labels = []
        for time_index, layer in enumerate(layers):
            row = lookup.get((layer, feature))
            if row is None:
                state, four_state, effect, significance = "missing", "missing", np.nan, np.nan
            else:
                effect_value = row.get("log2fc")
                effect = float(effect_value) if pd.notna(effect_value) else np.nan
                significance = row.get("_best_p")
                significant = (
                    pd.notna(significance)
                    and float(significance) <= float(pvalue_threshold)
                    and pd.notna(effect)
                    and abs(effect) >= float(abs_log2fc_threshold)
                )
                state = "up" if significant and effect > 0 else "down" if significant else "no_change"
                if pd.isna(effect):
                    four_state = "missing"
                elif effect > 0:
                    four_state = "up_significant" if significant else "up_nonsignificant"
                elif effect < 0:
                    four_state = "down_significant" if significant else "down_nonsignificant"
                else:
                    four_state = "zero_effect"
                label = str(row.get("feature_name", "") or "")
                if label:
                    labels.append(label)
            out[f"{layer}_state"] = state
            out[f"{layer}_four_state"] = four_state
            out[f"{layer}_log2fc"] = effect
            out[f"{layer}_padj_or_pvalue"] = significance
            long_rows.append({
                "feature_id": feature,
                "feature_key": feature,
                "omics_type": "cross_omics",
                "timepoint": layer,
                "time_index": time_index,
                "state": state,
                "four_state": four_state,
                "effect": effect,
                "padj": significance,
            })
        out["feature_name"] = next(iter(labels), feature)
        out["state_signature"] = ";".join(out[f"{layer}_state"] for layer in layers)
        wide_rows.append(out)
    return pd.DataFrame(wide_rows), pd.DataFrame(long_rows)


def _feature_pair_statistics(standardized, layers):
    best = _best_feature_rows(standardized)
    pair_rows = []
    test_rows = []
    for layer_x, layer_y in itertools.combinations(layers, 2):
        left = best[best["omics_type"].astype(str) == layer_x].set_index("feature_key")
        right = best[best["omics_type"].astype(str) == layer_y].set_index("feature_key")
        left_keys = set(left.index.astype(str))
        right_keys = set(right.index.astype(str))
        universe = sorted(left_keys.intersection(right_keys))
        explicit_x = bool(left.get("explicit_cross_omics_mapping", pd.Series(False, index=left.index)).fillna(False).any())
        explicit_y = bool(right.get("explicit_cross_omics_mapping", pd.Series(False, index=right.index)).fillna(False).any())
        comparable = "metabolome" not in {layer_x, layer_y} or (explicit_x and explicit_y)
        left = left.reindex(universe)
        right = right.reindex(universe)
        sig_x = left.get("is_candidate", pd.Series(False, index=left.index)).fillna(False).astype(bool)
        sig_y = right.get("is_candidate", pd.Series(False, index=right.index)).fillna(False).astype(bool)
        both = sig_x & sig_y
        only_x = sig_x & ~sig_y
        only_y = ~sig_x & sig_y
        neither = ~sig_x & ~sig_y
        odds_ratio, overlap_p = fisher_exact(
            [[int(both.sum()), int(only_x.sum())], [int(only_y.sum()), int(neither.sum())]],
            alternative="greater",
        ) if universe and comparable else (np.nan, np.nan)

        x = pd.to_numeric(left.get("log2fc"), errors="coerce")
        y = pd.to_numeric(right.get("log2fc"), errors="coerce")
        numeric = x.notna() & y.notna()
        if comparable and numeric.sum() >= 3 and x[numeric].nunique() > 1 and y[numeric].nunique() > 1:
            rho, spearman_p = spearmanr(x[numeric], y[numeric])
        else:
            rho, spearman_p = np.nan, np.nan
        direction_scope = both & x.notna() & y.notna() & x.ne(0) & y.ne(0)
        same_direction = int(((x[direction_scope] * y[direction_scope]) > 0).sum())
        direction_n = int(direction_scope.sum())
        direction_p = (
            float(binomtest(same_direction, direction_n, 0.5, alternative="greater").pvalue)
            if direction_n and comparable else np.nan
        )
        pair = f"{layer_x} vs {layer_y}"
        pair_rows.append({
            "omics_pair": pair,
            "omics_x": layer_x,
            "omics_y": layer_y,
            "comparison_status": "tested" if comparable else "not_tested_incompatible_id_space",
            "id_mapping_basis": "explicit_common_entity" if explicit_x and explicit_y else "native_label_match",
            "tested_features_x": len(left_keys),
            "tested_features_y": len(right_keys),
            "shared_tested_universe": len(universe),
            "unmatched_features_x": len(left_keys - right_keys),
            "unmatched_features_y": len(right_keys - left_keys),
            "mapping_retention_x": len(universe) / len(left_keys) if left_keys else np.nan,
            "mapping_retention_y": len(universe) / len(right_keys) if right_keys else np.nan,
            "mapping_information_loss_x": 1 - len(universe) / len(left_keys) if left_keys else np.nan,
            "mapping_information_loss_y": 1 - len(universe) / len(right_keys) if right_keys else np.nan,
            "candidate_x": int(sig_x.sum()),
            "candidate_y": int(sig_y.sum()),
            "candidate_overlap": int(both.sum()),
            "fisher_overlap_odds_ratio": odds_ratio,
            "fisher_overlap_pvalue": overlap_p,
            "spearman_n": int(numeric.sum()),
            "spearman_rho": rho,
            "spearman_pvalue": spearman_p,
            "direction_test_n": direction_n,
            "same_direction_count": same_direction,
            "same_direction_fraction": same_direction / direction_n if direction_n else np.nan,
            "binomial_direction_pvalue": direction_p,
        })
        test_rows.extend([
            {"omics_pair": pair, "test_family": "fisher_candidate_overlap", "pvalue": overlap_p, "effect": odds_ratio, "n": len(universe)},
            {"omics_pair": pair, "test_family": "spearman_effect_concordance", "pvalue": spearman_p, "effect": rho, "n": int(numeric.sum())},
            {"omics_pair": pair, "test_family": "binomial_direction_concordance", "pvalue": direction_p, "effect": same_direction / direction_n if direction_n else np.nan, "n": direction_n},
        ])
    summary = pd.DataFrame(pair_rows)
    tests = pd.DataFrame(test_rows)
    if not summary.empty:
        for column in ("fisher_overlap_pvalue", "spearman_pvalue", "binomial_direction_pvalue"):
            summary[column.replace("pvalue", "fdr")] = _bh(summary[column])
    if not tests.empty:
        tests["family_fdr"] = tests.groupby("test_family", group_keys=False)["pvalue"].transform(
            lambda values: pd.Series(_bh(values), index=values.index)
        )
        tests["global_cross_omics_fdr"] = _bh(tests["pvalue"])
    return summary, tests


def _forest_ready(layer_results):
    rows = []
    for layer, table in (layer_results or {}).items():
        if table is None or table.empty:
            continue
        se_col = next((col for col in ("lfcSE", "log2fc_se", "se", "std_error") if col in table.columns), None)
        effect_col = next((col for col in ("log2fc", "log2FoldChange", "logFC") if col in table.columns), None)
        if not se_col or not effect_col:
            continue
        feature_col = next((col for col in ("feature_id", "geneid", "gene_id", "gene_name") if col in table.columns), None)
        for idx, row in table.iterrows():
            effect = pd.to_numeric(pd.Series([row.get(effect_col)]), errors="coerce").iloc[0]
            se = pd.to_numeric(pd.Series([row.get(se_col)]), errors="coerce").iloc[0]
            if pd.isna(effect) or pd.isna(se) or se < 0:
                continue
            rows.append({
                "feature_id": row.get(feature_col, idx), "omics_type": layer,
                "effect": effect, "standard_error": se,
                "ci_lower": effect - 1.96 * se, "ci_upper": effect + 1.96 * se,
            })
    return pd.DataFrame(rows)


def build_feature_result_analysis(
    layer_results,
    *,
    pvalue_threshold=0.05,
    abs_log2fc_threshold=1.0,
):
    standardized = standardize_independent_differential_results(
        layer_results,
        pvalue_threshold=pvalue_threshold,
        abs_log2fc_threshold=abs_log2fc_threshold,
    )
    return build_feature_result_analysis_from_standardized(
        standardized,
        layer_results=layer_results,
        pvalue_threshold=pvalue_threshold,
        abs_log2fc_threshold=abs_log2fc_threshold,
    )


def build_feature_result_analysis_from_standardized(
    standardized,
    *,
    layer_results=None,
    pvalue_threshold=0.05,
    abs_log2fc_threshold=1.0,
):
    """Run result-layer tests from an already standardized integration table."""
    if standardized.empty:
        return {}
    standardized = _prepare_standardized_results(standardized)
    layers = sorted(standardized["omics_type"].dropna().astype(str).unique(), key=_layer_sort)
    integrated = build_integrated_candidates(standardized)
    evidence = build_multiomics_evidence_matrix(standardized, integrated)
    pair_statistics, formal_tests = _feature_pair_statistics(standardized, layers)
    correlation_pairs = build_multiomics_correlation_pairs(standardized)
    if not correlation_pairs.empty and not pair_statistics.empty:
        tested_pairs = set(
            pair_statistics.loc[
                pair_statistics["comparison_status"] == "tested", "omics_pair"
            ].astype(str)
        )
        correlation_pairs = correlation_pairs[
            correlation_pairs["omics_pair"].astype(str).isin(tested_pairs)
        ].copy()
    correlation_summary = build_correlation_pair_summary(correlation_pairs)
    states, state_flow = _four_state_tables(
        standardized, layers, pvalue_threshold, abs_log2fc_threshold
    )
    venn, members = build_feature_sets_for_venn(standardized)
    upset = build_upset_intersections(members)
    return {
        "standardized_results": standardized,
        "omics_summary": build_omics_layer_summary(standardized),
        "integrated_candidates": integrated,
        "evidence_matrix": evidence,
        "correlation_pairs": correlation_pairs,
        "correlation_summary": correlation_summary,
        "pairwise_statistics": pair_statistics,
        "formal_tests": formal_tests,
        "four_state_matrix": states,
        "state_flow_long": state_flow,
        "feature_sets": venn,
        "feature_set_members": members,
        "upset_intersections": upset,
        "network_edges": build_multiomics_network_edges(standardized, integrated),
        "forest_plot_ready": _forest_ready(layer_results or {}),
    }


def _pathway_key(term):
    text = str(term or "").strip()
    match = re.search(r"(?<!\d)(\d{5})(?!\d)", text)
    return match.group(1) if match else re.sub(r"[^a-z0-9]+", " ", text.casefold()).strip()


def _pathway_result_value(result, aliases, default=None):
    """Read common GSEA column aliases from row dictionaries."""

    normalized = {
        re.sub(r"[^a-z0-9]+", "", str(key).casefold()): value
        for key, value in (result or {}).items()
    }
    for alias in aliases:
        key = re.sub(r"[^a-z0-9]+", "", str(alias).casefold())
        if key in normalized:
            return normalized[key]
    return default


def _pathway_rows(layer_results, msea_results=None):
    rows = []
    for layer, results in (layer_results or {}).items():
        for result in results or []:
            term = str(_pathway_result_value(
                result,
                ("Term", "pathway_name", "pathway", "description", "name"),
                "",
            ) or "").strip()
            rows.append({
                "pathway_key": _pathway_key(term),
                "pathway_id": _pathway_result_value(result, ("pathway_id", "id"), ""),
                "pathway_name": term, "omics_type": str(layer), "method": "gsea",
                "NES": pd.to_numeric(pd.Series([_pathway_result_value(
                    result,
                    ("NES", "normalized_enrichment_score", "enrichment_score"),
                )]), errors="coerce").iloc[0],
                "pvalue": pd.to_numeric(pd.Series([_pathway_result_value(
                    result,
                    ("pval", "p-value", "pvalue", "nom p-val", "nominal_pvalue"),
                )]), errors="coerce").iloc[0],
                "fdr": pd.to_numeric(pd.Series([_pathway_result_value(
                    result,
                    ("fdr", "FDR q-val", "padj", "adjusted_pvalue", "qvalue"),
                )]), errors="coerce").iloc[0],
                "members": _pathway_result_value(
                    result,
                    ("leading_edge_genes", "lead_genes", "ledge_genes", "details"),
                    [],
                ),
            })
    for result in msea_results or []:
        term = str(_pathway_result_value(
            result,
            ("Term", "pathway_name", "pathway", "description", "name"),
            "",
        ) or "").strip()
        rows.append({
            "pathway_key": _pathway_key(term),
            "pathway_id": _pathway_result_value(result, ("pathway_id", "id"), ""),
            "pathway_name": term, "omics_type": "metabolome_msea", "method": "msea",
            "NES": pd.to_numeric(pd.Series([_pathway_result_value(
                result,
                ("NES", "normalized_enrichment_score", "enrichment_score"),
            )]), errors="coerce").iloc[0],
            "pvalue": pd.to_numeric(pd.Series([_pathway_result_value(
                result,
                ("pval", "p-value", "pvalue", "nom p-val", "nominal_pvalue"),
            )]), errors="coerce").iloc[0],
            "fdr": pd.to_numeric(pd.Series([_pathway_result_value(
                result,
                ("fdr", "FDR q-val", "padj", "adjusted_pvalue", "qvalue"),
            )]), errors="coerce").iloc[0],
            "members": _pathway_result_value(
                result, ("hit_genes", "details"), [],
            ),
        })
    return pd.DataFrame(rows)


def _combine_pathway_evidence(gsea_long):
    rows = []
    for pathway_key, sub in gsea_long[gsea_long["method"] == "gsea"].groupby("pathway_key"):
        valid = sub[pd.to_numeric(sub["pvalue"], errors="coerce").notna()].copy()
        if valid.empty:
            continue
        pvalues = pd.to_numeric(valid["pvalue"], errors="coerce").clip(1e-300, 1).to_numpy()
        fisher_stat = float(-2 * np.log(pvalues).sum())
        fisher_p = float(chi2.sf(fisher_stat, 2 * len(pvalues)))
        effects = pd.to_numeric(valid["NES"], errors="coerce").fillna(0).to_numpy()
        signed_z = np.sign(effects) * norm.isf(pvalues / 2.0)
        stouffer_z = float(signed_z.sum() / math.sqrt(len(signed_z)))
        stouffer_p = float(2 * norm.sf(abs(stouffer_z)))
        up_count = int((effects > 0).sum())
        down_count = int((effects < 0).sum())
        directional_n = up_count + down_count
        majority = max(up_count, down_count)
        direction_p = float(binomtest(majority, directional_n, 0.5, alternative="greater").pvalue) if directional_n else np.nan
        rows.append({
            "pathway_key": pathway_key,
            "pathway_name": valid.iloc[0]["pathway_name"],
            "supporting_omics": int(valid["omics_type"].nunique()),
            "fisher_statistic": fisher_stat, "fisher_pvalue": fisher_p,
            "stouffer_z": stouffer_z, "stouffer_pvalue": stouffer_p,
            "up_omics_count": up_count, "down_omics_count": down_count,
            "direction_consistency": "concordant_up" if up_count and not down_count else "concordant_down" if down_count and not up_count else "mixed" if up_count and down_count else "undetermined",
            "binomial_direction_pvalue": direction_p,
        })
    combined = pd.DataFrame(rows)
    if not combined.empty:
        combined["fisher_fdr"] = _bh(combined["fisher_pvalue"])
        combined["stouffer_fdr"] = _bh(combined["stouffer_pvalue"])
        combined["binomial_direction_fdr"] = _bh(combined["binomial_direction_pvalue"])
    return combined


def build_pathway_result_analysis(layer_results, msea_results=None, combined_results=None, *, fdr_threshold=0.05):
    long = _pathway_rows(layer_results, msea_results=msea_results)
    if long.empty:
        return {}
    significant = long[pd.to_numeric(long["fdr"], errors="coerce") <= float(fdr_threshold)].copy()
    memberships = significant.groupby("pathway_key")["omics_type"].agg(lambda values: sorted(set(values)))
    intersections = []
    for signature, keys in itertools.groupby(
        sorted(((";".join(values), key) for key, values in memberships.items())),
        key=lambda item: item[0],
    ):
        key_list = [item[1] for item in keys]
        intersections.append({"signature": signature, "intersection_size": len(key_list), "pathway_keys": ";".join(key_list)})
    intersections = pd.DataFrame(intersections)
    observed_layers = (
        long["omics_type"].dropna().astype(str).drop_duplicates().tolist()
    )
    layers = (
        sorted(observed_layers, key=_layer_sort)
        if all(layer in OMICS_ORDER or layer == "metabolome_msea" for layer in observed_layers)
        else observed_layers
    )
    set_sizes = pd.DataFrame({
        "omics_type": layers,
        "set_size": [
            int(significant.loc[significant["omics_type"] == layer, "pathway_key"].nunique())
            for layer in layers
        ],
    })

    overlap_rows = []
    all_keys = set(long.loc[long["method"] == "gsea", "pathway_key"].astype(str))
    observed_gsea_layers = (
        long.loc[long["method"] == "gsea", "omics_type"]
        .dropna().astype(str).drop_duplicates().tolist()
    )
    gsea_layers = (
        sorted(observed_gsea_layers, key=_layer_sort)
        if all(layer in OMICS_ORDER for layer in observed_gsea_layers)
        else observed_gsea_layers
    )
    for left, right in itertools.combinations(gsea_layers, 2):
        left_set = set(significant.loc[significant["omics_type"] == left, "pathway_key"].astype(str))
        right_set = set(significant.loc[significant["omics_type"] == right, "pathway_key"].astype(str))
        both = len(left_set & right_set)
        only_left = len(left_set - right_set)
        only_right = len(right_set - left_set)
        neither = len(all_keys - (left_set | right_set))
        odds, pvalue = fisher_exact([[both, only_left], [only_right, neither]], alternative="greater")
        overlap_rows.append({
            "omics_pair": f"{left} vs {right}", "pathway_universe": len(all_keys),
            "overlap": both, "left_only": only_left, "right_only": only_right,
            "fisher_odds_ratio": odds, "fisher_pvalue": pvalue,
        })
    overlap_tests = pd.DataFrame(overlap_rows)
    if not overlap_tests.empty:
        overlap_tests["fisher_fdr"] = _bh(overlap_tests["fisher_pvalue"])

    combined = _combine_pathway_evidence(long)
    summary = combined.copy()
    for layer in OMICS_ORDER:
        layer_table = long[(long["method"] == "gsea") & (long["omics_type"] == layer)].drop_duplicates("pathway_key").set_index("pathway_key")
        if not summary.empty:
            summary[f"{layer}_NES"] = summary["pathway_key"].map(layer_table["NES"] if not layer_table.empty else {})
            summary[f"{layer}_pval"] = summary["pathway_key"].map(layer_table["pvalue"] if not layer_table.empty else {})
            summary[f"{layer}_fdr"] = summary["pathway_key"].map(layer_table["fdr"] if not layer_table.empty else {})
    if not summary.empty:
        summary["pathway_id"] = summary["pathway_key"]
        summary["NES"] = summary["stouffer_z"]
        summary["fdr"] = summary["stouffer_fdr"]

    matrix = long.rename(columns={"omics_type": "layer"}).copy()
    if not combined.empty:
        combined_matrix = combined.assign(layer="combined", NES=combined["stouffer_z"], fdr=combined["stouffer_fdr"])[
            ["pathway_key", "pathway_name", "layer", "NES", "fdr"]
        ]
        matrix = pd.concat([matrix, combined_matrix], ignore_index=True, sort=False)
    matrix["combined_fdr"] = matrix["pathway_key"].map(
        combined.set_index("pathway_key")["stouffer_fdr"] if not combined.empty else {}
    )

    member_sets = {}
    for _, row in long.iterrows():
        values = row["members"] if isinstance(row["members"], (list, tuple, set)) else re.split(r"[;,|]", str(row["members"] or ""))
        member_sets.setdefault(row["pathway_key"], set()).update(str(value).strip() for value in values if str(value).strip())
    similarity_rows = []
    keys = [key for key, values in member_sets.items() if values]
    for left, right in itertools.combinations(keys, 2):
        shared = member_sets[left] & member_sets[right]
        union = member_sets[left] | member_sets[right]
        if shared:
            similarity_rows.append({"source": left, "target": right, "shared_count": len(shared), "jaccard": len(shared) / len(union), "shared_members": ";".join(sorted(shared))})

    return {
        "pathway_long_results": long,
        "pathway_overlap_intersections": intersections,
        "pathway_set_sizes": set_sizes,
        "pathway_overlap_tests": overlap_tests,
        "pathway_omics_enrichment_matrix": matrix,
        "multiomics_pathway_summary": summary,
        "pathway_combined_tests": combined,
        "pathway_similarity_edges": pd.DataFrame(similarity_rows),
    }
