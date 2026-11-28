"""Pure helpers for omics-aware preranked GSEA and pathway-level integration."""

from __future__ import annotations

import math
import os
import re
from collections import OrderedDict
from typing import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy.stats import chi2, hypergeom


def canonical_omics_type(value) -> str:
    """Return one of transcriptome, proteome, metabolome, or unknown."""
    text = re.sub(r"[^a-z0-9]+", " ", str(value or "").strip().casefold())
    if any(token in text for token in ("metabol", "compound", "lipid")):
        return "metabolome"
    if any(token in text for token in ("proteom", "protein", "peptide")):
        return "proteome"
    if any(token in text for token in ("transcript", "rna", "gene expression")):
        return "transcriptome"
    return "unknown"


def omics_layers(values: Iterable[object]) -> list[str]:
    layers = []
    for value in values or []:
        layer = canonical_omics_type(value)
        if layer != "unknown" and layer not in layers:
            layers.append(layer)
    order = {"transcriptome": 0, "proteome": 1, "metabolome": 2}
    return sorted(layers, key=lambda item: order[item])


def pick_numeric_rank_column(data: pd.DataFrame, aliases: Sequence[str]) -> str | None:
    """Pick the first named candidate that contains usable signed numeric data.

    A candidate with no numeric values is ignored.  Constant non-negative test
    statistics are deliberately deferred to later aliases such as log2fc,
    because GSEA requires a directional ranking.
    """
    normalized = {
        re.sub(r"[^a-z0-9]+", "", str(column).casefold()): column
        for column in data.columns
    }
    fallback = None
    for alias in aliases:
        column = normalized.get(re.sub(r"[^a-z0-9]+", "", str(alias).casefold()))
        if column is None:
            continue
        numeric = pd.to_numeric(data[column], errors="coerce").dropna()
        if numeric.empty or numeric.nunique() < 2:
            continue
        if (numeric < 0).any() and (numeric > 0).any():
            return str(column)
        if fallback is None:
            fallback = str(column)
    return fallback


def read_identifier_mapping(mapping_file: str, target: str = "gene") -> dict[str, str]:
    """Read a mixed AMORA mapping table into a case-insensitive source map."""
    if not mapping_file or not os.path.isfile(mapping_file):
        return {}
    extension = os.path.splitext(mapping_file)[1].casefold()
    if extension in {".xlsx", ".xls"}:
        data = pd.read_excel(mapping_file)
    elif extension == ".tsv":
        data = pd.read_csv(mapping_file, sep="\t")
    else:
        data = pd.read_csv(mapping_file)
    if data is None or data.empty:
        return {}

    def pick(*aliases):
        columns = {
            re.sub(r"[^a-z0-9]+", "", str(column).casefold()): column
            for column in data.columns
        }
        for alias in aliases:
            column = columns.get(re.sub(r"[^a-z0-9]+", "", alias.casefold()))
            if column is not None:
                return column
        return None

    source_col = pick("source_id", "source_feature_id", "feature_id", "query_id")
    canonical_col = pick("canonical_id", "target_id", "gene_symbol", "kegg_compound_id")
    mapping_type_col = pick("mapping_type", "map_type", "id_type")
    if source_col is None or canonical_col is None:
        return {}

    result = {}
    for _, row in data.iterrows():
        source = str(row.get(source_col, "")).strip()
        canonical = str(row.get(canonical_col, "")).strip()
        mapping_type = str(row.get(mapping_type_col, "")).casefold() if mapping_type_col else ""
        if not source or not canonical or source.casefold() in {"nan", "none"}:
            continue
        compound_match = re.search(r"(?<![A-Z0-9])(C\d{5})\b", canonical, re.IGNORECASE)
        if target == "metabolite":
            if not compound_match:
                continue
            canonical = compound_match.group(1).upper()
        else:
            if compound_match or "metabolite" in mapping_type or "compound" in mapping_type:
                continue
            canonical = canonical.upper()
        result.setdefault(source.casefold(), canonical)
        if "::" in source:
            result.setdefault(source.split("::", 1)[1].casefold(), canonical)
    return result


def map_ranked_features(
    ranked_data: pd.DataFrame,
    mapping: Mapping[str, str],
    *,
    feature_col: str = "gene_name",
    rank_col: str = "log2fc",
) -> tuple[pd.DataFrame, dict]:
    """Map ranked features and collapse duplicate targets by largest |rank|."""
    rows = []
    matched_sources = set()
    for _, row in ranked_data.iterrows():
        source = str(row.get(feature_col, "")).strip()
        try:
            rank = float(row.get(rank_col))
        except (TypeError, ValueError):
            continue
        if not source or not np.isfinite(rank):
            continue
        target = mapping.get(source.casefold())
        if target is None and "::" in source:
            target = mapping.get(source.split("::", 1)[1].casefold())
        if not target:
            continue
        matched_sources.add(source)
        rows.append({"gene_name": str(target), "log2fc": rank, "source_feature": source})
    mapped = pd.DataFrame(rows, columns=["gene_name", "log2fc", "source_feature"])
    if not mapped.empty:
        mapped["_abs_rank"] = mapped["log2fc"].abs()
        mapped = mapped.sort_values("_abs_rank", ascending=False).drop_duplicates("gene_name")
        mapped = mapped.drop(columns="_abs_rank").sort_values("log2fc", ascending=False)
    audit = {
        "input_feature_count": int(ranked_data[feature_col].astype(str).nunique()) if feature_col in ranked_data else 0,
        "matched_feature_count": len(matched_sources),
        "mapped_target_count": int(mapped["gene_name"].nunique()) if not mapped.empty else 0,
    }
    return mapped, audit


def pathway_key(term: object) -> str:
    """Create a cross-omics key, preferring the KEGG five-digit pathway ID."""
    text = str(term or "").strip()
    match = re.search(r"(?<!\d)(\d{5})(?!\d)", text)
    if match:
        return match.group(1)
    return re.sub(r"[^a-z0-9]+", " ", text.casefold()).strip()


def _bh_adjust(pvalues: Sequence[float]) -> np.ndarray:
    values = np.asarray(pvalues, dtype=float)
    order = np.argsort(values)
    ranked = values[order]
    adjusted = ranked * len(values) / np.arange(1, len(values) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    output = np.empty_like(adjusted)
    output[order] = np.clip(adjusted, 0.0, 1.0)
    return output


def run_metabolite_msea(
    statistics: pd.DataFrame,
    pathway_sets: Mapping[str, Sequence[str]],
    *,
    feature_col: str = "gene_name",
    rank_col: str = "log2fc",
    significance_col: str = "padj",
    significance_threshold: float = 0.05,
    abs_rank_threshold: float | None = 1.0,
    direction: str = "separate",
    min_size: int = 2,
    max_size: int = 500,
) -> tuple[list[dict], dict]:
    """Run metabolite-set over-representation analysis on mapped compounds.

    This is deliberately separate from preranked GSEA.  The experiment
    background is every mapped compound that entered the metabolomics
    differential table, while the foreground is selected from that same
    table by its own significance/effect thresholds.
    """
    if statistics is None or statistics.empty:
        raise ValueError("MSEA requires a non-empty mapped metabolite statistics table.")
    required = {feature_col, rank_col, significance_col}
    missing = sorted(required.difference(statistics.columns))
    if missing:
        raise ValueError(f"MSEA statistics table is missing required column(s): {missing}")
    if not 0 <= float(significance_threshold) <= 1:
        raise ValueError("MSEA significance threshold must be between 0 and 1.")
    if int(min_size) < 1 or int(max_size) < int(min_size):
        raise ValueError("MSEA pathway size limits are invalid.")

    work = pd.DataFrame({
        "feature": statistics[feature_col].fillna("").astype(str).str.strip().str.upper(),
        "rank": pd.to_numeric(statistics[rank_col], errors="coerce"),
        "significance": pd.to_numeric(statistics[significance_col], errors="coerce"),
    })
    work = work[
        (work["feature"] != "")
        & work["rank"].notna()
        & work["significance"].notna()
    ].copy()
    if work.empty:
        raise ValueError("MSEA has no mapped compounds with numeric effect and significance values.")

    # One compound can be represented by multiple measured features.  Keep the
    # strongest absolute effect for direction, but the best statistical
    # evidence for foreground eligibility.  Native feature-level rows remain
    # available in the mapping audit generated by the caller.
    work["_abs_rank"] = work["rank"].abs()
    direction_rows = (
        work.sort_values("_abs_rank", ascending=False)
        .drop_duplicates("feature")
        .set_index("feature")
    )
    significance_values = work.groupby("feature", sort=False)["significance"].min()
    collapsed = direction_rows[["rank"]].copy()
    collapsed["significance"] = significance_values.reindex(collapsed.index)
    collapsed = collapsed.reset_index()

    background = collapsed["feature"].drop_duplicates().tolist()
    background_set = set(background)
    selected = collapsed[
        collapsed["significance"] <= float(significance_threshold)
    ].copy()
    if abs_rank_threshold not in (None, ""):
        threshold = float(abs_rank_threshold)
        if threshold < 0:
            raise ValueError("MSEA absolute effect threshold cannot be negative.")
        selected = selected[selected["rank"].abs() >= threshold]
    else:
        threshold = None

    direction_key = str(direction or "separate").strip().casefold()
    if direction_key not in {"all", "up", "down", "separate"}:
        raise ValueError("MSEA direction must be all, up, down, or separate.")
    foregrounds: OrderedDict[str, list[str]] = OrderedDict()
    if direction_key == "all":
        foregrounds["all"] = selected["feature"].drop_duplicates().tolist()
    elif direction_key == "up":
        foregrounds["up"] = selected.loc[selected["rank"] > 0, "feature"].drop_duplicates().tolist()
    elif direction_key == "down":
        foregrounds["down"] = selected.loc[selected["rank"] < 0, "feature"].drop_duplicates().tolist()
    else:
        foregrounds["up"] = selected.loc[selected["rank"] > 0, "feature"].drop_duplicates().tolist()
        foregrounds["down"] = selected.loc[selected["rank"] < 0, "feature"].drop_duplicates().tolist()
    foregrounds = OrderedDict((key, values) for key, values in foregrounds.items() if values)
    if not foregrounds:
        raise ValueError("MSEA has no foreground compounds after applying its thresholds.")

    normalized_sets: OrderedDict[str, list[str]] = OrderedDict()
    for term, members in (pathway_sets or {}).items():
        clean_members = []
        seen = set()
        for member in members or []:
            value = str(member or "").strip().upper()
            if value and value in background_set and value not in seen:
                seen.add(value)
                clean_members.append(value)
        if int(min_size) <= len(clean_members) <= int(max_size):
            normalized_sets[str(term).strip()] = clean_members
    if not normalized_sets:
        raise ValueError("No metabolite pathway sets remain after background matching and size filtering.")

    rows: list[dict] = []
    background_n = len(background)
    for direction_name, foreground in foregrounds.items():
        foreground_set = set(foreground)
        foreground_n = len(foreground)
        current_rows = []
        for term, members in normalized_sets.items():
            member_set = set(members)
            hits = sorted(foreground_set.intersection(member_set))
            overlap_k = len(hits)
            pathway_k = len(members)
            pvalue = float(hypergeom.sf(overlap_k - 1, background_n, pathway_k, foreground_n))
            fold_enrichment = (
                (overlap_k / foreground_n) / (pathway_k / background_n)
                if foreground_n and pathway_k and background_n else np.nan
            )
            signed_log2_fe = (
                float(np.log2(fold_enrichment))
                if np.isfinite(fold_enrichment) and fold_enrichment > 0 else np.nan
            )
            if direction_name == "down" and np.isfinite(signed_log2_fe):
                signed_log2_fe = -signed_log2_fe
            pathway_id_match = re.search(r"(?<!\d)(\d{5})(?!\d)", str(term))
            current_rows.append({
                "analysis_method": "msea",
                "collection": "MSEA",
                "direction": direction_name,
                "pathway_id": pathway_id_match.group(1) if pathway_id_match else "",
                "pathway_name": str(term),
                "Term": str(term),
                "ES": signed_log2_fe,
                "NES": signed_log2_fe,
                "overlap_k": overlap_k,
                "foreground_n": foreground_n,
                "pathway_background_K": pathway_k,
                "background_N": background_n,
                "GeneRatio": f"{overlap_k}/{foreground_n}",
                "BgRatio": f"{pathway_k}/{background_n}",
                "FoldEnrichment": fold_enrichment,
                "pval": pvalue,
                "fdr": np.nan,
                "genes_in_pathway": pathway_k,
                "database_gene_set_size": pathway_k,
                "matched_size": pathway_k,
                "hits": overlap_k,
                "hit_genes": hits,
                "matched_genes": members,
                "all_pathway_members": members,
                "details": hits,
            })
        adjusted = _bh_adjust([row["pval"] for row in current_rows])
        for row, fdr in zip(current_rows, adjusted):
            row["fdr"] = float(fdr)
        rows.extend(current_rows)

    rows.sort(key=lambda row: (row.get("fdr", 1.0), row.get("pval", 1.0), -row.get("hits", 0)))
    audit = {
        "analysis_method": "msea",
        "input_rows": int(len(statistics)),
        "mapped_tested_compounds": int(len(background)),
        "significance_col": significance_col,
        "significance_threshold": float(significance_threshold),
        "rank_col": rank_col,
        "abs_rank_threshold": threshold,
        "direction": direction_key,
        "foreground_counts": {key: len(values) for key, values in foregrounds.items()},
        "tested_pathways": int(len(normalized_sets)),
    }
    return rows, audit


def combine_layer_gsea_results(
    layer_results: Mapping[str, Sequence[Mapping]],
    *,
    permutation_num: int | None = None,
) -> list[dict]:
    """Fisher-combine pathway P values while retaining every layer's NES/FDR.

    Permutation GSEA may report zero when no permutation is as extreme as the
    observation.  In an integrated test, use the add-one lower bound
    ``1 / (permutation_num + 1)`` rather than treating that estimate as an
    exact zero.
    """
    pvalue_floor = (
        1.0 / (int(permutation_num) + 1.0)
        if permutation_num is not None and int(permutation_num) > 0
        else np.finfo(float).tiny
    )
    grouped: OrderedDict[str, dict] = OrderedDict()
    for layer in ("transcriptome", "proteome", "metabolome"):
        for result in layer_results.get(layer, []) or []:
            term = str(result.get("Term", "")).strip()
            key = pathway_key(term)
            if not key:
                continue
            bucket = grouped.setdefault(key, {"terms": [], "layers": {}})
            bucket["terms"].append(term)
            current = bucket["layers"].get(layer)
            try:
                current_p = float(current.get("pval", 1.0)) if current else math.inf
                new_p = float(result.get("pval", 1.0))
            except (TypeError, ValueError):
                new_p = 1.0
                current_p = math.inf
            if current is None or new_p < current_p:
                bucket["layers"][layer] = dict(result)

    rows = []
    for key, bucket in grouped.items():
        layers = bucket["layers"]
        pvalues = []
        nes_values = []
        details = []
        for layer, result in layers.items():
            try:
                pvalue = float(result.get("pval", 1.0))
            except (TypeError, ValueError):
                pvalue = 1.0
            pvalues.append(min(1.0, max(pvalue_floor, pvalue)))
            try:
                nes = float(result.get("NES", np.nan))
            except (TypeError, ValueError):
                nes = np.nan
            if np.isfinite(nes):
                nes_values.append(nes)
            layer_details = result.get("leading_edge_genes", result.get("details", []))
            if isinstance(layer_details, str):
                layer_details = re.split(r"[;,|]", layer_details)
            for value in layer_details or []:
                labelled = f"{layer}:{str(value).strip()}"
                if str(value).strip() and labelled not in details:
                    details.append(labelled)

        statistic = -2.0 * sum(math.log(value) for value in pvalues)
        combined_p = float(chi2.sf(statistic, 2 * len(pvalues)))
        nonzero_signs = {int(np.sign(value)) for value in nes_values if value != 0}
        consistency = (
            "concordant_up" if nonzero_signs == {1} else
            "concordant_down" if nonzero_signs == {-1} else
            "mixed" if len(nonzero_signs) > 1 else
            "undetermined"
        )
        preferred_term = next(
            (term for term in bucket["terms"] if not str(term).casefold().startswith(("rno", "hsa", "mmu"))),
            bucket["terms"][0],
        )
        row = {
            "Term": preferred_term,
            "pathway_id": key if re.fullmatch(r"\d{5}", key) else "",
            "pathway_name": re.sub(r"^(?:[a-z]{3})?\d{5}\s*", "", preferred_term, flags=re.IGNORECASE),
            "analysis_method": "multiomics_gsea",
            "ES": float(np.nanmean(nes_values)) if nes_values else np.nan,
            "NES": float(np.nanmean(nes_values)) if nes_values else np.nan,
            "pval": combined_p,
            "fisher_statistic": statistic,
            "supporting_omics": len(layers),
            "omics_layers": ";".join(layers.keys()),
            "direction_consistency": consistency,
            "direction": "up" if nes_values and np.nanmean(nes_values) >= 0 else "down",
            "details": details,
            "leading_edge_genes": details,
            "hits": len(details),
            "genes_in_pathway": max((int(item.get("genes_in_pathway", 0) or 0) for item in layers.values()), default=0),
        }
        for layer in ("transcriptome", "proteome", "metabolome"):
            result = layers.get(layer, {})
            row[f"{layer}_NES"] = result.get("NES", np.nan)
            row[f"{layer}_pval"] = result.get("pval", np.nan)
            row[f"{layer}_fdr"] = result.get("fdr", np.nan)
            row[f"{layer}_hits"] = result.get("hits", np.nan)
        rows.append(row)

    if rows:
        adjusted = _bh_adjust([row["pval"] for row in rows])
        for row, fdr in zip(rows, adjusted):
            row["fdr"] = float(fdr)
    rows.sort(key=lambda row: (row.get("fdr", 1.0), row.get("pval", 1.0)))
    return rows
