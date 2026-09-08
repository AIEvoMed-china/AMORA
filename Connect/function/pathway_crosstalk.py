"""Cross-dataset pathway crosstalk scoring for Gene2DiseaseTools.

The workflow operates on GSEA leading-edge membership.  A gene-pathway pair is
eligible when it is supported by a configurable number of independent
datasets; a crosstalk gene must participate in a configurable number of those
eligible pathways.  The default weighted score is the audited project rule::

    sum(-log10(pathway FDR + epsilon))

over unique gene-pathway-dataset evidence rows.  The score is an enrichment
evidence priority measure, not a causal or physical-interaction score.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class PathwayCrosstalkResult:
    dataset_evidence: pd.DataFrame
    gene_pathway_pairs: pd.DataFrame
    gene_scores: pd.DataFrame
    pathway_summary: pd.DataFrame
    audit: dict


def _normalise_column(value: object) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(value).casefold())


def _find_column(frame: pd.DataFrame, candidates: Sequence[str]) -> str | None:
    lookup = {_normalise_column(column): str(column) for column in frame.columns}
    for candidate in candidates:
        match = lookup.get(_normalise_column(candidate))
        if match is not None:
            return match
    return None


def _read_table(value: Any) -> pd.DataFrame:
    if isinstance(value, pd.DataFrame):
        return value.copy()
    path = Path(str(value))
    suffix = path.suffix.casefold()
    if suffix in {".xlsx", ".xls"}:
        return pd.read_excel(path)
    separator = "\t" if suffix in {".tsv", ".txt"} else ","
    return pd.read_csv(path, sep=separator, low_memory=False)


def _missing_input(value: Any) -> bool:
    return value is None or (isinstance(value, str) and not value.strip())


def _display_pathway(value: object) -> str:
    text = re.sub(r"\s+", " ", str(value or "").strip())
    return text


def _pathway_key(name: object, pathway_id: object = "") -> str:
    identifier = str(pathway_id or "").strip()
    if identifier and identifier.casefold() not in {"nan", "none", "null"}:
        return re.sub(r"[^a-z0-9]+", "", identifier.casefold())
    text = _display_pathway(name)
    # G2D KEGG terms often start with a five-digit identifier.  Remove it so
    # an ID-prefixed term and a plain pathway name still align.
    text = re.sub(r"^(?:kegg:|hsa|mmu|rno)?\d{5}\s*[:_\-]?\s*", "", text, flags=re.I)
    return re.sub(r"[^a-z0-9]+", " ", text.casefold()).strip()


def _gene_key(value: object) -> str:
    return str(value or "").strip().upper()


def _split_genes(value: object) -> list[str]:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    genes: list[str] = []
    seen: set[str] = set()
    for part in re.split(r"[;,|\s]+", str(value)):
        gene = part.strip()
        key = _gene_key(gene)
        if not key or key.casefold() in {"nan", "none", "null", "na"} or key in seen:
            continue
        seen.add(key)
        genes.append(gene)
    return genes


def _direction(values: pd.Series) -> str:
    numeric = pd.to_numeric(values, errors="coerce").dropna()
    if numeric.empty:
        return "unknown"
    positive = bool((numeric > 0).any())
    negative = bool((numeric < 0).any())
    if positive and negative:
        return "mixed"
    if positive:
        return "up"
    if negative:
        return "down"
    return "zero"


def _selected_pathway_keys(selection: Any | None) -> set[str] | None:
    if _missing_input(selection):
        return None
    frame = _read_table(selection)
    name_col = _find_column(
        frame, ["row_label", "pathway", "pathway_name", "Term", "Description"]
    )
    id_col = _find_column(frame, ["Pathway ID", "pathway_id", "ID"])
    if name_col is None and id_col is None:
        raise ValueError("Pathway selection table requires a pathway name or ID column.")
    keys = set()
    for _, row in frame.iterrows():
        name = row.get(name_col, "") if name_col else ""
        identifier = row.get(id_col, "") if id_col else ""
        key = _pathway_key(name, identifier)
        if key:
            keys.add(key)
    if not keys:
        raise ValueError("Pathway selection table did not contain usable pathways.")
    return keys


def _load_de_table(
    value: Any,
    *,
    threshold: float,
    significance_mode: str,
) -> tuple[pd.DataFrame, dict]:
    frame = _read_table(value)
    gene_col = _find_column(frame, ["gene_name", "gene_symbol", "symbol", "gene", "geneid"])
    effect_col = _find_column(frame, ["log2fc", "log2FoldChange", "logFC", "effect"])
    raw_p_col = _find_column(frame, ["pvalue", "p-value", "p.value", "raw_pvalue"])
    adjusted_col = _find_column(frame, ["padj", "FDR", "qvalue", "adj.p.val", "p.adjust"])
    if gene_col is None:
        raise ValueError("Differential result requires a gene identifier column.")
    mode = str(significance_mode or "adjusted").strip().casefold()
    if mode not in {"adjusted", "raw", "none"}:
        raise ValueError("gene_significance_mode must be adjusted, raw, or none.")
    significance_col = adjusted_col if mode == "adjusted" else raw_p_col if mode == "raw" else None
    if mode != "none" and significance_col is None:
        raise ValueError(
            f"Differential result does not contain the requested {mode} significance column."
        )
    work = pd.DataFrame(
        {
            "gene": frame[gene_col].astype("string").str.strip(),
            "gene_log2fc": (
                pd.to_numeric(frame[effect_col], errors="coerce")
                if effect_col else np.nan
            ),
            "gene_pvalue": (
                pd.to_numeric(frame[raw_p_col], errors="coerce")
                if raw_p_col else np.nan
            ),
            "gene_padj": (
                pd.to_numeric(frame[adjusted_col], errors="coerce")
                if adjusted_col else np.nan
            ),
            "_significance": (
                pd.to_numeric(frame[significance_col], errors="coerce")
                if significance_col else 0.0
            ),
        }
    )
    work["gene_key"] = work["gene"].map(_gene_key)
    work = work.loc[work["gene_key"].ne("")].copy()
    if mode != "none":
        work = work.loc[
            np.isfinite(work["_significance"])
            & work["_significance"].lt(float(threshold))
        ].copy()
    work = work.sort_values(
        ["gene_key", "_significance"], kind="mergesort"
    ).drop_duplicates("gene_key", keep="first")
    return work.set_index("gene_key", drop=False), {
        "gene_col": gene_col,
        "effect_col": effect_col,
        "raw_pvalue_col": raw_p_col,
        "adjusted_pvalue_col": adjusted_col,
        "significance_mode": mode,
        "significance_col": significance_col,
        "retained_gene_count": int(len(work)),
    }


def _load_gsea_table(
    value: Any,
    *,
    fdr_threshold: float,
    selected_keys: set[str] | None,
) -> tuple[pd.DataFrame, dict]:
    frame = _read_table(value)
    term_col = _find_column(frame, ["Term", "pathway_name", "pathway", "Description"])
    id_col = _find_column(frame, ["Pathway ID", "pathway_id", "ID"])
    fdr_col = _find_column(frame, ["FDR", "FDR q-val", "padj", "p.adjust", "qvalue"])
    pvalue_col = _find_column(frame, ["p-value", "pvalue", "p.value"])
    nes_col = _find_column(frame, ["NES", "normalized_enrichment_score"])
    gene_col = _find_column(
        frame,
        ["Leading_Edge_Genes", "Leading Edge Genes", "Hit_Genes", "Genes", "Hits"],
    )
    if term_col is None or fdr_col is None or gene_col is None:
        raise ValueError("GSEA result requires Term/pathway, FDR, and leading-edge genes.")
    work = pd.DataFrame(
        {
            "pathway": frame[term_col].map(_display_pathway),
            "pathway_id": frame[id_col].astype("string").str.strip() if id_col else "",
            "pathway_fdr": pd.to_numeric(frame[fdr_col], errors="coerce"),
            "pathway_pvalue": (
                pd.to_numeric(frame[pvalue_col], errors="coerce")
                if pvalue_col else np.nan
            ),
            "pathway_nes": (
                pd.to_numeric(frame[nes_col], errors="coerce")
                if nes_col else np.nan
            ),
            "leading_edge_genes": frame[gene_col],
        }
    )
    work["pathway_key"] = [
        _pathway_key(name, identifier)
        for name, identifier in zip(work["pathway"], work["pathway_id"])
    ]
    valid = (
        work["pathway_key"].ne("")
        & np.isfinite(work["pathway_fdr"])
        & work["pathway_fdr"].lt(float(fdr_threshold))
    )
    if selected_keys is not None:
        valid &= work["pathway_key"].isin(selected_keys)
    work = work.loc[valid].sort_values(
        ["pathway_key", "pathway_fdr", "pathway_pvalue"], kind="mergesort"
    ).drop_duplicates("pathway_key", keep="first")
    return work, {
        "term_col": term_col,
        "pathway_id_col": id_col,
        "fdr_col": fdr_col,
        "pvalue_col": pvalue_col,
        "nes_col": nes_col,
        "leading_edge_col": gene_col,
        "retained_pathway_count": int(len(work)),
    }


def build_crosstalk_evidence(
    dataset_definitions: Sequence[Mapping[str, Any]],
    *,
    pathway_selection: Any | None = None,
    pathway_fdr_threshold: float = 0.05,
    gene_significance_threshold: float = 0.05,
    gene_significance_mode: str = "adjusted",
) -> tuple[pd.DataFrame, dict]:
    """Build unique gene-pathway-dataset rows from paired GSEA/DE results."""

    definitions = [dict(item) for item in dataset_definitions]
    if len(definitions) < 2:
        raise ValueError("Pathway crosstalk requires at least two dataset definitions.")
    labels = [str(item.get("label") or f"Dataset_{index + 1}").strip() for index, item in enumerate(definitions)]
    if len(set(labels)) != len(labels):
        raise ValueError("Pathway crosstalk dataset labels must be unique.")
    if not 0 < float(pathway_fdr_threshold) <= 1:
        raise ValueError("pathway_fdr_threshold must be in (0, 1].")
    if not 0 < float(gene_significance_threshold) <= 1:
        raise ValueError("gene_significance_threshold must be in (0, 1].")
    selected_keys = _selected_pathway_keys(pathway_selection)

    evidence_records: list[dict] = []
    dataset_audit: list[dict] = []
    for label, definition in zip(labels, definitions):
        if "gsea" not in definition and "gsea_file" not in definition:
            raise ValueError(f"Dataset {label} requires gsea or gsea_file.")
        gsea_value = definition.get("gsea", definition.get("gsea_file"))
        gsea, gsea_audit = _load_gsea_table(
            gsea_value,
            fdr_threshold=pathway_fdr_threshold,
            selected_keys=selected_keys,
        )
        de_value = definition.get("differential", definition.get("de_file"))
        de = None
        de_audit = {"significance_mode": "none", "retained_gene_count": None}
        if not _missing_input(de_value):
            de, de_audit = _load_de_table(
                de_value,
                threshold=gene_significance_threshold,
                significance_mode=gene_significance_mode,
            )
        elif str(gene_significance_mode).casefold() != "none":
            raise ValueError(
                f"Dataset {label} requires a differential result when gene filtering is enabled."
            )

        evidence_before = len(evidence_records)
        for _, pathway_row in gsea.iterrows():
            for gene in _split_genes(pathway_row["leading_edge_genes"]):
                gene_key = _gene_key(gene)
                if de is not None and gene_key not in de.index:
                    continue
                gene_row = de.loc[gene_key] if de is not None else None
                evidence_records.append(
                    {
                        "gene": str(gene_row["gene"] if gene_row is not None else gene),
                        "gene_key": gene_key,
                        "pathway": pathway_row["pathway"],
                        "pathway_key": pathway_row["pathway_key"],
                        "pathway_id": pathway_row["pathway_id"],
                        "dataset": label,
                        "gene_log2fc": (
                            gene_row["gene_log2fc"] if gene_row is not None else np.nan
                        ),
                        "gene_pvalue": (
                            gene_row["gene_pvalue"] if gene_row is not None else np.nan
                        ),
                        "gene_padj": (
                            gene_row["gene_padj"] if gene_row is not None else np.nan
                        ),
                        "pathway_nes": pathway_row["pathway_nes"],
                        "pathway_pvalue": pathway_row["pathway_pvalue"],
                        "pathway_fdr": pathway_row["pathway_fdr"],
                    }
                )
        dataset_audit.append(
            {
                "label": label,
                "gsea": gsea_audit,
                "differential": de_audit,
                "evidence_row_count": int(len(evidence_records) - evidence_before),
            }
        )

    evidence_columns = [
        "gene", "gene_key", "pathway", "pathway_key", "pathway_id", "dataset",
        "gene_log2fc", "gene_pvalue", "gene_padj", "pathway_nes", "pathway_pvalue",
        "pathway_fdr",
    ]
    evidence = pd.DataFrame(evidence_records, columns=evidence_columns)
    if not evidence.empty:
        evidence = evidence.sort_values(
            ["gene_key", "pathway_key", "dataset", "pathway_fdr"], kind="mergesort"
        ).drop_duplicates(["gene_key", "pathway_key", "dataset"], keep="first")
        evidence = evidence.reset_index(drop=True)
    audit = {
        "dataset_labels": labels,
        "dataset_count": len(labels),
        "pathway_selection_enabled": selected_keys is not None,
        "selected_pathway_count": len(selected_keys) if selected_keys is not None else None,
        "pathway_fdr_threshold": float(pathway_fdr_threshold),
        "gene_significance_mode": str(gene_significance_mode).casefold(),
        "gene_significance_threshold": float(gene_significance_threshold),
        "dataset_audit": dataset_audit,
        "evidence_row_count": int(len(evidence)),
    }
    return evidence, audit


def calculate_pathway_crosstalk(
    evidence: pd.DataFrame,
    *,
    min_dataset_support: int,
    min_common_pathways: int = 2,
    epsilon: float = 1e-10,
    expected_dataset_count: int | None = None,
    source_audit: Mapping[str, Any] | None = None,
) -> PathwayCrosstalkResult:
    """Calculate pair support and gene-level pathway crosstalk scores."""

    frame = pd.DataFrame(evidence).copy()
    required = {"gene", "pathway", "dataset", "pathway_fdr"}
    missing = required.difference(frame.columns)
    if missing:
        raise ValueError(f"Crosstalk evidence is missing columns: {sorted(missing)}")
    if int(min_dataset_support) < 1:
        raise ValueError("min_dataset_support must be at least 1.")
    if int(min_common_pathways) < 1:
        raise ValueError("min_common_pathways must be at least 1.")
    if not np.isfinite(float(epsilon)) or float(epsilon) <= 0:
        raise ValueError("epsilon must be a positive finite number.")

    for column, default in (
        ("gene_key", ""), ("pathway_key", ""), ("pathway_id", ""),
        ("gene_log2fc", np.nan), ("gene_pvalue", np.nan), ("gene_padj", np.nan),
        ("pathway_nes", np.nan), ("pathway_pvalue", np.nan),
    ):
        if column not in frame.columns:
            frame[column] = default
    frame["gene_key"] = [
        _gene_key(key) or _gene_key(gene)
        for key, gene in zip(frame["gene_key"], frame["gene"])
    ]
    frame["pathway_key"] = [
        str(key).strip().casefold() if str(key).strip() and str(key).casefold() != "nan"
        else _pathway_key(pathway, pathway_id)
        for key, pathway, pathway_id in zip(
            frame["pathway_key"], frame["pathway"], frame["pathway_id"]
        )
    ]
    frame["dataset"] = frame["dataset"].astype("string").str.strip().astype(str)
    for column in (
        "pathway_fdr", "pathway_pvalue", "pathway_nes", "gene_log2fc",
        "gene_pvalue", "gene_padj",
    ):
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    frame = frame.loc[
        frame["gene_key"].ne("")
        & frame["pathway_key"].ne("")
        & frame["dataset"].ne("")
        & np.isfinite(frame["pathway_fdr"])
        & frame["pathway_fdr"].between(0.0, 1.0)
    ].copy()
    frame = frame.sort_values(
        ["gene_key", "pathway_key", "dataset", "pathway_fdr"], kind="mergesort"
    ).drop_duplicates(["gene_key", "pathway_key", "dataset"], keep="first")
    observed_dataset_count = int(frame["dataset"].nunique()) if not frame.empty else 0
    total_dataset_count = int(expected_dataset_count or observed_dataset_count)
    if int(min_dataset_support) > total_dataset_count:
        raise ValueError("min_dataset_support exceeds the expected dataset count.")

    pair_columns = [
        "gene", "gene_key", "pathway", "pathway_key", "dataset_support_count",
        "datasets", "direction_consensus", "mean_gene_log2fc", "best_gene_padj",
        "best_pathway_fdr", "worst_pathway_fdr", "mean_pathway_nes",
        "crosstalk_weighted_score",
    ]
    if frame.empty:
        pairs = pd.DataFrame(columns=pair_columns)
    else:
        rows = []
        for (gene_key, pathway_key), group in frame.groupby(
            ["gene_key", "pathway_key"], sort=False
        ):
            rows.append(
                {
                    "gene": group.sort_values("gene_padj", na_position="last").iloc[0]["gene"],
                    "gene_key": gene_key,
                    "pathway": group.iloc[0]["pathway"],
                    "pathway_key": pathway_key,
                    "dataset_support_count": int(group["dataset"].nunique()),
                    "datasets": ";".join(sorted(group["dataset"].unique())),
                    "direction_consensus": _direction(group["gene_log2fc"]),
                    "mean_gene_log2fc": float(group["gene_log2fc"].mean()),
                    "best_gene_padj": float(group["gene_padj"].min()),
                    "best_pathway_fdr": float(group["pathway_fdr"].min()),
                    "worst_pathway_fdr": float(group["pathway_fdr"].max()),
                    "mean_pathway_nes": float(group["pathway_nes"].mean()),
                    "crosstalk_weighted_score": float(
                        (-np.log10(group["pathway_fdr"] + float(epsilon))).sum()
                    ),
                }
            )
        pairs = pd.DataFrame(rows, columns=pair_columns)
        pairs = pairs.loc[
            pairs["dataset_support_count"].ge(int(min_dataset_support))
        ].copy()

    eligible_counts = (
        pairs.groupby("gene_key")["pathway_key"].nunique()
        if not pairs.empty else pd.Series(dtype=int)
    )
    selected_keys = set(
        eligible_counts.loc[eligible_counts.ge(int(min_common_pathways))].index
    )
    pairs = pairs.loc[pairs["gene_key"].isin(selected_keys)].copy()
    selected_pair_keys = set(zip(pairs["gene_key"], pairs["pathway_key"]))
    selected_evidence = frame.loc[
        [
            (gene_key, pathway_key) in selected_pair_keys
            for gene_key, pathway_key in zip(frame["gene_key"], frame["pathway_key"])
        ]
    ].copy()
    if not selected_evidence.empty:
        selected_evidence["crosstalk_score_component"] = -np.log10(
            selected_evidence["pathway_fdr"] + float(epsilon)
        )
    else:
        selected_evidence["crosstalk_score_component"] = pd.Series(dtype=float)

    gene_columns = [
        "gene", "gene_key", "crosstalk_pathway_count", "crosstalk_dataset_count",
        "crosstalk_pathway_dataset_evidence_count", "crosstalk_weighted_score",
        "crosstalk_mean_pathway_NES", "crosstalk_best_pathway_FDR",
        "crosstalk_worst_pathway_FDR", "direction_consensus", "mean_gene_log2fc",
        "crosstalk_pathways", "crosstalk_rank",
    ]
    gene_rows = []
    for gene_key, group in selected_evidence.groupby("gene_key", sort=False):
        gene_rows.append(
            {
                "gene": group.sort_values("gene_padj", na_position="last").iloc[0]["gene"],
                "gene_key": gene_key,
                "crosstalk_pathway_count": int(group["pathway_key"].nunique()),
                "crosstalk_dataset_count": int(group["dataset"].nunique()),
                "crosstalk_pathway_dataset_evidence_count": int(len(group)),
                "crosstalk_weighted_score": float(group["crosstalk_score_component"].sum()),
                "crosstalk_mean_pathway_NES": float(group["pathway_nes"].mean()),
                "crosstalk_best_pathway_FDR": float(group["pathway_fdr"].min()),
                "crosstalk_worst_pathway_FDR": float(group["pathway_fdr"].max()),
                "direction_consensus": _direction(group["gene_log2fc"]),
                "mean_gene_log2fc": float(group["gene_log2fc"].mean()),
                "crosstalk_pathways": ";".join(sorted(group["pathway"].astype(str).unique())),
            }
        )
    gene_scores = pd.DataFrame(gene_rows)
    if gene_scores.empty:
        gene_scores = pd.DataFrame(columns=gene_columns)
    else:
        gene_scores = gene_scores.sort_values(
            ["crosstalk_weighted_score", "crosstalk_pathway_count", "gene"],
            ascending=[False, False, True],
            kind="mergesort",
        ).reset_index(drop=True)
        gene_scores["crosstalk_rank"] = np.arange(1, len(gene_scores) + 1)
        gene_scores = gene_scores[gene_columns]

    pathway_columns = [
        "pathway", "pathway_key", "crosstalk_gene_count",
        "dataset_support_count", "evidence_row_count", "weighted_score",
        "best_FDR", "worst_FDR", "mean_NES", "genes",
    ]
    pathway_rows = []
    for pathway_key, group in selected_evidence.groupby("pathway_key", sort=False):
        pathway_rows.append(
            {
                "pathway": group.iloc[0]["pathway"],
                "pathway_key": pathway_key,
                "crosstalk_gene_count": int(group["gene_key"].nunique()),
                "dataset_support_count": int(group["dataset"].nunique()),
                "evidence_row_count": int(len(group)),
                "weighted_score": float(group["crosstalk_score_component"].sum()),
                "best_FDR": float(group["pathway_fdr"].min()),
                "worst_FDR": float(group["pathway_fdr"].max()),
                "mean_NES": float(group["pathway_nes"].mean()),
                "genes": ";".join(sorted(group["gene"].astype(str).unique())),
            }
        )
    pathway_summary = pd.DataFrame(pathway_rows, columns=pathway_columns)
    if not pathway_summary.empty:
        pathway_summary = pathway_summary.sort_values(
            ["crosstalk_gene_count", "weighted_score", "pathway"],
            ascending=[False, False, True],
            kind="mergesort",
        ).reset_index(drop=True)

    audit = dict(source_audit or {})
    audit.update(
        {
            "method": "leading-edge cross-dataset pathway crosstalk",
            "score_rule": "sum[-log10(pathway_fdr + epsilon)] across unique gene-pathway-dataset evidence rows",
            "interpretation": "enrichment evidence priority; not causal or physical interaction evidence",
            "min_dataset_support": int(min_dataset_support),
            "min_common_pathways": int(min_common_pathways),
            "epsilon": float(epsilon),
            "expected_dataset_count": total_dataset_count,
            "observed_dataset_count": observed_dataset_count,
            "input_evidence_rows": int(len(frame)),
            "eligible_gene_pathway_pairs": int(len(pairs)),
            "crosstalk_gene_count": int(len(gene_scores)),
            "crosstalk_pathway_count": int(len(pathway_summary)),
        }
    )
    return PathwayCrosstalkResult(
        dataset_evidence=selected_evidence.reset_index(drop=True),
        gene_pathway_pairs=pairs.sort_values(
            ["dataset_support_count", "crosstalk_weighted_score", "pathway", "gene"],
            ascending=[False, False, True, True],
            kind="mergesort",
        ).reset_index(drop=True),
        gene_scores=gene_scores,
        pathway_summary=pathway_summary,
        audit=audit,
    )


def run_pathway_crosstalk(
    dataset_definitions: Sequence[Mapping[str, Any]],
    *,
    pathway_selection: Any | None = None,
    pathway_fdr_threshold: float = 0.05,
    gene_significance_threshold: float = 0.05,
    gene_significance_mode: str = "adjusted",
    min_dataset_support: int | None = None,
    min_common_pathways: int = 2,
    epsilon: float = 1e-10,
) -> PathwayCrosstalkResult:
    evidence, source_audit = build_crosstalk_evidence(
        dataset_definitions,
        pathway_selection=pathway_selection,
        pathway_fdr_threshold=pathway_fdr_threshold,
        gene_significance_threshold=gene_significance_threshold,
        gene_significance_mode=gene_significance_mode,
    )
    dataset_count = len(dataset_definitions)
    required_support = int(min_dataset_support or dataset_count)
    return calculate_pathway_crosstalk(
        evidence,
        min_dataset_support=required_support,
        min_common_pathways=min_common_pathways,
        epsilon=epsilon,
        expected_dataset_count=dataset_count,
        source_audit=source_audit,
    )


__all__ = [
    "PathwayCrosstalkResult",
    "build_crosstalk_evidence",
    "calculate_pathway_crosstalk",
    "run_pathway_crosstalk",
]
