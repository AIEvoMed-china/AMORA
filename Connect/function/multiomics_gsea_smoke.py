"""Headless smoke runner for G2D's stratified multi-omics GSEA."""

from __future__ import annotations

import argparse
import json
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pandas as pd
from PyQt5.QtWidgets import QApplication

from Connect.function.multiomics_gsea import pick_numeric_rank_column
from Connect.page.MainWindow import GeneDiseaseApp


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--gene-sets", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--species", default="Rattus norvegicus")
    parser.add_argument("--permutations", type=int, default=20)
    args = parser.parse_args()

    source = pd.read_csv(args.input)
    feature_col = "feature_key" if "feature_key" in source.columns else "gene_name"
    omics_col = "omics_type"
    rank_col = pick_numeric_rank_column(
        source,
        (
            "signed_rank_score", "combined_rank_score", "rank_score", "log2fc",
            "mean_gene_layer_log2fc", "score", "wald_stat", "t_stat", "stat",
        ),
    )
    if omics_col not in source.columns or not rank_col:
        raise ValueError("Input must contain omics_type and a usable signed rank/log2fc column.")

    os.makedirs(args.output, exist_ok=True)
    app = QApplication.instance() or QApplication([])
    window = GeneDiseaseApp()
    try:
        window.pathway_species_combo.setCurrentText(args.species)
        pathway_sets, _ = window._pathway_read_gmt_sets(args.gene_sets)
        analysis_data = pd.DataFrame({
            "gene_name": source[feature_col],
            "log2fc": pd.to_numeric(source[rank_col], errors="coerce"),
        }).dropna()
        window.pathway_analysis_source_data = source
        window.pathway_analysis_data = analysis_data
        window.pathway_sets = pathway_sets
        window.pathway_analysis_input_metadata = {
            "source_file": os.path.abspath(args.input),
            "feature_col": feature_col,
            "rank_col": rank_col,
            "omics_col": omics_col,
            "feature_space": "multiomics",
        }
        results, significant = window.run_omics_aware_gsea_analysis(
            fdr_threshold=0.25,
            pathway_analysis_data=analysis_data,
            source_data=source,
            pathway_sets=pathway_sets,
            gmt_file_path=args.gene_sets,
            output_dir=args.output,
            permutation_num=args.permutations,
            store_results=True,
        )
        pd.DataFrame(results).to_csv(
            os.path.join(args.output, "multiomics_gsea_combined_results.csv"),
            index=False,
            encoding="utf-8-sig",
        )
        for layer, layer_results in window.pathway_multiomics_gsea_layer_results.items():
            pd.DataFrame(layer_results).to_csv(
                os.path.join(args.output, f"{layer}_gsea_results.csv"),
                index=False,
                encoding="utf-8-sig",
            )
        with open(os.path.join(args.output, "multiomics_gsea_smoke_summary.json"), "w", encoding="utf-8") as handle:
            json.dump({
                "input": os.path.abspath(args.input),
                "gene_sets": os.path.abspath(args.gene_sets),
                "species": args.species,
                "rank_column": rank_col,
                "tested_pathways": len(results),
                "fdr_0_25_pathways": len(significant),
                "layer_pathways": {
                    layer: len(rows)
                    for layer, rows in window.pathway_multiomics_gsea_layer_results.items()
                },
                "layer_audit": window.pathway_multiomics_gsea_audit,
            }, handle, ensure_ascii=False, indent=2)
        print(json.dumps({
            "rank_column": rank_col,
            "tested_pathways": len(results),
            "fdr_0_25_pathways": len(significant),
            "output": os.path.abspath(args.output),
        }, ensure_ascii=False))
    finally:
        window.close()


if __name__ == "__main__":
    main()
