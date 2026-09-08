import tempfile
import unittest
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from Connect.agent.schemas import AGENT_TOOL_SCHEMAS
from Connect.agent.task_understanding import understand_user_request
from Connect.function.rna_protein_spearman import (
    PANEL_B_CATEGORY_STRIP_WIDTH,
    PANEL_B_CATEGORY_STRIP_X,
    PANEL_B_Y_LABEL_X,
    _add_panel_b_category_strip,
    _calculate_statistics,
    _draw_scatter,
    _plot_density_panel,
    run_rna_protein_spearman_analysis,
)


def _synthetic_long_table(seed=2026):
    rng = np.random.default_rng(seed)
    rows = []
    genes = [f"GENE{i}" for i in range(12)]
    for pair_index in range(18):
        for group in ("Tumor", "NAT"):
            sample = f"{group[0]}{pair_index:02d}"
            sample_shift = rng.normal(scale=0.2)
            for gene_index, gene in enumerate(genes):
                rna = sample_shift + gene_index * 0.35 + rng.normal(scale=0.08)
                if gene_index < 4 and group == "NAT":
                    protein = -rna + gene_index * 0.15 + rng.normal(scale=0.08)
                else:
                    protein = rna + rng.normal(scale=0.08)
                rows.append(
                    {
                        "gene": gene,
                        "sample": sample,
                        "group": group,
                        "pair_id": f"P{pair_index:02d}",
                        "rna_expression": rna,
                        "protein_expression": protein,
                    }
                )
    return pd.DataFrame(rows)


class RnaProteinSpearmanTests(unittest.TestCase):
    def test_panel_b_category_strip_and_y_label_have_fixed_aligned_positions(self):
        figure, axes = plt.subplots(2, 2)
        try:
            strips = []
            for axis in axes.flat:
                axis.set_ylabel("Protein expression")
                strips.append(_add_panel_b_category_strip(axis, "#EC4A96"))
            self.assertTrue(
                all(strip.get_x() == PANEL_B_CATEGORY_STRIP_X for strip in strips)
            )
            self.assertTrue(
                all(strip.get_width() == PANEL_B_CATEGORY_STRIP_WIDTH for strip in strips)
            )
            self.assertTrue(
                all(axis.yaxis.get_label().get_position()[0] == PANEL_B_Y_LABEL_X for axis in axes.flat)
            )
            self.assertTrue(
                all(
                    axis.yaxis.get_label().get_position()[0] < strip.get_x()
                    for axis, strip in zip(axes.flat, strips)
                )
            )
        finally:
            plt.close(figure)

    def test_scatter_annotation_uses_cor_instead_of_rho_symbol(self):
        figure, axis = plt.subplots()
        points = pd.DataFrame(
            {
                "rna_expression": [-1.0, 0.0, 1.0],
                "protein_expression": [-0.5, 0.2, 0.9],
            }
        )
        try:
            _draw_scatter(
                axis,
                points,
                {"spearman_rho": 0.5, "pvalue": 0.012, "n_sample_pairs": 3},
                gene="TEST",
                show_gene_title=True,
                axis_fontsize=8,
            )
            title = axis.get_title(loc="left")
            self.assertIn("cor=0.500, p=0.012", title)
            self.assertNotIn("ρ=", title)
        finally:
            plt.close(figure)

    def test_sample_wise_paper_mode_centers_rna_by_global_gene_median(self):
        rng = np.random.default_rng(41)
        genes = [f"G{index:02d}" for index in range(40)]
        samples = [f"S{index}" for index in range(8)]
        positive = rng.normal(size=(40, 4))
        deviations = np.column_stack([positive, -positive])
        baselines = rng.normal(scale=100.0, size=(40, 1))
        rna = pd.DataFrame(baselines + deviations, index=genes, columns=samples)
        protein = pd.DataFrame(deviations, index=genes, columns=samples)
        metadata = pd.DataFrame(
            {
                "sample": samples,
                "group": ["Tumor"] * 4 + ["NAT"] * 4,
            }
        )
        display = {gene: gene for gene in genes}

        centered, centered_gene_long, _, _, centered_points = _calculate_statistics(
            rna,
            protein,
            metadata,
            display,
            ["Tumor", "NAT"],
            max_missing_fraction=0.5,
            min_pairs_sample=10,
            min_pairs_gene=3,
            fdr_threshold=0.01,
            samplewise_rna_centering="global_gene_median",
            samplewise_group_missing_filter=True,
            samplewise_missing_strict=True,
            panel_b_rna_centering="global_gene_median",
        )
        uncentered, uncentered_gene_long, _, _, uncentered_points = _calculate_statistics(
            rna,
            protein,
            metadata,
            display,
            ["Tumor", "NAT"],
            max_missing_fraction=0.5,
            min_pairs_sample=10,
            min_pairs_gene=3,
            fdr_threshold=0.01,
            samplewise_rna_centering="none",
            samplewise_group_missing_filter=True,
            samplewise_missing_strict=True,
            panel_b_rna_centering="none",
        )

        self.assertGreater(centered["spearman_rho"].mean(), 0.99)
        self.assertLess(abs(uncentered["spearman_rho"].mean()), 0.35)
        np.testing.assert_allclose(
            centered_points.groupby("gene")["rna_expression"].median().to_numpy(),
            0.0,
            atol=1e-12,
        )
        np.testing.assert_allclose(
            centered_points["rna_expression"].to_numpy(),
            centered_points["rna_expression_centered"].to_numpy(),
        )
        np.testing.assert_allclose(
            uncentered_points["rna_expression"].to_numpy(),
            uncentered_points["rna_expression_raw"].to_numpy(),
        )
        np.testing.assert_allclose(
            centered_gene_long["spearman_rho"].to_numpy(),
            uncentered_gene_long["spearman_rho"].to_numpy(),
            equal_nan=True,
        )

    def test_density_panel_labels_x_axis_on_both_groups(self):
        sample_stats = pd.DataFrame(
            {
                "group": ["Tumor"] * 4 + ["NAT"] * 4,
                "spearman_rho": [0.45, 0.50, 0.55, 0.60, 0.30, 0.35, 0.40, 0.45],
            }
        )
        figure = _plot_density_panel(
            sample_stats,
            ["Tumor", "NAT"],
            ["#EC4A96", "#16B7D8"],
            title="Panel A",
        )
        try:
            self.assertEqual(2, len(figure.axes))
            self.assertEqual(
                ["Spearman's Correlation", "Spearman's Correlation"],
                [axis.get_xlabel() for axis in figure.axes],
            )
            self.assertTrue(all(label.get_visible() for label in figure.axes[0].get_xticklabels()))
        finally:
            plt.close(figure)

    def test_long_mode_calculates_bh_and_writes_one_scatter_per_gene(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_path = root / "rna_protein_long.csv"
            _synthetic_long_table().to_csv(input_path, index=False)
            result = run_rna_protein_spearman_analysis(
                root / "output",
                file_path=input_path,
                input_format="long",
                gene_col="gene",
                sample_col="sample",
                group_col="group",
                pair_col="pair_id",
                rna_col="rna_expression",
                protein_col="protein_expression",
                paired_only=True,
                min_pairs_sample=5,
                min_pairs_gene=8,
                selected_genes=["GENE0", "GENE1", "GENE2", "GENE3"],
                significance_scope="none",
                max_genes=4,
                genes_per_row=2,
                export_formats=["png"],
                dpi=90,
            )

            self.assertEqual(["Tumor", "NAT"], result["groups"])
            self.assertEqual(4, result["selected_gene_count"])
            self.assertEqual(18, result["selected_sample_counts"]["Tumor"])
            self.assertEqual(18, result["selected_sample_counts"]["NAT"])
            comparison = pd.read_csv(result["table_files"]["gene_wise_comparison"])
            reversed_genes = comparison.set_index("gene").loc[["GENE0", "GENE1", "GENE2", "GENE3"]]
            self.assertTrue((reversed_genes["Tumor_rho"] > 0.8).all())
            self.assertTrue((reversed_genes["NAT_rho"] < -0.8).all())
            self.assertTrue((reversed_genes["Tumor_padj_bh"] <= 1.0).all())
            self.assertTrue((reversed_genes["NAT_padj_bh"] <= 1.0).all())
            manifest = pd.read_csv(result["individual_gene_manifest"])
            self.assertEqual(4, len(manifest))
            self.assertTrue(all(Path(path).is_file() for path in manifest["png_file"]))
            self.assertTrue(Path(result["report_file"]).is_file())

    def test_wide_mode_aligns_metadata_and_filters_complete_pairs(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            long = _synthetic_long_table()
            rna = long.pivot(index="gene", columns="sample", values="rna_expression").reset_index()
            protein = long.pivot(index="gene", columns="sample", values="protein_expression").reset_index()
            metadata = long[["sample", "group", "pair_id"]].drop_duplicates()
            rna_path = root / "rna.csv"
            protein_path = root / "protein.csv"
            metadata_path = root / "metadata.csv"
            rna.to_csv(rna_path, index=False)
            protein.to_csv(protein_path, index=False)
            metadata.to_csv(metadata_path, index=False)

            result = run_rna_protein_spearman_analysis(
                root / "output",
                input_format="wide",
                rna_file=rna_path,
                protein_file=protein_path,
                metadata_file=metadata_path,
                rna_gene_col="gene",
                protein_gene_col="gene",
                metadata_sample_col="sample",
                metadata_group_col="group",
                metadata_pair_col="pair_id",
                paired_only=True,
                min_pairs_sample=5,
                min_pairs_gene=8,
                selected_genes=["GENE0", "GENE1"],
                significance_scope="none",
                max_genes=2,
                export_formats=["pdf"],
            )
            self.assertEqual(2, result["selected_gene_count"])
            self.assertTrue(any(path.endswith(".pdf") for path in result["figure_files"]))

    def test_agent_schema_and_understanding_route_spearman_request(self):
        self.assertIn("run_rna_protein_spearman", AGENT_TOOL_SCHEMAS)
        result = understand_user_request(
            user_request=(
                "计算 Tumor 和 NAT 的 RNA 与 protein Spearman correlation，"
                "画 sample density 和每个基因的 scatter plot"
            ),
            input_files=[],
            include_content_profiles=False,
        )
        recommended = result["intent_summary"]["recommended_tools"]
        self.assertIn("run_rna_protein_spearman", recommended)


if __name__ == "__main__":
    unittest.main()
