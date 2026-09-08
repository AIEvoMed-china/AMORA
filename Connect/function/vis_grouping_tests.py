from __future__ import annotations

import unittest

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd

from Connect.function.vis import (
    _infer_expression_conditions_from_columns,
    _select_top_ranked_rows,
    create_overlay,
    plot_box,
    plot_volcano_with_three_methods,
    plot_violin,
)


class ExpressionPlotGroupingTests(unittest.TestCase):
    def setUp(self):
        self.matrix = pd.DataFrame(
            [[10.0, 11.0, 12.0, 4.0, 5.0]],
            index=["COL10A1"],
            columns=["tumor1", "tumor2", "tumor3", "normal1", "normal2"],
        )

    def tearDown(self):
        plt.close("all")

    def test_infers_groups_with_numeric_and_technical_suffixes(self):
        groups = _infer_expression_conditions_from_columns(
            ["tumor1", "tumor2_normalized", "normal1", "normal20_normalized", "Ctrl_1"]
        )
        self.assertEqual(groups["tumor"], ["tumor1", "tumor2_normalized"])
        self.assertEqual(groups["normal"], ["normal1", "normal20_normalized"])
        self.assertEqual(groups["Ctrl"], ["Ctrl_1"])

    def test_violin_fallback_draws_tumor_and_normal_separately(self):
        figure = plot_violin(self.matrix, "COL10A1")
        labels = [tick.get_text() for tick in figure.axes[0].get_xticklabels()]
        self.assertEqual(labels, ["tumor", "normal"])

    def test_box_fallback_draws_tumor_and_normal_separately(self):
        figure = plot_box(self.matrix, "COL10A1")
        labels = [tick.get_text() for tick in figure.axes[0].get_xticklabels()]
        self.assertEqual(labels, ["tumor", "normal"])

    def test_top_rank_can_use_raw_pvalue(self):
        table = pd.DataFrame(
            {
                "log2fc": [1.2, 4.0, -3.0],
                "pvalue": [0.001, 0.20, 0.05],
                "padj": [0.90, 0.01, 0.02],
            },
            index=["raw_p_best", "padj_best", "third"],
        )
        selected = _select_top_ranked_rows(table, top_n=1, rank_by="pvalue")
        self.assertEqual(selected.index.tolist(), ["raw_p_best"])

    def test_volcano_can_filter_and_plot_by_raw_pvalue(self):
        table = pd.DataFrame(
            {
                "gene_name": ["RAW_SIG", "ADJ_SIG"],
                "log2fc": [2.0, 1.5],
                "pvalue": [0.001, 0.80],
                "padj": [0.80, 0.001],
            }
        )
        figure = plot_volcano_with_three_methods(
            table,
            pvalue_threshold=0.05,
            log2fc_threshold=1.0,
            significance_col="pvalue",
        )
        axis = figure.axes[0]
        legend_labels = [text.get_text() for text in axis.get_legend().get_texts()]
        self.assertEqual(axis.get_ylabel(), "-log10(raw p-value)")
        self.assertIn("Up-regulated (1)", legend_labels)
        self.assertIn("Not Significant (1)", legend_labels)

    def test_volcano_defaults_to_adjusted_pvalue(self):
        table = pd.DataFrame(
            {
                "gene_name": ["RAW_SIG", "ADJ_SIG"],
                "log2fc": [2.0, 1.5],
                "pvalue": [0.001, 0.80],
                "padj": [0.80, 0.001],
            }
        )
        figure = plot_volcano_with_three_methods(
            table,
            pvalue_threshold=0.05,
            log2fc_threshold=1.0,
        )
        self.assertEqual(figure.axes[0].get_ylabel(), "-log10(adjusted p-value)")

    def test_multi_group_volcano_labels_specific_genes_case_insensitively(self):
        transcript = pd.DataFrame(
            {
                "gene_name": ["TP53", "RNA_ONLY"],
                "log2fc": [2.5, 1.8],
                "padj": [0.001, 0.01],
            }
        )
        protein = pd.DataFrame(
            {
                "gene_name": ["TP53", "PRO_ONLY"],
                "log2fc": [2.0, -2.2],
                "padj": [0.002, 0.004],
            }
        )

        figure = create_overlay(
            [transcript, protein],
            labels=["Transcript", "Protein"],
            plot_method="Specific Genes Volcano",
            selected_genes=["tp53", "pro_only"],
        )

        axis = figure.axes[0]
        annotation_labels = {text.get_text() for text in axis.texts}
        legend_labels = {text.get_text() for text in axis.get_legend().get_texts()}
        self.assertIn("TP53", annotation_labels)
        self.assertIn("PRO_ONLY", annotation_labels)
        self.assertIn("Significant intersection: G1 ∩ G2", legend_labels)

    def test_multi_group_volcano_labels_top_n_per_dataset(self):
        transcript = pd.DataFrame(
            {
                "gene_name": ["RNA_TOP", "RNA_SECOND", "RNA_NS"],
                "log2fc": [4.0, 2.0, 6.0],
                "padj": [0.001, 0.002, 0.50],
            }
        )
        protein = pd.DataFrame(
            {
                "gene_name": ["PRO_TOP", "PRO_SECOND"],
                "log2fc": [-5.0, -2.5],
                "padj": [0.003, 0.004],
            }
        )

        figure = create_overlay(
            [transcript, protein],
            labels=["Transcript", "Protein"],
            plot_method="Top N Genes",
            top_n=1,
            regulation_type="Both",
            rank_by="log2fc",
        )

        annotation_labels = {text.get_text() for text in figure.axes[0].texts}
        self.assertTrue({"RNA_TOP", "PRO_TOP"}.issubset(annotation_labels))
        self.assertNotIn("RNA_SECOND", annotation_labels)
        self.assertNotIn("PRO_SECOND", annotation_labels)
        self.assertNotIn("RNA_NS", annotation_labels)

    def test_multi_group_top_n_uses_first_group_coordinate_for_shared_gene(self):
        transcript = pd.DataFrame(
            {
                "gene_name": ["ADH4", "COMMON"],
                "log2fc": [-0.510, -3.0],
                "padj": [7.73e-6, 0.001],
            }
        )
        protein = pd.DataFrame(
            {
                "gene_name": ["ADH4", "COMMON"],
                "log2fc": [-7.153, -2.0],
                "padj": [4.74e-60, 0.002],
            }
        )

        figure = create_overlay(
            [transcript, protein],
            labels=["Transcript", "Protein"],
            plot_method="Top N Genes",
            top_n=1,
            regulation_type="Both",
            rank_by="log2fc",
            top_n_scope="group:1",
        )

        records = figure._multi_group_volcano_annotations
        self.assertEqual(len(records), 1)
        self.assertEqual(records[0]["gene"], "ADH4")
        self.assertEqual(records[0]["group"], "Transcript")
        self.assertEqual(records[0]["source_group_indices"], [1])
        self.assertAlmostEqual(records[0]["x"], -0.510, places=3)
        self.assertEqual(
            figure._multi_group_volcano_coordinate_policy, "first_group"
        )

    def test_multi_group_intersection_top_n_requires_significance_in_every_group(self):
        transcript = pd.DataFrame(
            {
                "gene_name": ["ADH4", "COMMON_TOP", "COMMON_SECOND"],
                "log2fc": [-0.510, -3.0, -2.5],
                "padj": [7.73e-6, 0.001, 0.002],
            }
        )
        protein = pd.DataFrame(
            {
                "gene_name": ["ADH4", "COMMON_TOP", "COMMON_SECOND"],
                "log2fc": [-7.153, -2.2, -1.5],
                "padj": [4.74e-60, 0.002, 0.003],
            }
        )

        figure = create_overlay(
            [transcript, protein],
            labels=["Transcript", "Protein"],
            plot_method="Top N Genes",
            top_n=1,
            regulation_type="Both",
            rank_by="log2fc",
            top_n_scope="intersection",
        )

        records = figure._multi_group_volcano_annotations
        self.assertEqual({record["gene"] for record in records}, {"COMMON_TOP"})
        self.assertEqual(
            {record["group"] for record in records},
            {"Transcript"},
        )
        self.assertNotIn("ADH4", {record["gene"] for record in records})

    def test_multi_group_yellow_means_significant_in_every_group(self):
        transcript = pd.DataFrame(
            {
                "gene_name": ["ADH4", "COMMON"],
                "log2fc": [-0.510, -3.0],
                "padj": [7.73e-6, 0.001],
                "omics_type": ["transcriptome", "transcriptome"],
            }
        )
        protein = pd.DataFrame(
            {
                "gene_name": ["ADH4", "COMMON"],
                "log2fc": [-7.153, -2.0],
                "padj": [4.74e-60, 0.002],
                "omics_type": ["proteome", "proteome"],
            }
        )

        figure = create_overlay(
            [transcript, protein],
            labels=["differential_all_results", "differential_all_results"],
            plot_method="Top N Genes",
            top_n=1,
            regulation_type="Both",
            rank_by="log2fc",
            top_n_scope="intersection",
        )

        self.assertEqual(
            figure._multi_group_volcano_group_labels,
            ["Transcriptome", "Proteome"],
        )
        self.assertIn(
            "common", figure._multi_group_volcano_significant_intersection_keys
        )
        self.assertNotIn(
            "adh4", figure._multi_group_volcano_significant_intersection_keys
        )
        self.assertIn(
            ("adh4", 1), figure._multi_group_volcano_partial_significant_points
        )
        annotation_labels = {text.get_text() for text in figure.axes[0].texts}
        self.assertEqual(annotation_labels, {"COMMON"})
        legend_labels = {
            text.get_text() for text in figure.axes[0].get_legend().get_texts()
        }
        self.assertTrue(all(
            "differential_all_results" not in label for label in legend_labels
        ))


if __name__ == "__main__":
    unittest.main()
