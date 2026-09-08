import unittest

import pandas as pd

from Connect.function.enrichment import prepare_ora_inputs


class OraInputTests(unittest.TestCase):
    def test_empty_foreground_remains_strict_by_default(self):
        data = pd.DataFrame({
            "gene": ["A", "B"],
            "padj": [0.8, 0.9],
            "log2fc": [1.0, -1.0],
        })

        with self.assertRaisesRegex(ValueError, "No ORA foreground"):
            prepare_ora_inputs(
                data,
                gene_col="gene",
                significance_col="padj",
                log2fc_col="log2fc",
            )

    def test_agent_can_record_a_valid_empty_foreground(self):
        data = pd.DataFrame({
            "gene": ["A", "B"],
            "padj": [0.8, 0.9],
            "log2fc": [1.0, -1.0],
        })

        foregrounds, background, audit = prepare_ora_inputs(
            data,
            gene_col="gene",
            significance_col="padj",
            log2fc_col="log2fc",
            allow_empty_foreground=True,
        )

        self.assertEqual(foregrounds, {})
        self.assertEqual(background, ["A", "B"])
        self.assertEqual(audit["foreground_counts"], {})
        self.assertEqual(audit["foreground_status"], "empty_after_thresholds")

    def test_custom_background_is_intersected_with_tested_genes(self):
        data = pd.DataFrame({
            "gene": ["A", "B", "C"],
            "padj": [0.01, 0.01, 0.8],
            "log2fc": [1.0, -1.0, 0.0],
        })

        foregrounds, background, audit = prepare_ora_inputs(
            data,
            gene_col="gene",
            significance_col="padj",
            log2fc_col="log2fc",
            abs_log2fc_threshold=0.0,
            direction="all",
            background_genes=["B", "C", "NOT_TESTED"],
        )

        self.assertEqual(background, ["B", "C"])
        self.assertEqual(foregrounds, {"all": ["B"]})
        self.assertEqual(audit["tested_genes"], 3)
        self.assertEqual(audit["requested_custom_background_genes"], 3)
        self.assertEqual(audit["background_genes"], 2)
        self.assertEqual(
            audit["background_source"],
            "custom_background_intersected_with_tested_genes",
        )

    def test_raw_pvalue_column_can_define_filtered_foreground(self):
        data = pd.DataFrame({
            "gene": ["A", "B", "C"],
            "pvalue": [0.01, 0.2, 0.03],
            "padj": [0.2, 0.8, 0.4],
            "log2fc": [0.2, -0.3, 0.1],
        })

        foregrounds, background, audit = prepare_ora_inputs(
            data,
            gene_col="gene",
            significance_col="pvalue",
            log2fc_col="log2fc",
            significance_threshold=0.05,
            abs_log2fc_threshold=None,
            direction="all",
        )

        self.assertEqual(foregrounds, {"all": ["A", "C"]})
        self.assertEqual(background, ["A", "B", "C"])
        self.assertTrue(audit["apply_gene_filter"])
        self.assertEqual(audit["significance_col"], "pvalue")

    def test_no_filter_uses_all_input_rows_with_expanded_custom_background(self):
        data = pd.DataFrame({
            "gene": ["A", "B"],
            "log2fc": [0.2, -0.3],
        })

        foregrounds, background, audit = prepare_ora_inputs(
            data,
            gene_col="gene",
            significance_col=None,
            log2fc_col="log2fc",
            direction="all",
            background_genes=["A", "B", "C", "D"],
            apply_gene_filter=False,
        )

        self.assertEqual(foregrounds, {"all": ["A", "B"]})
        self.assertEqual(background, ["A", "B", "C", "D"])
        self.assertFalse(audit["apply_gene_filter"])
        self.assertEqual(
            audit["background_source"],
            "custom_background_for_unfiltered_foreground",
        )

    def test_no_filter_rejects_foreground_equal_to_background(self):
        data = pd.DataFrame({
            "gene": ["A", "B"],
            "log2fc": [0.2, -0.3],
        })

        with self.assertRaisesRegex(ValueError, "same genes as both foreground and background"):
            prepare_ora_inputs(
                data,
                gene_col="gene",
                significance_col=None,
                log2fc_col="log2fc",
                direction="all",
                apply_gene_filter=False,
            )


if __name__ == "__main__":
    unittest.main()
