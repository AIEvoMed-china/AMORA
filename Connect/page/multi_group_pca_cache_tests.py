"""Regression tests for multi-group Data Matrix PCA cache export."""

import unittest

import pandas as pd

try:
    from .MainWindow import GeneDiseaseApp
except ImportError:  # pragma: no cover - direct unittest discovery fallback
    from MainWindow import GeneDiseaseApp


class _CacheAdapter:
    _is_pvalue_metric_column = GeneDiseaseApp._is_pvalue_metric_column
    _raw_omics_metric_columns = GeneDiseaseApp._raw_omics_metric_columns
    _raw_omics_sample_columns = GeneDiseaseApp._raw_omics_sample_columns
    _raw_omics_clean_sample_name = GeneDiseaseApp._raw_omics_clean_sample_name
    _raw_control_first_sample_order = GeneDiseaseApp._raw_control_first_sample_order
    _raw_omics_raw_lookup = GeneDiseaseApp._raw_omics_raw_lookup
    _raw_attach_expression_to_standard_result = (
        GeneDiseaseApp._raw_attach_expression_to_standard_result
    )
    _dataframe_with_safe_index_columns = GeneDiseaseApp._dataframe_with_safe_index_columns
    _build_raw_analysis_standard_save_dataframe = (
        GeneDiseaseApp._build_raw_analysis_standard_save_dataframe
    )
    _raw_omics_expression_columns_for_saved_result = (
        GeneDiseaseApp._raw_omics_expression_columns_for_saved_result
    )

    def _raw_current_species_resource_info(self):
        return {}


class MultiGroupPcaCacheTests(unittest.TestCase):
    def setUp(self):
        self.cache = _CacheAdapter()
        self.cache._is_multi_group_result = True
        self.cache.gene_name_mapping = {}
        self.cache.current_conditions = {
            "tumor_a": ["a1"],
            "tumor_b": ["b1"],
            "tumor_c": ["c1"],
            "normal": ["n1"],
        }
        self.cache.raw_data = pd.DataFrame({
            "GeneID": ["G1", "G2"],
            "a1": [1.0, 2.0],
            "b1": [3.0, 4.0],
            "c1": [5.0, 6.0],
            "n1": [7.0, 8.0],
        })

    def test_multi_group_save_attaches_all_true_sample_columns(self):
        results = pd.DataFrame({
            "gene_name": ["G1", "G2"],
            "design_rank": [4, 4],
            "residual_df": [8, 8],
            "anova_pvalue": [0.01, 0.02],
        }, index=pd.Index(["G1", "G2"], name="geneid"))

        standard = self.cache._build_raw_analysis_standard_save_dataframe(results)

        expression_columns = [
            col for col in standard.columns if str(col).startswith("expr__")
        ]
        self.assertEqual(expression_columns, ["expr__a1", "expr__b1", "expr__c1", "expr__n1"])
        self.assertEqual(standard["expr__c1"].tolist(), [5.0, 6.0])

    def test_model_diagnostics_are_never_expression_columns(self):
        statistics_only = pd.DataFrame({
            "geneid": ["G1", "G2"],
            "design_rank": [4, 4],
            "residual_df": [8, 8],
            "model_formula": ["~ condition", "~ condition"],
        })

        expression_columns = self.cache._raw_omics_expression_columns_for_saved_result(
            statistics_only
        )

        self.assertEqual(expression_columns, [])


if __name__ == "__main__":
    unittest.main()
