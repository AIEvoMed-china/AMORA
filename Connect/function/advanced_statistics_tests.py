from __future__ import annotations

import math
import unittest

import numpy as np
import pandas as pd
from scipy.stats import combine_pvalues
from statsmodels.stats.meta_analysis import combine_effects
from statsmodels.stats.multitest import multipletests

from Connect.function.advanced_statistics import (
    adjust_pvalues,
    combine_and_adjust_stratified_pvalues,
    combine_effect_size_tables,
    combine_stratified_pvalues,
    effect_size_meta_analysis,
    filter_counts_by_cpm,
    fisher_combine_pvalues,
    grade_meta_evidence,
    signed_stouffer_combine_pvalues,
)
from Connect.function.GetInfo import GetMultiGroupPValue


class FisherCombinationTests(unittest.TestCase):
    def test_fisher_matches_scipy_reference(self):
        pvalues = [0.01, 0.20]
        expected = combine_pvalues(pvalues, method="fisher")
        actual = fisher_combine_pvalues(pvalues)

        self.assertEqual(actual.status, "ok")
        self.assertEqual(actual.degrees_of_freedom, 4)
        self.assertAlmostEqual(actual.statistic, float(expected.statistic), places=12)
        self.assertAlmostEqual(actual.pvalue, float(expected.pvalue), places=12)

    def test_missing_stratum_is_not_silently_replaced(self):
        actual = fisher_combine_pvalues([0.01, math.nan])

        self.assertEqual(actual.status, "missing_pvalue")
        self.assertTrue(math.isnan(actual.pvalue))
        self.assertEqual(actual.valid_count, 1)

    def test_stratified_tables_align_by_stable_gene_id(self):
        female = pd.DataFrame({
            "geneid": ["g1", "g2"],
            "pvalue": [0.01, 0.5],
            "log2fc": [1.0, -1.0],
        })
        male = pd.DataFrame({
            "geneid": ["g2", "g1"],
            "pvalue": [0.4, 0.02],
            "log2fc": [-2.0, -0.5],
        })

        combined = combine_stratified_pvalues(
            {"female": female, "male": male}
        ).set_index("geneid")

        self.assertAlmostEqual(
            combined.loc["g1", "fisher_pvalue"],
            fisher_combine_pvalues([0.01, 0.02]).pvalue,
        )
        self.assertEqual(combined.loc["g1", "direction_consistency"], "discordant")
        self.assertEqual(combined.loc["g2", "direction_consistency"], "concordant_down")

    def test_combined_pvalues_can_use_by(self):
        tables = {
            "a": pd.DataFrame({"geneid": ["g1", "g2"], "pvalue": [0.01, 0.2]}),
            "b": pd.DataFrame({"geneid": ["g1", "g2"], "pvalue": [0.02, 0.3]}),
        }
        combined = combine_and_adjust_stratified_pvalues(
            tables, adjustment_method="BY", effect_col=None
        )
        expected = multipletests(combined["fisher_pvalue"], method="fdr_by")[1]
        np.testing.assert_allclose(combined["fisher_padj"], expected)
        self.assertEqual(set(combined["p_adjust_method"]), {"BY"})

    def test_duplicate_gene_ids_are_rejected(self):
        duplicate = pd.DataFrame({
            "geneid": ["g1", "g1"], "pvalue": [0.1, 0.2]
        })
        valid = pd.DataFrame({"geneid": ["g1"], "pvalue": [0.1]})
        with self.assertRaisesRegex(ValueError, "duplicate gene identifiers"):
            combine_stratified_pvalues({"a": duplicate, "b": valid})


class MultipleTestingTests(unittest.TestCase):
    def test_bh_and_by_match_statsmodels(self):
        pvalues = np.array([0.001, 0.02, 0.5, np.nan])
        for method, reference_method in (("BH", "fdr_bh"), ("BY", "fdr_by")):
            with self.subTest(method=method):
                actual, diagnostics = adjust_pvalues(pvalues, method=method)
                expected = multipletests(pvalues[:3], method=reference_method)[1]
                np.testing.assert_allclose(actual[:3], expected)
                self.assertTrue(np.isnan(actual[3]))
                self.assertEqual(diagnostics["hypothesis_count"], 3)

    def test_external_r_adjustment_is_not_exposed(self):
        with self.assertRaisesRegex(ValueError, "BH, BY"):
            adjust_pvalues([0.01, 0.2], method="IHW")


class SameOmicsMetaAnalysisTests(unittest.TestCase):
    def test_effect_meta_matches_statsmodels_paule_mandel(self):
        effects = np.array([0.2, 0.4, 0.1])
        standard_errors = np.array([0.1, 0.2, 0.15])
        expected = combine_effects(
            effects, np.square(standard_errors), method_re="pm", use_t=False
        )

        actual = effect_size_meta_analysis(
            effects, standard_errors, method_re="PM"
        )

        self.assertEqual(actual.status, "ok")
        self.assertEqual(actual.method_re, "PM")
        self.assertAlmostEqual(actual.fixed_effect, expected.mean_effect_fe, places=12)
        self.assertAlmostEqual(actual.random_effect, expected.mean_effect_re, places=12)
        self.assertAlmostEqual(actual.tau2, max(0.0, expected.tau2), places=12)
        self.assertGreaterEqual(actual.i2, 0.0)

    def test_dl_negative_tau_is_clipped_to_zero(self):
        effects = np.array([0.20, 0.21, 0.19])
        standard_errors = np.array([0.5, 0.5, 0.5])

        actual = effect_size_meta_analysis(
            effects, standard_errors, method_re="DL"
        )

        self.assertTrue(actual.tau2_clipped)
        self.assertEqual(actual.tau2, 0.0)
        self.assertAlmostEqual(actual.random_effect, actual.fixed_effect, places=12)

    def test_signed_stouffer_preserves_direction(self):
        concordant = signed_stouffer_combine_pvalues(
            [0.01, 0.01], [1.0, 2.0]
        )
        discordant = signed_stouffer_combine_pvalues(
            [0.01, 0.01], [1.0, -2.0]
        )

        self.assertEqual(concordant.status, "ok")
        self.assertGreater(concordant.statistic, 0)
        self.assertAlmostEqual(discordant.statistic, 0.0, places=12)
        self.assertAlmostEqual(discordant.pvalue, 1.0, places=12)

    def test_meta_tables_align_features_and_keep_missingness_auditable(self):
        study_a = pd.DataFrame({
            "geneid": ["g1", "g2"],
            "log2fc": [1.0, -0.5],
            "lfcSE": [0.2, 0.3],
            "pvalue": [0.001, 0.10],
        })
        study_b = pd.DataFrame({
            "geneid": ["g2", "g1", "g3"],
            "log2fc": [-0.6, 0.8, 0.4],
            "lfcSE": [0.25, 0.2, 0.4],
            "pvalue": [0.02, 0.002, 0.3],
        })

        combined = combine_effect_size_tables(
            {"study_a": study_a, "study_b": study_b},
            require_all=False,
            min_studies=2,
        ).set_index("geneid")

        self.assertEqual(combined.loc["g1", "meta_status"], "ok")
        self.assertEqual(combined.loc["g1", "k_effect"], 2)
        self.assertEqual(combined.loc["g1", "direction_consistency"], "concordant_up")
        self.assertEqual(combined.loc["g2", "direction_consistency"], "concordant_down")
        self.assertEqual(combined.loc["g3", "meta_status"], "insufficient_studies")
        self.assertEqual(combined.loc["g3", "k_effect"], 1)
        self.assertTrue(np.isnan(combined.loc["g3", "random_effect"]))
        self.assertLess(combined.loc["g1", "signed_stouffer_pvalue"], 0.01)

    def test_nonpositive_standard_error_is_reported_per_feature(self):
        study_a = pd.DataFrame({
            "geneid": ["g1"], "log2fc": [1.0], "lfcSE": [0.0], "pvalue": [0.01]
        })
        study_b = pd.DataFrame({
            "geneid": ["g1"], "log2fc": [1.1], "lfcSE": [0.2], "pvalue": [0.02]
        })

        combined = combine_effect_size_tables({"a": study_a, "b": study_b})

        self.assertEqual(combined.loc[0, "meta_status"], "invalid_standard_error")
        self.assertTrue(np.isnan(combined.loc[0, "random_effect"]))

    def test_evidence_grading_protects_two_study_and_conflicting_results(self):
        frame = pd.DataFrame({
            "geneid": ["strong", "moderate", "two", "conflict", "null", "high_i2", "bad"],
            "meta_status": ["ok", "ok", "ok", "ok", "ok", "ok", "insufficient_studies"],
            "k_effect": [5, 3, 2, 4, 5, 6, 1],
            "direction_consistency": [
                "concordant_up", "concordant_down", "concordant_up",
                "discordant", "concordant_up", "concordant_up", "undetermined",
            ],
            "meta_padj": [0.01, 0.02, 0.01, 0.01, 0.30, 0.01, np.nan],
            "random_hksj_padj": [0.02, 0.20, 0.50, 0.02, 0.40, 0.01, np.nan],
            "i2": [0.10, 0.40, 0.00, 0.30, 0.10, 0.80, np.nan],
        })

        graded = grade_meta_evidence(frame).set_index("geneid")

        self.assertEqual(graded.loc["strong", "evidence_grade"], "strong")
        self.assertEqual(graded.loc["moderate", "evidence_grade"], "moderate")
        self.assertEqual(graded.loc["two", "evidence_grade"], "limited")
        self.assertTrue(graded.loc["two", "two_study_warning"])
        self.assertFalse(graded.loc["two", "high_confidence_eligible"])
        self.assertEqual(graded.loc["conflict", "evidence_grade"], "conflicting")
        self.assertEqual(graded.loc["null", "evidence_grade"], "not_significant")
        self.assertEqual(graded.loc["high_i2", "evidence_grade"], "limited")
        self.assertEqual(graded.loc["bad", "evidence_grade"], "insufficient")


class CountFilteringTests(unittest.TestCase):
    def test_cpm_filter_returns_complete_audit(self):
        counts = pd.DataFrame(
            {
                "s1": [100, 0, 1],
                "s2": [100, 0, 0],
                "s3": [100, 5, 0],
            },
            index=["kept", "one_sample", "low"],
        )
        filtered, audit = filter_counts_by_cpm(
            counts, threshold=10_000, min_samples=2
        )
        self.assertEqual(filtered.index.tolist(), ["kept"])
        self.assertEqual(len(audit), 3)


class LegacyMultiGroupIntegrationTests(unittest.TestCase):
    def test_existing_anova_can_use_by(self):
        matrix = pd.DataFrame(
            {
                "a1": [1.0, 2.0], "a2": [1.1, 2.1],
                "b1": [3.0, 2.0], "b2": [3.2, 2.2],
                "c1": [5.0, 2.1], "c2": [5.1, 2.0],
            },
            index=["g1", "g2"],
        )
        conditions = {
            "a": ["a1", "a2"],
            "b": ["b1", "b2"],
            "c": ["c1", "c2"],
        }

        result, _ = GetMultiGroupPValue(
            matrix,
            conditions,
            is_log2=True,
            omnibus_method="anova",
            do_posthoc=False,
            p_adjust_method="BY",
        )

        expected = multipletests(result["omnibus_pvalue"], method="fdr_by")[1]
        np.testing.assert_allclose(result["omnibus_padj"], expected)
        self.assertEqual(set(result["p_adjust_method"]), {"BY"})


if __name__ == "__main__":
    unittest.main()
