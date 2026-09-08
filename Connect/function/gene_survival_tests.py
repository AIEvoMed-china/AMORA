import unittest

import numpy as np
import pandas as pd

from Connect.function.gene_survival import (
    analyze_gene_os,
    build_curve_table,
    kaplan_meier_curve,
    logrank_test,
)


class GeneSurvivalTests(unittest.TestCase):
    def test_logrank_is_symmetric_to_group_label_swap(self):
        time = np.array([2, 3, 5, 6, 7, 9, 11, 13], dtype=float)
        event = np.array([1, 1, 0, 1, 1, 0, 1, 0], dtype=float)
        high = np.array([1, 1, 1, 1, 0, 0, 0, 0], dtype=bool)

        first = logrank_test(time, event, high)
        second = logrank_test(time, event, ~high)

        self.assertEqual(first.status, "ok")
        self.assertAlmostEqual(first.statistic, second.statistic, places=12)
        self.assertAlmostEqual(first.pvalue, second.pvalue, places=12)

    def test_kaplan_meier_curve_uses_events_before_same_time_censoring(self):
        curve = kaplan_meier_curve([1, 2, 2, 3], [1, 1, 0, 0])
        row_at_two = curve.loc[curve["time"].eq(2.0)].iloc[0]
        self.assertEqual(row_at_two["n_at_risk"], 3)
        self.assertEqual(row_at_two["n_events"], 1)
        self.assertEqual(row_at_two["n_censored"], 1)
        self.assertAlmostEqual(row_at_two["survival_probability"], 0.5)

    def test_gene_analysis_exports_group_counts_pvalues_and_bh(self):
        samples = [f"S{i}" for i in range(1, 11)]
        expression = pd.DataFrame(
            {
                sample: [index, 1.0]
                for index, sample in enumerate(samples, start=1)
            },
            index=["ordered_gene", "constant_gene"],
        )
        metadata = pd.DataFrame(
            {
                "sample": samples,
                "time": [2, 3, 4, 5, 6, 10, 11, 12, 13, 14],
                "event": [1, 1, 1, 1, 1, 0, 0, 0, 0, 0],
            }
        )

        result = analyze_gene_os(
            expression,
            metadata,
            sample_col="sample",
            time_col="time",
            event_col="event",
            min_group_size=3,
        ).set_index("geneid")

        self.assertEqual(result.loc["ordered_gene", "analysis_status"], "ok")
        self.assertEqual(result.loc["ordered_gene", "n_low"], 5)
        self.assertEqual(result.loc["ordered_gene", "n_high"], 5)
        self.assertLess(result.loc["ordered_gene", "pvalue"], 0.05)
        self.assertTrue(np.isfinite(result.loc["ordered_gene", "padj"]))
        self.assertEqual(result.loc["constant_gene", "analysis_status"], "group_too_small")
        self.assertTrue(np.isnan(result.loc["constant_gene", "pvalue"]))

    def test_curve_table_uses_same_gene_cutoff(self):
        expression = pd.DataFrame(
            {"S1": [1], "S2": [2], "S3": [3], "S4": [4]}, index=["G1"]
        )
        metadata = pd.DataFrame(
            {"sample": ["S1", "S2", "S3", "S4"], "time": [1, 2, 3, 4], "event": [1, 0, 1, 0]}
        )
        curves = build_curve_table(
            expression,
            metadata,
            ["G1"],
            sample_col="sample",
            time_col="time",
            event_col="event",
        )
        self.assertEqual(set(curves["expression_group"]), {"Low", "High"})
        self.assertEqual(set(curves["expression_cutoff"]), {2.5})


if __name__ == "__main__":
    unittest.main()
