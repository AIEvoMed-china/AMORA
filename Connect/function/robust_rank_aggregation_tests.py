import unittest

import numpy as np
import pandas as pd
from scipy.stats import beta

from Connect.function.robust_rank_aggregation import (
    aggregate_rank_matrix,
    aggregate_score_columns,
    rank_lists_to_matrix,
    rho_score,
)


class RobustRankAggregationTests(unittest.TestCase):
    def test_approximate_rho_matches_reference_formula(self):
        ranks = np.asarray([1 / 13, 2 / 13, 4 / 13, 5 / 13], dtype=float)
        ordered = np.sort(ranks)
        beta_values = np.asarray(
            [beta.cdf(value, order, 4 - order + 1) for order, value in enumerate(ordered, 1)]
        )
        expected_raw = float(beta_values.min())
        score, raw, best_order = rho_score(ranks, exact=False)
        self.assertAlmostEqual(raw, expected_raw, places=14)
        self.assertAlmostEqual(score, min(expected_raw * 4, 1.0), places=14)
        self.assertEqual(best_order, int(np.argmin(beta_values)) + 1)

    def test_known_four_list_score_matches_prior_reference_result(self):
        score, raw, best_order = rho_score(np.asarray([2, 4, 2, 1]) / 13.0)
        self.assertAlmostEqual(score, 0.03585308637652744, places=14)
        self.assertAlmostEqual(raw, 0.00896327159413186, places=14)
        self.assertEqual(best_order, 4)

    def test_wide_table_direction_and_bh_outputs(self):
        frame = pd.DataFrame(
            {
                "gene": ["A", "B", "C", "D"],
                "small_is_good": [0.001, 0.02, 0.5, 0.8],
                "large_is_good": [9.0, 4.0, 2.0, 1.0],
                "also_large": [8.0, 3.0, 2.0, 0.0],
            }
        )
        result = aggregate_score_columns(
            frame,
            item_col="gene",
            score_columns=["small_is_good", "large_is_good", "also_large"],
            directions={
                "small_is_good": "ascending",
                "large_is_good": "descending",
                "also_large": "descending",
            },
        )
        self.assertEqual(result.ranked.iloc[0]["gene"], "A")
        self.assertEqual(result.ranked.iloc[0]["RRA_rank"], 1)
        self.assertTrue(result.ranked["RRA_padj_BH"].between(0, 1).all())
        self.assertFalse(result.audit["weighted"])

    def test_partial_lists_fill_missing_items_at_bottom(self):
        matrix, audit = rank_lists_to_matrix(
            {"one": ["A", "B"], "two": ["B", "C"]},
            universe_size=4,
            missing_policy="bottom",
        )
        self.assertEqual(matrix.loc["A", "one"], 0.25)
        self.assertEqual(matrix.loc["A", "two"], 1.0)
        self.assertEqual(audit["candidate_universe_sizes"]["one"], 4)

    def test_structural_missing_items_remain_na(self):
        matrix, _ = rank_lists_to_matrix(
            {"one": ["A", "B"], "two": ["B", "C"]},
            missing_policy="structural_na",
        )
        self.assertTrue(np.isnan(matrix.loc["A", "two"]))
        result = aggregate_rank_matrix(matrix)
        row = result.ranked.set_index("item").loc["A"]
        self.assertEqual(row["RRA_valid_list_count"], 1)

    def test_wide_structural_missing_uses_each_list_length(self):
        frame = pd.DataFrame(
            {"gene": ["A", "B", "C"], "one": [1.0, 2.0, np.nan], "two": [3.0, 1.0, 2.0]}
        )
        result = aggregate_score_columns(
            frame,
            item_col="gene",
            score_columns=["one", "two"],
            missing_policy="structural_na",
        )
        matrix = result.rank_matrix.set_index("gene")
        self.assertEqual(matrix.loc["B", "one"], 1.0)
        self.assertTrue(np.isnan(matrix.loc["C", "one"]))
        self.assertEqual(result.audit["candidate_universe_size"]["one"], 2)

    def test_exact_option_is_bounded(self):
        score, raw, order = rho_score([0.02, 0.1, 0.4, 0.7], exact=True)
        self.assertGreaterEqual(score, 0.0)
        self.assertLessEqual(score, 1.0)
        self.assertGreaterEqual(raw, 0.0)
        self.assertGreater(order, 0)

    def test_duplicate_item_ids_are_rejected(self):
        frame = pd.DataFrame({"gene": ["A", "A"], "x": [1, 2], "y": [2, 1]})
        with self.assertRaisesRegex(ValueError, "duplicate"):
            aggregate_score_columns(frame, item_col="gene", score_columns=["x", "y"])


if __name__ == "__main__":
    unittest.main()
