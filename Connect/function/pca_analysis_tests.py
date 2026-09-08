import unittest

import numpy as np
import pandas as pd

from Connect.function.pca_analysis import (
    build_joint_pca,
    calculate_pca_scores,
    prepare_pca_feature_matrix,
)


class PCAAnalysisTests(unittest.TestCase):
    def test_single_dataset_scores_preserve_samples_and_groups(self):
        expression = pd.DataFrame(
            {
                "N1": [1, 2, 3, 4],
                "N2": [2, 1, 4, 3],
                "T1": [8, 7, 6, 5],
                "T2": [9, 8, 5, 6],
            },
            index=["G1", "G2", "G3", "G4"],
        )
        matrix, _, audit = prepare_pca_feature_matrix(
            expression,
            transform="log2p1",
            feature_zscore=True,
        )
        metadata = pd.DataFrame({
            "sample": ["N1", "N2", "T1", "T2"],
            "group": ["normal", "normal", "tumor", "tumor"],
        })
        scores, score_audit = calculate_pca_scores(matrix, sample_metadata=metadata)
        self.assertEqual(4, len(scores))
        self.assertEqual({"normal", "tumor"}, set(scores["group"]))
        self.assertIn("PC1_variance_percent", scores.columns)
        self.assertEqual(4, audit["retained_feature_count"])
        self.assertAlmostEqual(
            100.0,
            sum(score_audit["component_variance_percent"].values()),
            places=6,
        )

    def test_joint_pca_uses_one_common_feature_coordinate_system(self):
        first = pd.DataFrame(
            {
                "A_N": [1, 2, 3, 99],
                "A_T": [5, 4, 6, 98],
                "A_T2": [6, 5, 7, 97],
            },
            index=["G1", "G2", "G3", "A_ONLY"],
        )
        second = pd.DataFrame(
            {
                "B_N": [10, 20, 30, 1],
                "B_T": [50, 40, 60, 2],
                "B_T2": [55, 45, 65, 3],
            },
            index=["g1", "g2", "g3", "B_ONLY"],
        )
        definitions = [
            {
                "dataset_label": "A",
                "expression": first,
                "sample_order": list(first.columns),
                "sample_metadata": pd.DataFrame({
                    "sample": list(first.columns),
                    "condition": ["normal", "tumor", "tumor"],
                }),
                "transform": "identity",
            },
            {
                "dataset_label": "B",
                "expression": second,
                "sample_order": list(second.columns),
                "sample_metadata": pd.DataFrame({
                    "sample": list(second.columns),
                    "condition": ["normal", "tumor", "tumor"],
                }),
                "transform": "identity",
            },
        ]
        scores, common, metadata, sample_qc, audit = build_joint_pca(definitions)
        self.assertEqual({"G1", "G2", "G3"}, set(common["feature"]))
        self.assertEqual(6, len(scores))
        self.assertEqual(6, len(metadata))
        self.assertEqual(6, len(sample_qc))
        self.assertEqual(3, audit["common_feature_count"])
        self.assertEqual(
            {"A | normal", "A | tumor", "B | normal", "B | tumor"},
            set(scores["group"]),
        )
        self.assertTrue(np.isfinite(scores[["PC1", "PC2"]].to_numpy()).all())


if __name__ == "__main__":
    unittest.main()
