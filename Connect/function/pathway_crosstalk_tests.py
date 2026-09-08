import unittest

import numpy as np
import pandas as pd

from Connect.function.pathway_crosstalk import (
    build_crosstalk_evidence,
    calculate_pathway_crosstalk,
    run_pathway_crosstalk,
)


class PathwayCrosstalkTests(unittest.TestCase):
    def _definitions(self):
        definitions = []
        for index, label in enumerate(("A", "B", "C")):
            gsea = pd.DataFrame(
                {
                    "Pathway ID": ["P1", "P2", "P3"],
                    "Term": ["Path one", "Path two", "Path three"],
                    "NES": [1.8, -1.5, 1.1],
                    "FDR": [0.01 + index * 0.001, 0.02, 0.20],
                    "Leading_Edge_Genes": ["G1;G2", "G1;G3", "G4"],
                }
            )
            de = pd.DataFrame(
                {
                    "gene_name": ["G1", "G2", "G3", "G4"],
                    "padj": [0.001, 0.01, 0.02, 0.001],
                    "pvalue": [0.0001, 0.005, 0.01, 0.0001],
                    "log2fc": [1.0, 0.5, -0.8, 1.1],
                }
            )
            definitions.append({"label": label, "gsea": gsea, "differential": de})
        return definitions

    def test_builds_leading_edge_de_evidence(self):
        evidence, audit = build_crosstalk_evidence(self._definitions())
        self.assertEqual(audit["dataset_count"], 3)
        self.assertEqual(set(evidence["pathway_key"]), {"p1", "p2"})
        self.assertEqual(len(evidence), 12)

    def test_gene_requires_two_cross_dataset_pathways(self):
        result = run_pathway_crosstalk(
            self._definitions(),
            min_dataset_support=3,
            min_common_pathways=2,
        )
        self.assertEqual(result.gene_scores["gene"].tolist(), ["G1"])
        row = result.gene_scores.iloc[0]
        expected = 3 * (-np.log10(0.01) - np.log10(0.02))
        # Dataset A/B/C have slightly different P1 FDR values, so only check
        # the exact score assembled from retained evidence rows.
        exact = float(
            (-np.log10(result.dataset_evidence["pathway_fdr"].clip(lower=1e-10))).sum()
        )
        self.assertAlmostEqual(row["crosstalk_weighted_score"], exact)
        self.assertGreater(row["crosstalk_weighted_score"], expected - 1.0)
        self.assertEqual(result.audit["crosstalk_gene_count"], 1)

    def test_calculator_accepts_prebuilt_evidence(self):
        evidence, audit = build_crosstalk_evidence(self._definitions())
        result = calculate_pathway_crosstalk(
            evidence,
            min_dataset_support=2,
            min_common_pathways=1,
            expected_dataset_count=3,
            source_audit=audit,
        )
        self.assertEqual(set(result.gene_scores["gene"]), {"G1", "G2", "G3"})
        self.assertTrue(
            result.gene_scores["crosstalk_weighted_score"].is_monotonic_decreasing
        )


if __name__ == "__main__":
    unittest.main()
