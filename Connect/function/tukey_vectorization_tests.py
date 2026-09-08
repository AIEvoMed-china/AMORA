import unittest

import numpy as np
import pandas as pd
from statsmodels.stats.multicomp import pairwise_tukeyhsd

from Connect.function.GetInfo import _run_posthoc_tukey
from Connect.function.advanced_statistics import adjust_pvalues


class VectorizedTukeyTests(unittest.TestCase):
    def test_matches_statsmodels_and_preserves_pair_adjustment_order(self):
        genes = ["g1", "g2", "g3"]
        conditions = {
            "A": ["a1", "a2", "a3"],
            "B": ["b1", "b2", "b3"],
            "C": ["c1", "c2", "c3"],
        }
        matrix = pd.DataFrame(
            [
                [1.0, 1.2, 0.9, 2.0, 2.2, 1.8, 3.0, 3.1, 2.9],
                [4.0, 4.1, 3.9, 4.2, 4.0, 4.1, 3.8, 3.9, 4.0],
                [0.0, 0.2, 0.1, 0.8, 1.0, 0.9, 0.1, 0.3, 0.2],
            ],
            index=genes,
            columns=[sample for samples in conditions.values() for sample in samples],
        )
        pairs = [("A", "B"), ("A", "C"), ("B", "C")]
        result = pd.DataFrame({"geneid": genes})

        _run_posthoc_tukey(
            result,
            matrix,
            genes,
            conditions,
            list(conditions),
            pairs,
            p_adjust_method="BY",
        )

        expected_by_pair = {f"{a}_vs_{b}": [] for a, b in pairs}
        labels = np.repeat(list(conditions), 3)
        sorted_pairs = [("A", "B"), ("A", "C"), ("B", "C")]
        for gene in genes:
            expected = pairwise_tukeyhsd(matrix.loc[gene].to_numpy(), labels)
            for pair, pvalue in zip(sorted_pairs, expected.pvalues):
                expected_by_pair[f"{pair[0]}_vs_{pair[1]}"].append(float(pvalue))

        flattened = np.concatenate([
            np.asarray(expected_by_pair[key]) for key in expected_by_pair
        ])
        expected_padj, _ = adjust_pvalues(flattened, method="BY")
        for pair_index, pair_key in enumerate(expected_by_pair):
            np.testing.assert_allclose(
                result[f"{pair_key}_pvalue"],
                expected_by_pair[pair_key],
                rtol=1e-10,
                atol=1e-12,
            )
            start = pair_index * len(genes)
            np.testing.assert_allclose(
                result[f"{pair_key}_padj"],
                expected_padj[start:start + len(genes)],
                rtol=1e-10,
                atol=1e-12,
            )


if __name__ == "__main__":
    unittest.main()
