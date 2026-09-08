import unittest

import numpy as np
import pandas as pd

from Connect.function.GetInfo import (
    GetPValue,
    _extract_deseq2_normalized_counts,
)


class _FakeDeseqDataSet:
    def __init__(self, *, obs_names, var_names, layers=None, obs=None):
        self.obs_names = pd.Index(obs_names)
        self.var_names = pd.Index(var_names)
        self.layers = layers or {}
        self.obs = pd.DataFrame(index=self.obs_names) if obs is None else obs


class Deseq2NormalizedExportTests(unittest.TestCase):
    def setUp(self):
        self.counts = pd.DataFrame(
            [[20, 80], [60, 160]],
            index=['gene_a', 'gene_b'],
            columns=['sample_1', 'sample_2'],
        )

    def test_uses_normed_counts_layer_and_restores_analysis_order(self):
        dds = _FakeDeseqDataSet(
            obs_names=['sample_2', 'sample_1'],
            var_names=['gene_b', 'gene_a'],
            layers={
                'normed_counts': np.array([
                    [40.0, 20.0],
                    [30.0, 10.0],
                ])
            },
            obs=pd.DataFrame(
                {'size_factors': [999.0, 999.0]},
                index=['sample_2', 'sample_1'],
            ),
        )

        actual = _extract_deseq2_normalized_counts(dds, self.counts)

        expected = pd.DataFrame(
            [[10.0, 20.0], [30.0, 40.0]],
            index=self.counts.index,
            columns=self.counts.columns,
        )
        pd.testing.assert_frame_equal(actual, expected)

    def test_falls_back_to_obs_size_factors_without_silent_unit_factors(self):
        dds = _FakeDeseqDataSet(
            obs_names=['sample_1', 'sample_2'],
            var_names=['gene_a', 'gene_b'],
            obs=pd.DataFrame(
                {'size_factors': [2.0, 4.0]},
                index=['sample_1', 'sample_2'],
            ),
        )

        actual = _extract_deseq2_normalized_counts(dds, self.counts)

        expected = pd.DataFrame(
            [[10.0, 20.0], [30.0, 40.0]],
            index=self.counts.index,
            columns=self.counts.columns,
        )
        pd.testing.assert_frame_equal(actual, expected)

    def test_missing_normalization_state_raises_instead_of_copying_counts(self):
        dds = _FakeDeseqDataSet(
            obs_names=['sample_1', 'sample_2'],
            var_names=['gene_a', 'gene_b'],
        )

        with self.assertRaisesRegex(RuntimeError, 'cannot be exported safely'):
            _extract_deseq2_normalized_counts(dds, self.counts)

    def test_get_pvalue_exports_fitted_normalized_counts(self):
        rng = np.random.default_rng(20260828)
        samples = [f'control_{i}' for i in range(4)] + [
            f'treated_{i}' for i in range(4)
        ]
        counts = rng.negative_binomial(15, 0.4, size=(10, len(samples)))
        counts[:, 4:] *= 3
        data = pd.DataFrame(
            counts,
            index=[f'gene_{i}' for i in range(len(counts))],
            columns=samples,
        )

        result = GetPValue(
            data,
            conditions={'control': samples[:4], 'treated': samples[4:]},
            contrast=['condition', 'treated', 'control'],
        )

        raw = data.loc[result.index, samples].to_numpy(dtype=float)
        normalized = result[
            [f'{sample}_normalized' for sample in samples]
        ].to_numpy(dtype=float)
        self.assertFalse(np.allclose(normalized, raw))
        self.assertTrue(
            (~np.isclose(normalized, np.round(normalized))).any(),
            'Normalized counts should retain floating-point size-factor scaling.',
        )


if __name__ == '__main__':
    unittest.main()
