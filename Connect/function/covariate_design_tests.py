import unittest

import numpy as np
import pandas as pd

from Connect.function.covariate_design import (
    build_linear_design,
    prepare_covariates,
)
from Connect.function.GetInfo import (
    GetMultiGroupPValue,
    GetPValue,
    _DESEQ2_MODEL_CACHE,
)


class CovariateDesignTests(unittest.TestCase):
    def test_prepare_covariates_aligns_and_standardizes(self):
        metadata = pd.DataFrame({
            'sample': ['s3', 's1', 's4', 's2'],
            'RIN': [9.0, 6.0, 10.0, 7.0],
            'sex': ['F', 'F', 'M', 'M'],
        })
        prepared = prepare_covariates(
            metadata, ['s1', 's2', 's3', 's4'],
            continuous_covariates=['RIN'],
            categorical_covariates=['sex'],
            sample_column='sample',
        )
        self.assertAlmostEqual(float(prepared.metadata['cov_cont_1'].mean()), 0.0)
        self.assertAlmostEqual(float(prepared.metadata['cov_cont_1'].std(ddof=1)), 1.0)
        self.assertEqual(prepared.report['continuous_covariates'], ['RIN'])
        self.assertEqual(prepared.report['categorical_levels']['sex'], ['F', 'M'])

    def test_rank_deficient_group_covariate_is_rejected(self):
        metadata = pd.DataFrame({
            'sample': ['a1', 'a2', 'b1', 'b2'],
            'confounded': ['left', 'left', 'right', 'right'],
        })
        prepared = prepare_covariates(
            metadata, metadata['sample'].tolist(),
            categorical_covariates=['confounded'], sample_column='sample',
        )
        with self.assertRaisesRegex(ValueError, 'rank deficient'):
            build_linear_design(
                prepared, ['A', 'A', 'B', 'B'], reference_group='A'
            )

    def test_covariate_ancova_removes_confounded_group_signal(self):
        rng = np.random.default_rng(42)
        n_per_group = 15
        groups = ['control'] * n_per_group + ['treated'] * n_per_group
        samples = [f's{index}' for index in range(len(groups))]
        age = np.concatenate([
            rng.normal(30, 2, n_per_group),
            rng.normal(60, 2, n_per_group),
        ])
        expression = 0.5 * age + rng.normal(0, 1.0, len(age))
        data = pd.DataFrame([expression], index=['confounded_gene'], columns=samples)
        conditions = {
            'control': samples[:n_per_group],
            'treated': samples[n_per_group:],
        }
        metadata = pd.DataFrame({'sample': samples, 'age': age})

        unadjusted, _ = GetMultiGroupPValue(
            data, conditions, is_log2=True, omnibus_method='anova',
            do_posthoc=False, reference_group='control',
        )
        adjusted, _ = GetMultiGroupPValue(
            data, conditions, is_log2=True, omnibus_method='anova',
            do_posthoc=False, reference_group='control',
            covariate_metadata=metadata,
            continuous_covariates=['age'],
            covariate_sample_column='sample',
        )
        self.assertLess(float(unadjusted.loc[0, 'omnibus_pvalue']), 1e-10)
        self.assertGreater(float(adjusted.loc[0, 'omnibus_pvalue']), 0.05)
        self.assertEqual(adjusted.loc[0, 'analysis_method'], 'ancova')

    def test_pydeseq2_accepts_continuous_covariate_and_keeps_model_lfc(self):
        rng = np.random.default_rng(7)
        n_per_group = 5
        samples = [f'c{i}' for i in range(n_per_group)] + [f't{i}' for i in range(n_per_group)]
        conditions = {
            'control': samples[:n_per_group],
            'treated': samples[n_per_group:],
        }
        rin = rng.normal(8, 0.5, len(samples))
        counts = rng.negative_binomial(10, 0.4, size=(12, len(samples)))
        counts[0, n_per_group:] += 60
        data = pd.DataFrame(counts, index=[f'g{i}' for i in range(12)], columns=samples)
        metadata = pd.DataFrame({'sample': samples, 'RIN': rin})
        result = GetPValue(
            data,
            conditions=conditions,
            contrast=['condition', 'treated', 'control'],
            covariate_metadata=metadata,
            continuous_covariates=['RIN'],
            covariate_sample_column='sample',
        )
        self.assertIn('descriptive_log2_mean_ratio', result.columns)
        self.assertIn('log2FoldChange', result.columns)
        self.assertIn('model_log2fc', result.columns)
        self.assertTrue(np.allclose(result['log2fc'], result['log2FoldChange'], equal_nan=True))
        self.assertTrue(np.allclose(result['model_log2fc'], result['log2FoldChange'], equal_nan=True))
        self.assertTrue(
            (result['log2fc_source'] == 'PyDESeq2 log2FoldChange (Wald GLM coefficient)').all()
        )
        self.assertTrue((result['analysis_method'] == 'pydeseq2_covariate').all())

    def test_pydeseq2_without_covariates_never_uses_mean_ratio_as_log2fc(self):
        rng = np.random.default_rng(19)
        samples = [f'c{i}' for i in range(5)] + [f't{i}' for i in range(5)]
        conditions = {'control': samples[:5], 'treated': samples[5:]}
        counts = rng.negative_binomial(12, 0.42, size=(18, len(samples)))
        counts[0, 5:] += 75
        data = pd.DataFrame(
            counts, index=[f'gene{i}' for i in range(len(counts))], columns=samples
        )
        result = GetPValue(
            data,
            conditions=conditions,
            contrast=['condition', 'treated', 'control'],
        )
        self.assertTrue(np.allclose(result['log2fc'], result['log2FoldChange'], equal_nan=True))
        self.assertTrue(np.allclose(result['model_log2fc'], result['log2FoldChange'], equal_nan=True))
        finite = result[['log2fc', 'descriptive_log2_mean_ratio']].dropna()
        self.assertTrue(
            (finite['log2fc'] - finite['descriptive_log2_mean_ratio']).abs().gt(1e-8).any()
        )

    def test_pydeseq2_joint_multilevel_fit_is_reused_across_contrasts(self):
        rng = np.random.default_rng(2026)
        samples = [
            *[f'c{i}' for i in range(4)],
            *[f'e{i}' for i in range(4)],
            *[f'l{i}' for i in range(4)],
        ]
        conditions = {
            'control': samples[:4],
            'early': samples[4:8],
            'late': samples[8:12],
        }
        counts = rng.negative_binomial(15, 0.45, size=(24, len(samples)))
        counts[0, 4:8] += 30
        counts[1, 8:12] += 70
        data = pd.DataFrame(
            counts,
            index=[f'joint_gene_{index}' for index in range(len(counts))],
            columns=samples,
        )
        _DESEQ2_MODEL_CACHE.clear()
        first = GetPValue(
            data,
            conditions=conditions,
            contrast=['condition', 'early', 'control'],
            model_cache_key='joint-time-test',
        )
        second = GetPValue(
            data,
            conditions=conditions,
            contrast=['condition', 'late', 'control'],
            model_cache_key='joint-time-test',
        )
        self.assertEqual(set(first['deseq2_fit_group_count']), {3})
        self.assertEqual(set(first['deseq2_fit_groups']), {'control|early|late'})
        self.assertEqual(set(first['deseq2_joint_model']), {True})
        self.assertEqual(set(first['deseq2_model_cache_status']), {'miss'})
        self.assertEqual(set(second['deseq2_model_cache_status']), {'hit'})
        self.assertEqual(
            set(first['deseq2_model_fingerprint']),
            set(second['deseq2_model_fingerprint']),
        )


if __name__ == '__main__':
    unittest.main()
