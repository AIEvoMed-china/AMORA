import unittest

import numpy as np

from Connect.function.featurewise_linear_model import (
    estimate_empirical_bayes_prior,
    fit_featurewise_ols,
    moderate_featurewise_statistics,
)


class FeaturewiseLinearModelTests(unittest.TestCase):
    def setUp(self):
        self.design = np.column_stack([
            np.ones(6, dtype=float),
            np.array([0, 0, 0, 1, 1, 1], dtype=float),
        ])

    def test_complete_feature_matches_closed_form_legacy_fit(self):
        expression = np.array([[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]])
        result = fit_featurewise_ols(expression, self.design, 1)

        legacy_beta = (
            np.linalg.inv(self.design.T @ self.design)
            @ self.design.T
            @ expression[0]
        )
        self.assertTrue(result.estimable[0])
        self.assertEqual(result.status[0], "estimable")
        self.assertAlmostEqual(result.coefficients[0], legacy_beta[1], places=12)
        self.assertAlmostEqual(result.coefficients[0], 3.0, places=12)
        self.assertEqual(result.observation_counts[0], 6)
        self.assertEqual(result.residual_df[0], 4)
        self.assertAlmostEqual(
            result.coefficient_unscaled_se[0], np.sqrt(2.0 / 3.0), places=12
        )

    def test_partial_nan_feature_uses_only_its_finite_observations(self):
        expression = np.array([[1.0, np.nan, 3.0, 4.0, 5.0, np.nan]])
        result = fit_featurewise_ols(expression, self.design, 1)

        self.assertTrue(result.estimable[0])
        self.assertEqual(result.observation_counts[0], 4)
        self.assertEqual(result.residual_df[0], 2)
        self.assertAlmostEqual(result.coefficients[0], 2.5, places=12)
        self.assertAlmostEqual(result.coefficient_unscaled_se[0], 1.0, places=12)
        self.assertAlmostEqual(result.base_means[0], 3.25, places=12)

    def test_nan_pattern_that_removes_one_group_is_not_estimable(self):
        expression = np.array([[1.0, 2.0, 3.0, np.nan, np.nan, np.nan]])
        result = fit_featurewise_ols(expression, self.design, 1)

        self.assertFalse(result.estimable[0])
        self.assertEqual(result.status[0], "rank_deficient_after_nan_filter")
        self.assertTrue(np.isnan(result.coefficients[0]))
        self.assertEqual(result.observation_counts[0], 3)

    def test_saturated_feature_keeps_effect_for_prior_only_moderation(self):
        expression = np.array([[1.0, np.nan, np.nan, 4.0, np.nan, np.nan]])
        fit = fit_featurewise_ols(expression, self.design, 1)

        self.assertTrue(fit.estimable[0])
        self.assertEqual(fit.status[0], "estimable_prior_only")
        self.assertEqual(fit.observation_counts[0], 2)
        self.assertEqual(fit.residual_df[0], 0)
        self.assertAlmostEqual(fit.coefficients[0], 3.0, places=12)
        self.assertAlmostEqual(fit.coefficient_unscaled_se[0], np.sqrt(2.0), places=12)
        self.assertTrue(np.isnan(fit.residual_variances[0]))

        moderated = moderate_featurewise_statistics(
            fit.coefficients,
            fit.residual_variances,
            fit.residual_df,
            fit.coefficient_unscaled_se,
            prior_df=4.0,
            prior_variance=2.0,
        )
        self.assertAlmostEqual(moderated.posterior_variances[0], 2.0, places=12)
        self.assertAlmostEqual(moderated.standard_errors[0], 2.0, places=12)
        self.assertAlmostEqual(moderated.statistics[0], 1.5, places=12)
        self.assertEqual(moderated.total_df[0], 4.0)
        self.assertGreater(moderated.pvalues[0], 0.0)
        self.assertLessEqual(moderated.pvalues[0], 1.0)

    def test_excluded_row_preserves_upstream_sentinel_policy(self):
        expression = np.array([
            [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
            [2.0, 3.0, 4.0, 6.0, 7.0, 8.0],
        ])
        result = fit_featurewise_ols(
            expression,
            self.design,
            1,
            excluded_rows=np.array([True, False]),
        )

        self.assertEqual(result.status[0], "excluded_by_missing_sentinel_policy")
        self.assertFalse(result.estimable[0])
        self.assertTrue(result.estimable[1])

    def test_feature_specific_df_flows_into_moderated_statistics(self):
        expression = np.array([
            [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
            [1.0, np.nan, 3.0, 4.0, 5.0, np.nan],
            [2.0, 2.1, 1.9, 2.2, 2.3, 2.1],
        ])
        fit = fit_featurewise_ols(expression, self.design, 1)
        prior_df, prior_variance = estimate_empirical_bayes_prior(
            fit.residual_variances, fit.residual_df
        )
        moderated = moderate_featurewise_statistics(
            fit.coefficients,
            fit.residual_variances,
            fit.residual_df,
            fit.coefficient_unscaled_se,
            prior_df=prior_df,
            prior_variance=prior_variance,
        )

        self.assertEqual(fit.residual_df.tolist(), [4, 2, 4])
        self.assertTrue(np.isfinite(moderated.standard_errors).all())
        self.assertTrue(((moderated.pvalues > 0) & (moderated.pvalues <= 1)).all())


if __name__ == "__main__":
    unittest.main()
