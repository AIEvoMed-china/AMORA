import unittest

import numpy as np

from Connect.function.limma_shrinkage import (
    LFC_SHRINKAGE_LIMMA_PREDFCM_STYLE,
    apply_limma_predfcm_shrinkage,
    normalize_limma_lfc_shrinkage,
)


class LimmaPredFCmShrinkageTests(unittest.TestCase):
    def test_method_aliases_are_normalized(self):
        self.assertEqual(normalize_limma_lfc_shrinkage("none"), "none")
        self.assertEqual(
            normalize_limma_lfc_shrinkage("predFCm"),
            LFC_SHRINKAGE_LIMMA_PREDFCM_STYLE,
        )

    def test_closed_form_shrinkage_preserves_sign_and_reduces_magnitude(self):
        coefficients = np.array([2.0, -2.0, 1.0, 0.5])
        posterior_variances = np.array([0.25, 1.0, 0.5, 2.0])
        unscaled = np.ones(4)
        result = apply_limma_predfcm_shrinkage(
            coefficients, posterior_variances, unscaled, np.ones(4, dtype=bool)
        )

        self.assertEqual(result.method, LFC_SHRINKAGE_LIMMA_PREDFCM_STYLE)
        self.assertTrue(result.applied.all())
        self.assertTrue((result.shrinkage_factors > 0).all())
        self.assertTrue((result.shrinkage_factors <= 1).all())
        self.assertTrue(
            np.all(np.abs(result.shrunken_coefficients) <= np.abs(coefficients))
        )
        self.assertTrue(
            np.array_equal(
                np.sign(result.shrunken_coefficients), np.sign(coefficients)
            )
        )

    def test_more_uncertain_effect_is_shrunk_more(self):
        result = apply_limma_predfcm_shrinkage(
            np.array([2.0, 2.0, 2.0]),
            np.array([0.1, 1.0, 4.0]),
            np.ones(3),
            np.ones(3, dtype=bool),
        )
        self.assertGreater(result.shrinkage_factors[0], result.shrinkage_factors[1])
        self.assertGreater(result.shrinkage_factors[1], result.shrinkage_factors[2])

    def test_feature_specific_design_precision_changes_shrinkage(self):
        result = apply_limma_predfcm_shrinkage(
            np.array([1.5, 1.5, 1.5]),
            np.ones(3),
            np.array([0.5, 1.0, 2.0]),
            np.ones(3, dtype=bool),
        )
        self.assertGreater(result.shrinkage_factors[0], result.shrinkage_factors[1])
        self.assertGreater(result.shrinkage_factors[1], result.shrinkage_factors[2])

    def test_insufficient_features_falls_back_with_explicit_status(self):
        result = apply_limma_predfcm_shrinkage(
            np.array([1.0, -1.0]),
            np.ones(2),
            np.ones(2),
            np.ones(2, dtype=bool),
        )
        self.assertEqual(result.requested_method, LFC_SHRINKAGE_LIMMA_PREDFCM_STYLE)
        self.assertEqual(result.method, "none")
        self.assertFalse(result.applied.any())
        np.testing.assert_array_equal(result.shrunken_coefficients, [1.0, -1.0])
        self.assertEqual(
            set(result.status), {"prior_estimation_failed_fallback_raw"}
        )

    def test_non_estimable_feature_remains_nan(self):
        result = apply_limma_predfcm_shrinkage(
            np.array([1.0, 2.0, 3.0, np.nan]),
            np.ones(4),
            np.ones(4),
            np.array([True, True, True, False]),
        )
        self.assertTrue(np.isnan(result.shrunken_coefficients[3]))
        self.assertEqual(result.status[3], "not_estimable")
        self.assertFalse(result.applied[3])


if __name__ == "__main__":
    unittest.main()
