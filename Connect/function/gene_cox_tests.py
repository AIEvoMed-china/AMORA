import unittest

import numpy as np
import pandas as pd

from Connect.function.gene_cox import analyze_gene_cox, meta_analyze_gene_cox


class GeneCoxTests(unittest.TestCase):
    def _data(self, seed=23, n=180):
        rng = np.random.default_rng(seed)
        samples = [f"S{index:03d}" for index in range(n)]
        risk_gene = rng.normal(size=n)
        neutral_gene = rng.normal(size=n)
        age = rng.normal(62, 8, size=n)
        sex = np.where(rng.random(n) > 0.5, "Male", "Female")
        linear_predictor = 0.9 * risk_gene + 0.025 * (age - 62)
        event_time = rng.exponential(scale=np.exp(-linear_predictor) * 500)
        censor_time = rng.exponential(scale=700, size=n)
        observed = np.minimum(event_time, censor_time) + 1.0
        event = (event_time <= censor_time).astype(int)
        expression = pd.DataFrame(
            [risk_gene, neutral_gene, np.ones(n)],
            index=["RISK", "NEUTRAL", "CONSTANT"],
            columns=samples,
        )
        clinical = pd.DataFrame(
            {
                "sample": samples,
                "time": observed,
                "event": event,
                "age": age,
                "sex": sex,
            }
        )
        return expression, clinical

    def test_univariable_and_multivariable_models(self):
        expression, clinical = self._data()
        result, audit = analyze_gene_cox(
            expression,
            clinical,
            sample_col="sample",
            time_col="time",
            event_col="event",
            continuous_covariates=["age"],
            categorical_covariates=["sex"],
            min_samples=30,
            min_events=10,
        )
        risk = result.loc[result["geneid"].eq("RISK")].set_index("model")
        self.assertGreater(risk.loc["univariable", "HR"], 1.5)
        self.assertLess(risk.loc["univariable", "pvalue"], 1e-6)
        self.assertGreater(risk.loc["multivariable", "HR"], 1.5)
        self.assertEqual(
            result.loc[result["geneid"].eq("CONSTANT"), "fit_status"].unique().tolist(),
            ["constant_expression"],
        )
        self.assertEqual(audit["engine"], "statsmodels.duration.PHReg")
        self.assertEqual(audit["categorical_reference_levels"]["sex"], "Female")

    def test_adjustment_is_separate_by_model(self):
        expression, clinical = self._data()
        result, _ = analyze_gene_cox(
            expression.iloc[:2],
            clinical,
            sample_col="sample",
            time_col="time",
            event_col="event",
            models=["univariable", "multivariable"],
            continuous_covariates=["age"],
        )
        self.assertTrue(result.groupby("model")["padj"].apply(lambda x: x.notna().all()).all())

    def test_nullable_numeric_inputs_are_missing_safe(self):
        expression, clinical = self._data(seed=29, n=90)
        expression = expression.astype("Float64")
        expression.iloc[0, 0] = pd.NA
        clinical["time"] = clinical["time"].astype("Float64")
        clinical["age"] = clinical["age"].astype("Float64")
        clinical.loc[0, "time"] = pd.NA
        clinical.loc[1, "age"] = pd.NA
        result, audit = analyze_gene_cox(
            expression.iloc[:2],
            clinical,
            sample_col="sample",
            time_col="time",
            event_col="event",
            continuous_covariates=["age"],
            categorical_covariates=["sex"],
            min_samples=30,
            min_events=5,
        )
        self.assertEqual(len(result), 4)
        self.assertTrue(result["fit_status"].str.startswith("ok").all())
        self.assertEqual(audit["valid_survival_sample_count"], 89)

    def test_meta_analysis_uses_log_hazard_ratios(self):
        first = pd.DataFrame(
            {
                "geneid": ["A", "B"],
                "model": ["univariable", "univariable"],
                "beta_logHR": [0.4, -0.1],
                "SE": [0.12, 0.2],
            }
        )
        second = pd.DataFrame(
            {
                "geneid": ["A", "B"],
                "model": ["univariable", "univariable"],
                "beta_logHR": [0.5, 0.15],
                "SE": [0.14, 0.22],
            }
        )
        meta = meta_analyze_gene_cox({"C1": first, "C2": second})
        row = meta.set_index("geneid").loc["A"]
        self.assertGreater(row["random_HR"], 1.0)
        self.assertEqual(row["direction_consistency"], "concordant_higher_risk")
        self.assertTrue(np.isfinite(row["random_padj"]))

    def test_meta_analysis_skips_nullable_failed_fits(self):
        first = pd.DataFrame({
            "geneid": ["A", "FAILED"],
            "model": ["multivariable", "multivariable"],
            "beta_logHR": pd.Series([0.4, pd.NA], dtype="Float64"),
            "SE": pd.Series([0.12, pd.NA], dtype="Float64"),
        })
        second = pd.DataFrame({
            "geneid": ["A", "FAILED"],
            "model": ["multivariable", "multivariable"],
            "beta_logHR": [0.5, 0.2],
            "SE": [0.14, 0.3],
        })
        meta = meta_analyze_gene_cox({"C1": first, "C2": second})
        self.assertEqual(meta["geneid"].tolist(), ["A"])


if __name__ == "__main__":
    unittest.main()
