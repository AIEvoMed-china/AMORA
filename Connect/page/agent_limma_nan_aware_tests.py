import json
import os
import tempfile
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pandas as pd
from PyQt5.QtWidgets import QApplication

from Connect.page.MainWindow import GeneDiseaseApp


class AgentLimmaNanAwareTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    def test_agent_limma_uses_shared_featurewise_missing_value_core(self):
        frame = pd.DataFrame({
            "GeneID": [
                "complete",
                "partial_nan",
                "noisy_complete",
                "another_complete",
                "saturated",
                "rank_deficient",
            ],
            "c1": [1.0, 1.0, 2.0, 5.0, 1.0, 1.0],
            "c2": [2.0, np.nan, 2.2, 4.0, np.nan, 2.0],
            "c3": [3.0, 3.0, 1.9, 6.0, np.nan, 3.0],
            "t1": [4.0, 4.0, 2.4, 6.0, 4.0, np.nan],
            "t2": [5.0, 5.0, 2.1, 7.0, np.nan, np.nan],
            "t3": [6.0, np.nan, 2.6, 7.0, np.nan, np.nan],
        })

        with tempfile.TemporaryDirectory() as temp_dir:
            input_path = os.path.join(temp_dir, "normalized_expression.csv")
            output_dir = os.path.join(temp_dir, "agent_output")
            os.makedirs(output_dir, exist_ok=True)
            frame.to_csv(input_path, index=False)

            outcome = self.window._ai_tool_run_pvalue_analysis(
                {
                    "file_path": input_path,
                    "gene_col": "GeneID",
                    "conditions": {
                        "control": ["c1", "c2", "c3"],
                        "treated": ["t1", "t2", "t3"],
                    },
                    "control_group": "control",
                    "test_group": "treated",
                    "test_method": "limma",
                    "data_scale": "log2",
                    "is_log2": True,
                    "write_xlsx": False,
                },
                {"task_dir": output_dir},
                lambda _message: None,
            )

            result_path = next(
                path for path in outcome["files"]
                if path.endswith("pvalue_result.csv")
            )
            parameters_path = next(
                path for path in outcome["files"]
                if path.endswith("pvalue_parameters.json")
            )
            result = pd.read_csv(result_path).set_index("gene_id")

            self.assertTrue(
                {"gene_name", "pvalue", "padj", "log2fc"}
                .issubset(result.columns)
            )
            self.assertFalse({
                "n_observations", "residual_df", "fit_status",
                "missing_value_policy", "log2fc_raw", "log2fc_shrunk",
                "lfc_shrinkage_method", "lfc_shrinkage_status",
            } & set(result.columns))
            self.assertNotIn("shrink", result.columns)
            self.assertTrue(any(
                "_normalized" in str(column) for column in result.columns
            ))
            self.assertAlmostEqual(float(result.loc["partial_nan", "log2fc"]), 2.5)
            self.assertAlmostEqual(float(result.loc["saturated", "log2fc"]), 3.0)
            self.assertTrue(np.isfinite(float(result.loc["saturated", "pvalue"])))
            self.assertTrue(pd.isna(result.loc["rank_deficient", "log2fc"]))

            with open(parameters_path, "r", encoding="utf-8") as handle:
                parameters = json.load(handle)
            self.assertEqual(
                parameters["missing_value_policy"],
                "featurewise_finite_observations",
            )
            self.assertFalse(parameters["missing_value_imputation"])
            self.assertEqual(parameters["fit_status_counts"]["estimable_prior_only"], 1)
            self.assertEqual(
                parameters["fit_status_counts"]["rank_deficient_after_nan_filter"],
                1,
            )


if __name__ == "__main__":
    unittest.main()
