import json
import os
import tempfile
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pandas as pd
from PyQt5.QtWidgets import QApplication

from Connect.agent.schemas import AGENT_TOOL_SCHEMAS
from Connect.page.MainWindow import GeneDiseaseApp


class AgentPCAWorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    @staticmethod
    def _matrix(prefix, scale=1.0):
        return pd.DataFrame({
            "gene_name": [f"G{i}" for i in range(1, 9)],
            f"{prefix}N1": [scale * value for value in (1, 2, 3, 4, 5, 6, 7, 8)],
            f"{prefix}N2": [scale * value for value in (2, 1, 4, 3, 6, 5, 8, 7)],
            f"{prefix}T1": [scale * value for value in (8, 7, 6, 5, 4, 3, 2, 1)],
            f"{prefix}T2": [scale * value for value in (7, 8, 5, 6, 3, 4, 1, 2)],
        })

    def test_schema_exposes_automatic_and_joint_pca(self):
        properties = AGENT_TOOL_SCHEMAS["run_pvalue_analysis"]["inputSchema"]["properties"]
        self.assertTrue(properties["run_pca"]["default"])
        self.assertTrue(properties["pca_required"]["default"])
        self.assertIn("run_joint_pca_analysis", AGENT_TOOL_SCHEMAS)

    def test_run_pvalue_analysis_automatically_generates_pca_bundle(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            input_path = os.path.join(temp_dir, "expression.csv")
            output_dir = os.path.join(temp_dir, "output")
            os.makedirs(output_dir, exist_ok=True)
            frame = self._matrix("")
            frame.to_csv(input_path, index=False)
            outcome = self.window._ai_tool_run_pvalue_analysis(
                {
                    "file_path": input_path,
                    "gene_col": "gene_name",
                    "conditions": {
                        "normal": ["N1", "N2"],
                        "tumor": ["T1", "T2"],
                    },
                    "control_group": "normal",
                    "test_group": "tumor",
                    "test_method": "limma",
                    "data_scale": "log2",
                    "is_log2": True,
                    "write_xlsx": False,
                },
                {"task_dir": output_dir},
                lambda _message: None,
            )
            basenames = {os.path.basename(path) for path in outcome["files"]}
            for expected in (
                "pvalue_result.csv",
                "pca_plot_data.csv",
                "pca_sample_metadata.csv",
                "pca_sample_qc.csv",
                "pca_features_used.csv",
                "pca_analysis_audit.json",
                "pca.png",
                "pca.pdf",
                "pca.svg",
            ):
                self.assertIn(expected, basenames)
            self.assertIn("completed", outcome["message"])
            scores = pd.read_csv(os.path.join(output_dir, "pca_plot_data.csv"))
            self.assertEqual(4, len(scores))
            self.assertEqual({"normal", "tumor"}, set(scores["group"]))

    def test_joint_pca_tool_generates_one_dataset_group_plot(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            first_path = os.path.join(temp_dir, "first.csv")
            second_path = os.path.join(temp_dir, "second.csv")
            output_dir = os.path.join(temp_dir, "output")
            os.makedirs(output_dir, exist_ok=True)
            self._matrix("A_").to_csv(first_path, index=False)
            self._matrix("B_", scale=10.0).to_csv(second_path, index=False)
            outcome = self.window._ai_tool_run_joint_pca_analysis(
                {
                    "dataset_definitions": [
                        {
                            "dataset_label": "A",
                            "file_path": first_path,
                            "gene_col": "gene_name",
                            "conditions": {
                                "normal": ["A_N1", "A_N2"],
                                "tumor": ["A_T1", "A_T2"],
                            },
                            "data_scale": "normalized_log2",
                            "omics_type": "transcriptome",
                        },
                        {
                            "dataset_label": "B",
                            "file_path": second_path,
                            "gene_col": "gene_name",
                            "conditions": {
                                "normal": ["B_N1", "B_N2"],
                                "tumor": ["B_T1", "B_T2"],
                            },
                            "data_scale": "normalized_log2",
                            "omics_type": "transcriptome",
                        },
                    ],
                    "export_formats": ["png", "pdf", "svg"],
                },
                {"task_dir": output_dir},
                lambda _message: None,
            )
            basenames = {os.path.basename(path) for path in outcome["files"]}
            for expected in (
                "joint_pca_plot_data.csv",
                "joint_pca_common_features.csv",
                "joint_pca_sample_metadata.csv",
                "joint_pca_sample_qc.csv",
                "joint_pca_analysis_audit.json",
                "pca.png",
                "pca.pdf",
                "pca.svg",
            ):
                self.assertIn(expected, basenames)
            scores = pd.read_csv(os.path.join(output_dir, "joint_pca_plot_data.csv"))
            self.assertEqual(8, len(scores))
            self.assertEqual(
                {"A | normal", "A | tumor", "B | normal", "B | tumor"},
                set(scores["group"]),
            )
            with open(os.path.join(output_dir, "joint_pca_analysis_audit.json"), encoding="utf-8") as handle:
                audit = json.load(handle)
            self.assertEqual("joint_pca_one_coordinate_system", audit["analysis"])
            self.assertEqual(8, audit["common_feature_count"])

    def test_multi_group_differential_analysis_uses_one_pca_for_all_groups(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            input_path = os.path.join(temp_dir, "multi_group_expression.csv")
            output_dir = os.path.join(temp_dir, "output")
            os.makedirs(output_dir, exist_ok=True)
            frame = pd.DataFrame({
                "gene_name": [f"G{i}" for i in range(1, 9)],
                "N1": [1, 2, 3, 4, 5, 6, 7, 8],
                "N2": [2, 1, 4, 3, 6, 5, 8, 7],
                "E1": [4, 3, 5, 6, 2, 1, 7, 8],
                "E2": [3, 4, 6, 5, 1, 2, 8, 7],
                "L1": [8, 7, 6, 5, 4, 3, 2, 1],
                "L2": [7, 8, 5, 6, 3, 4, 1, 2],
            })
            frame.to_csv(input_path, index=False)
            outcome = self.window._ai_tool_run_pvalue_analysis(
                {
                    "file_path": input_path,
                    "gene_col": "gene_name",
                    "conditions": {
                        "normal": ["N1", "N2"],
                        "early": ["E1", "E2"],
                        "late": ["L1", "L2"],
                    },
                    "reference_group": "normal",
                    "omnibus_method": "anova",
                    "posthoc_method": "welch",
                    "data_scale": "log2",
                    "is_log2": True,
                    "write_xlsx": False,
                },
                {"task_dir": output_dir},
                lambda _message: None,
            )
            self.assertIn("automatic PCA completed", outcome["message"])
            scores = pd.read_csv(os.path.join(output_dir, "pca_plot_data.csv"))
            self.assertEqual(6, len(scores))
            self.assertEqual({"normal", "early", "late"}, set(scores["group"]))


if __name__ == "__main__":
    unittest.main()
