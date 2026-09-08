import json
import os
import tempfile
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pandas as pd
from PyQt5.QtWidgets import QApplication

from Connect.agent.schemas import AGENT_TOOL_SCHEMAS
from Connect.agent.task_understanding import _classify_user_request
from Connect.page.MainWindow import GeneDiseaseApp


class AgentSameOmicsMetaAnalysisTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    def test_schema_and_request_routing_expose_meta_tool(self):
        schema = AGENT_TOOL_SCHEMAS["meta_analyze_differential_results"]
        properties = schema["inputSchema"]["properties"]
        self.assertIn("random_effect_method", properties)
        self.assertIn("primary_pvalue", properties)
        self.assertIn("omics_type", properties)
        self.assertIn("independence_status", properties)
        self.assertNotIn("fisher", properties["primary_pvalue"]["enum"])

        classified = _classify_user_request(
            "对三份同组学差异结果做随机效应meta-analysis，合并log2FC和lfcSE"
        )
        self.assertEqual(classified["primary_intent"], "same_omics_meta_analysis")
        self.assertEqual(
            classified["recommended_tools"][0],
            "meta_analyze_differential_results",
        )
        self.assertNotIn("integrate_multiomics_results", classified["recommended_tools"])

        conceptual = _classify_user_request("请解释固定效应模型是什么")
        self.assertNotIn(
            "meta_analyze_differential_results", conceptual["recommended_tools"]
        )

    def test_deterministic_plan_routes_same_omics_request_before_fisher_or_multiomics(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            first = os.path.join(temp_dir, "cohort_1.csv")
            second = os.path.join(temp_dir, "cohort_2.csv")
            pd.DataFrame({"gene": ["g1"], "log2fc": [0.4], "se": [0.1]}).to_csv(
                first, index=False
            )
            pd.DataFrame({"gene": ["g1"], "log2fc": [0.6], "se": [0.2]}).to_csv(
                second, index=False
            )
            self.window.ai_agent_file_paths = [first, second]
            plan = self.window._build_ai_auto_analysis_plan(
                "请对两份同组学差异结果做随机效应 meta-analysis，"
                "omics_type=transcriptomics independence_status=confirmed "
                "random_effect_method=PM primary_pvalue=random"
            )
            missing_type_plan = self.window._build_ai_auto_analysis_plan(
                "请对两份同组学差异结果做随机效应 meta-analysis"
            )

        self.assertEqual(
            [step["tool"] for step in plan["steps"]],
            ["understand_user_request", "meta_analyze_differential_results"],
        )
        meta_args = plan["steps"][1]["args"]
        self.assertEqual(meta_args["file_paths"], "SELECTED_SOURCES")
        self.assertEqual(meta_args["random_effect_method"], "PM")
        self.assertEqual(meta_args["primary_pvalue"], "random")
        self.assertEqual(meta_args["omics_type"], "transcriptomics")
        self.assertEqual(meta_args["independence_status"], "confirmed")
        self.assertIn(
            "meta_evidence_graded.csv", plan["steps"][1]["expected_outputs"]
        )
        self.assertEqual(
            [step["tool"] for step in missing_type_plan["steps"]],
            ["understand_user_request"],
        )
        self.assertTrue(missing_type_plan["unfulfilled_requirements"])

    def test_meta_tool_combines_effects_and_writes_audited_outputs(self):
        study_a = pd.DataFrame({
            "GeneID": ["g1", "g2", "g3"],
            "log2FoldChange": [0.8, -0.5, 0.2],
            "lfcSE": [0.2, 0.25, 0.4],
            "pvalue": [0.001, 0.04, 0.6],
        })
        # B is stored as Control-vs-Disease and is explicitly reversed at import.
        study_b = pd.DataFrame({
            "gene_name": ["g2", "g1", "g4"],
            "logFC": [0.6, -1.0, -0.3],
            "standard_error": [0.3, 0.2, 0.5],
            "P.Value": [0.03, 0.0005, 0.5],
        })

        with tempfile.TemporaryDirectory() as temp_dir:
            path_a = os.path.join(temp_dir, "study_a.csv")
            path_b = os.path.join(temp_dir, "study_b.csv")
            output_dir = os.path.join(temp_dir, "output")
            os.makedirs(output_dir, exist_ok=True)
            study_a.to_csv(path_a, index=False)
            study_b.to_csv(path_b, index=False)

            outcome = self.window._ai_dispatch_agent_tool(
                "meta_analyze_differential_results",
                {
                    "result_definitions": [
                        {
                            "file_path": path_a,
                            "dataset_label": "A",
                            "omics_type": "transcriptomics",
                            "sample_size": 40,
                        },
                        {
                            "file_path": path_b,
                            "dataset_label": "B",
                            "omics_type": "RNA-seq",
                            "sample_size": 60,
                            "effect_multiplier": -1,
                        },
                    ],
                    "effect_metric": "log2fc",
                    "target_contrast": "Disease_vs_Control",
                    "independence_status": "confirmed",
                    "random_effect_method": "PM",
                    "primary_pvalue": "random",
                    "require_all": False,
                    "min_valid_results": 2,
                    "p_adjust_method": "BH",
                    "fdr_threshold": 0.05,
                    "write_xlsx": False,
                },
                {"task_dir": output_dir},
                lambda _message: None,
            )

            combined_path = outcome["state_updates"]["last_meta_all_result"]
            complete_path = outcome["state_updates"]["last_meta_result"]
            evidence_path = outcome["state_updates"]["last_meta_evidence_result"]
            concordant_path = outcome["state_updates"]["last_meta_direction_concordant_result"]
            two_study_path = outcome["state_updates"]["last_meta_two_study_result"]
            parameters_path = next(
                path for path in outcome["files"] if path.endswith("meta_parameters.json")
            )
            combined = pd.read_csv(combined_path).set_index("geneid")
            complete = pd.read_csv(complete_path).set_index("geneid")
            evidence = pd.read_csv(evidence_path).set_index("geneid")
            concordant = pd.read_csv(concordant_path)
            two_study = pd.read_csv(two_study_path).set_index("geneid")

            self.assertEqual(combined.loc["g1", "meta_status"], "ok")
            self.assertEqual(combined.loc["g1", "direction_consistency"], "concordant_up")
            self.assertEqual(combined.loc["g2", "direction_consistency"], "concordant_down")
            self.assertGreater(float(combined.loc["g1", "random_effect"]), 0)
            self.assertLess(float(combined.loc["g2", "random_effect"]), 0)
            self.assertTrue(np.isfinite(float(combined.loc["g1", "i2"])))
            self.assertTrue(np.isfinite(float(combined.loc["g1", "fisher_pvalue"])))
            self.assertTrue(np.isfinite(float(combined.loc["g1", "signed_stouffer_pvalue"])))
            self.assertEqual(combined.loc["g3", "meta_status"], "insufficient_studies")
            self.assertEqual(combined.loc["g4", "meta_status"], "insufficient_studies")
            self.assertEqual(set(complete.index), {"g1", "g2"})
            self.assertEqual(evidence.loc["g1", "evidence_grade"], "limited")
            self.assertTrue(bool(evidence.loc["g1", "two_study_warning"]))
            self.assertFalse(bool(evidence.loc["g1", "high_confidence_eligible"]))
            self.assertTrue(concordant.empty)
            self.assertEqual(set(two_study.index), {"g1", "g2"})
            self.assertEqual(outcome["state_updates"]["last_pvalue_result"], complete_path)

            with open(parameters_path, "r", encoding="utf-8") as handle:
                parameters = json.load(handle)
            self.assertEqual(parameters["random_effect_method"], "PM")
            self.assertEqual(parameters["target_contrast"], "Disease_vs_Control")
            self.assertEqual(parameters["omics_type"], "transcriptomics")
            self.assertEqual(parameters["independence_status"], "confirmed")
            self.assertIn("pre-specified", parameters["model_selection_policy"])
            self.assertIn("limited", parameters["two_study_policy"])
            self.assertIn("independent", parameters["independence_assumption"])
            self.assertIn("does not concatenate", parameters["batch_handling"])

    def test_different_omics_and_overlapping_samples_are_rejected(self):
        frame = pd.DataFrame({
            "geneid": ["g1"], "log2fc": [1.0], "lfcSE": [0.2], "pvalue": [0.01]
        })
        with tempfile.TemporaryDirectory() as temp_dir:
            first = os.path.join(temp_dir, "a.csv")
            second = os.path.join(temp_dir, "b.csv")
            output_dir = os.path.join(temp_dir, "output")
            os.makedirs(output_dir, exist_ok=True)
            frame.to_csv(first, index=False)
            frame.to_csv(second, index=False)

            with self.assertRaisesRegex(ValueError, "different declared omics"):
                self.window._ai_tool_meta_analyze_differential_results(
                    {
                        "result_definitions": [
                            {"file_path": first, "omics_type": "transcriptomics"},
                            {"file_path": second, "omics_type": "proteomics"},
                        ],
                        "write_xlsx": False,
                    },
                    {"task_dir": output_dir},
                    lambda _message: None,
                )

            with self.assertRaisesRegex(ValueError, "independent datasets"):
                self.window._ai_tool_meta_analyze_differential_results(
                    {
                        "file_paths": [first, second],
                        "omics_type": "transcriptomics",
                        "independence_status": "overlapping",
                        "write_xlsx": False,
                    },
                    {"task_dir": output_dir},
                    lambda _message: None,
                )

            with self.assertRaisesRegex(ValueError, "explicit omics_type"):
                self.window._ai_tool_meta_analyze_differential_results(
                    {
                        "file_paths": [first, second],
                        "write_xlsx": False,
                    },
                    {"task_dir": output_dir},
                    lambda _message: None,
                )

    def test_fisher_cannot_be_selected_as_primary_meta_inference(self):
        frame = pd.DataFrame({
            "geneid": ["g1"], "log2fc": [1.0], "lfcSE": [0.2], "pvalue": [0.01]
        })
        with tempfile.TemporaryDirectory() as temp_dir:
            first = os.path.join(temp_dir, "a.csv")
            second = os.path.join(temp_dir, "b.csv")
            output_dir = os.path.join(temp_dir, "output")
            os.makedirs(output_dir, exist_ok=True)
            frame.to_csv(first, index=False)
            frame.to_csv(second, index=False)
            with self.assertRaisesRegex(ValueError, "auxiliary only"):
                self.window._ai_tool_meta_analyze_differential_results(
                    {
                        "file_paths": [first, second],
                        "omics_type": "transcriptomics",
                        "primary_pvalue": "fisher",
                        "write_xlsx": False,
                    },
                    {"task_dir": output_dir},
                    lambda _message: None,
                )

    def test_adjusted_pvalue_is_rejected_for_auxiliary_combination(self):
        frame = pd.DataFrame({
            "geneid": ["g1"], "log2fc": [1.0], "lfcSE": [0.2], "padj": [0.01]
        })
        with tempfile.TemporaryDirectory() as temp_dir:
            first = os.path.join(temp_dir, "a.csv")
            second = os.path.join(temp_dir, "b.csv")
            output_dir = os.path.join(temp_dir, "output")
            os.makedirs(output_dir, exist_ok=True)
            frame.to_csv(first, index=False)
            frame.to_csv(second, index=False)
            with self.assertRaisesRegex(ValueError, "adjusted/FDR"):
                self.window._ai_tool_meta_analyze_differential_results(
                    {
                        "file_paths": [first, second],
                        "omics_type": "transcriptomics",
                        "pvalue_col": "padj",
                        "write_xlsx": False,
                    },
                    {"task_dir": output_dir},
                    lambda _message: None,
                )


if __name__ == "__main__":
    unittest.main()
