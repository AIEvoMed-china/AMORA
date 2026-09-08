import json
import os
import tempfile
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pandas as pd
from PyQt5.QtWidgets import QApplication
from scipy.stats import combine_pvalues

from Connect.page.MainWindow import GeneDiseaseApp


class AgentFisherCombinationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    def test_explicit_fisher_request_forces_deterministic_gui_plan(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            first_path = os.path.join(temp_dir, "gse31210.csv")
            second_path = os.path.join(temp_dir, "cptac_trans.csv")
            pd.DataFrame({
                "gene_name": ["G1", "G2"],
                "pvalue": [0.01, 0.20],
                "log2fc": [1.0, -0.5],
            }).to_csv(first_path, index=False)
            pd.DataFrame({
                "gene_name": ["G1", "G2"],
                "pvalue": [0.02, 0.30],
                "log2fc": [0.8, 0.4],
            }).to_csv(second_path, index=False)
            self.window.ai_agent_file_paths = [first_path, second_path]
            request = (
                "本次任务只允许执行一个分析工具：\n"
                "combine_differential_pvalues\n\n"
                "禁止调用：\n"
                "integrate_multiomics_results\nrun_pvalue_analysis\n"
                "请对以下两份已经完成的基因差异分析结果进行Fisher原始P值合并：\n"
                f"{first_path}\n{second_path}\n\n"
                "dataset_labels=[\"GSE31210_count\",\"CPTAC_trans\"]\n"
                "gene_col=\"gene_name\"\npvalue_col=\"pvalue\"\n"
                "effect_col=\"log2fc\"\np_adjust_method=\"BH\"\n"
                "require_all=true\nmin_valid_results=2\n"
                "fdr_threshold=0.05\nwrite_xlsx=true\n"
                "完成Fisher合并后立即停止，不运行富集分析和绘图。"
            )

            plan = self.window._build_ai_auto_analysis_plan(request)
            tools = [step["tool"] for step in plan["steps"]]
            self.assertEqual(tools, [
                "understand_user_request", "combine_differential_pvalues",
            ])
            fisher_args = plan["steps"][1]["args"]
            self.assertEqual(fisher_args["file_paths"], "SELECTED_SOURCES")
            self.assertEqual(fisher_args["dataset_labels"], [
                "GSE31210_count", "CPTAC_trans",
            ])
            self.assertEqual(fisher_args["gene_col"], "gene_name")
            self.assertEqual(fisher_args["pvalue_col"], "pvalue")
            self.assertEqual(fisher_args["effect_col"], "log2fc")
            self.assertEqual(fisher_args["p_adjust_method"], "BH")
            self.assertTrue(fisher_args["require_all"])
            self.assertEqual(fisher_args["min_valid_results"], 2)
            self.assertEqual(fisher_args["fdr_threshold"], 0.05)
            self.assertTrue(fisher_args["write_xlsx"])
            self.assertFalse(
                self.window._ai_request_wants_multiomics_integration(request)
            )

            wrong_model_plan = {
                "steps": [{
                    "tool": "integrate_multiomics_results",
                    "args": {"file_path": "ATTACHED_FILE"},
                }]
            }
            normalized = self.window._normalize_ai_agent_plan_for_request(
                wrong_model_plan, request
            )
            self.assertEqual(
                [step["tool"] for step in normalized["steps"]],
                ["understand_user_request", "combine_differential_pvalues"],
            )

    def test_combines_completed_result_tables_and_writes_audit_outputs(self):
        cohort_a = pd.DataFrame({
            "GeneID": ["g1", "g2", "g3"],
            "P.Value": [0.01, 0.20, 0.50],
            "logFC": [1.2, -0.8, 0.1],
        })
        cohort_b = pd.DataFrame({
            "gene_id": ["g1", "g2", "g4"],
            "pvalue": [0.02, 0.30, 0.04],
            "log2FoldChange": [0.7, 0.4, -1.1],
        })

        with tempfile.TemporaryDirectory() as temp_dir:
            first_path = os.path.join(temp_dir, "cohort_a.csv")
            second_path = os.path.join(temp_dir, "cohort_b.csv")
            output_dir = os.path.join(temp_dir, "agent_output")
            os.makedirs(output_dir, exist_ok=True)
            cohort_a.to_csv(first_path, index=False)
            cohort_b.to_csv(second_path, index=False)

            outcome = self.window._ai_tool_combine_differential_pvalues(
                {
                    "file_paths": [first_path, second_path],
                    "dataset_labels": ["A", "B"],
                    "p_adjust_method": "BH",
                    "require_all": True,
                    "fdr_threshold": 0.05,
                    "write_xlsx": False,
                },
                {"task_dir": output_dir},
                lambda _message: None,
            )

            all_path = outcome["state_updates"]["last_fisher_all_result"]
            complete_path = outcome["state_updates"]["last_fisher_result"]
            significant_path = outcome["state_updates"]["last_fisher_significant_result"]
            parameters_path = next(
                path for path in outcome["files"] if path.endswith("fisher_parameters.json")
            )
            audit_path = next(
                path for path in outcome["files"] if path.endswith("fisher_input_audit.csv")
            )

            combined = pd.read_csv(all_path).set_index("geneid")
            complete = pd.read_csv(complete_path).set_index("geneid")
            significant = pd.read_csv(significant_path)
            audit = pd.read_csv(audit_path)

            expected_g1 = combine_pvalues([0.01, 0.02], method="fisher").pvalue
            self.assertAlmostEqual(float(combined.loc["g1", "fisher_pvalue"]), expected_g1)
            self.assertEqual(combined.loc["g1", "direction_consistency"], "concordant_up")
            self.assertEqual(combined.loc["g2", "direction_consistency"], "discordant")
            self.assertEqual(combined.loc["g3", "combine_status"], "missing_pvalue")
            self.assertEqual(combined.loc["g4", "combine_status"], "missing_pvalue")
            self.assertEqual(set(complete.index), {"g1", "g2"})
            self.assertEqual(significant["geneid"].tolist(), ["g1"])
            self.assertEqual(audit["pvalue_col"].tolist(), ["P.Value", "pvalue"])
            self.assertEqual(outcome["state_updates"]["last_pvalue_result"], complete_path)

            with open(parameters_path, "r", encoding="utf-8") as handle:
                parameters = json.load(handle)
            self.assertEqual(parameters["dataset_count"], 2)
            self.assertTrue(parameters["effect_summary_included"])
            self.assertIn("raw/nominal", parameters["pvalue_requirement"])
            self.assertIn("independent", parameters["independence_assumption"])

    def test_partial_mode_never_combines_a_single_available_pvalue(self):
        first = pd.DataFrame({"gene": ["g1", "g2"], "pvalue": [0.01, 0.20]})
        second = pd.DataFrame({"gene": ["g1"], "pvalue": [0.03]})

        with tempfile.TemporaryDirectory() as temp_dir:
            first_path = os.path.join(temp_dir, "one.csv")
            second_path = os.path.join(temp_dir, "two.csv")
            output_dir = os.path.join(temp_dir, "output")
            os.makedirs(output_dir, exist_ok=True)
            first.to_csv(first_path, index=False)
            second.to_csv(second_path, index=False)

            outcome = self.window._ai_tool_combine_differential_pvalues(
                {
                    "file_paths": [first_path, second_path],
                    "require_all": False,
                    "min_valid_results": 2,
                    "write_xlsx": False,
                },
                {"task_dir": output_dir},
                lambda _message: None,
            )
            combined = pd.read_csv(
                outcome["state_updates"]["last_fisher_all_result"]
            ).set_index("geneid")
            self.assertEqual(combined.loc["g2", "combine_status"], "insufficient_pvalues")
            self.assertTrue(np.isnan(float(combined.loc["g2", "fisher_pvalue"])))
            self.assertTrue(np.isnan(float(combined.loc["g2", "fisher_padj"])))

    def test_rejects_adjusted_pvalue_as_fisher_input(self):
        first = pd.DataFrame({"geneid": ["g1", "g2"], "padj": [0.01, 0.20]})
        second = pd.DataFrame({"geneid": ["g1", "g2"], "pvalue": [0.02, 0.30]})

        with tempfile.TemporaryDirectory() as temp_dir:
            first_path = os.path.join(temp_dir, "adjusted_only.csv")
            second_path = os.path.join(temp_dir, "raw.csv")
            output_dir = os.path.join(temp_dir, "output")
            os.makedirs(output_dir, exist_ok=True)
            first.to_csv(first_path, index=False)
            second.to_csv(second_path, index=False)

            with self.assertRaisesRegex(ValueError, "raw/nominal p-value"):
                self.window._ai_tool_combine_differential_pvalues(
                    {
                        "file_paths": [first_path, second_path],
                        "write_xlsx": False,
                    },
                    {"task_dir": output_dir},
                    lambda _message: None,
                )


if __name__ == "__main__":
    unittest.main()
