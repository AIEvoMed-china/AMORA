import json
import os
import tempfile
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pandas as pd
from PyQt5.QtWidgets import QApplication, QMessageBox

from Connect.agent.schemas import get_tool_schema
from Connect.page.MainWindow import GeneDiseaseApp, PValueCalculationWorker


def _normalized_expression():
    return pd.DataFrame(
        {
            "GeneID": ["g1", "g2", "g3", "g4", "g5", "g6"],
            "c1": [2.0, 4.0, 1.0, 3.0, 5.0, 1.5],
            "c2": [2.2, 3.5, 1.1, 3.4, 4.8, 1.8],
            "c3": [1.8, 4.5, 0.9, 2.6, 5.2, 1.2],
            "t1": [4.5, 3.0, 1.4, 4.0, 5.3, 2.8],
            "t2": [4.8, 5.0, 1.3, 3.7, 4.7, 3.2],
            "t3": [4.2, 2.5, 1.5, 4.3, 5.0, 2.5],
        }
    )


def _run_worker(method):
    worker = PValueCalculationWorker(
        _normalized_expression(),
        {"control": ["c1", "c2", "c3"], "treated": ["t1", "t2", "t3"]},
        ["condition", "treated", "control"],
        is_log2_scale=True,
        test_method="limma",
        lfc_shrinkage=method,
    )
    errors = []
    worker.error_signal.connect(errors.append)
    result = worker.run()
    if errors:
        raise AssertionError(errors[-1])
    return result.sort_index()


class LimmaPredFCmIntegrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def test_worker_shrinks_effects_without_changing_inference(self):
        raw = _run_worker("none")
        shrunk = _run_worker("limma_predfcm_style")

        for column in ("stat", "pvalue", "padj", "lfcSE"):
            np.testing.assert_allclose(
                pd.to_numeric(raw[column]),
                pd.to_numeric(shrunk[column]),
                rtol=0,
                atol=0,
                equal_nan=True,
            )
        np.testing.assert_allclose(
            pd.to_numeric(raw["log2fc"]),
            pd.to_numeric(shrunk["log2fc_raw"]),
            rtol=0,
            atol=0,
            equal_nan=True,
        )
        np.testing.assert_allclose(
            pd.to_numeric(shrunk["log2fc"]),
            pd.to_numeric(shrunk["log2fc_shrunk"]),
            rtol=0,
            atol=0,
            equal_nan=True,
        )
        self.assertTrue(
            (
                np.abs(pd.to_numeric(shrunk["log2fc_shrunk"]))
                <= np.abs(pd.to_numeric(shrunk["log2fc_raw"])) + 1e-15
            ).all()
        )
        self.assertTrue(
            (
                np.abs(pd.to_numeric(shrunk["log2fc_shrunk"]))
                < np.abs(pd.to_numeric(shrunk["log2fc_raw"]))
            ).any()
        )
        self.assertEqual(
            set(shrunk["lfc_shrinkage_method"]), {"limma_predfcm_style"}
        )
        self.assertEqual(set(shrunk["lfc_shrinkage_status"]), {"applied"})
        self.assertEqual(
            set(shrunk["pvalue_source"]),
            {"limma-style moderated t-test using unshrunk OLS coefficient"},
        )

    def test_compact_export_marks_failure_and_falls_back_to_raw_effect(self):
        full = pd.DataFrame({
            "gene_name": ["A", "B", "C"],
            "gene_id": ["a", "b", "c"],
            "pvalue": [0.01, 0.02, np.nan],
            "padj": [0.03, 0.04, np.nan],
            "log2fc": [0.8, 0.2, np.nan],
            "log2fc_raw": [1.0, 2.0, np.nan],
            "log2fc_shrunk": [0.8, 0.2, np.nan],
            "lfc_shrinkage_requested": [
                "limma_predfcm_style", "limma_predfcm_style",
                "limma_predfcm_style",
            ],
            "lfc_shrinkage_status": ["applied", "not_converged", "not_estimable"],
            "s1_original": [10, 20, 0],
            "s1_normalized": [1.0, 2.0, 0.0],
        })

        compact = GeneDiseaseApp._compact_pvalue_result_export(full)

        self.assertEqual(
            list(compact.columns),
            [
                "gene_name", "gene_id", "pvalue", "padj", "log2fc",
                "shrink", "s1_original", "s1_normalized",
            ],
        )
        self.assertAlmostEqual(float(compact.loc[0, "log2fc"]), 0.8)
        self.assertAlmostEqual(float(compact.loc[1, "log2fc"]), 2.0)
        self.assertTrue(bool(compact.loc[0, "shrink"]))
        self.assertFalse(bool(compact.loc[1, "shrink"]))
        self.assertTrue(pd.isna(compact.loc[2, "shrink"]))
        self.assertFalse(any(
            "shrinkage" in str(column) for column in compact.columns
        ))

    def test_gui_warns_once_for_actual_shrinkage_failures(self):
        window = GeneDiseaseApp()
        try:
            full = pd.DataFrame({
                "log2fc": [0.8, 2.0, np.nan],
                "log2fc_raw": [1.0, 2.0, np.nan],
                "log2fc_shrunk": [0.8, np.nan, np.nan],
                "lfc_shrinkage_requested": [
                    "limma_predfcm_style", "limma_predfcm_style",
                    "limma_predfcm_style",
                ],
                "lfc_shrinkage_status": [
                    "applied", "prior_estimation_failed", "not_estimable",
                ],
            })
            summary = window._queue_pvalue_shrinkage_failure_warning(full)
            self.assertEqual(summary["success_count"], 1)
            self.assertEqual(summary["failure_count"], 1)
            self.assertEqual(summary["not_estimable_count"], 1)

            with patch.object(QMessageBox, "warning") as warning:
                self.assertTrue(
                    window._show_pending_pvalue_shrinkage_failure_warning()
                )
                self.assertFalse(
                    window._show_pending_pvalue_shrinkage_failure_warning()
                )
            warning.assert_called_once()
            self.assertIn("1", warning.call_args.args[2])
            self.assertIn("log2fc", warning.call_args.args[2])
        finally:
            window.close()

    def test_gui_control_is_limma_only_and_defaults_off(self):
        window = GeneDiseaseApp()
        try:
            self.assertFalse(window.limma_lfc_shrinkage_checkbox.isChecked())
            window.two_group_test_combo.setCurrentIndex(1)
            self.assertTrue(window.limma_lfc_shrinkage_widget.isHidden())
            window.two_group_test_combo.setCurrentIndex(2)
            self.assertFalse(window.limma_lfc_shrinkage_widget.isHidden())
            self.assertTrue(window.deseq2_lfc_shrinkage_widget.isHidden())
        finally:
            window.close()

    def test_agent_schema_and_run_support_limma_predfcm(self):
        schema = get_tool_schema("run_pvalue_analysis")["inputSchema"]["properties"]
        self.assertIn(
            "limma_predfcm_style", schema["lfc_shrinkage"]["enum"]
        )
        window = GeneDiseaseApp()
        try:
            with tempfile.TemporaryDirectory() as temp_dir:
                input_path = os.path.join(temp_dir, "normalized.csv")
                output_dir = os.path.join(temp_dir, "output")
                os.makedirs(output_dir, exist_ok=True)
                _normalized_expression().to_csv(input_path, index=False)
                outcome = window._ai_tool_run_pvalue_analysis(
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
                        "lfc_shrinkage": "limma_predfcm_style",
                        "write_xlsx": False,
                        "run_pca": False,
                    },
                    {"task_dir": output_dir},
                    lambda _message: None,
                )
                result_path = next(
                    path for path in outcome["files"]
                    if path.endswith("pvalue_result.csv")
                )
                params_path = next(
                    path for path in outcome["files"]
                    if path.endswith("pvalue_parameters.json")
                )
                result = pd.read_csv(result_path)
                with open(params_path, "r", encoding="utf-8") as handle:
                    params = json.load(handle)

                self.assertEqual(
                    set(result["shrink"].dropna()),
                    {True},
                )
                self.assertFalse({
                    "log2fc_raw", "log2fc_shrunk", "lfc_shrinkage_method",
                    "lfc_shrinkage_status", "lfc_shrinkage_factor",
                } & set(result.columns))
                self.assertTrue(any(
                    "_normalized" in str(column) for column in result.columns
                ))
                self.assertEqual(
                    params["lfc_shrinkage_requested"], "limma_predfcm_style"
                )
                self.assertEqual(
                    params["lfc_shrinkage_method"], "limma_predfcm_style"
                )
                self.assertFalse(params["lfc_shrinkage_adapt"])
                self.assertEqual(params["lfc_shrinkage_failure_count"], 0)
                self.assertEqual(params["lfc_shrinkage_success_count"], len(result))
                self.assertIn(
                    "moderated t", params["lfc_shrinkage_inference_policy"]
                )
        finally:
            window.close()

    def test_agent_mentions_shrinkage_failure_in_message_log_and_report(self):
        window = GeneDiseaseApp()
        try:
            with tempfile.TemporaryDirectory() as temp_dir:
                input_path = os.path.join(temp_dir, "normalized.csv")
                _normalized_expression().to_csv(input_path, index=False)
                log_lines = []
                simulated_summary = {
                    "requested": True,
                    "success_count": 3,
                    "failure_count": 2,
                    "not_estimable_count": 1,
                }
                with patch.object(
                    window,
                    "_pvalue_export_shrink_summary",
                    return_value=simulated_summary,
                ):
                    outcome = window._ai_tool_run_pvalue_analysis(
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
                            "lfc_shrinkage": "limma_predfcm_style",
                            "write_xlsx": False,
                            "run_pca": False,
                        },
                        {"task_dir": temp_dir},
                        log_lines.append,
                    )

                self.assertIn("failed for 2", outcome["message"])
                self.assertTrue(any("failed for 2" in line for line in log_lines))
                report_lines = window._ai_report_method_lines(
                    outcome["files"],
                    [],
                    prefer_cn=True,
                )
                self.assertTrue(any("2 个可估计特征收缩失败" in line for line in report_lines))
        finally:
            window.close()


if __name__ == "__main__":
    unittest.main()
