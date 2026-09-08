import json
import os
import tempfile
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pandas as pd

from Connect.agent.schemas import AGENT_TOOL_SCHEMAS
from Connect.agent.task_understanding import _classify_user_request
from Connect.page.MainWindow import GeneDiseaseApp


class _FakeExecutor:
    ai_agent_runtime_params = {}

    def _merge_ai_agent_args_with_user_params(self, args):
        return dict(args or {})

    def _resolve_ai_agent_file_arg(self, value, _state):
        return value

    def _normalize_ai_agent_file_list(self, value):
        if isinstance(value, (list, tuple)):
            return [str(item) for item in value]
        return [str(value)] if value else []

    def _read_ai_agent_table(self, path, **_kwargs):
        return pd.read_csv(path, low_memory=False)

    def _prepare_ai_agent_table_input(self, value, _state, _log):
        paths = self._normalize_ai_agent_file_list(value)
        if len(paths) != 1:
            raise ValueError("test input must resolve to one file")
        return paths[0], self._read_ai_agent_table(paths[0]), paths

    def _ai_bool(self, value, default=False):
        if value is None:
            return default
        if isinstance(value, bool):
            return value
        return str(value).strip().casefold() in {"1", "true", "yes", "on"}

    def _safe_ai_filename(self, value):
        return str(value).replace("/", "_").replace("\\", "_")

    def _ai_write_readable_record(self, json_path, record, title="Parameters"):
        text_path = os.path.splitext(json_path)[0] + ".txt"
        with open(text_path, "w", encoding="utf-8") as handle:
            handle.write(title + "\n\n")
            handle.write(json.dumps(record, ensure_ascii=False, indent=2))
        return text_path


class AgentCoxCrosstalkTests(unittest.TestCase):
    def test_schemas_and_intent_routing(self):
        self.assertIn("run_gene_cox_analysis", AGENT_TOOL_SCHEMAS)
        self.assertIn("run_pathway_crosstalk", AGENT_TOOL_SCHEMAS)
        cox = _classify_user_request("对全部基因做单因素和多因素 Cox 生存分析")
        self.assertEqual(cox["primary_intent"], "gene_cox_survival")
        self.assertEqual(cox["recommended_tools"][0], "run_gene_cox_analysis")
        cox_short = _classify_user_request("补充 Cox 计算")
        self.assertEqual(cox_short["primary_intent"], "gene_cox_survival")
        crosstalk = _classify_user_request("计算三套GSEA结果的pathway crosstalk得分")
        self.assertEqual(crosstalk["primary_intent"], "pathway_crosstalk")
        self.assertEqual(crosstalk["recommended_tools"][0], "run_pathway_crosstalk")

    def test_cox_agent_exports_auditable_results(self):
        rng = np.random.default_rng(91)
        n = 120
        samples = [f"P{index:03d}" for index in range(n)]
        gene = rng.normal(size=n)
        age = rng.normal(60, 8, size=n)
        true_time = rng.exponential(np.exp(-0.8 * gene) * 300)
        censor = rng.exponential(500, size=n)
        event = (true_time <= censor).astype(int)
        time = np.minimum(true_time, censor) + 1

        with tempfile.TemporaryDirectory() as temp_dir:
            expression_path = os.path.join(temp_dir, "expression.csv")
            metadata_path = os.path.join(temp_dir, "clinical.csv")
            output_dir = os.path.join(temp_dir, "output")
            os.makedirs(output_dir)
            pd.DataFrame(
                {"gene": ["RISK", "NEUTRAL"], **{
                    sample: [gene[index], rng.normal()]
                    for index, sample in enumerate(samples)
                }}
            ).to_csv(expression_path, index=False)
            pd.DataFrame(
                {"sample": samples, "time": time, "event": event, "age": age}
            ).to_csv(metadata_path, index=False)

            result = GeneDiseaseApp._ai_tool_run_gene_cox_analysis(
                _FakeExecutor(),
                {
                    "file_path": expression_path,
                    "gene_col": "gene",
                    "metadata_file": metadata_path,
                    "metadata_sample_col": "sample",
                    "time_col": "time",
                    "event_col": "event",
                    "continuous_covariates": ["age"],
                    "models": ["univariable", "multivariable"],
                    "write_xlsx": False,
                },
                {"task_dir": output_dir},
                lambda _message: None,
            )
            output = pd.read_csv(result["state_updates"]["last_cox_result"])
            risk = output.loc[output["geneid"].eq("RISK")]
            self.assertEqual(set(risk["model"]), {"univariable", "multivariable"})
            self.assertTrue((risk["HR"] > 1).all())
            self.assertTrue(os.path.isfile(result["state_updates"]["last_cox_result"]))

    def test_cox_agent_meta_accepts_completed_cohort_results(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            paths = []
            for label, beta in (("C1", 0.4), ("C2", 0.5)):
                path = os.path.join(temp_dir, f"{label}.csv")
                pd.DataFrame({
                    "geneid": ["G1"],
                    "model": ["multivariable"],
                    "beta_logHR": [beta],
                    "SE": [0.12],
                    "pvalue": [0.001],
                    "padj": [0.002],
                    "HR": [np.exp(beta)],
                    "fit_status": ["ok"],
                }).to_csv(path, index=False)
                paths.append({"label": label, "file_path": path})
            output_dir = os.path.join(temp_dir, "output")
            os.makedirs(output_dir)
            result = GeneDiseaseApp._ai_tool_run_gene_cox_analysis(
                _FakeExecutor(),
                {
                    "cohort_result_definitions": paths,
                    "run_meta": True,
                    "write_xlsx": False,
                },
                {"task_dir": output_dir},
                lambda _message: None,
            )
            meta = pd.read_csv(result["state_updates"]["last_cox_meta_result"])
            self.assertEqual(meta.loc[0, "geneid"], "G1")
            self.assertGreater(meta.loc[0, "random_HR"], 1.0)

    def test_crosstalk_agent_accepts_prebuilt_evidence(self):
        rows = []
        for dataset, fdr in (("A", 0.01), ("B", 0.02), ("C", 0.03)):
            for pathway in ("P1", "P2"):
                rows.append(
                    {
                        "gene": "G1",
                        "pathway": pathway,
                        "dataset": dataset,
                        "pathway_fdr": fdr,
                        "pathway_nes": 1.5,
                        "gene_log2fc": 0.8,
                    }
                )
        with tempfile.TemporaryDirectory() as temp_dir:
            evidence_path = os.path.join(temp_dir, "evidence.csv")
            output_dir = os.path.join(temp_dir, "output")
            os.makedirs(output_dir)
            pd.DataFrame(rows).to_csv(evidence_path, index=False)
            result = GeneDiseaseApp._ai_tool_run_pathway_crosstalk(
                _FakeExecutor(),
                {
                    "evidence_file": evidence_path,
                    "min_dataset_support": 3,
                    "expected_dataset_count": 3,
                    "min_common_pathways": 2,
                },
                {"task_dir": output_dir},
                lambda _message: None,
            )
            scores = pd.read_csv(
                result["state_updates"]["last_pathway_crosstalk_result"]
            )
            self.assertEqual(scores["gene"].tolist(), ["G1"])
            self.assertGreater(scores.iloc[0]["crosstalk_weighted_score"], 0)
            self.assertTrue(
                os.path.isfile(result["state_updates"]["last_pathway_crosstalk_evidence"])
            )


if __name__ == "__main__":
    unittest.main()
