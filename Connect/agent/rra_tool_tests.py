import json
import os
import tempfile
import unittest

import pandas as pd

from Connect.page.MainWindow import GeneDiseaseApp


class _FakeAgentExecutor:
    ai_agent_runtime_params = {}

    def _merge_ai_agent_args_with_user_params(self, args):
        return dict(args or {})

    def _resolve_ai_agent_file_arg(self, value, state):
        return value

    def _normalize_ai_agent_file_list(self, value):
        if isinstance(value, (list, tuple)):
            return [str(item) for item in value]
        return [str(value)] if value else []

    def _read_ai_agent_table(self, path, **_kwargs):
        return pd.read_csv(path)

    def _ai_bool(self, value, default=False):
        if value is None:
            return default
        if isinstance(value, bool):
            return value
        return str(value).strip().casefold() in {"1", "true", "yes", "on"}

    def _safe_ai_filename(self, value):
        return str(value).replace("/", "_").replace("\\", "_")

    def _ai_should_write_xlsx(self, _args, _frame):
        return False

    def _ai_write_readable_record(self, json_path, record, title="Parameters"):
        text_path = os.path.splitext(json_path)[0] + ".txt"
        with open(text_path, "w", encoding="utf-8") as handle:
            handle.write(title + "\n\n")
            handle.write(json.dumps(record, ensure_ascii=False, indent=2))
        return text_path


class RobustRankAggregationAgentToolTests(unittest.TestCase):
    def test_wide_table_agent_tool_exports_and_state(self):
        with tempfile.TemporaryDirectory() as tmp:
            input_path = os.path.join(tmp, "rank_input.csv")
            output_path = os.path.join(tmp, "agent_output")
            os.makedirs(output_path)
            pd.DataFrame(
                {
                    "gene": ["A", "B", "C", "D"],
                    "pvalue": [0.001, 0.01, 0.2, 0.8],
                    "crosstalk": [9.0, 5.0, 2.0, 1.0],
                    "survival_score": [8.0, 3.0, 2.0, 0.0],
                }
            ).to_csv(input_path, index=False)

            executor = _FakeAgentExecutor()
            logs = []
            result = GeneDiseaseApp._ai_tool_run_robust_rank_aggregation(
                executor,
                {
                    "file_path": input_path,
                    "item_col": "gene",
                    "rank_columns": ["pvalue", "crosstalk", "survival_score"],
                    "rank_directions": {
                        "pvalue": "ascending",
                        "crosstalk": "descending",
                        "survival_score": "descending",
                    },
                    "exact": False,
                },
                {"task_dir": output_path},
                logs.append,
            )

            state = result["state_updates"]
            self.assertTrue(os.path.isfile(state["last_rra_result"]))
            self.assertTrue(os.path.isfile(state["last_rra_rank_matrix"]))
            self.assertTrue(os.path.isfile(state["last_rra_significant_result"]))
            ranked = pd.read_csv(state["last_rra_result"])
            self.assertEqual(ranked.iloc[0]["gene"], "A")
            self.assertIn("RRA_score", ranked.columns)
            self.assertIn("RRA_padj_BH", ranked.columns)
            self.assertTrue(any("weighted=False" in message for message in logs))


if __name__ == "__main__":
    unittest.main()
