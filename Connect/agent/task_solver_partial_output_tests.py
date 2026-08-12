from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from Connect.agent.task_solver import solve_task_collection


class TaskSolverPartialOutputTests(unittest.TestCase):
    def test_partial_task_reports_current_result_and_remaining_work_in_all_outputs(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir) / "tasks"
            child = root / "task-1"
            output = Path(temp_dir) / "output"
            child.mkdir(parents=True)

            collection = {
                "task_count": 1,
                "tasks": [{"task_dir": str(child)}],
            }
            unsupported = {
                "task_id": "task-1",
                "task_dir": str(child),
                "status": "unsupported",
                "answer": "",
                "limitations": ["The final requested method is unavailable."],
            }

            def partial_executor(_task_dir, _record):
                return {
                    "status": "partially_completed",
                    "method": "partial_pipeline",
                    "evidence": "One supported stage completed.",
                    "completed_parts": [{
                        "id": "stage_1",
                        "goal": "Calculate differential expression",
                        "status": "completed",
                        "message": "Calculated 12 significant genes.",
                        "outputs": [str(output / "differential.csv")],
                    }],
                    "unfulfilled_parts": [{
                        "id": "stage_2",
                        "goal": "Run semantic similarity simplification",
                        "status": "unsupported",
                        "reason": "The required simplification engine is unavailable.",
                        "expected_outputs": ["simplified_results.csv"],
                        "next_action": "Install or connect the simplification engine, then resume.",
                    }],
                    "output_files": [str(output / "differential.csv")],
                }

            with patch("Connect.agent.task_solver.inspect_task_collection", return_value=collection), patch(
                "Connect.agent.task_solver.solve_task_bundle", return_value=unsupported
            ):
                result = solve_task_collection(
                    root,
                    output_dir=output,
                    partial_executor=partial_executor,
                )

            self.assertEqual(result["status"], "partially_completed")
            self.assertEqual(result["partial_count"], 1)
            progress = result["tasks"][0]["partial_progress"]
            self.assertEqual(progress["completed_count"], 1)
            self.assertEqual(progress["remaining_count"], 1)
            self.assertIn("Calculated 12 significant genes", progress["current_result"])
            self.assertIn("simplification engine is unavailable", progress["remaining_work"])
            self.assertIn("then resume", progress["continuation_requirements"])

            with (output / "task_answers.csv").open("r", encoding="utf-8-sig", newline="") as handle:
                row = next(csv.DictReader(handle))
            self.assertIn("Calculated 12 significant genes", row["current_result"])
            self.assertIn("simplification engine is unavailable", row["unfinished_reasons"])
            self.assertIn("then resume", row["continuation_requirements"])
            self.assertEqual(row["expected_remaining_outputs"], "simplified_results.csv")

            text = (output / "task_answers.txt").read_text(encoding="utf-8")
            self.assertIn("Completed parts (1):", text)
            self.assertIn("Result: Calculated 12 significant genes.", text)
            self.assertIn("Unfinished parts (1):", text)
            self.assertIn("Reason: The required simplification engine is unavailable.", text)
            self.assertIn("Next action: Install or connect the simplification engine, then resume.", text)

            payload = json.loads((output / "task_answers.json").read_text(encoding="utf-8"))
            self.assertEqual(payload["tasks"][0]["partial_progress"]["remaining_count"], 1)


if __name__ == "__main__":
    unittest.main()
