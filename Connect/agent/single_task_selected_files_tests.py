"""Regression tests for exact-file single-task Agent execution."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from .requirement_parser import parse_requirement_spec
from .task_solver import solve_task_collection
from .task_understanding import (
    inspect_selected_task_collection,
    inspect_task_collection,
)


INSTRUCTION_TEXT = """<!-- TASK_ID: da-19-1 -->

## Question

Which are the top 2 most significantly downregulated genes after treatment?

## Required Outputs

- trace.md
- answer.txt
"""

DIFFERENTIAL_TABLE = """gene\tstatus\tvalue_1\tvalue_2\tlog2(fold_change)\tp_value\tq_value\tsignificant
A\tOK\t8\t2\t-2\t0.001\t0.002\tyes
B\tOK\t8\t1\t-3\t0.001\t0.002\tyes
NONFINITE\tOK\t4\t0\t-inf\t0.00001\t0.00002\tyes
UP\tOK\t1\t4\t2\t0.001\t0.002\tyes
NOTESTED\tNOTEST\t8\t1\t-3\t0.00001\t0.00002\tyes
NONSIG\tOK\t8\t4\t-1\t0.2\t0.3\tno
"""


class ExactSelectedSingleTaskTests(unittest.TestCase):
    def _fixture(self, base: Path) -> tuple[Path, Path, Path]:
        task_dir = base / "da-19-1"
        data_dir = task_dir / "environment" / "data"
        tests_dir = task_dir / "tests"
        data_dir.mkdir(parents=True)
        tests_dir.mkdir(parents=True)
        instruction = task_dir / "instruction.txt"
        data = data_dir / "gene_exp .txt"
        rubric = tests_dir / "rubric.txt"
        instruction.write_text(INSTRUCTION_TEXT, encoding="utf-8")
        data.write_text(DIFFERENTIAL_TABLE, encoding="utf-8")
        rubric.write_text("This is an evaluator rubric, not a task instruction.", encoding="utf-8")
        return instruction, data, rubric

    def test_parser_keeps_spaced_input_name_and_excludes_outputs(self) -> None:
        request = (
            "Use instruction.txt and gene_exp .txt to complete the task; "
            "generate trace.md and answer.txt."
        )
        spec = parse_requirement_spec(request)
        self.assertEqual(
            spec.source_selection["explicit_paths"],
            ["instruction.txt", "gene_exp .txt"],
        )

    def test_root_instruction_wins_over_tests_rubric(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            instruction, data, rubric = self._fixture(Path(temp_dir))
            collection = inspect_task_collection(
                instruction.parent,
                include_table_profiles=False,
            )
            self.assertEqual(collection["task_count"], 1)
            task = collection["tasks"][0]
            self.assertEqual(Path(task["primary_instruction_file"]), instruction)
            self.assertEqual([Path(item["path"]) for item in task["data_files"]], [data])
            self.assertNotIn(str(rubric), task.get("source_instruction_files") or [])

    def test_exact_selected_collection_does_not_expand_to_siblings(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            instruction, data, rubric = self._fixture(Path(temp_dir))
            unrelated = instruction.parent / "unrelated.csv"
            unrelated.write_text("x,y\n1,2\n", encoding="utf-8")
            collection = inspect_selected_task_collection(
                [instruction, data],
                include_table_profiles=False,
            )
            task = collection["tasks"][0]
            self.assertEqual(task["task_id"], "da-19-1")
            self.assertEqual(task["selected_source_files"], [str(instruction), str(data)])
            self.assertEqual([Path(item["path"]) for item in task["data_files"]], [data])
            inventory = {Path(item["path"]) for item in task["files"]}
            self.assertNotIn(rubric, inventory)
            self.assertNotIn(unrelated, inventory)

    def test_selected_differential_task_writes_required_deliverables(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            instruction, data, _ = self._fixture(root)
            collection = inspect_selected_task_collection(
                [instruction, data],
                include_table_profiles=False,
                max_text_chars=20000,
            )
            output_dir = root / "outputs"
            result = solve_task_collection(
                collection["root_dir"],
                output_dir=output_dir,
                solver_policy="strict_general_v1",
                _preinspected_collection=collection,
            )
            self.assertEqual(result["status"], "completed")
            self.assertEqual(result["answered_count"], 1)
            task = result["tasks"][0]
            self.assertEqual(task["task_id"], "da-19-1")
            self.assertEqual(task["answer"], "B, A")
            self.assertEqual(task["files_used"], [str(data)])
            coverage = result["coverage"]
            self.assertEqual(coverage["selected_source_files"], [str(instruction), str(data)])
            self.assertEqual(coverage["consumed_selected_source_files"], [str(instruction), str(data)])
            self.assertEqual(coverage["unconsumed_selected_source_files"], [])
            trace = output_dir / "da-19-1" / "trace.md"
            answer = output_dir / "da-19-1" / "answer.txt"
            self.assertTrue(trace.is_file())
            self.assertTrue(answer.is_file())
            self.assertIn("df['q'] < 0.05", trace.read_text(encoding="utf-8"))
            self.assertIn("B", answer.read_text(encoding="utf-8"))
            self.assertIn(str(trace), result["files"])
            self.assertIn(str(answer), result["files"])
            self.assertIn(str(output_dir / "task_answers.csv"), result["files"])


if __name__ == "__main__":
    unittest.main()
