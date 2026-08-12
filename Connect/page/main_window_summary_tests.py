import unittest

from Connect.page.MainWindow import GeneDiseaseApp


class _SummaryContext:
    def __init__(self, *, chinese: bool):
        self._chinese = chinese

    def _ai_prefers_chinese(self):
        return self._chinese


class TaskCollectionSummaryTests(unittest.TestCase):
    def test_run_level_record_compaction_drops_live_state_and_table_previews(self):
        compact = GeneDiseaseApp._compact_ai_persisted_record({
            "message": "done",
            "state_updates": {"last_requirement_understanding": {"huge": "x" * 1000}},
            "data": {
                "content_profile": {"preview_rows": [[1] * 1000]},
                "tasks": [{"task_id": "a", "status": "answered"}],
            },
        })
        self.assertEqual(compact["message"], "done")
        self.assertNotIn("state_updates", compact)
        self.assertNotIn("content_profile", compact["data"])
        self.assertEqual(compact["data"]["tasks"][0]["task_id"], "a")

    @staticmethod
    def _summary():
        tasks = [
            {
                "task_id": f"task-{index}",
                "status": "answered",
                "answer": str(index),
                "method": "direct_method",
            }
            for index in (*range(1, 10), *range(11, 15))
        ]
        tasks.insert(9, {
            "task_id": "task-10",
            "status": "answered_with_assumptions",
            "answer": "10",
            "method": "assumed_method",
        })
        tasks.extend([
            {
                "task_id": "task-15",
                "status": "needs_clarification",
                "answer": "",
                "method": "ambiguous_method",
            },
            {
                "task_id": "task-16",
                "status": "no_significant_result",
                "answer": "",
                "method": "null_method",
            },
        ])
        return {
            "results": [{
                "tool": "solve_task_collection",
                "result": {
                    "data": {
                        "tasks": tasks,
                        "answered_count": 13,
                        "assumed_count": 1,
                        "needs_clarification_count": 1,
                        "no_significant_result_count": 1,
                        "partial_count": 0,
                        "unsupported_count": 0,
                        "error_count": 0,
                        "task_count": 16,
                    }
                },
            }]
        }

    def test_chinese_summary_is_complete_but_answer_preview_is_limited_to_ten(self):
        text = GeneDiseaseApp._ai_natural_completion_summary(
            _SummaryContext(chinese=True),
            self._summary(),
        )

        self.assertIn("16 个子任务中，14 个已生成最终答案", text)
        self.assertIn("13 个直接回答，1 个在记录默认假设后回答", text)
        self.assertIn("2 个未生成最终答案", text)
        self.assertIn("task-10: 10", text)
        self.assertIn("采用已记录的默认假设", text)
        self.assertIn("仅展示前10条", text)
        self.assertNotIn("task-11", text)
        self.assertNotIn("task-14", text)
        self.assertNotIn("task-15", text)
        self.assertNotIn("task-16", text)

    def test_english_summary_is_complete_but_answer_preview_is_limited_to_ten(self):
        text = GeneDiseaseApp._ai_natural_completion_summary(
            _SummaryContext(chinese=False),
            self._summary(),
        )

        self.assertIn("16 tasks; 14 final answers", text)
        self.assertIn("13 direct, 1 with recorded assumptions", text)
        self.assertIn("2 without a final answer", text)
        self.assertIn("task-10: 10", text)
        self.assertIn("[recorded assumptions]", text)
        self.assertIn("Only the first 10 are shown", text)
        self.assertNotIn("task-11", text)
        self.assertNotIn("task-14", text)
        self.assertNotIn("task-15", text)
        self.assertNotIn("task-16", text)

    @staticmethod
    def _partial_summary():
        return {
            "results": [{
                "tool": "solve_task_collection",
                "result": {
                    "data": {
                        "tasks": [{
                            "task_id": "partial-1",
                            "status": "partially_completed",
                            "completed_parts": [{
                                "goal": "计算差异表达",
                                "message": "已得到12个显著基因",
                                "outputs": [r"C:\\output\\differential.csv"],
                            }],
                            "unfulfilled_parts": [{
                                "goal": "执行GO语义相似度简化",
                                "status": "unsupported",
                                "reason": "当前未接入所需简化引擎",
                                "next_action": "接入简化引擎后继续执行",
                            }],
                        }],
                        "answered_count": 0,
                        "assumed_count": 0,
                        "partial_count": 1,
                        "unsupported_count": 0,
                        "error_count": 0,
                        "task_count": 1,
                    }
                },
            }]
        }

    def test_chinese_partial_summary_lists_processed_and_unfinished_details(self):
        text = GeneDiseaseApp._ai_natural_completion_summary(
            _SummaryContext(chinese=True),
            self._partial_summary(),
        )

        self.assertIn("partial-1", text)
        self.assertIn("当前已处理", text)
        self.assertIn("计算差异表达：已得到12个显著基因", text)
        self.assertIn("输出：differential.csv", text)
        self.assertIn("尚未完成", text)
        self.assertIn("原因：当前未接入所需简化引擎", text)
        self.assertIn("继续条件：接入简化引擎后继续执行", text)

    def test_english_partial_summary_lists_processed_and_unfinished_details(self):
        text = GeneDiseaseApp._ai_natural_completion_summary(
            _SummaryContext(chinese=False),
            self._partial_summary(),
        )

        self.assertIn("partial-1", text)
        self.assertIn("Processed so far", text)
        self.assertIn("计算差异表达: 已得到12个显著基因", text)
        self.assertIn("outputs: differential.csv", text)
        self.assertIn("Still unfinished", text)
        self.assertIn("reason: 当前未接入所需简化引擎", text)
        self.assertIn("continuation requirement: 接入简化引擎后继续执行", text)


if __name__ == "__main__":
    unittest.main()
