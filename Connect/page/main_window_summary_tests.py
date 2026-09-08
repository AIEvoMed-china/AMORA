import json
import os
import tempfile
import threading
import time
import unittest

from Connect.page.MainWindow import FunctionTaskWorker, GeneDiseaseApp


class _SummaryContext:
    def __init__(self, *, chinese: bool):
        self._chinese = chinese

    def _ai_prefers_chinese(self):
        return self._chinese


class TaskCollectionSummaryTests(unittest.TestCase):
    def test_resource_version_notice_is_visible_from_nested_task_audit(self):
        summary = {
            "results": [{
                "tool": "solve_task_collection",
                "result": {
                    "data": {
                        "tasks": [{
                            "task_id": "versioned-enrichment",
                            "analysis_spec": {
                                "resource_version_audits": [{
                                    "status": "version_mismatch",
                                    "resource": "KEGG",
                                    "requested_version": "2002",
                                    "notice_zh": "本次结果并非由用户指定的 KEGG 2002 版本文件得出。",
                                    "notice_en": "This result was not produced from the requested KEGG 2002 file.",
                                    "next_action_zh": "如需严格复现，请上传对应版本文件后重跑。",
                                    "next_action_en": "Upload the requested release file and rerun for strict reproduction.",
                                }],
                            },
                        }],
                    },
                },
            }],
        }
        lines = GeneDiseaseApp._ai_resource_version_notice_lines(
            _SummaryContext(chinese=True),
            summary,
            prefer_cn=True,
        )
        self.assertEqual(len(lines), 1)
        self.assertIn("KEGG 2002", lines[0])
        self.assertIn("请上传", lines[0])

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


class AgentRuntimeInteractionTests(unittest.TestCase):
    def test_missing_versioned_gmt_falls_back_when_policy_allows(self):
        context = type("Context", (), {})()
        state = {
            "resource_requirements": [{
                "resource": "KEGG",
                "requested_version": "2002",
                "allow_fallback": True,
            }],
        }
        prepared = GeneDiseaseApp._ai_prepare_resource_version_fallback_args(
            context,
            "run_pathway_enrichment",
            {"gmt_file": r"C:\missing\KEGG_2002.gmt"},
            state,
        )
        self.assertNotIn("gmt_file", prepared)
        self.assertEqual(prepared["gene_set_source"], "KEGG")
        self.assertEqual(
            prepared["resource_version_fallback"]["requested_version"],
            "2002",
        )

    def test_missing_versioned_gmt_does_not_fall_back_when_forbidden(self):
        context = type("Context", (), {})()
        state = {
            "resource_requirements": [{
                "resource": "KEGG",
                "requested_version": "2002",
                "allow_fallback": False,
                "strict": True,
            }],
        }
        prepared = GeneDiseaseApp._ai_prepare_resource_version_fallback_args(
            context,
            "run_pathway_enrichment",
            {"gmt_file": r"C:\missing\KEGG_2002.gmt"},
            state,
        )
        self.assertEqual(prepared["gmt_file"], r"C:\missing\KEGG_2002.gmt")

    def test_execution_attaches_nonblocking_resource_version_audit_files(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            params_path = os.path.join(temp_dir, "pathway_enrichment_parameters.json")
            with open(params_path, "w", encoding="utf-8") as handle:
                json.dump({
                    "gene_set_collection": "KEGG",
                    "gene_sets_source": "Built-in Human KEGG gene sets",
                    "gmt_file": os.path.join(temp_dir, "gene_sets_used_builtin_hsa_kegg.gmt"),
                }, handle)

            context = type("Context", (), {})()
            context._ai_prefers_chinese = lambda: True
            context._safe_ai_filename = lambda value: GeneDiseaseApp._safe_ai_filename(context, value)
            context._ai_unique_output_path = lambda value: GeneDiseaseApp._ai_unique_output_path(context, value)
            state = {
                "task_dir": temp_dir,
                "resource_requirements": [{
                    "resource": "KEGG",
                    "requested_version": "2002",
                    "allow_fallback": True,
                }],
                "resource_version_audits": [],
            }
            result = GeneDiseaseApp._ai_apply_resource_version_audits(
                context,
                "run_pathway_enrichment",
                {"gene_set_source": "KEGG"},
                {"status": "completed", "message": "Enrichment completed.", "files": [params_path]},
                state,
                "enrich",
            )

            self.assertEqual(result["status"], "completed")
            self.assertEqual(result["resource_version_audits"][0]["status"], "version_mismatch")
            self.assertIn("并非由用户指定的 KEGG 2002", result["message"])
            audit_files = [path for path in result["files"] if "resource_version_audit" in path]
            self.assertEqual(len(audit_files), 2)
            self.assertTrue(all(os.path.exists(path) for path in audit_files))

    def test_function_worker_pauses_at_safe_checkpoint_and_resumes(self):
        entered = threading.Event()
        allow_checkpoint = threading.Event()
        passed_checkpoint = threading.Event()

        def task(_progress, check_cancelled):
            entered.set()
            allow_checkpoint.wait(2)
            check_cancelled()
            passed_checkpoint.set()
            return "done"

        worker = FunctionTaskWorker(task)
        worker.start()
        self.assertTrue(entered.wait(1))
        worker.pause()
        self.assertTrue(worker.is_paused())
        allow_checkpoint.set()
        time.sleep(0.08)
        self.assertFalse(passed_checkpoint.is_set())
        worker.resume()
        self.assertTrue(passed_checkpoint.wait(1))
        self.assertTrue(worker.wait(2000))
        self.assertFalse(worker.is_paused())

    def test_cancel_unblocks_a_paused_function_worker(self):
        entered = threading.Event()
        allow_checkpoint = threading.Event()

        def task(_progress, check_cancelled):
            entered.set()
            allow_checkpoint.wait(2)
            check_cancelled()

        worker = FunctionTaskWorker(task)
        worker.start()
        self.assertTrue(entered.wait(1))
        worker.pause()
        allow_checkpoint.set()
        time.sleep(0.05)
        worker.cancel()
        self.assertTrue(worker.wait(2000))
        self.assertFalse(worker.is_paused())

    def test_pause_and_resume_chat_commands_are_recognized(self):
        self.assertTrue(GeneDiseaseApp._is_ai_pause_command("暂停"))
        self.assertTrue(GeneDiseaseApp._is_ai_pause_command("Pause task"))
        self.assertTrue(GeneDiseaseApp._is_ai_resume_command("继续运行"))
        self.assertTrue(GeneDiseaseApp._is_ai_resume_command("Resume"))
        self.assertFalse(GeneDiseaseApp._is_ai_pause_command("暂停阈值说明"))

    def test_chat_scroll_stays_above_when_user_is_reading_history(self):
        class Scrollbar:
            def __init__(self, value, maximum):
                self._value = value
                self._maximum = maximum

            def value(self):
                return self._value

            def maximum(self):
                return self._maximum

            def setValue(self, value):
                self._value = value

        class Display:
            def __init__(self, scrollbar):
                self._scrollbar = scrollbar

            def verticalScrollBar(self):
                return self._scrollbar

        context = type("Context", (), {})()
        scrollbar = Scrollbar(value=120, maximum=500)
        context.ai_chat_display = Display(scrollbar)
        state = GeneDiseaseApp._capture_ai_chat_scroll_state(context)
        self.assertFalse(state["follow_tail"])

        scrollbar._value = 0
        scrollbar._maximum = 620
        GeneDiseaseApp._restore_ai_chat_scroll_state(context, state)
        self.assertEqual(scrollbar.value(), 120)

    def test_chat_scroll_follows_new_messages_when_already_at_bottom(self):
        class Scrollbar:
            def __init__(self):
                self._value = 490
                self._maximum = 500

            def value(self):
                return self._value

            def maximum(self):
                return self._maximum

            def setValue(self, value):
                self._value = value

        class Display:
            def __init__(self):
                self.scrollbar = Scrollbar()

            def verticalScrollBar(self):
                return self.scrollbar

        context = type("Context", (), {})()
        context.ai_chat_display = Display()
        state = GeneDiseaseApp._capture_ai_chat_scroll_state(context)
        self.assertTrue(state["follow_tail"])

        context.ai_chat_display.scrollbar._maximum = 640
        GeneDiseaseApp._restore_ai_chat_scroll_state(context, state)
        self.assertEqual(context.ai_chat_display.scrollbar.value(), 640)


if __name__ == "__main__":
    unittest.main()
