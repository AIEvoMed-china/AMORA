import unittest

from Connect.agent.schemas import AGENT_TOOL_SCHEMAS
from Connect.agent.task_understanding import (
    _classify_user_request,
    _question_terms,
    _task_recommended_tools,
)


class FisherRoutingTests(unittest.TestCase):
    def test_schema_exposes_completed_result_combination_contract(self):
        schema = AGENT_TOOL_SCHEMAS["combine_differential_pvalues"]
        properties = schema["inputSchema"]["properties"]
        self.assertIn("file_paths", properties)
        self.assertIn("result_definitions", properties)
        self.assertEqual(properties["p_adjust_method"]["enum"], ["BH", "BY"])
        self.assertEqual(properties["min_valid_results"]["minimum"], 2)
        self.assertIn("raw/nominal", properties["pvalue_col"]["description"])

    def test_fisher_request_routes_to_combination_not_differential_rerun(self):
        request = "我已经分别算完两组差异分析，请用 Fisher 合并 p 值"
        classified = _classify_user_request(request)
        self.assertEqual(classified["primary_intent"], "fisher_pvalue_combination")
        self.assertIn("combine_differential_pvalues", classified["recommended_tools"])
        self.assertNotIn("run_pvalue_analysis", classified["recommended_tools"])
        self.assertNotIn("auto_analyze_dataset", classified["recommended_tools"])
        self.assertNotIn(
            "sample grouping/contrast may be needed before differential analysis",
            classified["missing_or_ambiguous_info"],
        )

    def test_two_result_files_are_recommended_for_fisher_combination(self):
        request = "合并这两张表的 p-value"
        files = [
            {"path": "cohort_a.csv", "kind": "table_data"},
            {"path": "cohort_b.csv", "kind": "table_data"},
        ]
        self.assertTrue(_question_terms(request)["mentions_fisher_combination"])
        tools = _task_recommended_tools(request, files)
        self.assertIn("combine_differential_pvalues", tools)
        self.assertNotIn("auto_analyze_dataset", tools)

    def test_combination_treatment_is_not_fisher_combination(self):
        request = (
            "Compare CBD/cisplatin combination treatment to DMSO and run "
            "GSEA using the GO_Biological_Process_2021 library."
        )
        terms = _question_terms(request)
        self.assertFalse(terms["mentions_fisher_combination"])
        self.assertTrue(terms["mentions_pathway_enrichment"])

    def test_explicit_fisher_prohibition_overrides_historical_mentions(self):
        request = (
            "不要使用 Fisher 或 combine_differential_pvalues。历史日志中曾提到 "
            "Fisher combination；请运行 GSEA。"
        )
        terms = _question_terms(request)
        self.assertFalse(terms["mentions_fisher_combination"])


if __name__ == "__main__":
    unittest.main()
