from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from Connect.agent.headless import Gene2DiseaseHeadlessRunner
from Connect.agent.requirement_parser import parse_requirement_spec
from Connect.agent.schemas import AGENT_TOOL_SCHEMAS
from Connect.agent.source_resolver import _extract_text_references, resolve_input_sources
from Connect.agent.task_solver import solve_task_collection
from Connect.agent.task_understanding import (
    build_source_resolution_execution_report,
    inspect_task_collection,
    read_text_files,
    understand_user_request,
)


class SourceCardinalityTests(unittest.TestCase):
    def test_multiline_fisher_output_list_is_not_treated_as_input(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            first = root / "gse31210.csv"
            second = root / "cptac_trans.csv"
            first.write_text("gene_name,pvalue\nG1,0.01\n", encoding="utf-8")
            second.write_text("gene_name,pvalue\nG1,0.02\n", encoding="utf-8")
            request = (
                "请对以下两份已经完成的基因差异分析结果进行Fisher原始P值合并：\n"
                f"{first}\n{second}\n\n"
                "只有以下文件全部实际生成后才能报告完成：\n"
                "fisher_combined_all.csv\n"
                "fisher_combined_complete.csv\n"
                "fisher_significant.csv\n"
                "fisher_input_audit.csv\n"
                "fisher_parameters.txt\n"
                "fisher_combined_results.xlsx\n"
            )

            spec = parse_requirement_spec(request)
            self.assertEqual(
                spec.source_selection["explicit_paths"], [str(first), str(second)]
            )
            references = _extract_text_references(request)
            declared = [item["declared_value"] for item in references]
            self.assertEqual(declared, [str(first), str(second)])

    def test_output_directory_and_optional_companion_are_not_required_inputs(self):
        request = (
            '输入文件：\n'
            '1. D:\\data\\GSE_A\\Raw_Data_Analysis\\pvalue_results.csv\n'
            '2. D:\\data\\GSE_B\\Raw_Data_Analysis\\significant_pvalue_results.csv\n'
            '优先自动读取每个数据集目录中的 '
            'Pathway_Analysis\\kegg_gsea_result_data.csv。\n'
            '禁止使用 significant_pvalue_results.csv 直接运行GSEA。\n'
            '输出到：\nC:\\results\\20260825_150457'
        )

        spec = parse_requirement_spec(request)

        self.assertEqual(spec.source_selection['explicit_paths'], [
            'D:\\data\\GSE_A\\Raw_Data_Analysis\\pvalue_results.csv',
            'D:\\data\\GSE_B\\Raw_Data_Analysis\\significant_pvalue_results.csv',
        ])
        self.assertEqual(spec.source_selection['expected_count'], 2)

    def test_absolute_windows_paths_are_not_recounted_as_relative_and_basename_hints(self):
        first = r"C:\work\tables\primary.csv"
        second = r"C:\work\tables\secondary.csv"
        spec = parse_requirement_spec(
            f"检查两个输入表\n- file_path: {first}\n- secondary_file: {second}"
        )
        self.assertEqual([first, second], spec.explicit_source_hints)
        self.assertEqual(2, spec.source_selection["expected_count"])

    def test_all_txt_is_an_enforced_per_file_selection(self):
        spec = parse_requirement_spec("读取全部 txt 文件并分别分析")
        self.assertEqual(spec.source_selection["scope"], "all")
        self.assertEqual(spec.source_selection["include_patterns"], ["*.txt"])
        self.assertTrue(spec.source_selection["enforce_coverage"])
        self.assertEqual(spec.work_unit["mode"], "per_file")

    def test_each_task_does_not_mean_each_file(self):
        spec = parse_requirement_spec("Read every task instruction and analyze each task")
        self.assertEqual(spec.source_selection["scope"], "auto")
        self.assertEqual(spec.work_unit["mode"], "per_task")
        chinese = parse_requirement_spec("逐个任务处理并输出结果")
        self.assertEqual(chinese.source_selection["scope"], "auto")
        self.assertEqual(chinese.work_unit["mode"], "per_task")

    def test_explicit_file_list_resolves_every_named_source(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            for index in range(1, 4):
                (root / f"question{index}.txt").write_text(f"question {index}", encoding="utf-8")
            spec = parse_requirement_spec("读取 question1.txt 和 question3.txt，并分别分析")
            result = resolve_input_sources([root], source_selection=spec.source_selection)
            manifest = result["selection_manifest"]
            self.assertEqual([Path(path).name for path in manifest["selected_paths"]], ["question1.txt", "question3.txt"])
            self.assertTrue(manifest["selection_complete"])

    def test_qualified_paths_win_over_duplicate_basenames(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            first = root / "cohort_a" / "pvalue_results.csv"
            second = root / "cohort_b" / "pvalue_results.csv"
            first.parent.mkdir()
            second.parent.mkdir()
            first.write_text("gene_name,pvalue,log2fc\nG1,0.01,1.0\n", encoding="utf-8")
            second.write_text("gene_name,pvalue,log2fc\nG1,0.02,-1.0\n", encoding="utf-8")
            selection = {
                "scope": "listed",
                "explicit_paths": [str(first), str(second)],
                "expected_count": 2,
                "enforce_coverage": True,
            }

            manifest = resolve_input_sources(
                [root], source_selection=selection
            )["selection_manifest"]

            self.assertEqual(manifest["selected_count"], 2)
            self.assertEqual(set(manifest["selected_paths"]), {str(first), str(second)})
            self.assertEqual(manifest["ambiguous_explicit_sources"], [])
            self.assertTrue(manifest["selection_complete"])

    def test_multi_file_upset_direction_heatmap_request_is_classified_explicitly(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            paths = []
            for label in ("GSE_A", "GSE_B", "CPTAC_pro", "CPTAC_Trans"):
                path = root / label / "Raw_Data_Analysis" / "pvalue_results.csv"
                path.parent.mkdir(parents=True)
                path.write_text(
                    "gene_name,pvalue,padj,log2fc\nG1,0.01,0.2,1.0\n",
                    encoding="utf-8",
                )
                paths.append(path)
            request = "\n".join(str(path) for path in paths) + (
                "\n对于这四组结果，找到显著基因 p<0.05，做 UpSet 图交集，"
                "并用热图展示上下调方向。"
            )

            result = understand_user_request(
                user_request=request,
                input_files=paths,
                include_content_profiles=False,
            )

            intent = result["intent_summary"]
            selection = result["source_resolution"]["selection_manifest"]
            self.assertEqual(intent["primary_intent"], "multiomics_integration")
            self.assertIn("multiomics_integration", intent["intents"])
            self.assertEqual(intent["recommended_tools"][:2], [
                "integrate_multiomics_results", "generate_visualization_plot",
            ])
            self.assertIn("integrate_multiomics_results", intent["recommended_tools"])
            self.assertIn("UpSet intersection plot", intent["requested_outputs"])
            self.assertIn("intersection gene direction heatmap", intent["requested_outputs"])
            self.assertEqual(result["requirement_spec"]["action"], "visualize")
            self.assertEqual(result["requirement_spec"]["target_entities"], [])
            self.assertNotIn(
                "sample grouping/contrast may be needed before differential analysis",
                intent["missing_or_ambiguous_info"],
            )
            self.assertEqual(selection["selected_count"], 4)
            self.assertTrue(selection["selection_complete"])

    def test_gene_pathway_clustered_bubble_pair_is_classified_as_executable(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            paths = []
            for label in ("GSE_A", "GSE_B", "CPTAC_pro", "CPTAC_Trans"):
                path = root / label / "Raw_Data_Analysis" / "pvalue_results.csv"
                path.parent.mkdir(parents=True)
                path.write_text(
                    "gene_name,pvalue,padj,log2fc\nG1,0.01,0.02,1.0\n",
                    encoding="utf-8",
                )
                paths.append(path)
            request = "\n".join(str(path) for path in paths) + (
                "\n按截图风格绘制四组的基因和通路聚类气泡矩阵，"
                "基因与通路分两个图；基因显著性为原始p<0.05。"
            )

            result = understand_user_request(
                user_request=request,
                input_files=paths,
                include_content_profiles=False,
            )
            intent = result["intent_summary"]

            self.assertEqual(intent["primary_intent"], "multiomics_integration")
            self.assertIn("clustered_bubble_matrix", intent["intents"])
            self.assertIn("gene clustered bubble matrix", intent["requested_outputs"])
            self.assertIn("pathway clustered bubble matrix", intent["requested_outputs"])
            self.assertIn("run_pathway_enrichment", intent["recommended_tools"])
            self.assertNotIn(
                "sample grouping/contrast may be needed before differential analysis",
                intent["missing_or_ambiguous_info"],
            )

    def test_missing_explicit_source_fails_selection_coverage(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "question1.txt").write_text("question 1", encoding="utf-8")
            spec = parse_requirement_spec("读取 question1.txt 和 question9.txt")
            result = resolve_input_sources([root], source_selection=spec.source_selection)
            manifest = result["selection_manifest"]
            self.assertEqual(manifest["missing_explicit_sources"], ["question9.txt"])
            self.assertFalse(manifest["selection_complete"])

    def test_nonrecursive_all_txt_does_not_select_nested_files(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            nested = root / "nested"
            nested.mkdir()
            (root / "question1.txt").write_text("top", encoding="utf-8")
            (nested / "question2.txt").write_text("nested", encoding="utf-8")
            spec = parse_requirement_spec("Read all txt files in this folder")
            result = resolve_input_sources([root], source_selection=spec.source_selection)
            names = [Path(path).name for path in result["selection_manifest"]["selected_paths"]]
            self.assertEqual(names, ["question1.txt"])

    def test_first_n_files_use_natural_sort_and_keep_exact_count(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            for name in ("question10.txt", "question2.txt", "question1.txt", "question3.txt"):
                (root / name).write_text(name, encoding="utf-8")
            spec = parse_requirement_spec("读取前3个文件并分别分析")
            result = resolve_input_sources([root], source_selection=spec.source_selection)
            manifest = result["selection_manifest"]
            self.assertEqual(spec.source_selection["scope"], "first_n")
            self.assertEqual([Path(path).name for path in manifest["selected_paths"]], [
                "question1.txt", "question2.txt", "question3.txt",
            ])
            self.assertEqual(manifest["expected_count"], 3)
            self.assertTrue(manifest["selection_complete"])

    def test_file_range_and_index_list_are_one_based(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            for index in range(1, 7):
                (root / f"question{index}.txt").write_text(str(index), encoding="utf-8")
            range_spec = parse_requirement_spec("读取第2个文件到第4个文件")
            range_result = resolve_input_sources([root], source_selection=range_spec.source_selection)
            self.assertEqual([Path(path).name for path in range_result["selection_manifest"]["selected_paths"]], [
                "question2.txt", "question3.txt", "question4.txt",
            ])
            list_spec = parse_requirement_spec("读取第1、第3和第6个文件")
            list_result = resolve_input_sources([root], source_selection=list_spec.source_selection)
            self.assertEqual([Path(path).name for path in list_result["selection_manifest"]["selected_paths"]], [
                "question1.txt", "question3.txt", "question6.txt",
            ])

    def test_out_of_range_file_position_is_incomplete(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            for index in range(1, 4):
                (root / f"question{index}.txt").write_text(str(index), encoding="utf-8")
            spec = parse_requirement_spec("读取前5个文件")
            manifest = resolve_input_sources([root], source_selection=spec.source_selection)["selection_manifest"]
            self.assertEqual(manifest["out_of_range_indices"], [4, 5])
            self.assertFalse(manifest["selection_complete"])

    def test_task_numbers_and_pca_numbers_do_not_become_file_selectors(self):
        spec = parse_requirement_spec("对任务3计算PC1，并保留前10个基因")
        self.assertFalse(spec.source_selection["selector"]["explicit"])

    def test_figure_number_does_not_become_file_selector(self):
        spec = parse_requirement_spec(
            "使用三份结果文件绘图；气泡矩阵必须使用与第2张热图完全相同的通路集合。"
        )
        self.assertFalse(spec.source_selection["selector"]["explicit"])

    def test_english_first_n_and_index_list_are_parsed(self):
        first = parse_requirement_spec("Read the first 3 txt files and summarize each file")
        self.assertEqual(first.source_selection["scope"], "first_n")
        self.assertEqual(first.source_selection["include_patterns"], ["*.txt"])
        self.assertEqual(first.source_selection["selector"]["indices"], [1, 2, 3])
        listed = parse_requirement_spec("Read files 1, 3, and 6")
        self.assertEqual(listed.source_selection["scope"], "indices")
        self.assertEqual(listed.source_selection["selector"]["indices"], [1, 3, 6])

    def test_exact_file_count_is_explicitly_assumption_based(self):
        spec = parse_requirement_spec("Read 5 different files in the folder")
        self.assertEqual(spec.source_selection["scope"], "count")
        self.assertEqual(spec.source_selection["selector"]["count"], 5)
        self.assertTrue(any("natural" in item.lower() for item in spec.source_selection["assumptions"]))


class SourceBindingTests(unittest.TestCase):
    def test_declared_file_roles_resolve_to_unique_sources(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            for name in ("metadata.xlsx", "counts.csv", "annotation.csv", "validation.csv"):
                (root / name).write_text("placeholder", encoding="utf-8")
            request = (
                "metadata.xlsx 用于样本分组；counts.csv 用于表达量分析；"
                "annotation.csv 用于基因映射；validation.csv 仅用于结果验证"
            )
            spec = parse_requirement_spec(request)
            by_name = {binding["source_hint"]: binding for binding in spec.source_bindings}
            self.assertEqual(by_name["metadata.xlsx"]["role"], "metadata")
            self.assertEqual(by_name["counts.csv"]["role"], "expression_matrix")
            self.assertEqual(by_name["annotation.csv"]["role"], "annotation")
            self.assertEqual(by_name["validation.csv"]["role"], "validation")
            self.assertTrue(by_name["validation.csv"]["exclusive"])
            result = resolve_input_sources(
                [root],
                source_selection=spec.source_selection,
                source_bindings=spec.source_bindings,
            )
            binding_manifest = result["binding_manifest"]
            self.assertTrue(binding_manifest["binding_complete"])
            self.assertEqual(binding_manifest["resolved_count"], 4)
            roles_by_file = {
                Path(binding["resolved_path"]).name: binding["role"]
                for binding in binding_manifest["resolved_bindings"]
            }
            self.assertEqual(roles_by_file["counts.csv"], "expression_matrix")

    def test_missing_role_bound_file_is_reported(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "counts.csv").write_text("gene,A\nTP53,1\n", encoding="utf-8")
            spec = parse_requirement_spec("counts.csv 用于表达量分析，metadata.xlsx 用于样本分组")
            result = resolve_input_sources(
                [root],
                source_selection=spec.source_selection,
                source_bindings=spec.source_bindings,
            )
            self.assertFalse(result["binding_manifest"]["binding_complete"])
            self.assertEqual(result["binding_manifest"]["missing_count"], 1)

    def test_resolution_report_exposes_missing_binding(self):
        report = build_source_resolution_execution_report({
            "selection_manifest": {"selection_complete": True},
            "binding_manifest": {
                "binding_count": 1,
                "resolved_count": 0,
                "binding_complete": False,
                "missing_bindings": [{"source_hint": "metadata.csv", "role": "metadata"}],
            },
            "summary": {"inventory_truncated": False},
        })
        self.assertFalse(report["coverage"]["coverage_complete"])
        self.assertEqual(report["unmet_items"][0]["reason_code"], "source_binding_missing")


class BatchTextReaderTests(unittest.TestCase):
    def test_every_file_is_read_even_after_context_budget_is_exhausted(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            first = root / "question1.txt"
            second = root / "question2.txt"
            first.write_text("A" * 100, encoding="utf-8")
            second.write_text("B" * 100, encoding="utf-8")
            result = read_text_files([first, second], per_file_max_chars=100, total_context_budget=10)
            self.assertEqual(result["requested_count"], 2)
            self.assertEqual(result["read_count"], 2)
            self.assertTrue(result["coverage_complete"])
            self.assertTrue(all(item["full_content_read"] for item in result["documents"]))
            self.assertTrue(all(len(item["content_hash_sha256"]) == 64 for item in result["documents"]))
            self.assertEqual(result["documents"][1]["content_in_context_chars"], 0)


class FlatTaskUnitTests(unittest.TestCase):
    def _make_flat_tasks(self, root: Path, count: int) -> None:
        for index in range(1, count + 1):
            (root / f"question{index}.txt").write_text(f"Question body {index}", encoding="utf-8")

    def test_numbered_instruction_files_become_independent_task_units(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self._make_flat_tasks(root, 3)
            (root / "README.txt").write_text("shared documentation", encoding="utf-8")
            result = inspect_task_collection(
                root,
                max_tasks=20,
                max_files_per_task=20,
                include_table_profiles=False,
                user_request="读取全部 txt 文件并分别分析任务",
            )
            self.assertEqual(result["task_count"], 3)
            self.assertEqual([item["task_id"] for item in result["tasks"]], ["question1", "question2", "question3"])
            self.assertTrue(all(item["task_layout"] == "flat_instruction_files" for item in result["tasks"]))
            self.assertTrue(all(len(item["source_instruction_files"]) == 1 for item in result["tasks"]))

    def test_more_than_twenty_five_flat_tasks_are_not_silently_dropped(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self._make_flat_tasks(root, 30)
            result = inspect_task_collection(
                root,
                max_tasks=100,
                max_files_per_task=100,
                include_table_profiles=False,
                user_request="读取全部 txt 文件并逐个处理",
            )
            self.assertEqual(result["task_count"], 30)
            self.assertFalse(result["task_scan_truncated"])

    def test_first_two_flat_instruction_files_produce_two_units(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self._make_flat_tasks(root, 5)
            result = inspect_task_collection(
                root,
                max_tasks=20,
                max_files_per_task=20,
                include_table_profiles=False,
                user_request="Read the first 2 files and handle each task",
            )
            self.assertEqual([item["task_id"] for item in result["tasks"]], ["question1", "question2"])

    def test_collection_solver_preserves_each_units_exact_question(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self._make_flat_tasks(root, 2)
            result = solve_task_collection(
                root,
                user_request="读取全部 txt 文件并逐个完成任务",
                max_tasks=20,
                max_files_per_task=20,
            )
            self.assertEqual(result["task_count"], 2)
            self.assertEqual([item["task_id"] for item in result["tasks"]], ["question1", "question2"])
            self.assertIn("Question body 1", result["tasks"][0]["question_excerpt"])
            self.assertIn("Question body 2", result["tasks"][1]["question_excerpt"])
            self.assertTrue(result["coverage"]["coverage_complete"])

    def test_task_limit_is_reported_as_incomplete_coverage(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self._make_flat_tasks(root, 3)
            result = solve_task_collection(
                root,
                user_request="读取全部 txt 文件并逐个完成任务",
                max_tasks=2,
                max_files_per_task=20,
            )
            self.assertEqual(result["task_count"], 2)
            self.assertTrue(result["coverage"]["discovery_truncated"])
            self.assertFalse(result["coverage"]["coverage_complete"])

    def test_solver_reuses_a_matching_preinspected_inventory(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self._make_flat_tasks(root, 2)
            request = "读取全部 txt 文件并逐个完成任务"
            inventory = inspect_task_collection(
                root,
                max_tasks=20,
                max_files_per_task=20,
                include_table_profiles=False,
                user_request=request,
            )
            result = solve_task_collection(
                root,
                user_request=request,
                max_tasks=20,
                max_files_per_task=20,
                _preinspected_collection=inventory,
            )
            self.assertTrue(result["collection_inventory"]["inventory_reused"])
            self.assertEqual(result["task_count"], 2)


class HeadlessCoverageTests(unittest.TestCase):
    def test_selected_sources_and_source_role_tokens_resolve_from_state(self):
        runner = Gene2DiseaseHeadlessRunner(allow_external_paths=True)
        state = {
            "last_source_selection": {"selected_paths": ["C:/data/a.txt", "C:/data/b.txt"]},
            "last_source_bindings": [{
                "binding_id": "binding_1",
                "role": "metadata",
                "source_hint": "groups.csv",
                "resolved_path": "C:/data/groups.csv",
            }],
        }
        self.assertEqual(
            runner._resolve_read_only_value("SELECTED_SOURCES", state, []),
            "C:/data/a.txt;C:/data/b.txt",
        )
        self.assertEqual(
            runner._resolve_read_only_value("SOURCE_ROLE:metadata", state, []),
            "C:/data/groups.csv",
        )

    def test_pvalue_schema_accepts_metadata_grouping(self):
        properties = AGENT_TOOL_SCHEMAS["run_pvalue_analysis"]["inputSchema"]["properties"]
        self.assertIn("metadata_file", properties)
        self.assertIn("metadata_sample_col", properties)
        self.assertIn("metadata_group_col", properties)
        self.assertIn("continuous_covariates", properties)
        self.assertIn("categorical_covariates", properties)
        self.assertIn("standardize_covariates", properties)
        self.assertIn("deseq2_fit_groups", properties)
        self.assertIn("deseq2_joint_model_id", properties)

    def test_pvalue_schema_exposes_python_fisher_bh_by_settings_only(self):
        schema = AGENT_TOOL_SCHEMAS["run_pvalue_analysis"]["inputSchema"]
        properties = schema["properties"]
        self.assertNotIn("deseq2_lrt", properties["test_method"]["enum"])
        for name in ("metadata_strata_col", "combine_method", "p_adjust_method"):
            self.assertIn(name, properties)
        self.assertEqual(properties["p_adjust_method"]["enum"], ["BH", "BY"])
        for name in ("full_formula", "reduced_formula", "ihw_covariate", "rscript_path"):
            self.assertNotIn(name, properties)

    def test_scalar_reader_is_upgraded_for_authoritative_multi_file_selection(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "question1.txt").write_text("first", encoding="utf-8")
            (root / "question2.txt").write_text("second", encoding="utf-8")
            plan = {
                "summary": "Read two named files",
                "steps": [
                    {
                        "tool": "understand_user_request",
                        "args": {
                            "user_request": "Read question1.txt and question2.txt",
                            "input_files": "ATTACHED_FILE",
                        },
                    },
                    {
                        # Deliberately scalar: the executor must enforce the
                        # parsed cardinality rather than trusting this plan bug.
                        "tool": "read_text_file",
                        "args": {"file_path": "ATTACHED_FILE"},
                    },
                ],
            }
            result = Gene2DiseaseHeadlessRunner(allow_external_paths=True).execute_plan(
                plan,
                input_files=[str(root)],
                user_request="Read question1.txt and question2.txt",
            )
            self.assertEqual(result["results"][1]["tool"], "read_text_files")
            self.assertEqual(result["results"][1]["result"]["data"]["read_count"], 2)
            self.assertEqual(result["status"], "completed")

    def test_partial_batch_read_reports_missing_named_file(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "question1.txt").write_text("first", encoding="utf-8")
            plan = {
                "summary": "Read listed files",
                "partial_execution_policy": "best_effort",
                "steps": [
                    {
                        "id": "understand",
                        "tool": "understand_user_request",
                        "args": {
                            "user_request": "读取 question1.txt 和 question9.txt",
                            "input_files": "ATTACHED_FILE",
                        },
                    },
                    {
                        "id": "read_all",
                        "tool": "read_text_files",
                        "args": {"file_paths": "ATTACHED_FILE"},
                    },
                ],
            }
            result = Gene2DiseaseHeadlessRunner(allow_external_paths=True).execute_plan(
                plan,
                input_files=[str(root)],
                user_request="读取 question1.txt 和 question9.txt",
            )
            coverage = result["results"][1]["result"]["coverage"]
            self.assertEqual(coverage["consumed_count"], 1)
            self.assertEqual(coverage["requested_count"], 2)
            self.assertFalse(coverage["coverage_complete"])
            self.assertEqual(result["status"], "partially_completed")
            self.assertEqual(result["completion"]["completed_item_count"], 1)
            self.assertGreaterEqual(result["completion"]["incomplete_item_count"], 1)


if __name__ == "__main__":
    unittest.main()
