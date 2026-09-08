from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from Connect.agent.data_contracts import RequirementSpec, SourceRecord, UnderstandingReport
from Connect.agent.headless import Gene2DiseaseHeadlessRunner
from Connect.agent.requirement_parser import parse_requirement_spec, requirement_spec_to_legacy_intent
from Connect.agent.schemas import AGENT_TOOL_SCHEMAS
from Connect.agent.source_resolver import extract_source_references, resolve_input_sources
from Connect.agent.task_understanding import (
    classify_input_file,
    extract_task_intent,
    inspect_task_collection,
    understand_user_request,
)


class DataContractTests(unittest.TestCase):
    def test_requirement_mapping_is_normalized_and_json_safe(self):
        spec = RequirementSpec.from_mapping({
            "action": "lookup",
            "rounding_digits": "2",
            "confidence": 4,
            "explicit_source_hints": ["data.csv", "data.csv"],
        })
        self.assertEqual(spec.rounding_digits, 2)
        self.assertEqual(spec.confidence, 1.0)
        self.assertEqual(spec.explicit_source_hints, ["data.csv"])
        self.assertEqual(spec.to_dict()["schema_version"], "2.0")

    def test_understanding_report_serializes_nested_contracts(self):
        source = SourceRecord(
            source_id="src_1",
            declared_value="data.rds",
            resolved_path="data.rds",
            source_origin="direct",
            source_type="file",
            extension=".rds",
            detected_format="r_serialized_single_object",
            exists=True,
            readable=True,
            inside_authorized_root=True,
            status="resolved",
        )
        result = UnderstandingReport(requirement=RequirementSpec(action="inspect"), sources=[source]).to_dict()
        self.assertEqual(result["requirement"]["action"], "inspect")
        self.assertEqual(result["sources"][0]["detected_format"], "r_serialized_single_object")

    def test_invalid_requirement_mapping_degrades_to_defaults(self):
        spec = RequirementSpec.from_mapping(["not", "an", "object"])
        self.assertEqual(spec.action, "unknown")


class RequirementParserTests(unittest.TestCase):
    def test_pca_pc1_metric_and_log10_workflow_are_preserved(self):
        question = (
            "After performing PCA on the log10-transformed expression matrix with pseudocount of 1, "
            "what percentage of total variance is explained by the first principal component?"
        )
        intent = extract_task_intent(question)
        self.assertEqual(intent["primary_metric"]["name"], "pca_pc1_variance_percent")
        self.assertEqual(intent["pca"]["preprocessing"]["apply_transform"], "log10p1")
        self.assertEqual(intent["pca"]["variance_denominator"]["mode"], "all")

    def test_chinese_request_extracts_metric_rounding_entity_and_source(self):
        spec = parse_requirement_spec("从 results.xlsx 中提取基因 TP53 的 adjusted p-value，保留两位小数")
        self.assertEqual(spec.action, "extract")
        self.assertEqual(spec.requested_metrics[0]["name"], "adjusted_pvalue")
        self.assertEqual(spec.rounding_digits, 2)
        self.assertIn("results.xlsx", spec.explicit_source_hints)
        self.assertIn("TP53", [item["value"] for item in spec.target_entities])

    def test_full_width_parentheses_are_preserved_in_windows_source_path(self):
        path = (
            r"D:\输出结果\多组学（old）\数据对比1v1\50081\Raw_Data_Analysis"
            r"\pvalue_results.csv"
        )
        spec = parse_requirement_spec(f"读取并分析：{path}")
        self.assertIn(path, spec.explicit_source_hints)
        self.assertIn(path, spec.source_selection["explicit_paths"])
        self.assertNotIn(
            path.replace("（old）", "(old)"),
            spec.source_selection["explicit_paths"],
        )

    def test_first_multiline_input_array_member_is_not_mistaken_for_output(self):
        paths = [
            r"D:\output\multiomics（old）\CPTAC_trans\pvalue_results.csv",
            r"D:\output\multiomics（old）\GSE50081\pvalue_results.csv",
            r"D:\output\multiomics（old）\GSE31210\pvalue_results.csv",
        ]
        request = (
            "Only generate one heatmap.\n"
            "result_files=[\n"
            + ",\n".join(paths)
            + "\n]"
        )
        spec = parse_requirement_spec(request)
        self.assertEqual(paths, spec.source_selection["explicit_paths"])

    def test_comparison_direction_is_preserved(self):
        spec = parse_requirement_spec("Tumor samples compared with normal samples; report log2FC.")
        self.assertEqual(spec.action, "compare")
        self.assertEqual(spec.comparison["numerator_or_test"].lower(), "tumor")
        self.assertEqual(spec.comparison["denominator_or_reference"].lower(), "normal")
        self.assertEqual(spec.requested_metrics[0]["name"], "log2_fold_change")

    def test_model_proposal_fills_missing_field_but_explicit_text_wins(self):
        spec = parse_requirement_spec(
            "计算相关性并保留三位小数",
            model_spec={"action": "summarize", "rounding_digits": 5, "requested_output": "report", "confidence": 0.9},
        )
        self.assertEqual(spec.action, "calculate")
        self.assertEqual(spec.rounding_digits, 3)
        self.assertEqual(spec.requested_output, "report")
        self.assertEqual(spec.parser_source, "hybrid")

    def test_invalid_model_proposal_is_ignored_without_crashing(self):
        spec = parse_requirement_spec("Inspect data.csv", model_spec=["invalid"])
        self.assertEqual(spec.action, "inspect")
        self.assertEqual(spec.ambiguities[-1]["field"], "model_spec")

    def test_legacy_adapter_keeps_existing_primary_metric_shape(self):
        legacy = requirement_spec_to_legacy_intent(parse_requirement_spec("What is the FDR for gene MYC?"))
        self.assertEqual(legacy["operation"], "table_lookup")
        self.assertEqual(legacy["primary_metric"]["name"], "adjusted_pvalue")
        self.assertIn("MYC", legacy["target_entities"]["genes_or_proteins"])

    def test_primary_imperative_wins_over_comparison_context_and_filters_are_kept(self):
        spec = parse_requirement_spec("Extract log2FC comparing tumor with normal where FDR <= 0.05; return top 20.")
        self.assertEqual(spec.action, "extract")
        self.assertEqual(spec.filters[0]["operator"], "<=")
        self.assertEqual(spec.filters[1], {"field": "rank", "operator": "top_n", "value": 20, "explicit": True})

    def test_bix_style_question_keeps_target_contrast_and_rounding(self):
        spec = parse_requirement_spec(
            "What is the log2 fold change value rounded to 2 decimal points for mexG expression "
            "in ΔrhlI (strain #97) compared to wt (strain #1)?\n[question.txt]"
        )
        self.assertEqual(spec.rounding_digits, 2)
        self.assertIn("mexG", [item["value"] for item in spec.target_entities])
        self.assertEqual(spec.comparison["numerator_or_test"], "ΔrhlI (strain #97)")
        self.assertEqual(spec.comparison["denominator_or_reference"], "wt (strain #1)")
        self.assertNotIn("[question.txt", spec.explicit_source_hints)
        self.assertNotIn("question.txt", spec.explicit_source_hints)

    def test_requested_output_artifact_is_not_treated_as_an_input_source(self):
        request = (
            r"- file_path: C:\work\primary.csv" "\n"
            r"- secondary_file: C:\work\secondary.csv" "\n"
            "返回三种图像、displayed_markers.csv、参数记录和人工复现说明。"
        )
        spec = parse_requirement_spec(request)
        self.assertEqual(
            [r"C:\work\primary.csv", r"C:\work\secondary.csv"],
            spec.source_selection["explicit_paths"],
        )
        self.assertNotIn("displayed_markers.csv", spec.source_selection["explicit_paths"])


class SourceResolverTests(unittest.TestCase):
    def test_generated_run_directory_is_excluded_from_inventory(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            generated = root / "_biomedagent_runs" / "batch_1"
            generated.mkdir(parents=True)
            (generated / "task.txt").write_text("generated trace", encoding="utf-8")
            (generated / "large.csv").write_text("x\n1\n", encoding="utf-8")
            (root / "data.csv").write_text("x\n2\n", encoding="utf-8")
            result = resolve_input_sources([root])
            resolved_names = {Path(item["resolved_path"]).name for item in result["sources"]}
            self.assertIn("data.csv", resolved_names)
            self.assertNotIn("large.csv", resolved_names)

    def test_target_named_scientific_data_is_not_mistaken_for_answer_key(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            data_dir = Path(temp_dir) / "data"
            data_dir.mkdir()
            target_list = data_dir / "target_orthologs.txt"
            target_list.write_text("1014314at2759\n", encoding="utf-8")
            archive = data_dir / "Animals.busco.zip"
            archive.write_bytes(b"PK\x05\x06" + b"\x00" * 18)
            self.assertEqual(classify_input_file(target_list)["kind"], "structured_data")
            self.assertEqual(classify_input_file(archive)["kind"], "structured_data")

    def test_json_relative_reference_is_resolved(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            data_dir = root / "data"
            data_dir.mkdir()
            table = data_dir / "table.csv"
            table.write_text("gene,value\nTP53,1\n", encoding="utf-8")
            manifest = root / "task.json"
            manifest.write_text(json.dumps({"data_file": "data/table.csv"}), encoding="utf-8")

            extracted = extract_source_references(manifest)
            self.assertEqual(extracted["references"][0]["declared_value"], "data/table.csv")
            result = resolve_input_sources([manifest], authorized_roots=[root])
            records = {Path(item["resolved_path"]).name: item for item in result["sources"]}
            self.assertEqual(records["table.csv"]["status"], "resolved")
            self.assertEqual(records["table.csv"]["detected_format"], "csv")

    def test_single_authorized_root_string_is_not_iterated_by_character(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            table = root / "table.csv"
            table.write_text("x\n1\n", encoding="utf-8")
            result = resolve_input_sources([table], authorized_roots=str(root))
            self.assertEqual(result["authorized_roots"], [str(root.resolve())])
            self.assertEqual(result["sources"][0]["status"], "resolved")

    def test_directory_inventory_marks_answer_key_as_excluded(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "data.rds").write_bytes(b"X\nplaceholder")
            (root / "answer_key.json").write_text('{"answer": 1}', encoding="utf-8")
            result = resolve_input_sources([root])
            by_name = {Path(item["resolved_path"]).name: item for item in result["sources"]}
            self.assertEqual(by_name["data.rds"]["detected_format"], "r_serialized_single_object")
            self.assertEqual(by_name["answer_key.json"]["status"], "excluded_by_policy")

    def test_reference_outside_authorized_root_is_not_probed(self):
        with tempfile.TemporaryDirectory() as root_dir, tempfile.TemporaryDirectory() as outside_dir:
            root = Path(root_dir)
            outside = Path(outside_dir) / "outside.csv"
            outside.write_text("x\n1\n", encoding="utf-8")
            manifest = root / "task.json"
            manifest.write_text(json.dumps({"data_file": str(outside)}), encoding="utf-8")
            result = resolve_input_sources([manifest], authorized_roots=[root])
            outside_record = next(item for item in result["sources"] if item["declared_value"] == str(outside))
            self.assertEqual(outside_record["status"], "outside_authorized_root")
            self.assertFalse(outside_record["readable"])
            self.assertIn("not probed", " ".join(outside_record["warnings"]))

    def test_remote_reference_is_reported_without_fetching(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            manifest = root / "task.json"
            manifest.write_text(json.dumps({"data_url": "https://example.org/data.csv"}), encoding="utf-8")
            result = resolve_input_sources([manifest], authorized_roots=[root])
            remote = next(item for item in result["sources"] if item["source_type"] == "remote_uri")
            self.assertEqual(remote["status"], "remote_reference_not_fetched")
            self.assertFalse(remote["readable"])

    def test_text_reference_does_not_absorb_surrounding_words(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            note = root / "README.md"
            note.write_text("Use data/results.csv and `folder/my file.csv`.", encoding="utf-8")
            values = [item["declared_value"] for item in extract_source_references(note)["references"]]
            self.assertIn("data/results.csv", values)
            self.assertIn("folder/my file.csv", values)
            self.assertNotIn("Use data/results.csv", values)

    def test_inline_requested_output_artifact_is_not_resolved_as_a_source(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            table = root / "primary.csv"
            table.write_text("x\n1\n", encoding="utf-8")
            result = resolve_input_sources(
                [table],
                task_text="使用 primary.csv 作图；返回图像、displayed_markers.csv 和参数记录。",
                authorized_roots=[root],
            )
            declared = [item["declared_value"] for item in result["sources"]]
            self.assertIn(str(table), declared)
            self.assertNotIn("displayed_markers.csv", declared)

    def test_compressed_rds_keeps_rds_format_classification(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            rds = root / "object.rds"
            rds.write_bytes(b"\x1f\x8bplaceholder")
            result = resolve_input_sources([rds])
            self.assertEqual(result["sources"][0]["detected_format"], "r_serialized_single_object")

    def test_stale_declared_directory_can_map_to_one_local_same_name_directory(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            local_data = root / "data"
            local_data.mkdir()
            declared = root.parent / "stale-export" / "data"
            manifest = root / "task.json"
            manifest.write_text(json.dumps({"local_data_dir": str(declared)}), encoding="utf-8")
            result = resolve_input_sources([manifest], authorized_roots=[root])
            mapped = next(item for item in result["sources"] if item["declared_value"] == str(declared))
            self.assertEqual(Path(mapped["resolved_path"]), local_data.resolve())
            self.assertEqual(mapped["status"], "resolved")
            self.assertIn("remapped", " ".join(mapped["warnings"]))


class UnderstandingIntegrationTests(unittest.TestCase):
    def test_collection_discovery_ignores_generated_run_tree(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            for name in ("request_a", "request_b"):
                task = root / name
                task.mkdir()
                (task / "question.txt").write_text("How many rows are present?", encoding="utf-8")
                (task / "data.csv").write_text("x\n1\n", encoding="utf-8")
            generated = root / "_biomedagent_runs" / "batch_1"
            generated.mkdir(parents=True)
            (generated / "question.txt").write_text("generated trace", encoding="utf-8")
            collection = inspect_task_collection(
                root,
                include_table_profiles=False,
                include_text_preview=False,
            )
            self.assertEqual(collection["task_count"], 2)
            self.assertEqual(
                {item["task_id"] for item in collection["tasks"]},
                {"request_a", "request_b"},
            )

    def test_understanding_exposes_requirement_and_source_resolution(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "question.txt").write_text(
                "What is the adjusted p-value for gene TP53 in results.csv?",
                encoding="utf-8",
            )
            (root / "results.csv").write_text("gene,padj\nTP53,0.01\n", encoding="utf-8")
            result = understand_user_request(
                user_request="读取这个目录并回答问题",
                task_dir=root,
                include_content_profiles=False,
            )
            self.assertEqual(result["schema_version"], "2.0")
            self.assertEqual(result["requirement_spec"]["requested_metrics"][0]["name"], "adjusted_pvalue")
            self.assertGreaterEqual(result["source_resolution"]["summary"]["resolved_count"], 2)
            self.assertEqual(
                result["structured_task_intent"]["primary_metric"]["name"],
                "adjusted_pvalue",
            )
            self.assertTrue(result["read_only"])

    def test_headless_state_and_schema_expose_stage1_results(self):
        properties = AGENT_TOOL_SCHEMAS["understand_user_request"]["inputSchema"]["properties"]
        self.assertIn("requirement_spec", properties)
        self.assertIn("resolve_source_references", properties)
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "data.csv").write_text("gene,pvalue\nMYC,0.02\n", encoding="utf-8")
            state = {"last_user_request": "What is the p-value for gene MYC?", "last_input_files": [str(root)]}
            runner = Gene2DiseaseHeadlessRunner(allow_external_paths=True)
            result = runner._execute_read_only_step("understand_user_request", {"include_content_profiles": False}, state)
            self.assertEqual(state["last_requirement_spec"]["requested_metrics"][0]["name"], "pvalue")
            self.assertGreaterEqual(state["last_source_resolution"]["summary"]["resolved_count"], 2)
            self.assertIn("last_source_resolution", result["state_updates"])


if __name__ == "__main__":
    unittest.main()
