import json
import tempfile
import unittest
from pathlib import Path

from Connect.agent.analysis_spec import build_analysis_spec
from Connect.agent.outcomes import build_completion_summary
from Connect.agent.requirement_parser import parse_requirement_spec
from Connect.agent.resource_versioning import (
    audit_resource_requirement,
    build_resource_version_audits,
    describe_resource_usage,
    discover_tool_resource_usages,
    parse_resource_requirements,
)


class ResourceVersionRequirementTests(unittest.TestCase):
    def test_kegg_year_is_structured_and_not_a_gene(self):
        spec = parse_requirement_spec("请使用 KEGG2002 版本做通路富集；没有时可以继续使用当前版本。")
        self.assertEqual(spec.resource_requirements[0]["resource"], "KEGG")
        self.assertEqual(spec.resource_requirements[0]["requested_version"], "2002")
        self.assertTrue(spec.resource_requirements[0]["allow_fallback"])
        genes = [item["value"] for item in spec.target_entities if item.get("type") == "gene_or_protein"]
        self.assertNotIn("KEGG2002", genes)

    def test_chinese_reversed_version_form_is_supported(self):
        requirements = parse_resource_requirements("使用2002版KEGG进行分析")
        self.assertEqual(requirements[0]["requested_version"], "2002")

    def test_go_collection_and_version_are_preserved(self):
        requirement = parse_resource_requirements("Use GO_Biological_Process_2021 for enrichment.")[0]
        self.assertEqual(requirement["resource"], "GO")
        self.assertEqual(requirement["collection"], "GO Biological Process")
        self.assertEqual(requirement["requested_version"], "2021")

    def test_explicit_no_fallback_is_strict(self):
        requirement = parse_resource_requirements(
            "必须严格使用 Reactome_2022，不得替代；没有精确版本则停止。"
        )[0]
        self.assertTrue(requirement["strict"])
        self.assertFalse(requirement["allow_fallback"])
        self.assertEqual(requirement["fallback_policy"], "require_exact")


class ResourceVersionAuditTests(unittest.TestCase):
    def test_historical_kegg_against_current_continues_with_upload_notice(self):
        requirement = parse_resource_requirements("请使用 KEGG2002 版本做富集")[0]
        usage = describe_resource_usage(
            "KEGG",
            actual_version="bundled_current",
            source_label="内置当前 KEGG 资源",
        )
        audit = audit_resource_requirement(requirement, usage, language="zh")
        self.assertEqual(audit["status"], "version_mismatch")
        self.assertTrue(audit["allow_fallback"])
        self.assertIn("并非由用户指定的 KEGG 2002", audit["notice"])
        self.assertIn("请上传", audit["next_action"])

    def test_sidecar_manifest_can_verify_exact_version(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            gmt = Path(temp_dir) / "pathways.gmt"
            gmt.write_text("term\tdescription\tTP53\n", encoding="utf-8")
            manifest = Path(str(gmt) + ".manifest.json")
            manifest.write_text(
                json.dumps({"database": "KEGG", "release": "2002"}),
                encoding="utf-8",
            )
            usage = describe_resource_usage("KEGG", resource_file=gmt)
            requirement = parse_resource_requirements("Use KEGG2002.")[0]
            audit = audit_resource_requirement(requirement, usage)
            self.assertEqual(audit["status"], "matched")
            self.assertEqual(usage["metadata_file"], str(manifest))

    def test_pathway_parameter_record_discovers_actual_builtin_kegg(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            params = Path(temp_dir) / "pathway_enrichment_parameters.json"
            params.write_text(json.dumps({
                "gene_set_collection": "KEGG",
                "gene_sets_source": "Built-in Human KEGG gene sets",
                "gmt_file": str(Path(temp_dir) / "gene_sets_used_builtin_hsa_kegg.gmt"),
            }), encoding="utf-8")
            usages = discover_tool_resource_usages(
                "run_pathway_enrichment",
                {},
                {"files": [str(params)]},
                {},
            )
            self.assertEqual(usages[0]["resource"], "KEGG")
            self.assertEqual(usages[0]["actual_version"], "bundled_current")

    def test_analysis_spec_keeps_default_version_fallback_non_blocking(self):
        spec = build_analysis_spec(
            "Use Reactome_2022 and report the top pathway.",
            execution_contract={
                "resource_usages": [{
                    "resource": "Reactome",
                    "actual_version": "97",
                    "source_label": "bundled Reactome GMT",
                }],
            },
        )
        self.assertFalse(spec["execution_mismatches"])
        self.assertEqual(spec["resource_version_audits"][0]["status"], "version_mismatch")
        self.assertIn("upload", spec["resource_version_warnings"][0].lower())

    def test_completion_summary_reports_warning_without_downgrading_run(self):
        requirement = parse_resource_requirements("Use KEGG2002.")[0]
        audit = build_resource_version_audits(
            [requirement],
            [describe_resource_usage("KEGG", actual_version="bundled_current")],
        )[0]
        completion = build_completion_summary(
            {"steps": [{"id": "enrich", "tool": "run_pathway_enrichment"}]},
            [{
                "step_id": "enrich",
                "tool": "run_pathway_enrichment",
                "result": {"status": "completed", "resource_version_audits": [audit]},
            }],
        )
        self.assertEqual(completion["status"], "completed")
        self.assertEqual(completion["warning_count"], 1)
        self.assertEqual(completion["warnings"][0]["category"], "resource_version")

    def test_completion_summary_finds_nested_task_resource_audit(self):
        audit = build_resource_version_audits(
            parse_resource_requirements("Use GO_Biological_Process_2021."),
            [describe_resource_usage("GO", actual_version="current")],
        )[0]
        completion = build_completion_summary(
            {"steps": [{"id": "tasks", "tool": "solve_task_collection"}]},
            [{
                "step_id": "tasks",
                "tool": "solve_task_collection",
                "result": {
                    "status": "completed",
                    "data": {"tasks": [{"analysis_spec": {"resource_version_audits": [audit]}}]},
                },
            }],
        )
        self.assertEqual(completion["status"], "completed")
        self.assertEqual(completion["warning_count"], 1)
        self.assertIn("GO", completion["warnings"][0]["message"])


if __name__ == "__main__":
    unittest.main()
