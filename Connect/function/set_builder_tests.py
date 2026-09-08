from pathlib import Path
import tempfile
import unittest

import pandas as pd

from Connect.agent.schemas import AGENT_TOOL_SCHEMAS
from Connect.function.set_builder import build_filtered_element_set


class SetBuilderFilteringTest(unittest.TestCase):
    def test_numeric_filters_and_requested_elements_are_auditable(self):
        frame = pd.DataFrame(
            {
                "gene": ["tp53", "EGFR", "MYC", "TP53", None],
                "pvalue": [0.01, 0.04, 0.20, 0.03, 0.001],
                "log2fc": [1.2, -0.4, 2.0, 1.5, 3.0],
            }
        )
        members, rows, audit = build_filtered_element_set(
            frame,
            set_name="selected",
            element_col="gene",
            filters=[
                {"column": "pvalue", "operator": "<", "value": 0.05},
                {"column": "log2fc", "operator": "abs>=", "value": 1.0},
            ],
            include_elements=["TP53", "NOT_PRESENT"],
            case_mode="upper",
        )

        self.assertEqual(members, ["TP53"])
        self.assertEqual(rows["element"].tolist(), ["TP53", "TP53"])
        self.assertEqual(audit["unique_elements"], 1)
        self.assertEqual(audit["duplicate_element_rows_removed"], 1)
        self.assertEqual(audit["missing_requested_elements"], ["NOT_PRESENT"])

    def test_greater_than_and_or_filters_are_supported_without_significance_relabeling(self):
        frame = pd.DataFrame(
            {
                "feature": ["A", "B", "C", "D"],
                "p": [0.01, 0.20, 0.30, 0.04],
                "status": ["keep", "drop", "keep", "drop"],
            }
        )
        members, _, audit = build_filtered_element_set(
            frame,
            set_name="explicit_range",
            element_col="feature",
            filters=[
                {"column": "p", "operator": ">", "value": 0.05},
                {"column": "status", "operator": "==", "value": "keep"},
            ],
            filter_logic="or",
        )

        self.assertEqual(members, ["A", "B", "C"])
        self.assertEqual([item["operator"] for item in audit["filters"]], ["gt", "eq"])

    def test_missing_requested_column_fails_instead_of_guessing(self):
        with self.assertRaisesRegex(ValueError, "Requested element column was not found"):
            build_filtered_element_set(
                pd.DataFrame({"gene": ["A", "B"]}),
                set_name="bad",
                element_col="wrong_gene_column",
            )


class SetPlotAgentSurfaceTest(unittest.TestCase):
    def test_schema_exposes_exact_set_construction(self):
        schema = AGENT_TOOL_SCHEMAS["generate_visualization_plot"]["inputSchema"]
        properties = schema["properties"]
        self.assertIn("set_definitions", properties)
        self.assertIn("file_paths", properties)
        self.assertIn("include_elements", properties)
        self.assertEqual(schema["required"], ["plot_type"])

    def test_headless_agent_builds_and_draws_venn_and_upset(self):
        from Connect.agent.headless import Gene2DiseaseHeadlessRunner

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            sources = []
            tables = [
                pd.DataFrame(
                    {
                        "gene_name": ["TP53", "EGFR", "MYC", "BRCA1"],
                        "pvalue": [0.01, 0.03, 0.20, 0.001],
                        "log2fc": [1.2, -0.8, 2.0, 0.3],
                    }
                ),
                pd.DataFrame(
                    {
                        "gene_name": ["TP53", "EGFR", "MYC", "AKT1"],
                        "pvalue": [0.20, 0.01, 0.30, 0.60],
                        "log2fc": [1.0, -1.5, 0.2, 2.1],
                    }
                ),
                pd.DataFrame(
                    {
                        "gene_name": ["TP53", "MYC", "BRCA1", "AKT1"],
                        "pvalue": [0.02, 0.03, 0.40, 0.01],
                        "log2fc": [1.4, -1.2, 0.1, 1.8],
                    }
                ),
            ]
            for index, table in enumerate(tables, 1):
                path = root / f"comparison_{index}.csv"
                table.to_csv(path, index=False)
                sources.append(str(path))

            definitions = [
                {
                    "set_name": "Comparison_A",
                    "file_path": sources[0],
                    "element_col": "gene_name",
                    "filters": [{"column": "pvalue", "operator": "<", "value": 0.05}],
                },
                {
                    "set_name": "Comparison_B_p_gt_0.05",
                    "file_path": sources[1],
                    "element_col": "gene_name",
                    "filters": [{"column": "pvalue", "operator": ">", "value": 0.05}],
                    "exclude_elements": ["AKT1"],
                },
                {
                    "set_name": "Comparison_C",
                    "file_path": sources[2],
                    "element_col": "gene_name",
                    "filters": [
                        {"column": "pvalue", "operator": "<", "value": 0.05},
                        {"column": "log2fc", "operator": "abs>=", "value": 1.0},
                    ],
                },
            ]
            plan = {
                "summary": "Filtered Venn and UpSet smoke test",
                "steps": [
                    {
                        "id": "venn",
                        "tool": "generate_visualization_plot",
                        "args": {
                            "plot_type": "venn",
                            "set_definitions": definitions,
                            "case_mode": "upper",
                            "export_formats": ["png"],
                        },
                    },
                    {
                        "id": "upset",
                        "tool": "generate_visualization_plot",
                        "args": {
                            "plot_type": "upset",
                            "set_definitions": definitions,
                            "case_mode": "upper",
                            "export_formats": ["png"],
                        },
                    },
                ],
            }
            runner = Gene2DiseaseHeadlessRunner(
                output_root=str(root / "outputs"),
                allow_external_paths=True,
            )
            result = runner.call_tool(
                "run_agent_plan",
                plan,
                input_files=sources,
                user_request="Draw filtered Venn and UpSet plots",
            )

            self.assertEqual(result["status"], "completed")
            output_paths = [Path(path) for path in result["output_files"]]
            basenames = {path.name for path in output_paths}
            for expected in (
                "venn.png",
                "upset.png",
                "venn_set_members.csv",
                "upset_set_members.csv",
                "venn_set_filter_audit.csv",
                "upset_set_filter_audit.csv",
                "venn_region_members.csv",
                "upset_intersections.csv",
            ):
                self.assertIn(expected, basenames)

            members_path = next(path for path in output_paths if path.name == "venn_set_members.csv")
            members = pd.read_csv(members_path)
            observed = {
                set_name: set(group["element"].astype(str))
                for set_name, group in members.groupby("set_name")
            }
            self.assertEqual(observed["Comparison_A"], {"TP53", "EGFR", "BRCA1"})
            self.assertEqual(observed["Comparison_B_p_gt_0.05"], {"TP53", "MYC"})
            self.assertEqual(observed["Comparison_C"], {"TP53", "MYC", "AKT1"})
            for image_name in ("venn.png", "upset.png"):
                image_path = next(path for path in output_paths if path.name == image_name)
                self.assertGreater(image_path.stat().st_size, 1000)


if __name__ == "__main__":
    unittest.main()
