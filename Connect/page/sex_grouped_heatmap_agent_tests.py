import os
import tempfile
import unittest
from collections import OrderedDict

import numpy as np
import pandas as pd

from Connect.page.MainWindow import GeneDiseaseApp
from scripts.run_merged_common_gene_sex_annotation_heatmap import (
    DATASET_COLORS,
    GROUP_COLORS,
    SEX_COLORS,
    prepare_merged,
)


class SexGroupedHeatmapAgentTests(unittest.TestCase):
    def test_explicit_dataset_labels_override_numeric_result_folder_name(self):
        window = GeneDiseaseApp.__new__(GeneDiseaseApp)
        labels = window._ai_dataset_labels_for_result_paths(
            [
                r"D:\data\CPTAC_trans\Raw_Data_Analysis\pvalue_results.csv",
                r"D:\data\50081\Raw_Data_Analysis\pvalue_results.csv",
                r"D:\data\GSE31210\Raw_Data_Analysis\pvalue_results.csv",
            ],
            "dataset_labels=[CPTAC_trans,GSE50081,GSE31210]",
        )
        self.assertEqual(labels, ["CPTAC_trans", "GSE50081", "GSE31210"])

    def test_merged_heatmap_orders_male_then_female_before_within_sex_clustering(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            result_files = OrderedDict()
            expression_files = OrderedDict()
            metadata_files = OrderedDict()
            for label in ("D1", "D2"):
                result_path = os.path.join(temp_dir, f"{label}_results.csv")
                expression_path = os.path.join(temp_dir, f"{label}_expression.csv")
                metadata_path = os.path.join(temp_dir, f"{label}_metadata.csv")
                pd.DataFrame({
                    "gene_name": ["G1", "G2", "G3"],
                    "fdr": [0.01, 0.02, 0.20],
                    "pvalue": [0.001, 0.002, 0.2],
                }).to_csv(result_path, index=False)
                pd.DataFrame({
                    "gene_name": ["G1", "G2"],
                    "female_2": [1.0, 3.0],
                    "male_1": [3.0, 1.0],
                    "female_1": [2.0, 4.0],
                    "male_2": [4.0, 2.0],
                }).to_csv(expression_path, index=False)
                pd.DataFrame({
                    "sample": ["female_2", "male_1", "female_1", "male_2"],
                    "group": ["tumor", "tumor", "normal", "normal"],
                    "sex": ["Female", "Male", "Female", "Male"],
                }).to_csv(metadata_path, index=False)
                result_files[label] = result_path
                expression_files[label] = expression_path
                metadata_files[label] = metadata_path

            _, metadata, _, _, column_linkages = prepare_merged(
                result_files, expression_files, metadata_files, 0.05
            )
            observed = metadata[["sex", "group", "dataset"]].values.tolist()
            self.assertEqual(observed, [
                ["Male", "tumor", "D1"],
                ["Male", "tumor", "D2"],
                ["Male", "normal", "Shared Control"],
                ["Female", "tumor", "D1"],
                ["Female", "tumor", "D2"],
                ["Female", "normal", "Shared Control"],
            ])
            self.assertEqual(metadata["is_shared_control"].sum(), 2)
            self.assertEqual(
                [item[0] for item in column_linkages],
                [
                    "Male::tumor::D1", "Male::tumor::D2",
                    "Male::normal::Shared Control",
                    "Female::tumor::D1", "Female::tumor::D2",
                    "Female::normal::Shared Control",
                ],
            )

    def test_merged_heatmap_can_order_dataset_then_control_tumor_with_sex_annotation_only(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            result_files = OrderedDict()
            expression_files = OrderedDict()
            metadata_files = OrderedDict()
            for label in ("D1", "D2"):
                result_path = os.path.join(temp_dir, f"{label}_results.csv")
                expression_path = os.path.join(temp_dir, f"{label}_expression.csv")
                metadata_path = os.path.join(temp_dir, f"{label}_metadata.csv")
                pd.DataFrame({
                    "gene_name": ["G1", "G2"],
                    "fdr": [0.01, 0.02],
                    "pvalue": [0.001, 0.002],
                }).to_csv(result_path, index=False)
                pd.DataFrame({
                    "gene_name": ["G1", "G2"],
                    "female_tumor": [1.0, 3.0],
                    "male_normal": [3.0, 1.0],
                    "female_normal": [2.0, 4.0],
                    "male_tumor": [4.0, 2.0],
                }).to_csv(expression_path, index=False)
                pd.DataFrame({
                    "sample": [
                        "female_tumor", "male_normal", "female_normal", "male_tumor"
                    ],
                    "group": ["tumor", "normal", "normal", "tumor"],
                    "sex": ["Female", "Male", "Female", "Male"],
                }).to_csv(metadata_path, index=False)
                result_files[label] = result_path
                expression_files[label] = expression_path
                metadata_files[label] = metadata_path

            _, metadata, _, _, column_linkages = prepare_merged(
                result_files,
                expression_files,
                metadata_files,
                0.05,
                column_order_mode="dataset_group",
                deduplicate_shared_controls=False,
            )
            observed_blocks = list(dict.fromkeys(
                zip(metadata["dataset"].tolist(), metadata["group"].tolist())
            ))
            self.assertEqual(observed_blocks, [
                ("D1", "normal"), ("D1", "tumor"),
                ("D2", "normal"), ("D2", "tumor"),
            ])
            self.assertEqual(metadata["is_shared_control"].sum(), 0)
            self.assertEqual(
                [item[0] for item in column_linkages],
                ["D1::normal", "D1::tumor", "D2::normal", "D2::tumor"],
            )

    def test_merged_heatmap_selected_genes_override_strict_common_fdr_filter(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            result_files = OrderedDict()
            expression_files = OrderedDict()
            metadata_files = OrderedDict()
            for label in ("D1", "D2"):
                result_path = os.path.join(temp_dir, f"{label}_results.csv")
                expression_path = os.path.join(temp_dir, f"{label}_expression.csv")
                metadata_path = os.path.join(temp_dir, f"{label}_metadata.csv")
                pd.DataFrame({
                    "gene_name": ["G1", "G2", "G3"],
                    "fdr": [0.01, 0.50, 0.80],
                    "pvalue": [0.001, 0.20, 0.40],
                }).to_csv(result_path, index=False)
                pd.DataFrame({
                    "gene_name": ["G1", "G2", "G3"],
                    "normal": [1.0, 2.0, 3.0],
                    "tumor": [3.0, 1.0, 4.0],
                }).to_csv(expression_path, index=False)
                pd.DataFrame({
                    "sample": ["normal", "tumor"],
                    "group": ["normal", "tumor"],
                    "sex": ["Male", "Female"],
                }).to_csv(metadata_path, index=False)
                result_files[label] = result_path
                expression_files[label] = expression_path
                metadata_files[label] = metadata_path

            matrix, metadata, presence, selected, _ = prepare_merged(
                result_files,
                expression_files,
                metadata_files,
                0.05,
                column_order_mode="dataset_group",
                deduplicate_shared_controls=False,
                selected_genes=["G3", "G2", "G1"],
            )
            self.assertEqual(selected, ["G3", "G2", "G1"])
            self.assertEqual(matrix.index.tolist(), ["G3", "G2", "G1"])
            self.assertEqual(set(presence["selection_mode"]), {"selected_genes"})
            self.assertEqual(
                list(dict.fromkeys(zip(metadata["dataset"], metadata["group"]))),
                [("D1", "normal"), ("D1", "tumor"),
                 ("D2", "normal"), ("D2", "tumor")],
            )

    def test_dataset_group_order_can_put_male_before_female_within_each_group(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            result_files = OrderedDict()
            expression_files = OrderedDict()
            metadata_files = OrderedDict()
            for label in ("D1", "D2"):
                result_path = os.path.join(temp_dir, f"{label}_results.csv")
                expression_path = os.path.join(temp_dir, f"{label}_expression.csv")
                metadata_path = os.path.join(temp_dir, f"{label}_metadata.csv")
                pd.DataFrame({
                    "gene_name": ["G1", "G2"], "fdr": [0.01, 0.02]
                }).to_csv(result_path, index=False)
                pd.DataFrame({
                    "gene_name": ["G1", "G2"],
                    "nf": [1.0, 2.0], "tm": [2.0, 1.0],
                    "nm": [1.5, 2.5], "tf": [2.5, 1.5],
                }).to_csv(expression_path, index=False)
                pd.DataFrame({
                    "sample": ["nf", "tm", "nm", "tf"],
                    "group": ["normal", "tumor", "normal", "tumor"],
                    "sex": ["Female", "Male", "Male", "Female"],
                }).to_csv(metadata_path, index=False)
                result_files[label] = result_path
                expression_files[label] = expression_path
                metadata_files[label] = metadata_path

            _, metadata, _, _, linkages = prepare_merged(
                result_files,
                expression_files,
                metadata_files,
                0.05,
                column_order_mode="dataset_group",
                deduplicate_shared_controls=False,
                sex_order_within_group=True,
            )
            observed = list(dict.fromkeys(zip(
                metadata["dataset"], metadata["group"], metadata["sex"]
            )))
            self.assertEqual(observed, [
                ("D1", "normal", "Male"), ("D1", "normal", "Female"),
                ("D1", "tumor", "Male"), ("D1", "tumor", "Female"),
                ("D2", "normal", "Male"), ("D2", "normal", "Female"),
                ("D2", "tumor", "Male"), ("D2", "tumor", "Female"),
            ])
            self.assertEqual([item[0] for item in linkages], [
                "D1::normal::Male", "D1::normal::Female",
                "D1::tumor::Male", "D1::tumor::Female",
                "D2::normal::Male", "D2::normal::Female",
                "D2::tumor::Male", "D2::tumor::Female",
            ])

    def test_annotation_track_palettes_do_not_reuse_exact_colors(self):
        dataset = {value.casefold() for value in DATASET_COLORS.values()}
        group = {value.casefold() for value in GROUP_COLORS.values()}
        sex = {value.casefold() for value in SEX_COLORS.values()}
        self.assertFalse(dataset & group)
        self.assertFalse(dataset & sex)
        self.assertFalse(group & sex)

    def test_explicit_merged_heatmap_keeps_all_ordered_file_bindings(self):
        question = """
请调用 generate_visualization_plot。
plot_type=multi_dataset_sex_annotated_expression_heatmap
file_path=C:\\inputs\\cptac_expression.csv
dataset_labels=[CPTAC,GSE50081,GSE31210]
result_files=[C:\\results\\cptac.csv,C:\\results\\gse50081.csv,C:\\results\\gse31210.csv]
expression_files=[C:\\inputs\\cptac_expression.csv,C:\\inputs\\gse50081_expression.csv,C:\\inputs\\gse31210_expression.csv]
metadata_files=[C:\\inputs\\cptac_metadata.csv,C:\\inputs\\gse50081_metadata.csv,C:\\inputs\\gse31210_metadata.csv]
fdr_threshold=0.05
max_genes=100000
show_row_labels=false
show_dendrograms=false
export_formats=[png,pdf,svg]
dpi=300
"""
        window = GeneDiseaseApp.__new__(GeneDiseaseApp)
        plan = window._build_ai_explicit_visualization_plan(question)
        self.assertEqual(len(plan["steps"]), 1)
        step = plan["steps"][0]
        self.assertEqual(step["tool"], "generate_visualization_plot")
        self.assertEqual(
            step["args"]["dataset_labels"],
            ["CPTAC", "GSE50081", "GSE31210"],
        )
        self.assertEqual(len(step["args"]["result_files"]), 3)
        self.assertEqual(len(step["args"]["expression_files"]), 3)
        self.assertEqual(len(step["args"]["metadata_files"]), 3)
        self.assertEqual(step["args"]["max_genes"], 100000)
        self.assertFalse(step["args"]["show_row_labels"])
        self.assertFalse(step["args"]["show_dendrograms"])
        self.assertNotIn("depends_on", step)

    def test_multiline_explicit_merged_heatmap_keeps_paths_and_layout_parameters(self):
        question = r"""
请调用generate_visualization_plot，只生成一张三数据集合并的全量样本表达热图。
plot_type=multi_dataset_sex_annotated_expression_heatmap
dataset_labels=[CPTAC_trans,GSE50081,GSE31210]
result_files=[
D:\输出结果\多组学（old）\数据对比1v1\CPTAC_trans\Raw_Data_Analysis\pvalue_results.csv,
D:\输出结果\多组学（old）\数据对比1v1\50081\Raw_Data_Analysis\pvalue_results.csv,
D:\输出结果\多组学（old）\数据对比1v1\GSE31210\Raw_Data_Analysis\pvalue_results.csv
]
expression_files=[
D:\输出结果\多组学（old）\数据对比1v1\CPTAC_trans\Visualization_Plotting\Expression_QC\Heatmap\heatmap_matrix.csv,
D:\输出结果\多组学（old）\数据对比1v1\50081\Visualization_Plotting\Expression_QC\Heatmap\heatmap_matrix.csv,
D:\输出结果\多组学（old）\数据对比1v1\GSE31210\Visualization_Plotting\Expression_QC\Heatmap\heatmap_matrix.csv
]
metadata_files=[
C:\inputs\CPTAC_trans_sex_metadata.csv,
C:\inputs\GSE50081_sex_metadata.csv,
C:\inputs\GSE31210_sex_metadata.csv
]
column_order_mode=dataset_group
deduplicate_shared_controls=false
max_genes=100000
show_row_labels=false
show_dendrograms=false
export_formats=[png,pdf,svg]
"""
        window = GeneDiseaseApp.__new__(GeneDiseaseApp)
        plan = window._build_ai_explicit_visualization_plan(question)
        self.assertEqual(len(plan["steps"]), 1)
        step = plan["steps"][0]
        self.assertEqual(len(step["args"]["result_files"]), 3)
        self.assertEqual(len(step["args"]["expression_files"]), 3)
        self.assertEqual(len(step["args"]["metadata_files"]), 3)
        self.assertIn("多组学（old）", step["args"]["result_files"][0])
        self.assertEqual(
            step["args"]["file_path"], step["args"]["expression_files"][0]
        )
        self.assertEqual(step["args"]["column_order_mode"], "dataset_group")
        self.assertFalse(step["args"]["deduplicate_shared_controls"])
        self.assertEqual(plan["partial_execution_policy"], "stop_on_error")
        self.assertNotIn("depends_on", step)

    def test_explicit_merged_heatmap_keeps_selected_gene_file_binding(self):
        question = r"""
请调用generate_visualization_plot。
plot_type=multi_dataset_sex_annotated_expression_heatmap
dataset_labels=[CPTAC_trans,GSE31210_count]
result_files=[C:\results\cptac.csv,C:\results\gse31210.csv]
expression_files=[C:\inputs\cptac_expression.csv,C:\inputs\gse31210_expression.csv]
metadata_files=[C:\inputs\cptac_metadata.csv,C:\inputs\gse31210_metadata.csv]
selected_genes_file=C:\results\top_key_genes.csv
selected_genes_col=gene
column_order_mode=dataset_group
max_genes=10
show_row_labels=true
export_formats=[png,pdf,svg]
"""
        window = GeneDiseaseApp.__new__(GeneDiseaseApp)
        plan = window._build_ai_explicit_visualization_plan(question)
        step = plan["steps"][0]
        self.assertEqual(
            step["args"]["selected_genes_file"],
            r"C:\results\top_key_genes.csv",
        )
        self.assertEqual(step["args"]["selected_genes_col"], "gene")
        self.assertEqual(step["args"]["max_genes"], 10)
        self.assertTrue(step["args"]["show_row_labels"])

    def test_natural_request_builds_geo_steps_and_audits_unmapped_cptac(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            files = []
            for label in ("CPTAC_Trans", "GSE50081", "GSE31210"):
                raw_dir = os.path.join(temp_dir, label, "Raw_Data_Analysis")
                heatmap_dir = os.path.join(
                    temp_dir, label, "Visualization_Plotting", "Expression_QC", "Heatmap"
                )
                os.makedirs(raw_dir)
                os.makedirs(heatmap_dir)
                result_path = os.path.join(raw_dir, "pvalue_results.csv")
                pd.DataFrame({
                    "gene_name": ["G1", "G2"], "padj": [0.01, 0.02],
                    "pvalue": [0.001, 0.002], "log2fc": [1.0, -1.0],
                }).to_csv(result_path, index=False)
                pd.DataFrame({
                    "feature_name": ["G1", "G2"],
                    "tumor1": [1.0, 2.0], "normal1": [2.0, 1.0],
                }).to_csv(os.path.join(heatmap_dir, "heatmap_matrix.csv"), index=False)
                files.append(result_path)

            for label in ("GSE50081", "GSE31210"):
                metadata_path = os.path.join(temp_dir, f"{label}_series_matrix.txt")
                with open(metadata_path, "w", encoding="utf-8") as handle:
                    handle.write('!Sample_geo_accession\t"GSM1"\t"GSM2"\n')
                files.append(metadata_path)
            sample_map = os.path.join(temp_dir, "GSE50081_sample_groups.csv")
            pd.DataFrame({
                "original_sample": ["GSM1", "GSM2"],
                "new_sample": ["tumor1", "normal1"],
            }).to_csv(sample_map, index=False)
            reference = os.path.join(temp_dir, "GSE31210_expression_normalized.csv")
            pd.DataFrame({
                "Gene": ["G1", "G2"], "GSM1": [1.0, 2.0], "GSM2": [2.0, 1.0],
            }).to_csv(reference, index=False)
            files.extend([sample_map, reference])

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._get_ai_agent_input_files = lambda: list(files)
            window._extract_ai_agent_files_from_text = lambda text: []
            plan = window._build_ai_sex_grouped_expression_heatmap_plan(
                "按 Male 和 Female 先分组、再组内聚类绘制基因热图，FDR<0.05；"
                "PDC000149 PDC000153 PDC000154 PDC000155 PDC000224 PDC000225 PDC000627"
            )
            plot_steps = [
                step for step in plan["steps"]
                if step.get("tool") == "generate_visualization_plot"
            ]
            self.assertEqual(len(plot_steps), 2)
            self.assertTrue(all(
                step["args"]["plot_type"] == "sex_grouped_expression_heatmap"
                for step in plot_steps
            ))
            self.assertTrue(any(
                "CPTAC" in item["requirement"]
                and "case-ID map" in item["reason"]
                for item in plan["unfulfilled_requirements"]
            ))

    def test_natural_merged_request_selects_dataset_control_tumor_order(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            files = []
            for label in ("CPTAC_trans", "GSE50081", "GSE31210"):
                raw_dir = os.path.join(temp_dir, label, "Raw_Data_Analysis")
                heatmap_dir = os.path.join(
                    temp_dir, label, "Visualization_Plotting", "Expression_QC", "Heatmap"
                )
                os.makedirs(raw_dir)
                os.makedirs(heatmap_dir)
                result_path = os.path.join(raw_dir, "pvalue_results.csv")
                expression_path = os.path.join(heatmap_dir, "heatmap_matrix.csv")
                metadata_path = os.path.join(temp_dir, f"{label}_sex_metadata.csv")
                pd.DataFrame({
                    "gene_name": ["G1", "G2"], "padj": [0.01, 0.02],
                    "pvalue": [0.001, 0.002], "log2fc": [1.0, -1.0],
                }).to_csv(result_path, index=False)
                pd.DataFrame({
                    "feature_name": ["G1", "G2"],
                    "normal1": [1.0, 2.0], "tumor1": [2.0, 1.0],
                }).to_csv(expression_path, index=False)
                pd.DataFrame({
                    "sample": ["normal1", "tumor1"],
                    "group": ["normal", "tumor"],
                    "sex": ["Male", "Female"],
                }).to_csv(metadata_path, index=False)
                files.extend([result_path, expression_path, metadata_path])

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._get_ai_agent_input_files = lambda: list(files)
            window._extract_ai_agent_files_from_text = lambda text: []
            plan = window._build_ai_sex_grouped_expression_heatmap_plan(
                "绘制一张多数据集合并全基因热图，每个数据集Control在前、Tumor在后；"
                "Sex只作顶部色条注释，不参与排序或聚类。"
            )
            plot_step = next(
                step for step in plan["steps"]
                if step.get("tool") == "generate_visualization_plot"
            )
            self.assertEqual(plot_step["args"]["column_order_mode"], "dataset_group")
            self.assertFalse(plot_step["args"]["deduplicate_shared_controls"])
            self.assertEqual(plot_step["args"]["max_genes"], 100000)

    def test_agent_plot_exports_sex_mapping_and_orders(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            expression_path = os.path.join(temp_dir, "expression.csv")
            metadata_path = os.path.join(temp_dir, "metadata.csv")
            rng = np.random.default_rng(7)
            expression = pd.DataFrame({
                "feature_name": [f"G{i}" for i in range(20)],
                "GSM1": rng.normal(size=20),
                "GSM2": rng.normal(size=20),
                "GSM3": rng.normal(size=20),
                "GSM4": rng.normal(size=20),
            })
            expression.to_csv(expression_path, index=False)
            pd.DataFrame({
                "sample_id": ["GSM1", "GSM2", "GSM3", "GSM4"],
                "sex": ["M", "F", "M", "F"],
            }).to_csv(metadata_path, index=False)

            window = GeneDiseaseApp.__new__(GeneDiseaseApp)
            window._merge_ai_agent_args_with_user_params = lambda args: dict(args)
            window._prepare_ai_agent_table_input = lambda *args, **kwargs: (
                expression_path, pd.read_csv(expression_path), [expression_path]
            )
            window._resolve_ai_agent_file_arg = lambda value, state: value
            result = window._ai_tool_generate_visualization_plot(
                {
                    "plot_type": "sex_grouped_expression_heatmap",
                    "file_path": expression_path,
                    "metadata_file": metadata_path,
                    "selected_genes": [f"G{i}" for i in range(12)],
                    "cluster_method": "average",
                    "cluster_metric": "euclidean",
                    "export_formats": ["png"],
                },
                {"task_dir": temp_dir},
                lambda message: None,
            )

            basenames = {os.path.basename(path) for path in result["files"]}
            self.assertIn("sex_grouped_expression_heatmap.png", basenames)
            self.assertIn("sex_metadata.csv", basenames)
            self.assertIn("sex_sample_mapping_audit.csv", basenames)
            self.assertIn("sex_grouped_sample_order.csv", basenames)
            self.assertIn("sex_grouped_gene_row_order.csv", basenames)
            self.assertIn("sex_grouped_zscore_matrix.csv", basenames)
            self.assertIn("sex_grouped_heatmap_parameters.json", basenames)
            order = pd.read_csv(os.path.join(temp_dir, "sex_grouped_sample_order.csv"))
            self.assertEqual(order["sex"].tolist(), ["Male", "Male", "Female", "Female"])


if __name__ == "__main__":
    unittest.main()
