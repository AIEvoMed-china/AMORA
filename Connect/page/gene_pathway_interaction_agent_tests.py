import os
import sys
import tempfile
import unittest

import pandas as pd


os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if PROJECT_ROOT not in sys.path:
    sys.path.insert(0, PROJECT_ROOT)

from PyQt5.QtWidgets import QApplication

from Connect.page.MainWindow import GeneDiseaseApp
from scripts.build_gene_pathway_interaction_network import (
    build_tables,
    create_network_figure,
)


class GenePathwayInteractionAgentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])
        cls.window = GeneDiseaseApp()

    @classmethod
    def tearDownClass(cls):
        cls.window.close()

    def test_generic_mapping_mode_exports_network_and_audit_tables(self):
        mapping = pd.DataFrame(
            {
                "gene_name": ["G1", "G1", "G2", "G3", "DROP"],
                "pathway": ["Path A", "Path B", "Path A", "Path B", "Path A"],
                "dataset": ["D1", "D1", "D2", "D2", "D1"],
                "log2fc": [1.5, 1.5, -1.2, 0.8, 4.0],
                "fdr": [0.01, 0.01, 0.02, 0.03, 0.20],
            }
        )
        with tempfile.TemporaryDirectory() as task_dir:
            input_path = os.path.join(task_dir, "gene_pathway_mapping.csv")
            mapping.to_csv(input_path, index=False)
            result = self.window._ai_tool_generate_visualization_plot(
                {
                    "plot_type": "gene_pathway_interaction_network",
                    "file_path": input_path,
                    "gene_col": "gene_name",
                    "pathway_col": "pathway",
                    "dataset_col": "dataset",
                    "effect_col": "log2fc",
                    "significance_col": "fdr",
                    "fdr_threshold": 0.05,
                    "key_gene_top_n": 2,
                    "export_formats": ["png"],
                    "dpi": 100,
                },
                {"task_dir": task_dir},
                lambda _message: None,
            )

            image_path = os.path.join(task_dir, "gene_pathway_interaction_network.png")
            edge_path = os.path.join(task_dir, "gene_pathway_edges.csv")
            top_path = os.path.join(task_dir, "top_key_genes.csv")
            summary_path = os.path.join(
                task_dir, "gene_pathway_interaction_network_summary.txt"
            )
            self.assertTrue(os.path.isfile(image_path))
            self.assertGreater(os.path.getsize(image_path), 1000)
            self.assertTrue(os.path.isfile(edge_path))
            self.assertTrue(os.path.isfile(top_path))
            edges = pd.read_csv(edge_path)
            self.assertEqual({"G1", "G2", "G3"}, set(edges["source"]))
            self.assertNotIn("DROP", set(edges["source"]))
            self.assertEqual(2, len(pd.read_csv(top_path)))
            with open(summary_path, "r", encoding="utf-8") as handle:
                summary = handle.read()
            self.assertIn("generic_gene_pathway_mapping", summary)
            self.assertIn(image_path, result["state_updates"]["last_plot_files"])
            self.assertEqual(
                edge_path,
                result["state_updates"]["last_gene_pathway_interaction_edges"],
            )

    def test_central_gene_ranking_prioritizes_dataset_support_before_degree(self):
        edges = pd.DataFrame([
            {"source": "SINGLE_HIGH", "target": "P1", "weight": 1,
             "dataset_support_count": 1},
            {"source": "SINGLE_HIGH", "target": "P2", "weight": 1,
             "dataset_support_count": 1},
            {"source": "SINGLE_HIGH", "target": "P3", "weight": 1,
             "dataset_support_count": 1},
            {"source": "SHARED_LOW", "target": "P1", "weight": 2,
             "dataset_support_count": 2},
        ])
        nodes = pd.DataFrame([
            {"node": "SINGLE_HIGH", "node_type": "Gene", "pathway_degree": 3,
             "dataset_support_count": 1, "mean_log2fc": 2.0},
            {"node": "SHARED_LOW", "node_type": "Gene", "pathway_degree": 1,
             "dataset_support_count": 2, "mean_log2fc": 0.2},
            {"node": "P1", "node_type": "KEGG pathway", "pathway_degree": 2,
             "dataset_support_count": 2, "mean_log2fc": None, "selection_order": 1},
            {"node": "P2", "node_type": "KEGG pathway", "pathway_degree": 1,
             "dataset_support_count": 1, "mean_log2fc": None, "selection_order": 2},
            {"node": "P3", "node_type": "KEGG pathway", "pathway_degree": 1,
             "dataset_support_count": 1, "mean_log2fc": None, "selection_order": 3},
        ])
        figure = create_network_figure(
            edges, nodes, max_gene_labels=1, title="Support-priority test"
        )
        top = figure._gene_pathway_top_genes
        self.assertEqual("SHARED_LOW", top.iloc[0]["gene"])
        self.assertEqual(2, int(top.iloc[0]["dataset_support_count"]))

    def test_multi_dataset_builder_uses_pathway_and_same_dataset_gene_fdr(self):
        with tempfile.TemporaryDirectory() as task_dir:
            matrix_path = os.path.join(task_dir, "selected_pathways.csv")
            pd.DataFrame({"row_label": ["Path A", "Path B"]}).to_csv(
                matrix_path, index=False
            )
            datasets = []
            for label, effects in (
                ("D1", [1.0, -1.0, 0.7, 4.0]),
                ("D2", [1.2, -1.1, 0.8, 4.5]),
            ):
                gsea_path = os.path.join(task_dir, f"{label}_gsea.csv")
                de_path = os.path.join(task_dir, f"{label}_de.csv")
                pd.DataFrame(
                    {
                        "Term": ["Path A", "Path B"],
                        "FDR": [0.01, 0.02],
                        "NES": [1.5, -1.4],
                        "Leading_Edge_Genes": ["G1;G2;DROP", "G2;G3"],
                    }
                ).to_csv(gsea_path, index=False)
                pd.DataFrame(
                    {
                        "gene_name": ["G1", "G2", "G3", "DROP"],
                        "fdr": [0.01, 0.02, 0.03, 0.20],
                        "pvalue": [0.001, 0.002, 0.003, 0.01],
                        "log2fc": effects,
                    }
                ).to_csv(de_path, index=False)
                datasets.append((label, gsea_path, de_path))

            evidence, edges, nodes, audit = build_tables(
                matrix_path, datasets, fdr_threshold=0.05
            )
            self.assertNotIn("DROP", set(evidence["gene"]))
            self.assertEqual(2, int(edges["dataset_support_count"].max()))
            self.assertEqual(2, audit.groupby("pathway")["pathway_significant"].sum().min())
            self.assertEqual({"Path A", "Path B"}, set(nodes.loc[
                nodes["node_type"] == "KEGG pathway", "node"
            ]))

            result = self.window._ai_tool_generate_visualization_plot(
                {
                    "plot_type": "gene_pathway_interaction_network",
                    "file_path": matrix_path,
                    "dataset_labels": [item[0] for item in datasets],
                    "gsea_files": [item[1] for item in datasets],
                    "de_files": [item[2] for item in datasets],
                    "fdr_threshold": 0.05,
                    "key_gene_top_n": 2,
                    "export_formats": ["png"],
                    "dpi": 100,
                },
                {"task_dir": task_dir},
                lambda _message: None,
            )
            image_path = os.path.join(task_dir, "gene_pathway_interaction_network.png")
            self.assertTrue(os.path.isfile(image_path))
            self.assertIn(image_path, result["state_updates"]["last_plot_files"])
            with open(
                os.path.join(task_dir, "gene_pathway_interaction_network_summary.txt"),
                "r",
                encoding="utf-8",
            ) as handle:
                self.assertIn("multi_dataset_kegg_gsea", handle.read())

    def test_explicit_agent_instruction_routes_without_generic_understanding(self):
        instruction = """请调用内置 generate_visualization_plot。
plot_type=gene_pathway_interaction_network
file_path=C:\\data\\mapping.csv
gene_col=gene_name
pathway_col=pathway
dataset_col=dataset
effect_col=log2fc
significance_col=fdr
fdr_threshold=0.05
key_gene_top_n=10
"""
        plan = self.window._build_ai_explicit_visualization_plan(instruction)
        self.assertIsNotNone(plan)
        self.assertEqual(1, len(plan["steps"]))
        step = plan["steps"][0]
        self.assertEqual("generate_visualization_plot", step["tool"])
        self.assertEqual(["png", "pdf", "svg"], step["args"]["export_formats"])
        self.assertEqual("pathway", step["args"]["pathway_col"])
        self.assertEqual("stop", step["on_error"])

    def test_auto_planner_does_not_replace_explicit_network_with_direct_kegg_workflow(self):
        instruction = """请调用内置 generate_visualization_plot，生成KEGG基因通路互作网络。
plot_type=gene_pathway_interaction_network
file_path=C:\\results\\selected_pathways.csv
dataset_labels=[CPTAC_trans,GSE50081,GSE31210]
gsea_files=[C:\\data\\cptac_gsea.csv,C:\\data\\50081_gsea.csv,C:\\data\\31210_gsea.csv]
de_files=[C:\\data\\cptac_de.csv,C:\\data\\50081_de.csv,C:\\data\\31210_de.csv]
fdr_threshold=0.05
key_gene_top_n=10
export_formats=[png,pdf,svg]
"""
        plan = self.window._build_ai_auto_analysis_plan(instruction)
        self.assertEqual(1, len(plan["steps"]))
        step = plan["steps"][0]
        self.assertEqual("generate_visualization_plot", step["tool"])
        self.assertEqual(
            "gene_pathway_interaction_network", step["args"]["plot_type"]
        )
        self.assertNotEqual("integrate_multiomics_results", step["tool"])

    def test_explicit_network_topn_parameters_are_preserved(self):
        instruction = """请调用内置 generate_visualization_plot。
plot_type=functional_evidence_network
file_path=C:\\data\\edges.csv
top_n=20

plot_type=four_method_hub_network
file_path=C:\\data\\edges.csv
top_n=50
hub_top_n=50
consensus_min=3
"""
        plan = self.window._build_ai_explicit_visualization_plan(instruction)
        self.assertIsNotNone(plan)
        plot_steps = [
            step for step in plan["steps"]
            if step.get("tool") == "generate_visualization_plot"
        ]
        self.assertEqual(2, len(plot_steps))
        self.assertEqual(20, plot_steps[0]["args"]["top_n"])
        self.assertEqual(50, plot_steps[1]["args"]["top_n"])
        self.assertEqual(50, plot_steps[1]["args"]["hub_top_n"])
        self.assertEqual(3, plot_steps[1]["args"]["consensus_min"])


if __name__ == "__main__":
    unittest.main()
