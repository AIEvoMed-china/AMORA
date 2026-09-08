import json
import os
import sys
import tempfile
import unittest

import pandas as pd


os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
CONNECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if CONNECT_ROOT not in sys.path:
    sys.path.insert(0, CONNECT_ROOT)

from PyQt5.QtWidgets import QApplication

from function.scientific_multiomics_panels import (
    AGENT_PLOT_TYPE_TO_CHART,
    example_panel_data,
    panel_chart_names,
)
from page.MainWindow import GeneDiseaseApp


class ScientificMultiomicsAgentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])
        cls.window = GeneDiseaseApp()

    @classmethod
    def tearDownClass(cls):
        cls.window.close()

    def test_agent_generates_requested_group_plot_with_selected_pair(self):
        rows = []
        for layer in ("transcriptome", "lipidome"):
            for feature_index in range(20):
                for group_index, group in enumerate(("Alpha", "Beta", "Gamma")):
                    rows.append(
                        {
                            "layer": layer,
                            "feature_id": f"{layer}_{feature_index}",
                            "group": group,
                            "effect": (feature_index - 9) * 0.12 + group_index * 0.35,
                        }
                    )
        with tempfile.TemporaryDirectory() as task_dir:
            input_path = os.path.join(task_dir, "group_effects.csv")
            pd.DataFrame(rows).to_csv(input_path, index=False)
            result = self.window._ai_tool_generate_visualization_plot(
                {
                    "file_path": input_path,
                    "plot_type": "group_effect_correlation",
                    "group_a": "Alpha",
                    "group_b": "Gamma",
                    "export_formats": ["png"],
                    "title": "Alpha versus Gamma",
                },
                {"task_dir": task_dir},
                lambda _message: None,
            )
            image_path = os.path.join(task_dir, "group_effect_correlation.png")
            params_path = os.path.join(task_dir, "group_effect_correlation_plot_parameters.json")
            self.assertTrue(os.path.isfile(image_path))
            self.assertGreater(os.path.getsize(image_path), 1000)
            self.assertIn(image_path, result["state_updates"]["last_plot_files"])
            with open(params_path, "r", encoding="utf-8") as handle:
                parameters = json.load(handle)
            self.assertEqual("Alpha", parameters["effective_args"]["group_a"])
            self.assertEqual("Gamma", parameters["effective_args"]["group_b"])

    def test_scientific_visualization_panel_exposes_and_preserves_style_controls(self):
        self.window._vis_scientific_panel_current_chart = ''
        self.window._configure_scientific_multiomics_panel_controls("Group State Comparison")
        combo = self.window.vis_scientific_panel_color_combo
        self.assertGreaterEqual(combo.findData("state_up"), 0)
        self.assertGreaterEqual(combo.findData("omics_transcriptome"), 0)
        self.assertEqual(-1, combo.findData("consistency_mixed"))
        self.assertFalse(self.window.vis_scientific_panel_point_spin.isHidden())

        self.window._vis_scientific_panel_current_colors["state_up"] = "#123456"
        self.window.vis_scientific_panel_title_font_spin.setValue(19)
        self.window.vis_scientific_panel_point_spin.setValue(1.4)
        self.window._configure_scientific_multiomics_panel_controls("Feature Signal Burden")
        self.window._configure_scientific_multiomics_panel_controls("Group State Comparison")
        style = self.window._scientific_multiomics_panel_style_from_controls()
        self.assertEqual("#123456", style["element_colors"]["state_up"])
        self.assertEqual(19, style["title_fontsize"])
        self.assertAlmostEqual(1.4, style["point_scale"])

    def test_agent_can_render_all_twelve_on_demand_plot_types(self):
        compatibility_types = {
            "sex_state_transitions",
            "sex_log2fc_correlations",
            "top_sex_divergent_features",
            "sex_response_composition",
            "leading_edge_feature_heatmap",
        }
        canonical_by_chart = {
            chart_name: plot_type
            for plot_type, chart_name in AGENT_PLOT_TYPE_TO_CHART.items()
            if plot_type not in compatibility_types
        }
        self.assertEqual(set(panel_chart_names()), set(canonical_by_chart))
        with tempfile.TemporaryDirectory() as task_dir:
            for chart_name in panel_chart_names():
                with self.subTest(chart_name=chart_name):
                    plot_type = canonical_by_chart[chart_name]
                    primary, secondary = example_panel_data(chart_name)
                    primary_path = os.path.join(task_dir, f"{plot_type}_primary.csv")
                    primary.to_csv(primary_path, index=False)
                    args = {
                        "file_path": primary_path,
                        "plot_type": plot_type,
                        "export_formats": ["png"],
                        "top_n": 8,
                    }
                    if secondary is not None:
                        secondary_path = os.path.join(task_dir, f"{plot_type}_secondary.csv")
                        secondary.to_csv(secondary_path, index=False)
                        args["secondary_file"] = secondary_path
                    result = self.window._ai_tool_generate_visualization_plot(
                        args,
                        {"task_dir": task_dir},
                        lambda _message: None,
                    )
                    image_path = os.path.join(task_dir, f"{plot_type}.png")
                    self.assertTrue(os.path.isfile(image_path))
                    self.assertGreater(os.path.getsize(image_path), 1000)
                    self.assertIn(image_path, result["state_updates"]["last_plot_files"])

    def test_agent_generates_two_table_pathway_similarity_network(self):
        nodes, edges = example_panel_data("Pathway Similarity Network")
        with tempfile.TemporaryDirectory() as task_dir:
            node_path = os.path.join(task_dir, "pathway_nodes.csv")
            edge_path = os.path.join(task_dir, "pathway_edges.csv")
            nodes.to_csv(node_path, index=False)
            edges.to_csv(edge_path, index=False)
            result = self.window._ai_tool_generate_visualization_plot(
                {
                    "file_path": node_path,
                    "secondary_file": edge_path,
                    "plot_type": "pathway_similarity_network",
                    "export_formats": ["png"],
                    "top_n": 8,
                    "random_seed": 17,
                },
                {"task_dir": task_dir},
                lambda _message: None,
            )
            image_path = os.path.join(task_dir, "pathway_similarity_network.png")
            params_path = os.path.join(task_dir, "pathway_similarity_network_plot_parameters.json")
            self.assertTrue(os.path.isfile(image_path))
            self.assertGreater(os.path.getsize(image_path), 1000)
            self.assertEqual([node_path, edge_path], result["state_updates"]["last_input_files"])
            with open(params_path, "r", encoding="utf-8") as handle:
                parameters = json.load(handle)
            self.assertEqual(edge_path, parameters["secondary_input_file"])

    def test_agent_passes_custom_panel_style_and_records_it(self):
        primary, _secondary = example_panel_data("Group State Comparison")
        with tempfile.TemporaryDirectory() as task_dir:
            input_path = os.path.join(task_dir, "group_states.csv")
            primary.to_csv(input_path, index=False)
            result = self.window._ai_tool_generate_visualization_plot(
                {
                    "file_path": input_path,
                    "plot_type": "group_state_comparison",
                    "export_formats": ["png"],
                    "element_colors": {
                        "state_up": "#123456",
                        "state_down": "#654321",
                    },
                    "title_fontsize": 18,
                    "point_scale": 1.3,
                    "line_width_scale": 1.5,
                    "opacity": 0.7,
                    "figure_width": 11,
                    "figure_height": 6,
                },
                {"task_dir": task_dir},
                lambda _message: None,
            )
            image_path = os.path.join(task_dir, "group_state_comparison.png")
            params_path = os.path.join(task_dir, "group_state_comparison_plot_parameters.json")
            self.assertTrue(os.path.isfile(image_path))
            self.assertGreater(os.path.getsize(image_path), 1000)
            self.assertIn(image_path, result["state_updates"]["last_plot_files"])
            with open(params_path, "r", encoding="utf-8") as handle:
                parameters = json.load(handle)
            effective = parameters["effective_args"]
            self.assertEqual("#123456", effective["element_colors"]["state_up"])
            self.assertEqual(1.5, effective["line_width_scale"])
            self.assertEqual(11, effective["figure_width"])

    def test_gui_switches_group_state_comparison_to_time_course_controls(self):
        self.window._vis_scientific_panel_current_chart = ''
        self.window._configure_scientific_multiomics_panel_controls("Group State Comparison")
        mode_combo = self.window.vis_scientific_panel_comparison_mode_combo
        mode_combo.setCurrentIndex(mode_combo.findData("time_course"))
        self.assertTrue(self.window.vis_scientific_panel_group_box.isHidden())
        self.assertFalse(self.window.vis_scientific_panel_time_box.isHidden())
        self.window.vis_scientific_panel_time_order_edit.setText("Control, 1w, 2w, 4w, 8w")
        self.window.vis_scientific_panel_stratify_col_combo.setCurrentText("sex")
        self.window._configure_scientific_multiomics_panel_controls("Feature Signal Burden")
        self.window._configure_scientific_multiomics_panel_controls("Group State Comparison")
        self.assertEqual("time_course", mode_combo.currentData())
        self.assertEqual(
            "Control, 1w, 2w, 4w, 8w",
            self.window.vis_scientific_panel_time_order_edit.text(),
        )
        self.assertEqual("sex", self.window.vis_scientific_panel_stratify_col_combo.currentText())

    def test_gui_exposes_complete_trajectory_clustering_mode(self):
        self.window._vis_scientific_panel_current_chart = ''
        self.window._configure_scientific_multiomics_panel_controls("Group State Comparison")
        mode_combo = self.window.vis_scientific_panel_comparison_mode_combo
        cluster_index = mode_combo.findData("trajectory_cluster")
        self.assertGreaterEqual(cluster_index, 0)
        mode_combo.setCurrentIndex(cluster_index)
        self.assertFalse(self.window.vis_scientific_panel_time_box.isHidden())
        self.assertFalse(self.window.vis_scientific_panel_topn_spin.isHidden())
        self.assertEqual("Top Trajectories:", self.window.vis_scientific_panel_topn_label.text())
        self.assertIn("complete feature-ID trajectories", self.window.vis_scientific_panel_mode_note.text())

    def test_agent_generates_time_course_state_trajectory_and_audit_tables(self):
        primary, _secondary = example_panel_data(
            "Group State Comparison",
            comparison_mode="time_course",
        )
        with tempfile.TemporaryDirectory() as task_dir:
            input_path = os.path.join(task_dir, "time_course_states.csv")
            primary.to_csv(input_path, index=False)
            result = self.window._ai_tool_generate_visualization_plot(
                {
                    "file_path": input_path,
                    "plot_type": "group_state_comparison",
                    "comparison_mode": "time_course",
                    "time_col": "timepoint",
                    "time_order": ["Control", "1w", "2w", "4w", "8w"],
                    "stratify_col": "sex",
                    "strata": ["Male", "Female"],
                    "state_col": "state",
                    "state_source": "existing",
                    "transition_metric": "percentage",
                    "show_counts": True,
                    "export_formats": ["png"],
                },
                {"task_dir": task_dir},
                lambda _message: None,
            )
            expected = (
                "group_state_comparison.png",
                "state_node_counts.csv",
                "state_transition_counts.csv",
                "state_trajectory_parameters.json",
                "group_state_comparison_plot_parameters.json",
            )
            for filename in expected:
                path = os.path.join(task_dir, filename)
                self.assertTrue(os.path.isfile(path), filename)
                self.assertGreater(os.path.getsize(path), 20)
            transitions = pd.read_csv(os.path.join(task_dir, "state_transition_counts.csv"))
            self.assertEqual({"Male", "Female"}, set(transitions["stratum"]))
            with open(
                os.path.join(task_dir, "state_trajectory_parameters.json"),
                encoding="utf-8",
            ) as handle:
                trajectory_parameters = json.load(handle)
            self.assertEqual(
                ["Control", "1w", "2w", "4w", "8w"],
                trajectory_parameters["time_order"],
            )
            self.assertIn(
                os.path.join(task_dir, "group_state_comparison.png"),
                result["state_updates"]["last_plot_files"],
            )

    def test_agent_generates_graphical_clusters_and_feature_membership(self):
        primary, _secondary = example_panel_data(
            "Group State Comparison",
            comparison_mode="trajectory_cluster",
        )
        with tempfile.TemporaryDirectory() as task_dir:
            input_path = os.path.join(task_dir, "complete_trajectories.csv")
            primary.to_csv(input_path, index=False)
            result = self.window._ai_tool_generate_visualization_plot(
                {
                    "file_path": input_path,
                    "plot_type": "group_state_comparison",
                    "comparison_mode": "trajectory_cluster",
                    "time_col": "timepoint",
                    "time_order": ["1w", "2w", "4w", "8w"],
                    "stratify_col": "sex",
                    "strata": ["Male", "Female"],
                    "state_col": "state",
                    "state_source": "existing",
                    "top_n": 5,
                    "missing_policy": "complete",
                    "export_formats": ["png"],
                },
                {"task_dir": task_dir},
                lambda _message: None,
            )
            expected = (
                "group_state_comparison.png",
                "trajectory_cluster_summary.csv",
                "trajectory_cluster_members.csv",
                "trajectory_cluster_omics_counts.csv",
                "joint_state_node_counts.csv",
                "state_trajectory_parameters.json",
            )
            for filename in expected:
                path = os.path.join(task_dir, filename)
                self.assertTrue(os.path.isfile(path), filename)
                self.assertGreater(os.path.getsize(path), 20)
            summary = pd.read_csv(os.path.join(task_dir, "trajectory_cluster_summary.csv"))
            members = pd.read_csv(os.path.join(task_dir, "trajectory_cluster_members.csv"))
            self.assertEqual(5, int(summary["selected"].sum()))
            self.assertTrue(members["selected"].any())
            with open(
                os.path.join(task_dir, "state_trajectory_parameters.json"),
                encoding="utf-8",
            ) as handle:
                parameters = json.load(handle)
            self.assertEqual("trajectory_cluster", parameters["comparison_mode"])
            self.assertEqual(
                "same feature_id across every selected time point",
                parameters["trajectory_unit"],
            )
            self.assertIn(
                os.path.join(task_dir, "group_state_comparison.png"),
                result["state_updates"]["last_plot_files"],
            )

    def test_explicit_trajectory_request_uses_bounded_direct_plot_plan(self):
        question = (
            "使用全时期数据生成 Group State Comparison，选择 Graphical trajectory "
            "clustering，Top 5，pvalue <= 0.05，abs_log2fc_threshold=0"
        )
        self.assertTrue(self.window._ai_request_wants_group_state_trajectory_plot(question))
        plan = self.window._build_ai_auto_analysis_plan(question)
        tools = [step["tool"] for step in plan["steps"]]
        self.assertEqual(
            ["understand_user_request", "generate_visualization_plot"],
            tools,
        )
        self.assertNotIn("auto_analyze_dataset", tools)
        understand_args = plan["steps"][0]["args"]
        self.assertFalse(understand_args["include_content_profiles"])
        self.assertTrue(understand_args["reuse_preflight"])
        plot_args = plan["steps"][1]["args"]
        self.assertEqual("group_state_comparison", plot_args["plot_type"])
        self.assertEqual("trajectory_cluster", plot_args["comparison_mode"])
        self.assertEqual(["1w", "2w", "4w", "8w"], plot_args["time_order"])
        self.assertEqual(5, plot_args["top_n"])
        self.assertEqual(0.05, plot_args["significance_threshold"])
        self.assertEqual(0.0, plot_args["abs_log2fc_threshold"])
        self.assertEqual(["png", "pdf", "svg"], plot_args["export_formats"])


if __name__ == "__main__":
    unittest.main()
