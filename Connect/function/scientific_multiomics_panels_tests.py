import unittest

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_hex
import pandas as pd

try:
    from function.scientific_multiomics_panels import (
        AGENT_PLOT_TYPE_TO_CHART,
        _prepare_timecourse_states,
        _prepare_trajectory_clusters,
        agent_panel_chart_name,
        example_panel_data,
        panel_chart_names,
        panel_spec,
        panel_style_spec,
        plot_scientific_multiomics_panel,
        resolve_panel_style,
    )
except ImportError:
    from Connect.function.scientific_multiomics_panels import (
        AGENT_PLOT_TYPE_TO_CHART,
        _prepare_timecourse_states,
        _prepare_trajectory_clusters,
        agent_panel_chart_name,
        example_panel_data,
        panel_chart_names,
        panel_spec,
        panel_style_spec,
        plot_scientific_multiomics_panel,
        resolve_panel_style,
    )


class ScientificMultiomicsPanelsTests(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_all_twelve_panels_render_from_plot_ready_tables(self):
        names = panel_chart_names()
        self.assertEqual(12, len(names))
        for chart_name in names:
            with self.subTest(chart_name=chart_name):
                primary, secondary = example_panel_data(chart_name)
                figure = plot_scientific_multiomics_panel(
                    chart_name,
                    primary,
                    secondary,
                    top_n=12,
                    fdr_threshold=0.25,
                    random_seed=42,
                )
                self.assertGreaterEqual(len(figure.axes), 1)
                self.assertRegex(panel_spec(chart_name)["panel_id"], r"^figure[234][A-E]$")
                plt.close(figure)

    def test_each_panel_exposes_element_level_style_controls(self):
        for chart_name in panel_chart_names():
            with self.subTest(chart_name=chart_name):
                spec = panel_style_spec(chart_name)
                keys = [item["key"] for item in spec["color_elements"]]
                self.assertIn("background", keys)
                self.assertIn("text", keys)
                self.assertEqual(len(keys), len(set(keys)))
                self.assertIn("defaults", spec)

    def test_custom_style_changes_selected_elements_and_dimensions(self):
        primary, secondary = example_panel_data("Group State Comparison")
        figure = plot_scientific_multiomics_panel(
            "Group State Comparison",
            primary,
            secondary,
            style={
                "element_colors": {
                    "state_up": "#123456",
                    "omics_transcriptome": "#ABCDEF",
                },
                "title_fontsize": 18,
                "point_scale": 1.4,
                "line_scale": 1.7,
                "opacity": 0.75,
                "figure_width": 11,
                "figure_height": 6,
            },
        )
        self.assertAlmostEqual(11.0, figure.get_size_inches()[0])
        self.assertAlmostEqual(6.0, figure.get_size_inches()[1])
        self.assertAlmostEqual(18.0, figure.axes[0].title.get_fontsize())
        face_colors = {
            to_hex(color, keep_alpha=False).upper()
            for collection in figure.axes[0].collections
            for color in collection.get_facecolors()
        }
        self.assertIn("#123456", face_colors)
        self.assertTrue(any(to_hex(patch.get_edgecolor(), keep_alpha=False).upper() == "#ABCDEF" for patch in figure.axes[0].patches))
        plt.close(figure)

    def test_invalid_style_values_fall_back_and_are_bounded(self):
        style = resolve_panel_style(
            "Pathway Significance Map",
            {
                "element_colors": {"consistency_mixed": "not-a-color"},
                "point_scale": 999,
                "line_scale": 0,
                "opacity": -3,
            },
        )
        self.assertNotEqual("not-a-color", style["element_colors"]["consistency_mixed"])
        self.assertEqual(5.0, style["point_scale"])
        self.assertEqual(0.2, style["line_scale"])
        self.assertEqual(0.05, style["alpha"])

    def test_grid_can_be_disabled(self):
        primary, secondary = example_panel_data("Pathway Significance Map")
        figure = plot_scientific_multiomics_panel(
            "Pathway Significance Map",
            primary,
            secondary,
            style={"show_grid": False},
        )
        gridlines = figure.axes[0].get_xgridlines() + figure.axes[0].get_ygridlines()
        self.assertFalse(any(line.get_visible() for line in gridlines))
        plt.close(figure)

    def test_two_table_panels_require_secondary_data(self):
        for chart_name in (
            "Pathway Overlap UpSet",
            "Pathway Similarity Network",
        ):
            with self.subTest(chart_name=chart_name):
                primary, _secondary = example_panel_data(chart_name)
                with self.assertRaises(ValueError):
                    plot_scientific_multiomics_panel(chart_name, primary)

    def test_pathway_upset_supports_dataset_names_as_independent_sets(self):
        intersections = pd.DataFrame({
            'signature': [
                'GSE31210;GSE10799',
                'GSE31210;GSE10799;CPTAC_pro;CPTAC_Trans',
            ],
            'intersection_size': [5, 2],
        })
        set_sizes = pd.DataFrame({
            'omics_type': ['GSE31210', 'GSE10799', 'CPTAC_pro', 'CPTAC_Trans'],
            'set_size': [12, 19, 111, 81],
        })

        figure = plot_scientific_multiomics_panel(
            'Pathway Overlap UpSet', intersections, set_sizes, top_n=10
        )

        tick_labels = {
            tick.get_text()
            for axis in figure.axes
            for tick in axis.get_yticklabels()
            if tick.get_text()
        }
        self.assertTrue(set(set_sizes['omics_type']).issubset(tick_labels))
        self.assertGreaterEqual(sum(len(axis.collections) for axis in figure.axes), 8)
        plt.close(figure)

    def test_group_charts_use_neutral_names(self):
        names = panel_chart_names()
        self.assertIn("Group State Comparison", names)
        self.assertIn("Group Effect Correlation", names)
        self.assertIn("Top Group-Divergent Features", names)
        self.assertIn("Group-Response Composition", names)
        self.assertIn("Leading-Edge Group Heatmap", names)
        self.assertFalse(any("Sex" in name for name in names))

    def test_all_panels_have_stable_agent_plot_types(self):
        mapped = {
            chart_name
            for plot_type, chart_name in AGENT_PLOT_TYPE_TO_CHART.items()
            if not plot_type.startswith("sex_") and plot_type != "leading_edge_feature_heatmap"
        }
        self.assertEqual(set(panel_chart_names()), mapped)
        self.assertEqual(
            "Group Effect Correlation",
            agent_panel_chart_name("group-effect-correlation"),
        )
        self.assertIsNone(agent_panel_chart_name("not_a_real_plot"))

    def test_arbitrary_three_group_long_table_can_select_any_pair(self):
        rows = []
        states = ("up", "no_change", "down")
        for layer_index, layer in enumerate(("transcriptome", "lipidome")):
            for feature_index in range(18):
                for group_index, group in enumerate(("Alpha", "Beta", "Gamma")):
                    effect = (feature_index - 8) * 0.13 + group_index * 0.31 + layer_index * 0.1
                    rows.append(
                        {
                            "layer": layer,
                            "feature_id": f"{layer}_{feature_index}",
                            "group": group,
                            "effect": effect,
                            "state": states[(feature_index + group_index) % 3],
                            "priority": abs(effect) + feature_index / 20,
                            "pathway_occurrence": 1 + feature_index % 5,
                        }
                    )
        long_table = pd.DataFrame(rows)
        chart_names = (
            "Group State Comparison",
            "Group Effect Correlation",
            "Top Group-Divergent Features",
            "Group-Response Composition",
            "Leading-Edge Group Heatmap",
        )
        for chart_name in chart_names:
            with self.subTest(chart_name=chart_name):
                figure = plot_scientific_multiomics_panel(
                    chart_name,
                    long_table,
                    group_a="Alpha",
                    group_b="Gamma",
                    top_n=10,
                )
                visible_text = " ".join(
                    [text.get_text() for axis in figure.axes for text in axis.texts]
                    + [tick.get_text() for axis in figure.axes for tick in axis.get_xticklabels()]
                    + [axis.get_xlabel() for axis in figure.axes]
                    + [axis.get_ylabel() for axis in figure.axes]
                    + [
                        text.get_text()
                        for axis in figure.axes
                        if axis.get_legend() is not None
                        for text in axis.get_legend().get_texts()
                    ]
                )
                self.assertIn("Alpha", visible_text)
                self.assertIn("Gamma", visible_text)
                plt.close(figure)

    def test_legacy_sex_alias_and_columns_remain_supported(self):
        legacy = pd.DataFrame(
            {
                "omics_type": ["transcriptome"] * 4,
                "log2fc_male": [-1.0, -0.2, 0.5, 1.2],
                "log2fc_female": [-0.8, 0.1, 0.7, 0.9],
            }
        )
        figure = plot_scientific_multiomics_panel("Sex log2FC Correlations", legacy)
        axis = figure.axes[0]
        self.assertEqual("Male effect", axis.get_xlabel())
        self.assertEqual("Female effect", axis.get_ylabel())
        plt.close(figure)

    def test_time_course_mode_tracks_ordered_feature_states_by_stratum(self):
        primary, secondary = example_panel_data(
            "Group State Comparison",
            comparison_mode="time_course",
        )
        prepared = _prepare_timecourse_states(
            primary,
            comparison_mode="time_course",
            time_col="timepoint",
            time_order=["Control", "1w", "2w", "4w", "8w"],
            stratify_col="sex",
            strata=["Male", "Female"],
        )
        self.assertEqual(["Control", "1w", "2w", "4w", "8w"], prepared["time_order"])
        self.assertEqual(["Male", "Female"], prepared["strata"])
        self.assertEqual(3, len(prepared["layers"]))
        male_edges = prepared["transitions"].loc[prepared["transitions"]["stratum"].eq("Male"), "count"].tolist()
        female_edges = prepared["transitions"].loc[prepared["transitions"]["stratum"].eq("Female"), "count"].tolist()
        self.assertNotEqual(male_edges, female_edges)
        figure = plot_scientific_multiomics_panel(
            "Group State Comparison",
            primary,
            secondary,
            comparison_mode="time_course",
            time_col="timepoint",
            time_order="Control,1w,2w,4w,8w",
            stratify_col="sex",
            strata="Male,Female",
        )
        self.assertEqual(6, len(figure.axes))
        self.assertEqual(
            ["Control", "1w", "2w", "4w", "8w"],
            [tick.get_text() for tick in figure.axes[0].get_xticklabels()],
        )
        plt.close(figure)

    def test_time_course_can_derive_states_from_effect_and_selected_significance(self):
        frame = pd.DataFrame(
            {
                "layer": ["RNA"] * 6,
                "feature_id": ["A", "A", "A", "B", "B", "B"],
                "timepoint": ["T0", "T1", "T2"] * 2,
                "log2FC": [0.0, 0.8, -1.0, 0.0, 1.2, -0.9],
                "padj": [1.0, 0.01, 0.02, 1.0, 0.20, 0.01],
            }
        )
        prepared = _prepare_timecourse_states(
            frame,
            comparison_mode="time_course",
            state_source="derive",
            effect_col="log2FC",
            significance_col="padj",
            significance_threshold=0.05,
            abs_log2fc_threshold=0.5,
        )
        t1_nodes = prepared["nodes"].loc[prepared["nodes"]["timepoint"].eq("T1")]
        counts = dict(zip(t1_nodes["state"], t1_nodes["count"]))
        self.assertEqual(1, counts["up"])
        self.assertEqual(1, counts["no_change"])

    def test_cyclic_mode_repeats_first_phase_and_has_agent_alias(self):
        primary, _secondary = example_panel_data(
            "Group State Comparison",
            comparison_mode="cyclic",
        )
        prepared = _prepare_timecourse_states(
            primary,
            comparison_mode="cyclic",
            time_col="timepoint",
            time_order="ZT0,ZT4,ZT8,ZT12,ZT16,ZT20",
            stratify_col="sex",
            strata="Male",
        )
        self.assertEqual("ZT0", prepared["display_time_order"][-1])
        self.assertTrue(prepared["transitions"]["cycle_return"].any())
        self.assertEqual(
            "Group State Comparison",
            agent_panel_chart_name("group_state_comparison"),
        )

    def test_time_course_uses_unique_feature_id_before_duplicate_display_label(self):
        frame = pd.DataFrame(
            {
                "layer": ["metabolome"] * 6,
                "feature_id": ["targeted::A"] * 3 + ["untargeted::A"] * 3,
                "feature_label": ["Same metabolite"] * 6,
                "timepoint": ["T0", "T1", "T2"] * 2,
                "state": ["no_change", "up", "down", "no_change", "down", "up"],
            }
        )
        prepared = _prepare_timecourse_states(
            frame,
            comparison_mode="time_course",
            time_col="timepoint",
            state_col="state",
        )
        per_time = prepared["nodes"].groupby("timepoint")["count"].sum().to_dict()
        self.assertEqual({"T0": 2, "T1": 2, "T2": 2}, per_time)

    def test_graphical_clustering_groups_complete_same_feature_trajectories(self):
        rows = []
        trajectories = {
            "A": {
                "Male": ["no_change", "up", "up"],
                "Female": ["no_change", "no_change", "up"],
            },
            "B": {
                "Male": ["no_change", "up", "up"],
                "Female": ["no_change", "no_change", "up"],
            },
            "C": {
                "Male": ["no_change", "no_change", "down"],
                "Female": ["down", "down", "down"],
            },
            "D": {
                "Male": ["up", "down", "no_change"],
                "Female": ["down", "up", "no_change"],
            },
        }
        for feature_id, by_group in trajectories.items():
            for group, states in by_group.items():
                for timepoint, state in zip(("T1", "T2", "T3"), states):
                    rows.append(
                        {
                            "layer": "transcriptome",
                            "feature_id": feature_id,
                            "feature_label": f"Gene {feature_id}",
                            "sex": group,
                            "timepoint": timepoint,
                            "state": state,
                        }
                    )
        frame = pd.DataFrame(rows)
        prepared = _prepare_trajectory_clusters(
            frame,
            time_col="timepoint",
            time_order=["T1", "T2", "T3"],
            stratify_col="sex",
            strata=["Male", "Female"],
            state_col="state",
            top_n=2,
        )
        selected = prepared["cluster_summary"].loc[
            prepared["cluster_summary"]["selected"]
        ]
        self.assertEqual(2, int(selected.iloc[0]["feature_count"]))
        top_cluster = selected.iloc[0]["cluster_id"]
        top_members = set(
            prepared["cluster_members"].loc[
                prepared["cluster_members"]["cluster_id"].eq(top_cluster), "feature_id"
            ]
        )
        self.assertEqual({"A", "B"}, top_members)
        self.assertEqual(
            "no_change > group_a_only_up > both_up",
            selected.iloc[0]["trajectory_key"],
        )
        # Every observed joint-state node remains visible even when only the
        # Top N complete trajectories receive connecting lines.
        per_time_node_totals = (
            prepared["node_counts"].groupby("timepoint")["count"].sum().to_dict()
        )
        self.assertEqual({"T1": 4, "T2": 4, "T3": 4}, per_time_node_totals)
        self.assertEqual(2, int(prepared["paths"]["cluster_id"].nunique()))
        self.assertEqual(4, len(prepared["paths"]))
        self.assertGreater(
            int((prepared["node_counts"]["selected_feature_count"] < prepared["node_counts"]["count"]).sum()),
            0,
        )
        protein_copy = frame.loc[frame["feature_id"].eq("A")].copy()
        protein_copy["layer"] = "proteome"
        cross_omics = _prepare_trajectory_clusters(
            pd.concat([frame, protein_copy], ignore_index=True),
            time_col="timepoint",
            time_order=["T1", "T2", "T3"],
            stratify_col="sex",
            strata=["Male", "Female"],
            state_col="state",
            top_n=1,
        )
        cross_top = cross_omics["cluster_summary"].loc[
            cross_omics["cluster_summary"]["selected"]
        ].iloc[0]
        self.assertEqual(3, int(cross_top["feature_count"]))
        self.assertEqual(2, int(cross_top["supporting_omics"]))
        self.assertEqual("transcriptome", cross_top["dominant_omics"])
        self.assertEqual(2, len(cross_omics["paths"]))
        figure = plot_scientific_multiomics_panel(
            "Group State Comparison",
            frame,
            comparison_mode="trajectory_cluster",
            time_col="timepoint",
            time_order="T1,T2,T3",
            stratify_col="sex",
            strata="Male,Female",
            state_col="state",
            top_n=2,
        )
        self.assertEqual("trajectory_cluster", figure._g2d_state_trajectory_parameters["comparison_mode"])
        self.assertEqual(
            "all complete feature trajectories",
            figure._g2d_state_trajectory_parameters["node_scope"],
        )
        self.assertEqual(
            "exactly one complete path per selected Top N trajectory cluster",
            figure._g2d_state_trajectory_parameters["path_scope"],
        )
        self.assertIn(
            "dominant omics",
            figure._g2d_state_trajectory_parameters["path_color_definition"],
        )
        self.assertTrue(hasattr(figure, "_g2d_trajectory_cluster_members"))
        self.assertIn("Male only up", [tick.get_text() for tick in figure.axes[0].get_yticklabels()])


if __name__ == "__main__":
    unittest.main()
