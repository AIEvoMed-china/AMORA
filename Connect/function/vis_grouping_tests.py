from __future__ import annotations

import unittest

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd

from Connect.function.vis import (
    _infer_expression_conditions_from_columns,
    plot_box,
    plot_violin,
)


class ExpressionPlotGroupingTests(unittest.TestCase):
    def setUp(self):
        self.matrix = pd.DataFrame(
            [[10.0, 11.0, 12.0, 4.0, 5.0]],
            index=["COL10A1"],
            columns=["tumor1", "tumor2", "tumor3", "normal1", "normal2"],
        )

    def tearDown(self):
        plt.close("all")

    def test_infers_groups_with_numeric_and_technical_suffixes(self):
        groups = _infer_expression_conditions_from_columns(
            ["tumor1", "tumor2_normalized", "normal1", "normal20_normalized", "Ctrl_1"]
        )
        self.assertEqual(groups["tumor"], ["tumor1", "tumor2_normalized"])
        self.assertEqual(groups["normal"], ["normal1", "normal20_normalized"])
        self.assertEqual(groups["Ctrl"], ["Ctrl_1"])

    def test_violin_fallback_draws_tumor_and_normal_separately(self):
        figure = plot_violin(self.matrix, "COL10A1")
        labels = [tick.get_text() for tick in figure.axes[0].get_xticklabels()]
        self.assertEqual(labels, ["tumor", "normal"])

    def test_box_fallback_draws_tumor_and_normal_separately(self):
        figure = plot_box(self.matrix, "COL10A1")
        labels = [tick.get_text() for tick in figure.axes[0].get_xticklabels()]
        self.assertEqual(labels, ["tumor", "normal"])


if __name__ == "__main__":
    unittest.main()
