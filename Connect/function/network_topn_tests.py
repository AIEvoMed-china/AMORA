import unittest

import matplotlib.pyplot as plt
import pandas as pd

from Connect.function.vis import (
    plot_four_method_hub_network,
    plot_functional_evidence_network,
)


def _cycle_edges(node_count):
    rows = []
    for index in range(node_count):
        rows.append({
            "source": f"G{index + 1}",
            "target": f"G{(index + 1) % node_count + 1}",
            "weight": 1.0 + (index % 5) / 10.0,
            "evidence_type": "shared_pathway",
        })
        rows.append({
            "source": f"G{index + 1}",
            "target": f"G{(index + 5) % node_count + 1}",
            "weight": 0.8,
            "evidence_type": "co_membership",
        })
    return pd.DataFrame(rows)


class NetworkTopNTests(unittest.TestCase):
    def test_functional_evidence_network_respects_top_n(self):
        figure = plot_functional_evidence_network(
            _cycle_edges(30),
            source_col="source",
            target_col="target",
            weight_col="weight",
            evidence_col="evidence_type",
            top_n=10,
            prefer_cytoscape=False,
        )
        self.assertEqual(10, len(figure._functional_network_nodes))
        plt.close(figure)

    def test_four_method_panels_retain_requested_top20_nodes(self):
        figure = plot_four_method_hub_network(
            _cycle_edges(36),
            source_col="source",
            target_col="target",
            weight_col="weight",
            top_n=20,
            hub_top_n=20,
            consensus_min=3,
        )
        self.assertEqual(20, figure._four_method_requested_top_n)
        self.assertEqual(20, figure._four_method_requested_hub_top_n)
        for method in ("Degree", "EPC", "MCC", "MNC"):
            self.assertEqual(20, figure._four_method_panel_node_counts[method])
            self.assertEqual(20, figure._four_method_panel_label_counts[method])
        support_axis = next(axis for axis in figure.axes if axis.get_title() == "Method Support")
        self.assertEqual(["0", "1", "2", "3", "4"], [tick.get_text() for tick in support_axis.get_xticklabels()])
        plt.close(figure)


if __name__ == "__main__":
    unittest.main()
