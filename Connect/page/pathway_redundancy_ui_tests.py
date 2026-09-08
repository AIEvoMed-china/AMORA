import os
import tempfile
import unittest
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pandas as pd
from PyQt5.QtWidgets import QApplication

from Connect.page.MainWindow import GeneDiseaseApp


class PathwayRedundancyUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    def test_optional_redundancy_defaults_off_like_shrinkage(self):
        self.assertFalse(self.window.pathway_redundancy_checkbox.isChecked())
        self.assertEqual(
            self.window.pathway_redundancy_method_combo.currentData(),
            "auto",
        )
        self.assertFalse(self.window.pathway_redundancy_method_combo.isEnabled())
        self.assertFalse(
            self.window.pathway_redundancy_use_for_plots_checkbox.isEnabled()
        )

    def test_enabling_gene_overlap_updates_relevant_controls(self):
        self.window.pathway_redundancy_checkbox.setChecked(True)
        self.assertTrue(self.window.pathway_redundancy_method_combo.isEnabled())
        gene_overlap_index = self.window.pathway_redundancy_method_combo.findData(
            "gene_overlap"
        )
        self.window.pathway_redundancy_method_combo.setCurrentIndex(
            gene_overlap_index
        )
        self.assertFalse(
            self.window.pathway_redundancy_wang_cutoff_spin.isEnabled()
        )
        self.assertTrue(self.window.pathway_redundancy_jaccard_spin.isEnabled())
        self.assertTrue(self.window.pathway_redundancy_overlap_spin.isEnabled())

    def test_agent_ora_preserves_raw_and_adds_simplified_only_when_enabled(self):
        fixture_root = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "pathway_redundancy"
        base_args = {
            "file_path": str(fixture_root / "de_small.csv"),
            "gmt_file": str(fixture_root / "overlap_sets.gmt"),
            "method": "ora",
            "gene_col": "gene_name",
            "log2fc_col": "log2fc",
            "padj_col": "padj",
            "padj_threshold": 1.0,
            "abs_log2fc_threshold": 0.0,
            "direction": "all",
            "fdr_threshold": 1.0,
            "min_size": 2,
            "max_size": 100,
            "generate_figures": False,
        }
        with tempfile.TemporaryDirectory() as raw_dir:
            raw_result = self.window._ai_tool_run_pathway_enrichment(
                dict(base_args),
                {"task_dir": raw_dir, "_check_cancelled": lambda: None},
                lambda message, percent=None: None,
            )
            self.assertTrue((Path(raw_dir) / "ora_all_results.csv").exists())
            self.assertFalse((Path(raw_dir) / "ora_simplified_pathways.csv").exists())
            self.assertNotIn(
                "last_simplified_enrichment_result",
                raw_result["state_updates"],
            )

        with tempfile.TemporaryDirectory() as simplified_dir:
            result = self.window._ai_tool_run_pathway_enrichment(
                {**base_args, "redundancy_method": "gene_overlap"},
                {"task_dir": simplified_dir, "_check_cancelled": lambda: None},
                lambda message, percent=None: None,
            )
            raw_path = Path(simplified_dir) / "ora_all_results.csv"
            simplified_path = Path(simplified_dir) / "ora_simplified_pathways.csv"
            self.assertTrue(raw_path.exists())
            self.assertTrue(simplified_path.exists())
            self.assertEqual(len(pd.read_csv(raw_path)), 3)
            self.assertEqual(len(pd.read_csv(simplified_path)), 2)
            self.assertEqual(
                len(pd.read_csv(Path(simplified_dir) / "ora_plotting_data.csv")),
                3,
            )
            simplified_plotting = (
                Path(simplified_dir) / "ora_simplified_plotting_data.csv"
            )
            self.assertEqual(len(pd.read_csv(simplified_plotting)), 2)
            self.assertEqual(
                Path(result["state_updates"]["last_simplified_enrichment_result"]),
                simplified_path,
            )
            self.assertEqual(
                Path(result["state_updates"]["last_enrichment_result"]),
                simplified_plotting,
            )

    def test_gui_export_writes_redundancy_audit_sidecars_only_when_present(self):
        from Connect.function.pathway_redundancy import simplify_enrichment_results

        frame = pd.DataFrame({
            "analysis_method": ["gsea", "gsea"],
            "collection": ["KEGG", "KEGG"],
            "Term": ["A", "B"],
            "NES": [2.0, 1.8],
            "fdr": [0.01, 0.02],
            "leading_edge_genes": ["G1;G2;G3", "G1;G2;G3"],
        })
        with tempfile.TemporaryDirectory() as tmp:
            main_path = Path(tmp) / "enrichment.csv"
            main_path.write_text("Term,fdr\nA,0.01\n", encoding="utf-8")
            self.window.pathway_redundancy_result = None
            self.assertEqual(
                self.window._save_pathway_redundancy_sidecars(str(main_path)),
                "",
            )
            self.window.pathway_redundancy_result = simplify_enrichment_results(
                frame,
                redundancy_method="gene_overlap",
            )
            self.window.pathway_raw_results = frame.to_dict("records")
            self.window.pathway_analysis_method_key = "gsea"
            output_dir = Path(
                self.window._save_pathway_redundancy_sidecars(str(main_path))
            )
            self.assertTrue((output_dir / "gsea_simplified_pathways.csv").exists())
            self.assertTrue((output_dir / "pathway_redundancy_edges.csv").exists())
            self.assertTrue((output_dir / "original_enrichment_results.csv").exists())


if __name__ == "__main__":
    unittest.main()
