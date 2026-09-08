import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pandas as pd
from PyQt5.QtWidgets import QApplication

from Connect.page.MainWindow import GeneDiseaseApp


class MultiomicsGSEAIntegrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    def test_page_exposes_species_and_omics_mapping(self):
        self.assertTrue(hasattr(self.window, "pathway_species_combo"))
        self.assertTrue(hasattr(self.window, "pathway_omics_col_combo"))
        self.assertIn("Rattus norvegicus", [
            self.window.pathway_species_combo.itemText(index)
            for index in range(self.window.pathway_species_combo.count())
        ])

    def test_rat_keg_is_a_native_gene_set_input(self):
        keg_path = os.path.join(
            os.path.dirname(os.path.dirname(__file__)), "sql", "rno00001.keg"
        )
        pathway_sets, skipped = self.window._pathway_read_gmt_sets(keg_path)
        self.assertGreater(len(pathway_sets), 300)
        self.assertEqual(skipped, 0)
        self.assertTrue(any(str(term).startswith("00010 ") for term in pathway_sets))

    def test_filtered_significant_table_loads_with_truncated_rank_warning(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_path = Path(tmpdir) / "common_significant_gene_details.csv"
            pd.DataFrame({
                "gene_name": ["A", "B", "C"],
                "log2fc": [1.2, -0.8, 0.4],
                "padj": [0.001, 0.01, 0.03],
            }).to_csv(input_path, index=False)
            self.window.data_file_edit.setText(str(input_path))

            with patch.object(
                self.window, "_current_pathway_method_key", return_value="gsea"
            ), patch(
                "Connect.page.MainWindow.QMessageBox.information"
            ) as information, patch(
                "Connect.page.MainWindow.QMessageBox.warning"
            ) as warning:
                self.window.load_data_file()

            warning.assert_not_called()
            self.assertEqual(len(self.window.pathway_analysis_data), 3)
            self.assertEqual(
                self.window.pathway_analysis_input_metadata["source_file"],
                str(input_path),
            )
            self.assertEqual(
                self.window.pathway_analysis_input_metadata["input_scope"],
                "threshold_filtered_ranked_table",
            )
            self.assertIn(
                "truncated ranked list",
                information.call_args.args[2],
            )

    def test_mixed_table_is_split_into_three_gsea_calls_then_combined(self):
        source = pd.DataFrame({
            "feature_key": ["A", "B", "P", "Q", "C00031", "C00022"],
            "log2fc": [1.0, -1.0, 0.8, -0.6, 1.2, -0.7],
            "padj": [0.01, 0.02, 0.03, 0.04, 0.01, 0.02],
            "omics_type": [
                "transcriptome", "transcriptome", "proteome", "proteome",
                "metabolome", "metabolome",
            ],
        })
        self.window.pathway_analysis_input_metadata = {
            "feature_space": "multiomics",
            "feature_col": "feature_key",
            "rank_col": "log2fc",
            "padj_col": "padj",
            "omics_col": "omics_type",
            "source_file": "mixed.csv",
        }
        self.window.pathway_species_combo.setCurrentText("Rattus norvegicus")
        analysis_data = source.rename(columns={"feature_key": "gene_name"})[["gene_name", "log2fc"]]
        gene_sets = {"00010 Glycolysis": ["A", "B", "P", "Q"]}

        def fake_metabolite(ranked, source_path="", species=""):
            mapped = ranked.copy()
            mapped["source_feature"] = mapped["gene_name"]
            return mapped, {"rno00010 Glycolysis": ranked.gene_name.tolist()}, {"mapped_target_count": 2}

        def fake_gsea(*args, **kwargs):
            ranked = kwargs["pathway_analysis_data"]
            term = next(iter(kwargs["pathway_sets"]))
            result = {
                "Term": term,
                "NES": float(ranked.log2fc.mean()),
                "ES": float(ranked.log2fc.mean()),
                "pval": 0.02,
                "fdr": 0.1,
                "hits": 2,
                "genes_in_pathway": 2,
                "details": ranked.gene_name.tolist(),
            }
            return [result], [result]

        with tempfile.TemporaryDirectory() as output_dir, \
                patch.object(self.window, "_pathway_prepare_metabolite_rank_data", side_effect=fake_metabolite), \
                patch.object(self.window, "run_gsea_analysis", side_effect=fake_gsea) as runner, \
                patch("Connect.page.MainWindow.plot_bubble", return_value=None):
            results, _ = self.window.run_omics_aware_gsea_analysis(
                pathway_analysis_data=analysis_data,
                source_data=source,
                pathway_sets=gene_sets,
                permutation_num=5,
                output_dir=output_dir,
                metabolite_msea=True,
                msea_min_size=1,
            )

            manifest = pd.read_csv(self.window.pathway_independent_omics_manifest)
            method_pairs = set(zip(manifest["omics_layer"], manifest["analysis_method"]))
            self.assertEqual(method_pairs, {
                ("transcriptome", "gsea"),
                ("proteome", "gsea"),
                ("metabolome", "gsea"),
                ("metabolome", "msea"),
            })
            self.assertTrue(os.path.isfile(os.path.join(
                output_dir, "independent_omics", "metabolome", "gsea", "gsea_all_results.csv"
            )))
            self.assertTrue(os.path.isfile(os.path.join(
                output_dir, "independent_omics", "metabolome", "msea", "msea_all_results.csv"
            )))
            result_analysis_dir = os.path.join(
                output_dir, "cross_omics_summary", "result_analysis"
            )
            self.assertTrue(os.path.isfile(os.path.join(
                result_analysis_dir, "pathway_combined_tests.csv"
            )))
            pathway_manifest = pd.read_csv(os.path.join(
                result_analysis_dir, "pathway_result_analysis_manifest.csv"
            ))
            self.assertIn("Cross-Omics Evidence Flow", set(pathway_manifest["name"]))

        self.assertEqual(runner.call_count, 3)
        self.assertEqual(len(results), 1)
        self.assertEqual(results[0]["supporting_omics"], 3)
        self.assertEqual(results[0]["analysis_method"], "multiomics_gsea")
        self.assertEqual(self.window.pathway_multiomics_msea_audit["status"], "completed")
        self.assertTrue(self.window.pathway_multiomics_msea_results)


if __name__ == "__main__":
    unittest.main()
