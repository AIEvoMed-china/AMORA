import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import pandas as pd

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PyQt5.QtWidgets import QApplication
from Connect.page.MainWindow import GeneDiseaseApp


class _PathwayNetworkContext:
    _pathway_network_function_label = GeneDiseaseApp._pathway_network_function_label
    _pathway_network_edge_dataframe = GeneDiseaseApp._pathway_network_edge_dataframe
    _pathway_dataframe_for_source_database = GeneDiseaseApp._pathway_dataframe_for_source_database

    def __init__(self, root):
        self.root = str(root)

    def _pathway_structured_result_root(self, selected_path):
        return self.root

    def _pathway_structured_output_dirs(self, root_dir, include_networks=True):
        return {
            "analysis": os.path.join(root_dir, "analysis"),
            "functional_evidence_network": os.path.join(root_dir, "functional"),
            "four_method_hub_network": os.path.join(root_dir, "hub"),
        }

    @staticmethod
    def _ensure_parent_dir(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)

    @staticmethod
    def _write_pathway_result_manifest(root_dir, files):
        return []


class ReactomeGeneSetUIIntegrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def test_functional_evidence_filter_recognizes_reactome_only(self):
        frame = pd.DataFrame({
            "source_database": ["Reactome", "KEGG", "GO"],
            "pathway": ["R-HSA-100|Cell Cycle", "hsa04110 Cell cycle", "BP:GO:0007049"],
        })

        mask = GeneDiseaseApp._functional_evidence_database_mask(object(), frame, "REACTOME")

        self.assertEqual(mask.tolist(), [True, False, False])

    def test_rat_species_switches_reactome_to_native_online_mode(self):
        window = GeneDiseaseApp()
        rat_index = window.gene_list_species_combo.findText("Rattus norvegicus")
        self.assertGreaterEqual(rat_index, 0)

        window.gene_list_species_combo.setCurrentIndex(rat_index)
        self.app.processEvents()

        self.assertEqual(window._ai_species_to_mygene("Rattus norvegicus"), "rat")
        self.assertEqual(window.page3_reactome_mode_combo.currentIndex(), 1)
        self.assertEqual(window._gene_list_reactome_mode(), "online")
        self.assertFalse(window._gene_list_reactome_project_to_human("rat", "online"))

    def test_kegg_go_and_reactome_are_independent_and_selected_by_default(self):
        window = GeneDiseaseApp()

        self.assertEqual(
            window._gene_list_pathway_resource_selection(),
            {"kegg": True, "go": True, "reactome": True},
        )

        window.page3_go_checkbox.setChecked(False)
        self.assertEqual(
            window._gene_list_pathway_resource_selection(),
            {"kegg": True, "go": False, "reactome": True},
        )
        self.assertTrue(window.page3_kegg_checkbox.isChecked())
        self.assertTrue(window.page3_reactome_checkbox.isChecked())

    def test_kegg_only_query_skips_go_and_reactome_execution(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            input_file = Path(temp_dir) / "genes.csv"
            input_file.write_text("gene_name\nTP53\n", encoding="utf-8")
            window = GeneDiseaseApp()
            window.gene_file_path_edit.setText(str(input_file))
            window.loaded_gene_list_file_path = str(input_file)
            window.loaded_gene_list = ["TP53"]
            window.page3_kegg_checkbox.setChecked(True)
            window.page3_go_checkbox.setChecked(False)
            window.page3_reactome_checkbox.setChecked(False)

            with mock.patch(
                "Connect.page.MainWindow.QMessageBox.critical"
            ) as critical, mock.patch.object(
                GeneDiseaseApp,
                "_start_gene_list_reactome_query",
                autospec=True,
            ) as reactome_query:
                window.search_gene_pathways()

            self.assertFalse(critical.called, critical.call_args)
            self.assertFalse(reactome_query.called)
            self.assertIn("GO annotation was not selected", window.go_result_display.toPlainText())
            self.assertIn("Reactome annotation was not selected", window.reactome_result_display.toPlainText())

    def test_reactome_batch_mode_is_selectable_and_never_projects_rat(self):
        window = GeneDiseaseApp()

        window.page3_reactome_mode_combo.setCurrentIndex(2)

        self.assertIn("batch annotation", window.page3_reactome_mode_combo.currentText().lower())
        self.assertEqual(window._gene_list_reactome_mode(), "online_batch")
        self.assertFalse(
            window._gene_list_reactome_project_to_human(
                "Rattus norvegicus",
                window._gene_list_reactome_mode(),
            )
        )

    def test_differential_result_import_uses_adjusted_significant_rows(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            result_file = Path(temp_dir) / "pvalue_results.csv"
            pd.DataFrame({
                "gene_name": [
                    "ENSRNOG00000015498",
                    "ENSRNOG00000020918",
                    "ENSRNOG00000028896",
                ],
                "pvalue": [1e-5, 1e-4, 1e-8],
                "padj": [0.01, 0.2, 0.03],
                "log2fc": [1.0, -2.0, 0.5],
            }).to_csv(result_file, index=False)
            window = GeneDiseaseApp()

            genes, original_count = window._read_gene_list_file(str(result_file))

            self.assertEqual(
                genes,
                ["ENSRNOG00000015498", "ENSRNOG00000028896"],
            )
            self.assertEqual(original_count, 2)
            self.assertEqual(window.loaded_gene_list_selection_info["table_rows"], 3)
            self.assertEqual(window.loaded_gene_list_selection_info["selected_rows"], 2)
            self.assertEqual(window.loaded_gene_list_selection_info["threshold_column"], "padj")
            self.assertEqual(len(window.loaded_gene_list_unfiltered), 3)
            self.assertEqual(
                window._reactome_gene_names_for_mode(genes, genes, "online_batch"),
                [
                    "ENSRNOG00000015498",
                    "ENSRNOG00000020918",
                    "ENSRNOG00000028896",
                ],
            )

    def test_rat_go_mapping_symbols_are_reused_by_kegg_and_reactome(self):
        window = GeneDiseaseApp()

        resolved = window._resolve_pathway_query_gene_names(
            ["ENSRNOG00000015498", "ENSRNOG00000020918", "Ccnd1"],
            [
                {
                    "query_identifier": "ENSRNOG00000015498",
                    "matched_symbol": "Il17rb",
                },
                {
                    "query_identifier": "ENSRNOG00000020918",
                    "matched_symbol": "Ccnd1",
                },
            ],
        )

        self.assertEqual(resolved, ["Il17rb", "Ccnd1"])

    def test_network_export_writes_combined_and_reactome_specific_edges(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            context = _PathwayNetworkContext(temp_dir)
            files = GeneDiseaseApp._write_query_pathway_network_files(
                context,
                os.path.join(temp_dir, "selected.txt"),
                {},
                {},
                {"R-HSA-100|Cell Cycle": ["TP53", "PTEN"]},
            )

            mapping_path = Path(temp_dir) / "analysis" / "query_pathway_gene_pathway_data.csv"
            reactome_edges = Path(temp_dir) / "functional" / "reactome_functional_evidence_network_edges.csv"
            self.assertTrue(mapping_path.is_file())
            self.assertTrue(reactome_edges.is_file())
            mapping = pd.read_csv(mapping_path)
            self.assertEqual(set(mapping["source_database"]), {"Reactome"})
            self.assertEqual(set(mapping["gene_name"]), {"TP53", "PTEN"})
            self.assertIn(str(reactome_edges), files)

    def test_pathway_save_exports_reactome_summary_mapping_metadata_and_overlap_gmt(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / "genes.csv"
            input_file.write_text("gene\nTP53\nPTEN\n", encoding="utf-8")
            output_file = root / "pathway.txt"
            window = GeneDiseaseApp()
            window.gene_file_path_edit.setText(str(input_file))
            window.current_pathway_query_feature_label = "gene"
            window.kegg_pathway_genes_map = {}
            window.go_pathway_genes_map = {}
            window.go_query_audit_rows = [{
                "query_identifier": "ENSRNOG00000020918",
                "matched_symbol": "Ccnd1",
                "mapping_status": "mapped",
                "species": "Rattus norvegicus",
                "taxid": "10116",
            }]
            window.go_query_provenance = {
                "source": "MyGene.info",
                "mapping_mode": "native_species",
                "species": "Rattus norvegicus",
                "taxid": "10116",
                "human_fallback_used": False,
            }
            window.reactome_pathway_genes_map = {
                "R-HSA-100|Cell Cycle": {
                    "id": "R-HSA-100",
                    "name": "Cell Cycle",
                    "genes": ["TP53", "PTEN"],
                    "pathway_size": 3,
                    "source_release": 97,
                }
            }
            window.reactome_pathway_rows = [{
                "source_database": "Reactome",
                "pathway_id": "R-HSA-100",
                "stable_id": "R-HSA-100",
                "pathway_name": "Cell Cycle",
                "pathway": "R-HSA-100|Cell Cycle",
                "hit_count": 2,
                "pathway_size": 3,
                "hit_genes": "TP53; PTEN",
                "pvalue": None,
                "fdr": None,
                "analysis_token": "",
                "source_release": 97,
                "source_mode": "bundled_gmt",
                "reactome_url": "https://reactome.org/content/detail/R-HSA-100",
            }]
            window.reactome_query_provenance = {
                "source": "bundled_reactome_gmt",
                "source_mode": "bundled_gmt",
                "release": 97,
            }
            window.reactome_result_display.setPlainText("Reactome pathway annotations")

            with mock.patch.object(
                GeneDiseaseApp,
                "add_temp_file",
                autospec=True,
            ), mock.patch(
                "Connect.page.MainWindow.QFileDialog.getSaveFileName",
                return_value=(str(output_file), "Text Files (*.txt)"),
            ), mock.patch(
                "Connect.page.MainWindow.QMessageBox.information"
            ), mock.patch(
                "Connect.page.MainWindow.QMessageBox.critical"
            ) as critical:
                window.save_pathway_results()

            self.assertFalse(critical.called, critical.call_args)
            expected_files = [
                root / "pathway_go_mapping_audit.csv",
                root / "pathway_go_query_metadata.json",
                root / "pathway_reactome_overlap.gmt",
                root / "pathway_reactome_pathway_summary.csv",
                root / "pathway_reactome_gene_pathway_mapping.csv",
                root / "pathway_reactome_query_metadata.json",
            ]
            self.assertTrue(all(path.is_file() for path in expected_files))
            self.assertIn("R-HSA-100", expected_files[2].read_text(encoding="utf-8"))
            self.assertEqual(set(pd.read_csv(expected_files[4])["gene_name"]), {"TP53", "PTEN"})
            self.assertEqual(pd.read_csv(expected_files[0]).iloc[0]["taxid"], 10116)


if __name__ == "__main__":
    unittest.main()
