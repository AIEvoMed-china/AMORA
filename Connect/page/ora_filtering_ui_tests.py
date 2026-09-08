import os
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PyQt5.QtWidgets import QApplication

from Connect.page.MainWindow import GeneDiseaseApp


class OraFilteringUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    def test_gene_filtering_defaults_on_and_accepts_any_selected_p_column(self):
        self.assertTrue(self.window.ora_apply_gene_filter_checkbox.isChecked())
        self.assertTrue(self.window.pathway_padj_col_combo.isEnabled())
        self.assertTrue(self.window.ora_padj_threshold_edit.isEnabled())
        self.assertIn("P / Adjusted P / FDR", self.window.pathway_significance_col_label.text())

    def test_disabling_gene_filtering_disables_threshold_controls_and_uses_all_direction(self):
        self.window.ora_apply_gene_filter_checkbox.setChecked(False)

        self.assertFalse(self.window.pathway_padj_col_combo.isEnabled())
        self.assertFalse(self.window.ora_padj_threshold_edit.isEnabled())
        self.assertFalse(self.window.ora_abs_log2fc_threshold_edit.isEnabled())
        self.assertEqual(self.window.ora_direction_combo.currentData(), "all")


if __name__ == "__main__":
    unittest.main()
