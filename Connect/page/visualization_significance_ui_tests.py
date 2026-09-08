import os
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PyQt5.QtWidgets import QApplication

from Connect.page.MainWindow import GeneDiseaseApp


class VisualizationSignificanceUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    def test_volcano_exposes_adjusted_and_raw_pvalue_metrics(self):
        combo = self.window.vis_volcano_significance_metric
        self.assertEqual(combo.count(), 2)
        self.assertEqual(combo.currentIndex(), 0)
        self.assertIn("padj", combo.itemText(0))
        self.assertIn("pvalue", combo.itemText(1))

    def test_top_rank_selectors_include_raw_pvalue(self):
        for combo in (
            self.window.vis_volcano_rank_by,
            self.window.vis_heatmap_rank_by,
        ):
            self.assertEqual(combo.count(), 3)
            self.assertIn("pvalue", combo.itemText(2))

    def test_multi_group_volcano_top_n_scope_lists_groups_and_intersection(self):
        self.window._add_multi_group_entry('volcano')
        self.window._add_multi_group_entry('volcano')
        self.window.vis_multi_group_entries['volcano'][0]['name'] = 'Transcriptome'
        self.window.vis_multi_group_entries['volcano'][1]['name'] = 'Proteome'
        self.window._refresh_volcano_topn_scope_options()

        combo = self.window.vis_volcano_topn_scope
        values = [combo.itemData(idx) for idx in range(combo.count())]
        labels = [combo.itemText(idx) for idx in range(combo.count())]
        self.assertEqual(values[:2], ['each_group', 'intersection'])
        self.assertIn('group:0', values)
        self.assertIn('group:1', values)
        self.assertTrue(any('Transcriptome' in label for label in labels))
        self.assertTrue(any('Proteome' in label for label in labels))


if __name__ == "__main__":
    unittest.main()
