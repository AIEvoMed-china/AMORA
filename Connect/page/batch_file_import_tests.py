import os
import tempfile
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

import pandas as pd
from PyQt5.QtWidgets import QApplication

from Connect.page.MainWindow import GeneDiseaseApp


class BatchFileImportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    def test_sample_batch_metadata_is_loaded_and_serialized(self):
        self.window.raw_data = pd.DataFrame({
            'GeneID': ['g1', 'g2'],
            'control_1': [1.0, 2.0],
            'case_1': [3.0, 4.0],
            'control_2': [2.0, 3.0],
            'case_2': [4.0, 5.0],
        })
        metadata = pd.DataFrame({
            'Sample': ['control_1', 'case_1', 'control_2', 'case_2'],
            'Batch': ['run_1', 'run_1', 'run_2', 'run_2'],
        })
        with tempfile.TemporaryDirectory() as temp_dir:
            metadata_path = os.path.join(temp_dir, 'batch_metadata.csv')
            metadata.to_csv(metadata_path, index=False)
            batch_info, mode = self.window._batch_info_from_files([metadata_path])

            self.assertEqual(mode, 'Sample/Batch metadata')
            self.assertEqual(
                batch_info,
                {
                    'run_1': ['control_1', 'case_1'],
                    'run_2': ['control_2', 'case_2'],
                },
            )

            self.window.batch_file_path_edit.setText(metadata_path)
            self.assertTrue(self.window.load_batch_file_config())
            self.assertEqual(
                self.window.batch_config_edit.toPlainText(),
                'run_1=[control_1,case_1];run_2=[control_2,case_2]',
            )
            self.assertIn('Batches: 2', self.window.batch_file_preview.toPlainText())

    def test_multiple_expression_files_are_treated_as_separate_batches(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            run_one_path = os.path.join(temp_dir, 'run_one.csv')
            run_two_path = os.path.join(temp_dir, 'run_two.csv')
            pd.DataFrame({
                'GeneID': ['g1', 'g2'],
                'control': [1, 2],
                'case': [3, 4],
            }).to_csv(run_one_path, index=False)
            pd.DataFrame({
                'GeneID': ['g1', 'g2'],
                'control': [2, 3],
                'case': [4, 5],
            }).to_csv(run_two_path, index=False)
            self.window.raw_data = pd.DataFrame({
                'GeneID': ['g1', 'g2'],
                'run_one_control': [1, 2],
                'run_one_case': [3, 4],
                'run_two_control': [2, 3],
                'run_two_case': [4, 5],
            })

            batch_info, mode = self.window._batch_info_from_files(
                [run_one_path, run_two_path]
            )

            self.assertEqual(mode, 'one data file per batch')
            self.assertEqual(
                batch_info,
                {
                    'run_one': ['run_one_control', 'run_one_case'],
                    'run_two': ['run_two_control', 'run_two_case'],
                },
            )

    def test_import_rejects_duplicate_sample_assignments(self):
        with self.assertRaisesRegex(ValueError, 'assigned to both'):
            self.window._validate_imported_batch_info({
                'run_1': ['sample_1', 'sample_2'],
                'run_2': ['sample_2', 'sample_3'],
            })

    def test_active_design_validation_requires_each_batch_to_span_groups(self):
        self.window.batch_config_edit.setPlainText(
            'run_1=[control_1,case_1];run_2=[control_2,case_2]'
        )
        valid = self.window._batch_info_for_conditions({
            'control': ['control_1', 'control_2'],
            'case': ['case_1', 'case_2'],
        })
        self.assertEqual(set(valid), {'run_1', 'run_2'})

        self.window.batch_config_edit.setPlainText(
            'run_1=[control_1,control_2];run_2=[case_1,case_2]'
        )
        with self.assertRaisesRegex(ValueError, 'run_1, run_2'):
            self.window._batch_info_for_conditions({
                'control': ['control_1', 'control_2'],
                'case': ['case_1', 'case_2'],
            })

    def test_batch_import_controls_follow_enable_checkbox(self):
        self.assertFalse(self.window.batch_file_browse_btn.isEnabled())
        self.window.batch_correction_checkbox.setChecked(True)
        self.assertTrue(self.window.batch_file_browse_btn.isEnabled())
        self.assertTrue(self.window.batch_file_load_btn.isEnabled())
        self.window.batch_correction_checkbox.setChecked(False)
        self.assertFalse(self.window.batch_file_browse_btn.isEnabled())


if __name__ == '__main__':
    unittest.main()
