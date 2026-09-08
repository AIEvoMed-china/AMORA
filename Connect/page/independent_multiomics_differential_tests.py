import os
import tempfile
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

import pandas as pd
from PyQt5.QtWidgets import QApplication

from Connect.page.MainWindow import (
    GeneDiseaseApp,
    IndependentMultiomicsPValueWorker,
)


class IndependentMultiomicsDifferentialTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()
        self.window.raw_data = pd.DataFrame({
            'GeneID': ['G1', 'G2', 'G3'],
            'r_a1': [10.0, 8.0, -1.0],
            'r_a2': [11.0, 9.0, -1.0],
            'r_b1': [4.0, 7.0, -1.0],
            'r_b2': [5.0, 6.0, -1.0],
            'p_a1': [-1.0, 20.0, 14.0],
            'p_a2': [-1.0, 22.0, 15.0],
            'p_b1': [-1.0, 10.0, 13.0],
            'p_b2': [-1.0, 11.0, 12.0],
        })
        self.window.raw_sample_omics_map = {
            **{name: 'transcriptome' for name in ('r_a1', 'r_a2', 'r_b1', 'r_b2')},
            **{name: 'proteome' for name in ('p_a1', 'p_a2', 'p_b1', 'p_b2')},
        }
        self.conditions = {
            'A': ['r_a1', 'r_a2', 'p_a1', 'p_a2'],
            'B': ['r_b1', 'r_b2', 'p_b1', 'p_b2'],
        }

    def tearDown(self):
        self.window.close()

    def test_matrix_is_split_before_statistics_and_layer_missing_rows_are_dropped(self):
        def no_preprocess(layer_conditions):
            self.window._raw_omics_preprocessing_summary = ['test no-op']
            return self.window.raw_data, False

        with patch.object(
            self.window,
            '_raw_omics_preprocess_for_calculation',
            side_effect=no_preprocess,
        ):
            specs = self.window._prepare_independent_omics_layer_specs(self.conditions)

        self.assertEqual([spec['layer'] for spec in specs], ['transcriptome', 'proteome'])
        transcriptome, proteome = specs
        self.assertEqual(
            list(transcriptome['data'].columns),
            ['GeneID', 'r_a1', 'r_a2', 'r_b1', 'r_b2'],
        )
        self.assertEqual(transcriptome['data']['GeneID'].tolist(), ['G1', 'G2'])
        self.assertEqual(proteome['data']['GeneID'].tolist(), ['G2', 'G3'])
        self.assertEqual(transcriptome['conditions']['A'], ['r_a1', 'r_a2'])
        self.assertEqual(proteome['conditions']['B'], ['p_b1', 'p_b2'])

    def test_existing_engine_runs_once_per_layer_and_only_results_are_joined(self):
        with patch.object(
            self.window,
            '_raw_omics_preprocess_for_calculation',
            side_effect=lambda _: (self.window.raw_data, False),
        ):
            specs = self.window._prepare_independent_omics_layer_specs(self.conditions)
        worker = IndependentMultiomicsPValueWorker(
            specs,
            analysis_mode='two_group',
            contrast=['condition', 'A', 'B'],
            test_method='ttest_ind',
            p_adjust_method='BH',
        )
        results = []
        errors = []
        worker.result_signal.connect(results.append)
        worker.error_signal.connect(errors.append)
        worker.run()

        self.assertEqual(errors, [])
        self.assertEqual(set(worker.layer_results), {'transcriptome', 'proteome'})
        self.assertEqual(len(results), 1)
        combined = results[0]
        self.assertEqual(set(combined['omics_type']), {'transcriptome', 'proteome'})
        self.assertEqual(set(combined['analysis_scope']), {'independent_per_omics'})
        self.assertTrue(all('padj' in table.columns for table in worker.layer_results.values()))
        self.assertEqual(len(combined), sum(len(table) for table in worker.layer_results.values()))

    def test_independent_layer_results_are_saved_in_separate_directories(self):
        base = pd.DataFrame({
            'feature_id': ['G1'],
            'log2fc': [2.0],
            'pvalue': [0.001],
            'padj': [0.01],
            'analysis_scope': ['independent_per_omics'],
        }, index=pd.Index(['G1'], name='geneid'))
        self.window.pvalue_layer_results = {
            'transcriptome': base.assign(omics_type='transcriptome'),
            'proteome': base.assign(omics_type='proteome'),
        }
        with tempfile.TemporaryDirectory() as result_root:
            written = self.window._write_independent_omics_differential_results(
                result_root
            )
            transcript_path = os.path.join(
                result_root, 'Raw_Data_Analysis', 'Independent_Omics',
                'transcriptome', 'differential', 'differential_all_results.csv',
            )
            protein_path = os.path.join(
                result_root, 'Raw_Data_Analysis', 'Independent_Omics',
                'proteome', 'differential', 'differential_all_results.csv',
            )
            manifest_path = os.path.join(
                result_root, 'Raw_Data_Analysis', 'Independent_Omics',
                'independent_differential_manifest.csv',
            )
            self.assertIn(transcript_path, written)
            self.assertTrue(os.path.isfile(transcript_path))
            self.assertTrue(os.path.isfile(protein_path))
            manifest = pd.read_csv(manifest_path)
            self.assertEqual(
                set(manifest['omics_layer']), {'transcriptome', 'proteome'}
            )
            result_analysis_dir = os.path.join(
                result_root, 'Raw_Data_Analysis', 'Cross_Omics_Result_Analysis'
            )
            self.assertTrue(os.path.isfile(os.path.join(
                result_analysis_dir, 'formal_tests.csv'
            )))
            result_manifest = pd.read_csv(os.path.join(
                result_analysis_dir, 'cross_omics_result_manifest.csv'
            ))
            self.assertIn('multiomics_evidence_heatmap', set(result_manifest['name']))


if __name__ == '__main__':
    unittest.main()
